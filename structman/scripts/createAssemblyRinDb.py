"""Builds the RIN DB of the PDB biological assemblies with structman.lib.rin_engine.

Every assembly file `<pdb_path>/data/assemblies/mmCIF/divided/<xx>/<id>-assembly<N>.cif.gz` gets
`<rin db>/<xx>/<ID>-<N>.rin.zst` (format in rin_engine/storage.py). The DB folder is
`RINdb_assemblies` next to `config.rin_db_path`: a fixed name, so the RINerator DB of the PDB format
pipeline is never touched. The structural analysis finds it by the same name
(structure_source.assembly_rin_db_folder) and computes a missing entry on the spot.

Incremental: the manifest (`manifest.msgpack.zst`) records per structure the size and mtime of the
source file, the engine version and whether it worked. An entry is recomputed when the source or
the engine version changed; entries that failed are only retried with --retry_failed (they mostly
fail again - timeouts, memory). --from_scratch recomputes everything. When the whole mirror is
walked, RIN files whose source assembly vanished are removed.

Files from rin_engine.structure.STREAMING_MIN_BYTES on run in a pool of their own with few workers:
they are streamed and cut to the relevant region, but still take minutes and gigabytes each.

Run it through `structman update rindb`, or directly for development:
`python -m structman.scripts.createAssemblyRinDb --pdb_path ... --out ...`.
"""

import argparse
import multiprocessing
import os
import signal
import sys
import time
import traceback
from collections import Counter
from concurrent.futures import FIRST_COMPLETED, ProcessPoolExecutor, wait
from concurrent.futures.process import BrokenProcessPool

# if running as script, add local structman package to path
if __name__ == "__main__":
    sys.path.insert(0, os.path.dirname(os.path.dirname(os.path.dirname(os.path.abspath(os.path.realpath(__file__))))))

import msgpack
import zstandard

from structman.lib import mmcifParser

DB_FOLDER_NAME = 'RINdb_assemblies'
MANIFEST_NAME = 'manifest.msgpack.zst'
# CPU-bound (about 2 core seconds per assembly, mostly hydride, the tessellation and betweenness;
# reading the files is a small part); the number of workers is what -n asks for. Only the streamed
# big files (about 1 GB each) are limited, to BIG_FILE_WORKERS at a time.
BIG_FILE_WORKERS = 4
FILE_TIMEOUT_SECONDS = 2 * 3600
MANIFEST_SAVE_EVERY = 2000
MAX_LOGGED_ERRORS = 50
MP_START_METHOD = 'forkserver'


class RinDbBuildError(RuntimeError):
    pass


def rin_db_folder(rin_db_path: str) -> str:
    if not rin_db_path:
        raise RinDbBuildError('rin_db_path is not set in the config')
    return os.path.join(os.path.dirname(os.path.abspath(rin_db_path.rstrip('/'))), DB_FOLDER_NAME)


# ---------------------------------------------------------------------------------------------
# Manifest

def load_manifest(db_folder: str) -> dict:
    path = os.path.join(db_folder, MANIFEST_NAME)
    if not os.path.exists(path):
        return {}
    with open(path, 'rb') as f:
        return msgpack.unpackb(zstandard.ZstdDecompressor().decompress(f.read()), raw = False, strict_map_key = False)


def save_manifest(db_folder: str, manifest: dict) -> None:
    os.makedirs(db_folder, exist_ok = True)
    path = os.path.join(db_folder, MANIFEST_NAME)
    tmp_path = f'{path}.tmp.{os.getpid()}'
    with open(tmp_path, 'wb') as f:
        f.write(zstandard.ZstdCompressor(level = 3).compress(msgpack.packb(manifest, use_bin_type = True)))
    os.replace(tmp_path, path)


# ---------------------------------------------------------------------------------------------
# Worker

def _on_timeout(signum, frame):
    raise TimeoutError('time limit for one assembly exceeded')


def process_file(source_path: str, out_path: str, timeout: int) -> dict:
    """Computes and writes one RIN. Never raises: failures come back as results."""
    from structman.lib import rin_engine
    from structman.lib.rin_engine import storage

    started = time.time()
    previous_handler = signal.signal(signal.SIGALRM, _on_timeout)
    signal.alarm(max(1, int(timeout)))
    try:
        document = rin_engine.compute_assembly_rin(source_path)
        n_bytes = storage.write_rin(out_path, document)
        os.chmod(out_path, 0o664)
        return {
            'ok': True, 'structure_id': document['structure_id'], 'seconds': time.time() - started,
            'bytes': n_bytes, 'nodes': document['stats']['nodes'], 'edges': document['stats']['edges'],
            'families': document['stats']['edges_per_family'], 'streamed': bool(document['stats'].get('streamed')),
            'centrality': document['mode']['centrality'],
        }
    except BaseException as e:
        if isinstance(e, KeyboardInterrupt):
            raise
        return {'ok': False, 'seconds': time.time() - started, 'error': f'{type(e).__name__}: {e}',
                'traceback': traceback.format_exc(limit = 3)[-1500:]}
    finally:
        signal.alarm(0)
        signal.signal(signal.SIGALRM, previous_handler)


# ---------------------------------------------------------------------------------------------
# Planning

def collect_sources(pdb_path: str, sub_folders: list[str] | None = None, files: list[str] | None = None):
    """[(structure_id, path, size, mtime_ns)] of the assembly files to consider."""
    sources = []
    if files:
        for path in files:
            path = os.path.abspath(path)
            stat = os.stat(path)
            sources.append((_structure_id(path), path, stat.st_size, stat.st_mtime_ns))
        return sources
    divided = mmcifParser.assembly_divided_folder(pdb_path)
    if not os.path.isdir(divided):
        raise RinDbBuildError(f'There is no mmCIF assembly folder at {divided}')
    if sub_folders is None:
        sub_folders = sorted(entry for entry in os.listdir(divided) if not entry.startswith('.') and os.path.isdir(os.path.join(divided, entry)))
    for sub in sub_folders:
        folder = os.path.join(divided, sub)
        try:
            entries = list(os.scandir(folder))
        except OSError as e:
            raise RinDbBuildError(f'Could not read {folder}: {e}')
        for entry in sorted(entries, key = lambda entry: entry.name):
            parsed = mmcifParser.parse_assembly_filename(entry.name)
            if parsed is None:
                continue
            stat = entry.stat()
            sources.append((mmcifParser.make_assembly_id(*parsed), entry.path, stat.st_size, stat.st_mtime_ns))
    return sources


def _structure_id(path: str) -> str:
    from structman.lib.rin_engine import structure_id_of
    return structure_id_of(path)


def plan(sources, manifest: dict, db_folder: str, engine_version: str, from_scratch: bool, retry_failed: bool):
    """(todo [(structure_id, path, out_path, size, mtime)], counters)."""
    from structman.lib.rin_engine import storage
    todo = []
    counters = Counter()
    for structure_id, path, size, mtime in sources:
        out_path = storage.rin_file_path(db_folder, structure_id)
        entry = manifest.get(structure_id)
        unchanged = entry is not None and entry.get('size') == size and entry.get('mtime_ns') == mtime and entry.get('engine') == engine_version
        if not from_scratch and unchanged:
            if entry.get('ok') and os.path.exists(out_path):
                counters['up_to_date'] += 1
                continue
            if not entry.get('ok') and not retry_failed:
                counters['known_failures'] += 1
                continue
        todo.append((structure_id, path, out_path, size, mtime))
    return todo, counters


def remove_obsolete(sources, manifest: dict, db_folder: str) -> int:
    from structman.lib.rin_engine import storage
    present = {structure_id for structure_id, _, _, _ in sources}
    removed = 0
    for structure_id in [sid for sid in manifest if sid not in present]:
        out_path = storage.rin_file_path(db_folder, structure_id)
        if os.path.exists(out_path):
            os.remove(out_path)
        del manifest[structure_id]
        removed += 1
    return removed


# ---------------------------------------------------------------------------------------------
# Execution

def _executor(n_workers: int):
    context = multiprocessing.get_context(MP_START_METHOD)
    if MP_START_METHOD == 'forkserver':
        main_module = getattr(getattr(sys.modules.get('__main__'), '__spec__', None), 'name', None)
        context.set_forkserver_preload(['__main__'] + ([__name__] if main_module != __name__ else []))
    return ProcessPoolExecutor(max_workers = n_workers, mp_context = context)


def run_tasks(todo, n_workers: int, timeout: int, on_result, big_file_bytes: int):
    """Runs process_file for every task, in-process when n_workers <= 1. Big files go to a pool of
    their own; on_result(task, result) is called in the parent for every finished task."""
    if not todo:
        return
    if n_workers <= 1:
        for task in todo:
            on_result(task, process_file(task[1], task[2], timeout))
        return

    big = sorted([task for task in todo if task[3] >= big_file_bytes], key = lambda task: -task[3])
    small = sorted([task for task in todo if task[3] < big_file_bytes], key = lambda task: -task[3])
    big_workers = min(BIG_FILE_WORKERS, len(big), max(1, n_workers // 4)) if big else 0
    small_workers = max(1, n_workers - big_workers)

    executors = []
    pending = {}
    try:
        for tasks, workers in ((big, big_workers), (small, small_workers)):
            if not tasks or workers <= 0:
                continue
            executor = _executor(workers)
            executors.append(executor)
            # A bounded number of submitted tasks per pool keeps the parent's bookkeeping small and
            # lets results stream in from both pools.
            queue = list(reversed(tasks))
            for _ in range(min(len(queue), 4 * workers)):
                task = queue.pop()
                pending[executor.submit(process_file, task[1], task[2], timeout)] = (task, executor, queue)
        while pending:
            done, _ = wait(list(pending), return_when = FIRST_COMPLETED)
            for future in done:
                task, executor, queue = pending.pop(future)
                try:
                    result = future.result()
                except BrokenProcessPool as e:
                    raise RinDbBuildError(f'A worker process died ({e}) while computing RINs; out of memory? Retry with fewer workers.') from e
                on_result(task, result)
                if queue:
                    next_task = queue.pop()
                    pending[executor.submit(process_file, next_task[1], next_task[2], timeout)] = (next_task, executor, queue)
    finally:
        for executor in executors:
            executor.shutdown(wait = True, cancel_futures = True)


def build(pdb_path: str, db_folder: str, n_workers: int = 1, sub_folders = None, files = None,
          from_scratch: bool = False, retry_failed: bool = False, timeout: int = FILE_TIMEOUT_SECONDS,
          warn = print, max_failed_files: int | None = None) -> dict:
    from structman.lib.rin_engine import ENGINE_VERSION
    from structman.lib.rin_engine.structure import STREAMING_MIN_BYTES

    t0 = time.time()
    os.makedirs(db_folder, exist_ok = True)
    manifest = load_manifest(db_folder)
    sources = collect_sources(pdb_path, sub_folders = sub_folders, files = files)
    if not sources:
        raise RinDbBuildError(f'No assembly files found below {mmcifParser.assembly_divided_folder(pdb_path)}')
    removed = remove_obsolete(sources, manifest, db_folder) if (sub_folders is None and not files) else 0
    todo, counters = plan(sources, manifest, db_folder, ENGINE_VERSION, from_scratch, retry_failed)
    n_workers = max(1, min(n_workers, len(todo) or 1))
    print(f'RIN DB {db_folder}: {len(sources)} assembly files, {len(todo)} to compute, '
          f'{counters["up_to_date"]} up to date, {counters["known_failures"]} known failures, {removed} obsolete removed; {n_workers} workers',
          flush = True)

    results = Counter()
    families = Counter()
    errors = []
    finished = [0]
    report_every = max(1, len(todo) // 100)

    def on_result(task, result):
        structure_id, path, out_path, size, mtime = task
        manifest[structure_id] = {'size': size, 'mtime_ns': mtime, 'engine': ENGINE_VERSION, 'ok': result['ok'],
                                  'seconds': round(result['seconds'], 2)}
        if result['ok']:
            results['ok'] += 1
            results['streamed'] += result['streamed']
            results['complex_centrality_skipped'] += result['centrality'] == 'complex_skipped'
            results['bytes'] += result['bytes']
            results['nodes'] += result['nodes']
            results['edges'] += result['edges']
            families.update(result['families'])
        else:
            results['failed'] += 1
            errors.append((path, result['error'], result.get('traceback', '')))
            manifest[structure_id]['error'] = result['error'][:300]
        finished[0] += 1
        if finished[0] % MANIFEST_SAVE_EVERY == 0:
            save_manifest(db_folder, manifest)
        if finished[0] % report_every == 0 or finished[0] == len(todo):
            elapsed = time.time() - t0
            rate = finished[0] / elapsed if elapsed > 0 else 0
            eta = (len(todo) - finished[0]) / rate if rate > 0 else 0
            print(f'  {finished[0]}/{len(todo)} done, {results["failed"]} failed, {elapsed:.0f}s, ETA {eta:.0f}s', flush = True)

    try:
        run_tasks(todo, n_workers, timeout, on_result, STREAMING_MIN_BYTES)
    finally:
        save_manifest(db_folder, manifest)

    for path, error, trace in errors[:MAX_LOGGED_ERRORS]:
        warn(f'RIN failed for {path}: {error}\n{trace}')
    if len(errors) > MAX_LOGGED_ERRORS:
        warn(f'... and {len(errors) - MAX_LOGGED_ERRORS} more failed assemblies')

    summary = {
        'db_folder': db_folder, 'sources': len(sources), 'computed': len(todo), 'up_to_date': counters['up_to_date'],
        'known_failures': counters['known_failures'], 'obsolete_removed': removed, 'ok': results['ok'],
        'failed': results['failed'], 'streamed': results['streamed'],
        'complex_centrality_skipped': results['complex_centrality_skipped'], 'nodes': results['nodes'],
        'edges': results['edges'], 'bytes': results['bytes'], 'edges_per_family': dict(families),
        'seconds': time.time() - t0,
    }
    print(format_summary(summary), flush = True)

    limit = max(25, len(todo) // 1000) if max_failed_files is None else max_failed_files
    if results['failed'] > limit:
        raise RinDbBuildError(f'{results["failed"]} of {len(todo)} assemblies failed (limit {limit}); see the warnings above. '
                              f'The finished entries are kept; rerun to retry with --retry_failed.')
    return summary


def format_summary(summary: dict) -> str:
    families = ', '.join(f'{name} {count}' for name, count in sorted(summary['edges_per_family'].items(), key = lambda item: -item[1]))
    return '\n'.join([
        f'RIN DB: {summary["db_folder"]}',
        f'  {summary["sources"]} assembly files; computed {summary["computed"]} ({summary["ok"]} ok, {summary["failed"]} failed), '
        f'{summary["up_to_date"]} up to date, {summary["known_failures"]} known failures, {summary["obsolete_removed"]} obsolete removed',
        f'  streamed (large files): {summary["streamed"]}, complex centrality skipped: {summary["complex_centrality_skipped"]}',
        f'  nodes {summary["nodes"]}, edges {summary["edges"]}, {summary["bytes"] / 2**20:.1f} MB written, {summary["seconds"]:.0f}s',
        f'  edges per family: {families}',
    ])


def preflight(config, need_mirror: bool) -> None:
    """Checks the configuration before anything long-running starts, the PDB sync included."""
    db_folder = rin_db_folder(config.rin_db_path)
    parent = os.path.dirname(db_folder)
    if not os.path.isdir(parent):
        raise RinDbBuildError(f'The folder {parent} (from rin_db_path) does not exist')
    if not os.access(parent, os.W_OK):
        raise RinDbBuildError(f'No write permission for {parent}')
    if need_mirror:
        divided = mmcifParser.assembly_divided_folder(config.pdb_path)
        if not os.path.isdir(divided):
            raise RinDbBuildError(f'There is no mmCIF assembly folder at {divided}; sync the PDB first (structman update pdb)')
    try:
        import hydride  # noqa: F401
        import voronotalt  # noqa: F401
        import biotite.structure as struc
        struc.find_aromatic_rings
    except (ImportError, AttributeError) as e:
        raise RinDbBuildError(f'The RIN engine needs biotite >= 1.4, hydride and voronotalt: {e}')


def build_rin_db(config, from_scratch: bool = False) -> dict:
    db_folder = rin_db_folder(config.rin_db_path)
    summary = build(config.pdb_path, db_folder, n_workers = config.proc_n, from_scratch = from_scratch,
                    warn = config.errorlog.add_warning)
    return summary


def cli(argv: list[str] | None = None) -> int:
    parser = argparse.ArgumentParser(description = 'Compute RINs of the PDB mmCIF assemblies with the StructMAn RIN engine.')
    parser.add_argument('--pdb_path', default = None, help = 'root of the local PDB mirror (the folder that contains data/)')
    parser.add_argument('--out', required = True, help = 'RIN DB folder')
    parser.add_argument('--sub_folders', default = None, help = 'comma separated divided subfolders, e.g. a0,mc')
    parser.add_argument('--files', default = None, help = 'comma separated assembly files (instead of walking the mirror)')
    parser.add_argument('-n', '--workers', type = int, default = 1)
    parser.add_argument('--from_scratch', action = 'store_true')
    parser.add_argument('--retry_failed', action = 'store_true')
    parser.add_argument('--timeout', type = int, default = FILE_TIMEOUT_SECONDS, help = 'seconds per assembly')
    args = parser.parse_args(argv)
    if not args.files and not args.pdb_path:
        parser.error('--pdb_path or --files is required')
    try:
        build(args.pdb_path or '', os.path.abspath(args.out), n_workers = args.workers,
              sub_folders = args.sub_folders.split(',') if args.sub_folders else None,
              files = args.files.split(',') if args.files else None,
              from_scratch = args.from_scratch, retry_failed = args.retry_failed, timeout = args.timeout)
    except RinDbBuildError as e:
        print(f'ERROR: {e}', file = sys.stderr)
        return 1
    return 0


if __name__ == "__main__":
    # Run the importable module rather than __main__, as in createPdbAssemblyDb.
    from structman.scripts import createAssemblyRinDb
    sys.exit(createAssemblyRinDb.cli())
