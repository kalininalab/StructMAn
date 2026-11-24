"""Builds the MMseqs2 search database of PDB structures from the mmCIF biological assemblies.

Every file in `<pdb_path>/data/assemblies/mmCIF/divided` contributes the observed sequences of its
protein chains, one instance per chain of the deposited entry (symmetry copies are left out, see
`mmcifParser.select_protein_chains`). Chains with identical sequences share one FASTA record whose
header lists them all, comma separated, as `<PDBID>-<assembly nr>:<chain>`:

    >1A04-1:A,1A04-2:B,1RNL-1:A

This replaces `createPdbBaDb.main`, which read the PDB format files of the first assembly and of
the asymmetric unit. The asymmetric unit is no longer part of the search database.

The database is written as `pdb_assemblies_mmseqs2` (FASTA) and `pdb_assemblies_mmseqs2_search_db`
next to `config.mmseqs2_db_path`. The fixed name keeps it apart from the `pdbba_mmseqs2_search_db`
of the PDB format pipeline, which shares the `blast_db` folder. The runtime search
(`MMseqs2.search_databases`) finds it by the same name, through `search_db_paths`, whichever of
the two `mmseqs2_db_path` names.

Run it through `structman update search_db` (or as part of `structman update pdb`), or directly
for development: `python -m structman.scripts.createPdbAssemblyDb --pdb_path ... --out ...`.
"""

import argparse
import gzip
import multiprocessing
import os
import shutil
import sys
import time
from collections import Counter
from collections.abc import Callable, Iterator
from concurrent.futures import ProcessPoolExecutor, as_completed
from concurrent.futures.process import BrokenProcessPool
from dataclasses import dataclass, field

# if running as script, add local structman package to path
if __name__ == "__main__":
    sys.path.insert(0, os.path.dirname(os.path.dirname(os.path.dirname(os.path.abspath(os.path.realpath(__file__))))))

# Keep the imports of this module light: every worker process imports it, and
# structman.base_utils.base_utils alone takes tens of seconds to import cold (it pulls in ray).
from structman.lib import mmcifParser

FASTA_NAME = 'pdb_assemblies_mmseqs2'
# Appended by create_mmseqs_index to the name of the FASTA it is given.
SEARCH_DB_SUFFIX = '_search_db'
PACKAGED_FASTA_NAME = 'pdb_assemblies.fasta.gz'

# Chains with at most 10 observed residues stay out, as before.
MIN_SEQUENCE_LENGTH = 11

# Not 'fork': update.main may have run ray before this point, and forking a process with live
# threads is how pools deadlock. Not 'spawn' without preloading: every worker would import the
# structman command line module again. The forkserver imports it once and forks the workers from
# there.
MP_START_METHOD = 'forkserver'

MAX_LOGGED_ERRORS = 50


class SearchDbBuildError(RuntimeError):
    pass


@dataclass
class PartialResult:
    # sequence -> [(PDB id, assembly nr, chain), ...]
    seq_map: dict[str, list[tuple[str, int, str]]] = field(default_factory = dict)
    counters: Counter = field(default_factory = Counter)
    errors: list[tuple[str, str]] = field(default_factory = list)
    entries: set[str] = field(default_factory = set)

    def merge(self, other: 'PartialResult') -> None:
        seq_map = self.seq_map
        for seq, ids in other.seq_map.items():
            known = seq_map.get(seq)
            if known is None:
                seq_map[seq] = ids
            else:
                known.extend(ids)
        self.counters.update(other.counters)
        self.errors.extend(other.errors)
        self.entries.update(other.entries)


def parse_files(paths: list[str]) -> PartialResult:
    """Sequences of the given assembly files. A file that cannot be parsed is recorded, not raised."""
    result = PartialResult()
    counters = result.counters
    seq_map = result.seq_map

    for path in paths:
        name = mmcifParser.parse_assembly_filename(os.path.basename(path))
        if name is None:
            counters['files_ignored'] += 1
            continue
        pdb_id, assembly_nr = name

        try:
            chains, stats = mmcifParser.read_assembly_protein_chains(path)
        except Exception as e:
            counters['files_failed'] += 1
            result.errors.append((path, f'{type(e).__name__}: {e}'))
            continue

        counters['files_parsed'] += 1
        result.entries.add(pdb_id)
        counters['files_full_scan'] += stats.full_scan
        counters['files_slow_path'] += stats.slow_path
        counters['files_remap_fallback'] += stats.remap_fallback > 0
        if stats.protein_instances == 0:
            counters['files_without_protein'] += 1
        counters['protein_chain_instances'] += stats.protein_instances
        counters['symmetry_copies_skipped'] += stats.copies_skipped
        counters['chains_unnamed'] += stats.unnamed + stats.duplicate_names

        for chain, seq in chains.items():
            if len(seq) < MIN_SEQUENCE_LENGTH:
                counters['chains_too_short'] += 1
                continue
            if seq.count('X') == len(seq):
                counters['chains_all_x'] += 1
                continue
            counters['chains_kept'] += 1
            ids = seq_map.get(seq)
            if ids is None:
                seq_map[seq] = [(pdb_id, assembly_nr, chain)]
            else:
                ids.append((pdb_id, assembly_nr, chain))

    return result


def parse_subfolder(divided_folder: str, sub_folder: str) -> PartialResult:
    folder = os.path.join(divided_folder, sub_folder)
    try:
        filenames = sorted(os.listdir(folder))
    except OSError as e:
        result = PartialResult()
        result.counters['folders_failed'] += 1
        result.errors.append((folder, f'{type(e).__name__}: {e}'))
        return result
    return parse_files([os.path.join(folder, filename) for filename in filenames])


def _iter_results(function: Callable, task_args: list[tuple], n_workers: int) -> Iterator:
    """function(*args) for all task_args, in completion order. In-process for a single worker."""
    if n_workers <= 1 or len(task_args) <= 1:
        for args in task_args:
            yield function(*args)
        return

    context = multiprocessing.get_context(MP_START_METHOD)
    if MP_START_METHOD == 'forkserver':
        # Has no effect when this process started its forkserver before. When this module itself
        # was started with -m, the workers run it again as __mp_main__; preloading it as well only
        # makes runpy warn about it.
        main_module = getattr(getattr(sys.modules.get('__main__'), '__spec__', None), 'name', None)
        context.set_forkserver_preload(['__main__'] + ([__name__] if main_module != __name__ else []))

    executor = ProcessPoolExecutor(max_workers = n_workers, mp_context = context)
    try:
        futures = [executor.submit(function, *args) for args in task_args]
        for future in as_completed(futures):
            yield future.result()
    except BrokenProcessPool as e:
        # A worker died without a Python exception - the OOM killer, typically. multiprocessing.Pool
        # would wait for its result forever.
        raise SearchDbBuildError(
            f'A worker process died ({e}). Too many large files in parallel for the available '
            f'memory? Retry with fewer workers.'
        ) from e
    finally:
        executor.shutdown(wait = True, cancel_futures = True)


def write_fasta(seq_map: dict[str, list[tuple[str, int, str]]], path: str, line_width: int = 80) -> tuple[int, int]:
    """Writes the records sorted, so that equal inputs give equal files. Returns (records, ids).

    Written to a temporary file that replaces `path` only when complete: a half-written FASTA
    left by a crash must never be picked up by the next createdb.
    """
    records = []
    for seq, ids in seq_map.items():
        ids.sort()
        records.append((ids[0], seq, ids))
    # An id belongs to exactly one sequence, so the first ids are unique.
    records.sort(key = lambda record: record[0])

    n_ids = 0
    tmp_path = f'{path}.tmp.{os.getpid()}'
    try:
        with open(tmp_path, 'w') as out:
            for _, seq, ids in records:
                n_ids += len(ids)
                header = ','.join([
                    mmcifParser.make_chain_id(mmcifParser.make_assembly_id(pdb_id, assembly_nr), chain)
                    for pdb_id, assembly_nr, chain in ids
                ])
                out.write(f'>{header}\n')
                for start in range(0, len(seq), line_width):
                    out.write(seq[start:start + line_width])
                    out.write('\n')
        os.replace(tmp_path, path)
    except BaseException:
        if os.path.exists(tmp_path):
            os.remove(tmp_path)
        raise

    return len(records), n_ids


@dataclass
class BuildSummary:
    fasta_path: str
    n_sub_folders: int
    n_workers: int
    counters: Counter
    n_entries_parsed: int
    n_entries_in_db: int
    n_records: int
    n_ids: int
    n_errors: int
    seconds: float

    def format(self) -> str:
        c = self.counters
        return '\n'.join([
            f'PDB assembly search FASTA: {self.fasta_path}',
            f'  {self.n_sub_folders} subfolders, {self.n_workers} workers, {self.seconds:.0f}s',
            f'  files: {c["files_parsed"]} parsed, {c["files_failed"]} failed, {c["files_ignored"]} ignored'
            f' (folders failed: {c["folders_failed"]})',
            f'  files without protein chains: {c["files_without_protein"]}, read to the end: {c["files_full_scan"]},'
            f' parsed by biotite: {c["files_slow_path"]}, chain names guessed without remapping: {c["files_remap_fallback"]}',
            f'  protein chain instances: {c["protein_chain_instances"]}, symmetry copies skipped: {c["symmetry_copies_skipped"]}',
            f'  chains kept: {c["chains_kept"]}, dropped: {c["chains_too_short"]} too short,'
            f' {c["chains_all_x"]} all X, {c["chains_unnamed"]} without usable name',
            f'  entries: {self.n_entries_parsed} parsed, {self.n_entries_in_db} in the database',
            f'  FASTA: {self.n_records} unique sequences, {self.n_ids} chain ids',
        ])


def build_fasta(
        pdb_path: str,
        fasta_path: str,
        n_workers: int = 1,
        sub_folders: list[str] | None = None,
        warn: Callable[[str], object] = print,
        max_failed_files: int | None = None) -> BuildSummary:
    """Parses the assembly files below pdb_path and writes the search FASTA to fasta_path.

    Raises SearchDbBuildError, before anything is written, when the result would be a database
    that is silently short of entries: no files, no sequences, a subfolder that could not be read,
    or more failed files than max_failed_files (default: 0.1% of the files, at least 25).
    """
    t0 = time.time()
    divided_folder = mmcifParser.assembly_divided_folder(pdb_path)
    if not os.path.isdir(divided_folder):
        raise SearchDbBuildError(f'There is no mmCIF assembly folder at {divided_folder}')

    if sub_folders is None:
        sub_folders = sorted(
            entry for entry in os.listdir(divided_folder)
            if not entry.startswith('.') and os.path.isdir(os.path.join(divided_folder, entry))
        )
    n_workers = max(1, min(n_workers, len(sub_folders)))

    print(f'Parsing the mmCIF assemblies in {len(sub_folders)} subfolders of {divided_folder} with {n_workers} workers', flush = True)

    total = PartialResult()
    report_every = max(1, len(sub_folders) // 20)
    for done, part in enumerate(_iter_results(parse_subfolder, [(divided_folder, sub) for sub in sub_folders], n_workers), start = 1):
        total.merge(part)
        if done % report_every == 0 or done == len(sub_folders):
            print(
                f'  {done}/{len(sub_folders)} subfolders, {total.counters["files_parsed"]} files,'
                f' {len(total.seq_map)} unique sequences, {time.time() - t0:.0f}s',
                flush = True,
            )

    for path, message in total.errors[:MAX_LOGGED_ERRORS]:
        warn(f'Could not parse {path}: {message}')
    if len(total.errors) > MAX_LOGGED_ERRORS:
        warn(f'... and {len(total.errors) - MAX_LOGGED_ERRORS} more files that could not be parsed')

    counters = total.counters
    if counters['folders_failed'] > 0:
        raise SearchDbBuildError(f'{counters["folders_failed"]} subfolders of {divided_folder} could not be read')

    n_files = counters['files_parsed'] + counters['files_failed']
    if max_failed_files is None:
        max_failed_files = max(25, n_files // 1000)
    if counters['files_failed'] > max_failed_files:
        raise SearchDbBuildError(
            f'{counters["files_failed"]} of {n_files} assembly files could not be parsed (limit {max_failed_files});'
            f' not writing a search database that lacks them'
        )
    if not total.seq_map:
        raise SearchDbBuildError(f'No protein sequences found in {n_files} assembly files below {divided_folder}')

    n_records, n_ids = write_fasta(total.seq_map, fasta_path)
    n_entries_in_db = len({pdb_id for ids in total.seq_map.values() for pdb_id, _, _ in ids})

    return BuildSummary(
        fasta_path = fasta_path,
        n_sub_folders = len(sub_folders),
        n_workers = n_workers,
        counters = counters,
        n_entries_parsed = len(total.entries),
        n_entries_in_db = n_entries_in_db,
        n_records = n_records,
        n_ids = n_ids,
        n_errors = len(total.errors),
        seconds = time.time() - t0,
    )


def search_db_paths(mmseqs2_db_path: str) -> tuple[str, str, str]:
    """(folder, FASTA path, database path) of the assembly search database next to mmseqs2_db_path."""
    if not mmseqs2_db_path:
        raise SearchDbBuildError('mmseqs2_db_path is not set in the config')
    folder = os.path.dirname(os.path.abspath(mmseqs2_db_path))
    fasta_path = os.path.join(folder, FASTA_NAME)
    return folder, fasta_path, f'{fasta_path}{SEARCH_DB_SUFFIX}'


def preflight(config, need_mirror: bool) -> None:
    """Checks the configuration before anything long-running starts, the PDB sync included."""
    folder, _, _ = search_db_paths(config.mmseqs2_db_path)
    if not os.path.isdir(folder):
        raise SearchDbBuildError(f'The search database folder {folder} (from mmseqs2_db_path) does not exist')
    if not os.access(folder, os.W_OK):
        raise SearchDbBuildError(f'No write permission for the search database folder {folder}')
    if not config.mmseqs_tmp_folder:
        raise SearchDbBuildError('mmseqs_tmp_folder is not set in the config')
    if need_mirror:
        divided_folder = mmcifParser.assembly_divided_folder(config.pdb_path)
        if not os.path.isdir(divided_folder):
            raise SearchDbBuildError(
                f'There is no mmCIF assembly folder at {divided_folder}; sync the PDB first (structman update pdb)'
            )


def export_fasta_gz(fasta_path: str, target_path: str) -> None:
    tmp_path = f'{target_path}.tmp.{os.getpid()}'
    try:
        with open(fasta_path, 'rb') as source, gzip.open(tmp_path, 'wb', compresslevel = 9) as target:
            shutil.copyfileobj(source, target, length = 1 << 20)
        os.replace(tmp_path, target_path)
    except BaseException:
        if os.path.exists(tmp_path):
            os.remove(tmp_path)
        raise


def build_search_db(config, update_source: str | None = None) -> BuildSummary:
    """FASTA and MMseqs2 database of the PDB assemblies, next to config.mmseqs2_db_path."""
    # Imported here and not at the top: the workers import this module.
    from structman.base_utils.base_utils import create_mmseqs_index
    from structman import settings

    folder, fasta_path, db_path = search_db_paths(config.mmseqs2_db_path)

    summary = build_fasta(
        config.pdb_path, fasta_path,
        n_workers = config.proc_n,
        warn = config.errorlog.add_warning,
    )
    # Flushed: mmseqs writes to the same stdout, and a redirected log would show its output first.
    print(summary.format(), flush = True)

    create_mmseqs_index(
        FASTA_NAME, folder, config.mmseqs_tmp_folder,
        dbtype = 1, mmseqs_bin = config.mmseqs2_path or 'mmseqs',
    )
    print(f'PDB assembly search database for MMseqs2 created: {db_path}')

    if update_source is not None:
        target_path = f'{update_source}/structman/resources/{os.path.basename(settings.PDB_ASSEMBLY_FASTA)}'
        export_fasta_gz(fasta_path, target_path)
        print(f'Packaged copy of the FASTA written to {target_path}')

    return summary


def cli(argv: list[str] | None = None) -> int:
    parser = argparse.ArgumentParser(
        description = 'Build the MMseqs2 search FASTA (and optionally the database) from the PDB mmCIF assemblies.',
    )
    parser.add_argument('--pdb_path', required = True, help = 'root of the local PDB mirror (the folder that contains data/)')
    parser.add_argument('--out', required = True, help = f'output folder; the FASTA is written to <out>/{FASTA_NAME}')
    parser.add_argument('--sub_folders', default = None, help = 'comma separated divided subfolders to parse (default: all), e.g. a0,mc')
    parser.add_argument('-n', '--workers', type = int, default = 1)
    parser.add_argument('--max_failed_files', type = int, default = None)
    parser.add_argument('--index', action = 'store_true', help = 'also run mmseqs createdb and createindex')
    parser.add_argument('--mmseqs_tmp', default = None, help = 'tmp folder for createindex (default: <out>/mmseqs_tmp)')
    parser.add_argument('--mmseqs', default = 'mmseqs', help = 'mmseqs binary')
    args = parser.parse_args(argv)

    os.makedirs(args.out, exist_ok = True)
    fasta_path = os.path.join(args.out, FASTA_NAME)
    sub_folders = args.sub_folders.split(',') if args.sub_folders else None

    try:
        summary = build_fasta(
            args.pdb_path, fasta_path, n_workers = args.workers, sub_folders = sub_folders,
            max_failed_files = args.max_failed_files,
        )
    except SearchDbBuildError as e:
        print(f'ERROR: {e}', file = sys.stderr)
        return 1
    print(summary.format(), flush = True)

    if args.index:
        from structman.base_utils.base_utils import create_mmseqs_index
        tmp_folder = args.mmseqs_tmp or os.path.join(os.path.abspath(args.out), 'mmseqs_tmp')
        create_mmseqs_index(FASTA_NAME, os.path.abspath(args.out), tmp_folder, dbtype = 1, mmseqs_bin = args.mmseqs)
        print(f'MMseqs2 database: {fasta_path}{SEARCH_DB_SUFFIX}')

    return 0


if __name__ == "__main__":
    # Run the importable module rather than __main__: the workers pickle their results as
    # instances of PartialResult, which the parent can only resolve under the module's real name.
    from structman.scripts import createPdbAssemblyDb
    sys.exit(createPdbAssemblyDb.cli())
