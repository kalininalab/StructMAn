"""The model resources as mmCIF with RINs of structman.lib.rin_engine.

Four resources, all PDB format models today:

    afdb            AlphaFold DB monomers, files below config.path_to_model_db
                    (<ac[-2:]>/<ac[-4:]>/AF-<id>-model_vN.pdb.{gz,zst}); UniProt and collaboration
                    models, the newest version of each
    afdb_homo       AlphaFold homodimers, read from the legacy SQL database config.afdb_homo
    afdb_hetero     AlphaFold heterodimers, read from config.afdb_hetero
    complex_models  Cong lab human PPI models, files below config.complex_model_db_path

Each model is converted (model_conversion.pdb_to_mmcif) and gets a RIN (rin_engine.compute_rin).
The three AlphaFold resources go into new SQL databases next to the legacy ones (name + '_mmcif',
or config keys afdb_mmcif / afdb_homo_mmcif / afdb_hetero_mmcif), tables chunked like the legacy
ones:

    ID varchar(64) PK, Version, Structure_cif (zstd mmCIF), RIN (.rin.zst document),
    Sequences (JSON chain -> one letter sequence), Source_stamp, Engine, Error

The complex models go to files: <complex_model_db_path>_mmcif/<A[-2:]>/<A[-4:-2]>/<id>.cif.gz and
<id>.rin.zst, with a manifest. A model is recomputed when its source stamp or the engine version
changed; failed ones only with retry_failed. Afterwards the search FASTA of the resource,
<dirname(mmseqs2_db_path)>/<SEARCH_DB_NAMES[resource]>_mmseqs2, is written from the stored sequences
(ids <model id>:<chain>, identical chains of one model share a record) and indexed.

The legacy databases, files and search DBs are not touched.

    python -m structman.scripts.createModelDbs --resource complex_models --source DIR --out DIR [-n N]
"""

import argparse
import gzip
import io
import json
import multiprocessing
import os
import signal
import sys
import time
import traceback
from collections import Counter
from contextlib import contextmanager
from concurrent.futures import FIRST_COMPLETED, ProcessPoolExecutor, wait
from concurrent.futures.process import BrokenProcessPool
from dataclasses import dataclass

# if running as script, add local structman package to path
if __name__ == "__main__":
    sys.path.insert(0, os.path.dirname(os.path.dirname(os.path.dirname(os.path.abspath(os.path.realpath(__file__))))))

import msgpack
import zstandard

RESOURCES = ('afdb', 'afdb_homo', 'afdb_hetero', 'complex_models')
SQL_RESOURCES = ('afdb', 'afdb_homo', 'afdb_hetero')
# <name>_mmseqs2 (FASTA) and <name>_mmseqs2_search_db next to mmseqs2_db_path; the keywords of
# 'structman update' are the same names.
SEARCH_DB_NAMES = {'afdb': 'afdb_mmcif', 'afdb_homo': 'afdb_homo_mmcif', 'afdb_hetero': 'afdb_hetero_mmcif',
                   'complex_models': 'complex_model_db_mmcif'}
MODEL_TIMEOUT_SECONDS = 1800
BATCH_MODELS = 500
SQL_MAX_BATCH_BYTES = 8 * 2**20
MANIFEST_NAME = 'manifest.msgpack.zst'
MAX_LOGGED_ERRORS = 50
MIN_SEQUENCE_LENGTH = 11
MP_START_METHOD = 'forkserver'
# SQL connections the workers may hold at once, whatever -n is: the server is shared (wibi-guardian
# allows 75 in total) and 255 workers each opening one ran it out. A quarter of the server's
# max_connections at most; the config key model_dbs_sql_connections overrides it.
MAX_SQL_CONNECTIONS = 16
# 'Too many connections' (another client took them), lost connections, lock waits and deadlocks:
# waited out with backoff. A write is a REPLACE of whole rows, so repeating it is safe.
TRANSIENT_SQL_ERRORS = frozenset((1040, 1203, 1205, 1213, 2002, 2003, 2006, 2013))
SQL_RETRIES = 12
SQL_MAX_BACKOFF_SECONDS = 30.0


class ModelDbBuildError(RuntimeError):
    pass


# ---------------------------------------------------------------------------------------------
# Ids and tables, as the legacy AFDB loader (updateAlphafoldModelDB) lays them out

def _topfolder_chunk(topfolder_id: str) -> str:
    a, b = topfolder_id[0], topfolder_id[1]
    if a.isdigit():
        return f'{a}{(int(b) // 2) * 2}' if b.isdigit() else f'{a}_'
    return f'_{b}' if b.isdigit() else '__'


def monomer_table(afdb_id: str) -> str:
    """'P12345-F1' -> AFDB_main_<chunk>, collaboration ids (no '-') -> AFDB_collab_<chunk>."""
    kind = 'main' if '-' in afdb_id else 'collab'
    accession = afdb_id.split('-')[0]
    return f'AFDB_{kind}_{_topfolder_chunk(accession[-2:])}'


def dimer_table(model_id: str) -> str:
    return f'AFDB_main_{model_id[-2:]}'


def search_id(resource: str, model_id: str) -> str:
    # AlphaFold monomers keep the AF- prefix the runtime recognises them by; the dimer ids get
    # their prefix (afdb_homo_ / afdb_hetero_) at search time, as before.
    return f'AF-{model_id}' if resource == 'afdb' else model_id


# ---------------------------------------------------------------------------------------------
# SQL targets (MySQL in production, SQLite in the tests)

@dataclass
class SqlTarget:
    database: str
    host: str | None = None
    user: str | None = None
    password: str | None = None
    sqlite_path: str | None = None

    @property
    def placeholder(self) -> str:
        return '?' if self.sqlite_path else '%s'

    def connect_once(self):
        if self.sqlite_path:
            import sqlite3
            return sqlite3.connect(self.sqlite_path, timeout = 120)
        from structman.base_utils import mysql_driver
        return mysql_driver.connect(host = self.host, user = self.user, password = self.password, database = self.database)

    def connect(self):
        """A connection, waiting out a full server (other clients) and network hiccups."""
        return with_sql_retries(self.connect_once)

    def check_server(self, need_database: bool) -> None:
        """Raises ModelDbBuildError when the server (or with need_database the database) is not reachable."""
        try:
            if self.sqlite_path or need_database:
                self.connect_once().close()
            else:
                from structman.base_utils import mysql_driver
                mysql_driver.connect(host = self.host, user = self.user, password = self.password).close()
        except Exception as e:
            raise ModelDbBuildError(f'Cannot connect to the SQL database {self.database if need_database else self.host}: {e}')

    def create_database(self):
        if self.sqlite_path:
            return
        from structman.base_utils import mysql_driver
        db = mysql_driver.connect(host = self.host, user = self.user, password = self.password)
        try:
            db.cursor().execute(f'CREATE DATABASE IF NOT EXISTS `{self.database}`')
            db.commit()
        finally:
            db.close()

    def tables(self, cursor) -> list[str]:
        if self.sqlite_path:
            cursor.execute("SELECT name FROM sqlite_master WHERE type = 'table' AND name LIKE 'AFDB_%'")
        else:
            cursor.execute("SHOW TABLES LIKE 'AFDB\\_%'")
        return sorted(row[0] for row in cursor.fetchall())

    def ensure_table(self, cursor, table: str) -> None:
        tail = '' if self.sqlite_path else ' ENGINE=InnoDB DEFAULT CHARSET=utf8mb4'
        cursor.execute(
            f'CREATE TABLE IF NOT EXISTS `{table}` ('
            '`ID` varchar(64) NOT NULL PRIMARY KEY, `Version` tinyint NOT NULL, '
            '`Structure_cif` longblob, `RIN` longblob, `Sequences` mediumtext, '
            '`Source_stamp` varchar(64) NOT NULL, `Engine` varchar(16) NOT NULL, `Error` varchar(255) DEFAULT NULL'
            f'){tail}'
        )


def _is_transient(error: BaseException) -> bool:
    args = getattr(error, 'args', ())
    return bool(args) and isinstance(args[0], int) and args[0] in TRANSIENT_SQL_ERRORS


def with_sql_retries(action):
    """action(), repeated with backoff while it fails with a transient SQL error."""
    for attempt in range(SQL_RETRIES):
        try:
            return action()
        except Exception as e:
            if not _is_transient(e) or attempt == SQL_RETRIES - 1:
                raise
            time.sleep(min(SQL_MAX_BACKOFF_SECONDS, 0.5 * 2 ** attempt))


# Set in each worker process by _init_worker: a semaphore shared by all workers of the pool.
_SQL_SLOTS = None


def _init_worker(sql_slots) -> None:
    global _SQL_SLOTS
    _SQL_SLOTS = sql_slots


@contextmanager
def sql_slot():
    """Holds one of the pool's SQL connection slots (nothing to hold outside a pool)."""
    if _SQL_SLOTS is None:
        yield
        return
    _SQL_SLOTS.acquire()
    try:
        yield
    finally:
        _SQL_SLOTS.release()


def sql_connection_limit(config, n_workers: int) -> int:
    configured = getattr(config, 'model_dbs_sql_connections', 0) or 0
    if configured > 0:
        return max(1, min(configured, n_workers))
    server = getattr(config, 'max_connections', None) or 40
    return max(1, min(n_workers, MAX_SQL_CONNECTIONS, server // 4))


def _flush_rows(target: SqlTarget, table: str, rows: list) -> None:
    """Writes rows on a connection of their own, opened and closed inside an SQL slot."""
    if not rows:
        return

    def write():
        connection = target.connect()
        try:
            _write_rows(target, connection, table, rows)
        finally:
            connection.close()

    with sql_slot():
        with_sql_retries(write)


def _sql_target(config, resource: str) -> SqlTarget:
    legacy = getattr(config, resource, None)
    name = getattr(config, f'{resource}_mmcif', None) or (f'{legacy}_mmcif' if legacy else None)
    if not name:
        raise ModelDbBuildError(f'Neither {resource}_mmcif nor {resource} is set in the config')
    return SqlTarget(database = name, host = config.db_address, user = config.db_user_name, password = config.db_password)


def _legacy_source(config, resource: str) -> SqlTarget:
    legacy = getattr(config, resource, None)
    if not legacy:
        raise ModelDbBuildError(f'{resource} (the legacy database to read the models from) is not set in the config')
    return SqlTarget(database = legacy, host = config.db_address, user = config.db_user_name, password = config.db_password)


def _existing(target: SqlTarget, cursor, table: str) -> dict:
    try:
        cursor.execute(f'SELECT ID, Source_stamp, Engine, Error FROM `{table}`')
    except Exception:
        return {}
    return {row[0]: (row[1], row[2], row[3] is None) for row in cursor.fetchall()}


def _write_rows(target: SqlTarget, connection, table: str, rows: list) -> None:
    if not rows:
        return
    p = target.placeholder
    sql = (f'REPLACE INTO `{table}` (ID, Version, Structure_cif, RIN, Sequences, Source_stamp, Engine, Error) '
           f'VALUES ({p}, {p}, {p}, {p}, {p}, {p}, {p}, {p})')
    cursor = connection.cursor()
    batch, size = [], 0
    for row in rows:
        batch.append(row)
        size += len(row[2] or b'') + len(row[3] or b'')
        if size >= SQL_MAX_BATCH_BYTES:
            cursor.executemany(sql, batch)
            connection.commit()
            batch, size = [], 0
    if batch:
        cursor.executemany(sql, batch)
        connection.commit()


# ---------------------------------------------------------------------------------------------
# One model

def _decompress(blob: bytes, compression) -> str:
    if compression == 1:
        return zstandard.ZstdDecompressor().stream_reader(io.BytesIO(blob)).read().decode('utf-8', errors = 'replace')
    if compression == 0:
        return gzip.decompress(blob).decode('utf-8', errors = 'replace')
    return blob.decode('utf-8', errors = 'replace')


def _read_file(path: str) -> str:
    with open(path, 'rb') as f:
        blob = f.read()
    return _decompress(blob, 1 if path.endswith('.zst') else 0 if path.endswith('.gz') else None)


def _on_timeout(signum, frame):
    raise TimeoutError('time limit for one model exceeded')


def convert_model(model_id: str, pdb_text: str, source: dict, timeout: int):
    """(zstd mmCIF, RIN document bytes, chains) of one model."""
    from structman.lib import model_conversion, rin_engine
    from structman.lib.rin_engine import storage

    previous = signal.signal(signal.SIGALRM, _on_timeout)
    signal.alarm(max(1, int(timeout)))
    try:
        cif_text, chains = model_conversion.pdb_to_mmcif(pdb_text, model_id)
        document = rin_engine.compute_rin(cif_text = cif_text, structure_id = model_id, source = source)
    finally:
        signal.alarm(0)
        signal.signal(signal.SIGALRM, previous)
    cif = zstandard.ZstdCompressor(level = 10).compress(cif_text.encode())
    return cif, storage.encode(document), chains


# ---------------------------------------------------------------------------------------------
# Worker

def process_job(job: dict) -> dict:
    """Converts the models of one job and writes them to its sink. Never raises for a model."""
    from structman.lib.rin_engine import ENGINE_VERSION

    timeout = job['timeout']
    results = {'ok': 0, 'failed': [], 'manifest': {}, 'seconds': 0.0}
    started = time.time()

    def items():
        if job['source'] == 'files':
            for model_id, version, stamp, path in job['items']:
                try:
                    yield model_id, version, stamp, _read_file(path), None
                except Exception as e:
                    yield model_id, version, stamp, None, f'{type(e).__name__}: {e}'
        else:
            source = job['source_target']
            p = source.placeholder
            ids = [item[0] for item in job['items']]
            stamps = {item[0]: (item[1], item[2]) for item in job['items']}

            def fetch():
                connection = source.connect()
                try:
                    cursor = connection.cursor()
                    cursor.execute(f'SELECT ID, Structure_data, Sd_compr_type FROM `{job["source_table"]}` '
                                   f'WHERE ID IN ({", ".join([p] * len(ids))})', ids)
                    return {row[0]: (row[1], row[2]) for row in cursor.fetchall()}
                finally:
                    connection.close()

            with sql_slot():
                fetched = with_sql_retries(fetch)
            for model_id in ids:
                version, stamp = stamps[model_id]
                if model_id not in fetched or fetched[model_id][0] is None:
                    yield model_id, version, stamp, None, 'no Structure_data'
                    continue
                try:
                    yield model_id, version, stamp, _decompress(*fetched[model_id]), None
                except Exception as e:
                    yield model_id, version, stamp, None, f'{type(e).__name__}: {e}'

    # Written every SQL_MAX_BATCH_BYTES, so a worker never holds a whole job's structures, each
    # time on a short connection inside an SQL slot (never one held while models are computed).
    rows, row_bytes = [], 0
    for model_id, version, stamp, pdb_text, error in items():
        cif = rin = None
        chains = {}
        if error is None:
            try:
                cif, rin, chains = convert_model(model_id, pdb_text, {'model_id': model_id, 'stamp': stamp}, timeout)
            except Exception as e:
                error = f'{type(e).__name__}: {e}'[:250]
                results['failed'].append((model_id, error, traceback.format_exc(limit = 2)[-800:]))
        else:
            results['failed'].append((model_id, error, ''))
        if error is None:
            results['ok'] += 1

        if job['sink'] == 'sql':
            rows.append((model_id, int(version or 0), cif, rin, json.dumps(chains), stamp, ENGINE_VERSION, error))
            row_bytes += len(cif or b'') + len(rin or b'')
            if row_bytes >= SQL_MAX_BATCH_BYTES:
                _flush_rows(job['target'], job['table'], rows)
                rows, row_bytes = [], 0
        else:
            if error is None:
                stem = os.path.join(job['out_root'], *job['folders'][model_id], model_id)
                os.makedirs(os.path.dirname(stem), exist_ok = True)
                for suffix, payload in (('.cif.gz', gzip.compress(zstandard.ZstdDecompressor().decompress(cif))), ('.rin.zst', rin)):
                    tmp_path = f'{stem}{suffix}.tmp.{os.getpid()}'
                    with open(tmp_path, 'wb') as f:
                        f.write(payload)
                    os.replace(tmp_path, f'{stem}{suffix}')
            results['manifest'][model_id] = {'stamp': stamp, 'version': int(version or 0), 'engine': ENGINE_VERSION,
                                             'ok': error is None, 'chains': chains, 'error': error}

    if job['sink'] == 'sql':
        _flush_rows(job['target'], job['table'], rows)
    results['seconds'] = time.time() - started
    results['n'] = len(job['items'])
    return results


# ---------------------------------------------------------------------------------------------
# Planning: what to compute, per resource

def _due(existing: dict, model_id: str, stamp: str, engine: str, from_scratch: bool, retry_failed: bool) -> bool:
    if from_scratch:
        return True
    entry = existing.get(model_id)
    if entry is None or entry[0] != stamp or entry[1] != engine:
        return True
    return retry_failed and not entry[2]


def _batches(items: list, size: int | None = None):
    size = size or BATCH_MODELS
    for start in range(0, len(items), size):
        yield items[start:start + size]


def monomer_files(path_to_model_db: str):
    """(table, [(afdb_id, version, stamp, path)]) per subfolder, the newest version of every model,
    grouped so that all subfolders of one table come in a row."""
    from structman.base_utils.base_utils import disect_filename

    topfolders = [entry for entry in os.listdir(path_to_model_db)
                  if len(entry) == 2 and os.path.isdir(os.path.join(path_to_model_db, entry))]
    topfolders.sort(key = lambda top: (_topfolder_chunk(top), top))
    for top in topfolders:
        top_path = os.path.join(path_to_model_db, top)
        for sub in sorted(os.listdir(top_path)):
            folder = os.path.join(top_path, sub)
            if not os.path.isdir(folder):
                continue
            newest: dict = {}
            for entry in os.scandir(folder):
                afdb_id, file_type, _, version = disect_filename(entry.name)
                if afdb_id is None or file_type != 0:
                    continue
                if afdb_id not in newest or version > newest[afdb_id][0]:
                    stat = entry.stat()
                    newest[afdb_id] = (version, f'{version}:{stat.st_size}:{stat.st_mtime_ns}', entry.path)
            by_table: dict = {}
            for afdb_id, (version, stamp, path) in sorted(newest.items()):
                by_table.setdefault(monomer_table(afdb_id), []).append((afdb_id, version, stamp, path))
            for table, items in by_table.items():
                yield table, items


def complex_files(complex_model_db_path: str):
    """([(model_id, 0, stamp, path)], folders) per subfolder."""
    for top in sorted(os.listdir(complex_model_db_path)):
        top_path = os.path.join(complex_model_db_path, top)
        if not os.path.isdir(top_path):
            continue
        for sub in sorted(os.listdir(top_path)):
            folder = os.path.join(top_path, sub)
            if not os.path.isdir(folder):
                continue
            items = []
            folders = {}
            for entry in sorted(os.scandir(folder), key = lambda e: e.name):
                if not entry.name.endswith(('.pdb.gz', '.pdb')):
                    continue
                model_id = entry.name[:-7] if entry.name.endswith('.pdb.gz') else entry.name[:-4]
                stat = entry.stat()
                items.append((model_id, 0, f'{stat.st_size}:{stat.st_mtime_ns}', entry.path))
                first = model_id.split('_')[0]
                folders[model_id] = (first[-2:], first[-4:-2])
            if items:
                yield items, folders


def _table_state(target: SqlTarget, table: str) -> dict:
    """Creates the table if needed and returns its rows' (stamp, engine, ok). A connection of its
    own each time: the planner runs for days, a connection held that long gets dropped."""
    connection = target.connect()
    try:
        cursor = connection.cursor()
        target.ensure_table(cursor, table)
        connection.commit()
        return _existing(target, cursor, table)
    finally:
        connection.close()


def _jobs_sql_files(resource, groups, target: SqlTarget, engine, from_scratch, retry_failed, timeout, counters):
    """Jobs for a file source with an SQL sink. The groups come chunk by chunk (main and collab
    tables of a chunk interleaved), so the existing rows are kept for the tables of one chunk."""
    states: dict = {}
    current_chunk = None
    for table, items in groups:
        chunk = table.rsplit('_', 1)[1]
        if chunk != current_chunk:
            states, current_chunk = {}, chunk
        if table not in states:
            states[table] = _table_state(target, table)
        existing = states[table]
        due = [item for item in items if _due(existing, item[0], item[2], engine, from_scratch, retry_failed)]
        counters['up_to_date'] += len(items) - len(due)
        for batch in _batches(due):
            yield {'source': 'files', 'items': batch, 'sink': 'sql', 'target': target, 'table': table, 'timeout': timeout}


def _jobs_sql_sql(source: SqlTarget, target: SqlTarget, engine, from_scratch, retry_failed, timeout, counters):
    """Jobs for the dimer databases: legacy table -> new table of the same name."""
    connection = source.connect()
    try:
        tables = source.tables(connection.cursor())
    finally:
        connection.close()
    for table in tables:
        existing = _table_state(target, table)
        connection = source.connect()
        try:
            cursor = connection.cursor()
            # Version alone: LENGTH(Structure_data) would make the server read every blob.
            cursor.execute(f'SELECT ID, Version FROM `{table}` ORDER BY ID')
            listed = cursor.fetchall()
        finally:
            connection.close()
        items = []
        for model_id, version in listed:
            stamp = f'v{version}'
            if _due(existing, model_id, stamp, engine, from_scratch, retry_failed):
                items.append((model_id, version, stamp))
            else:
                counters['up_to_date'] += 1
        for batch in _batches(items):
            yield {'source': 'sql', 'source_target': source, 'source_table': table, 'items': batch,
                   'sink': 'sql', 'target': target, 'table': table, 'timeout': timeout}


def _jobs_files_files(groups, out_root, manifest, engine, from_scratch, retry_failed, timeout, counters):
    existing = {model_id: (entry['stamp'], entry['engine'], entry['ok']) for model_id, entry in manifest.items()}
    for items, folders in groups:
        due = [item for item in items if _due(existing, item[0], item[2], engine, from_scratch, retry_failed)]
        counters['up_to_date'] += len(items) - len(due)
        for batch in _batches(due):
            yield {'source': 'files', 'items': batch, 'sink': 'files', 'out_root': out_root,
                   'folders': {item[0]: folders[item[0]] for item in batch}, 'timeout': timeout}


# ---------------------------------------------------------------------------------------------
# Running

def _executor(n_workers: int, sql_connections: int | None = None):
    context = multiprocessing.get_context(MP_START_METHOD)
    if MP_START_METHOD == 'forkserver':
        main_module = getattr(getattr(sys.modules.get('__main__'), '__spec__', None), 'name', None)
        context.set_forkserver_preload(['__main__'] + ([__name__] if main_module != __name__ else []))
    sql_slots = context.BoundedSemaphore(sql_connections or n_workers)
    return ProcessPoolExecutor(max_workers = n_workers, mp_context = context, initializer = _init_worker, initargs = (sql_slots,))


def run_jobs(jobs, n_workers: int, on_result, sql_connections: int | None = None) -> None:
    """process_job for every job of the (lazy) iterable; in-process for a single worker.

    sql_connections: how many SQL connections the workers may hold at once.
    """
    if n_workers <= 1:
        for job in jobs:
            on_result(process_job(job))
        return
    jobs = iter(jobs)
    executor = _executor(n_workers, sql_connections)
    pending = set()
    try:
        for job in jobs:
            pending.add(executor.submit(process_job, job))
            if len(pending) >= 2 * n_workers:
                break
        while pending:
            done, pending = wait(pending, return_when = FIRST_COMPLETED)
            for future in done:
                try:
                    on_result(future.result())
                except BrokenProcessPool as e:
                    raise ModelDbBuildError(f'A worker process died ({e}); out of memory? Retry with fewer workers.') from e
                job = next(jobs, None)
                if job is not None:
                    pending.add(executor.submit(process_job, job))
    finally:
        executor.shutdown(wait = True, cancel_futures = True)


def load_manifest(folder: str) -> dict:
    path = os.path.join(folder, MANIFEST_NAME)
    if not os.path.exists(path):
        return {}
    with open(path, 'rb') as f:
        return msgpack.unpackb(zstandard.ZstdDecompressor().decompress(f.read()), raw = False, strict_map_key = False)


def save_manifest(folder: str, manifest: dict) -> None:
    os.makedirs(folder, exist_ok = True)
    path = os.path.join(folder, MANIFEST_NAME)
    tmp_path = f'{path}.tmp.{os.getpid()}'
    with open(tmp_path, 'wb') as f:
        f.write(zstandard.ZstdCompressor(level = 3).compress(msgpack.packb(manifest, use_bin_type = True)))
    os.replace(tmp_path, path)


# ---------------------------------------------------------------------------------------------
# Search FASTA

def _fasta_records(resource: str, rows):
    """FASTA text of (model_id, chains) rows; identical chains of a model share a record."""
    for model_id, chains in rows:
        by_sequence: dict[str, list[str]] = {}
        for chain, seq in chains.items():
            if len(seq) < MIN_SEQUENCE_LENGTH or seq.count('X') == len(seq):
                continue
            by_sequence.setdefault(seq, []).append(chain)
        for seq, chain_list in by_sequence.items():
            header = ','.join(f'{search_id(resource, model_id)}:{chain}' for chain in sorted(chain_list))
            lines = [seq[pos:pos + 80] for pos in range(0, len(seq), 80)]
            yield f'>{header}\n' + '\n'.join(lines) + '\n'


def write_fasta(resource: str, rows, path: str) -> int:
    n = 0
    tmp_path = f'{path}.tmp.{os.getpid()}'
    with open(tmp_path, 'w') as out:
        for record in _fasta_records(resource, rows):
            out.write(record)
            n += 1
    os.replace(tmp_path, path)
    return n


def sql_sequence_rows(target: SqlTarget):
    connection = target.connect()
    try:
        cursor = connection.cursor()
        for table in target.tables(cursor):
            read = connection.cursor()
            read.execute(f'SELECT ID, Sequences FROM `{table}` WHERE Error IS NULL ORDER BY ID')
            while True:
                rows = read.fetchmany(10000)
                if not rows:
                    break
                for model_id, sequences in rows:
                    yield model_id, json.loads(sequences or '{}')
    finally:
        connection.close()


# ---------------------------------------------------------------------------------------------
# Building one resource

def build_resource(resource: str, jobs, n_workers: int, manifest_folder: str | None = None,
                   warn = print, max_failed: int | None = None, sql_connections: int | None = None) -> dict:
    t0 = time.time()
    counters = Counter({'computed': 0, 'ok': 0, 'failed': 0})
    errors = []
    manifest = load_manifest(manifest_folder) if manifest_folder else None
    finished = [0]

    def on_result(result):
        counters['computed'] += result['n']
        counters['ok'] += result['ok']
        counters['failed'] += len(result['failed'])
        errors.extend(result['failed'][:max(0, MAX_LOGGED_ERRORS - len(errors))])
        if manifest is not None:
            manifest.update(result['manifest'])
        finished[0] += 1
        if finished[0] % 200 == 0:
            if manifest is not None:
                save_manifest(manifest_folder, manifest)
            print(f'  {resource}: {counters["computed"]} models computed, {counters["failed"]} failed, {time.time() - t0:.0f}s', flush = True)

    try:
        run_jobs(jobs, n_workers, on_result, sql_connections = sql_connections)
    finally:
        if manifest is not None:
            save_manifest(manifest_folder, manifest)

    for model_id, error, trace in errors[:MAX_LOGGED_ERRORS]:
        warn(f'{resource}: model {model_id} failed: {error}\n{trace}')
    counters['seconds'] = round(time.time() - t0)
    limit = max(25, counters['computed'] // 1000) if max_failed is None else max_failed
    if counters['failed'] > limit:
        raise ModelDbBuildError(f'{resource}: {counters["failed"]} of {counters["computed"]} models failed (limit {limit})')
    return dict(counters)


def build(config, resources: list[str], from_scratch: bool = False, retry_failed: bool = False,
          timeout: int = MODEL_TIMEOUT_SECONDS, index: bool = True) -> dict:
    from structman.lib.rin_engine import ENGINE_VERSION
    from structman.base_utils.base_utils import create_mmseqs_index

    n_workers = max(1, config.proc_n)
    sql_connections = sql_connection_limit(config, n_workers)
    blast_db = os.path.dirname(os.path.abspath(config.mmseqs2_db_path))
    summaries = {}
    for resource in resources:
        counters = Counter()
        uses_sql = resource in SQL_RESOURCES
        print(f'Model DB {resource}: converting to mmCIF and computing RINs with {n_workers} workers'
              + (f', at most {sql_connections} SQL connections at once' if uses_sql else ''), flush = True)
        if resource == 'afdb':
            target = _sql_target(config, resource)
            target.create_database()
            jobs = _jobs_sql_files(resource, monomer_files(config.path_to_model_db), target, ENGINE_VERSION,
                                   from_scratch, retry_failed, timeout, counters)
            summary = build_resource(resource, jobs, n_workers, warn = config.errorlog.add_warning, sql_connections = sql_connections)
            rows = sql_sequence_rows(target)
        elif resource in ('afdb_homo', 'afdb_hetero'):
            source = _legacy_source(config, resource)
            target = _sql_target(config, resource)
            target.create_database()
            jobs = _jobs_sql_sql(source, target, ENGINE_VERSION, from_scratch, retry_failed, timeout, counters)
            summary = build_resource(resource, jobs, n_workers, warn = config.errorlog.add_warning, sql_connections = sql_connections)
            rows = sql_sequence_rows(target)
        elif resource == 'complex_models':
            source_root = config.complex_model_db_path
            out_root = f'{source_root.rstrip("/")}_mmcif'
            manifest = load_manifest(out_root)
            jobs = _jobs_files_files(complex_files(source_root), out_root, manifest, ENGINE_VERSION,
                                     from_scratch, retry_failed, timeout, counters)
            summary = build_resource(resource, jobs, n_workers, manifest_folder = out_root, warn = config.errorlog.add_warning)
            manifest = load_manifest(out_root)
            rows = ((model_id, entry['chains']) for model_id, entry in sorted(manifest.items()) if entry['ok'])
        else:
            raise ModelDbBuildError(f'Unknown model resource {resource}')

        summary['up_to_date'] = counters['up_to_date']
        fasta_name = f'{SEARCH_DB_NAMES[resource]}_mmseqs2'
        summary['fasta_records'] = write_fasta(resource, rows, os.path.join(blast_db, fasta_name))
        if index and summary['fasta_records']:
            create_mmseqs_index(fasta_name, blast_db, config.mmseqs_tmp_folder, dbtype = 1, mmseqs_bin = config.mmseqs2_path or 'mmseqs')
        print(f'Model DB {resource}: {summary}', flush = True)
        summaries[resource] = summary
    return summaries


def preflight(config, resources: list[str]) -> None:
    for resource in resources:
        if resource not in RESOURCES:
            raise ModelDbBuildError(f'Unknown model resource {resource}')
        if resource == 'afdb' and not (config.path_to_model_db and os.path.isdir(config.path_to_model_db)):
            raise ModelDbBuildError(f'path_to_model_db {config.path_to_model_db!r} is not a folder')
        if resource == 'complex_models':
            if not (config.complex_model_db_path and os.path.isdir(config.complex_model_db_path)):
                raise ModelDbBuildError(f'complex_model_db_path {config.complex_model_db_path!r} is not a folder')
            if not os.access(os.path.dirname(os.path.abspath(config.complex_model_db_path.rstrip('/'))), os.W_OK):
                raise ModelDbBuildError(f'No write permission next to {config.complex_model_db_path}')
        if resource in SQL_RESOURCES:
            _sql_target(config, resource).check_server(need_database = False)
            if resource != 'afdb':
                _legacy_source(config, resource).check_server(need_database = True)
    if not config.mmseqs2_db_path:
        raise ModelDbBuildError('mmseqs2_db_path is not set in the config (the search FASTAs go next to it)')
    try:
        import hydride  # noqa: F401
        import voronotalt  # noqa: F401
    except ImportError as e:
        raise ModelDbBuildError(f'The RIN engine needs hydride and voronotalt: {e}')


def cli(argv: list[str] | None = None) -> int:
    """Development runs of the file-based resource without a structman config."""
    parser = argparse.ArgumentParser(description = 'Convert complex models to mmCIF and compute their RINs.')
    parser.add_argument('--source', required = True, help = 'complex model folder (<xx>/<yy>/<id>.pdb.gz)')
    parser.add_argument('--out', required = True)
    parser.add_argument('-n', '--workers', type = int, default = 1)
    parser.add_argument('--fasta', default = None, help = 'also write the search FASTA here')
    parser.add_argument('--from_scratch', action = 'store_true')
    args = parser.parse_args(argv)
    from structman.lib.rin_engine import ENGINE_VERSION
    counters = Counter()
    out = os.path.abspath(args.out)
    manifest = load_manifest(out)
    jobs = _jobs_files_files(complex_files(args.source), out, manifest, ENGINE_VERSION, args.from_scratch, False,
                             MODEL_TIMEOUT_SECONDS, counters)
    try:
        summary = build_resource('complex_models', jobs, args.workers, manifest_folder = out)
    except ModelDbBuildError as e:
        print(f'ERROR: {e}', file = sys.stderr)
        return 1
    summary['up_to_date'] = counters['up_to_date']
    if args.fasta:
        manifest = load_manifest(out)
        summary['fasta_records'] = write_fasta('complex_models', ((m, e['chains']) for m, e in sorted(manifest.items()) if e['ok']), args.fasta)
    print(summary)
    return 0


if __name__ == "__main__":
    from structman.scripts import createModelDbs
    sys.exit(createModelDbs.cli())
