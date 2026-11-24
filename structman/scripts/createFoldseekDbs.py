"""foldseek databases of the structure resources, the targets of the hit expansion
(structman.lib.foldseek.expansion).

    pdb             the PDB assemblies of the local mirror, the chains of the MMseqs2 search DB
                    (one instance per deposited chain, see createPdbAssemblyDb); needs
                    `structman update search_db` first
    afdb            the AlphaFold monomers of the SQL database afdb_mmcif (createModelDbs)
    afdb_homo       the AlphaFold homodimers of afdb_homo_mmcif
    afdb_hetero     the AlphaFold heterodimers of afdb_hetero_mmcif
    complex_models  the complex models of <complex_model_db_path>_mmcif

Every database lives in a folder of its own, <dirname(mmseqs2_db_path)>/foldseek/<name>/, as
<name>_foldseek_db (+ its foldseek index). It is built next to it in <name>.building and swapped in
when complete, so a failed build leaves the old one in place. A build is always a full one.

structman update rebuilds a foldseek DB whenever the same run rebuilds its source (pdb and search_db
the PDB one, the model DB keywords theirs; no_foldseek turns that off), so the two stay in step; a
foldseek DB older than the MMseqs2 search DB of its resource is reported as stale (stale_dbs).

Entry names: foldseek names an entry <file name>_<chain>. The PDB files keep their mirror names
(1a04-assembly2_B); the models are written as <structure id>.cif.gz, the ids the runtime uses
(AF-P12345-F1_A, afdb_homo_<id>_B), so entry_chain_id maps every name back to (structure id, chain).

The SQL resources are exported in shards: the rows of a table go into tar files of SHARD_MODELS
models (foldseek reads .cif.gz members of a tar), each tar becomes a foldseek DB, and the shard DBs
are concatenated in one pass at the end (merge_dbs).
"""

import gzip
import io
import multiprocessing
import os
import re
import shutil
import tarfile
import time
from collections import Counter
from concurrent.futures import ProcessPoolExecutor, as_completed
from dataclasses import dataclass

from structman.lib import mmcifParser

RESOURCES = ('pdb', 'afdb', 'afdb_homo', 'afdb_hetero', 'complex_models')
SQL_RESOURCES = ('afdb', 'afdb_homo', 'afdb_hetero')
# The names of createModelDbs.SEARCH_DB_NAMES, so the foldseek and MMseqs2 DBs of a resource match.
DB_NAMES = {'pdb': 'pdb_assemblies', 'afdb': 'afdb_mmcif', 'afdb_homo': 'afdb_homo_mmcif',
            'afdb_hetero': 'afdb_hetero_mmcif', 'complex_models': 'complex_model_db_mmcif'}
# Runtime structure id = prefix + SQL ID (search_id in createModelDbs, id_add in MMseqs2.MODEL_SEARCH_DBS).
STRUCTURE_ID_PREFIX = {'afdb': 'AF-', 'afdb_homo': 'afdb_homo_', 'afdb_hetero': 'afdb_hetero_'}
FOLDER_NAME = 'foldseek'
DB_SUFFIX = '_foldseek_db'
# The four parts of a foldseek structure DB.
DB_COMPONENTS = ('', '_ss', '_ca', '_h')

SHARD_MODELS = 200_000
SQL_PAGE_ROWS = 2000
MP_START_METHOD = 'forkserver'

PDB_ENTRY_RE = re.compile(r'^(?P<pdb>[0-9][a-z0-9]{3}|pdb_[0-9a-z]{8})-assembly(?P<nr>[1-9][0-9]*)_(?P<chain>.+)$')


class FoldseekDbBuildError(RuntimeError):
    pass


# ---------------------------------------------------------------------------------------------
# Paths and names, shared with the runtime

def foldseek_db_folder(mmseqs2_db_path: str) -> str:
    return os.path.join(os.path.dirname(os.path.abspath(mmseqs2_db_path)), FOLDER_NAME)


def foldseek_db_path(mmseqs2_db_path: str, resource: str) -> str:
    name = DB_NAMES[resource]
    return os.path.join(foldseek_db_folder(mmseqs2_db_path), name, f'{name}{DB_SUFFIX}')


def foldseek_db_paths(config) -> dict[str, str]:
    """resource -> foldseek DB, for the resources whose DB has been built."""
    if not getattr(config, 'mmseqs2_db_path', None):
        return {}
    paths = {}
    for resource in RESOURCES:
        path = foldseek_db_path(config.mmseqs2_db_path, resource)
        if os.path.isfile(f'{path}.dbtype'):
            paths[resource] = path
    return paths


def source_search_db_path(mmseqs2_db_path: str, resource: str) -> str:
    """The MMseqs2 search DB of the same structures (createPdbAssemblyDb, createModelDbs write it
    whenever they change them), next to mmseqs2_db_path under the same name."""
    return os.path.join(os.path.dirname(os.path.abspath(mmseqs2_db_path)), f'{DB_NAMES[resource]}_mmseqs2_search_db')


def stale_dbs(config) -> dict[str, str]:
    """resource -> its MMseqs2 search DB, for the built foldseek DBs older than that search DB:
    their structures were updated since (structman update <resource> rebuilds both)."""
    stale = {}
    for resource, path in foldseek_db_paths(config).items():
        source = source_search_db_path(config.mmseqs2_db_path, resource)
        if os.path.isfile(source) and os.path.getmtime(source) > os.path.getmtime(path):
            stale[resource] = source
    return stale


def entry_chain_id(resource: str, name: str) -> tuple[str, str] | None:
    """(structure id, chain) of a foldseek entry name of the resource's DB; None if foreign."""
    if resource == 'pdb':
        match = PDB_ENTRY_RE.match(name)
        if match is None:
            return None
        return mmcifParser.make_assembly_id(match.group('pdb'), int(match.group('nr'))), match.group('chain')
    # Chain names never contain '_' (mmcifParser.is_valid_chain_name), structure ids may.
    structure_id, separator, chain = name.rpartition('_')
    if not separator or not structure_id or not chain:
        return None
    return structure_id, chain


def entry_name(resource: str, structure_id: str, chain: str) -> str:
    """The foldseek entry name of a chain in the resource's DB (the inverse of entry_chain_id)."""
    if resource == 'pdb':
        return pdb_entry_name(mmcifParser.make_chain_id(structure_id, chain))
    return f'{structure_id}_{chain}'


def pdb_entry_name(chain_id: str) -> str:
    """'1A04-2:B' -> '1a04-assembly2_B', the foldseek name of an assembly chain of the mirror."""
    structure_id, chain = mmcifParser.split_chain_id(chain_id)
    pdb_id, assembly_nr = mmcifParser.split_assembly_id(structure_id)
    return f'{pdb_id.lower()}-assembly{assembly_nr}_{chain}'


# ---------------------------------------------------------------------------------------------
# foldseek DB files

def read_lookup(db_path: str) -> list[tuple[int, str]]:
    entries = []
    with open(f'{db_path}.lookup') as f:
        for line in f:
            words = line.rstrip('\n').split('\t')
            if len(words) >= 2:
                entries.append((int(words[0]), words[1]))
    return entries


def create_subdb(config, keys: list[int], db_path: str, sub_path: str, work_folder: str) -> None:
    """The entries of keys, copied (not linked: the source is deleted) for every DB component."""
    from structman.lib.foldseek import binary
    key_file = os.path.join(work_folder, f'{os.path.basename(sub_path)}.keys')
    with open(key_file, 'w') as f:
        for key in sorted(keys):
            f.write(f'{key}\n')
    for suffix in DB_COMPONENTS:
        binary.run(config, ['createsubdb', key_file, f'{db_path}{suffix}', f'{sub_path}{suffix}', '--subdb-mode', '0', '-v', '1'])
    # createsubdb links the source's whole .lookup; the subset gets its own (keys are kept).
    kept = set(keys)
    lookup_path = f'{sub_path}.lookup'
    if os.path.lexists(lookup_path):
        os.remove(lookup_path)
    with open(lookup_path, 'w') as f:
        for key, name in read_lookup(db_path):
            if key in kept:
                f.write(f'{key}\t{name}\t0\n')


def _index_rows(index_path: str):
    with open(index_path) as f:
        for line in f:
            key, offset, length = line.rstrip('\n').split('\t')
            yield int(key), int(offset), int(length)


def merge_dbs(shard_paths: list[str], out_path: str) -> int:
    """Concatenates foldseek DBs whose keys are 0..n-1 each into one, keys shifted to stay unique.

    One pass over the data, unlike pairwise `foldseek concatdbs`, which would rewrite the growing
    database once per shard. Returns the number of entries.
    """
    key_shifts = []
    shift = 0
    for shard in shard_paths:
        key_shifts.append(shift)
        keys = [key for key, _, _ in _index_rows(f'{shard}.index')]
        shift += (max(keys) + 1) if keys else 0

    for suffix in DB_COMPONENTS:
        with open(f'{out_path}{suffix}', 'wb') as data_out, open(f'{out_path}{suffix}.index', 'w') as index_out:
            byte_shift = 0
            for shard, key_shift in zip(shard_paths, key_shifts):
                data_size = os.path.getsize(f'{shard}{suffix}')
                for key, offset, length in _index_rows(f'{shard}{suffix}.index'):
                    if offset + length > data_size:
                        # A DB split over several data files (<db>.0, <db>.1, ...) is not mergeable here.
                        raise FoldseekDbBuildError(f'{shard}{suffix}: entry {key} lies beyond its data file')
                    index_out.write(f'{key + key_shift}\t{offset + byte_shift}\t{length}\n')
                with open(f'{shard}{suffix}', 'rb') as data_in:
                    shutil.copyfileobj(data_in, data_out, length = 1 << 24)
                byte_shift += data_size
        if shard_paths:
            shutil.copyfile(f'{shard_paths[0]}{suffix}.dbtype', f'{out_path}{suffix}.dbtype')

    with open(f'{out_path}.lookup', 'w') as lookup_out:
        for shard_nr, (shard, key_shift) in enumerate(zip(shard_paths, key_shifts)):
            for key, name in read_lookup(shard):
                lookup_out.write(f'{key + key_shift}\t{name}\t{shard_nr}\n')
    return shift


def materialize_links(folder: str) -> int:
    """foldseek links files of other DBs absolutely: createsubdb its .lookup/.source to the source
    DB (in the work folder, removed after the build), createindex <db>_ss_h to <db>_h (in the
    building folder, renamed by swap_in). Links into the folder itself become relative, all others
    are replaced by copies. Returns the number of links handled."""
    folder = os.path.abspath(folder)
    handled = 0
    for name in os.listdir(folder):
        path = os.path.join(folder, name)
        if not os.path.islink(path):
            continue
        target = os.path.realpath(path)
        if not os.path.exists(target):
            raise FoldseekDbBuildError(f'{path} links to the missing {target}')
        os.remove(path)
        if os.path.dirname(target) == folder:
            os.symlink(os.path.basename(target), path)
        else:
            shutil.copyfile(target, path)
        handled += 1
    return handled


def swap_in(building_folder: str, final_folder: str) -> None:
    """Replaces final_folder by building_folder; the old database is removed only afterwards."""
    old_folder = f'{final_folder}.old'
    if os.path.isdir(old_folder):
        shutil.rmtree(old_folder)
    if os.path.isdir(final_folder):
        os.rename(final_folder, old_folder)
    os.rename(building_folder, final_folder)
    if os.path.isdir(old_folder):
        shutil.rmtree(old_folder)


def create_index(config, db_path: str) -> None:
    import tempfile
    from structman.lib.foldseek import binary
    tmp = tempfile.mkdtemp(prefix = 'foldseek_createindex_', dir = config.mmseqs_tmp_folder)
    try:
        binary.run(config, ['createindex', db_path, tmp, '--threads', max(1, config.proc_n), '-v', '1'])
    finally:
        shutil.rmtree(tmp, ignore_errors = True)


# ---------------------------------------------------------------------------------------------
# The resources

def build_pdb(config, db_path: str, work_folder: str, counters: Counter) -> None:
    """All assembly files of the mirror, reduced to the chains of the MMseqs2 search DB."""
    from structman.lib.foldseek import binary
    from structman.scripts import createPdbAssemblyDb

    _, fasta_path, _ = createPdbAssemblyDb.search_db_paths(config.mmseqs2_db_path)
    wanted = set()
    with open(fasta_path) as f:
        for line in f:
            if line.startswith('>'):
                for chain_id in line[1:].strip().split(','):
                    wanted.add(pdb_entry_name(chain_id))
    counters['chains in the MMseqs2 DB'] = len(wanted)

    full_db = os.path.join(work_folder, 'all_chains')
    binary.run(config, ['createdb', mmcifParser.assembly_divided_folder(config.pdb_path), full_db,
                        '--file-include', r'assembly[0-9]+\.cif\.gz$', '--chain-name-mode', '1',
                        '--threads', max(1, config.proc_n), '-v', '1'])
    entries = read_lookup(full_db)
    counters['chains read by foldseek'] = len(entries)
    keys = [key for key, name in entries if name in wanted]
    counters['chains kept'] = len(keys)
    # The full DB stays in the work folder, which build() removes.
    create_subdb(config, keys, full_db, db_path, work_folder)


def build_complex_models(config, db_path: str, work_folder: str, counters: Counter) -> None:
    from structman.lib.foldseek import binary
    from structman.lib import structure_source
    folder = structure_source.complex_model_mmcif_folder(config)
    binary.run(config, ['createdb', folder, db_path, '--file-include', r'\.cif\.gz$', '--chain-name-mode', '1',
                        '--threads', max(1, config.proc_n), '-v', '1'])
    counters['chains'] = len(read_lookup(db_path))


@dataclass
class ExportJob:
    resource: str
    table: str
    work_folder: str
    config_values: dict
    threads: int


def _sql_target(config_values: dict, resource: str):
    from structman.scripts import createModelDbs

    class _Config:
        pass
    config = _Config()
    for key, value in config_values.items():
        setattr(config, key, value)
    return createModelDbs._sql_target(config, resource)


class ShardWriter:
    """Writes models into a tar of .cif.gz as they come and turns every full tar into a foldseek DB."""

    def __init__(self, job: ExportJob, counters: Counter):
        self.job = job
        self.counters = counters
        self.shards: list[str] = []
        self.tar = None
        self.n_members = 0

    def _stem(self) -> str:
        return os.path.join(self.job.work_folder, f'{self.job.table}_{len(self.shards)}')

    def add(self, structure_id: str, text: bytes) -> None:
        if self.tar is None:
            self.tar = tarfile.open(f'{self._stem()}.tar', 'w')
            self.n_members = 0
        data = gzip.compress(text, compresslevel = 1)
        info = tarfile.TarInfo(f'{structure_id}.cif.gz')
        info.size = len(data)
        self.tar.addfile(info, io.BytesIO(data))
        self.n_members += 1
        if self.n_members >= SHARD_MODELS:
            self.flush()

    def flush(self) -> None:
        if self.tar is None:
            return
        from structman.lib.foldseek import binary

        class _RunConfig:
            verbosity = 0
            foldseek_path = self.job.config_values.get('foldseek_path')
        stem = self._stem()
        tar_path = self.tar.name
        self.tar.close()
        self.tar = None
        try:
            binary.run(_RunConfig, ['createdb', tar_path, stem, '--chain-name-mode', '1', '--threads', self.job.threads, '-v', '1'])
        finally:
            os.remove(tar_path)
        self.shards.append(stem)
        self.counters['shards'] += 1


def export_table(job: ExportJob) -> tuple[list[str], Counter]:
    """The models of one SQL table as foldseek shard DBs, read page by page along the primary key."""
    import zstandard
    from structman.scripts import createModelDbs

    counters = Counter()
    target = _sql_target(job.config_values, job.resource)
    prefix = STRUCTURE_ID_PREFIX[job.resource]
    decompressor = zstandard.ZstdDecompressor()
    writer = ShardWriter(job, counters)
    placeholder = target.placeholder
    last_id = ''
    while True:
        def page(after = last_id):
            connection = target.connect()
            try:
                cursor = connection.cursor()
                cursor.execute(f'SELECT ID, Structure_cif FROM `{job.table}` WHERE Error IS NULL AND ID > {placeholder} '
                               f'ORDER BY ID LIMIT {SQL_PAGE_ROWS}', (after,))
                return cursor.fetchall()
            finally:
                connection.close()
        with createModelDbs.sql_slot():
            rows = createModelDbs.with_sql_retries(page)
        if not rows:
            break
        for model_id, blob in rows:
            last_id = model_id
            if blob is None:
                counters['without structure'] += 1
                continue
            writer.add(f'{prefix}{model_id}', decompressor.stream_reader(io.BytesIO(blob)).read())
            counters['models'] += 1
    writer.flush()
    return writer.shards, counters


def build_sql_resource(config, resource: str, db_path: str, work_folder: str, counters: Counter) -> None:
    from structman.scripts import createModelDbs

    target = createModelDbs._sql_target(config, resource)
    connection = target.connect()
    try:
        tables = target.tables(connection.cursor())
    finally:
        connection.close()
    if not tables:
        raise FoldseekDbBuildError(f'The SQL database {target.database} has no model tables; build it first (structman update {DB_NAMES[resource]})')

    n_workers = max(1, min(config.proc_n, len(tables), createModelDbs.sql_connection_limit(config, config.proc_n)))
    config_values = {key: getattr(config, key, None) for key in (
        'db_address', 'db_user_name', 'db_password', 'afdb', 'afdb_homo', 'afdb_hetero',
        'afdb_mmcif', 'afdb_homo_mmcif', 'afdb_hetero_mmcif', 'foldseek_path')}
    threads = max(1, config.proc_n // n_workers)
    jobs = [ExportJob(resource, table, work_folder, config_values, threads) for table in tables]

    shards_of_table: dict[str, list[str]] = {}
    context = multiprocessing.get_context(MP_START_METHOD)
    sql_slots = context.BoundedSemaphore(n_workers)
    with ProcessPoolExecutor(max_workers = n_workers, mp_context = context,
                             initializer = createModelDbs._init_worker, initargs = (sql_slots,)) as executor:
        futures = {executor.submit(export_table, job): job.table for job in jobs}
        for future in as_completed(futures):
            shards, table_counters = future.result()
            shards_of_table[futures[future]] = shards
            counters.update(table_counters)
            print(f'  {futures[future]}: {table_counters["models"]} models', flush = True)

    shard_paths = [shard for table in tables for shard in shards_of_table.get(table, [])]
    counters['chains'] = merge_dbs(shard_paths, db_path)
    for shard in shard_paths:
        for suffix in DB_COMPONENTS:
            for extension in ('', '.index', '.dbtype', '.lookup', '.source'):
                path = f'{shard}{suffix}{extension}'
                if os.path.exists(path):
                    os.remove(path)


# ---------------------------------------------------------------------------------------------
# Entry points

def preflight(config, resources: list[str]) -> None:
    from structman.lib.foldseek import binary
    from structman.scripts import createModelDbs, createPdbAssemblyDb

    for resource in resources:
        if resource not in RESOURCES:
            raise FoldseekDbBuildError(f'Unknown foldseek DB resource {resource}')
    if binary.foldseek_binary(config) is None:
        raise FoldseekDbBuildError(f'No foldseek binary at foldseek_path={getattr(config, "foldseek_path", None)!r}')
    if not config.mmseqs2_db_path:
        raise FoldseekDbBuildError('mmseqs2_db_path is not set in the config (the foldseek DBs go next to it)')
    if not config.mmseqs_tmp_folder:
        raise FoldseekDbBuildError('mmseqs_tmp_folder is not set in the config')
    parent = os.path.dirname(foldseek_db_folder(config.mmseqs2_db_path))
    if not os.access(parent, os.W_OK):
        raise FoldseekDbBuildError(f'No write permission for {parent}')
    if 'pdb' in resources:
        _, fasta_path, _ = createPdbAssemblyDb.search_db_paths(config.mmseqs2_db_path)
        if not os.path.isfile(fasta_path):
            raise FoldseekDbBuildError(f'{fasta_path} is missing; build the PDB search DB first (structman update search_db)')
        if not os.path.isdir(mmcifParser.assembly_divided_folder(config.pdb_path)):
            raise FoldseekDbBuildError(f'There is no mmCIF assembly folder below {config.pdb_path}')
    if 'complex_models' in resources:
        from structman.lib import structure_source
        if not config.complex_model_db_path or not os.path.isdir(structure_source.complex_model_mmcif_folder(config)):
            raise FoldseekDbBuildError('The mmCIF complex models are missing; build them first (structman update complex_model_db_mmcif)')
    for resource in resources:
        if resource in SQL_RESOURCES:
            try:
                createModelDbs._sql_target(config, resource).check_server(need_database = True)
            except createModelDbs.ModelDbBuildError as e:
                raise FoldseekDbBuildError(str(e))


BUILDERS = {'pdb': build_pdb, 'complex_models': build_complex_models}


def build(config, resources: list[str], index: bool = True) -> dict[str, Counter]:
    """Builds the foldseek DBs of the resources; returns their counters."""
    summaries = {}
    for resource in resources:
        t0 = time.time()
        final_path = foldseek_db_path(config.mmseqs2_db_path, resource)
        final_folder = os.path.dirname(final_path)
        building_folder = f'{final_folder}.building'
        if os.path.isdir(building_folder):
            shutil.rmtree(building_folder)
        os.makedirs(building_folder)
        building_path = os.path.join(building_folder, os.path.basename(final_path))
        work_folder = os.path.join(config.mmseqs_tmp_folder, f'foldseek_db_{resource}_{os.getpid()}')
        os.makedirs(work_folder, exist_ok = True)
        counters = Counter()
        print(f'Building the foldseek DB of {resource} ...', flush = True)
        try:
            if resource in SQL_RESOURCES:
                build_sql_resource(config, resource, building_path, work_folder, counters)
            else:
                BUILDERS[resource](config, building_path, work_folder, counters)
            if index:
                create_index(config, building_path)
            # Before the work folder goes and the building folder gets renamed.
            materialize_links(building_folder)
            swap_in(building_folder, final_folder)
        except BaseException:
            shutil.rmtree(building_folder, ignore_errors = True)
            raise
        finally:
            shutil.rmtree(work_folder, ignore_errors = True)
        counters['seconds'] = int(time.time() - t0)
        summaries[resource] = counters
        print(f'foldseek DB of {resource} written to {final_path}: {dict(counters)}', flush = True)
    return summaries
