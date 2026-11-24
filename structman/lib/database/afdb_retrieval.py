import gzip

from structman.base_utils.base_utils import alphafold_model_id_to_db_key, decode_zstd, create_mmseqs_index
from structman.lib.database.database_core_functions import select
from structman.base_utils.config_class import Config
from structman.scripts.createPdbBaDb import parseSequences, great_seq_map_to_fasta

def get_afdb_data(model_id: str, config: Config, columns_tuple: list[str]):
    if model_id.startswith('afdb_hetero_'):
        model_id = model_id[12:]
        db_name = config.afdb_hetero
    elif model_id.startswith('afdb_homo_'):
        model_id = model_id[10:]
        db_name = config.afdb_homo
    else:
        db_name = config.afdb

    afdb_id, main_db, chunk_id = alphafold_model_id_to_db_key(model_id)
    if main_db:
        subdb = 'main'
    else:
        subdb = 'collab'
    table_name = f'AFDB_{subdb}_{chunk_id}'

    if config.verbosity >= 6:
        config.logger.info(f'get_afdb_data: {model_id=} {columns_tuple=} {afdb_id=} {table_name=}')

    try:
        results = select(config, columns_tuple, table_name, equals_rows={'ID':afdb_id}, db_name=db_name, locked=True)
    except (NameError, BaseException) as err:
        config.errorlog.add_warning(f'Could not retrieve {afdb_id=} from AFDB, {err=} {model_id=} {columns_tuple=} {afdb_id=} {table_name=}')
        return None
    
    if len(results) == 0:
        config.errorlog.add_warning(f'Could not retrieve {afdb_id=} from AFDB, {len(results)==0=} {model_id=} {columns_tuple=} {afdb_id=} {table_name=}')
        return None

    pages = []
    for i in range(len(columns_tuple)//2):
        try:
            data, compr_type = results[0][(i*2):(i*2)+2]
        except ValueError as err: 
            raise ValueError(f'{err=} {columns_tuple=} {results=}')

        if compr_type == 0:
            page = gzip.decompress(data)
        elif compr_type == 1:
            page = decode_zstd(data)
        else:
            page = data
        pages.append(page)
    if len(pages) == 1:
        return pages[0]
    return pages

def get_afdb_structure(model_id: str, config: Config):
    columns = ['Structure_data', 'Sd_compr_type']
    return get_afdb_data(model_id, config, columns)

def get_afdb_msa(model_id: str, config: Config):
    columns = ['MSA_data', 'Md_compr_type']
    return get_afdb_data(model_id, config, columns)

def get_afdb_rin_and_cent(model_id: str, config: Config):
    columns = ['RIN_data', 'Rd_compr_type', 'Centralities_data', 'Cd_compr_type', 'In_out_flow_data', 'Iod_compr_type']
    return get_afdb_data(model_id, config, columns)

# --- the mmCIF model databases --------------------------------------------------------------
#
# Written by structman.scripts.createModelDbs: one SQL database per resource (afdb_mmcif,
# afdb_homo_mmcif, afdb_hetero_mmcif, or the config keys of those names), chunked tables like the
# legacy ones, rows (ID, Version, Structure_cif = zstd mmCIF, RIN = rin_engine.storage document,
# Sequences, Source_stamp, Engine, Error). The search DBs name the models 'AF-<ID>' (monomers) and
# '<ID>' with the prefix 'afdb_homo_' / 'afdb_hetero_' added at search time (dimers).

_MODEL_PREFIXES = (('afdb_homo_', 'afdb_homo'), ('afdb_hetero_', 'afdb_hetero'), ('AF-', 'afdb'))


def model_database_name(resource: str, config: Config) -> str | None:
    """The SQL database of an mmCIF model resource ('afdb', 'afdb_homo', 'afdb_hetero'):
    the config key <resource>_mmcif, or the legacy database name + '_mmcif' (the naming rule
    of createModelDbs._sql_target); None when neither is configured."""
    legacy = getattr(config, resource, None)
    return getattr(config, f'{resource}_mmcif', None) or (f'{legacy}_mmcif' if legacy else None)


def model_db_key(structure_id: str, config: Config) -> tuple[str, str, str] | None:
    """(SQL database, table, ID) of a model of the mmCIF model databases; None for other ids or
    when the resource is not configured."""
    from structman.scripts import createModelDbs

    for prefix, resource in _MODEL_PREFIXES:
        if structure_id.startswith(prefix):
            model_id = structure_id[len(prefix):]
            break
    else:
        return None

    database = model_database_name(resource, config)
    if not database:
        return None
    if resource == 'afdb':
        table = createModelDbs.monomer_table(model_id)
    else:
        table = createModelDbs.dimer_table(model_id)
    return database, table, model_id


# The model reads (get_model_row, get_model_mmcifs) wait for slots of their own instead of the
# one select_lock: hundreds of workers each fetching a model per structure queued up behind that
# single lock, ~1.25 s per select in a 255-core structural analysis.
MODEL_SELECT_LOCK = 'model_select_lock.lock'


def model_select_slots(config: Config) -> int:
    """How many model selects may run at once: config.model_select_sql_connections, or with 0
    the policy of the model DB build (createModelDbs.MAX_SQL_CONNECTIONS and a quarter of the
    server's max_connections at most)."""
    from structman.scripts import createModelDbs

    configured = getattr(config, 'model_select_sql_connections', 0) or 0
    if configured > 0:
        return configured
    server = getattr(config, 'max_connections', None) or 40
    return max(1, min(createModelDbs.MAX_SQL_CONNECTIONS, server // 4))


def get_model_row(structure_id: str, config: Config, columns: list[str]) -> list | None:
    key = model_db_key(structure_id, config)
    if key is None:
        return None
    database, table, model_id = key
    try:
        results = select(config, columns, table, equals_rows={'ID': model_id}, db_name=database, locked=True,
                         db_lock=MODEL_SELECT_LOCK, lock_slots=model_select_slots(config))
    except BaseException as err:
        config.errorlog.add_warning(f'Could not retrieve {model_id=} ({structure_id=}) from {database}.{table}: {err=}')
        return None
    if len(results) == 0:
        config.errorlog.add_warning(f'{structure_id=} ({model_id=}) is not in {database}.{table}')
        return None
    return results[0]


def model_fragments(accession: str, config: Config) -> list[tuple[str, int, str]]:
    """All AlphaFold fragments of a UniProt accession in the afdb mmCIF model database, as
    (structure id, fragment number, sequence of chain A), by fragment number.

    AFDB splits proteins over 2700 residues into fragments F1, F2, ...; their SQL ids may carry the
    '-F1' that disect_filename appends to short ids (Q8WZ42-F2-F1), see
    foldseek.query_units.parse_fragment_id.
    """
    import json
    from structman.scripts import createModelDbs
    from structman.lib.foldseek import query_units

    database = model_database_name('afdb', config)
    if not database:
        return []
    table = createModelDbs.monomer_table(f'{accession}-F1')
    fragments = []
    try:
        db, cursor = config.getDB(db_name = database)
        try:
            cursor.execute(f'SELECT ID, Sequences FROM `{table}` WHERE ID LIKE %s AND Error IS NULL', (f'{accession}-F%',))
            rows = cursor.fetchall()
        finally:
            db.close()
    except BaseException as err:
        config.errorlog.add_warning(f'Could not retrieve the fragments of {accession} from {database}.{table}: {err=}')
        return []
    for model_id, sequences in rows:
        parsed = query_units.parse_fragment_id(model_id)
        if parsed is None or parsed[0] != accession:
            continue
        sequence = json.loads(sequences or '{}').get('A')
        if sequence:
            fragments.append((f'AF-{model_id}', parsed[1], sequence))
    fragments.sort(key = lambda fragment: fragment[1])
    return fragments


def get_model_mmcif(structure_id: str, config: Config) -> str | None:
    """The mmCIF text of a model of the mmCIF model databases."""
    row = get_model_row(structure_id, config, ['Structure_cif'])
    if row is None or row[0] is None:
        return None
    return decode_zstd(row[0]).decode('utf-8', errors='replace')


def get_model_mmcif_and_rin(structure_id: str, config: Config) -> tuple[str, bytes | None] | None:
    """get_model_mmcif and the model's stored RIN (still encoded, None if it has none) in one
    select."""
    row = get_model_row(structure_id, config, ['Structure_cif', 'RIN'])
    if row is None or row[0] is None:
        return None
    return decode_zstd(row[0]).decode('utf-8', errors='replace'), row[1]


def get_model_mmcifs(structure_ids: list[str], config: Config) -> dict[str, str]:
    """get_model_mmcif for many models: one select per SQL table instead of one per model, which
    matters because every select waits for the select lock. Models that cannot be found are left
    out (with a warning)."""
    by_table: dict[tuple[str, str], dict[str, str]] = {}
    for structure_id in structure_ids:
        key = model_db_key(structure_id, config)
        if key is not None:
            database, table, model_id = key
            by_table.setdefault((database, table), {})[model_id] = structure_id
    texts: dict[str, str] = {}
    for (database, table), structure_id_of in by_table.items():
        try:
            results = select(config, ['ID', 'Structure_cif'], table, in_rows={'ID': list(structure_id_of)},
                             db_name=database, locked=True, db_lock=MODEL_SELECT_LOCK,
                             lock_slots=model_select_slots(config))
        except BaseException as err:
            config.errorlog.add_warning(f'Could not retrieve {len(structure_id_of)} models from {database}.{table}: {err=}')
            continue
        for model_id, encoded in results:
            if encoded is not None and model_id in structure_id_of:
                texts[structure_id_of[model_id]] = decode_zstd(encoded).decode('utf-8', errors='replace')
    n_missing = sum(1 for structure_id in structure_ids if structure_id not in texts)
    if n_missing:
        config.errorlog.add_warning(f'{n_missing} of {len(structure_ids)} models not in the mmCIF model databases')
    return texts


def get_model_rin(structure_id: str, config: Config) -> dict | None:
    """The RIN document (rin_engine.storage) of a model of the mmCIF model databases."""
    row = get_model_row(structure_id, config, ['RIN'])
    if row is None or row[0] is None:
        return None
    from structman.lib.rin_engine import storage
    return storage.decode(row[0])


def get_single_sequence(config: Config, prot_db_id: int):
    columns = ['Sequence']
    results = select(config, columns, 'Protein', equals_rows={'Protein_Id':prot_db_id})
    return results[0][0]

def afdb_create_mmseqs_index(config: Config, db_name: str, mmseqs_fasta_path: str):
    db, cursor = config.getDB(server_connection=True, db_name=db_name)
    cursor.execute(f"SHOW TABLES FROM {db_name}")
    
    tables = []

    for row in cursor.fetchall():
        tables.append(row[0])
        
    db.close()

    great_seq_map = {}

    for table_name in tables:
        columns_tuple = ['ID', 'Structure_data', 'Sd_compr_type']
        results = select(config, columns_tuple, table_name, db_name=db_name)

        for row in results:
            afdb_id, data, compr_type = row
            if compr_type == 0:
                page = gzip.decompress(data)
            elif compr_type == 1:
                page = decode_zstd(data)
            else:
                continue

            seqs = parseSequences(page.decode())

            for chain in seqs:
                seq = seqs[chain]
                if len(seq) > 10:
                    if seq not in great_seq_map:
                        great_seq_map[seq] = [(afdb_id, chain)]
                    else:
                        great_seq_map[seq].append((afdb_id, chain))

    great_seq_map_to_fasta(great_seq_map, mmseqs_fasta_path)

    search_db_base_path = mmseqs_fasta_path.rsplit('/',1)[0]

    create_mmseqs_index(mmseqs_fasta_path, search_db_base_path, config.mmseqs_tmp_folder)