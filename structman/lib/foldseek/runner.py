"""LoLalign on an explicit list of (query chain, target chain) pairs.

The queries (and the targets that are in no persistent DB) go into a foldseek DB built per run from
their mmCIF files (stage_structures, build_structure_db); the other targets are taken from the
persistent DBs of createFoldseekDbs (lookup_keys, create_subdb). The pairs are handed to
`foldseek lolalign` as a prefilter result DB (tsv2db), so no prefilter decides which pairs get aligned.

Entries are named after the staged files: structure k is written as s<k>.cif[.gz], and
createdb --chain-name-mode 1 names its chains s<k>_<chain> (chain = auth_asym_id, our chain
names, also the 'A-2' of symmetry copies). Our structure ids contain '_' and '-', so they are
kept out of the names.

foldseek residues are the residues with a CA of the first altloc, numbered 1..n per chain;
our contigs (Parse_Data) are all observed residues in label_seq_id order. contig_map
connects the two.
"""

import os
import re
import shutil
import time

import numpy as np
import ray
from numba import njit

from structman.base_utils.base_utils import calculate_chunksizes, reset_logger_for_remotes
from structman.base_utils.ray_utils import parallel_db_access
from structman.lib import globalAlignment
from structman.lib import structure_source
from structman.lib.foldseek import binary, query_units

ENTRY_NAME = re.compile(r'^s([0-9]+)_(.+)$')
UNIT_ENTRY_NAME = re.compile(r'^u([0-9]+)_(.+)$')

CONVERTALIS_COLUMNS = ('query', 'target', 'qstart', 'tstart', 'cigar', 'evalue', 'prob', 'lddt', 'alntmscore')

# LoLalign allocates four float matrices of L x L per thread, L being the longest chain of
# the query and target DBs (tmalign.cpp, LoLAlign constructor).
LOLALIGN_BYTES_PER_SQUARED_LENGTH = 16
DB_LOAD_MODE_MMAP = 2

# Structures fetched together while staging: the SQL models of a batch come in one select per
# table, under the select lock.
STAGE_BATCH_SIZE = 200


# ---------------------------------------------------------------------------------------------
# Staging the structure files

def _stage_chunk_body(config, folder: str, items: list[tuple]) -> tuple[list, list]:
    """items: (key, file stem, structure id, (first, last contig) to crop to or None); writes
    <stem>.cif[.gz] and returns the keys staged and the keys without structure."""
    staged: list = []
    missing: list = []
    for start in range(0, len(items), STAGE_BATCH_SIZE):
        batch = items[start:start + STAGE_BATCH_SIZE]
        try:
            sources = structure_source.mmcif_sources(sorted({item[2] for item in batch}), config)
        except Exception:
            # One structure at a time, to lose only the one that fails.
            sources = {}
            for structure_id in {item[2] for item in batch}:
                try:
                    sources[structure_id] = structure_source.mmcif_source(structure_id, config)
                except Exception as err:
                    config.errorlog.add_warning(f'LoLalign staging: no mmCIF for {structure_id}: {err}')
        for key, stem, structure_id, crop in batch:
            source = sources.get(structure_id)
            if source is None:
                missing.append(key)
                continue
            if crop is not None:
                # Only the models of model_conversion are cropped (query_units.crop_model_cif).
                text = source.text if source.path is None else structure_source._read_text(source.path)
                with open(os.path.join(folder, f'{stem}.cif'), 'w') as f:
                    f.write(query_units.crop_model_cif(text, *crop))
            elif source.path is not None:
                suffix = '.cif.gz' if source.path.endswith('.gz') else '.cif'
                os.symlink(os.path.abspath(source.path), os.path.join(folder, f'{stem}{suffix}'))
            else:
                with open(os.path.join(folder, f'{stem}.cif'), 'w') as f:
                    f.write(source.text)
            staged.append(key)
    return staged, missing


def _stage_order(config, structure_id: str) -> tuple[str, str, str]:
    # Models of the same SQL table next to each other, so a chunk needs few selects.
    from structman.lib.database import afdb_retrieval
    return afdb_retrieval.model_db_key(structure_id, config) or ('', '', structure_id)


@ray.remote(max_calls = 1)
def _stage_chunk(config, folder, items):
    reset_logger_for_remotes(config)
    return _stage_chunk_body(config, folder, items)


def _stage_items(items: list[tuple], folder: str, config, config_ref = None) -> tuple[list, list]:
    """Model structures come from SQL (structure_source.mmcif_sources), hence the ray tasks."""
    os.makedirs(folder, exist_ok = True)
    items = sorted(items, key = lambda item: _stage_order(config, item[2]))
    if parallel_db_access(config) and config.proc_n > 1 and len(items) > 1:
        n_chunks = min(config.proc_n, len(items))
        small, big, n_small, n_big = calculate_chunksizes(n_chunks, len(items))
        chunks = []
        start = 0
        for size in [big] * n_big + [small] * n_small:
            if size > 0:
                chunks.append(items[start:start + size])
                start += size
        if config_ref is None:
            config_ref = ray.put(config)
        results = ray.get([_stage_chunk.remote(config_ref, folder, chunk) for chunk in chunks])
    else:
        results = [_stage_chunk_body(config, folder, items)]
    staged: list = []
    missing: list = []
    for chunk_staged, chunk_missing in results:
        staged.extend(chunk_staged)
        missing.extend(chunk_missing)
    return staged, missing


def stage_structures(structure_ids: list[str], folder: str, config, config_ref = None) -> tuple[dict[int, str], list[str]]:
    """Writes the mmCIF of every structure into folder as s<k>.cif[.gz] (a symlink where the
    file exists locally); returns k -> structure id of the staged ones and the missing ids."""
    staged, missing = _stage_items([(k, f's{k}', structure_id, None) for k, structure_id in enumerate(structure_ids)],
                                   folder, config, config_ref)
    return {k: structure_ids[k] for k in staged}, [structure_ids[k] for k in missing]


def stage_units(units: list, folder: str, config, config_ref = None) -> tuple[set[int], list[int]]:
    """Writes every query unit (query_units.QueryUnit) into folder as u<unit id>.cif[.gz], cropped
    to its contig range; returns the unit ids staged and those without structure."""
    staged, missing = _stage_items(
        [(unit.unit_id, unit.entry_stem, unit.structure_id, (unit.start, unit.end) if unit.cropped else None) for unit in units],
        folder, config, config_ref)
    return set(staged), missing


# ---------------------------------------------------------------------------------------------
# The foldseek DB

def build_structure_db(config, structure_folder: str, db_path: str) -> None:
    binary.run(config, ['createdb', structure_folder, db_path, '--chain-name-mode', '1',
                        '--threads', max(1, config.proc_n), '-v', '1'])


def read_sequences(config, db_path: str) -> dict[str, str]:
    """Entry name -> the entry's amino acid sequence."""
    fasta_path = f'{db_path}.fasta'
    binary.run(config, ['convert2fasta', db_path, fasta_path, '-v', '1'])
    sequences: dict[str, list[str]] = {}
    name = None
    with open(fasta_path) as f:
        for line in f:
            if line.startswith('>'):
                # The header is the entry name followed by the structure's title.
                name = line[1:].split(maxsplit = 1)[0]
                sequences[name] = []
            elif name is not None:
                sequences[name].append(line.strip())
    return {name: ''.join(parts) for name, parts in sequences.items()}


def read_entries(config, db_path: str) -> dict[str, tuple[int, str]]:
    """Entry name -> (foldseek key, the entry's amino acid sequence)."""
    sequences = read_sequences(config, db_path)
    entries: dict[str, tuple[int, str]] = {}
    with open(f'{db_path}.lookup') as f:
        for line in f:
            words = line.rstrip('\n').split('\t')
            if len(words) < 2 or words[1] not in sequences:
                continue
            entries[words[1]] = (int(words[0]), sequences[words[1]])
    return entries


def lookup_keys(db_path: str, names: set[str]) -> dict[str, int]:
    """name -> foldseek key for the names that are entries of the DB. Reads the whole .lookup (19M
    lines for the AlphaFold monomers: seconds once in the page cache), keeping only the names asked for."""
    wanted = {name.encode() for name in names}
    keys: dict[str, int] = {}
    with open(f'{db_path}.lookup', 'rb') as f:
        for line in f:
            key, name, _ = line.split(b'\t', 2)
            if name in wanted:
                keys[name.decode()] = int(key)
    return keys


def create_subdb(config, keys, db_path: str, sub_path: str) -> None:
    """The entries of keys as a DB of their own, linked to the data of db_path (--subdb-mode 1)."""
    key_file = f'{sub_path}_keys.txt'
    np.savetxt(key_file, np.unique(np.asarray(list(keys), dtype = np.int64)), fmt = '%d')
    _create_subdb(config, key_file, db_path, sub_path)


def parse_entry_name(name: str) -> tuple[int, str] | None:
    """s<k>_<chain> -> (k, chain)."""
    match = ENTRY_NAME.match(name)
    if match is None:
        return None
    return int(match.group(1)), match.group(2)


def parse_unit_entry_name(name: str) -> tuple[int, str] | None:
    """u<unit id>_<chain> -> (unit id, chain)."""
    match = UNIT_ENTRY_NAME.match(name)
    if match is None:
        return None
    return int(match.group(1)), match.group(2)


def unit_contig_map(entry_seq: str, unit, model_seq: str, aligner_class = None) -> np.ndarray | None:
    """foldseek residue index of a staged unit -> contig of the unit's whole model, or -1."""
    mapping = contig_map(entry_seq, model_seq[unit.start - 1:unit.end], aligner_class)
    if mapping is None:
        return None
    return np.where(mapping > 0, mapping + (unit.start - 1), -1).astype(np.int32)


def contig_map(entry_seq: str, template_seq: str, aligner_class = None) -> np.ndarray | None:
    """foldseek residue index (1-based, slot 0 unused) -> contig of Parse_Data, or -1.

    The two are the same chain: foldseek leaves out the residues without a CA, so it is the
    identity unless such a residue exists (or a modified residue got a different letter), and
    then a sequence alignment of the two is exact up to runs of identical residues.
    None if the two do not fit together at all.
    """
    if entry_seq == template_seq:
        return np.arange(len(entry_seq) + 1, dtype = np.int32)
    if aligner_class is None:
        aligner_class = globalAlignment.init_bp_aligner_class()
    try:
        entry_aln, template_aln = globalAlignment.call_biopython_alignment(entry_seq, template_seq, aligner_class = aligner_class)
    except ValueError:
        return None
    mapping = np.full(len(entry_seq) + 1, -1, dtype = np.int32)
    entry_n = 0
    template_n = 0
    identical = 0
    for entry_char, template_char in zip(entry_aln, template_aln):
        if entry_char != '-':
            entry_n += 1
        if template_char != '-':
            template_n += 1
        if entry_char != '-' and template_char != '-':
            mapping[entry_n] = template_n
            identical += entry_char == template_char
    # The same chain: nearly every residue foldseek kept is in Parse_Data with its letter.
    if identical < 0.9 * len(entry_seq):
        return None
    return mapping


# ---------------------------------------------------------------------------------------------
# LoLalign

def cigar_pairs(cigar: str, qstart: int, tstart: int) -> tuple[np.ndarray, np.ndarray]:
    """The aligned residue pairs (1-based foldseek indices) of a convertalis cigar.

    M advances both, I only the query, D only the target (checked against qaln/taln of
    foldseek 463739e).
    """
    return _cigar_pairs_kernel(np.frombuffer(cigar.encode('ascii'), dtype = np.uint8), qstart, tstart)


@njit(cache = True)
def _cigar_pairs_kernel(cigar: np.ndarray, qstart: int, tstart: int) -> tuple[np.ndarray, np.ndarray]:
    # Two passes over the cigar bytes: the number of matched pairs, then the pairs.
    n_pairs = 0
    count = 0
    for char in cigar:
        if 48 <= char <= 57:
            count = count * 10 + char - 48
            continue
        if char == 77:              # M
            n_pairs += max(count, 1)
        count = 0
    q_indices = np.empty(n_pairs, dtype = np.int32)
    t_indices = np.empty(n_pairs, dtype = np.int32)
    qi = qstart
    ti = tstart
    n = 0
    count = 0
    for char in cigar:
        if 48 <= char <= 57:
            count = count * 10 + char - 48
            continue
        if count == 0:
            count = 1
        if char == 77:              # M
            for offset in range(count):
                q_indices[n] = qi + offset
                t_indices[n] = ti + offset
                n += 1
            qi += count
            ti += count
        elif char == 73:            # I
            qi += count
        elif char == 68:            # D
            ti += count
        count = 0
    return q_indices, t_indices


def length_bins(pair_lengths: np.ndarray, edges: list[int]) -> np.ndarray:
    """Bin index per pair by max(query length, target length)."""
    return np.searchsorted(np.array(sorted(edges), dtype = np.int64), pair_lengths, side = 'left')


def threads_for_length(config, max_length: int) -> int:
    memory_gb = config.foldseek_memory_gb if config.foldseek_memory_gb > 0 else 0.5 * config.gigs_of_ram
    per_thread = LOLALIGN_BYTES_PER_SQUARED_LENGTH * float(max_length + 1) ** 2
    return int(max(1, min(config.proc_n, (memory_gb * 1024 ** 3) // per_thread)))


def _create_subdb(config, key_file: str, db_path: str, sub_path: str) -> None:
    for suffix in ('', '_ss', '_ca', '_h'):
        binary.run(config, ['createsubdb', key_file, f'{db_path}{suffix}', f'{sub_path}{suffix}', '--subdb-mode', '1', '-v', '1'])


def run_lolalign(
        config,
        query_db: str,
        target_db: str,
        pairs: np.ndarray,
        query_lengths: dict[int, int],
        target_lengths: dict[int, int],
        work_folder: str,
        tag: str = '') -> list[str]:
    """LoLalign of the (query key, target key) pairs, the keys of query_db and of target_db (the
    same DB or a persistent one of createFoldseekDbs).

    Pairs go into length bins (config.lolalign_length_bins) with DBs of their own entries
    each, so the per-thread matrices of a bin are sized by its own longest chain and a few
    giant chains do not limit the threads of everything else. Returns the convertalis TSVs.
    """
    if len(pairs) == 0:
        return []
    lengths = np.array([max(query_lengths[int(q)], target_lengths[int(t)]) for q, t in pairs.tolist()], dtype = np.int64)
    bins = length_bins(lengths, config.lolalign_length_bins)
    outputs = []
    for bin_nr in np.unique(bins).tolist():
        timer = binary.StepTimer()
        in_bin = bins == bin_nr
        bin_pairs = pairs[in_bin]
        max_length = int(lengths[in_bin].max())
        threads = threads_for_length(config, max_length)
        prefix = os.path.join(work_folder, f'bin{tag}{bin_nr}')

        if query_db == target_db:
            query_sub = target_sub = f'{prefix}_db'
            create_subdb(config, bin_pairs.ravel(), query_db, query_sub)
        else:
            query_sub = f'{prefix}_query_db'
            target_sub = f'{prefix}_target_db'
            create_subdb(config, bin_pairs[:, 0], query_db, query_sub)
            create_subdb(config, bin_pairs[:, 1], target_db, target_sub)
        timer.lap('createsubdb')

        # tsv2db makes one entry per run of equal first column values, so sorted by query.
        order = np.lexsort((bin_pairs[:, 1], bin_pairs[:, 0]))
        pair_file = f'{prefix}_pairs.tsv'
        with open(pair_file, 'w') as f:
            for q, t in bin_pairs[order].tolist():
                f.write(f'{q}\t{t}\t0\t0\n')
        pref_db = f'{prefix}_pref'
        binary.run(config, ['tsv2db', pair_file, pref_db, '--output-dbtype', '7', '-v', '1'])
        timer.lap('pair DB')

        n_targets = len(np.unique(bin_pairs[:, 1]))
        if config.verbosity >= 3:
            config.logger.info(f'LoLalign bin {tag}{bin_nr}: {len(bin_pairs)} pairs, {n_targets} target chains, longest {max_length}, '
                               f'{threads} threads')
        aln_db = f'{prefix}_aln'
        # mmap: the default load mode reads far more than the entries of a bin when they link into a
        # persistent DB (10 s instead of 0.3 s for 50 AlphaFold entries, same alignments).
        binary.run(config, ['lolalign', query_sub, target_sub, pref_db, aln_db, '-a',
                            '--lolalign-multidomain', config.lolalign_multidomain,
                            '--db-load-mode', DB_LOAD_MODE_MMAP, '--threads', threads, '-v', '1'])
        timer.lap('lolalign')
        out_tsv = f'{prefix}_aln.tsv'
        binary.run(config, ['convertalis', query_sub, target_sub, aln_db, out_tsv,
                            '--format-output', ','.join(CONVERTALIS_COLUMNS), '--db-load-mode', DB_LOAD_MODE_MMAP,
                            '--threads', max(1, config.proc_n), '-v', '1'])
        timer.lap('convertalis')
        if config.verbosity >= 3:
            config.logger.info(f'LoLalign bin {tag}{bin_nr} took {timer.summary()}')
        outputs.append(out_tsv)
    return outputs


def read_lolalign_rows(path: str):
    """Yields (query name, target name, qstart, tstart, cigar, (lol score, prob, lddt, alntmscore))."""
    with open(path) as f:
        for line in f:
            words = line.rstrip('\n').split('\t')
            if len(words) < len(CONVERTALIS_COLUMNS):
                continue
            yield words[0], words[1], int(words[2]), int(words[3]), words[4], tuple(float(value) for value in words[5:9])


def aligned_contigs(cigar: str, qstart: int, tstart: int, q_map: np.ndarray, t_map: np.ndarray) -> tuple[np.ndarray, np.ndarray]:
    """The aligned pairs of a cigar as contigs, through the contig maps (contig_map) of both
    entries; pairs outside a map or on a residue without contig (-1) are left out."""
    return _aligned_contigs_kernel(np.frombuffer(cigar.encode('ascii'), dtype = np.uint8), qstart, tstart, q_map, t_map)


@njit(cache = True)
def _aligned_contigs_kernel(cigar: np.ndarray, qstart: int, tstart: int, q_map: np.ndarray,
                            t_map: np.ndarray) -> tuple[np.ndarray, np.ndarray]:
    q_indices, t_indices = _cigar_pairs_kernel(cigar, qstart, tstart)
    q_contigs = np.empty(len(q_indices), dtype = np.int32)
    t_contigs = np.empty(len(q_indices), dtype = np.int32)
    n = 0
    for i in range(len(q_indices)):
        qi = q_indices[i]
        ti = t_indices[i]
        if qi >= len(q_map) or ti >= len(t_map) or q_map[qi] <= 0 or t_map[ti] <= 0:
            continue
        q_contigs[n] = q_map[qi]
        t_contigs[n] = t_map[ti]
        n += 1
    return q_contigs[:n].copy(), t_contigs[:n].copy()


def remove_work_folder(config, folder: str) -> None:
    # Kept for inspection at debug verbosity.
    if config.verbosity >= 6:
        config.logger.info(f'LoLalign work folder kept: {folder}')
        return
    shutil.rmtree(folder, ignore_errors = True)
