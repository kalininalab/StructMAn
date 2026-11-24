"""Flat numpy stores of the LoLalign stage, shared with the alignment tasks by one ray.put each.

A dict of small arrays would be pickled into every task that gets it; these NamedTuples of
plain arrays are mapped from the object store without a copy, like the ragged stores of
base_utils.build_ragged_int_store.
"""

from typing import NamedTuple

import numpy as np

# Columns of PairStore.scores, as convertalis reports them for a LoLalign result.
SCORE_COLUMNS = ('lol_score', 'prob', 'lddt', 'alntmscore')


def pair_key(query_structure_db_id: int, target_structure_db_id: int) -> int:
    # The query is a query unit id (foldseek.query_units); internal structure db ids
    # (100 * Structure_Id + db_nr) stay far below 2**32.
    return (int(query_structure_db_id) << 32) | int(target_structure_db_id)


class PairStore(NamedTuple):
    """The structural alignments of (query unit, hit) pairs, as aligned residue contigs (the query
    side in the numbering of the unit's whole model).

    Row i is the pair keys[i] (pair_key, sorted); its aligned contigs (1-based, as
    sub_infos holds them) are q_contigs/t_contigs[offsets[i]:offsets[i+1]], collinear and
    increasing in both.
    """
    keys: np.ndarray        # int64
    offsets: np.ndarray     # int64, len(keys) + 1
    q_contigs: np.ndarray   # int32
    t_contigs: np.ndarray   # int32
    scores: np.ndarray      # float32, (len(keys), len(SCORE_COLUMNS))


def build_pair_store(rows: list[tuple[int, int, np.ndarray, np.ndarray, tuple[float, ...]]]) -> PairStore:
    """rows: (query structure db id, target structure db id, q contigs, t contigs, scores)."""
    keys = np.array([pair_key(q, t) for q, t, *_ in rows], dtype = np.int64)
    order = np.argsort(keys, kind = 'stable')
    keys = keys[order]
    offsets = np.zeros(len(rows) + 1, dtype = np.int64)
    q_parts = []
    t_parts = []
    scores = np.empty((len(rows), len(SCORE_COLUMNS)), dtype = np.float32)
    for row_nr, index in enumerate(order.tolist()):
        _, _, q_contigs, t_contigs, row_scores = rows[index]
        offsets[row_nr + 1] = offsets[row_nr] + len(q_contigs)
        q_parts.append(q_contigs)
        t_parts.append(t_contigs)
        scores[row_nr] = row_scores
    if rows:
        q_all = np.concatenate(q_parts).astype(np.int32, copy = False)
        t_all = np.concatenate(t_parts).astype(np.int32, copy = False)
    else:
        q_all = np.empty(0, dtype = np.int32)
        t_all = np.empty(0, dtype = np.int32)
    return PairStore(keys, offsets, q_all, t_all, scores)


def lookup_pair(store: PairStore, query_structure_db_id: int, target_structure_db_id: int):
    """(q contigs, t contigs, scores) of the pair, None if it has no structural alignment."""
    key = pair_key(query_structure_db_id, target_structure_db_id)
    index = int(np.searchsorted(store.keys, key))
    if index == len(store.keys) or store.keys[index] != key:
        return None
    start, end = store.offsets[index], store.offsets[index + 1]
    return store.q_contigs[start:end], store.t_contigs[start:end], store.scores[index]


class QueryUnitStore(NamedTuple):
    """Per protein (by its database id, sorted) its query units (foldseek.query_units).

    Row i: units unit_ids[unit_offsets[i]:unit_offsets[i+1]], the structure db ids of the units'
    sources (the hits that keep the sequence alignment: a unit's own source, a homology model's
    templates) unit_sources[source_offsets[i]:source_offsets[i+1]], and per position (layout of
    sub_infos, slot 0 unused) unit_of_pos/contig_of_pos[pos_offsets[i]:pos_offsets[i+1]].
    """
    prot_db_ids: np.ndarray     # int64
    unit_offsets: np.ndarray    # int64
    unit_ids: np.ndarray        # int64
    source_offsets: np.ndarray  # int64
    unit_sources: np.ndarray    # int64 (0 for a source that is no hit)
    pos_offsets: np.ndarray     # int64
    unit_of_pos: np.ndarray     # int32
    contig_of_pos: np.ndarray   # int32


def build_query_unit_store(entries: dict[int, object]) -> QueryUnitStore:
    """entries: protein db id -> query_units.ProteinQuery."""
    prot_db_ids = np.array(sorted(entries), dtype = np.int64)
    unit_offsets = np.zeros(len(prot_db_ids) + 1, dtype = np.int64)
    source_offsets = np.zeros(len(prot_db_ids) + 1, dtype = np.int64)
    pos_offsets = np.zeros(len(prot_db_ids) + 1, dtype = np.int64)
    unit_ids, unit_sources, unit_of_pos, contig_of_pos = [], [], [], []
    for row_nr, prot_db_id in enumerate(prot_db_ids.tolist()):
        query = entries[prot_db_id]
        unit_offsets[row_nr + 1] = unit_offsets[row_nr] + len(query.unit_ids)
        source_offsets[row_nr + 1] = source_offsets[row_nr] + len(query.unit_sources)
        pos_offsets[row_nr + 1] = pos_offsets[row_nr] + len(query.unit_of_pos)
        unit_ids.extend(query.unit_ids)
        unit_sources.extend(query.unit_sources)
        unit_of_pos.append(query.unit_of_pos)
        contig_of_pos.append(query.contig_of_pos)
    empty = np.empty(0, dtype = np.int32)
    return QueryUnitStore(
        prot_db_ids, unit_offsets, np.array(unit_ids, dtype = np.int64),
        source_offsets, np.array(unit_sources, dtype = np.int64),
        pos_offsets,
        np.concatenate(unit_of_pos).astype(np.int32, copy = False) if unit_of_pos else empty,
        np.concatenate(contig_of_pos).astype(np.int32, copy = False) if contig_of_pos else empty)


def lookup_query_units(store: QueryUnitStore, prot_db_id: int):
    """(unit ids, unit sources, unit_of_pos, contig_of_pos) of the protein, None if it has no units."""
    index = int(np.searchsorted(store.prot_db_ids, prot_db_id))
    if index == len(store.prot_db_ids) or store.prot_db_ids[index] != prot_db_id:
        return None
    units = slice(store.unit_offsets[index], store.unit_offsets[index + 1])
    sources = slice(store.source_offsets[index], store.source_offsets[index + 1])
    positions = slice(store.pos_offsets[index], store.pos_offsets[index + 1])
    return store.unit_ids[units], store.unit_sources[sources], store.unit_of_pos[positions], store.contig_of_pos[positions]
