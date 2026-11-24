"""Ranked interacting positions: for every position of a protein the up to
config.position_interaction_max other positions of the same protein that its side chain
interacts with most, directly or through a chain of interactions.

Two stages:

- Annotation (templateFiltering.structuralAnalysis), while the structure's RIN document is in
  memory: per analysed chain a weighted residue graph (chain_graphs_from_document), stored as
  Structure_N.Interaction_Graph_Data. Edge weight = Voronota contact area + count x FAMILY_BONUS
  over the interactions of the residue pair, main chain - main chain interactions left out, and
  scaled by pLDDT in predicted models. The chain's own residues are nodes 0..n-1 (contig - 1).
  Residues of other chains of the same entity (homomer partners, symmetry copies) are folded
  onto the chain's residue with the same label_seq_id, so a contact A:i - B:j counts as i - j.
  Ligands, metals and ions that touch the chain (not the crystallisation additives of
  ligand_consts.BORING_LIGANDS) are virtual nodes a path may pass through, with their contacts
  to folded partner residues and to each other. Other chains take no part.

- Classification (aggregation.para_classify): per protein the graph of its highest-coverage
  structure is merged with the graph of each position's recommended structure, both projected
  onto the protein's positions through their alignments (sub_infos: position -> contig); per
  position pair the stronger edge is kept. From every position a level-wise BFS ranks the others:
  hop level first, then the strength of the strongest shortest-hop path (its weakest edge), then
  sequence distance and position. The first hop only uses interactions in which the start
  residue's side chain takes part (all of them for a residue that has none, like glycine).
  The search stops after the level in which the list fills. Stored as
  Position_N.Interacting_Positions (encode_payload), with internal position ids
  (100 * Position_Id + db_nr).
"""

from __future__ import annotations

from dataclasses import dataclass

import numpy as np
from numba import njit

from structman.base_utils.base_utils import pack, unpack
from structman.lib import structure_source
from structman.lib.rin_engine import constants as C

# Stored with every graph; unpack_chain_graph rejects other formats.
GRAPH_FORMAT = 1
# Stored with every graph. Bump it whenever FAMILY_BONUS, the scaling or the scope rules change:
# graphs are computed once per structure, so a database can hold graphs of several versions.
WEIGHTS_VERSION = '1'
PAYLOAD_FORMAT = 1

# Hop limit of the BFS. Lists fill within a few hops; this only bounds sparse regions.
MAX_HOPS = 12
# How many structures, best coverage first, a protein's base may fall through to when the
# better ones have no graph.
MAX_BASE_CANDIDATES = 4

# Weight of one interaction of a family, in A^2 of contact area. CONTACT itself counts with its
# area. Starting values: a salt bridge or a hydrogen bond outweighs a small contact, stacking
# and disulfides more so; the per atom pair families (hydrophobic, ionic) get less per pair.
_FAMILY_BONUS_BY_NAME = {
    'hbond': 4.0,
    'weak_hbond': 1.0,
    'polar': 1.0,
    'weak_polar': 0.5,
    'ionic': 3.0,
    'pipi_parallel': 8.0,
    'pipi_t': 6.0,
    'pication': 6.0,
    'pihydrogen': 2.0,
    'disulfide': 20.0,
    'metal': 8.0,
    'halogen': 4.0,
    'hydrophobic': 0.5,
}
FAMILY_BONUS = np.zeros(len(C.FAMILY_NAMES), dtype=np.float64)
for _name, _bonus in _FAMILY_BONUS_BY_NAME.items():
    FAMILY_BONUS[C.FAMILY_NAMES.index(_name)] = _bonus
_FAMILY_BONUS_32 = FAMILY_BONUS.astype(np.float32)

# Structures whose RIN node b_factor is a pLDDT. Custom structures are models too, but nothing
# says what their B column holds.
PLDDT_SCALED_KINDS = frozenset((
    structure_source.KIND_AFDB, structure_source.KIND_AFDB_HOMO,
    structure_source.KIND_AFDB_HETERO, structure_source.KIND_COMPLEX_MODEL,
))
FLAG_PLDDT_SCALED = 1

# Kinds of the virtual nodes of a chain graph.
VIRTUAL_BRIDGE = 0      # ligand, metal or ion
VIRTUAL_PARTNER = 1     # residue of a same-entity chain whose label_seq_id the chain lacks
VIRTUAL_UNPARSED = 2    # residue of the chain itself that the parse has no row for

_BRIDGE_KINDS = (C.KIND_LIGAND, C.KIND_METAL, C.KIND_ION)


@dataclass
class ChainGraph:
    """Weighted residue graph of one chain. Nodes 0..n_residues-1 are the chain's contigs 1..n,
    the nodes after them virtual (virtual_kind). Edges are undirected, u < v, sorted, with the
    weights (all, the part in which u's side chain takes part, the same for v)."""
    n_residues: int
    virtual_kind: np.ndarray    # int8 [n virtual]
    edges: np.ndarray           # int32 [E, 2]
    weights: np.ndarray         # float32 [E, 3]
    flags: int = 0
    weights_version: str = WEIGHTS_VERSION

    @property
    def n_nodes(self) -> int:
        return self.n_residues + len(self.virtual_kind)


@dataclass
class InteractingPositions:
    """The decoded Position_N.Interacting_Positions of one position."""
    position_ids: np.ndarray    # int64, internal position ids, best first
    hops: np.ndarray            # uint8, BFS level
    strengths: np.ndarray       # float32, strength of the strongest shortest-hop path
    base_structure: int         # fused Structure db id of the base graph, -1 none
    recommended_structure: int  # fused Structure db id of the merged recommended graph, -1 none


@dataclass
class ProteinNeeds:
    """What para_classify hands over per protein: the positions' ids and the structures whose
    graphs are wanted. Positions are 1..L; index p - 1 of every per-position array."""
    db_nr: int
    value_offset: int           # index of position 1 in its shard's value list
    pos_ids: np.ndarray         # int64 [L], internal position ids
    base_candidates: list       # [(fused id, sub_infos)], best first
    rec_slot: np.ndarray        # int32 [L], index into recs or -1
    recs: list                  # [(fused id, sub_infos)]


# ---------------------------------------------------------------------------------------------
# Structure side


def edge_row_weights(nodes: dict, edges: dict, plddt_scaled: bool) -> tuple[np.ndarray, np.ndarray, np.ndarray]:
    """(weight, side chain of a, side chain of b) per edge row of a RIN document.

    float32 weights and the stored int8 codes: a giant assembly has tens of millions of rows,
    and int64 / float64 copies of the edge columns would cost gigabytes.
    """
    family = np.asarray(edges['family'])
    class_a = np.asarray(edges['class_a'])
    class_b = np.asarray(edges['class_b'])

    weight = np.where(family == C.CONTACT, np.asarray(edges['score'], dtype=np.float32),
                      np.asarray(edges['count'], dtype=np.float32) * _FAMILY_BONUS_32[family])
    weight[(class_a == C.MAIN_CHAIN) & (class_b == C.MAIN_CHAIN)] = 0.0

    if plddt_scaled and len(weight):
        # Documents before b_factor existed have no column; NaN marks atoms without one.
        b_factor = nodes.get('b_factor')
        if b_factor is not None and len(b_factor):
            plddt = np.asarray(b_factor, dtype=np.float32)
            plddt = np.where(np.isnan(plddt), np.float32(100.0), plddt)
            lower = np.minimum(plddt[np.asarray(edges['a'])], plddt[np.asarray(edges['b'])])
            weight *= np.clip(lower / np.float32(100.0), np.float32(0.0), np.float32(1.0))

    return weight, class_a == C.SIDE_CHAIN, class_b == C.SIDE_CHAIN


def bridge_nodes(kinds: np.ndarray, names: np.ndarray) -> np.ndarray:
    """Ligands, metals and ions a path may pass through; crystallisation additives excluded, as
    the RIN profiles (rin._static_partner_categories) and centralities (metrics._graph) do."""
    from structman.base_utils import ligand_consts, residue_consts

    bridge = np.isin(kinds, _BRIDGE_KINDS)
    candidates = np.flatnonzero(bridge)
    if len(candidates):
        boring = np.fromiter(
            ((name := str(names[node])) in ligand_consts.BORING_LIGANDS and name not in residue_consts.THREE_TO_ONE
             for node in candidates.tolist()),
            dtype=bool, count=len(candidates))
        bridge[candidates[boring]] = False
    return bridge


def _incident_rows(indptr: np.ndarray, incident: np.ndarray, nodes: np.ndarray) -> np.ndarray:
    """The rows incident to any of the nodes, with repeats, from the node -> row index."""
    starts = indptr[nodes]
    lengths = indptr[nodes + 1] - starts
    total = int(lengths.sum())
    if total == 0:
        return np.zeros(0, dtype=incident.dtype)
    offsets = np.repeat(starts - np.cumsum(lengths) + lengths, lengths)
    return incident[offsets + np.arange(total)]


def _most_common(values: np.ndarray) -> int:
    unique, counts = np.unique(values, return_counts=True)
    return int(unique[np.argmax(counts)])


def _chain_graph(own: np.ndarray, own_label: int, entity: int, n_residues: int, flags: int,
                 a: np.ndarray, b: np.ndarray, weight: np.ndarray, sc_a: np.ndarray, sc_b: np.ndarray,
                 indptr: np.ndarray, incident: np.ndarray, protein: np.ndarray, bridge: np.ndarray,
                 node_row: np.ndarray, label_code: np.ndarray, entity_code: np.ndarray,
                 label_seq: np.ndarray) -> ChainGraph:
    """The graph of one chain from the rows around it: those of its own residues (own: the
    protein nodes of its polymer instance) and of the bridges they touch.

    Nodes of these rows: own residues are their node_row (contig - 1); residues of other
    instances of the same entity fold onto the own residue with their label_seq_id, or onto a
    virtual node per label_seq_id the chain lacks; adjacent bridges become virtual nodes. Every
    other node is left out, as are rows between two folded residues (the partner's own
    interactions are the chain's) and self loops after folding. Rows of one pair are summed.
    """
    rows = _incident_rows(indptr, incident, own)
    ends = np.concatenate([a[rows], b[rows]])
    adjacent = np.unique(ends[bridge[ends]])
    if len(adjacent):
        rows = np.concatenate([rows, _incident_rows(indptr, incident, adjacent)])
    rows = np.unique(rows)
    row_a = a[rows].astype(np.int64)
    row_b = b[rows].astype(np.int64)
    weight, sc_a, sc_b = weight[rows], sc_a[rows], sc_b[rows]
    del rows, ends

    # Only the nodes these rows touch are classified, in node order.
    local = np.unique(np.concatenate([row_a, row_b]))
    local_a = np.searchsorted(local, row_a)
    local_b = np.searchsorted(local, row_b)
    del row_a, row_b

    is_protein = protein[local]
    is_own = is_protein & (label_code[local] == own_label)
    local_row = node_row[local]
    own_parsed = is_own & (local_row >= 0) & (local_row < n_residues)
    local_seq = label_seq[local]
    folded = is_protein & (entity_code[local] == entity) & (label_code[local] != own_label) & (local_seq >= 0)

    node_to_graph = np.full(len(local), -1, dtype=np.int64)
    node_to_graph[own_parsed] = local_row[own_parsed]
    virtual_kinds: list[np.ndarray] = []
    next_id = n_residues

    unparsed = np.flatnonzero(is_own & ~own_parsed)
    node_to_graph[unparsed] = np.arange(next_id, next_id + len(unparsed))
    virtual_kinds.append(np.full(len(unparsed), VIRTUAL_UNPARSED, dtype=np.int8))
    next_id += len(unparsed)

    folded_nodes = np.flatnonzero(folded)
    if len(folded_nodes):
        # The chain's residue per label_seq_id, from all its residues, touched by these rows or not.
        own_seq = label_seq[own]
        own_row = node_row[own]
        valid = (own_seq >= 0) & (own_row >= 0) & (own_row < n_residues)
        seq_max = int(local_seq[folded_nodes].max())
        if valid.any():
            seq_max = max(seq_max, int(own_seq[valid].max()))
        seq_row = np.full(seq_max + 1, -1, dtype=np.int64)
        seq_row[own_seq[valid]] = own_row[valid]
        mapped = seq_row[local_seq[folded_nodes]]
        node_to_graph[folded_nodes] = mapped
        missing = folded_nodes[mapped < 0]
        if len(missing):
            # One virtual node per label_seq_id, shared by every copy that has it.
            missing_seqs, inverse = np.unique(local_seq[missing], return_inverse=True)
            node_to_graph[missing] = next_id + inverse.reshape(-1)
            virtual_kinds.append(np.full(len(missing_seqs), VIRTUAL_PARTNER, dtype=np.int8))
            next_id += len(missing_seqs)

    bridges = np.flatnonzero(np.isin(local, adjacent))
    node_to_graph[bridges] = np.arange(next_id, next_id + len(bridges))
    virtual_kinds.append(np.full(len(bridges), VIRTUAL_BRIDGE, dtype=np.int8))
    next_id += len(bridges)
    virtual_kind = np.concatenate(virtual_kinds)

    ga = node_to_graph[local_a]
    gb = node_to_graph[local_b]
    keep = (ga >= 0) & (gb >= 0) & (ga != gb) & ~(folded[local_a] & folded[local_b])
    ga, gb, weight, sc_a, sc_b = ga[keep], gb[keep], weight[keep], sc_a[keep], sc_b[keep]

    swap = ga > gb
    u = np.where(swap, gb, ga)
    v = np.where(swap, ga, gb)
    sc_u = np.where(swap, sc_b, sc_a)
    sc_v = np.where(swap, sc_a, sc_b)

    if len(u) == 0:
        return ChainGraph(n_residues=n_residues, virtual_kind=np.zeros(0, dtype=np.int8),
                          edges=np.zeros((0, 2), dtype=np.int32), weights=np.zeros((0, 3), dtype=np.float32),
                          flags=flags)

    weight = weight.astype(np.float64)
    key = u * next_id + v
    unique, inverse = np.unique(key, return_inverse=True)
    inverse = inverse.reshape(-1)
    w_all = np.bincount(inverse, weights=weight, minlength=len(unique))
    w_sc_u = np.bincount(inverse, weights=weight * sc_u, minlength=len(unique))
    w_sc_v = np.bincount(inverse, weights=weight * sc_v, minlength=len(unique))
    u = unique // next_id
    v = unique % next_id

    # Only the virtual nodes an edge reaches stay; renumbered in order, so u < v still holds.
    used = np.unique(np.concatenate([u[u >= n_residues], v[v >= n_residues]]))
    if len(used):
        remap = np.full(next_id - n_residues, -1, dtype=np.int64)
        remap[used - n_residues] = np.arange(n_residues, n_residues + len(used))
        u = np.where(u >= n_residues, remap[np.maximum(u - n_residues, 0)], u)
        v = np.where(v >= n_residues, remap[np.maximum(v - n_residues, 0)], v)

    return ChainGraph(
        n_residues=n_residues,
        virtual_kind=virtual_kind[used - n_residues].astype(np.int8),
        edges=np.stack([u, v], axis=1).astype(np.int32),
        weights=np.stack([w_all, w_sc_u, w_sc_v], axis=1).astype(np.float32),
        flags=flags,
    )


def chain_graphs_from_document(document: dict, parsed, structure_kind: str | None,
                               node_columns: tuple | None = None) -> dict[str, ChainGraph]:
    """{chain: ChainGraph} for the analysed chains of a parsed structure, from its RIN document.

    node_columns is rin._node_columns(document, parsed), passed in when already computed.
    Linear in the size of the RIN: a node -> row index is built once, and every chain visits
    only the rows of its own residues and of the bridges they touch, so an assembly of
    thousands of identical chains costs about what its rows cost.
    """
    if node_columns is None:
        from structman.lib import rin
        node_columns = rin._node_columns(document, parsed)
    node_chain, node_row, label_code, entity_code = node_columns

    graphs: dict[str, ChainGraph] = {}
    analysed = parsed.analysed_chain_numbers()
    if not analysed:
        return graphs

    nodes = document['nodes']
    edges = document['edges']
    kinds = np.asarray(nodes['kind'])
    n_nodes = len(kinds)

    plddt_scaled = structure_kind in PLDDT_SCALED_KINDS
    flags = FLAG_PLDDT_SCALED if plddt_scaled else 0
    weight, sc_a, sc_b = edge_row_weights(nodes, edges, plddt_scaled)
    usable = np.flatnonzero(weight > 0)
    a = np.asarray(edges['a'])[usable]
    b = np.asarray(edges['b'])[usable]
    weight, sc_a, sc_b = weight[usable], sc_a[usable], sc_b[usable]
    n_rows = len(usable)
    del usable

    # Node -> incident rows: rows of node x are incident[indptr[x]:indptr[x + 1]].
    ends = np.concatenate([a, b]).astype(np.int64)
    order = np.argsort(ends, kind='stable')
    row_dtype = np.int32 if n_rows < 2**31 else np.int64
    incident = (order % max(n_rows, 1)).astype(row_dtype)
    indptr = np.zeros(n_nodes + 1, dtype=np.int64)
    np.cumsum(np.bincount(ends, minlength=n_nodes), out=indptr[1:])
    del ends, order

    protein = kinds == C.KIND_PROTEIN
    bridge = bridge_nodes(kinds, np.asarray(nodes['res_name']))
    label_seq = np.asarray(nodes['label_seq_id'], dtype=np.int64)

    # The protein nodes of the analysed chains, grouped by chain. Ligands carry the author chain
    # of the polymer they bind, so only the kind tells them apart.
    chain_nodes = np.flatnonzero(protein & np.isin(node_chain, analysed))
    chain_nodes = chain_nodes[np.argsort(node_chain[chain_nodes], kind='stable')]
    chain_of_node = node_chain[chain_nodes]

    for chain_number in analysed:
        left = np.searchsorted(chain_of_node, chain_number, side='left')
        right = np.searchsorted(chain_of_node, chain_number, side='right')
        candidates = chain_nodes[left:right]
        if len(candidates) == 0:
            continue
        # The chain's polymer instance: its one protein label.
        own_label = _most_common(label_code[candidates])
        own = candidates[label_code[candidates] == own_label]
        entity = _most_common(entity_code[own])
        graphs[parsed.chain_id(chain_number)] = _chain_graph(
            own, own_label, entity, len(parsed.residue_ids[chain_number]), flags,
            a, b, weight, sc_a, sc_b, indptr, incident, protein, bridge,
            node_row, label_code, entity_code, label_seq)
    return graphs


def pack_chain_graph(graph: ChainGraph) -> bytes:
    return pack((
        GRAPH_FORMAT, graph.weights_version, int(graph.n_residues), int(graph.flags),
        np.ascontiguousarray(graph.virtual_kind, dtype=np.int8).tobytes(),
        np.ascontiguousarray(graph.edges, dtype='<i4').tobytes(),
        np.ascontiguousarray(graph.weights, dtype='<f4').tobytes(),
    ))


def unpack_chain_graph(blob: bytes | None) -> ChainGraph | None:
    """None for a NULL column or a graph of another format."""
    if blob is None:
        return None
    data = unpack(blob)
    if not data or data[0] != GRAPH_FORMAT:
        return None
    _, weights_version, n_residues, flags, virtual_kind, edges, weights = data
    return ChainGraph(
        n_residues=int(n_residues),
        virtual_kind=np.frombuffer(virtual_kind, dtype=np.int8),
        edges=np.frombuffer(edges, dtype='<i4').reshape(-1, 2),
        weights=np.frombuffer(weights, dtype='<f4').reshape(-1, 3),
        flags=int(flags),
        weights_version=weights_version,
    )


# ---------------------------------------------------------------------------------------------
# Position side


def contig_to_position(sub_infos: np.ndarray, n_residues: int, n_positions: int) -> np.ndarray | None:
    """The inverse of an alignment: [contig] -> 1-based position or -1, length n_residues + 1.

    sub_infos[p] is the contig of position p (-1 for a gap, index 0 unused). None when it names
    a contig the graph does not have: the graph and the alignment disagree on the chain.
    """
    contigs = np.asarray(sub_infos, dtype=np.int64)[1:n_positions + 1]
    if len(contigs) and contigs.max() > n_residues:
        return None
    pos_of_contig = np.full(n_residues + 1, -1, dtype=np.int64)
    aligned = contigs >= 1
    pos_of_contig[contigs[aligned]] = np.arange(1, len(contigs) + 1)[aligned]
    return pos_of_contig


def covered_positions(pos_of_contig: np.ndarray, n_positions: int) -> np.ndarray:
    """bool [n_positions], index p - 1: whether a residue of the structure maps onto p."""
    covered = np.zeros(n_positions + 1, dtype=bool)
    covered[pos_of_contig[pos_of_contig > 0]] = True
    return covered[1:]


def project(graph: ChainGraph, pos_of_contig: np.ndarray, n_positions: int, virtual_offset: int):
    """The graph's edges in the protein's node space: position p is node p - 1; a contig without
    a position and every virtual node become virtual_offset + their graph node. Returns
    (u, v, w_all, w_sc_u, w_sc_v) with u < v."""
    n_residues = graph.n_residues
    node_map = np.empty(graph.n_nodes, dtype=np.int64)
    positions = pos_of_contig[1:n_residues + 1]
    node_map[:n_residues] = np.where(positions > 0, positions - 1, virtual_offset + np.arange(n_residues))
    node_map[n_residues:] = virtual_offset + np.arange(n_residues, graph.n_nodes)

    edges = np.asarray(graph.edges, dtype=np.int64)
    weights = np.asarray(graph.weights, dtype=np.float64)
    u = node_map[edges[:, 0]]
    v = node_map[edges[:, 1]]
    swap = u > v
    return (np.where(swap, v, u), np.where(swap, u, v), weights[:, 0].copy(),
            np.where(swap, weights[:, 2], weights[:, 1]), np.where(swap, weights[:, 1], weights[:, 2]))


def merge_max(n_nodes: int, *projected):
    """One edge per node pair from several projected graphs, each weight column the max."""
    parts = [part for part in projected if part is not None]
    if not parts:
        empty = np.zeros(0, dtype=np.int64)
        return empty, empty, np.zeros(0), np.zeros(0), np.zeros(0)
    u = np.concatenate([part[0] for part in parts])
    v = np.concatenate([part[1] for part in parts])
    weights = np.stack([np.concatenate([part[column] for part in parts]) for column in (2, 3, 4)], axis=1)
    if len(u) == 0:
        return u, v, weights[:, 0], weights[:, 1], weights[:, 2]
    key = u * n_nodes + v
    order = np.argsort(key, kind='stable')
    key = key[order]
    starts = np.flatnonzero(np.r_[True, key[1:] != key[:-1]])
    merged = np.maximum.reduceat(weights[order], starts, axis=0)
    key = key[starts]
    return key // n_nodes, key % n_nodes, merged[:, 0], merged[:, 1], merged[:, 2]


def build_csr(n_nodes: int, u, v, w_all, w_sc_u, w_sc_v):
    """Both directions of every edge, grouped by source: (indptr, neighbour, weight, first-hop
    weight), where the first-hop weight of x -> y is the part in which x's side chain takes part."""
    src = np.concatenate([u, v]).astype(np.int64)
    dst = np.concatenate([v, u]).astype(np.int64)
    weight = np.concatenate([w_all, w_all]).astype(np.float64)
    first = np.concatenate([w_sc_u, w_sc_v]).astype(np.float64)
    order = np.lexsort((dst, src))
    indptr = np.zeros(n_nodes + 1, dtype=np.int64)
    np.cumsum(np.bincount(src, minlength=n_nodes), out=indptr[1:])
    return indptr, dst[order], weight[order], first[order]


@njit(cache=True)
def _rank_from_starts(indptr, nbr, w_all, w_first, n_positions, starts, max_k, max_hops,
                      out_node, out_hop, out_strength, out_count):
    """Level-wise BFS from each start; nodes below n_positions are listed, the others only
    passed through. Per level the new positions go in by descending path strength, then
    sequence distance, then position, until max_k are listed; the search ends with the level
    in which that happens. The path strength of a node is the best, over the shortest paths to
    it, of their weakest edge."""
    n_nodes = indptr.shape[0] - 1
    stamp = np.zeros(n_nodes, dtype=np.int64)
    level = np.zeros(n_nodes, dtype=np.int64)
    strength = np.zeros(n_nodes, dtype=np.float64)
    frontier = np.empty(n_nodes, dtype=np.int64)
    next_frontier = np.empty(n_nodes, dtype=np.int64)
    candidates = np.empty(n_nodes, dtype=np.int64)

    for start_index in range(starts.shape[0]):
        start = starts[start_index]
        run = start_index + 1
        stamp[start] = run
        level[start] = 0
        strength[start] = np.inf

        # A residue without side chain interactions (glycine) starts with all of them.
        use_first = False
        for edge in range(indptr[start], indptr[start + 1]):
            if w_first[edge] > 0.0:
                use_first = True
                break

        frontier[0] = start
        n_frontier = 1
        count = 0
        hop = 0
        while n_frontier > 0 and count < max_k and hop < max_hops:
            hop += 1
            n_next = 0
            for frontier_index in range(n_frontier):
                node = frontier[frontier_index]
                node_strength = strength[node]
                for edge in range(indptr[node], indptr[node + 1]):
                    if hop == 1 and use_first:
                        weight = w_first[edge]
                    else:
                        weight = w_all[edge]
                    if weight <= 0.0:
                        continue
                    neighbour = nbr[edge]
                    value = node_strength if node_strength < weight else weight
                    if stamp[neighbour] != run:
                        stamp[neighbour] = run
                        level[neighbour] = hop
                        strength[neighbour] = value
                        next_frontier[n_next] = neighbour
                        n_next += 1
                    elif level[neighbour] == hop and value > strength[neighbour]:
                        strength[neighbour] = value

            n_candidates = 0
            for index in range(n_next):
                neighbour = next_frontier[index]
                if neighbour < n_positions:
                    candidates[n_candidates] = neighbour
                    n_candidates += 1

            if n_candidates > 0:
                chosen = candidates[:n_candidates].copy()
                # Unique secondary keys (distance, position), then a stable sort by strength.
                secondary = np.empty(n_candidates, dtype=np.int64)
                for index in range(n_candidates):
                    distance = chosen[index] - start
                    if distance < 0:
                        distance = -distance
                    secondary[index] = distance * n_positions + chosen[index]
                chosen = chosen[np.argsort(secondary)]
                negative_strength = np.empty(n_candidates, dtype=np.float64)
                for index in range(n_candidates):
                    negative_strength[index] = -strength[chosen[index]]
                order = np.argsort(negative_strength, kind='mergesort')
                take = min(n_candidates, max_k - count)
                for index in range(take):
                    neighbour = chosen[order[index]]
                    out_node[start_index, count] = neighbour
                    out_hop[start_index, count] = hop
                    out_strength[start_index, count] = strength[neighbour]
                    count += 1

            frontier, next_frontier = next_frontier, frontier
            n_frontier = n_next

        out_count[start_index] = count


def rank_positions(n_nodes: int, n_positions: int, merged, starts: np.ndarray, max_k: int,
                   max_hops: int = MAX_HOPS):
    """(nodes [n_starts, max_k], hops, strengths, counts) for the 0-based start positions."""
    indptr, nbr, w_all, w_first = build_csr(n_nodes, *merged)
    starts = np.ascontiguousarray(starts, dtype=np.int64)
    out_node = np.full((len(starts), max_k), -1, dtype=np.int64)
    out_hop = np.zeros((len(starts), max_k), dtype=np.int64)
    out_strength = np.zeros((len(starts), max_k), dtype=np.float64)
    out_count = np.zeros(len(starts), dtype=np.int64)
    if len(starts):
        _rank_from_starts(indptr, nbr, w_all, w_first, np.int64(n_positions), starts,
                          np.int64(max_k), np.int64(max_hops), out_node, out_hop, out_strength, out_count)
    return out_node, out_hop, out_strength, out_count


def encode_payload(base_structure: int, recommended_structure: int, position_ids: np.ndarray,
                   hops: np.ndarray, strengths: np.ndarray) -> bytes:
    # Raw bytes rather than arrays: custom_encoder writes an .npy header per array, which would
    # be the larger part of a 20-entry list.
    return pack((
        PAYLOAD_FORMAT, int(base_structure), int(recommended_structure),
        np.ascontiguousarray(position_ids, dtype='<i8').tobytes(),
        np.ascontiguousarray(hops, dtype=np.uint8).tobytes(),
        np.ascontiguousarray(strengths, dtype='<f4').tobytes(),
    ))


def decode_payload(blob: bytes | None) -> InteractingPositions | None:
    """None for a NULL column (no structure covered the position) or another format."""
    if blob is None:
        return None
    data = unpack(blob)
    if not data or data[0] != PAYLOAD_FORMAT:
        return None
    _, base_structure, recommended_structure, position_ids, hops, strengths = data
    return InteractingPositions(
        position_ids=np.frombuffer(position_ids, dtype='<i8'),
        hops=np.frombuffer(hops, dtype=np.uint8),
        strengths=np.frombuffer(strengths, dtype='<f4'),
        base_structure=int(base_structure),
        recommended_structure=int(recommended_structure),
    )


def recommended_chain_key(recommended_res) -> str | None:
    """'<structure id>:<chain>' of a position's recommended residue, as Mappings stores it:
    '<structure id>:<chain> <contig>:<aa>;<seq id>;<cov>;<resolution>' (_format_recommendations),
    or the (quality, ((structure id, chain, contig), ...)) tuple it is formatted from."""
    if recommended_res is None:
        return None
    if isinstance(recommended_res, str):
        head = recommended_res.split(';', 1)[0].split(' ', 1)[0]
        return head if ':' in head else None
    try:
        structure_id, chain, _ = recommended_res[1][0]
    except (TypeError, IndexError, ValueError):
        return None
    return f'{structure_id}:{chain}'


def order_base_candidates(coverage: np.ndarray, seq_id: np.ndarray, resolution: np.ndarray,
                          structure_rank: np.ndarray, fused_ids: np.ndarray) -> np.ndarray:
    """Indices best first: highest coverage, then sequence identity, lowest resolution, then
    structure id rank and fused id for a stable order. NaN coverage or identity ranks last."""
    coverage = np.nan_to_num(np.asarray(coverage, dtype=np.float64), nan=-1.0)
    seq_id = np.nan_to_num(np.asarray(seq_id, dtype=np.float64), nan=-1.0)
    resolution = np.nan_to_num(np.asarray(resolution, dtype=np.float64), nan=np.inf)
    return np.lexsort((np.asarray(fused_ids), np.asarray(structure_rank), resolution, -seq_id, -coverage))


def protein_interacting_positions(needs: ProteinNeeds, graphs: dict, max_k: int,
                                  max_hops: int = MAX_HOPS) -> list[bytes | None]:
    """Payload per position (index p - 1) of one protein; None where no used graph covers it.

    graphs maps fused structure ids to their ChainGraph or None. The base is the first
    candidate with a graph that fits its alignment. A position is ranked on the base merged
    with its recommended structure's graph, or on the base alone when the recommendation is
    the base, has no graph or does not fit.
    """
    n_positions = len(needs.pos_ids)
    results: list[bytes | None] = [None] * n_positions

    base_id = -1
    base_projected = None
    base_n_nodes = 0
    base_covered = np.zeros(n_positions, dtype=bool)
    for fused, sub_infos in needs.base_candidates:
        graph = graphs.get(fused)
        if graph is None:
            continue
        pos_of_contig = contig_to_position(sub_infos, graph.n_residues, n_positions)
        if pos_of_contig is None:
            continue
        base_id = fused
        base_projected = project(graph, pos_of_contig, n_positions, n_positions)
        base_n_nodes = graph.n_nodes
        base_covered = covered_positions(pos_of_contig, n_positions)
        break

    def rank_group(positions, projected, covered, n_nodes, rec_id):
        starts = positions[covered[positions]]
        if len(starts) == 0:
            return
        merged = merge_max(n_nodes, *projected)
        nodes, hops, strengths, counts = rank_positions(n_nodes, n_positions, merged, starts, max_k, max_hops)
        for row, start in enumerate(starts.tolist()):
            count = int(counts[row])
            listed = nodes[row, :count]
            ids = needs.pos_ids[listed]
            valid = ids >= 0
            results[start] = encode_payload(base_id, rec_id, ids[valid], hops[row, :count][valid],
                                            strengths[row, :count][valid])

    base_only = []
    rec_slot = np.asarray(needs.rec_slot)
    for slot in np.unique(rec_slot).tolist():
        positions = np.flatnonzero(rec_slot == slot)
        rec_projected = None
        if slot >= 0:
            fused, sub_infos = needs.recs[slot]
            graph = graphs.get(fused)
            if fused != base_id and graph is not None:
                pos_of_contig = contig_to_position(sub_infos, graph.n_residues, n_positions)
                if pos_of_contig is not None:
                    rec_projected = project(graph, pos_of_contig, n_positions, n_positions + base_n_nodes)
                    rec_covered = covered_positions(pos_of_contig, n_positions)
                    rank_group(positions, (base_projected, rec_projected), base_covered | rec_covered,
                               n_positions + base_n_nodes + graph.n_nodes, fused)
        if rec_projected is None:
            base_only.append(positions)

    if base_only and base_projected is not None:
        rank_group(np.concatenate(base_only), (base_projected,), base_covered, n_positions + base_n_nodes, -1)

    return results


class PendingInteractions:
    """The ranking of one classification task's proteins, in batches: the graphs a batch of
    proteins wants are fetched together, one select per shard, instead of per protein.

    fetch(fused ids) returns {fused id: packed graph or None}. cache needs get(key) and
    put(key, value, nbytes), like aggregation.DecodedStructureCache; a structure without a
    graph is cached as False. Results go into interacting_values[db_nr][value_offset + p - 1],
    the slots add() was given for the protein's positions. A batch that fails is reported to
    warn(text) and leaves its slots None: the classification it rides along with must not be lost.
    """

    def __init__(self, fetch, cache, max_k: int, batch_structures: int = 500, warn=None):
        self.fetch = fetch
        self.cache = cache
        self.warn = warn
        self.max_k = max_k
        self.batch_structures = max(1, batch_structures)
        self.pending: list[ProteinNeeds] = []
        self.pending_ids: set[int] = set()

    def add(self, needs: ProteinNeeds, interacting_values: list[list]) -> None:
        self.pending.append(needs)
        if needs.base_candidates:
            self.pending_ids.add(needs.base_candidates[0][0])
        self.pending_ids.update(fused for fused, _ in needs.recs)
        if len(self.pending_ids) >= self.batch_structures:
            self.flush(interacting_values)

    def _graphs(self, fused_ids) -> dict:
        graphs = {}
        missing = []
        for fused in fused_ids:
            cached = self.cache.get(('g', fused))
            if cached is None:
                missing.append(fused)
            else:
                graphs[fused] = cached if cached is not False else None
        if missing:
            blobs = self.fetch(missing)
            for fused in missing:
                graph = unpack_chain_graph(blobs.get(fused))
                graphs[fused] = graph
                if graph is None:
                    self.cache.put(('g', fused), False, 64)
                else:
                    self.cache.put(('g', fused), graph, graph.edges.nbytes + graph.weights.nbytes + 256)
        return graphs

    def flush(self, interacting_values: list[list]) -> None:
        if not self.pending:
            return
        try:
            self._rank_pending(interacting_values)
        except Exception:
            if self.warn is None:
                raise
            import traceback
            self.warn(f'Ranked interacting positions of {len(self.pending)} proteins failed:\n{traceback.format_exc()}')
        self.pending = []
        self.pending_ids = set()

    def _rank_pending(self, interacting_values: list[list]) -> None:
        graphs = self._graphs(sorted(self.pending_ids))
        # A protein whose best structures have no graph falls through to the next candidate,
        # fetched for the whole batch at once.
        for depth in range(1, MAX_BASE_CANDIDATES):
            wanted = set()
            for needs in self.pending:
                candidates = needs.base_candidates
                if len(candidates) > depth and all(graphs.get(fused) is None for fused, _ in candidates[:depth]):
                    wanted.add(candidates[depth][0])
            wanted -= graphs.keys()
            if wanted:
                graphs.update(self._graphs(sorted(wanted)))

        for needs in self.pending:
            payloads = protein_interacting_positions(needs, graphs, self.max_k)
            interacting_values[needs.db_nr][needs.value_offset:needs.value_offset + len(payloads)] = payloads
