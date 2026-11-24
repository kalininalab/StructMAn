"""Redundancy clusters of the structures annotated to a protein.

Many annotations of a protein carry the same information: dozens of entries of the same protein in
the same complex, AlphaFold models of near-identical homologs, both chains of a symmetric homodimer.
Structures are redundant to each other when they have

  - the same sequence cluster: MMseqs2 easy-cluster over every chain the classification reads (the
    hits and the other protein chains of their complexes), config.redundancy_min_seq_id /
    redundancy_coverage, and
  - the same interaction context of their complex: the set of the sequence clusters of its other
    protein chains (a homomer partner, a symmetry copy too, is the chain's own cluster), the types of
    its nucleic acid and peptide chains, and the names of its non-boring ligands, metals and ions
    (RS_Ligand_Structure, sdsc_utils.boring).

Driver (aggregation.classification): compute_structure_groups gives every fused structure id
(100 * Structure_Id + db_nr) a group id. Worker (aggregation.para_classify): protein_clusters turns
the groups of one protein's annotations into its clusters. Chains of one complex in one group are
homomer chains; they stay together only if symmetric, i.e. their interfaces with each other, mapped
onto the input positions, overlap by Jaccard >= config.homomer_symmetry_min_jaccard. The others get
clusters of their own (split_by_symmetry). Within a cluster the members are ordered best first (head = first); the
mapping kernel takes per position only the first member that covers it.

The heads go into Protein.Redundancy_Clusters (pack_clusters), from which output.alignments writes
alignments/<protein>.nr.tsv.
"""

from __future__ import annotations

import shutil
import tempfile
import time

import numpy as np

from structman.base_utils.base_utils import pack, unpack
from structman.lib import mmcifParser

NO_GROUP = -1
# The non-protein chain types that are part of a complex's interaction context.
CONTEXT_POLYMER_TYPES = frozenset(('DNA', 'RNA', 'Peptide'))


def clustering_enabled(config) -> bool:
    return getattr(config, 'redundancy_min_seq_id', 0.0) > 0.0


# ---------------------------------------------------------------------------------------------
# Driver: one group id per structure

def structure_groups(struct_db_ids, seq_cluster: dict, compl_db_id_map: np.ndarray,
                     compl_struct_db_id_matrix: np.ndarray, polymers_of_complex: dict,
                     ligands_of_complex: dict, size: int) -> np.ndarray:
    """int32 array by fused structure id: the group of every structure in struct_db_ids that has a
    sequence cluster, NO_GROUP elsewhere.

    Group = (sequence cluster, partner clusters, polymer types, ligand names). The partners are the
    complex's row of compl_struct_db_id_matrix less one occurrence of the structure itself: a
    repeated id stands for a symmetry copy of that chain and stays in. A partner without a sequence
    counts as a cluster of its own.
    """
    group_of = np.full(size, NO_GROUP, dtype=np.int32)
    interned: dict[tuple, int] = {}
    n_map = len(compl_db_id_map)
    members_of_complex: dict[int, list[tuple[int, object]]] = {}
    for struct_db_id in struct_db_ids:
        struct_db_id = int(struct_db_id)
        cluster = seq_cluster.get(struct_db_id)
        if cluster is None:
            continue
        compl_db_id = int(compl_db_id_map[struct_db_id]) if struct_db_id < n_map else -1
        if compl_db_id < 0:
            group_of[struct_db_id] = interned.setdefault((cluster, None, None, None), len(interned))
            continue
        members_of_complex.setdefault(compl_db_id, []).append((struct_db_id, cluster))

    # Per complex once: the partner set of a member is the set of all the row's keys, less its own
    # cluster when that occurs only once in the row (its own entry). Linear in the chains, where
    # building every member's partner set was quadratic in them.
    for compl_db_id, members in members_of_complex.items():
        row = [chain_db_id for chain_db_id in compl_struct_db_id_matrix[compl_db_id].tolist() if chain_db_id != -1]
        in_row = set(row)
        key_count: dict = {}
        for chain_db_id in row:
            partner_key = seq_cluster.get(chain_db_id, ('structure', chain_db_id))
            key_count[partner_key] = key_count.get(partner_key, 0) + 1
        all_keys = frozenset(key_count)
        polymers = polymers_of_complex.get(compl_db_id, frozenset())
        ligands = ligands_of_complex.get(compl_db_id, frozenset())
        without_own: dict = {}
        for struct_db_id, cluster in members:
            if struct_db_id in in_row and key_count.get(cluster) == 1:
                partners = without_own.get(cluster)
                if partners is None:
                    partners = without_own[cluster] = all_keys - {cluster}
            else:
                partners = all_keys
            group_of[struct_db_id] = interned.setdefault((cluster, partners, polymers, ligands), len(interned))
    return group_of


def complex_ligands(config, compl_db_ids) -> dict[int, frozenset]:
    """complex db id -> the names of its non-boring ligands, metals and ions."""
    from structman.lib.database.database_core_functions import select
    from structman.lib.sdsc.sdsc_utils import boring

    compl_db_ids = sorted({int(compl_db_id) for compl_db_id in compl_db_ids})
    if not compl_db_ids:
        return {}
    name_of = {row[0]: row[1] for row in select(config, ['Ligand_Id', 'Name'], 'Ligand')}
    names: dict[int, set] = {}
    for ligand_id, compl_db_id in select(config, ['Ligand', 'Complex'], 'RS_Ligand_Structure',
                                         in_rows={'Complex': compl_db_ids}):
        name = name_of.get(ligand_id)
        if name is None or boring(name):
            continue
        names.setdefault(int(compl_db_id), set()).add(name)
    return {compl_db_id: frozenset(ligand_names) for compl_db_id, ligand_names in names.items()}


def sequence_clusters(config, sequences: dict[int, str], work_folder: str) -> dict[int, int]:
    """fused structure id -> cluster number (MMseqs2, redundancy_min_seq_id / redundancy_coverage).
    Structures without a sequence are left out. MMseqs2 gets each distinct sequence once (identical
    sequences always share a cluster): homomers and repeated assemblies make most of them repeats."""
    from structman.lib.foldseek.expansion import mmseqs_cluster

    first_of_sequence: dict[str, int] = {}
    for struct_db_id, seq in sequences.items():
        if seq:
            first_of_sequence.setdefault(seq, struct_db_id)
    records = [(str(struct_db_id), seq) for seq, struct_db_id in first_of_sequence.items()]
    representative_of = mmseqs_cluster(config, records, work_folder, 'redundancy',
                                       config.redundancy_min_seq_id, config.redundancy_coverage)
    numbers: dict[str, int] = {}
    cluster_of_first = {int(member): numbers.setdefault(representative, len(numbers))
                        for member, representative in representative_of.items()}
    return {struct_db_id: cluster_of_first[first_of_sequence[seq]]
            for struct_db_id, seq in sequences.items() if seq}


def compute_structure_groups(config, struct_db_ids: list[int], compl_db_id_map: np.ndarray,
                             compl_struct_db_id_matrix: np.ndarray, polymers_of_complex: dict,
                             size: int) -> np.ndarray | None:
    """structure_groups for the structures the classification reads, with their sequences from
    Parse_Data and the ligands from the database. None when switched off or when the clustering
    fails (with a warning); the classification then runs without clusters."""
    # Structures without a database id (None) are skipped, as getStoredResidues does.
    struct_db_ids = [struct_db_id for struct_db_id in struct_db_ids if struct_db_id is not None]
    if not clustering_enabled(config) or len(struct_db_ids) == 0:
        return None
    from structman.lib.database import retrieval_2

    if config.verbosity >= 2:
        config.logger.info(f'Redundancy groups: reading the sequences of {len(struct_db_ids)} structures')
    t0 = time.time()
    sequences, n_chunks = retrieval_2.struct_sequences(struct_db_ids, config)
    t_sequences = time.time() - t0

    work_folder = tempfile.mkdtemp(prefix='redundancy_', dir=config.tmp_folder)
    try:
        seq_cluster = sequence_clusters(config, sequences, work_folder)
    except Exception as err:
        config.errorlog.add_warning(f'Redundancy clustering failed, the classification runs without clusters: {err}')
        return None
    finally:
        shutil.rmtree(work_folder, ignore_errors=True)
    t_cluster = time.time() - t0 - t_sequences

    t_part = time.time()
    compl_db_ids = {int(compl_db_id_map[struct_db_id]) for struct_db_id in struct_db_ids} - {-1}
    ligands_of_complex = complex_ligands(config, compl_db_ids)
    t_ligands = time.time() - t_part
    t_part = time.time()
    group_of = structure_groups(struct_db_ids, seq_cluster, compl_db_id_map, compl_struct_db_id_matrix,
                                polymers_of_complex, ligands_of_complex, size)
    t_groups = time.time() - t_part

    if config.verbosity >= 3:
        n_groups = len(np.unique(group_of[group_of != NO_GROUP]))
        n_distinct = len({seq for seq in sequences.values() if seq})
        config.logger.info(
            f'Redundancy groups: {len(struct_db_ids)} structures, {len(sequences)} with sequence, '
            f'{len(set(seq_cluster.values()))} sequence clusters, {n_groups} groups, '
            f'{len(ligands_of_complex)} of {len(compl_db_ids)} complexes with ligands '
            f'(sequences {t_sequences:.1f}s in {n_chunks} chunks, mmseqs {t_cluster:.1f}s for {n_distinct} distinct '
            f'sequences, ligands {t_ligands:.1f}s, groups {t_groups:.1f}s, total {time.time() - t0:.1f}s)')
    return group_of


# ---------------------------------------------------------------------------------------------
# Worker: one protein's clusters

def interface_positions(interfaces: list, partner_chains: set, sub_infos) -> np.ndarray:
    """The input positions (sorted) whose residue in this chain is in an interface with one of
    partner_chains. interfaces: the chain's Interacting_Residue_Data entries (partner, combined
    keys with the chain's contig in the upper 32 bits, areas); a symmetry copy's name carries its
    original chain (mmcifParser.split_partner_chain), which is what partner_chains is matched on."""
    contig_parts = []
    for ichain, combined_keys, _ in interfaces:
        if isinstance(ichain, bytes):
            ichain = ichain.decode()
        _, original = mmcifParser.split_partner_chain(ichain)
        if original in partner_chains and len(combined_keys) > 0:
            contig_parts.append(np.asarray(combined_keys, dtype=np.int64) >> 32)
    if not contig_parts:
        return np.empty(0, dtype=np.int64)
    contigs = np.unique(np.concatenate(contig_parts))
    sub_infos = np.asarray(sub_infos, dtype=np.int64)
    return np.flatnonzero(np.isin(sub_infos[1:], contigs)) + 1


def jaccard(a: np.ndarray | None, b: np.ndarray | None) -> float:
    """Of two sorted position arrays. Unknown (None) or both empty count as identical."""
    if a is None or b is None:
        return 1.0
    union = len(np.union1d(a, b))
    if union == 0:
        return 1.0
    return len(np.intersect1d(a, b, assume_unique=True)) / union


def split_by_symmetry(position_sets: list, min_jaccard: float) -> list[int]:
    """Leader clustering of homomer chains: per chain the index of its subset (0 = the first
    chain's). A chain joins the first subset whose leader it overlaps by >= min_jaccard."""
    leaders: list[int] = []
    subset_of = []
    for index, positions in enumerate(position_sets):
        for subset, leader in enumerate(leaders):
            if jaccard(positions, position_sets[leader]) >= min_jaccard:
                subset_of.append(subset)
                break
        else:
            subset_of.append(len(leaders))
            leaders.append(index)
    return subset_of


class SymmetryStats:
    """The homomer sets of one protein's clusters (protein_clusters): how many sets (annotations of
    one complex in one group) with how many chains, and per chain after a set's first the Jaccard
    of its interface positions to the first chain's, for the chains that joined the first chain's
    cluster and for those split off."""

    def __init__(self):
        self.sets = 0
        self.chains = 0
        self.joined: list[float] = []
        self.split: list[float] = []

    def summary(self) -> str:
        text = f'{self.sets} homomer sets ({self.chains} chains), {len(self.split)} split off'
        parts = []
        if self.split:
            parts.append(f'split median {np.median(self.split):.2f} / max {max(self.split):.2f}')
        if self.joined:
            parts.append(f'joined median {np.median(self.joined):.2f}')
        if parts:
            text += f' (Jaccard to the first chain: {", ".join(parts)})'
        return text


def protein_clusters(annotation_list: list[int], group_of: np.ndarray, compl_db_id_map: np.ndarray,
                     compl_struct_db_id_matrix: np.ndarray, structure_db_list: np.ndarray,
                     anno_sub_infos: list, sort_keys: list, interfaces_of, min_jaccard: float):
    """The clusters of one protein's annotations.

    sort_keys: per annotation a key, smaller is better; interfaces_of(struct_db_id) gives the
    decoded Interacting_Residue_Data of a structure or None when it has none stored.

    Returns (head, next_member, n_split, symmetry): per annotation index the index of its cluster's
    head and of the next member in quality order (-1 after the last), how many homomer chains were
    split off as asymmetric, and a SymmetryStats of the homomer sets.
    """
    n = len(annotation_list)
    n_groups = len(group_of)
    labels = []
    next_label = int(group_of.max()) + 1 if n_groups > 0 else 0
    for struct_db_id in annotation_list:
        group = int(group_of[struct_db_id]) if struct_db_id < n_groups else NO_GROUP
        if group == NO_GROUP:
            group = next_label
            next_label += 1
        labels.append(group)

    # Homomer chains: annotations of one complex in one group.
    n_map = len(compl_db_id_map)
    buckets: dict[tuple[int, int], list[int]] = {}
    for anno_index, struct_db_id in enumerate(annotation_list):
        compl_db_id = int(compl_db_id_map[struct_db_id]) if struct_db_id < n_map else -1
        if compl_db_id >= 0:
            buckets.setdefault((compl_db_id, labels[anno_index]), []).append(anno_index)

    n_split = 0
    symmetry = SymmetryStats()
    for (compl_db_id, group), members in buckets.items():
        if len(members) < 2:
            continue
        symmetry.sets += 1
        symmetry.chains += len(members)
        # The complex's protein chains of this group, by chain name.
        partner_chains = set()
        for chain_db_id in compl_struct_db_id_matrix[compl_db_id]:
            chain_db_id = int(chain_db_id)
            if chain_db_id == -1 or chain_db_id >= n_groups or int(group_of[chain_db_id]) != group:
                continue
            partner_chains.add(mmcifParser.split_chain_id(structure_db_list[chain_db_id].decode())[1])
        # A chain is no partner of itself, so with its own name in the set this matches the other
        # chains of the group and the chain's own symmetry copies.
        position_sets = []
        for anno_index in members:
            interfaces = interfaces_of(annotation_list[anno_index])
            position_sets.append(None if interfaces is None else
                                 interface_positions(interfaces, partner_chains, anno_sub_infos[anno_index]))
        # The first chain's subset keeps the group; every other subset (chains symmetric to each
        # other, asymmetric to the first) becomes a cluster of its own, also across entries.
        subset_label: dict[int, int] = {}
        for member_number, (anno_index, subset) in enumerate(zip(members, split_by_symmetry(position_sets, min_jaccard))):
            if member_number > 0:
                overlap = jaccard(position_sets[member_number], position_sets[0])
                (symmetry.joined if subset == 0 else symmetry.split).append(overlap)
            if subset == 0:
                continue
            if subset not in subset_label:
                subset_label[subset] = next_label
                next_label += 1
            labels[anno_index] = subset_label[subset]
            n_split += 1

    head = np.full(n, -1, dtype=np.int64)
    next_member = np.full(n, -1, dtype=np.int64)
    members_of: dict[int, list[int]] = {}
    for anno_index in sorted(range(n), key=lambda anno_index: sort_keys[anno_index]):
        members_of.setdefault(labels[anno_index], []).append(anno_index)
    for members in members_of.values():
        for position, anno_index in enumerate(members):
            head[anno_index] = members[0]
            if position + 1 < len(members):
                next_member[anno_index] = members[position + 1]
    return head, next_member, n_split, symmetry


# ---------------------------------------------------------------------------------------------
# Protein.Redundancy_Clusters

def pack_clusters(annotation_list: list[int], head: np.ndarray) -> bytes:
    """Fused structure ids of the annotations and of their cluster heads."""
    members = np.asarray(annotation_list, dtype=np.int64)
    heads = members[np.asarray(head, dtype=np.int64)] if len(members) > 0 else members
    return pack((members, heads))


def unpack_clusters(blob: bytes | None) -> dict[int, int] | None:
    """fused structure id -> fused id of its cluster head; None when nothing is stored."""
    if blob is None:
        return None
    members, heads = unpack(blob)
    return dict(zip(np.asarray(members).tolist(), np.asarray(heads).tolist()))
