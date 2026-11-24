"""Expansion of the hits by structural search (foldseek step 2).

After the first alignment round, the hits every protein kept are clustered by
sequence (MMseqs2 easy-cluster, over all such hits of the chunk at once); the best structure of
every cluster, its head, is searched with foldseek against the foldseek DBs of
scripts/createFoldseekDbs (PDB assemblies, AlphaFold monomers and dimers, complex models), and so
are the protein's query units themselves (query_units.py: the model cropped to the region the
input covers). The sources of the units stay out of the clustering: the whole model of a protein
whose input is one domain would find the families of all its other domains. Every protein gets the
search hits of its units and of the heads of its clusters as new hits - every structure it does not
have yet, best homology probability first, then best bit score - which a second alignment round
aligns through the units with LoLalign (serializedPipeline.paraAlignment). A protein without query
units gets the search hits of its cluster heads, aligned by sequence.

Only the hits of the AlphaFold monomer DB are reduced (reduce_afdb_redundancy): AFDB holds many
near-identical models of orthologs, so they are clustered by sequence, together with the protein's
own AlphaFold hits, and a protein gets its best model of every cluster that holds none of its own.
The hits of the PDB, the AlphaFold dimers and the complex models are all kept: redundant chains
there can have different interaction partners. config.expansion_max_new_hits (0: none) caps the
result per protein.

Head of a cluster: experimental structures before models, then the most observed residues, then
the best resolution, then the lowest structure db id.
"""

import math
import os
import subprocess
import time
from collections import Counter
from typing import NamedTuple

import numpy as np

from structman.base_utils.config_class import output_name
from structman.lib import structure_source
from structman.lib.database.retrieval_2 import StructBaseInfo
from structman.lib.foldseek import binary, runner


def expansion_enabled(config) -> bool:
    return (bool(getattr(config, 'expand_hits', False)) and getattr(config, 'alignment_method', 'nw') == 'lolalign'
            and not config.fast_pdb_annotation)


# ---------------------------------------------------------------------------------------------
# Clustering

def head_key(structure_db_id: int, base_info: StructBaseInfo) -> tuple:
    structure_id, _ = base_info.chain_id(structure_db_id)
    template_seq = base_info.parse_data(structure_db_id)[1]
    resolution = base_info.resolution(structure_db_id)
    if resolution is None or not math.isfinite(resolution):
        resolution = math.inf
    model = structure_source.kind_of(structure_id) != structure_source.KIND_PDB_ASSEMBLY
    return (model, -len(template_seq), resolution, structure_db_id)


def mmseqs_cluster(config, records: list[tuple[str, str]], work_folder: str, tag: str,
                   min_seq_id: float, coverage: float) -> dict[str, str]:
    """name -> name of its cluster's representative, for the (name, sequence) records
    (mmseqs easy-cluster)."""
    if not records:
        return {}
    fasta_path = os.path.join(work_folder, f'{tag}.fasta')
    with open(fasta_path, 'w') as f:
        for name, sequence in records:
            f.write(f'>{name}\n{sequence}\n')
    prefix = os.path.join(work_folder, f'{tag}_clusters')
    cmd = [config.mmseqs2_path or 'mmseqs', 'easy-cluster', fasta_path, prefix, os.path.join(work_folder, f'{tag}_mmseqs_tmp'),
           '--min-seq-id', str(min_seq_id), '-c', str(coverage), '--threads', str(max(1, config.proc_n)), '-v', '1']
    completed = subprocess.run(cmd, capture_output = True, text = True)
    if completed.returncode != 0:
        raise binary.FoldseekError(f'{" ".join(cmd)} failed:\n{completed.stdout[-2000:]}{completed.stderr[-2000:]}')
    representative_of: dict[str, str] = {}
    with open(f'{prefix}_cluster.tsv') as f:
        for line in f:
            representative, member = line.split()
            representative_of[member] = representative
    # mmseqs leaves out nothing it was given, but a sequence it rejects would otherwise be lost.
    for name, _ in records:
        representative_of.setdefault(name, name)
    return representative_of


def cluster_structures(config, structure_db_ids: list[int], base_info: StructBaseInfo, work_folder: str) -> dict[int, int]:
    """structure db id -> structure db id of its cluster head."""
    representative_of = mmseqs_cluster(
        config, [(str(structure_db_id), base_info.parse_data(structure_db_id)[1]) for structure_db_id in structure_db_ids],
        work_folder, 'hits', config.cluster_min_seq_id, config.cluster_coverage)
    members: dict[str, list[int]] = {}
    for member, representative in representative_of.items():
        members.setdefault(representative, []).append(int(member))
    head_of: dict[int, int] = {}
    for cluster in members.values():
        head = min(cluster, key = lambda structure_db_id: head_key(structure_db_id, base_info))
        for member in cluster:
            head_of[member] = head
    return head_of


# ---------------------------------------------------------------------------------------------
# Structural search of the heads

# The AlphaFold monomer DB; it and the homodimer DB have their hits reduced for redundancy.
AFDB_RESOURCE = 'afdb'
AFDB_HOMO_RESOURCE = 'afdb_homo'
# Reduced resource -> the structure kind of the protein's own hits of it.
REDUCED_RESOURCES = {AFDB_RESOURCE: structure_source.KIND_AFDB, AFDB_HOMO_RESOURCE: structure_source.KIND_AFDB_HOMO}


class SearchResult(NamedTuple):
    # head -> {(structure id, chain): (best homology probability, its bit score)}
    hits: dict
    # (structure id, chain) -> the foldseek DB (resource of createFoldseekDbs) it was found in
    resource_of: dict
    # (structure id, chain) -> sequence, for the hits of the reduced DBs (AlphaFold monomers, homodimers)
    afdb_sequences: dict


_stale_checked = False
_no_dbs_warned = False


def warn_no_dbs(config) -> None:
    """Once per process: there is no foldseek DB, so the mode's hit expansion finds nothing."""
    global _no_dbs_warned
    if _no_dbs_warned:
        return
    _no_dbs_warned = True
    config.errorlog.add_warning(
        f'Search mode {getattr(config, "search_mode", "?")}: there are no foldseek DBs, so the hit expansion adds no '
        f'structures (as in mode fast). Build or download them: structman update foldseek_db | fetch_data pdb_foldseek')


def warn_stale_dbs(config) -> None:
    """Once per process: the foldseek DBs older than the MMseqs2 search DBs of their structures."""
    global _stale_checked
    if _stale_checked:
        return
    _stale_checked = True
    from structman.scripts import createFoldseekDbs
    stale = createFoldseekDbs.stale_dbs(config)
    if stale:
        config.errorlog.add_warning(
            f'The foldseek DBs of {sorted(stale)} are older than their MMseqs2 search DBs, so the hit expansion misses '
            f'the structures added since; rebuild with: structman update {" ".join("foldseek_" + r for r in sorted(stale))}')


def read_search_hits(path: str, resource: str, head_of_name: dict[str, int], min_prob: float, with_sequence: bool,
                     hits: dict, resource_of: dict, afdb_sequences: dict) -> int:
    """Adds the hits of a convertalis TSV (query, target, prob, bits[, tseq]) of the resource's
    search into hits {head: {(structure id, chain): (prob, bits)}} (best score per target),
    resource_of and, with_sequence, afdb_sequences. Returns the number of hits read.

    The rows of one query, which convertalis writes together, resolve their head once.
    """
    from structman.scripts import createFoldseekDbs

    n_hits = 0
    # A target is hit by many heads: one chain id (and one tuple in memory) per target.
    chain_id_of: dict[str, tuple[str, str] | None] = {}
    last_query = None
    head = None
    head_hits = None
    with open(path) as f:
        for line in f:
            words = line.rstrip('\n').split('\t')
            prob = float(words[2])
            if prob < min_prob:
                continue
            query = words[0]
            if query != last_query:
                last_query = query
                head = head_of_name.get(query)
                head_hits = None
            if head is None:
                continue
            target = words[1]
            if target in chain_id_of:
                chain_id = chain_id_of[target]
            else:
                chain_id = chain_id_of[target] = createFoldseekDbs.entry_chain_id(resource, target)
            if chain_id is None:
                continue
            score = (prob, float(words[3]))
            if head_hits is None:
                head_hits = hits.setdefault(head, {})
            if score > head_hits.get(chain_id, (-1.0, 0.0)):
                head_hits[chain_id] = score
            if chain_id not in resource_of:
                resource_of[chain_id] = resource
            if with_sequence and chain_id not in afdb_sequences:
                afdb_sequences[chain_id] = words[4]
            n_hits += 1
    return n_hits


def search_heads(config, heads: list[int], base_info: StructBaseInfo, work_folder: str, config_ref = None,
                 counts: dict | None = None, units: list | None = None) -> SearchResult:
    """The search hits of the heads: structure db ids (cluster heads) and, as negative unit ids,
    the query units (query_units.QueryUnit) given as units."""
    from structman.scripts import createFoldseekDbs

    if counts is None:
        counts = {}
    target_dbs = createFoldseekDbs.foldseek_db_paths(config)
    counts['target DBs'] = sorted(target_dbs)
    warn_stale_dbs(config)
    if not target_dbs:
        warn_no_dbs(config)
    units = units or []
    empty = SearchResult({}, {}, {})
    if (not heads and not units) or not target_dbs:
        return empty

    timer = binary.StepTimer()
    chain_ids = {head: base_info.chain_id(head) for head in heads}
    structure_ids = sorted({structure_id for structure_id, _ in chain_ids.values()})
    structure_folder = os.path.join(work_folder, 'heads')
    staged, missing = runner.stage_structures(structure_ids, structure_folder, config, config_ref)
    timer.lap('stage heads')
    staged_units, missing_units = runner.stage_units(units, structure_folder, config, config_ref)
    timer.lap('stage units')
    counts['heads without structure'] = len(missing) + len(missing_units)
    if not staged and not staged_units:
        return empty
    all_db = os.path.join(work_folder, 'head_structures')
    runner.build_structure_db(config, structure_folder, all_db)
    timer.lap('createdb')

    k_of = {structure_id: k for k, structure_id in staged.items()}
    head_of_name = {f's{k_of[structure_id]}_{chain}': head for head, (structure_id, chain) in chain_ids.items()
                    if structure_id in k_of}
    head_of_name.update({f'{unit.entry_stem}_{unit.chain}': -unit.unit_id for unit in units if unit.unit_id in staged_units})
    keys = [key for key, name in createFoldseekDbs.read_lookup(all_db) if name in head_of_name]
    counts['heads searched'] = len(keys)
    if not keys:
        return empty
    head_db = os.path.join(work_folder, 'heads_db')
    createFoldseekDbs.create_subdb(config, keys, all_db, head_db, work_folder)
    timer.lap('createsubdb')

    split_memory = f'{max(1, int(0.5 * config.gigs_of_ram))}G'
    hits: dict[int, dict[tuple[str, str], tuple[float, float]]] = {}
    resource_of: dict[tuple[str, str], str] = {}
    afdb_sequences: dict[tuple[str, str], str] = {}
    for resource, target_db in sorted(target_dbs.items()):
        with_sequence = resource in REDUCED_RESOURCES
        db_timer = binary.StepTimer()
        aln = os.path.join(work_folder, f'aln_{resource}')
        # -a: convertalis computes prob from the backtrace.
        binary.run(config, ['search', head_db, target_db, aln, os.path.join(work_folder, f'tmp_{resource}'), '-a',
                            '--max-seqs', config.expansion_max_seqs, '--threads', max(1, config.proc_n),
                            '--split-memory-limit', split_memory, '-v', '1'])
        db_timer.lap('search')
        out_tsv = f'{aln}.tsv'
        columns = 'query,target,prob,bits' + (',tseq' if with_sequence else '')
        binary.run(config, ['convertalis', head_db, target_db, aln, out_tsv, '--format-output', columns,
                            '--threads', max(1, config.proc_n), '-v', '1'])
        db_timer.lap('convertalis')
        n_hits = read_search_hits(out_tsv, resource, head_of_name, config.expansion_min_prob, with_sequence,
                                  hits, resource_of, afdb_sequences)
        db_timer.lap('parse')
        counts[f'hits {resource}'] = n_hits
        timer.lap(f'search {resource}')
        if config.verbosity >= 2:
            config.logger.info(f'Hit expansion: foldseek search of {len(keys)} heads against {resource}: {n_hits} hits '
                               f'({db_timer.summary()})')
    if config.verbosity >= 2:
        config.logger.info(f'Hit expansion search_heads steps: {timer.summary()}')
    return SearchResult(hits, resource_of, afdb_sequences)


# ---------------------------------------------------------------------------------------------
# Assignment

def protein_heads(prot_id: str, kept_by_protein: dict[str, set[int]], head_of: dict[int, int],
                  own_heads: dict[str, set[int]]) -> set[int]:
    """The heads searched for a protein: those of the clusters of its kept hits and its own query units."""
    kept = kept_by_protein.get(prot_id, set())
    return {head_of[structure_db_id] for structure_db_id in kept if structure_db_id in head_of} | own_heads.get(prot_id, set())


def head_ranks(head_hits: dict[tuple[str, str], tuple[float, float]], resource_of: dict) -> dict[tuple[str, str], int]:
    """The rank of every hit of one head within its database, by (prob, bits)."""
    by_resource: dict[str, list] = {}
    for chain_id, score in head_hits.items():
        by_resource.setdefault(resource_of.get(chain_id, 'other'), []).append((-score[0], -score[1], chain_id))
    ranks: dict[tuple[str, str], int] = {}
    for ranked in by_resource.values():
        ranked.sort()
        for rank, (_, _, chain_id) in enumerate(ranked, start = 1):
            ranks[chain_id] = rank
    return ranks


def best_head_ranks(heads, head_hits: dict[int, dict[tuple[str, str], tuple[float, float]]], resource_of: dict,
                    wanted: set, rank_cache: dict | None = None) -> dict[tuple[str, str], int]:
    """For the wanted (structure id, chain): the best (lowest) rank it has in the result of one of
    the heads against its database, ranked by (prob, bits) - what --max-seqs (expansion_max_seqs)
    cuts per head and database. rank_cache (head -> head_ranks) spares re-ranking heads that
    several proteins share."""
    if rank_cache is None:
        rank_cache = {}
    best: dict[tuple[str, str], int] = {}
    for head in heads:
        if head not in rank_cache:
            rank_cache[head] = head_ranks(head_hits.get(head, {}), resource_of)
        ranks = rank_cache[head]
        for chain_id in wanted:
            rank = ranks.get(chain_id)
            if rank is not None and rank < best.get(chain_id, rank + 1):
                best[chain_id] = rank
    return best


def assign_new_hits(
        kept_by_protein: dict[str, set[int]],
        head_of: dict[int, int],
        head_hits: dict[int, dict[tuple[str, str], tuple[float, float]]],
        existing_by_protein: dict[str, set[tuple[str, str]]],
        own_heads: dict[str, set[int]] | None = None) -> dict[str, list[tuple[str, str, float, float]]]:
    """Per protein its candidates: the search hits of the heads of its clusters and of its own
    heads (its query units) it does not have yet, as (structure id, chain, prob, bits), best
    probability first, then best bit score, then by id."""
    own_heads = own_heads or {}
    candidates_of: dict[str, list[tuple[str, str, float, float]]] = {}
    for prot_id in set(kept_by_protein) | set(own_heads):
        best: dict[tuple[str, str], tuple[float, float]] = {}
        for head in protein_heads(prot_id, kept_by_protein, head_of, own_heads):
            for chain_id, score in head_hits.get(head, {}).items():
                if score > best.get(chain_id, (-1.0, 0.0)):
                    best[chain_id] = score
        existing = existing_by_protein.get(prot_id, set())
        candidates = [(chain_id, score) for chain_id, score in best.items() if chain_id not in existing]
        candidates.sort(key = lambda item: (-item[1][0], -item[1][1], item[0]))
        if candidates:
            candidates_of[prot_id] = [(structure_id, chain, prob, bits) for (structure_id, chain), (prob, bits) in candidates]
    return candidates_of


def reduce_afdb_redundancy(
        config,
        candidates_of: dict[str, list[tuple[str, str, float, float]]],
        resource_of: dict[tuple[str, str], str],
        afdb_sequences: dict[tuple[str, str], str],
        own_af_hits: dict[str, dict[tuple[str, str], str]],
        work_folder: str,
        counts: dict,
        resource: str = AFDB_RESOURCE) -> dict[str, list[tuple[str, str, float, float]]]:
    """The candidates with the models of one reduced resource (AlphaFold monomers or homodimers)
    reduced to one per sequence cluster.

    The resource's candidates of all proteins and the proteins' own hits of that resource
    (own_af_hits: prot_id -> {(structure id, chain): sequence}) are clustered at
    config.expansion_afdb_cluster_min_seq_id / _coverage. A protein keeps its best candidate
    (they come sorted) of every cluster that holds none of its own hits. Candidates of the other
    DBs are untouched. Counts are prefixed with the resource.
    """
    names: dict[tuple[str, str], str] = {}
    records: list[tuple[str, str]] = []

    def add(chain_id: tuple[str, str], sequence: str) -> None:
        if chain_id not in names and sequence:
            names[chain_id] = str(len(names))
            records.append((names[chain_id], sequence))

    for candidates in candidates_of.values():
        for structure_id, chain, _, _ in candidates:
            chain_id = (structure_id, chain)
            if resource_of.get(chain_id) == resource:
                add(chain_id, afdb_sequences.get(chain_id, ''))
    n_candidates = len(names)
    for own in own_af_hits.values():
        for chain_id, sequence in own.items():
            add(chain_id, sequence)
    if n_candidates == 0:
        return candidates_of
    representative_of = mmseqs_cluster(config, records, work_folder, resource, config.expansion_afdb_cluster_min_seq_id,
                                       config.expansion_afdb_cluster_coverage)
    cluster_of = {chain_id: representative_of.get(name, name) for chain_id, name in names.items()}

    reduced: dict[str, list[tuple[str, str, float, float]]] = {}
    n_before = n_after = n_blocked = 0
    for prot_id, candidates in candidates_of.items():
        blocked = {cluster_of[chain_id] for chain_id in own_af_hits.get(prot_id, {}) if chain_id in cluster_of}
        taken: set[str] = set()
        kept = []
        for candidate in candidates:
            chain_id = (candidate[0], candidate[1])
            if resource_of.get(chain_id) != resource:
                kept.append(candidate)
                continue
            n_before += 1
            cluster = cluster_of.get(chain_id)
            if cluster is None:
                continue        # no sequence: cannot be told apart from the others
            if cluster in blocked:
                n_blocked += 1
                continue
            if cluster in taken:
                continue
            taken.add(cluster)
            kept.append(candidate)
            n_after += 1
        if kept:
            reduced[prot_id] = kept
    counts[f'{resource} candidates'] = n_before
    counts[f'{resource} kept'] = n_after
    counts[f'{resource} blocked by own hit'] = n_blocked
    counts[f'{resource} clusters'] = len(set(cluster_of.values()))
    return reduced


def cap_per_database(candidates_of: dict[str, list[tuple[str, str, float, float]]], resource_of: dict,
                     max_per_db: int) -> dict[str, list[tuple[str, str, float, float]]]:
    """Per protein at most max_per_db candidates of every database, the best ones (they come
    sorted); max_per_db <= 0 keeps all."""
    if max_per_db <= 0:
        return candidates_of
    capped = {}
    for prot_id, candidates in candidates_of.items():
        taken: dict[str, int] = {}
        kept = []
        for candidate in candidates:
            resource = resource_of.get((candidate[0], candidate[1]), 'other')
            if taken.get(resource, 0) >= max_per_db:
                continue
            taken[resource] = taken.get(resource, 0) + 1
            kept.append(candidate)
        capped[prot_id] = kept
    return capped


# Diagnostics of the expansion: rank within protein and database, best rank within a head's result
# against the database, and probability bins.
DIAGNOSTIC_RANK_BINS = (10, 50, 100, 200, 500, 1000, 2000)
DIAGNOSTIC_HEAD_RANK_BINS = (10, 50, 100, 200, 500, 1000)
DIAGNOSTIC_PROB_BINS = (0.7, 0.9, 0.99)
# Query column: the protein's new hits were aligned through its query units (LoLalign) or not (NW).
QUERY_UNITS = 'units'
QUERY_NW = 'nw'


def _rank_bin(rank: int, bins: tuple = DIAGNOSTIC_RANK_BINS) -> str:
    if rank < 1:
        return '-'      # not known
    low = 1
    for high in bins:
        if rank <= high:
            return f'{low}-{high}'
        low = high + 1
    return f'>{bins[-1]}'


def _bin_order(bins: tuple) -> dict[str, int]:
    return {label: n for n, label in enumerate([_rank_bin(1, bins)] + [_rank_bin(h + 1, bins) for h in bins])}


def _prob_bin(prob: float) -> str:
    low = None
    for high in DIAGNOSTIC_PROB_BINS:
        if prob < high:
            return f'<{high}' if low is None else f'{low}-{high}'
        low = high
    return f'>={DIAGNOSTIC_PROB_BINS[-1]}'


def expansion_diagnostics(new_hits: dict[str, list[tuple]], kept: set[tuple[str, str, str]],
                          unit_proteins: set[str] | None = None) -> list[tuple]:
    """Rows (query, database, rank bin, head rank bin, prob bin, new hits, kept by the second alignment
    round, kept rate) over the new hits (prot_id -> [(structure id, chain, prob, bits, database, rank,
    head rank)]), kept being the (prot_id, structure id, chain) the second round kept. query is
    QUERY_UNITS for the proteins in unit_proteins, QUERY_NW for the others."""
    unit_proteins = unit_proteins or set()
    table: dict[tuple, list[int]] = {}
    for prot_id, hits in new_hits.items():
        query = QUERY_UNITS if prot_id in unit_proteins else QUERY_NW
        for structure_id, chain, prob, _, resource, rank, head_rank in hits:
            key = (query, resource, _rank_bin(rank), _rank_bin(head_rank, DIAGNOSTIC_HEAD_RANK_BINS), _prob_bin(prob))
            entry = table.setdefault(key, [0, 0])
            entry[0] += 1
            entry[1] += (prot_id, structure_id, chain) in kept
    rank_order = _bin_order(DIAGNOSTIC_RANK_BINS)
    head_rank_order = _bin_order(DIAGNOSTIC_HEAD_RANK_BINS)
    rows = []
    for key, (n_new, n_kept) in sorted(table.items(), key = lambda item: (
            item[0][0], item[0][1], rank_order.get(item[0][2], 99), head_rank_order.get(item[0][3], 99), item[0][4])):
        rows.append((*key, n_new, n_kept, n_kept / n_new if n_new else 0.0))
    return rows


def write_expansion_diagnostics(config, new_hits: dict[str, list[tuple]], kept: set[tuple[str, str, str]],
                                unit_proteins: set[str] | None = None) -> None:
    """<session output folder>/expansion_diagnostics_<mode>.tsv and a log summary per query kind and database."""
    rows = expansion_diagnostics(new_hits, kept, unit_proteins)
    # outpath is the session's folder (structman_main.main), outfolder the one above it.
    outfolder = getattr(config, 'outpath', None) or getattr(config, 'outfolder', None)
    if outfolder:
        path = os.path.join(outfolder, f"{output_name('expansion_diagnostics', config.search_mode)}.tsv")
        try:
            with open(path, 'w') as f:
                f.write('query\tdatabase\trank_in_protein\trank_in_head\tfoldseek_prob\tnew_hits\tkept_by_alignment\tkept_rate\n')
                for query, resource, rank_bin, head_rank_bin, prob_bin, n_new, n_kept, rate in rows:
                    f.write(f'{query}\t{resource}\t{rank_bin}\t{head_rank_bin}\t{prob_bin}\t{n_new}\t{n_kept}\t{rate:.3f}\n')
        except OSError as err:
            config.errorlog.add_warning(f'expansion diagnostics not written to {path}: {err}')
    if config.verbosity >= 1:
        per_db: dict[tuple[str, str], list[int]] = {}
        for query, resource, _, _, _, n_new, n_kept, _ in rows:
            entry = per_db.setdefault((query, resource), [0, 0])
            entry[0] += n_new
            entry[1] += n_kept
        for query in (QUERY_UNITS, QUERY_NW):
            summary = ', '.join(f'{resource} {n_kept}/{n_new} ({n_kept / n_new:.0%})'
                                for (q, resource), (n_new, n_kept) in sorted(per_db.items()) if q == query and n_new)
            if summary:
                config.logger.info(f'Hit expansion kept by the second round, {query} (kept/new): {summary}')


def expand(
        config,
        proteins,
        kept_pairs: np.ndarray,
        query_plan,
        base_info: StructBaseInfo,
        prot_ids: list[str] | None = None) -> dict[str, list[tuple[str, str, float]]]:
    """The new hits of the proteins (prot_ids, default those with query units), from the (prot db
    id, structure db id) pairs the first alignment round kept and from the query units, as
    prot_id -> [(structure id, chain, prob, bits, database, rank within protein and database, best rank
    within a head's result against the database)]."""
    import ray
    from structman.base_utils.ray_utils import parallel_db_access

    t0 = time.time()
    timer = binary.StepTimer()
    counts: dict = {}
    if prot_ids is None:
        prot_ids = list(query_plan.proteins)
    prot_of_db_id = {proteins.get_protein_db_id(prot_id): prot_id for prot_id in prot_ids}
    kept_by_protein: dict[str, set[int]] = {}
    for prot_db_id, structure_db_id in kept_pairs.tolist():
        prot_id = prot_of_db_id.get(prot_db_id)
        if prot_id is None or structure_db_id not in base_info:
            continue
        # The unit sources are searched as their units.
        query = query_plan.proteins.get(prot_id)
        if query is not None and structure_db_id in query.unit_sources:
            continue
        kept_by_protein.setdefault(prot_id, set()).add(structure_db_id)
    own_heads = {prot_id: {-unit_id for unit_id in query.unit_ids} for prot_id, query in query_plan.proteins.items()}
    structure_db_ids = sorted({s for kept in kept_by_protein.values() for s in kept})
    counts['proteins'] = len(prot_ids)
    counts['proteins without units'] = sum(1 for prot_id in prot_ids if prot_id not in query_plan.proteins)
    counts['kept hits'] = len(structure_db_ids)
    counts['units'] = len(query_plan.units)
    timer.lap('kept pairs')

    existing_by_protein = {}
    for prot_id in prot_ids:
        structure_idx = proteins.protein_map[prot_id].structure_idx
        existing_by_protein[prot_id] = ({proteins.annotated_structures[index] for index in structure_idx.tolist()}
                                        if structure_idx is not None else set())
    # The proteins' own AlphaFold monomer and homodimer hits with their sequences, for the
    # redundancy reduction of those DBs; the round 1 base infos hold every hit of these proteins.
    kind_to_resource = {kind: resource for resource, kind in REDUCED_RESOURCES.items()}
    model_db_ids: dict[str, dict[tuple[str, str], int]] = {resource: {} for resource in REDUCED_RESOURCES}
    for db_id in base_info.rows:
        chain_id = base_info.chain_id(db_id)
        resource = kind_to_resource.get(structure_source.kind_of(chain_id[0]))
        if resource is not None:
            model_db_ids[resource][chain_id] = db_id
    own_model_hits = {resource: {prot_id: {chain_id: base_info.parse_data(db_ids[chain_id])[1]
                                           for chain_id in existing if chain_id in db_ids}
                                 for prot_id, existing in existing_by_protein.items()}
                      for resource, db_ids in model_db_ids.items()}
    timer.lap('own hits')

    work_folder = os.path.join(config.tmp_folder, f'foldseek_expansion_{os.getpid()}_{int(time.time() * 1000)}')
    os.makedirs(work_folder, exist_ok = True)
    config_ref = ray.put(config) if parallel_db_access(config) and config.proc_n > 1 else None
    try:
        head_of = cluster_structures(config, structure_db_ids, base_info, work_folder)
        heads = sorted(set(head_of.values()))
        counts['clusters'] = len(heads)
        timer.lap('cluster kept hits')
        units = [unit for unit, _ in query_plan.units.values()]
        search = search_heads(config, heads, base_info, work_folder, config_ref, counts, units = units)
        timer.lap('search heads')
        candidates_of = assign_new_hits(kept_by_protein, head_of, search.hits, existing_by_protein, own_heads = own_heads)
        for candidates in candidates_of.values():
            for structure_id, chain, _, _ in candidates:
                resource = search.resource_of.get((structure_id, chain), 'other')
                counts[f'candidates {resource}'] = counts.get(f'candidates {resource}', 0) + 1
        timer.lap('assign candidates')
        for resource in REDUCED_RESOURCES:
            candidates_of = reduce_afdb_redundancy(config, candidates_of, search.resource_of, search.afdb_sequences,
                                                   own_model_hits[resource], work_folder, counts, resource = resource)
            timer.lap(f'reduce {resource}')
    except binary.FoldseekError as err:
        config.errorlog.add_error(f'Hit expansion failed, the proteins keep their sequence search hits:\n{err}')
        return {}
    finally:
        runner.remove_work_folder(config, work_folder)
        timer.lap('remove work folder')

    candidates_of = cap_per_database(candidates_of, search.resource_of, getattr(config, 'expansion_max_new_hits_per_db', 0) or 0)
    timer.lap('cap')
    cap = getattr(config, 'expansion_max_new_hits', 0) or 0
    # (structure id, chain, prob, bits, database, rank within protein and database, best head rank)
    new_hits: dict[str, list[tuple]] = {}
    # The ranks of a head are kept while proteins still to come share it.
    heads_of = {prot_id: protein_heads(prot_id, kept_by_protein, head_of, own_heads) for prot_id in candidates_of}
    uses = Counter(head for heads in heads_of.values() for head in heads)
    rank_cache: dict[int, dict[tuple[str, str], int]] = {}
    for prot_id, candidates in candidates_of.items():
        if cap > 0:
            candidates = candidates[:cap]
        ranks_of_hit = best_head_ranks(heads_of[prot_id], search.hits, search.resource_of,
                                       {(structure_id, chain) for structure_id, chain, _, _ in candidates}, rank_cache)
        for head in heads_of[prot_id]:
            uses[head] -= 1
            if uses[head] == 0:
                rank_cache.pop(head, None)
        rank_in_db: dict[str, int] = {}
        hits = []
        for structure_id, chain, prob, bits in candidates:
            resource = search.resource_of.get((structure_id, chain), 'other')
            rank_in_db[resource] = rank_in_db.get(resource, 0) + 1
            hits.append((structure_id, chain, prob, bits, resource, rank_in_db[resource],
                         ranks_of_hit.get((structure_id, chain), 0)))
            counts[f'new hits {resource}'] = counts.get(f'new hits {resource}', 0) + 1
        new_hits[prot_id] = hits
    counts['proteins with new hits'] = len(new_hits)
    counts['new hits'] = sum(len(hits) for hits in new_hits.values())
    counts['most new hits of a protein'] = max((len(hits) for hits in new_hits.values()), default = 0)
    counts['seconds'] = round(time.time() - t0, 1)
    timer.lap('new hits and head ranks')
    if config.verbosity >= 1:
        config.logger.info(f'Hit expansion: {counts}')
    if config.verbosity >= 2:
        config.logger.info(f'Hit expansion expand steps: {timer.summary()}')
    return new_hits
