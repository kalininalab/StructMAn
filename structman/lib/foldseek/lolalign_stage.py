"""LoLalign in place of the Needleman-Wunsch alignment of the input proteins to their hits.

LoLalign aligns structures, and an input protein is a sequence, so structures stand in for it,
its query units (query_units.py):
  - its own chain, for a PDB chain input ('1ABC-1:A', always among its hits), or an AlphaFold
    monomer hit with the same sequence;
  - an AlphaFold model the input is part of (100% identity, the input covering at least
    config.query_model_min_coverage of its positions), cropped to the residues the protein maps
    to, so a domain input is represented by that domain only;
  - for a protein longer than its AlphaFold hit and identical to it, the fragments of the split
    model, each serving the positions it covers best (query_units.assign_fragments);
  - for every other protein, a MODELLER model of the protein itself (modelling.py), built from its
    hits of at least config.model_template_min_seq_id identity that together cover at least
    config.model_min_coverage of it, in windows for long inputs; each represented segment of a
    model is a unit (_modelled_queries).
A protein without query units keeps the sequence alignment for all its hits.

Every other hit of a protein is aligned to its units by LoLalign, and the protein reaches the hit
through both alignments (compose_query_units). The sources of the units (the AlphaFold model or
own chain, a model's templates) keep the sequence alignment. A pair LoLalign gives no alignment
for (a structure foldseek cannot read, a chain it drops) falls back to the sequence alignment in
align(). Proteins that share a unit (isoforms, mutants) share its LoLalign runs.

prepare() runs in paraAlignment before the alignment tasks start; they get its LolContext.
"""

import bisect
import os
import time
from typing import NamedTuple

import numpy as np
import ray

from structman.base_utils.base_utils import calculate_chunksizes, reset_logger_for_remotes
from structman.base_utils.ray_utils import parallel_db_access
from structman.lib import globalAlignment
from structman.lib import mmcifParser
from structman.lib import structure_source
from structman.lib.database.retrieval_2 import StructBaseInfo
from structman.lib.foldseek import binary, query_units, runner, stores
from structman.lib.foldseek.query_units import ProteinQuery, QueryPlan, UnitRegistry

ALIGNMENT_METHODS = ('lolalign', 'nw')

# Values of Alignment_N.Method.
METHOD_SEQUENCE = 0
METHOD_LOLALIGN = 1

# Below this many sequence alignments for the query model choice, ray costs more than it saves.
MIN_PARALLEL_QUERY_MODEL_ALIGNMENTS = 200


class LolContext(NamedTuple):
    """What align() needs: ObjectRefs under ray, the stores themselves otherwise."""
    pair_store: object      # stores.PairStore
    query_units: object     # stores.QueryUnitStore


def lolalign_enabled(config) -> bool:
    """Whether this run uses LoLalign; logs once why not when it was asked for."""
    if getattr(config, 'alignment_method', 'nw') != 'lolalign':
        return False
    if config.fast_pdb_annotation:
        # Whole-PDB runs (~1e8 hits) stay with the sequence alignment for now.
        return False
    reason = binary.lolalign_unavailable_reason(config)
    if reason is not None:
        if not getattr(config, '_lolalign_warned', False):
            config.logger.warning(f'alignment_method=lolalign, but {reason}; using the sequence alignment')
            config._lolalign_warned = True
        return False
    return True


# ---------------------------------------------------------------------------------------------
# Query models

def _input_coverage(sub_infos: np.ndarray, seq_len: int) -> float:
    return float((sub_infos[1:] > 0).sum()) / seq_len if seq_len > 0 else 0.0


def _align_candidates_body(config, tasks: list[tuple]) -> list[tuple[str, object, float, float, np.ndarray]]:
    """tasks: (prot_id, seq, candidate key, structure id, chain, seq_res_map, template_seq);
    returns (prot_id, candidate key, seq_id, input coverage, sub_infos)."""
    aligner_class = globalAlignment.init_bp_aligner_class()
    results = []
    for prot_id, seq, structure_db_id, structure_id, chain, seq_res_map, template_seq in tasks:
        align_out = globalAlignment.alignBioPython(config, prot_id, seq, structure_id, None, chain,
                                                   seq_info = (seq_res_map, template_seq), aligner_class = aligner_class)
        if isinstance(align_out, str):
            continue
        _, seq_id, sub_infos, _, _, _, _, _ = align_out
        if sub_infos is None or seq_id is None:
            continue
        results.append((prot_id, structure_db_id, seq_id, _input_coverage(sub_infos, len(seq)), sub_infos))
    return results


@ray.remote(max_calls = 1)
def _align_candidates(config, tasks):
    reset_logger_for_remotes(config)
    return _align_candidates_body(config, tasks)


def _run_candidate_alignments(config, tasks: list[tuple], config_ref = None) -> list[tuple]:
    if not tasks:
        return []
    if not (parallel_db_access(config) and config.proc_n > 1 and len(tasks) >= MIN_PARALLEL_QUERY_MODEL_ALIGNMENTS):
        return _align_candidates_body(config, tasks)
    small, big, n_small, n_big = calculate_chunksizes(min(config.proc_n, len(tasks)), len(tasks))
    if config_ref is None:
        config_ref = ray.put(config)
    futures = []
    start = 0
    for size in [big] * n_big + [small] * n_small:
        if size > 0:
            futures.append(_align_candidates.remote(config_ref, tasks[start:start + size]))
            start += size
    results = []
    for chunk_results in ray.get(futures):
        results.extend(chunk_results)
    return results


def _single_unit_query(registry: UnitRegistry, structure_id: str, chain: str, source_db_id: int,
                       model_seq: str, contigs: np.ndarray) -> ProteinQuery:
    """One unit: the model cropped to the protein's mapped span (AlphaFold models only; a PDB chain
    input maps onto its own chain whole)."""
    span = query_units.mapped_span(contigs)
    if span is None:
        span = (1, len(model_seq))
    if structure_source.kind_of(structure_id) != structure_source.KIND_AFDB:
        span = (1, len(model_seq))
    unit_id = registry.get(structure_id, chain, span[0], span[1], model_seq)
    contigs = contigs.astype(np.int32, copy = True)
    contigs[0] = -1
    unit_of_pos = np.where(contigs > 0, unit_id, -1).astype(np.int32)
    return ProteinQuery((unit_id,), (int(source_db_id),), unit_of_pos, contigs)


def _multi_unit_query(registry: UnitRegistry, parts: list[tuple[str, str, str, np.ndarray, int]],
                      part_of_pos: np.ndarray, contig_of_pos: np.ndarray) -> ProteinQuery | None:
    """One unit per part that serves positions; parts: (structure id, chain, model sequence, the
    protein's whole mapping onto it, source db id or 0); part_of_pos/contig_of_pos as
    query_units.assign_fragments gives them. None if no part serves a position."""
    unit_ids, unit_sources = [], []
    unit_of_pos = np.full(len(part_of_pos), -1, dtype = np.int32)
    for index, (structure_id, chain, model_seq, full_map, source_db_id) in enumerate(parts):
        served = part_of_pos == index
        if not served.any():
            continue
        # The crop spans everything of the model the protein maps to, not just the positions it
        # serves: LoLalign places a whole fragment more reliably than a few hundred residues of
        # it, above all in repeat proteins. Only AlphaFold models are cropped, as in
        # _single_unit_query.
        span = query_units.mapped_span(full_map)
        if span is None or structure_source.kind_of(structure_id) != structure_source.KIND_AFDB:
            span = (1, len(model_seq))
        unit_id = registry.get(structure_id, chain, span[0], span[1], model_seq)
        unit_of_pos[served] = unit_id
        unit_ids.append(unit_id)
        unit_sources.append(int(source_db_id))
    if not unit_ids:
        return None
    return ProteinQuery(tuple(unit_ids), tuple(unit_sources), unit_of_pos, contig_of_pos)


def _fragment_queries(config, registry: UnitRegistry, fallbacks: dict[str, tuple[str, str, int, dict]],
                      sequences: dict[str, str], config_ref, counts: dict,
                      failed: dict[str, tuple[int, float, float]] | None = None) -> dict[str, ProteinQuery]:
    """Query units from the fragments of split AlphaFold models.

    fallbacks: prot_id -> (accession, AF structure id of its hit, the hit's db id, {structure id:
    db id} of its AF hits). Fragments are fetched once per accession. failed, when given, gets
    (fragments, seq_id, coverage) of the proteins whose fragments miss the thresholds.
    """
    from structman.lib.database import afdb_retrieval

    fragments_of: dict[str, list[tuple[str, int, str]]] = {}
    tasks = []
    for prot_id, (accession, _, _, _) in fallbacks.items():
        if accession not in fragments_of:
            fragments_of[accession] = afdb_retrieval.model_fragments(accession, config)
        fragments = fragments_of[accession]
        if len(fragments) < 2:
            continue
        seq = sequences[prot_id]
        for structure_id, _, fragment_seq in fragments:
            tasks.append((prot_id, seq, structure_id, structure_id, 'A', list(range(1, len(fragment_seq) + 1)), fragment_seq))

    maps: dict[str, dict[str, np.ndarray]] = {}
    for prot_id, structure_id, _, _, sub_infos in _run_candidate_alignments(config, tasks, config_ref):
        maps.setdefault(prot_id, {})[structure_id] = sub_infos

    queries: dict[str, ProteinQuery] = {}
    for prot_id, fragment_maps in maps.items():
        accession, _, _, hit_db_ids = fallbacks[prot_id]
        fragments = [fragment for fragment in fragments_of[accession] if fragment[0] in fragment_maps]
        seq = sequences[prot_id]
        fragment_of_pos, contig_of_pos = query_units.assign_fragments(
            [fragment_maps[structure_id] for structure_id, _, _ in fragments], [len(fseq) for _, _, fseq in fragments])
        seq_id, coverage = query_units.identity_of(seq, [fseq for _, _, fseq in fragments], fragment_of_pos, contig_of_pos)
        if not is_identical(seq_id) or coverage < config.query_model_min_coverage:
            if failed is not None:
                failed[prot_id] = (len(fragments), seq_id, coverage)
            continue
        parts = [(structure_id, 'A', fragment_seq, fragment_maps[structure_id], hit_db_ids.get(structure_id, 0))
                 for structure_id, _, fragment_seq in fragments]
        query = _multi_unit_query(registry, parts, fragment_of_pos, contig_of_pos)
        if query is None:
            continue
        queries[prot_id] = query
        counts['fragmented'] += 1
    return queries


def is_identical(seq_id: float) -> bool:
    return seq_id >= 1.0 - 1e-9


def homology_models_enabled(config) -> bool:
    """Whether non-identical proteins get MODELLER models as query structures; logs once why not."""
    if not getattr(config, 'homology_models', False):
        return False
    from structman.lib import modelling
    reason = modelling.modeller_unavailable_reason()
    if reason is not None:
        if not getattr(config, '_modeller_warned', False):
            config.logger.warning(f'homology_models=1, but {reason}; non-identical proteins keep the sequence alignment')
            config._modeller_warned = True
        return False
    return True


def _modelled_queries(
        config,
        registry: UnitRegistry,
        base_info: StructBaseInfo,
        prot_ids: list[str],
        sequences: dict[str, str],
        stored_hits: dict[str, list[int]],
        aligned: dict[str, dict[int, tuple[float, float, np.ndarray]]],
        config_ref,
        counts: dict) -> tuple[dict[str, ProteinQuery], dict[str, tuple]]:
    """Query units from MODELLER models of the proteins (modelling.py).

    Templates are the protein's hits of at least model_template_min_seq_id identity (resolution
    up to res_thresh), picked per window to cover it (query_units.select_tiles). A window
    represents the positions its templates cover plus internal gaps of up to model_max_gap; a model
    is built if the represented positions of all windows reach model_min_coverage of the input.
    Every represented segment of a model gives a unit (a crop of the model), and the templates are
    the protein's unit sources. Returns the queries and, per protein, (windows modelled, templates,
    coverage, error or None) for the log.
    """
    from structman.lib import modelling

    tasks = []
    for prot_id in prot_ids:
        done = aligned.setdefault(prot_id, {})
        for db_id in stored_hits.get(prot_id, []):
            if db_id in done:
                continue
            structure_id, chain = base_info.chain_id(db_id)
            seq_res_map, template_seq = base_info.parse_data(db_id)
            tasks.append((prot_id, sequences[prot_id], db_id, structure_id, chain, seq_res_map, template_seq))
    for prot_id, db_id, seq_id, coverage, sub_infos in _run_candidate_alignments(config, tasks, config_ref):
        aligned[prot_id][db_id] = (seq_id, coverage, sub_infos)

    # Per protein its windows: (first, last, template db ids, represented mask, model id).
    windows_of: dict[str, list[list]] = {}
    tried: dict[str, tuple] = {}
    jobs: list[modelling.ModelJob] = []
    model_of_key: dict[tuple, str] = {}
    for prot_id in prot_ids:
        seq = sequences[prot_id]
        eligible = [(db_id, seq_id, sub_infos) for db_id, (seq_id, _, sub_infos) in sorted(aligned[prot_id].items())
                    if seq_id >= config.model_template_min_seq_id and base_info.resolution(db_id) <= config.option_res_thresh]
        if not eligible:
            tried[prot_id] = (0, 0, 0.0, None)
            continue
        represented_union = np.zeros(len(seq) + 1, dtype = bool)
        windows = []
        for first, last in query_units.model_windows(len(seq), config.model_window, config.model_window_step):
            restricted = []
            for _, _, sub_infos in eligible:
                window_map = np.full(len(seq) + 1, -1, dtype = np.int32)
                window_map[first:last + 1] = sub_infos[first:last + 1]
                restricted.append(window_map)
            picked = query_units.select_tiles(restricted, [seq_id for _, seq_id, _ in eligible],
                                              query_units.TILE_MIN_GAIN, query_units.TILE_MAX_UNITS)
            if not picked:
                continue
            covered = np.zeros(len(seq) + 1, dtype = bool)
            for index in picked:
                covered |= restricted[index] > 0
            represented = query_units.represented_positions(covered, config.model_max_gap)
            kept = np.zeros(len(seq) + 1, dtype = bool)
            for segment_first, segment_last in query_units.segments(represented):
                kept[segment_first:segment_last + 1] = True
            if not kept.any():
                continue
            represented_union |= kept
            windows.append([first, last, [eligible[index][0] for index in picked],
                            [restricted[index] for index in picked], kept, None])
        coverage = float(represented_union.sum()) / len(seq)
        n_templates = len({db_id for window in windows for db_id in window[2]})
        tried[prot_id] = (len(windows), n_templates, coverage, None)
        if coverage < config.model_min_coverage:
            continue
        for window in windows:
            first, last, template_ids, window_maps, _, _ = window
            key = (seq[first - 1:last], tuple(template_ids))
            model_id = model_of_key.get(key)
            if model_id is None:
                model_id = f'{structure_source.HOMOLOGY_MODEL_PREFIX}{len(model_of_key) + 1}'
                model_of_key[key] = model_id
                templates = []
                for db_id, window_map in zip(template_ids, window_maps):
                    structure_id, chain = base_info.chain_id(db_id)
                    seq_res_map, template_seq = base_info.parse_data(db_id)
                    templates.append(modelling.TemplateInput(
                        structure_id, chain, seq_res_map, template_seq,
                        np.concatenate(([-1], window_map[first:last + 1])).astype(np.int32)))
                jobs.append(modelling.ModelJob(model_id, seq[first - 1:last], templates))
            window[5] = model_id
        windows_of[prot_id] = windows

    t0 = time.time()
    results = modelling.build_models(config, jobs, config.homology_model_folder, config_ref)
    counts['models built'] = sum(1 for error, _ in results.values() if error is None)
    counts['models failed'] = len(results) - counts['models built']
    counts['modelling seconds'] = round(time.time() - t0, 1)
    if config.verbosity >= 2:
        for model_id, (error, seconds) in sorted(results.items()):
            if error is not None:
                config.logger.info(f'Modelling {model_id} failed after {seconds:.1f}s: {error}')

    queries: dict[str, ProteinQuery] = {}
    for prot_id, windows in windows_of.items():
        seq = sequences[prot_id]
        built = [window for window in windows if results.get(window[5], ('missing', 0))[0] is None]
        if not built:
            tried[prot_id] = tried[prot_id][:3] + ('no model built',)
            continue
        window_maps = []
        for first, last, _, _, kept, _ in built:
            contigs = np.where(kept, np.arange(len(seq) + 1) - first + 1, -1).astype(np.int32)
            window_maps.append(contigs)
        part_of_pos, contig_of_pos = query_units.assign_fragments(window_maps, [last - first + 1 for first, last, *_ in built])
        unit_ids, sources = [], []
        unit_of_pos = np.full(len(seq) + 1, -1, dtype = np.int32)
        for index, (first, last, template_ids, _, kept, model_id) in enumerate(built):
            model_seq = modelling.target_sequence(seq[first - 1:last])
            for segment_first, segment_last in query_units.segments(kept):
                served = np.zeros(len(seq) + 1, dtype = bool)
                served[segment_first:segment_last + 1] = True
                served &= part_of_pos == index
                if not served.any():
                    continue
                unit_id = registry.get(model_id, 'A', segment_first - first + 1, segment_last - first + 1, model_seq)
                unit_of_pos[served] = unit_id
                unit_ids.append(unit_id)
            sources.extend(db_id for db_id in template_ids if db_id not in sources)
        contig_of_pos = np.where(unit_of_pos > 0, contig_of_pos, -1).astype(np.int32)
        if not unit_ids:
            continue
        queries[prot_id] = ProteinQuery(tuple(unit_ids), tuple(sources), unit_of_pos, contig_of_pos)
        counts['modelled'] += 1
        counts['model units'] += len(unit_ids)
    return queries, tried


def _log_query_plan(
        config,
        base_info: StructBaseInfo,
        registry: UnitRegistry,
        queries: dict[str, ProteinQuery],
        sequences: dict[str, str],
        modelled_ids: set[str],
        unplaced: set[str],
        aligned: dict[str, dict[int, tuple[float, float, np.ndarray]]],
        tried: dict[str, tuple]) -> None:
    """One log line per modelled protein with its units, and per protein without query units with
    its best hit (sequence alignment measures) and what the modelling reached."""
    def chain_name(db_id: int) -> str:
        return mmcifParser.make_chain_id(*base_info.chain_id(db_id))

    for prot_id in sorted(modelled_ids):
        query = queries[prot_id]
        units = []
        for unit_id in query.unit_ids:
            unit, _ = registry.units[unit_id]
            units.append(f'{unit.structure_id} {unit.start}-{unit.end}')
        n_windows, n_templates, coverage, _ = tried[prot_id]
        templates = ', '.join(chain_name(db_id) for db_id in query.unit_sources)
        config.logger.info(f'LoLalign modelled: {prot_id} (len {len(sequences[prot_id])}): {n_windows} window'
                           f'{"" if n_windows == 1 else "s"}, coverage {coverage:.3f}, units {", ".join(units)}; '
                           f'templates {templates}')

    for prot_id in sorted(unplaced):
        hits = aligned.get(prot_id, {})
        text = f'LoLalign not placed: {prot_id} (len {len(sequences[prot_id])}, {len(hits)} aligned hit{"" if len(hits) == 1 else "s"})'
        if hits:
            db_id, (seq_id, coverage, _) = max(hits.items(), key = lambda item: item[1][0] * item[1][1])
            text += f': best {chain_name(db_id)} seq_id {seq_id:.3f} coverage {coverage:.3f}'
        if prot_id in tried:
            n_windows, n_templates, coverage, error = tried[prot_id]
            if n_templates == 0:
                text += f'; no template of seq_id >= {config.model_template_min_seq_id:.2f}'
            else:
                text += f'; modelling: {n_templates} template{"" if n_templates == 1 else "s"}, coverage {coverage:.3f}'
                if error:
                    text += f', {error}'
        config.logger.info(text)


def build_query_plan(
        config,
        proteins,
        prot_ids: list[str],
        structure_columns: tuple[np.ndarray, np.ndarray, np.ndarray],
        base_info: StructBaseInfo,
        config_ref = None) -> tuple[QueryPlan, dict[str, int]]:
    """The query units of the proteins, and counts.

    identical: own chain or identical AlphaFold model; identical subsequence: an AlphaFold model
    the input is part of (100% identity, coverage >= query_model_min_coverage), cropped;
    identical fragmented: the fragments of a split AlphaFold model. All other proteins with hits
    are modelled (homology_models); those left are not placed and keep the sequence alignment.
    """
    _, structure_db_id, _ = structure_columns
    counts = {'identical': 0, 'identical subsequence': 0, 'identical fragmented': 0, 'modelled': 0, 'model units': 0,
              'cropped': 0, 'not placed': 0}
    registry = UnitRegistry()
    queries: dict[str, ProteinQuery] = {}
    tasks: list[tuple] = []
    sequences: dict[str, str] = {}
    af_hits: dict[str, dict[str, int]] = {}
    # Per protein its hits with a stored structure (the template candidates).
    stored_hits: dict[str, list[int]] = {}
    timer = binary.StepTimer()

    for prot_id in prot_ids:
        structure_idx = proteins.protein_map[prot_id].structure_idx
        seq = proteins.get_sequence(prot_id)
        if structure_idx is None or len(structure_idx) == 0 or not isinstance(seq, str) or len(seq) == 0:
            continue
        sequences[prot_id] = seq

        own_chain = mmcifParser.split_chain_id(prot_id) if mmcifParser.is_assembly_chain_id(prot_id) else None
        candidates: list[int] = []
        hits: list[int] = []
        for index in structure_idx.tolist():
            structure_id, chain = proteins.annotated_structures[index]
            candidate_db_id = int(structure_db_id[index])
            if candidate_db_id not in base_info:
                continue
            if candidate_db_id not in hits:
                hits.append(candidate_db_id)
            if own_chain is not None and (structure_id, chain) == own_chain:
                candidates.insert(0, candidate_db_id)
            elif structure_source.kind_of(structure_id) == structure_source.KIND_AFDB:
                candidates.append(candidate_db_id)
                af_hits.setdefault(prot_id, {})[structure_id] = candidate_db_id
        stored_hits[prot_id] = hits
        if not candidates:
            continue

        identical_candidate = None
        for candidate_db_id in candidates:
            if base_info.parse_data(candidate_db_id)[1] == seq:
                identical_candidate = candidate_db_id
                break
        if identical_candidate is not None:
            structure_id, chain = base_info.chain_id(identical_candidate)
            queries[prot_id] = _single_unit_query(registry, structure_id, chain, identical_candidate, seq,
                                                  np.arange(len(seq) + 1, dtype = np.int32))
            counts['identical'] += 1
            continue

        for candidate_db_id in candidates:
            structure_id, chain = base_info.chain_id(candidate_db_id)
            seq_res_map, template_seq = base_info.parse_data(candidate_db_id)
            tasks.append((prot_id, seq, candidate_db_id, structure_id, chain, seq_res_map, template_seq))
    timer.lap('candidates')

    best: dict[str, tuple[float, int, np.ndarray]] = {}
    # A protein longer than its AlphaFold hit, identical where they overlap: a split model.
    fallbacks: dict[str, tuple[str, str, int, dict]] = {}
    # All alignments; the modelling reuses them.
    aligned: dict[str, dict[int, tuple[float, float, np.ndarray]]] = {}
    for prot_id, candidate_db_id, seq_id, coverage, sub_infos in _run_candidate_alignments(config, tasks, config_ref):
        aligned.setdefault(prot_id, {})[candidate_db_id] = (seq_id, coverage, sub_infos)
        if not is_identical(seq_id):
            continue
        if coverage < config.query_model_min_coverage:
            structure_id, _ = base_info.chain_id(candidate_db_id)
            fragment = query_units.parse_fragment_id(structure_id[3:]) if structure_id.startswith('AF-') else None
            if fragment is not None and len(sequences[prot_id]) > len(base_info.parse_data(candidate_db_id)[1]):
                fallbacks[prot_id] = (fragment[0], structure_id, candidate_db_id, af_hits.get(prot_id, {}))
            continue
        if prot_id not in best or coverage > best[prot_id][0]:
            best[prot_id] = (coverage, candidate_db_id, sub_infos)
    timer.lap(f'candidate alignments ({len(tasks)})')

    for prot_id, (_, candidate_db_id, sub_infos) in best.items():
        structure_id, chain = base_info.chain_id(candidate_db_id)
        queries[prot_id] = _single_unit_query(registry, structure_id, chain, candidate_db_id,
                                              base_info.parse_data(candidate_db_id)[1], sub_infos)
        counts['identical subsequence'] += 1
        fallbacks.pop(prot_id, None)

    if fallbacks:
        fragment_counts = {'fragmented': 0}
        queries.update(_fragment_queries(config, registry, fallbacks, sequences, config_ref, fragment_counts))
        counts['identical fragmented'] = fragment_counts['fragmented']
    timer.lap('fragments')

    remaining = sorted(prot_id for prot_id in sequences if prot_id not in queries)
    modelled: dict[str, ProteinQuery] = {}
    tried: dict[str, tuple] = {}
    if remaining and homology_models_enabled(config):
        modelled, tried = _modelled_queries(config, registry, base_info, remaining, sequences, stored_hits, aligned,
                                            config_ref, counts)
        queries.update(modelled)
    timer.lap('homology models')

    unplaced = set(sequences) - set(queries)
    counts['not placed'] = len(unplaced)
    if config.verbosity >= 2:
        _log_query_plan(config, base_info, registry, queries, sequences, set(modelled), unplaced, aligned, tried)
    counts['cropped'] = sum(1 for query in queries.values()
                            if any(registry.units[unit_id][0].cropped for unit_id in query.unit_ids))
    counts['units'] = len(registry.units)
    timer.lap('plan log')
    if config.verbosity >= 2:
        config.logger.info(f'LoLalign query plan steps: {timer.summary()}')
    return QueryPlan(registry.units, queries), counts


def compose_query_units(seq: str, template_seq: str, query, pair_store: stores.PairStore, hit_db_id: int):
    """The protein mapped onto a hit through its query units: (coverage, seq_id, sub_infos, backmap)
    and the LoLalign scores, or None when no unit has a LoLalign alignment to the hit.

    Each unit maps the positions it serves; the mappings are merged, and where two units disagree
    about the hit the merge keeps its largest collinear part. The scores are those of the unit that
    maps most.
    """
    unit_ids, _, unit_of_pos, contig_of_pos = query
    parts = []
    for unit_id in unit_ids.tolist():
        pair = stores.lookup_pair(pair_store, unit_id, hit_db_id)
        if pair is None:
            continue
        q_contigs, t_contigs, scores = pair
        unit_map = contig_of_pos if len(unit_ids) == 1 else np.where(unit_of_pos == unit_id, contig_of_pos, -1)
        out = globalAlignment.compose_structural_mapping(seq, template_seq, unit_map, q_contigs, t_contigs)
        if out is not None:
            parts.append((int((out[2] > 0).sum()), out, scores))
    if not parts:
        return None
    best = max(parts, key = lambda part: part[0])
    if len(parts) == 1:
        return best[1], best[2]
    merged = np.full(len(seq) + 1, -1, dtype = np.int32)
    for _, out, _ in parts:
        merged = np.where(out[2] > 0, out[2], merged)
    statistics = globalAlignment.mapping_statistics(seq, template_seq, collinear_part(merged))
    return (statistics if statistics is not None else best[1]), best[2]


def collinear_part(sub_infos: np.ndarray) -> np.ndarray:
    """sub_infos reduced to its largest collinear part: the longest strictly increasing run of
    template contigs along the positions (patience sorting); the other positions become -1."""
    positions = np.flatnonzero(sub_infos > 0)
    contigs = sub_infos[positions].tolist()
    if len(contigs) < 2 or all(a < b for a, b in zip(contigs, contigs[1:])):
        return sub_infos
    tails: list[int] = []          # contig at the end of the best run of each length
    tail_index: list[int] = []     # its index in contigs
    previous = [-1] * len(contigs)
    for i, contig in enumerate(contigs):
        length = bisect.bisect_left(tails, contig)
        if length == len(tails):
            tails.append(contig)
            tail_index.append(i)
        else:
            tails[length] = contig
            tail_index[length] = i
        previous[i] = tail_index[length - 1] if length > 0 else -1
    keep = np.zeros(len(contigs), dtype = bool)
    i = tail_index[-1]
    while i >= 0:
        keep[i] = True
        i = previous[i]
    reduced = np.full_like(sub_infos, -1)
    reduced[positions[keep]] = sub_infos[positions[keep]]
    return reduced


# ---------------------------------------------------------------------------------------------
# The stage

def collect_pairs(
        config,
        proteins,
        plan: QueryPlan,
        structure_columns: tuple[np.ndarray, np.ndarray, np.ndarray],
        base_info: StructBaseInfo,
        hit_idx: dict[str, np.ndarray] | None = None) -> np.ndarray:
    """The distinct (query unit, hit structure db id) pairs to align, as an (n, 2) int64 array.

    The hits of a protein are its structure_idx, or hit_idx[prot_id] when given (the new hits of
    the second alignment round); the sources of its units are no pairs, they keep the sequence
    alignment."""
    _, structure_db_id, _ = structure_columns
    parts = []
    for prot_id, query in plan.proteins.items():
        idx = proteins.protein_map[prot_id].structure_idx if hit_idx is None else hit_idx.get(prot_id)
        if idx is None or len(idx) == 0:
            continue
        hits = np.unique(structure_db_id[idx]).astype(np.int64)
        hits = hits[(hits != 0) & ~np.isin(hits, np.array(query.unit_sources, dtype = np.int64))]
        # align() skips these before aligning anything.
        hits = np.array([hit for hit in hits.tolist() if hit in base_info and base_info.resolution(hit) <= config.option_res_thresh],
                        dtype = np.int64)
        for unit_id in query.unit_ids:
            if len(hits) > 0:
                parts.append(np.column_stack((np.full(len(hits), unit_id, dtype = np.int64), hits)))
    if not parts:
        return np.empty((0, 2), dtype = np.int64)
    return np.unique(np.concatenate(parts), axis = 0)


# The persistent foldseek DB (createFoldseekDbs resource) that holds the structures of a kind.
PERSISTENT_RESOURCE_OF_KIND = {
    structure_source.KIND_PDB_ASSEMBLY: 'pdb',
    structure_source.KIND_AFDB: 'afdb',
    structure_source.KIND_AFDB_HOMO: 'afdb_homo',
    structure_source.KIND_AFDB_HETERO: 'afdb_hetero',
    structure_source.KIND_COMPLEX_MODEL: 'complex_models',
}
STAGED = 'staged'


class EntryDb(NamedTuple):
    """The entries of a foldseek DB that take part in align_pairs, by local id (structure db id of a
    target, minus the unit id of a query unit)."""
    path: str
    key_of: dict        # local id -> foldseek key
    id_of_name: dict    # entry name -> local id
    lengths: dict       # foldseek key -> number of residues


def _add_entry(db: EntryDb, local_id: int, name: str, key: int, entry_seq: str) -> None:
    db.key_of[local_id] = key
    db.id_of_name[name] = local_id
    db.lengths[key] = len(entry_seq)


def persistent_targets(config, chain_ids: dict[int, tuple[str, str]], base_info: StructBaseInfo, work_folder: str,
                       aligner_class, contig_maps: dict, counts: dict) -> dict[str, EntryDb]:
    """The targets taken from the persistent foldseek DBs (structman update foldseek_db), per resource,
    with their contig maps added to contig_maps. A chain is taken from there only when its entry
    fits its Parse_Data; any other (not in the DB, another version of the structure) gets staged."""
    if not getattr(config, 'lolalign_persistent_dbs', True):
        return {}
    from structman.scripts import createFoldseekDbs

    db_paths = createFoldseekDbs.foldseek_db_paths(config)
    if not db_paths:
        return {}
    resource_of_structure: dict[str, str | None] = {}
    db_id_of_name: dict[str, dict[str, int]] = {}
    for db_id, (structure_id, chain) in chain_ids.items():
        if structure_id not in resource_of_structure:
            resource_of_structure[structure_id] = PERSISTENT_RESOURCE_OF_KIND.get(structure_source.kind_of(structure_id, config))
        resource = resource_of_structure[structure_id]
        if resource in db_paths:
            db_id_of_name.setdefault(resource, {})[createFoldseekDbs.entry_name(resource, structure_id, chain)] = db_id

    targets: dict[str, EntryDb] = {}
    for resource, ids in sorted(db_id_of_name.items()):
        keys = runner.lookup_keys(db_paths[resource], set(ids))
        if not keys:
            continue
        sub_path = os.path.join(work_folder, f'persistent_{resource}')
        runner.create_subdb(config, keys.values(), db_paths[resource], sub_path)
        sequences = runner.read_sequences(config, sub_path)
        target = EntryDb(sub_path, {}, {}, {})
        for name, key in keys.items():
            entry_seq = sequences.get(name)
            if entry_seq is None:
                continue
            db_id = ids[name]
            template_seq = base_info.parse_data(db_id)[1]
            mapping = runner.contig_map(entry_seq, template_seq, aligner_class)
            if mapping is None:
                counts['chains not fitting their foldseek DB'] += 1
                continue
            counts['chains aligned to Parse_Data'] += entry_seq != template_seq
            contig_maps[db_id] = mapping
            _add_entry(target, db_id, name, key, entry_seq)
        counts[f'chains from foldseek DB {resource}'] = len(target.key_of)
        if target.key_of:
            targets[resource] = target
    return targets


def align_pairs(config, pairs: np.ndarray, units: dict, base_info: StructBaseInfo, work_folder: str,
                config_ref = None) -> tuple[stores.PairStore, dict[str, int]]:
    """LoLalign of the (query unit, hit) pairs; their aligned contigs as a PairStore.

    The hits come from the persistent foldseek DBs where possible (persistent_targets); the query
    units and the other hits are staged into a foldseek DB of this run.
    """
    counts = {'pairs': len(pairs), 'units': 0, 'structures': 0, 'structures staged': 0, 'missing structures': 0,
              'unmapped chains': 0, 'chains not fitting their foldseek DB': 0, 'aligned pairs': 0,
              'chains aligned to Parse_Data': 0}
    if len(pairs) == 0:
        return stores.build_pair_store([]), counts
    timer = binary.StepTimer()
    os.makedirs(work_folder, exist_ok = True)

    unit_ids = sorted(set(pairs[:, 0].tolist()))
    target_db_ids = sorted(set(pairs[:, 1].tolist()))
    chain_ids = {db_id: base_info.chain_id(db_id) for db_id in target_db_ids}
    counts['units'] = len(unit_ids)
    counts['structures'] = len({structure_id for structure_id, _ in chain_ids.values()})

    timer.lap('chain ids')

    # Per needed chain and unit: its foldseek key and the map of its foldseek residues onto its
    # contigs. Unit ids are negative here, to keep them apart from the structure db ids.
    aligner_class = globalAlignment.init_bp_aligner_class()
    contig_maps: dict[int, np.ndarray] = {}
    targets = persistent_targets(config, chain_ids, base_info, work_folder, aligner_class, contig_maps, counts)
    from_persistent = {db_id for target in targets.values() for db_id in target.key_of}
    timer.lap('persistent DBs')

    to_stage = {db_id: chain_id for db_id, chain_id in chain_ids.items() if db_id not in from_persistent}
    db_id_of_chain = {chain_id: db_id for db_id, chain_id in to_stage.items()}
    structure_ids = sorted({structure_id for structure_id, _ in to_stage.values()})
    counts['structures staged'] = len(structure_ids)
    structure_folder = os.path.join(work_folder, 'structures')
    staged, missing = runner.stage_structures(structure_ids, structure_folder, config, config_ref)
    timer.lap('stage structures')
    staged_units, missing_units = runner.stage_units([units[unit_id][0] for unit_id in unit_ids], structure_folder, config, config_ref)
    timer.lap('stage units')
    counts['missing structures'] = len(missing) + len(missing_units)
    if not staged_units:
        return stores.build_pair_store([]), counts

    db_path = os.path.join(work_folder, 'structures_db')
    runner.build_structure_db(config, structure_folder, db_path)
    timer.lap('createdb')
    entries = runner.read_entries(config, db_path)
    timer.lap('read entries')

    run_db = EntryDb(db_path, {}, {}, {})
    for name, (key, entry_seq) in entries.items():
        unit_entry = runner.parse_unit_entry_name(name)
        if unit_entry is not None:
            unit_id, chain = unit_entry
            if unit_id not in staged_units or units[unit_id][0].chain != chain:
                continue
            unit, model_seq = units[unit_id]
            counts['chains aligned to Parse_Data'] += entry_seq != model_seq[unit.start - 1:unit.end]
            mapping = runner.unit_contig_map(entry_seq, unit, model_seq, aligner_class)
            local_id = -unit_id
        else:
            parsed = runner.parse_entry_name(name)
            if parsed is None or parsed[0] not in staged:
                continue
            local_id = db_id_of_chain.get((staged[parsed[0]], parsed[1]))
            if local_id is None:
                continue    # a chain no pair needs: symmetry copies, other entities
            template_seq = base_info.parse_data(local_id)[1]
            # contig_map is the identity for equal sequences, a BioPython alignment otherwise.
            counts['chains aligned to Parse_Data'] += entry_seq != template_seq
            mapping = runner.contig_map(entry_seq, template_seq, aligner_class)
        if mapping is None:
            counts['unmapped chains'] += 1
            continue
        contig_maps[local_id] = mapping
        _add_entry(run_db, local_id, name, key, entry_seq)
    targets[STAGED] = run_db

    # The pairs by the DB of their target.
    db_of_target = {db_id: tag for tag, target in targets.items() for db_id in target.key_of if db_id > 0}
    key_pairs: dict[str, list[tuple[int, int]]] = {}
    for q, t in pairs.tolist():
        tag = db_of_target.get(t)
        if -q in run_db.key_of and tag is not None:
            key_pairs.setdefault(tag, []).append((run_db.key_of[-q], targets[tag].key_of[t]))
    timer.lap('contig maps')

    outputs = []
    for tag, tag_pairs in sorted(key_pairs.items()):
        target = targets[tag]
        tag_outputs = runner.run_lolalign(config, db_path, target.path, np.array(tag_pairs, dtype = np.int64).reshape(-1, 2),
                                          run_db.lengths, target.lengths, work_folder, tag = f'{tag}_')
        outputs.extend((target, output) for output in tag_outputs)
    timer.lap('lolalign bins')

    rows = []
    for target, output in outputs:
        for query, target_name, qstart, tstart, cigar, scores in runner.read_lolalign_rows(output):
            q_local = run_db.id_of_name.get(query)
            t_db_id = target.id_of_name.get(target_name)
            if q_local is None or t_db_id is None or q_local >= 0 or t_db_id <= 0:
                continue
            q_contigs, t_contigs = runner.aligned_contigs(cigar, qstart, tstart, contig_maps[q_local], contig_maps[t_db_id])
            if len(q_contigs) == 0:
                continue
            rows.append((-q_local, t_db_id, q_contigs, t_contigs, scores))
    counts['aligned pairs'] = len(rows)
    timer.lap('read output')
    pair_store = stores.build_pair_store(rows)
    timer.lap('pair store')
    if config.verbosity >= 2:
        config.logger.info(f'LoLalign align_pairs steps: {timer.summary()}')
    return pair_store, counts


def prepare(
        config,
        proteins,
        prot_ids: list[str],
        structure_columns: tuple[np.ndarray, np.ndarray, np.ndarray],
        db_id_vectors: np.ndarray,
        base_info_stores: list,
        query_plan: QueryPlan | None = None,
        hit_idx: dict[str, np.ndarray] | None = None) -> tuple[LolContext | None, QueryPlan | None]:
    """Query units and LoLalign for the proteins about to be aligned.

    Returns the context for align() and the query plan; (None, None) only if LoLalign failed. A
    plan without proteins gives an empty context: align() then aligns every protein by sequence,
    and still reports the kept pairs the hit expansion needs. The second alignment round passes
    the plan of the first one, and its new hits as hit_idx.
    """
    t0 = time.time()
    timer = binary.StepTimer()
    base_info = StructBaseInfo(db_id_vectors, base_info_stores)
    timer.lap('base infos')
    if query_plan is None and getattr(config, 'homology_model_folder', None) is None:
        # Before any ray.put of the config: the staging tasks find the models through it.
        # serializedPipeline.paraAlignment removes it when the chunk's alignment is done.
        config.homology_model_folder = os.path.join(config.tmp_folder, f'homology_models_{os.getpid()}_{int(time.time() * 1000)}')
    config_ref = ray.put(config) if parallel_db_access(config) and config.proc_n > 1 else None

    if query_plan is None:
        if config.verbosity >= 1:
            config.logger.info(f'LoLalign with foldseek {binary.foldseek_version(config)} ({binary.foldseek_binary(config)})')
        query_plan, unit_counts = build_query_plan(config, proteins, prot_ids, structure_columns, base_info, config_ref)
        timer.lap('query plan')
        if config.verbosity >= 2:
            config.logger.info(f'LoLalign query units: {unit_counts} ({time.time() - t0:.1f}s)')
    else:
        query_plan = query_plan.restricted(prot_ids)
    if not query_plan.proteins:
        pair_store = stores.build_pair_store([])
    else:
        pairs = collect_pairs(config, proteins, query_plan, structure_columns, base_info, hit_idx)
        timer.lap('collect pairs')
        work_folder = os.path.join(config.tmp_folder, f'foldseek_{os.getpid()}_{int(time.time() * 1000)}')
        os.makedirs(work_folder, exist_ok = True)
        try:
            pair_store, pair_counts = align_pairs(config, pairs, query_plan.units, base_info, work_folder, config_ref)
            timer.lap('align pairs')
        except binary.FoldseekError as err:
            config.errorlog.add_error(f'LoLalign failed, all proteins keep the sequence alignment:\n{err}')
            return None, None
        finally:
            runner.remove_work_folder(config, work_folder)
            timer.lap('remove work folder')

        if config.verbosity >= 2:
            config.logger.info(f'LoLalign pairs: {pair_counts} ({time.time() - t0:.1f}s in total)')

    unit_store = stores.build_query_unit_store(
        {proteins.get_protein_db_id(prot_id): query for prot_id, query in query_plan.proteins.items()})
    if parallel_db_access(config):
        context = LolContext(ray.put(pair_store), ray.put(unit_store))
    else:
        context = LolContext(pair_store, unit_store)
    timer.lap('context')
    if config.verbosity >= 2:
        config.logger.info(f'LoLalign prepare steps ({"first" if hit_idx is None else "second"} round): {timer.summary()}')
    return context, query_plan


def remove_model_folder(config) -> None:
    """Removes the run's homology models (kept for inspection at debug verbosity)."""
    folder = getattr(config, 'homology_model_folder', None)
    config.homology_model_folder = None
    if folder is None:
        return
    if config.verbosity >= 6:
        config.logger.info(f'Homology models kept: {folder}')
        return
    import shutil
    shutil.rmtree(folder, ignore_errors = True)
