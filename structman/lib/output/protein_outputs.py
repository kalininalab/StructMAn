"""The per-protein outputs, written in parallel: the rows of the classification, feature,
interface, interacting positions and expanded feature tables, and the alignment matrices.

All of them depend on one protein at a time (the interface numbers count within a protein, a
matrix is one protein's), so the session's proteins are cut into groups and every group is one
task (protein_group_outputs) that reads its own positions, structures and alignments and writes:

- its table rows into part files <output folder>/.parts_<mode>/<group>.<table>.tsv, each with
  the table's header, as classification.class_and_feature_table_main_loop writes them;
- its proteins' matrices straight into alignments_<mode>/.

It returns only what the driver (classification.classificationOutput, or
alignments.create_alignment_matrices for the matrices alone) needs for the session wide tables.
assemble_table then joins the parts of a table, in group order, under one header.

The groups run as ray tasks with ray (database.parallel_db_access), else in a plain loop. Their
selects hold one of model_select_slots connection slots (database_core_functions.slot_lock):
rendering and writing, most of the time, run on every core, the reads stay within what the
server takes.

Rows come out by protein (prot_db_id order) and, within a protein, by position number.
"""
import contextlib
import os
import shutil
import time
from concurrent.futures import ThreadPoolExecutor

import ray

from structman.base_utils.base_utils import reset_logger_for_remotes, unpack
from structman.base_utils.config_class import Config, output_name
from structman.base_utils.ray_utils import parallel_db_access, ray_init
from structman.lib.database import database
from structman.lib.database.database_core_functions import slot_lock
from structman.lib.database.retrieval import get_alignment_data, get_structure_alignment_context
from structman.lib.output import alignments as alignments_package
from structman.lib.output import classification
from structman.lib.output.feature import init_feature_table
from structman.lib.output.interfaces import init_aggregated_interface_table

# Groups per core: enough that a few big proteins do not leave the other cores idle at the end.
GROUPS_PER_CORE = 2
# Threads that copy the parts of a table into the assembled file.
ASSEMBLY_THREADS = 16
COPY_CHUNK = 64 * 1024 * 1024


def table_suffixes(n_features: int | None) -> list[str]:
    """The part tables, as suffixes of an output stem, in the order they are assembled."""
    suffixes = ['classification.tsv', 'features.tsv', 'interfaces.tsv']
    if n_features is not None:
        ip_file, exp_file = classification.interacting_positions_files('', n_features)
        suffixes.append(ip_file[1:])
        if exp_file is not None:
            suffixes.append(exp_file[1:])
    return suffixes


def proteins_of_positions(config: Config, position_ids) -> dict[int, int]:
    """{internal position id: prot_db_id}, two ints a position."""
    return {pos_id: row[0] for pos_id, row in database._select_position_columns(config, position_ids, ['Protein']).items()}


def protein_groups(position_counts: dict[int, int], n_groups: int) -> list[list[int]]:
    """The proteins in prot_db_id order, cut into at most about n_groups contiguous groups of
    similar position counts; a protein above the target size makes a group of its own."""
    proteins = sorted(position_counts)
    if not proteins:
        return []
    total = sum(max(1, position_counts[prot]) for prot in proteins)
    target = max(1, -(-total // max(1, n_groups)))
    groups: list[list[int]] = []
    current: list[int] = []
    size = 0
    for prot in proteins:
        n = max(1, position_counts[prot])
        if current and size + n > target:
            groups.append(current)
            current = []
            size = 0
        current.append(prot)
        size += n
    groups.append(current)
    return groups


def _read_lock_factory(lock_file: str | None, n_slots: int):
    if lock_file is None:
        return contextlib.nullcontext
    return lambda: slot_lock(lock_file, n_slots)


def _read_positions(config: Config, position_ids, protein_rank: dict[int, int], read_lock):
    """getPositions rows of these positions, by protein (protein_rank) and position number, and
    the structure ids they recommend."""
    bins: list[list[int]] = [[] for _ in range(20)]
    for internal_pos_db_id in position_ids:
        bins[internal_pos_db_id % 100].append(internal_pos_db_id // 100)
    rows = []
    struct_ids = set()
    with read_lock():
        for db_nr, pos_db_ids in enumerate(bins):
            if len(pos_db_ids) == 0:
                continue
            shard_rows, shard_struct_ids = database.get_positions_shard(db_nr, config, pos_db_ids)
            rows.extend(shard_rows)
            struct_ids.update(shard_struct_ids)
    rows.sort(key=lambda row: (protein_rank.get(row[2], len(protein_rank)), row[1], row[0]))
    return rows, struct_ids


def protein_group_outputs(config: Config, task: dict, lock_file: str | None = None, n_slots: int = 1) -> dict:
    """The outputs of one group of proteins (see the module doc). task (build_tasks):

    group, prot_db_ids, position_ids, protein_dict, tag_map, snv_map, snv_tag_map,
    position_interface_map, interface_dict: the group's slices of the driver's maps;
    tables, matrices: what to write; parts_folder, alignment_folder; n_features
    (classification.interacting_positions_features); clusters: whether Protein has
    Redundancy_Clusters; pos_info: whether to return pos_info_map (the pos-pos table).
    """
    reset_logger_for_remotes(config)
    t0 = time.time()
    read_lock = _read_lock_factory(lock_file, n_slots)
    protein_rank = {prot: rank for rank, prot in enumerate(task['prot_db_ids'])}

    rows, struct_ids = _read_positions(config, task['position_ids'], protein_rank, read_lock)
    t_positions = time.time()

    result = {'group': task['group'], 'stem': None, 'position_dict': {}, 'pos_info_map': {},
              'written': 0, 'written_nr': 0, 'skipped': 0, 'n_positions': len(rows)}

    annotations = {} if task['matrices'] else None
    if task['tables']:
        position_interface_map = task['position_interface_map']
        for _, recommended_residue in (position_interface_map or {}).values():
            # '<structure id>:<chain> <contig>': the structure's Parse_Data turns the contig into
            # the residue id the interface table shows.
            if recommended_residue is not None:
                struct_ids.add(recommended_residue.split(':', 1)[0])
        with read_lock():
            structure_data_list = database.get_parse_data_from_struct_ids(list(struct_ids), config)
        structure_data_dict: dict = {}
        for _, struct_id, chain, packed_parse_data in structure_data_list:
            (seq_res_map, _) = unpack(packed_parse_data)
            structure_data_dict.setdefault(struct_id, {})[chain] = seq_res_map

        stem = os.path.join(task['parts_folder'], f'{task["group"]:06d}')
        result['stem'] = stem
        # Ray retries a task whose worker died, and the table openers append: the retry
        # would add its header and rows behind the dead attempt's. Unlinked rather than
        # truncated, so an attempt still writing goes on into a file nobody reads.
        for suffix in table_suffixes(task['n_features']):
            with contextlib.suppress(FileNotFoundError):
                os.remove(f'{stem}.{suffix}')
        classification_output, class_f = classification.init_classification_table(f'{stem}.classification.tsv')
        feature_output, feat_f = init_feature_table(f'{stem}.features.tsv')
        if config.ppi_data_available:
            interface_output, interface_f = init_aggregated_interface_table(f'{stem}.interfaces.tsv')
        else:
            interface_output = interface_f = None
        interacting, ip_f, exp_f = classification.open_interacting_positions_files(
            config, stem, task['n_features'], read_lock=read_lock)

        pos_info_map: dict = {}
        _, _, position_dict, _ = classification.class_and_feature_table_main_loop(
            task['snv_map'], rows, task['protein_dict'], task['tag_map'], structure_data_dict,
            pos_info_map, position_interface_map, task['interface_dict'], task['snv_tag_map'],
            config,
            classification_output, class_f,
            interface_output, interface_f,
            feature_output, feat_f,
            alignment_annotations=annotations,
            interacting=interacting, ip_f=ip_f, exp_f=exp_f,
            log_timings=False)
        result['position_dict'] = position_dict
        if task['pos_info']:
            result['pos_info_map'] = pos_info_map
    elif annotations is not None:
        annotations = alignments_package.annotations_from_rows(rows)
    t_tables = time.time()

    if task['matrices']:
        prot_db_ids = task['prot_db_ids']
        with read_lock():
            alignment_map = get_alignment_data(config, prot_db_ids)
        structure_db_ids = set()
        for alignments_for_protein in alignment_map.values():
            structure_db_ids.update(alignments_for_protein.keys())
        with read_lock():
            structure_context = get_structure_alignment_context(config, structure_db_ids)
            clusters_of_protein = (alignments_package.collect_redundancy_clusters(config, prot_db_ids, check_column=False)
                                   if task['clusters'] else {})
        for prot_db_id in prot_db_ids:
            if prot_db_id not in task['protein_dict']:
                result['skipped'] += 1
                continue
            written, written_nr, skipped = alignments_package.write_protein_matrices(
                config, task['alignment_folder'], task['protein_dict'][prot_db_id], alignment_map.get(prot_db_id),
                structure_context, annotations.get(prot_db_id), clusters_of_protein.get(prot_db_id))
            result['written'] += written
            result['written_nr'] += written_nr
            result['skipped'] += skipped
    t_matrices = time.time()

    result['times'] = (t_positions - t0, t_tables - t_positions, t_matrices - t_tables)
    return result


@ray.remote(max_calls=1)
def remote_protein_group_outputs(config, task, lock_file, n_slots):
    return protein_group_outputs(config, task, lock_file=lock_file, n_slots=n_slots)


def build_tasks(
        protein_of_position: dict[int, int],
        protein_dict: dict,
        n_groups: int,
        prot_db_ids=None,
        tag_map: dict | None = None,
        snv_map: dict | None = None,
        snv_tag_map: dict | None = None,
        position_interface_map: dict | None = None,
        interface_dict: dict | None = None) -> list[dict]:
    """The group tasks, with each group's slices of the maps (see protein_group_outputs). The
    proteins are those of the positions, plus prot_db_ids (proteins without session positions
    still get their matrix)."""
    positions_of_protein: dict[int, list[int]] = {}
    for internal_pos_db_id, prot_db_id in protein_of_position.items():
        positions_of_protein.setdefault(prot_db_id, []).append(internal_pos_db_id)
    for prot_db_id in (prot_db_ids or ()):
        positions_of_protein.setdefault(prot_db_id, [])

    groups = protein_groups({prot: len(ids) for prot, ids in positions_of_protein.items()}, n_groups)
    tasks = []
    for group, prots in enumerate(groups):
        position_ids = [pos for prot in prots for pos in positions_of_protein[prot]]
        task = {
            'group': group,
            'prot_db_ids': prots,
            'position_ids': position_ids,
            'protein_dict': {prot: protein_dict[prot] for prot in prots if prot in protein_dict},
            'tag_map': {pos: tag_map[pos] for pos in position_ids} if tag_map is not None else {},
            'snv_map': {},
            'snv_tag_map': {},
            'position_interface_map': None,
            'interface_dict': None,
        }
        if snv_map is not None:
            for pos in position_ids:
                if pos in snv_map:
                    task['snv_map'][pos] = dict(snv_map[pos])
                    for snv_db_id in snv_map[pos]:
                        task['snv_tag_map'][snv_db_id] = snv_tag_map[snv_db_id]
        if position_interface_map is not None:
            group_interfaces = {pos: position_interface_map[pos] for pos in position_ids if pos in position_interface_map}
            task['position_interface_map'] = group_interfaces
            task['interface_dict'] = {interface_db_id: interface_dict[interface_db_id]
                                      for interface_db_id, _ in group_interfaces.values()}
        tasks.append(task)
    return tasks


def run_tasks(config: Config, tasks: list[dict], lock_folder: str) -> list[dict]:
    """protein_group_outputs of every task, under ray when parallel_db_access, the biggest first;
    the results in task order."""
    results: list[dict | None] = [None] * len(tasks)
    if not parallel_db_access(config):
        for index, task in enumerate(tasks):
            results[index] = protein_group_outputs(config, task)
        return results

    from structman.lib.database.afdb_retrieval import model_select_slots

    ray_init(config, stop_existing=False)
    conf_ref = ray.put(config)
    lock_file = os.path.join(lock_folder, 'output_select.lock')
    n_slots = model_select_slots(config)
    queue = sorted(range(len(tasks)), key=lambda index: len(tasks[index]['position_ids']) + len(tasks[index]['prot_db_ids']))
    max_in_flight = max(1, int(config.proc_n))
    pending: dict = {}
    while queue or pending:
        while queue and len(pending) < max_in_flight:
            index = queue.pop()
            pending[remote_protein_group_outputs.remote(conf_ref, tasks[index], lock_file, n_slots)] = index
        done, _ = ray.wait(list(pending), num_returns=1)
        for ref in done:
            results[pending.pop(ref)] = ray.get(ref)
    return results


def _copy_range(src_path: str, src_offset: int, dst_fd: int, dst_offset: int, count: int) -> None:
    """count bytes of src_path from src_offset to dst_fd at dst_offset: copy_file_range (no copy
    through user space; on NFS 4.2 a server side copy), else read and pwrite."""
    with open(src_path, 'rb') as src:
        src_fd = src.fileno()
        try:
            while count > 0:
                n = os.copy_file_range(src_fd, dst_fd, min(count, COPY_CHUNK), src_offset, dst_offset)
                if n == 0:
                    break
                src_offset += n
                dst_offset += n
                count -= n
        except (AttributeError, OSError):
            # No copy_file_range here, or not between these files: the rest goes the plain way.
            pass
        while count > 0:
            data = os.pread(src_fd, min(count, COPY_CHUNK), src_offset)
            if not data:
                raise OSError(f'{src_path}: ended {count} bytes early')
            written = os.pwrite(dst_fd, data, dst_offset)
            src_offset += written
            dst_offset += written
            count -= written


def assemble_table(part_paths: list[str], target: str, threads: int = ASSEMBLY_THREADS) -> int:
    """target = the header line of the parts (all equal, ValueError otherwise) and their bodies, in
    order, copied in parallel to their offsets. Missing and empty parts are skipped; with none
    left the target is an empty file. Returns the number of bytes."""
    header = None
    pieces = []
    for path in part_paths:
        if not os.path.isfile(path):
            continue
        size = os.path.getsize(path)
        if size == 0:
            continue
        with open(path, 'rb') as f:
            part_header = f.readline()
        if header is None:
            header = part_header
        elif part_header != header:
            raise ValueError(f'{path}: its header differs from the first part of {target}')
        if size > len(part_header):
            pieces.append((path, len(part_header), size - len(part_header)))

    if os.path.isfile(target):
        os.remove(target)
    with open(target, 'wb') as f:
        if header is None:
            return 0
        f.write(header)
    total = len(header) + sum(count for _, _, count in pieces)
    fd = os.open(target, os.O_WRONLY)
    try:
        os.ftruncate(fd, total)
        offsets = []
        offset = len(header)
        for _, _, count in pieces:
            offsets.append(offset)
            offset += count
        with ThreadPoolExecutor(max_workers=max(1, min(threads, len(pieces) or 1))) as pool:
            futures = [pool.submit(_copy_range, path, src_offset, fd, dst_offset, count)
                       for (path, src_offset, count), dst_offset in zip(pieces, offsets)]
            for future in futures:
                future.result()
    finally:
        os.close(fd)
    return total


def write_protein_outputs(
        config: Config,
        outfolder: str,
        outfile: str | None,
        protein_of_position: dict[int, int],
        protein_dict: dict,
        prot_db_ids=None,
        tables: bool = True,
        matrices: bool = False,
        tag_map: dict | None = None,
        snv_map: dict | None = None,
        snv_tag_map: dict | None = None,
        position_interface_map: dict | None = None,
        interface_dict: dict | None = None,
        n_features: int | None = None,
        pos_info: bool = False,
        n_groups: int | None = None) -> dict:
    """Write the per-protein outputs of a session (see the module doc): with tables, the tables
    <outfile>.<table>; with matrices, alignments_<mode>/. Returns {'position_dict', 'pos_info_map'}
    merged over the groups. n_groups: GROUPS_PER_CORE per core under ray, else one."""
    t0 = time.time()
    parallel = parallel_db_access(config)
    if n_groups is None:
        n_groups = max(1, GROUPS_PER_CORE * int(config.proc_n)) if parallel else 1

    parts_folder = os.path.join(outfolder, f'.parts_{config.search_mode}')
    if os.path.isdir(parts_folder):
        shutil.rmtree(parts_folder)
    os.makedirs(parts_folder)
    alignment_folder = alignments_package.alignment_folder_of(config, outfolder)
    if matrices:
        os.makedirs(alignment_folder, exist_ok=True)
    clusters = False
    if matrices:
        from structman.lib import repairDB
        clusters = repairDB.has_redundancy_clusters_column(config)

    tasks = build_tasks(protein_of_position, protein_dict, n_groups, prot_db_ids=prot_db_ids,
                        tag_map=tag_map, snv_map=snv_map, snv_tag_map=snv_tag_map,
                        position_interface_map=position_interface_map if config.ppi_data_available else None,
                        interface_dict=interface_dict)
    for task in tasks:
        task.update(tables=tables, matrices=matrices, parts_folder=parts_folder, alignment_folder=alignment_folder,
                    n_features=n_features, clusters=clusters, pos_info=pos_info)
    t1 = time.time()

    results = run_tasks(config, tasks, parts_folder)
    t2 = time.time()

    merged = {'position_dict': {}, 'pos_info_map': {}}
    for result in results:
        merged['position_dict'].update(result['position_dict'])
        merged['pos_info_map'].update(result['pos_info_map'])

    assembled = {}
    if tables:
        suffixes = table_suffixes(n_features)
        if not config.ppi_data_available:
            suffixes.remove('interfaces.tsv')
        for suffix in suffixes:
            parts = [f'{result["stem"]}.{suffix}' for result in results if result['stem'] is not None]
            assembled[suffix] = assemble_table(parts, f'{outfile}.{suffix}')
    shutil.rmtree(parts_folder, ignore_errors=True)
    t3 = time.time()

    if config.verbosity >= 2:
        slowest = max(results, key=lambda result: sum(result['times']), default=None)
        summary = (f'protein outputs: {len(tasks)} groups ({"ray" if parallel else "serial"}), '
                   f'{len(merged["position_dict"]) if tables else sum(r["n_positions"] for r in results)} positions; '
                   f'tasks {t1 - t0:.1f} s, groups {t2 - t1:.1f} s, assembly {t3 - t2:.1f} s')
        if slowest is not None:
            summary += (f'; slowest group {slowest["group"]} ({len(tasks[slowest["group"]]["prot_db_ids"])} proteins, '
                        f'{slowest["n_positions"]} positions): read {slowest["times"][0]:.1f} s, '
                        f'tables {slowest["times"][1]:.1f} s, matrices {slowest["times"][2]:.1f} s')
        if assembled:
            summary += '; ' + ', '.join(f'{suffix} {size / 2**20:.0f} MiB' for suffix, size in assembled.items())
        config.logger.info(summary)
    if matrices and config.verbosity >= 1:
        config.logger.info(
            f'create_alignment_matrices: wrote {sum(r["written"] for r in results)} alignment matrices '
            f'({sum(r["written_nr"] for r in results)} non-redundant) to {alignment_folder} '
            f'({sum(r["skipped"] for r in results)} proteins skipped)')
    return merged
