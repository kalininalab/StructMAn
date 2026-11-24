"""MODELLER homology models of input proteins, the query structures of the LoLalign stage.

A protein that has no identical structure (own PDB chain, identical AlphaFold model) is modelled
from its hits (foldseek/lolalign_stage.build_query_plan picks the templates and the windows). One
job models one window of one input:

  - every template is written as a PDB file holding exactly the template residues the window is
    aligned to, in contig order, renumbered 1..n, chain A, as ATOM records with the parent residue
    names (MODELLER would drop modified residues written as HETATM); the residues are found by
    their author ids in Parse_Data (seq_res_map), so the file matches the stored contigs;
  - the PIR alignment comes from the stored sequence alignment of the input onto the template
    (sub_infos): the target row is the window sequence, a template row has the aligned letter or
    '-' per target position, so there are no template insertion columns;
  - AutoModel builds one model (very fast refinement) in its own work folder;
  - the model is converted with model_conversion.pdb_to_mmcif, the format foldseek, the crop of
    query_units and structural_analysis read, and written as <folder>/<model id>.cif, where
    structure_source finds it (KIND_HOMOLOGY_MODEL).

The PDB format based modelling of earlier versions (template pages of Complex.getPage, multi chain
complexes, mutation highlights; called by output/massmodel and indel_analysis, both no longer
reachable) is gone; see git history before this change.
"""

import contextlib
import io
import os
import shutil
import signal
import threading
import time
from dataclasses import dataclass, field

import numpy as np
import ray

from structman.base_utils.base_utils import calculate_chunksizes, reset_logger_for_remotes
from structman.base_utils.ray_utils import parallel_db_access
from structman.lib import structure_source

# MODELLER knows the 20 standard residues; others are written as their parent or left out.
_STANDARD = frozenset('ACDEFGHIKLMNPQRSTVWY')
_TARGET_REPLACEMENTS = str.maketrans({'U': 'C', 'O': 'K', 'B': 'D', 'Z': 'E', 'J': 'L', 'X': 'G'})
_THREE = {'A': 'ALA', 'C': 'CYS', 'D': 'ASP', 'E': 'GLU', 'F': 'PHE', 'G': 'GLY', 'H': 'HIS', 'I': 'ILE',
          'K': 'LYS', 'L': 'LEU', 'M': 'MET', 'N': 'ASN', 'P': 'PRO', 'Q': 'GLN', 'R': 'ARG', 'S': 'SER',
          'T': 'THR', 'V': 'VAL', 'W': 'TRP', 'Y': 'TYR'}
# A template with fewer aligned residues it can provide is left out.
MIN_TEMPLATE_RESIDUES = 10


class ModellingError(RuntimeError):
    pass


@dataclass
class TemplateInput:
    structure_id: str
    chain: str
    residue_ids: list           # Parse_Data seq_res_map: author residue id of every contig
    template_seq: str
    # Per window position (1-based, slot 0 unused): the template contig it is aligned to, or -1.
    window_map: np.ndarray


@dataclass
class ModelJob:
    model_id: str
    target_seq: str             # the window of the input sequence
    templates: list[TemplateInput] = field(default_factory = list)


def modeller_unavailable_reason() -> str | None:
    """None if MODELLER can be imported and licensed, else why not."""
    try:
        with _quiet():
            import modeller
            modeller.Environ()
    except BaseException as err:
        return f'MODELLER is not usable: {err}'
    return None


def target_sequence(seq: str) -> str:
    """The sequence MODELLER gets for a target: non-standard letters as their parent (X as G)."""
    return seq.upper().translate(_TARGET_REPLACEMENTS)


@contextlib.contextmanager
def _quiet():
    """MODELLER writes its log and summaries to the C level stdout; it goes to /dev/null here."""
    try:
        stdout_fd = os.dup(1)
    except OSError:
        yield
        return
    import sys
    sys.stdout.flush()
    devnull = os.open(os.devnull, os.O_WRONLY)
    try:
        os.dup2(devnull, 1)
        yield
    finally:
        # What MODELLER printed through Python is still in the buffer: out with it while it goes nowhere.
        sys.stdout.flush()
        os.dup2(stdout_fd, 1)
        os.close(stdout_fd)
        os.close(devnull)


@contextlib.contextmanager
def _time_limit(seconds: int):
    """SIGALRM based limit; only in the main thread, which is where workers and the driver run."""
    if not seconds or threading.current_thread() is not threading.main_thread():
        yield
        return

    def _on_timeout(signum, frame):
        raise TimeoutError(f'MODELLER took longer than {seconds}s')

    previous = signal.signal(signal.SIGALRM, _on_timeout)
    signal.alarm(int(seconds))
    try:
        yield
    finally:
        signal.alarm(0)
        signal.signal(signal.SIGALRM, previous)


def write_template(config, template: TemplateInput, path: str) -> str:
    """Writes the aligned residues of a template (see the module docstring) and returns its PIR row
    over the window; residues that cannot be provided (no atoms, non-standard letters) become '-'."""
    import biotite.structure as struc
    import biotite.structure.io.pdb as pdbio
    import biotite.structure.io.pdbx as pdbx

    source = structure_source.mmcif_source(template.structure_id, config)
    if source is None:
        raise ModellingError(f'no mmCIF for {template.structure_id}')
    text = source.text if source.path is None else structure_source._read_text(source.path)
    cif = pdbx.CIFFile.read(io.StringIO(text))
    atoms = pdbx.get_structure(cif, model = 1, use_author_fields = True)
    atoms = atoms[(atoms.chain_id == template.chain) & (atoms.element != 'H') & (atoms.element != 'D')]
    residue_keys = np.array([f'{number}{code}' for number, code in zip(atoms.res_id.tolist(), atoms.ins_code.tolist())])

    row = []
    parts = []
    for contig in template.window_map[1:].tolist():
        if contig <= 0:
            row.append('-')
            continue
        letter = template.template_seq[contig - 1]
        residue = atoms[residue_keys == str(template.residue_ids[contig - 1])] if letter in _STANDARD else None
        if residue is None or len(residue) == 0:
            row.append('-')
            continue
        residue = residue.copy()
        residue.res_id[:] = len(parts) + 1
        residue.ins_code[:] = ''
        residue.chain_id[:] = 'A'
        residue.hetero[:] = False
        residue.res_name[:] = _THREE[letter]
        parts.append(residue)
        row.append(letter)
    if len(parts) < MIN_TEMPLATE_RESIDUES:
        raise ModellingError(f'{template.structure_id}:{template.chain} provides only {len(parts)} aligned residues')
    pdb_file = pdbio.PDBFile()
    pdb_file.set_structure(struc.concatenate(parts))
    pdb_file.write(path)
    return ''.join(row)


def build_model(config, job: ModelJob, folder: str) -> str | None:
    """Builds the model of one job into <folder>/<model id>.cif; None on success, else the error."""
    work = os.path.join(folder, f'work_{job.model_id}')
    os.makedirs(work, exist_ok = True)
    cwd = os.getcwd()
    try:
        target = target_sequence(job.target_seq)
        rows = []
        for nr, template in enumerate(job.templates, start = 1):
            try:
                rows.append((f't{nr}', write_template(config, template, os.path.join(work, f't{nr}.pdb'))))
            except ModellingError as err:
                if config.verbosity >= 3:
                    config.logger.info(f'Modelling {job.model_id}: template skipped, {err}')
        if not rows:
            return 'no usable template'
        with open(os.path.join(work, 'alignment.pir'), 'w') as f:
            f.write(f'>P1;target\nsequence:target:::::::0.00: 0.00\n{target}*\n')
            for code, row in rows:
                f.write(f'>P1;{code}\nstructureX:{code}:FIRST:A:LAST:A::::\n{row}*\n')

        os.chdir(work)
        with _time_limit(getattr(config, 'model_timeout', 1800)), _quiet():
            import modeller
            from modeller import automodel
            from modeller.automodel import refine
            modeller.log.none()
            env = modeller.Environ()
            env.io.hetatm = False
            env.io.atom_files_directory = [work]
            model = automodel.AutoModel(env, alnfile = 'alignment.pir', knowns = [code for code, _ in rows], sequence = 'target')
            model.starting_model = 1
            model.ending_model = 1
            model.md_level = refine.very_fast
            model.make()
        outputs = [output for output in model.outputs if output.get('failure') is None]
        if not outputs:
            return f'MODELLER produced no model: {model.outputs[0].get("failure") if model.outputs else "no output"}'
        with open(os.path.join(work, outputs[0]['name'])) as f:
            pdb_text = f.read()

        from structman.lib import model_conversion
        cif_text, sequences = model_conversion.pdb_to_mmcif(pdb_text, job.model_id)
        if sequences.get('A') != target:
            return f'the model sequence differs from the target ({len(sequences.get("A", ""))} vs {len(target)} residues)'
        with open(os.path.join(folder, f'{job.model_id}.cif'), 'w') as f:
            f.write(cif_text)
        return None
    except BaseException as err:
        return f'{type(err).__name__}: {err}'
    finally:
        os.chdir(cwd)
        if getattr(config, 'verbosity', 0) < 6:
            shutil.rmtree(work, ignore_errors = True)


def _build_models_body(config, jobs: list[ModelJob], folder: str) -> list[tuple[str, str | None, float]]:
    results = []
    for job in jobs:
        t0 = time.time()
        results.append((job.model_id, build_model(config, job, folder), time.time() - t0))
    return results


@ray.remote(num_cpus = 1, max_calls = 1)
def _build_models(config, jobs, folder):
    reset_logger_for_remotes(config)
    return _build_models_body(config, jobs, folder)


def build_models(config, jobs: list[ModelJob], folder: str, config_ref = None) -> dict[str, tuple[str | None, float]]:
    """Builds the models of the jobs into folder; model id -> (error or None, seconds).

    One ray task per job (MODELLER uses one core), serially without ray."""
    os.makedirs(folder, exist_ok = True)
    if not jobs:
        return {}
    if parallel_db_access(config) and config.proc_n > 1 and len(jobs) > 1:
        if config_ref is None:
            config_ref = ray.put(config)
        n_chunks = min(len(jobs), 4 * config.proc_n)
        small, big, n_small, n_big = calculate_chunksizes(n_chunks, len(jobs))
        futures = []
        start = 0
        for size in [big] * n_big + [small] * n_small:
            if size > 0:
                futures.append(_build_models.remote(config_ref, jobs[start:start + size], folder))
                start += size
        results = [result for chunk in ray.get(futures) for result in chunk]
    else:
        results = _build_models_body(config, jobs, folder)
    return {model_id: (error, seconds) for model_id, error, seconds in results}
