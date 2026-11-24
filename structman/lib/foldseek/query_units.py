"""Query units: the structures that stand in for an input protein in the LoLalign stage.

A unit is a model (or the input's own PDB chain) cut to a contig range: the residues from the
first to the last one the protein's positions map to. A protein whose input is one domain of a
longer protein so gets only that domain as query structure, and LoLalign, its scores and the hit
expansion describe that region rather than the whole model. A protein longer than an AlphaFold
model (AFDB splits proteins over 2700 residues into fragments F1, F2, ... of 1400 residues, shifted
by 200) gets one unit per fragment, each serving the positions it covers best. A protein none of
these places gets its units from any of its hits that together cover it (select_tiles), served
the same way.

Contigs stay in the numbering of the source model (1-based, its Parse_Data / model sequence), so
the per-position contigs of a protein need no translation; runner.unit_contig_map connects a
staged (cropped) unit to them.
"""

import re
from dataclasses import dataclass
from typing import NamedTuple

import numpy as np

# AFDB monomer model ids of the SQL database: '<accession>-F<n>', where createModelDbs (through
# base_utils.disect_filename) appended '-F1' to ids shorter than 11 characters: Q8WZ42-F2-F1.
FRAGMENT_ID_RE = re.compile(r'^(?P<accession>.+?)-F(?P<nr>[0-9]+)(?:-F1)?$')

# select_tiles: a hit must add this many positions to be taken, and at most this many are taken
# (each unit is LoLaligned against all hits of the protein).
TILE_MIN_GAIN = 10
TILE_MAX_UNITS = 10


@dataclass(frozen = True)
class QueryUnit:
    unit_id: int
    structure_id: str
    chain: str
    start: int          # first contig of the crop
    end: int            # last contig of the crop
    model_length: int   # contigs of the whole source model

    @property
    def cropped(self) -> bool:
        return self.start > 1 or self.end < self.model_length

    @property
    def entry_stem(self) -> str:
        return f'u{self.unit_id}'


class ProteinQuery(NamedTuple):
    unit_ids: tuple[int, ...]
    # Structure db ids of the units' sources that are hits of the protein (0 where a source is no
    # hit): per unit its source for the units of a hit or AlphaFold model, the templates for a
    # homology model. These hits keep the sequence alignment.
    unit_sources: tuple[int, ...]
    # Per input position (1-based, slot 0 unused): its unit and the contig of the unit's model, or -1.
    unit_of_pos: np.ndarray
    contig_of_pos: np.ndarray


@dataclass
class QueryPlan:
    units: dict[int, tuple[QueryUnit, str]]     # unit id -> (unit, sequence of the whole model)
    proteins: dict[str, ProteinQuery]

    def restricted(self, prot_ids) -> 'QueryPlan':
        proteins = {prot_id: self.proteins[prot_id] for prot_id in prot_ids if prot_id in self.proteins}
        unit_ids = {unit_id for query in proteins.values() for unit_id in query.unit_ids}
        return QueryPlan({unit_id: self.units[unit_id] for unit_id in unit_ids}, proteins)


class UnitRegistry:
    """Hands out unit ids, one per distinct (structure, chain, crop): isoforms and mutants that map
    onto the same region share a unit and so its LoLalign runs."""

    def __init__(self):
        self.units: dict[int, tuple[QueryUnit, str]] = {}
        self._ids: dict[tuple[str, str, int, int], int] = {}

    def get(self, structure_id: str, chain: str, start: int, end: int, model_seq: str) -> int:
        key = (structure_id, chain, start, end)
        unit_id = self._ids.get(key)
        if unit_id is None:
            unit_id = len(self._ids) + 1
            self._ids[key] = unit_id
            self.units[unit_id] = (QueryUnit(unit_id, structure_id, chain, start, end, len(model_seq)), model_seq)
        return unit_id


def mapped_span(contigs: np.ndarray) -> tuple[int, int] | None:
    mapped = contigs[contigs > 0]
    if len(mapped) == 0:
        return None
    return int(mapped.min()), int(mapped.max())


def parse_fragment_id(model_id: str) -> tuple[str, int] | None:
    """'Q8WZ42-F2-F1' -> ('Q8WZ42', 2); None for ids that are no AFDB fragment ids."""
    match = FRAGMENT_ID_RE.match(model_id)
    if match is None:
        return None
    return match.group('accession'), int(match.group('nr'))


def assign_fragments(fragment_maps: list[np.ndarray], fragment_lengths: list[int]) -> tuple[np.ndarray, np.ndarray]:
    """Per input position the fragment that serves it and the fragment contig, -1 if none maps it.

    fragment_maps are the protein's mappings onto the fragments (or any other models), in the
    layout of sub_infos. A
    position goes to the fragment that maps it farthest from the fragment's ends - AlphaFold is
    least reliable at the cut ends of a fragment -, ties to the first fragment.
    """
    maps = np.vstack(fragment_maps).astype(np.int64)                 # fragments x (n + 1)
    lengths = np.asarray(fragment_lengths, dtype = np.int64)[:, None]
    distance = np.where(maps > 0, np.minimum(maps - 1, lengths - maps), -1)
    best = np.argmax(distance, axis = 0)
    covered = distance.max(axis = 0) >= 0
    columns = np.arange(maps.shape[1])
    fragment_of_pos = np.where(covered, best, -1).astype(np.int32)
    contig_of_pos = np.where(covered, maps[best, columns], -1).astype(np.int32)
    fragment_of_pos[0] = -1
    contig_of_pos[0] = -1
    return fragment_of_pos, contig_of_pos


def select_tiles(hit_maps: list[np.ndarray], seq_ids: list[float], min_gain: int, max_tiles: int) -> list[int]:
    """The hits that together cover the input, as indices into hit_maps in the order picked.

    hit_maps are the protein's mappings onto the hits, in the layout of sub_infos. Greedy set
    cover: each round takes the hit that maps the most positions no hit taken so far maps,
    weighted by its identity (ties to the higher identity, then the first hit), until the best
    one adds fewer than min_gain positions or max_tiles hits are taken.
    """
    if not hit_maps:
        return []
    mapped = np.vstack([hit_map[1:] > 0 for hit_map in hit_maps])     # hits x n
    weights = np.asarray(seq_ids, dtype = np.float64)
    order_index = np.arange(len(hit_maps))
    covered = np.zeros(mapped.shape[1], dtype = bool)
    picked: list[int] = []
    while len(picked) < max_tiles:
        gains = (mapped & ~covered).sum(axis = 1)
        gains[picked] = 0
        best = int(np.lexsort((order_index, -weights, -(gains * weights)))[0])
        if gains[best] == 0 or gains[best] < min_gain:
            break
        picked.append(best)
        covered |= mapped[best]
    return picked


def identity_of(seq: str, model_seqs: list[str], unit_of_pos: np.ndarray, contig_of_pos: np.ndarray) -> tuple[float, float]:
    """(identity over the mapped positions, mapped positions / input length) of a protein's
    mapping onto its units' models; unit_of_pos indexes model_seqs here."""
    positions = np.flatnonzero(contig_of_pos > 0)
    if len(seq) == 0 or len(positions) == 0:
        return 0.0, 0.0
    identical = sum(seq[p - 1] == model_seqs[unit_of_pos[p]][contig_of_pos[p] - 1] for p in positions.tolist())
    return identical / len(positions), len(positions) / len(seq)


def crop_model_cif(text: str, start: int, end: int) -> str:
    """The mmCIF with only the _atom_site rows of label_seq_id start..end.

    For the models of model_conversion (one _atom_site loop, one row per line); every other
    category stays, so foldseek reads the crop like the whole model.
    """
    out: list[str] = []
    columns: list[str] = []
    seq_column = None
    in_atom_site = False
    for line in text.splitlines(keepends = True):
        stripped = line.strip()
        if stripped.startswith('_atom_site.'):
            columns.append(stripped.split()[0])
            in_atom_site = True
            out.append(line)
            continue
        if in_atom_site:
            if stripped == '' or stripped[0] in '#_' or stripped.startswith(('loop_', 'data_')):
                in_atom_site = False
                columns = []
                seq_column = None
                out.append(line)
                continue
            if seq_column is None:
                seq_column = columns.index('_atom_site.label_seq_id')
            value = stripped.split()[seq_column]
            if value not in ('.', '?') and start <= int(value) <= end:
                out.append(line)
            continue
        out.append(line)
    return ''.join(out)


# ---------------------------------------------------------------------------------------------
# Homology models (modelling.py): windows of long inputs and the positions a model represents

# Inputs up to this length are modelled whole; longer ones in windows, as AFDB splits its models.
MODEL_SINGLE_WINDOW_MAX = 2700
# A represented segment shorter than this gives no unit (too short for LoLalign to place).
MODEL_MIN_SEGMENT = 20


def model_windows(length: int, window: int, step: int, single_max: int = MODEL_SINGLE_WINDOW_MAX) -> list[tuple[int, int]]:
    """The (first, last) positions (1-based, inclusive) of the modelling windows of an input: the
    whole input up to single_max, else windows of `window` residues every `step` residues, the
    last one ending at the end of the input."""
    if length <= single_max:
        return [(1, length)]
    windows = []
    start = 1
    while True:
        end = start + window - 1
        if end >= length:
            windows.append((max(1, length - window + 1), length))
            break
        windows.append((start, end))
        start += step
    return windows


def represented_positions(covered: np.ndarray, max_gap: int) -> np.ndarray:
    """covered (bool per position, slot 0 unused) plus the uncovered stretches of at most max_gap
    positions between two covered ones; uncovered ends stay out."""
    represented = covered.astype(bool, copy = True)
    represented[0] = False
    positions = np.flatnonzero(represented)
    if len(positions) < 2:
        return represented
    for left, right in zip(positions[:-1].tolist(), positions[1:].tolist()):
        if 1 < right - left <= max_gap + 1:
            represented[left + 1:right] = True
    return represented


def segments(mask: np.ndarray, min_length: int = MODEL_MIN_SEGMENT) -> list[tuple[int, int]]:
    """The (first, last) positions of the runs of True in mask (slot 0 unused) of at least
    min_length positions."""
    runs = []
    start = None
    for position, value in enumerate(mask.tolist()[1:], start = 1):
        if value and start is None:
            start = position
        elif not value and start is not None:
            runs.append((start, position - 1))
            start = None
    if start is not None:
        runs.append((start, len(mask) - 1))
    return [(first, last) for first, last in runs if last - first + 1 >= min_length]
