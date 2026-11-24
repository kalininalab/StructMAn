"""Output of the ranked interacting positions (lib/position_interactions.py).

- <session>.interacting_positions.tsv, always: per session position its interacting positions as
  amino acid and position number ('K45'), best first, with their BFS levels and path strengths
  and the structures the ranking was computed on.
- <session>.expanded_features_<N>.tsv, with --local_features N: the rows of .features.tsv, each
  followed by the positional features (integrated, structural, RIN) of the first N interacting
  positions, prefixed 'IP<k> '; '-' where the position has fewer.

The interacting positions are positions of the same protein, mostly outside the session, so their
numbers, residues and features are read here, a batch of session positions at a time
(InteractingPositionsLookup.prepare) - one select per shard per batch, and only the current
batch held.
"""

from __future__ import annotations

import contextlib

from structman.base_utils import base_utils
from structman.lib import position_interactions
from structman.lib.database import database
from structman.lib.database import retrieval
from structman.lib.output import out_generator
from structman.lib.sdsc import mappings as mappings_package

TABLE_COLUMNS = (
    'Input Protein ID', 'Primary Protein ID', 'Uniprot-Ac', 'WT Amino Acid', 'Position',
    'Interacting Positions', 'Hops', 'Strengths', 'Base Structure', 'Recommended Structure',
)


def init_interacting_positions_table(path: str):
    f = open(path, 'w')
    f.write('\t'.join(TABLE_COLUMNS) + '\n')
    return f


def _render_features(mappings) -> tuple[list[str], str]:
    """(column names, tab-joined values) of a Mappings' positional features, in the order and
    form .features.tsv writes them."""
    output = out_generator.OutputGenerator()
    mappings.integrated_features.add_to_output_object(output)
    mappings.structural_features.add_to_output_object(output)
    mappings.rin_based_features.add_to_output_object(output)
    return list(output.columns), output.pop_line()[:-1]


class InteractingPositionsLookup:
    """The interacting positions of one batch of session positions at a time.

    n_features > 0 also reads and renders the partners' positional features, for the expanded
    feature table. read_lock, when given, is a context manager factory held around the selects
    of a batch (protein_outputs bounds the connections of its workers with it).
    """

    def __init__(self, config, n_features: int = 0, read_lock=None):
        self.config = config
        self.n_features = n_features
        self.read_lock = read_lock if read_lock is not None else contextlib.nullcontext
        names, _ = _render_features(mappings_package.Mappings(init_none=True))
        self.feature_names = names
        self.empty_segment = '\t'.join(['-'] * len(names))
        self.payloads: dict = {}
        self.partners: dict = {}
        self.segments: dict = {}
        self.structure_names: dict = {}

    def prepare(self, rows) -> None:
        """Read the lists of the session positions in rows (getPositions tuples, id first) and
        what is needed of their partners; drops the previous batch."""
        with self.read_lock():
            self._prepare(rows)

    def _prepare(self, rows) -> None:
        position_ids = [row[0] for row in rows]
        stored = database._select_position_columns(self.config, position_ids, ['Interacting_Positions'])
        self.payloads = {pos_id: position_interactions.decode_payload(row[0]) for pos_id, row in stored.items()}

        partner_ids = set()
        structure_ids = set()
        for payload in self.payloads.values():
            if payload is None:
                continue
            partner_ids.update(payload.position_ids.tolist())
            structure_ids.update(s for s in (payload.base_structure, payload.recommended_structure) if s >= 0)

        columns = ['Position_Number', 'Wildtype_Residue']
        if self.n_features > 0:
            columns.append('Position_Data')
        partners = database._select_position_columns(self.config, sorted(partner_ids), columns)
        self.partners = {pos_id: (row[0], row[1]) for pos_id, row in partners.items()}
        self.segments = {}
        if self.n_features > 0:
            for pos_id, row in partners.items():
                self.segments[pos_id] = self._segment(row[2])

        missing = [s for s in structure_ids if s not in self.structure_names]
        if missing:
            for fused, row in retrieval.select_structure_columns(self.config, missing, ['PDB', 'Chain']).items():
                self.structure_names[fused] = f'{row[0]}:{row[1]}'

    def _segment(self, packed) -> str:
        try:
            mappings = base_utils.unpack(packed) if packed is not None else None
        except Exception:
            mappings = None
        if mappings is None:
            return self.empty_segment
        return _render_features(mappings)[1]

    def table_row(self, pos_id: int) -> tuple[str, str, str, str, str] | None:
        """(partners 'K45,L48', hops, strengths, base structure, recommended structure), None
        when the position has no list."""
        payload = self.payloads.get(pos_id)
        if payload is None:
            return None
        names = []
        for partner in payload.position_ids.tolist():
            number, residue = self.partners.get(partner, (None, None))
            names.append('?' if number is None else f'{residue or "X"}{number}')
        return (
            ','.join(names) if names else '-',
            ','.join(str(int(h)) for h in payload.hops) if names else '-',
            ','.join(f'{float(s):.2f}' for s in payload.strengths) if names else '-',
            self.structure_names.get(payload.base_structure, '-'),
            self.structure_names.get(payload.recommended_structure, '-'),
        )

    def feature_segment(self, pos_id: int) -> str:
        """The features of the first n_features partners, tab-joined, '-' for missing ones."""
        payload = self.payloads.get(pos_id)
        partners = payload.position_ids.tolist()[:self.n_features] if payload is not None else []
        blocks = [self.segments.get(partner, self.empty_segment) for partner in partners]
        blocks.extend([self.empty_segment] * (self.n_features - len(blocks)))
        return '\t'.join(blocks)

    def feature_header(self) -> str:
        return '\t'.join(f'IP{k} {name}' for k in range(1, self.n_features + 1) for name in self.feature_names)
