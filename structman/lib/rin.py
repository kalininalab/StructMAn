import gzip
import os
import sys
import shutil
import traceback
import time
from dataclasses import dataclass

import numpy as np
from numba import njit
from typing import Literal

from structman.base_utils.config_class import Config
from structman.base_utils.base_utils import is_alphafold_model, Residue_Map, Slotted_obj
from structman.lib.rin_utils import calcRIN, get_entry_path, call_in_out_flow
from structman.lib.database.afdb_retrieval import get_afdb_rin_and_cent
from structman.lib.rin_engine import constants as rin_constants
from structman.lib.rin_engine import metrics as rin_metrics


class Interaction_type(Slotted_obj):
    def addEdge(self, interaction_type: str, score: float) -> None:
        # The leaf of the edge dispatch, called once per interaction of every RIN
        # file, so it neither rebuilds the pair nor walks the exception path when
        # the slot already holds one. setScore mutates the same list in place, so
        # updating rather than replacing it is the behaviour that was already there.
        try:
            interaction_data = self.__getattribute__(interaction_type)
        except AttributeError:
            interaction_data = None
        if type(interaction_data) is list:
            interaction_data[0] += 1
            interaction_data[1] += score
            return
        try:
            self.__setattr__(interaction_type, [1, score])
        except AttributeError:
            raise KeyError(f'Unknown interactiontype: {interaction_type}')

    def __init__(self):
        #...
        for slot in self.__slots__:
            self.__setattr__(slot, None)

    def to_list(self) -> list[int | float]:
        data_list: list[int | float] = []
        for slot in self.__slots__:
            try:
                dt = list(self.__getattribute__(slot))
            except (AttributeError, TypeError):
                dt = [float('nan'), float('nan')]
            try:
                data_list += dt
            except TypeError:
                data_list += [float('nan'), float('nan')]
        return data_list

    def set_data_from_list(self, value_list):
        left = 0
        #right = 2
        for slot in self.__slots__:
            try:
                deg = int(value_list[left])
            except ValueError:
                deg = 0
            dt = [deg, value_list[left+1]]
            self.__setattr__(slot, dt)
            left += 2
            #right += 2

    def getScore(self, interaction_type: str, debug_print=False) -> float:
        try:
            dt = self.__getattribute__(interaction_type)
            if debug_print:
                print(f'base level {interaction_type=} {dt=}')
            score = dt[1]
            if score is None:
                return np.nan
            return score
        except (AttributeError, TypeError, IndexError) as err:
            #print(f'{err=} {interaction_type=} {self.__getattribute__(interaction_type)=}')
            self.__setattr__(interaction_type, [0, np.nan])
            return self.__getattribute__(interaction_type)[1]
        
    def getDegree(self, interaction_type: str) -> int:
        try:
            degree = self.__getattribute__(interaction_type)[0]
            if np.isnan(degree) or degree is None:
                return 0
            return degree
        except (AttributeError, TypeError, IndexError):
            self.__setattr__(interaction_type, [0, np.nan])
            return self.__getattribute__(interaction_type)[0]

    def setScore(self, interaction_type: str, score: float) -> None:
        try:
            self.__getattribute__(interaction_type)[1] = score
        except (AttributeError, TypeError):
            self.__setattr__(interaction_type, [0, score])
            
    def setDegree(self, interaction_type: str, degree: int) -> None:
        try:
            self.__getattribute__(interaction_type)[0] = degree
        except (AttributeError, TypeError):
            self.__setattr__(interaction_type, [degree, np.nan])

class Ligand_types(Interaction_type):
    __slots__ = ['ligand', 'ion', 'metal']

ligand_types = set(['ligand', 'ion', 'metal'])

class Intrachain_types(Interaction_type):
    __slots__ = ['neighbor', 'short', 'long']

intrachain_types = set(['neighbor', 'short', 'long'])

class Interchain_types(Interaction_type):
    __slots__ = ['Protein', 'DNA', 'RNA', 'Peptide', 'Homomer']

interchain_types = set(['Protein', 'DNA', 'RNA', 'Peptide', 'Homomer'])

interaction_types = set(['neighbor', 'short', 'long', 'ligand', 'ion', 'metal', 'Protein', 'DNA', 'RNA', 'Peptide', 'Homomer'])

non_intra_interaction_types = set(['ligand', 'ion', 'metal', 'Protein', 'DNA', 'RNA', 'Peptide', 'Homomer'])

chain_type_interactions = set(['Protein', 'DNA', 'RNA', 'Peptide', 'Homomer'])

small_molecule_interactions = set(['ligand', 'ion', 'metal'])


# Which of Interaction_type_profile's three holders owns each interaction type.
_INTERACTION_HOLDER: dict[str, str] = {}
for _type in interchain_types:
    _INTERACTION_HOLDER[_type] = 'interchain'
for _type in intrachain_types:
    _INTERACTION_HOLDER[_type] = 'intrachain'
for _type in ligand_types:
    _INTERACTION_HOLDER[_type] = 'sw_ligand'


class Interaction_type_profile(Slotted_obj):
    __slots__ = ['sw_ligand', 'interchain', 'intrachain']

    def __init__(self):
        self.sw_ligand = Ligand_types()
        self.interchain = Interchain_types()
        self.intrachain = Intrachain_types()

    def to_list(self) -> list[int | float]:
        #3 +3 +5 = 11
        data_list = self.sw_ligand.to_list() + self.interchain.to_list() + self.intrachain.to_list()
        return data_list
    
    def set_data_from_list(self, value_list):
        self.sw_ligand.set_data_from_list(value_list[:6])
        self.interchain.set_data_from_list(value_list[6:16])
        self.intrachain.set_data_from_list(value_list[16:])

    def addEdge(self, interaction_type, score):
        # One dict lookup instead of walking up to three set memberships.
        holder = _INTERACTION_HOLDER.get(interaction_type)
        if holder is None:
            raise TypeError(f'Unknown interactiontype: {interaction_type}')
        return getattr(self, holder).addEdge(interaction_type, score)

    def getScore(self, interaction_type, debug_print=False):
        if debug_print:
            print(f'type profile level: {interaction_type=}')
        if interaction_type in interchain_types:
            return self.interchain.getScore(interaction_type, debug_print=debug_print)
        elif interaction_type in intrachain_types:
            return self.intrachain.getScore(interaction_type, debug_print=debug_print)
        elif interaction_type in ligand_types:
            return self.sw_ligand.getScore(interaction_type, debug_print=debug_print)
        else:
            return np.nan

    def getDegree(self, interaction_type):
        if interaction_type in interchain_types:
            return self.interchain.getDegree(interaction_type)
        elif interaction_type in intrachain_types:
            return self.intrachain.getDegree(interaction_type)
        elif interaction_type in ligand_types:
            return self.sw_ligand.getDegree(interaction_type)
        else:
            return 0

    def setScore(self, interaction_type, score):
        if interaction_type in interchain_types:
            return self.interchain.setScore(interaction_type, score)
        elif interaction_type in intrachain_types:
            return self.intrachain.setScore(interaction_type, score)
        elif interaction_type in ligand_types:
            return self.sw_ligand.setScore(interaction_type, score)
        else:
            return f'Unknown interactiontype: {interaction_type}'

    def setDegree(self, interaction_type, degree):
        if interaction_type in interchain_types:
            return self.interchain.setDegree(interaction_type, degree)
        elif interaction_type in intrachain_types:
            return self.intrachain.setDegree(interaction_type, degree)
        elif interaction_type in ligand_types:
            return self.sw_ligand.setDegree(interaction_type, degree)
        else:
            return f'Unknown interactiontype: {interaction_type}'


bond_types = {'cnt', 'hbond', 'ovl'}


class Chain_types(Slotted_obj):
    __slots__ = ['contact', 'h_bond', 'overlap']

    def __init__(self):
        self.contact = Interaction_type_profile()
        self.h_bond = Interaction_type_profile()
        self.overlap = Interaction_type_profile()

    def to_list(self) -> list[int | float]:
        #11 + 11 + 11 = 33
        data_list = self.contact.to_list() + self.h_bond.to_list() + self.overlap.to_list()
        return data_list

    def set_data_from_list(self, value_list):
        self.contact.set_data_from_list(value_list[:22])
        self.h_bond.set_data_from_list(value_list[22:44])
        self.overlap.set_data_from_list(value_list[44:])

    def addEdge(self, bondtype, interaction_type, score):
        if bondtype == 'cnt':
            return self.contact.addEdge(interaction_type, score)
        elif bondtype == 'hbond':
            return self.h_bond.addEdge(interaction_type, score)
        elif bondtype == 'ovl':
            return self.overlap.addEdge(interaction_type, score)
        else:
            return f'Unknown bondtype: {bondtype}'

    def getScore(self, bondtype, interaction_type, debug_print = False):
        if debug_print:
            print(f'chain level: {bondtype=} {interaction_type=}')
        if bondtype == 'cnt':
            return self.contact.getScore(interaction_type, debug_print=debug_print)
        elif bondtype == 'hbond':
            return self.h_bond.getScore(interaction_type, debug_print=debug_print)
        elif bondtype == 'ovl':
            return self.overlap.getScore(interaction_type, debug_print=debug_print)
        else:
            return f'Unknown bondtype: {bondtype}'

    def getDegree(self, bondtype, interaction_type):

        if bondtype == 'cnt':
            return self.contact.getDegree(interaction_type)
        elif bondtype == 'hbond':
            return self.h_bond.getDegree(interaction_type)
        elif bondtype == 'ovl':
            return self.overlap.getDegree(interaction_type)
        else:
            return f'Unknown bondtype: {bondtype}'

    def setScore(self, bondtype, interaction_type, score):

        if bondtype == 'cnt':
            return self.contact.setScore(interaction_type, score)
        elif bondtype == 'hbond':
            return self.h_bond.setScore(interaction_type, score)
        elif bondtype == 'ovl':
            return self.overlap.setScore(interaction_type, score)
        else:
            return f'Unknown bondtype: {bondtype}'

    def setDegree(self, bondtype, interaction_type, degree):

        if bondtype == 'cnt':
            return self.contact.setDegree(interaction_type, degree)
        elif bondtype == 'hbond':
            return self.h_bond.setDegree(interaction_type, degree)
        elif bondtype == 'ovl':
            return self.overlap.setDegree(interaction_type, degree)
        else:
            return f'Unknown bondtype: {bondtype}'

    def getCombiScore(self, interaction_type):
        ind_scores = np.array([
            self.contact.getScore(interaction_type),
            self.h_bond.getScore(interaction_type),
            self.overlap.getScore(interaction_type)])
        return np.nansum(ind_scores)

    def getCombiDegree(self, interaction_type):
        
        return self.contact.getDegree(interaction_type) + self.h_bond.getDegree(interaction_type) + self.overlap.getDegree(interaction_type)


chain_types = {'mc', 'sc'}


class Interaction_profile(Slotted_obj):
    __slots__ = [
        'mainchain', 'sidechain', '_class',
        '_simple_class', 'interacting_chains', 'interacting_ligands',
        'total_score'
        ]

    slot_mask = [True, True, False, False, False, False, False]

    def __init__(self):
        #self.mainchain = Chain_types()
        #self.sidechain = Chain_types()
        self.interacting_chains = set()
        self.interacting_ligands = set()
        self.total_score = None

    def to_list(self):
        try:
            m_list = self.mainchain.to_list()
        except AttributeError:
            m_list = [float('nan')] * 66
        try:
            s_list = self.sidechain.to_list()
        except AttributeError:
            s_list = [float('nan')] * 66

        return m_list + s_list

    def set_data_from_list(self, value_list):
        self.mainchain = Chain_types()
        self.mainchain.set_data_from_list(value_list[0:66])
        self.sidechain = Chain_types()
        self.sidechain.set_data_from_list(value_list[66:])

    def addEdge(self, chaintype, bondtype, interaction_type, score, chain_id, res_id):
        #print(f'Call of addEdge: {chaintype=} {bondtype=} {interaction_type=} {score=} {chain_id=} {res_id=}')
        if bondtype != 'ovl':
            if interaction_type in small_molecule_interactions:
                self.interacting_ligands.add(f'{chain_id}:{res_id}')
            elif interaction_type in chain_type_interactions:
                self.interacting_chains.add(chain_id)

        if chaintype == 'mc':
            try:
                return self.mainchain.addEdge(bondtype, interaction_type, score)
            except AttributeError:
                self.mainchain = Chain_types()
                return self.mainchain.addEdge(bondtype, interaction_type, score)
        elif chaintype == 'sc' or chaintype == 'ligand':
            try:
                return self.sidechain.addEdge(bondtype, interaction_type, score)
            except AttributeError:
                self.sidechain = Chain_types()
                return self.sidechain.addEdge(bondtype, interaction_type, score)
        else:
            return f'Unknown chaintype in addEdge: {chaintype}'

    def getScore(self, chain_type, bond_type, interaction_type, debug_print = False):
        if debug_print:
            print(f'profile level: {chain_type=} {bond_type=} {interaction_type=}')
        if chain_type == 'mc':
            try:
                return self.mainchain.getScore(bond_type, interaction_type, debug_print=debug_print)
            except AttributeError:
                self.mainchain = Chain_types()
                return self.mainchain.getScore(bond_type, interaction_type, debug_print=debug_print)
            
        elif chain_type == 'sc':
            try:
                return self.sidechain.getScore(bond_type, interaction_type, debug_print=debug_print)
            except AttributeError:
                self.sidechain = Chain_types()
                return self.sidechain.getScore(bond_type, interaction_type, debug_print=debug_print)
        else:
            return f'Unknown chaintype in getScore: {chain_type}'

    def getDegree(
            self,
            chain_type: Literal['sc', 'mc'],
            bond_type: Literal['cnt', 'hbond', 'ovl'], 
            interaction_type: Literal['neighbor', 'short', 'long', 'ligand', 'ion', 'metal', 'Protein', 'DNA', 'RNA', 'Peptide', 'Homomer']
            ):
        if chain_type == 'mc':
            try:
                return self.mainchain.getDegree(bond_type, interaction_type)
            except AttributeError:
                self.mainchain = Chain_types()
                return self.mainchain.getDegree(bond_type, interaction_type)

        elif chain_type == 'sc':
            try:
                return self.sidechain.getDegree(bond_type, interaction_type)
            except AttributeError:
                self.sidechain = Chain_types()
                return self.sidechain.getDegree(bond_type, interaction_type)
        else:
            return f'Unknown chaintype in getDegree: {chain_type}'

    def setScore(self, chain_type, bond_type, interaction_type, score):
        if chain_type == 'mc':
            try:
                return self.mainchain.setScore(bond_type, interaction_type, score)
            except AttributeError:
                self.mainchain = Chain_types()
                return self.mainchain.setScore(bond_type, interaction_type, score)
        elif chain_type == 'sc':
            try:
                return self.sidechain.setScore(bond_type, interaction_type, score)
            except AttributeError:
                self.sidechain = Chain_types()
                return self.sidechain.setScore(bond_type, interaction_type, score)
        else:
            return f'Unknown chaintype in setScore: {chain_type}'

    def setDegree(self, chain_type, bond_type, interaction_type, degree):
        if chain_type == 'mc':
            try:
                return self.mainchain.setDegree(bond_type, interaction_type, degree)
            except AttributeError:
                self.mainchain = Chain_types()
                return self.mainchain.setDegree(bond_type, interaction_type, degree)
        elif chain_type == 'sc':
            try:
                return self.sidechain.setDegree(bond_type, interaction_type, degree)
            except AttributeError:
                self.sidechain = Chain_types()
                return self.sidechain.setDegree(bond_type, interaction_type, degree)
        else:
            return f'Unknown chaintype in setDegree: {chain_type}'

    def getChainSpecificCombiScore(self, chain_type, interaction_type):
        if chain_type == 'mc':
            try:
                return self.mainchain.getCombiScore(interaction_type)
            except AttributeError:
                self.mainchain = Chain_types()
                return self.mainchain.getCombiScore(interaction_type)
        elif chain_type == 'sc':
            try:
                return self.sidechain.getCombiScore(interaction_type)
            except AttributeError:
                self.sidechain = Chain_types()
                return self.sidechain.getCombiScore(interaction_type)
        else:
            return None

    def getTotalInterfaceInteractionScore(self, config=None):
        if self.total_score is None:
            score = 0.
            for chain_type in chain_types:
                for i_type in non_intra_interaction_types:
                    
                    s = self.getChainSpecificCombiScore(chain_type, i_type)
                    if config is not None:
                        config.logger.info(f'In getTotalInterfaceInteractionScore: {chain_type=} {i_type=} {s=}')

                    if s is not None and not isinstance(s, str) and not np.isnan(s):
                        score += s
            self.total_score = score
        return self.total_score

    def getChainSpecificCombiDegree(self, chain_type, interaction_type):
        if chain_type == 'mc':
            try:
                return self.mainchain.getCombiDegree(interaction_type)
            except AttributeError:
                self.mainchain = Chain_types()
                return self.mainchain.getCombiDegree(interaction_type)
        elif chain_type == 'sc':
            try:
                return self.sidechain.getCombiDegree(interaction_type)
            except AttributeError:
                self.sidechain = Chain_types()
                return self.sidechain.getCombiDegree(interaction_type)
        else:
            return None

    def computeClass(self, debug_print = False):
        if debug_print:
            print(f'Call of computeClass: {self.to_list()}')
        interactions = []
        b_types = ['cnt', 'hbond']#, 'ovl']  # ignore overlaps
        i_types = ['ligand', 'ion', 'metal', 'Protein', 'DNA', 'RNA', 'Peptide', 'Homomer']
        for interaction_type in i_types:
            max_score_interaction = None
            max_score = 0.
            for chain_type in chain_types:
                for bond_type in b_types:
                    score = self.getScore(chain_type, bond_type, interaction_type)
                    if np.isnan(score):
                        continue

                    if debug_print and score > 0.:
                        score = self.getScore(chain_type, bond_type, interaction_type, debug_print=debug_print)
                        print(f'in compute class {interaction_type=} {chain_type=} {bond_type=} {score=}')

                    if score > max_score:
                        max_score_interaction = (chain_type, bond_type)
                        max_score = score
            if max_score_interaction is not None:
                (chain_type, bond_type) = max_score_interaction
                interactions.append((max_score, chain_type, bond_type, interaction_type))

        s = len(interactions)
        if s == 0:
            self._class = 'No interaction'
            self._simple_class = 'No interaction'
        elif s == 1:
            score, chain_type, bond_type, interaction_type = interactions[0]
            self._class = f'{chain_type} {bond_type} {interaction_type}'
            self._simple_class = f'{interaction_type} interaction'
        else:
            i_str_parts = []
            max_score = 0.
            for score, chain_type, bond_type, interaction_type in interactions:
                i_str_parts.append(f'{chain_type} {bond_type} {interaction_type}')
                if score > max_score:
                    max_score = score
                    self._simple_class = f'{interaction_type} interaction'
            self._class = 'Multi interaction: {}'.format(' and '.join(i_str_parts))

    def getClass(self, debug_print=False):
        try:
            self.computeClass(debug_print=debug_print)
            return self._class, self._simple_class
        except AttributeError as err:
            self._class = None
            self._simple_class = None
            if debug_print:
                print(f'{err=}')
            self.computeClass(debug_print=debug_print)
            return self._class, self._simple_class


# --- the encoded profile ------------------------------------------------------
#
# The interaction profile of a residue, from its RIN (structman.lib.rin_engine): one
# [degree, score] pair per own side (main chain, side chain), interaction family and partner
# category. The degree is the number of RIN edges of the cell - residue pairs per atom class
# pair - and the score their summed score: contact area in A^2 for the contact family, the number
# of atom (or ring) pairs for every other family. 2 x 14 x 12 x 2 = 672 values, NaN in the cells
# a residue has no edge in.
#
# Partner categories: the residue's own chain by sequence distance (neighbor < 2, short < 6, long
# otherwise), small molecules (ligand, ion, metal, Sugar) and other chains by their type
# (Protein, DNA, RNA, Peptide, and Homomer for a chain of the same entity, symmetry copies
# included).
#
# The flat array is the profile. The object tree of the RINerator era (Interaction_profile above)
# describes a different, retired layout and is not used for it.

PROFILE_SIDES: tuple[str, ...] = ('mc', 'sc')
PROFILE_FAMILIES: tuple[str, ...] = tuple(rin_constants.FAMILY_NAMES)
INTRACHAIN_PARTNERS: tuple[str, ...] = ('neighbor', 'short', 'long')
PROFILE_PARTNERS: tuple[str, ...] = INTRACHAIN_PARTNERS + (
    'ligand', 'ion', 'metal', 'Sugar', 'Protein', 'DNA', 'RNA', 'Peptide', 'Homomer')
NON_INTRA_PARTNERS: tuple[str, ...] = PROFILE_PARTNERS[len(INTRACHAIN_PARTNERS):]

_N_SIDES = len(PROFILE_SIDES)
_N_FAMILIES = len(PROFILE_FAMILIES)
_N_PARTNERS = len(PROFILE_PARTNERS)

PROFILE_CELLS: int = _N_SIDES * _N_FAMILIES * _N_PARTNERS
PROFILE_ENCODED_LENGTH: int = 2 * PROFILE_CELLS

CONTACT_FAMILY: str = PROFILE_FAMILIES[rin_constants.CONTACT]
HBOND_FAMILY: str = PROFILE_FAMILIES[rin_constants.HBOND]

_PARTNER_INDEX: dict[str, int] = {partner: index for index, partner in enumerate(PROFILE_PARTNERS)}


def profile_cell(side_index: int, family_index: int, partner_index: int) -> int:
    return (side_index * _N_FAMILIES + family_index) * _N_PARTNERS + partner_index


PROFILE_INDEX: dict[tuple[str, str, str], int] = {
    (side, family, partner): 2 * profile_cell(side_index, family_index, partner_index)
    for side_index, side in enumerate(PROFILE_SIDES)
    for family_index, family in enumerate(PROFILE_FAMILIES)
    for partner_index, partner in enumerate(PROFILE_PARTNERS)
}

assert sorted(PROFILE_INDEX.values()) == list(range(0, PROFILE_ENCODED_LENGTH, 2)), 'the profile layout does not tile'


def profile_degree_index(side: str, family: str, partner: str) -> int:
    return PROFILE_INDEX[(side, family, partner)]


def profile_score_index(side: str, family: str, partner: str) -> int:
    return PROFILE_INDEX[(side, family, partner)] + 1


# --- the stored profile ------------------------------------------------------
#
# RIN_based_features.profile holds the flat list. Degrees are stored truncated to int, a missing
# (NaN) degree as 0, so every reader below is a bare index.

def stored_profile_from_encoded(encoded_profile) -> list:
    """The flat stored form of an encoded profile: degrees as int, missing degrees 0."""
    try:
        values = encoded_profile.tolist()
    except AttributeError:
        values = list(encoded_profile)

    for degree_position in range(0, PROFILE_ENCODED_LENGTH, 2):
        try:
            # int() and not trunc(): None still has to raise TypeError here rather than being
            # quietly read as a degree.
            values[degree_position] = int(values[degree_position])
        except ValueError:
            values[degree_position] = 0

    return values


# --- the profile as position features ------------------------------------------
#
# Every cell (side, family, partner) of the aggregated profile is a feature of its own, twice:
#
#   '<side> <family> <partner> area|count'  its mean score over the mapped structures that have the
#                                           interaction: the contact area in A^2 for the contact
#                                           family, the number of atom (or ring) pairs for the others
#   '<side> <family> <partner> presence'    in how many of the mapped structures it occurs: the
#                                           quality-weighted fraction of the mappings with a RIN
#                                           (sdsc.mappings.accumulate_profile_presence)
#
# The mean alone hides how rare an interaction is - one ionic bond among 100 mapped structures
# gives the same mean as one in every structure - which is what the presence is for. Plus, per
# side and partner, the degree summed over the families ('<side> <partner> degree').

PROFILE_CELL_KEYS: tuple[tuple[str, str, str], ...] = tuple(
    (side, family, partner)
    for side in PROFILE_SIDES
    for family in PROFILE_FAMILIES
    for partner in PROFILE_PARTNERS
)

assert all(PROFILE_INDEX[key] == 2 * cell for cell, key in enumerate(PROFILE_CELL_KEYS)), 'the cells are not in profile order'


def profile_value_name(side: str, family: str, partner: str) -> str:
    unit = 'area' if family == CONTACT_FAMILY else 'count'
    return f'{side} {family} {partner} {unit}'


def profile_presence_name(side: str, family: str, partner: str) -> str:
    return f'{side} {family} {partner} presence'


def profile_degree_name(side: str, partner: str) -> str:
    return f'{side} {partner} degree'


PROFILE_VALUE_NAMES: tuple[str, ...] = tuple(profile_value_name(*key) for key in PROFILE_CELL_KEYS)
PROFILE_PRESENCE_NAMES: tuple[str, ...] = tuple(profile_presence_name(*key) for key in PROFILE_CELL_KEYS)
PROFILE_DEGREE_LAYOUT: tuple[tuple[str, tuple[int, ...]], ...] = tuple(
    (profile_degree_name(side, partner), tuple(profile_degree_index(side, family, partner) for family in PROFILE_FAMILIES))
    for side in PROFILE_SIDES
    for partner in PROFILE_PARTNERS
)
PROFILE_DEGREE_NAMES: tuple[str, ...] = tuple(name for name, _ in PROFILE_DEGREE_LAYOUT)

# The feature table columns of the profile, in this order: the degrees, then per cell its value
# and its presence.
PROFILE_OUTPUT_FEATURE_NAMES: tuple[str, ...] = PROFILE_DEGREE_NAMES + tuple(
    name for pair in zip(PROFILE_VALUE_NAMES, PROFILE_PRESENCE_NAMES) for name in pair)


def _format_value(value) -> str:
    # 672 of these per row: a missing (NaN) or zero value is written as a bare 0, the rest with
    # four significant digits.
    if value is None or value != value or value == 0:
        return '0'
    return f'{value:.4g}'


def profile_output_values(profile, presence) -> list[str]:
    """The values of PROFILE_OUTPUT_FEATURE_NAMES as strings.

    profile is the stored flat profile (stored_profile_from_encoded), presence the PROFILE_CELLS
    fractions or None. Without a profile every column is '-'; without presence (positions
    aggregated before presence existed) the presence columns are.
    """
    if profile is None:
        return ['-'] * len(PROFILE_OUTPUT_FEATURE_NAMES)
    profile = as_stored_profile(profile)

    values: list[str] = []
    for _, degree_indices in PROFILE_DEGREE_LAYOUT:
        # Degrees were truncated to int on the way in, so this stays an int sum.
        degree = 0
        for index in degree_indices:
            degree += profile[index]
        values.append(str(degree))

    for cell in range(PROFILE_CELLS):
        values.append(_format_value(profile[2 * cell + 1]))
        values.append('-' if presence is None else _format_value(presence[cell]))
    return values


def as_stored_profile(profile):
    """The stored flat form."""
    if isinstance(profile, Interaction_profile):
        return profile.to_list()
    return profile


@njit(cache=True)
def profile_degree_at(profile_row: np.ndarray, degree_index: int) -> float:
    # A missing (NaN) degree counts as 0, a stored one is truncated, as on the way in.
    value = profile_row[degree_index]
    if np.isnan(value):
        return 0.0
    return np.trunc(value)


@njit(cache=True)
def profile_score_at(profile_row: np.ndarray, degree_index: int) -> float:
    return profile_row[degree_index + 1]


def profile_matrix_from_profiles(profiles) -> tuple[np.ndarray, np.ndarray]:
    # A sequence of encoded profile rows (or None) as an (n, PROFILE_ENCODED_LENGTH) matrix plus a
    # validity mask marking the rows that came from a real profile.
    n_profiles = len(profiles)
    matrix = np.full((n_profiles, PROFILE_ENCODED_LENGTH), np.nan, dtype=np.float64)
    valid = np.zeros(n_profiles, dtype=bool)

    for row_index, profile in enumerate(profiles):
        if profile is None:
            continue
        matrix[row_index] = profile if isinstance(profile, np.ndarray) else profile.to_list()
        valid[row_index] = True

    return matrix, valid


# The total interface interaction score of a residue: its contact area to everything that is not
# its own chain, both sides.
_INTERFACE_SCORE_INDICES: np.ndarray = np.array(
    sorted(
        profile_score_index(side, CONTACT_FAMILY, partner)
        for side in PROFILE_SIDES
        for partner in NON_INTRA_PARTNERS
    ),
    dtype=np.int64,
)


@njit(cache=True)
def _total_interface_scores(profile_matrix: np.ndarray, valid: np.ndarray, score_indices: np.ndarray) -> np.ndarray:
    n_rows = profile_matrix.shape[0]
    n_indices = score_indices.shape[0]
    totals = np.zeros(n_rows, dtype=np.float64)

    for row in range(n_rows):
        if not valid[row]:
            continue
        total: float = 0.0
        for k in range(n_indices):
            value = profile_matrix[row, score_indices[k]]
            if not np.isnan(value):
                total += value
        totals[row] = total

    return totals


def total_interface_scores_from_matrix(profile_matrix: np.ndarray, valid: np.ndarray) -> np.ndarray:
    return _total_interface_scores(profile_matrix, valid, _INTERFACE_SCORE_INDICES)


# --- the RIN class ---------------------------------------------------------------
#
# The simple class of a residue is the partner type it has the largest contact area with, main
# and side chain together; a residue without any contact to another chain or a small molecule
# falls back to its location (Surface / Buried / Core, from the side chain RSA). The full class
# names, per partner type in contact, the side with the larger area and the specific interaction
# families (H-bonds, ionic, pi stacking, ...) of that partner type.
_CLASS_I_TYPES: list[str] = list(NON_INTRA_PARTNERS)


def _build_class_score_layout() -> list[tuple[str, tuple[tuple[int, str, str], ...]]]:
    layout: list[tuple[str, tuple[tuple[int, str, str], ...]]] = []
    for interaction_type in _CLASS_I_TYPES:
        entries = tuple(
            (profile_score_index(side, CONTACT_FAMILY, interaction_type), side, CONTACT_FAMILY)
            for side in PROFILE_SIDES)
        layout.append((interaction_type, entries))
    return layout


_CLASS_SCORE_LAYOUT: list[tuple[str, tuple[tuple[int, str, str], ...]]] = _build_class_score_layout()

# The specific families (everything but contact) per partner type, as degree indices of both
# sides, for the class names.
_CLASS_FAMILY_DEGREE_INDICES: dict[str, list[tuple[str, tuple[int, ...]]]] = {
    interaction_type: [
        (family, tuple(profile_degree_index(side, family, interaction_type) for side in PROFILE_SIDES))
        for family in PROFILE_FAMILIES if family != CONTACT_FAMILY
    ]
    for interaction_type in _CLASS_I_TYPES
}


# --- simple class as an integer code -----------------------------------------
#
# The aggregation hot loop needs only the *simple* class of each mapping, and only to compare it
# against the position's aggregated simple class, so it works with codes and the strings are
# materialised once per position. Codes >= 0 index _CLASS_I_TYPES; negative codes carry the
# location that 'No interaction' falls back to.
SIMPLE_CLASS_NO_LOCATION: int = -1
SIMPLE_CLASS_CORE: int = -2
SIMPLE_CLASS_BURIED: int = -3
SIMPLE_CLASS_SURFACE: int = -4

LOCATION_CODES: dict[str | None, int] = {
    None: SIMPLE_CLASS_NO_LOCATION,
    'Core': SIMPLE_CLASS_CORE,
    'Buried': SIMPLE_CLASS_BURIED,
    'Surface': SIMPLE_CLASS_SURFACE,
}

# Maps whatever compute_class_from_encoded()/classify() produced as a simple class string back
# onto the same code space, so the aggregated value can be compared with the per-mapping codes.
SIMPLE_CLASS_CODE_OF_STRING: dict[str | None, int] = dict(LOCATION_CODES)
for _type_index, _interaction_type in enumerate(_CLASS_I_TYPES):
    SIMPLE_CLASS_CODE_OF_STRING[f'{_interaction_type} interaction'] = _type_index

# Inverse of the above, for the few places that still need the string itself.
SIMPLE_CLASS_STRING_OF_CODE: dict[int, str | None] = {
    code: text for text, code in SIMPLE_CLASS_CODE_OF_STRING.items()
}


@njit(cache=True)
def locate_code(rsa: float, surface_threshold: float, buried_threshold: float) -> int:
    # An encoded RSA is never None, and NaN fails both comparisons and so lands on Core.
    if rsa > surface_threshold:
        return SIMPLE_CLASS_SURFACE
    if rsa > buried_threshold:
        return SIMPLE_CLASS_BURIED
    return SIMPLE_CLASS_CORE


def _build_class_score_index_matrix() -> np.ndarray:
    # (n_interaction_types x max_entries) of flat profile indices, -1 padded, so the kernel below
    # can walk the layout without python objects.
    widths = [len(entries) for _, entries in _CLASS_SCORE_LAYOUT]
    matrix = np.full((len(_CLASS_SCORE_LAYOUT), max(widths)), -1, dtype=np.int64)
    for type_index, (_, entries) in enumerate(_CLASS_SCORE_LAYOUT):
        for entry_index, (flat_index, _, _) in enumerate(entries):
            matrix[type_index, entry_index] = flat_index
    return matrix


_CLASS_SCORE_INDICES: np.ndarray = _build_class_score_index_matrix()


@njit(cache=True)
def _simple_class_code(profile: np.ndarray, score_indices: np.ndarray, location_code: int) -> int:
    # Per interaction type the contact area of its entries (main and side chain) summed; the type
    # with the largest area above 0 wins, and of equal ones the earlier type (strict >). No
    # contact at all falls back to the location.
    best_type: int = -1
    best_score: float = 0.0

    n_types, n_entries = score_indices.shape
    for type_index in range(n_types):
        type_total: float = 0.0
        for entry_index in range(n_entries):
            flat_index = score_indices[type_index, entry_index]
            if flat_index < 0:
                break
            score = profile[flat_index]
            if not np.isnan(score):
                type_total += score
        if type_total > best_score:
            best_score = type_total
            best_type = type_index

    if best_type < 0:
        return location_code
    return best_type


def simple_class_code_from_encoded(encoded_profile: np.ndarray, location_code: int) -> int:
    return _simple_class_code(encoded_profile, _CLASS_SCORE_INDICES, location_code)


@njit(cache=True)
def _simple_class_codes_for_columns(
        profiles: np.ndarray, score_indices: np.ndarray, sc_rsa: np.ndarray,
        surface_threshold: float, buried_threshold: float, out: np.ndarray) -> np.ndarray:
    # The same two calls the aggregation kernel makes per mapping, over a whole chain at once.
    # Both are called rather than reimplemented, so a code stored by this path cannot drift from
    # the one recomputed by that one.
    for row in range(profiles.shape[0]):
        out[row] = _simple_class_code(
            profiles[row], score_indices,
            locate_code(sc_rsa[row], surface_threshold, buried_threshold))
    return out


def simple_class_codes_from_columns(
        profiles: np.ndarray, sc_rsa: np.ndarray,
        surface_threshold: float, buried_threshold: float) -> np.ndarray[np.int8]:
    """One simple class code per row, from the profile block and the side chain RSA column.

    The codes span -4..8 (see SIMPLE_CLASS_CODE_OF_STRING), so int8 holds them with room to spare.
    """
    out: np.ndarray[np.int8] = np.empty(profiles.shape[0], dtype=np.int8)
    if profiles.shape[0] == 0:
        return out
    return _simple_class_codes_for_columns(
        profiles, _CLASS_SCORE_INDICES, sc_rsa, surface_threshold, buried_threshold, out)


# Public handles for callers that run the classification inside a kernel of their own (the
# aggregation loop inlines both into its own njit function and needs the score index matrix as an
# argument).
CLASS_SCORE_INDICES: np.ndarray = _CLASS_SCORE_INDICES
simple_class_code_kernel = _simple_class_code


def _value(values, index: int) -> float:
    value = values[index]
    if value is None or value != value:  # NaN
        return 0.0
    return float(value)


def compute_class_from_encoded(encoded_profile) -> tuple[str | None, str | None]:
    if encoded_profile is None:
        return None, None

    try:
        values = encoded_profile.tolist()
    except AttributeError:
        values = encoded_profile

    interactions = []
    for interaction_type, entries in _CLASS_SCORE_LAYOUT:
        areas = [(_value(values, index), side) for index, side, _ in entries]
        total = sum(area for area, _ in areas)
        if total <= 0.0:
            continue
        # The side with the larger area, main chain on a tie.
        side = max(areas, key=lambda entry: entry[0])[1]
        families = [family for family, degree_indices in _CLASS_FAMILY_DEGREE_INDICES[interaction_type]
                    if any(_value(values, index) > 0 for index in degree_indices)]
        label = f'{side} {interaction_type}'
        if families:
            label = f'{label} ({", ".join(families)})'
        interactions.append((total, label, interaction_type))

    if len(interactions) == 0:
        return 'No interaction', 'No interaction'

    if len(interactions) == 1:
        _, label, interaction_type = interactions[0]
        return label, f'{interaction_type} interaction'

    max_score = 0.
    simple_class = None
    for total, _, interaction_type in interactions:
        if total > max_score:
            max_score = total
            simple_class = f'{interaction_type} interaction'

    return 'Multi interaction: {}'.format(' and '.join(label for _, label, _ in interactions)), simple_class


def classify_encoded(encoded_profile, location) -> tuple[str | None, str | None]:
    if encoded_profile is None:
        return None, None

    raw_rin_class, raw_rin_simple_class = compute_class_from_encoded(encoded_profile)

    if raw_rin_class == 'No interaction':
        rin_class = location
    else:
        rin_class = raw_rin_class
    if raw_rin_simple_class == 'No interaction':
        rin_simple_class = location
    else:
        rin_simple_class = raw_rin_simple_class
    return rin_class, rin_simple_class


class Centrality_scores(Slotted_obj):
    # The betweenness centralities of the RIN documents (rin_engine.metrics), per chain and over
    # the whole complex, on the contact graph.
    __slots__ = list(rin_metrics.CENTRALITY_NAMES)

    feature_names = list(rin_metrics.CENTRALITY_NAMES)

    def __init__(self):
        pass

    def to_list(self):
        data_list = []
        for slot in self.__slots__:
            try:
                d = self.__getattribute__(slot)
            except AttributeError:
                d = float('nan')
            data_list.append(d)
        return data_list

    def set_data_from_list(self, value_list):
        for index, slot in enumerate(self.__slots__):
            self.__setattr__(slot, value_list[index])


class Inflow_values(Centrality_scores):
    # The in/out flow values of the RIN documents (rin_engine.metrics, inflow_outflow_centrality).
    __slots__ = list(rin_metrics.FLOW_NAMES)

    feature_names = list(rin_metrics.FLOW_NAMES)


# --- profiles, metrics and interfaces from a RIN document -------------------------
#
# A RIN document (rin_engine.storage) has nodes for the residues near the kept chain instances of
# a structure and edges where at least one end is kept, so it is complete for the kept chains only.
# Nodes are joined to the parsed structure (structural_analysis.parse_structure) by their
# label_asym_id - the document's author chain ids are cut to four characters - and their residue
# id. Symmetry copies get the rows of the kept chain they copy: a copy of a residue has the same
# surroundings.

# Partner category codes: indices into PROFILE_PARTNERS, or one of these.
_SKIP = -1
_PROTEIN_PARTNER = -2   # decided per edge: own chain, Homomer, Peptide or Protein

_NEIGHBOR = _PARTNER_INDEX['neighbor']
_SHORT = _PARTNER_INDEX['short']
_LONG = _PARTNER_INDEX['long']
_HOMOMER = _PARTNER_INDEX['Homomer']


@dataclass
class RinFeatures:
    # chain -> ((n residues, PROFILE_ENCODED_LENGTH) float64, valid rows)
    profiles: dict
    # chain -> ((n residues, len(CENTRALITY_NAMES)), valid rows)
    centralities: dict
    # chain -> ((n residues, len(FLOW_NAMES)), valid rows)
    flows: dict
    # kept Protein chain -> [(interacting chain, sorted (contig << 32 | contig_b) int64 keys, float32 contact areas)]
    interfaces: dict


def _node_columns(document: dict, parsed) -> tuple[np.ndarray, np.ndarray, np.ndarray, np.ndarray]:
    """(chain number, row, label code, entity code) per node; -1 where the parse has no such
    chain or residue."""
    from structman.lib.structural_analysis import residue_id

    nodes = document['nodes']
    labels = nodes['label_asym_id']
    res_ids = nodes['res_id']
    ins_codes = nodes['ins_code']
    n_nodes = len(res_ids)

    node_chain = np.full(n_nodes, -1, dtype=np.int64)
    node_row = np.full(n_nodes, -1, dtype=np.int64)
    for node in range(n_nodes):
        chain_number = parsed.label_chain_number.get(str(labels[node]), -1)
        if chain_number < 0:
            continue
        node_chain[node] = chain_number
        rows = parsed.residue_rows[chain_number]
        if rows:
            node_row[node] = rows.get(residue_id(int(res_ids[node]), str(ins_codes[node])), -1)

    _, label_code = np.unique(np.asarray(labels).astype(str), return_inverse=True)
    _, entity_code = np.unique(np.asarray(nodes['entity_id']).astype(str), return_inverse=True)
    return node_chain, node_row, label_code.reshape(-1), entity_code.reshape(-1)


def _static_partner_categories(document: dict, parsed, node_chain: np.ndarray) -> np.ndarray:
    """The partner category of every node that does not depend on the residue it is the partner of."""
    from structman.base_utils import ligand_consts, residue_consts
    from structman.lib import structural_analysis

    nodes = document['nodes']
    kinds = nodes['kind']
    names = np.asarray(nodes['res_name']).astype(str)
    sugar_names = parsed.header.sugar_names if parsed.header is not None else set()
    categories = np.full(len(kinds), _SKIP, dtype=np.int64)

    for node in range(len(kinds)):
        kind = int(kinds[node])
        name = names[node]
        if kind == rin_constants.KIND_METAL:
            categories[node] = _PARTNER_INDEX['metal']
        elif kind == rin_constants.KIND_ION:
            categories[node] = _PARTNER_INDEX['ion']
        elif kind == rin_constants.KIND_SUGAR or name in sugar_names:
            categories[node] = _PARTNER_INDEX['Sugar']
        elif kind == rin_constants.KIND_PROTEIN:
            categories[node] = _PROTEIN_PARTNER
        elif kind == rin_constants.KIND_NUCLEOTIDE:
            chain_number = node_chain[node]
            chain_type = parsed.chain_type[chain_number] if chain_number >= 0 else -1
            if chain_type == structural_analysis.CHAIN_DNA or (chain_type != structural_analysis.CHAIN_RNA and name.startswith('D')):
                categories[node] = _PARTNER_INDEX['DNA']
            else:
                categories[node] = _PARTNER_INDEX['RNA']
        elif name in ligand_consts.BORING_LIGANDS and name not in residue_consts.THREE_TO_ONE:
            # Crystallisation additives and the like, as the RINerator profiles left them out.
            categories[node] = _SKIP
        else:
            categories[node] = _PARTNER_INDEX['ligand']
    return categories


def _rows_of_chains(parsed, per_target: np.ndarray, target_chain: np.ndarray, target_row: np.ndarray,
                    width: int) -> dict:
    """{chain: (n residues x width matrix, valid)} from per-target-node values, for the kept chains
    with target nodes and, through their originals, for the symmetry copies."""
    out = {}
    for chain_number in parsed.chain_numbers.tolist():
        if not parsed.kept[chain_number] or not parsed.residue_ids[chain_number]:
            continue
        of_chain = np.flatnonzero(target_chain == chain_number)
        if len(of_chain) == 0:
            continue
        n_residues = len(parsed.residue_ids[chain_number])
        matrix = np.full((n_residues, width), np.nan, dtype=np.float64)
        valid = np.zeros(n_residues, dtype=bool)
        matrix[target_row[of_chain]] = per_target[of_chain]
        valid[target_row[of_chain]] = True
        out[parsed.chain_id(chain_number)] = (matrix, valid)

    for chain_number in parsed.chain_numbers.tolist():
        original = parsed.original_chain[chain_number]
        if parsed.kept[chain_number] or original is None or original not in out:
            continue
        original_number = parsed.chain_number(original)
        original_rows = parsed.residue_rows[original_number]
        original_matrix, original_valid = out[original]
        rids = parsed.residue_ids[chain_number]
        matrix = np.full((len(rids), width), np.nan, dtype=np.float64)
        valid = np.zeros(len(rids), dtype=bool)
        for row, rid in enumerate(rids):
            original_row = original_rows.get(rid)
            if original_row is not None:
                matrix[row] = original_matrix[original_row]
                valid[row] = original_valid[original_row]
        out[parsed.chain_id(chain_number)] = (matrix, valid)
    return out


def profiles_from_document(document: dict, parsed, node_columns: tuple | None = None) -> RinFeatures:
    """Interaction profiles, centralities, flow values and interfaces of a parsed structure.

    node_columns is _node_columns(document, parsed), passed in when the caller needs it too.
    """
    from structman.lib import structural_analysis

    nodes = document['nodes']
    edges = document['edges']
    if node_columns is None:
        node_columns = _node_columns(document, parsed)
    node_chain, node_row, label_code, entity_code = node_columns
    n_nodes = len(node_chain)

    kinds = np.asarray(nodes['kind'], dtype=np.int64)
    in_chain = node_chain >= 0
    chain_type_of_node = np.where(in_chain, parsed.chain_type[np.maximum(node_chain, 0)], -1)
    kept_chain_of_node = np.where(in_chain, parsed.kept[np.maximum(node_chain, 0)], False)
    # Residues the profiles are about: protein residues of kept chains that the parse knows.
    target = (kinds == rin_constants.KIND_PROTEIN) & kept_chain_of_node & (node_row >= 0)
    static_category = _static_partner_categories(document, parsed, node_chain)

    # Every edge in both directions: (target, partner, the target's atom class, family, score).
    a = np.asarray(edges['a'], dtype=np.int64)
    b = np.asarray(edges['b'], dtype=np.int64)
    family = np.asarray(edges['family'], dtype=np.int64)
    score = np.asarray(edges['score'], dtype=np.float64)
    t = np.concatenate([a, b])
    p = np.concatenate([b, a])
    own_class = np.concatenate([np.asarray(edges['class_a'], dtype=np.int64), np.asarray(edges['class_b'], dtype=np.int64)])
    family = np.concatenate([family, family])
    score = np.concatenate([score, score])

    keep = target[t]
    t, p, own_class, family, score = t[keep], p[keep], own_class[keep], family[keep], score[keep]

    category = static_category[p].copy()
    protein = category == _PROTEIN_PARTNER
    same_instance = label_code[t] == label_code[p]
    intra = protein & same_instance
    distance = np.abs(node_row[t] - node_row[p])
    category[intra] = np.where(distance[intra] < 2, _NEIGHBOR, np.where(distance[intra] < 6, _SHORT, _LONG))
    category[intra & (node_row[p] < 0)] = _SKIP
    inter = protein & ~same_instance
    homomer = inter & (entity_code[t] == entity_code[p])
    category[homomer] = _HOMOMER
    other = inter & ~homomer
    category[other] = np.where(chain_type_of_node[p[other]] == structural_analysis.CHAIN_PEPTIDE,
                               _PARTNER_INDEX['Peptide'], _PARTNER_INDEX['Protein'])

    keep = category >= 0
    t, p, own_class, family, score, category = t[keep], p[keep], own_class[keep], family[keep], score[keep], category[keep]
    # Main chain atoms are main chain; everything else of a protein residue counts as side chain.
    side = np.where(own_class == rin_constants.MAIN_CHAIN, 0, 1)
    cell = (side * _N_FAMILIES + family) * _N_PARTNERS + category

    # Rows for the target nodes only: in a large RIN most nodes are context.
    target_nodes = np.flatnonzero(target)
    local = np.full(n_nodes, -1, dtype=np.int64)
    local[target_nodes] = np.arange(len(target_nodes))
    target_chain = node_chain[target_nodes]
    target_row = node_row[target_nodes]

    degrees = np.zeros((len(target_nodes), PROFILE_CELLS), dtype=np.float64)
    scores = np.zeros((len(target_nodes), PROFILE_CELLS), dtype=np.float64)
    np.add.at(degrees, (local[t], cell), 1.0)
    np.add.at(scores, (local[t], cell), score)
    present = degrees > 0
    encoded = np.empty((len(target_nodes), PROFILE_ENCODED_LENGTH), dtype=np.float64)
    encoded[:, 0::2] = np.where(present, degrees, np.nan)
    encoded[:, 1::2] = np.where(present, scores, np.nan)
    del degrees, scores, present

    profiles = _rows_of_chains(parsed, encoded, target_chain, target_row, PROFILE_ENCODED_LENGTH)
    del encoded

    # Metrics, by name: documents of other engine versions may order or lack some.
    metric_names = list(document['metrics']['names'])
    metric_values = np.asarray(document['metrics']['values'], dtype=np.float64)

    def metric_columns(names):
        values = np.full((n_nodes, len(names)), np.nan, dtype=np.float64)
        for column, name in enumerate(names):
            if name in metric_names and metric_values.ndim == 2 and metric_values.shape[0] == n_nodes:
                values[:, column] = metric_values[:, metric_names.index(name)]
        return values

    centralities = _rows_of_chains(parsed, metric_columns(Centrality_scores.feature_names)[target_nodes],
                                   target_chain, target_row, len(Centrality_scores.feature_names))
    flows = _rows_of_chains(parsed, metric_columns(Inflow_values.feature_names)[target_nodes],
                            target_chain, target_row, len(Inflow_values.feature_names))

    interfaces = _interfaces(edges, parsed, node_chain, node_row, label_code, kinds, target)
    return RinFeatures(profiles=profiles, centralities=centralities, flows=flows, interfaces=interfaces)


def _interfaces(edges, parsed, node_chain, node_row, label_code, kinds, target) -> dict:
    """Residue pairs of a kept Protein chain with every other Protein chain instance, scored by
    their contact area. The partner's residues are numbered in the kept chain a copy copies: its
    alignment is the one that maps them (mmcifParser.make_partner_chain)."""
    from structman.lib import mmcifParser, structural_analysis

    contact = np.asarray(edges['family'], dtype=np.int64) == rin_constants.CONTACT
    a = np.asarray(edges['a'], dtype=np.int64)[contact]
    b = np.asarray(edges['b'], dtype=np.int64)[contact]
    area = np.asarray(edges['score'], dtype=np.float64)[contact]
    t = np.concatenate([a, b])
    p = np.concatenate([b, a])
    area = np.concatenate([area, area])

    def protein_chain(nodes):
        chains = node_chain[nodes]
        return (chains >= 0) & (parsed.chain_type[np.maximum(chains, 0)] == structural_analysis.CHAIN_PROTEIN)

    keep = target[t] & (kinds[p] == rin_constants.KIND_PROTEIN) & (label_code[t] != label_code[p]) & protein_chain(t) & protein_chain(p)
    t, p, area = t[keep], p[keep], area[keep]
    if len(t) == 0:
        return {}

    # The partner's contig in the numbering of the kept chain behind it.
    partner_contig = np.full(len(p), -1, dtype=np.int64)
    original_rows_cache: dict[int, dict] = {}
    rid_cache: dict[int, list] = {}
    for index, (partner_node, chain_number) in enumerate(zip(p.tolist(), node_chain[p].tolist())):
        row = int(node_row[partner_node])
        if row < 0:
            continue
        if parsed.kept[chain_number]:
            partner_contig[index] = row + 1
            continue
        original = parsed.original_chain[chain_number]
        if original is None:
            continue
        original_number = parsed.chain_number(original)
        if original_number not in original_rows_cache:
            original_rows_cache[original_number] = parsed.residue_rows[original_number]
        if chain_number not in rid_cache:
            rid_cache[chain_number] = parsed.residue_ids[chain_number]
        original_row = original_rows_cache[original_number].get(rid_cache[chain_number][row])
        if original_row is not None:
            partner_contig[index] = original_row + 1

    keep = partner_contig >= 0
    t, p, area, partner_contig = t[keep], p[keep], area[keep], partner_contig[keep]

    interfaces: dict[str, list] = {}
    target_chain = node_chain[t]
    partner_chain = node_chain[p]
    keys = ((node_row[t] + 1).astype(np.int64) << 32) | partner_contig.astype(np.int64)
    for chain_number in np.unique(target_chain).tolist():
        of_chain = target_chain == chain_number
        chain_entries = []
        for partner_number in np.unique(partner_chain[of_chain]).tolist():
            pair = of_chain & (partner_chain == partner_number)
            unique_keys, inverse = np.unique(keys[pair], return_inverse=True)
            summed = np.bincount(inverse.reshape(-1), weights=area[pair]).astype(np.float32)
            # A symmetry copy is named with the kept chain behind it, whose alignment maps it.
            partner = mmcifParser.make_partner_chain(
                parsed.chain_id(partner_number),
                None if parsed.kept[partner_number] else parsed.original_chain[partner_number])
            chain_entries.append((partner, unique_keys, summed))
        interfaces[parsed.chain_id(chain_number)] = chain_entries
    return interfaces


# called by database
# called by sdsc
def calculateAverageProfile(profiles):
    #print(f'call of calculateAverageProfiels: {len(profiles)=}')
    if len(profiles) == 0:
        return None
    average_profile = Interaction_profile()
    for chain_type in chain_types:
        for bond_type in bond_types:
            for interaction_type in interaction_types:
                weight_sum = 0.
                degree_sum = 0.
                score_sum = 0.
                for weight, profile in profiles:
                    if profile is None:
                        #print('Profile is None')
                        continue
                    degree = profile.getDegree(chain_type, bond_type, interaction_type)
                    score = profile.getScore(chain_type, bond_type, interaction_type)
                    if np.isnan(degree) or np.isnan(score):
                        continue
                    weight_sum += weight
                    try:
                        degree_sum += float(degree) * weight
                    except TypeError:
                        ...
                    score_sum += score * weight
                if weight_sum == 0.:
                    continue
                average_degree = degree_sum / weight_sum
                average_score = score_sum / weight_sum
                average_profile.setDegree(chain_type, bond_type, interaction_type, average_degree)
                average_profile.setScore(chain_type, bond_type, interaction_type, average_score)
    return average_profile

def disect_rinerator_node_id(node_id: str):
    chain, res_nr, insertioncode, res_name = node_id.split(':')
    return chain, res_nr, insertioncode, res_name

def _contig_index(res_contig_map: dict) -> dict[str, dict]:
    """Per chain, a plain {residue number: contig index} dict.

    The parse loop asked res_contig_map[chain].contains(x) and then
    .get_item(x)[0], which is two full Residue_Map lookups - each one an isinstance
    test, an int() attempt that raises for insertion-code keys, a SparseArray probe
    and a dict fallback - and it did that four or more times per line. Millions of
    lines later that was the single biggest cost in the parse. The map is built once
    here and every lookup afterwards is a dict.get.

    The keys are exactly what Residue_Map holds: ints for plain residue numbers,
    strings for the ones carrying an insertion code, which is the same pair of forms
    the parsed res_nr can take.
    """
    index = {}
    for chain, residue_map in res_contig_map.items():
        chain_index = {}
        for key in residue_map.get_keys():
            value = residue_map.get_item(key)
            if value is not None:
                chain_index[key] = value[0]
        index[chain] = chain_index
    return index


def parse_rinerator_interaction_score_file(
        interaction_score_file: str,
        struct_ligands: set[tuple[str, str | int]],
        metals: set[tuple[str, str | int]],
        ions: set[tuple[str, str | int]],
        chain_type_map: dict[str, str],
        homomer_set: set[str],
        res_contig_map: dict[str, Residue_Map[tuple[int, str]]],
        page: str | None = None,
        ) -> tuple[list[tuple[str, int, str, int, str, str , float]], dict[str, Residue_Map[Interaction_profile]]]:

    if page is None:
        f = gzip.open(interaction_score_file, 'rt')
        lines = f.readlines()
        f.close()
    else:
        lines = page.splitlines(keepends=True)

    interactions: list[tuple[str, int | str, str, int | str, str, str , float]] = []

    profiles: dict[str, list[Interaction_profile]] = {}
    ligand_profiles = {}
    metal_profiles = {}
    ion_profiles = {}
    chain_chain_profiles = {}

    contig_index = _contig_index(res_contig_map)
    profile_lengths = {chain: len(index) for chain, index in contig_index.items()}
    # Imported here and not at the top: importing structman.lib.sdsc runs its __init__, whose
    # residue module imports this one - a cycle whenever rin is imported first.
    from structman.lib.sdsc.consts import residues, ligands
    boring_ligands = ligands.BORING_LIGANDS
    three_to_one = residues.THREE_TO_ONE

    for line in lines[1:]:
        # A:39:_:ASP (cnt:mc_sc) A:41:_:LEU    2.220600
        parts = line.split('\t')
        if len(parts) == 1:
            print(f'{interaction_score_file=}')
            break
        score = float(parts[1])

        #IGNORE ALL OVERLAPS
        if score < 0.:
            continue

        # One split of the edge instead of a split plus two node splits: the node
        # ids are colon separated and the edge is space separated, so the eight
        # fields come out in a single pass.
        res_a, interaction_type, res_b = parts[0].split()
        chain_a, res_nr_a, insertioncode_a, res_name_a = res_a.split(':')
        chain_b, res_nr_b, insertioncode_b, res_name_b = res_b.split(':')
        interaction_base_type: Literal['cnt', 'ovl', 'hbond', 'combi']
        interaction_base_type, interaction_sub_type = interaction_type[1:-1].split(':')
        interaction_type_a: Literal['sc', 'mc', 'ligand', 'all']
        interaction_type_b: Literal['sc', 'mc', 'ligand', 'all']
        interaction_type_a, interaction_type_b = interaction_sub_type.split('_')

        # An insertion code of '_' means there is none, which is almost every
        # residue, so that case skips the format and the failed int() entirely.
        if insertioncode_a == '_':
            try:
                res_nr_a = int(res_nr_a)
            except ValueError:
                pass
        else:
            res_nr_a = f'{res_nr_a}{insertioncode_a}'
            try:
                res_nr_a = int(res_nr_a)
            except ValueError:
                pass
        if insertioncode_b == '_':
            try:
                res_nr_b = int(res_nr_b)
            except ValueError:
                pass
        else:
            res_nr_b = f'{res_nr_b}{insertioncode_b}'
            try:
                res_nr_b = int(res_nr_b)
            except ValueError:
                pass

        if res_name_a in boring_ligands and res_name_a not in three_to_one:
            continue
        if res_name_b in boring_ligands and res_name_b not in three_to_one:
            continue

        index_a = contig_index.get(chain_a)
        index_b = contig_index.get(chain_b)

        if index_a is not None:
            res_conti_a = index_a.get(res_nr_a)
            if res_conti_a is not None:

                if index_b is not None:
                    res_conti_b = index_b.get(res_nr_b)
                    if res_conti_b is not None:

                        if chain_a != chain_b: #Only PPI
                            interactions.append((chain_a, res_conti_a, chain_b, res_conti_b, interaction_base_type, interaction_type_a, score))
                            interactions.append((chain_b, res_conti_b, chain_a, res_conti_a, interaction_base_type, interaction_type_b, score))

                chain_profiles = profiles.get(chain_a)
                if chain_profiles is None:
                    chain_profiles = [None] * profile_lengths[chain_a]
                    profiles[chain_a] = chain_profiles
                profile = chain_profiles[res_conti_a-1]
                if profile is None:
                    profile = Interaction_profile()
                    chain_profiles[res_conti_a-1] = profile

                add_interaction_to_profile(chain_a, res_nr_a, chain_b, res_nr_b, struct_ligands, metals, ions,
                                                    chain_type_map, homomer_set,
                                                    index_a, profile,
                                                    interaction_type_a, interaction_base_type, score, ligand_profiles,
                                                    metal_profiles,
                                                    ion_profiles,
                                                    chain_chain_profiles)

        if index_b is not None:
            res_conti_b = index_b.get(res_nr_b)
            if res_conti_b is not None:

                chain_profiles = profiles.get(chain_b)
                if chain_profiles is None:
                    chain_profiles = [None] * profile_lengths[chain_b]
                    profiles[chain_b] = chain_profiles
                profile = chain_profiles[res_conti_b-1]
                if profile is None:
                    profile = Interaction_profile()
                    chain_profiles[res_conti_b-1] = profile

                add_interaction_to_profile(chain_b, res_nr_b, chain_a, res_nr_a, struct_ligands, metals, ions,
                                                    chain_type_map, homomer_set,
                                                    index_b, profile,
                                                    interaction_type_b, interaction_base_type, score,
                                                    ligand_profiles,
                                                    metal_profiles,
                                                    ion_profiles,
                                                    chain_chain_profiles)
    return interactions, profiles, ligand_profiles, metal_profiles, ion_profiles, chain_chain_profiles


def float_or_none(string : str) -> float | None:
    try:
        return float(string)
    except:
        return None
    
def parse_inflow_file(
        inflow_file: str, 
        res_contig_map: dict[str, Residue_Map[tuple[int, str]]],
        config: Config,
        page=None,
        ):
    if page is None:
        f = open(inflow_file, 'r')
        page = f.read()
        f.close()
    else:
        page: str
    try:
        lines = page.split('\n')
    except TypeError:
        page = page.decode()
        lines = page.split('\n')

    #Node,InflowValue,OutflowValue,Degree,WeightSum,WeightedInflowValue,WeightedOutflowValue,InflowValueFirstPass,OutflowValueFirstPass,WeightedInflowValueFirstPass,WeightedOutflowValueFirstPass

    # -1 , 0         , 1          , 2    , 3       , 4                 , 5                  , 6                  , 7                   , 8                          , 9                                       

    inflow_map: dict[str, np.ndarray] = {}

    for line in lines[1:]:
        if line == '':
            continue
        words = line.split(',')
        node_id = words[0]
        chain, res_nr, insertioncode, res_name = disect_rinerator_node_id(node_id)

        if chain not in res_contig_map:
            continue

        insertioncode = insertioncode.replace('_', '')

        res_id = f'{res_nr}{insertioncode}'

        if chain not in inflow_map:
            inflow_map[chain] = np.zeros((len(res_contig_map[chain].get_keys()), 8), dtype=float) 

        if not res_contig_map[chain].contains(res_id):
            #config.logger.info(f'Residue not in res_contig_map: {inflow_file=} {chain=} {res_id=}')
            continue

        values = np.array(words[1:], dtype=float)
        values = values[[0, 1, 4, 5, 6, 7, 8, 9]]

        res_contig: int = res_contig_map[chain].get_item(res_id)[0]

        inflow_map[chain][res_contig-1] = values
    return inflow_map

def getCentMap(centrality_file: str, res_contig_map: dict[str, Residue_Map[tuple[int, str]]], page: str | None = None):

    if page is None:
        f = gzip.open(centrality_file, 'rt')
        lines = f.read().split('\n')
        f.close()
    else:
        lines = page.split('\n')

    centrality_map = {}

    for line in lines[1:]:
        # Residue        AbsoluteCentrality      LengthNormalizedCentrality      MinMaxNormalizedCentrality      AbsoluteCentralityWithNegative  LengthNormalizedCentralityWithNegative  MinMaxNormalizedCentralityWithNegative  AbsoluteComplexCentrality       LengthNormalizedComplexCentrality       MinMaxNormalizedComplexCentrality       AbsoluteComplexCentralityWithNegative   LengthNormalizedComplexCentralityWithNegative   MinMaxNormalizedComplexCentralityWithNegative
        # A:20:_:TYR      1927.0  0.24084489438820147     1.0     1947.0  0.24334458192725908     1.0     2412.0  0.07389705882352941     1.2516865594187856      2260.0  0.06924019607843138     1.1607601438109914

        # A:9:_:TYR    1036.0    0.150079675503    0.829463570857
        #print(f'{centrality_file} {line}')

        if line == '':
            continue
        if line[0] == '#':
            continue
        if line.count('\t') == 0:
            print(centrality_file, line)
            continue
        try:
            words = line.split('\t')
            res = words[0]

            cent_scores = Centrality_scores()

            for pos, attr_name in enumerate(cent_scores.__slots__, start = 1):
                cent_scores.__setattr__(attr_name, float_or_none(words[pos]))

            [chain, res_nr, insertioncode, res_name] = res.split(':')

            if chain not in res_contig_map:
                continue

            res_nr = "{}{}".format(res_nr, insertioncode.replace('_', ''))
            try:
                res_nr = int(res_nr)
            except:
                pass

            if chain not in centrality_map:
                centrality_map[chain] = [None] * len(res_contig_map[chain].get_keys())

            if not res_contig_map[chain].contains(res_nr):
                continue

            centrality_map[chain][res_contig_map[chain].get_item(res_nr)[0]-1] = cent_scores
        except:
            # some of the rins are not updated, this leads to an error here,-> simply update all rins
            print('Error in getCentMap: ', centrality_file)
            [e, f, g] = sys.exc_info()
            g = traceback.format_exc()
            print('\n'.join([str(e), str(f), str(g)]))
            continue

    return centrality_map

def add_to_mol_type_profile(chain, res, score, mol_type_profile):
    if chain not in mol_type_profile:
        mol_type_profile[chain] = Residue_Map()
    if not mol_type_profile[chain].contains(res):
        mol_type_profile[chain].add_item(res, (1, score))
    else:
        deg, total_score = mol_type_profile[chain].get_item(res)
        deg += 1
        total_score += score
        mol_type_profile[chain].add_item(res, (deg, total_score))

def add_interaction_to_profile(
        chain: str,
        res: int | str,
        chain_b: str,
        res_b: int | str,
        ligands: set[tuple[str, int | str]],
        metals: set[tuple[str, int | str]],
        ions: set[tuple[str, int | str]],
        chain_type_map: dict[str, str],
        homomer_set: set[str],
        chain_contig_index: dict,
        profile: Interaction_profile,
        chaintype: str,
        bondtype: str,
        score: float,
        ligand_profiles,
        metal_profiles,
        ion_profiles,
        chain_chain_profiles
        ) -> None:
    
    if bondtype == 'combi':
        if chaintype != 'all':
            return
        if (chain_b, res_b) in ligands:
            add_to_mol_type_profile(chain, res, score, ligand_profiles)
        elif (chain_b, res_b) in metals:
            add_to_mol_type_profile(chain, res, score, metal_profiles)
        elif (chain_b, res_b) in ions:
            add_to_mol_type_profile(chain, res, score, ion_profiles)
        elif chain_b != chain:
            add_to_mol_type_profile(chain, chain_b, score, chain_chain_profiles)
        return
    
    if (chain_b, res_b) in ligands:
        interaction_type = 'ligand'
        
    elif (chain_b, res_b) in metals:
        interaction_type = 'metal'
    elif (chain_b, res_b) in ions:
        interaction_type = 'ion'
    elif chain != chain_b:
        if chain_b not in chain_type_map:
            return
        if chain_b in homomer_set:
            interaction_type = 'Homomer'
        else:
            interaction_type = chain_type_map[chain_b]
    else:
        # Intra-chain, so both residues are in this chain's own contig index. Four
        # Residue_Map lookups became two dict gets.
        res_conti = chain_contig_index.get(res)
        if res_conti is None:
            return
        res_conti_b = chain_contig_index.get(res_b)
        if res_conti_b is None:
            return
        res_dist = abs(res_conti - res_conti_b)
        if res_dist < 2:
            interaction_type = 'neighbor'
        elif res_dist < 6:
            interaction_type = 'short'
        else:
            interaction_type = 'long'

    profile.addEdge(chaintype, bondtype, interaction_type, score, chain_b, res_b)


def calculateIAPProfiles(
        interaction_map: list,
        chains: list[str],
        ligands: set[tuple[str, str]],
        metals: set[tuple[str, str]],
        ions: set[tuple[str, str]]):
    ligand_profiles = {}
    metal_profiles = {}
    ion_profiles = {}
    chain_chain_profiles = {}

    for chain, res in ligands:
        deg = 0
        total_score = 0.0
        if chain not in interaction_map:
            # This can happen if the chain consists only of ligands with at least one non-boring ligand
            # and this non-boring ligand only has bonds with boring ligands
            continue
        if interaction_map[chain].contains(res):
            for chain_b in interaction_map[chain].get_item(res):
                for res_b in interaction_map[chain].get_item(res)[chain_b].get_keys():
                    interactions = interaction_map[chain].get_item(res)[chain_b].get_item(res_b)
                    for bondtype, chaintype, score in interactions:
                        if bondtype != 'combi':
                            continue
                        if chaintype != 'all':
                            continue
                        total_score += score
                        deg += 1
        ligand_profiles[(chain, res)] = [deg, total_score]

    #print(len(ligand_profiles))

    for chain, res in metals:
        deg = 0
        total_score = 0.0
        if interaction_map[chain].contains(res):
            for chain_b in interaction_map[chain].get_item(res):
                for res_b in interaction_map[chain].get_item(res)[chain_b].get_keys():
                    interactions = interaction_map[chain].get_item(res)[chain_b].get_item(res_b)
                    for bondtype, chaintype, score in interactions:
                        if bondtype != 'combi':
                            continue
                        if chaintype != 'all':
                            continue
                        total_score += score
                        deg += 1
        metal_profiles[(chain, res)] = [deg, total_score]

    #print(len(metal_profiles))

    for chain, res in ions:
        deg = 0
        total_score = 0.0
        if interaction_map[chain].contains(res):
            for chain_b in interaction_map[chain].get_item(res):
                for res_b in interaction_map[chain].get_item(res)[chain_b].get_keys():
                    interactions = interaction_map[chain].get_item(res)[chain_b].get_item(res_b)
                    for bondtype, chaintype, score in interactions:
                        if bondtype != 'combi':
                            continue
                        if chaintype != 'all':
                            continue
                        total_score += score
                        deg += 1
        ion_profiles[(chain, res)] = [deg, total_score]

    #print(len(ion_profiles))

    for chain in chains:
        #print(chain)
        if chain  not in interaction_map:
            continue
        for res in interaction_map[chain].get_keys():
            if (chain, res) in ligands:
                continue
            if (chain, res) in metals:
                continue
            if (chain, res) in ions:
                continue
            for chain_b in interaction_map[chain].get_item(res):
                if chain == chain_b:
                    continue
                for res_b in interaction_map[chain].get_item(res)[chain_b].get_keys():
                    if (chain_b, res_b) in ligands:
                        continue
                    if (chain_b, res_b) in metals:
                        continue
                    if (chain_b, res_b) in ions:
                        continue
                    if (chain, chain_b) not in chain_chain_profiles:
                        chain_chain_profiles[(chain, chain_b)] = [0, 0.0]

                    interactions = interaction_map[chain].get_item(res)[chain_b].get_item(res_b)
                    for bondtype, chaintype, score in interactions:
                        if bondtype != 'combi':
                            continue
                        if chaintype != 'all':
                            continue

                        chain_chain_profiles[(chain, chain_b)][0] += 1
                        chain_chain_profiles[(chain, chain_b)][1] += score

    return ligand_profiles, metal_profiles, ion_profiles, chain_chain_profiles


# called by templateFiltering

def lookup(
        structure_id: str,
        page: str,
        config: Config,
        ligands: set[tuple[str, int | str]], 
        metals: set[tuple[str, int | str]],
        ions:set[tuple[str, int | str]],
        res_contig_map: dict[str, Residue_Map[tuple[int, str]]],
        base_path: str,
        chain_type_map: dict[str, str],
        homomer_set: set[str],
        model_path : str | None = None,
        keep_tmp_files: bool = True
        ) -> tuple[
            dict[str, Residue_Map[Interaction_profile]],
            dict,
            dict,
            dict,
            dict,
            dict[str, Residue_Map[dict[str, Residue_Map[list[tuple[str, str, float]]]]]]
        ]:

    runtimes = []
    t0 = time.time()
    if config.verbosity >= 4:
        config.logger.info(f'Call of rin.lookup: {structure_id=} {base_path=} {model_path=} {keep_tmp_files=} {config.custom_db_path=}')

    folder_path, path_stem, structure_id = get_entry_path(structure_id, config.rin_db_path, custom_db_path= config.custom_db_path, model_path=model_path, path_to_model_db=config.path_to_model_db, temp_folder=config.tmp_folder)

    if config.verbosity >= 4:
        config.logger.info(f'Paths in rin.lookup: {structure_id=} {folder_path=} {path_stem=}')

    afdb_rin_page = None
    afdb_cent_page = None
    afdb_iof_page = None
    if is_alphafold_model(structure_id):
        if config.afdb is not None:
            rin_and_cent = get_afdb_rin_and_cent(structure_id, config)
            if rin_and_cent is not None:
                afdb_rin_page, afdb_cent_page, afdb_iof_page = rin_and_cent
                if afdb_rin_page is not None:
                    afdb_rin_page = afdb_rin_page.decode('ascii')
                    afdb_cent_page = afdb_cent_page.decode('ascii')
                    try:
                        afdb_iof_page = afdb_iof_page.decode('ascii')
                    except AttributeError as err:
                        raise AttributeError(f'{err=} {structure_id=}')
            else:
                config.errorlog.add_warning(f'RIN and centralities missing from AFDB for {structure_id=}')

    interaction_score_file = f"{path_stem}_intsc.ea.gz"

    if not os.path.isfile(interaction_score_file) and afdb_rin_page is None:
        if config.verbosity >= 3:
            config.logger.info(f'Did not find RIN: {interaction_score_file}, folder path: {folder_path=} {config.rin_db_path=} {config.custom_db_path=} {model_path=} {config.tmp_folder=}' )

        if not os.path.isdir(folder_path):
            try:
                os.makedirs(folder_path)
            except OSError:
                return f'RIN not found and calculation of RIN failed for: {structure_id=}, {model_path=} {interaction_score_file=}'

        calcRIN(config, page.encode(), folder_path, path_stem, structure_id, config.rinerator_path, True, structure_path=model_path)

        interaction_score_file = f"{path_stem}_intsc.ea.gz"
        
        if not os.path.isfile(interaction_score_file):
            message = f'RIN not found and calculation of RIN failed for: {structure_id=}, {model_path=} {interaction_score_file=}'
            if config.verbosity >= 3:
                config.logger.info(message)
            return message

    network_file = f"{path_stem}.sif.gz"
    interaction_count_file = f"{path_stem}_nrint.ea.gz"
    residue_file = f"{path_stem}_res.txt.gz"
    centrality_file = f"{path_stem}_btw_cent.txt.gz"
    inflow_file = f'{path_stem}_in_out_flow.csv'

    t1 = time.time()
    runtimes.append(t1-t0)
    if config.verbosity >= 4:
        config.logger.info(f'Call of parse_rinerator_interaction_score_file: {structure_id} {interaction_score_file} {t1-t0} {res_contig_map=} {chain_type_map=} {ligands=}')

    profiles: dict[str, Residue_Map[Interaction_profile]]
    (
        interaction_list,
        profiles,
        ligand_profiles,
        metal_profiles,
        ion_profiles,
        chain_chain_profiles
    ) = parse_rinerator_interaction_score_file(
        interaction_score_file, ligands, metals, ions,
        chain_type_map, homomer_set, res_contig_map, page = afdb_rin_page)

    t2 = time.time()
    runtimes.append(t2-t1)
    if config.verbosity >= 4:
        config.logger.info(f'Call of getCentMap: {structure_id}  {centrality_file} {t2-t1}')

    centrality_map: dict[str, Residue_Map[Centrality_scores]] = {}

    if os.path.isfile(centrality_file):
        centrality_map = getCentMap(centrality_file, res_contig_map, page=afdb_cent_page)
    else:
        centrality_map = {}

    chains = list(res_contig_map.keys())

    if afdb_iof_page is None:
        if not os.path.isfile(inflow_file):
            call_in_out_flow(f"{path_stem}_intsc.ea.gz", inflow_file)

        inflow_map = parse_inflow_file(inflow_file, res_contig_map, config)
    else:
        inflow_map = parse_inflow_file(inflow_file, res_contig_map, config, page=afdb_iof_page)

    t3 = time.time()
    runtimes.append(t3-t2)
    if config.verbosity >= 4:
        config.logger.info(f'After getCentMap: {structure_id} {centrality_file} {t3-t2}')

    if len(chains) == 0:
        return f'Illegal input, no chains chosen in RIN lookup of {structure_id}'

    t4 = time.time()
    runtimes.append(t4-t3)
    if config.verbosity >= 4:
        config.logger.info(f'Call of calculateIAPProfiles: {structure_id} {t4-t3}')

    if len(profiles) == 0:
        return f'Profiles_map is empty, in RIN lookup of {structure_id}'
    
    #ligand_profiles, metal_profiles, ion_profiles, chain_chain_profiles = calculateIAPProfiles(interaction_list, chains, ligands, metals, ions)

    if not keep_tmp_files:
        os.remove(interaction_score_file)
        os.remove(network_file)
        os.remove(interaction_count_file)
        os.remove(residue_file)
        os.remove(centrality_file)
    else:
        if model_path is not None:
            model_directory = os.path.dirname(model_path)
            network_filename = os.path.basename(network_file)
            target_path = f'{model_directory}/{network_filename}'
            if network_file != target_path:
                shutil.copyfile(network_file, target_path)
            target_score_file = f'{model_directory}/{os.path.basename(interaction_score_file)}'
            if interaction_score_file != target_score_file:
                shutil.copyfile(interaction_score_file, target_score_file)


    t5 = time.time()
    runtimes.append(t5-t4)
    if config.verbosity >= 4:
        config.logger.info(f'At end of rin.lookup: {structure_id} {t5-t4} {t5-t0}')

    return profiles, centrality_map, inflow_map, ligand_profiles, metal_profiles, ion_profiles, chain_chain_profiles, interaction_list, runtimes
