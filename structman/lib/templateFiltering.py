import math
import os
import subprocess
import sys
import time
import gc
import psutil
from itertools import cycle
import numpy as np
from numba import njit
from numba.core import types as numba_types
from numba.typed import List as NumbaList
from numba.typed import Dict as NumbaDict

import ray

from structman.lib import rin
from structman.lib import position_interactions
from structman.lib import structural_analysis
from structman.lib import structure_source
from structman.lib.structural_analysis import Parsed_structure
from structman.lib.rin import (
    CONTACT_FAMILY, profile_degree_index, total_interface_scores_from_matrix,
    )
from structman.lib.database.insertion_lib import remote_insertResidues, insertComplexes
from structman.lib.database.retrieval import retrieve_structure_info_from_struct_ids
from structman.base_utils.base_utils import (
    median, distance,
    is_alphafold_model,
    aggregate_times, print_times, add_to_times,
    reset_logger_for_remotes,
    Residue_Map, struct_id_to_bin_nr, pack, Slotted_obj
)
from structman.base_utils.config_class import Config
from structman.base_utils.ray_utils import parallel_db_access, ray_init, process_memory_breakdown
from structman.base_utils.chain_consts import (
    is_usable_chain_id, chain_id_number, MAX_NUMBER_OF_CHAINS, CHAIN_ID_ORDER)
from structman.lib.sdsc.consts.residues import CORRECT_COUNT, BIN_THREE_TO_ONE, THREE_TO_ONE, BLOSUM62, ONE_TO_THREE, RESIDUE_MAX_ACC, HYDROPATHY, METAL_ATOMS, ION_ATOMS
from structman.lib.sdsc import sdsc_utils
from structman.lib.sdsc import residue as residue_package
from structman.lib.sdsc import interface as interface_package
from structman.lib.aggregation import classification


# called by database
def candidateScore(lig_sub_dist, chain_sub_dist, lig_wf=1.0, chain_wf=1.0, useBlosum=False, aac="", blosum_wf=0.5):
    if useBlosum:
        if aac == "":
            raise NameError("If useBlosum is True, an aac is needed")

        try:
            blosum_value = 0.6 - float(BLOSUM62[(aac[0], aac[-1])]) / 10
        except KeyError:
            blosum_value = 0.6 - float(BLOSUM62[(aac[-1], aac[0])]) / 10
        blosum_value = max(blosum_value, 0.0)
    else:
        blosum_value = 1.0
        blosum_wf = 0.0

    # project the criteria to [0,1] via logistic regression
    lig_value = (1 + math.exp(lig_sub_dist - 10))**(-1)
    chain_value = (1 + math.exp(chain_sub_dist - 10))**(-1)

    if lig_sub_dist == -1:
        lig_value = 0.0
    if chain_sub_dist == -1:
        chain_value = 0.0

    ws = sum((lig_wf, chain_wf, blosum_wf))

    candidate = sum((lig_value * lig_wf, chain_value * chain_wf, blosum_value * blosum_wf)) / ws
    return candidate


def calcDSSP(path, DSSP, angles=False):

    dssp_dict: dict[str, Residue_Map[tuple[float, float, float, str]]] = {}
    errorlist = []

    try:
        p = subprocess.Popen([DSSP, path], universal_newlines=True, stdout=subprocess.PIPE, stderr=subprocess.PIPE)
        out, err = p.communicate()
    except OSError:
        out = ''
        err = f'{sys.exc_info()[0]!s} {sys.exc_info()[1]!s}'
    # Alert user for errors
    if err.strip() and not out.strip():
        
        errorlist.append(f'DSSP failed to produce an output\n{path}\n{err}\n')
        return dssp_dict, errorlist

    lines = out.split('\n')

    i = 1

    for line in lines:
        if line == '':
            continue
        words = line.split()
        if words[0] == '#':
            break
        i += 1

    for line in lines[i:]:
        if line == '':
            continue
        if len(line) < 46:
            continue
        if line[9] == " ":
            continue

        res = (line[5:11]).replace(" ", "")  # this includes the insertion code
        
        chain = line[11]
        aa_type_one_letter = line[13]
        ssa = line[16]
        racc = None
        relative_main_chain_acc = None
        relative_side_chain_acc = None

        try:
            acc = float(line[34:38])
            main_chain_acc = float(line[38:42])
            side_chain_acc = float(line[42:46])
        except ValueError:
            errorlist.append(f'DSSP float conversion failed for: \n{path}\nChain: {chain}, Residue: {res},{aa_type_one_letter}\n{line}\n\n')
            acc = None

        if acc is not None:
            try:
                if aa_type_one_letter == 'X':
                    macc = 220.0
                elif aa_type_one_letter.islower():  # This happens for SS-bond cysteines
                    aa = ONE_TO_THREE['C']
                    macc = RESIDUE_MAX_ACC['Sander'][aa]
                else:
                    aa = ONE_TO_THREE[aa_type_one_letter]
                    macc = RESIDUE_MAX_ACC['Sander'][aa]
                racc = acc / macc
                relative_main_chain_acc = main_chain_acc / macc
                relative_side_chain_acc = side_chain_acc / macc
            except (KeyError, ZeroDivisionError):
                errorlist.append(f'DSSP ({DSSP}) failed for: \n{path}\nChain: {chain}, Residue: {res},{aa_type_one_letter}\n{line}\n\n')
                racc = None
                relative_main_chain_acc = None
                relative_side_chain_acc = None

        phi = None
        psi = None
        tco = None
        kappa = None
        alpha = None

        try:
            if len(line) > 123:
                tco = float(line[93:99].replace(" ", ""))
                kappa = float(line[99:105].replace(" ", ""))
                alpha = float(line[105:111].replace(" ", ""))
                phi = float(line[111:117].replace(" ", ""))
                psi = float(line[117:123].replace(" ", ""))
                
        except ValueError:
            errorlist.append(f'DSSP failed for (angles): \n{path}\nChain: {chain}, Residue: {res},{aa_type_one_letter}\n{line}\n\n')

        if chain not in dssp_dict:
            dssp_dict[chain] = Residue_Map()
        dssp_dict[chain].add_item(res, (racc, relative_main_chain_acc, relative_side_chain_acc, ssa))
        if angles:
            dssp_dict[chain].add_item(res, (racc, relative_main_chain_acc, relative_side_chain_acc, ssa, phi, psi, tco, kappa, alpha))
    return dssp_dict, errorlist



# --- the parsed structure ----------------------------------------------------
#
# Chain-number indexed columns (structural_analysis.Parsed_structure). parsePDB, the PDB format
# parser, fills the 62 slots of CHAIN_ID_ORDER; structural_analysis.parse_structure, the mmCIF one,
# numbers the chains of its structure, whatever their names.

_PS_CHAIN_TYPE_NAMES = structural_analysis.CHAIN_TYPE_NAMES
_PS_PROTEIN = structural_analysis.CHAIN_PROTEIN
_PS_RNA = structural_analysis.CHAIN_RNA
_PS_DNA = structural_analysis.CHAIN_DNA
_PS_PEPTIDE = structural_analysis.CHAIN_PEPTIDE
_PS_MISC = structural_analysis.CHAIN_MISC
_PS_CHAIN_TYPE_CODES = structural_analysis.CHAIN_TYPE_CODES


def contig_map_to_list_dict(
        res_contig_map: dict[str, Residue_Map[tuple[int, str]]],
        chain_type_map: dict[str, str]
        ) -> dict[str, list[None | str]]:
    contig_lists: dict[str, list[None | str] | None] = {}

    for chain in res_contig_map:
        if chain_type_map[chain] != 'Protein':
            contig_lists[chain] = None
            continue
        try:
            keys: list[int | str] = res_contig_map[chain].get_keys()
            contig_list: list[None | str] = [None] * (len(keys) + 1)
            for key in keys:
                res_contig, _ = res_contig_map[chain].get_item(key)
                contig_list[res_contig] = key
            contig_lists[chain] = contig_list
        except IndexError as err:
            contigs = []
            for key in res_contig_map[chain].get_keys():
                res_contig, _ = res_contig_map[chain].get_item(key)
                contigs.append(res_contig)
            raise IndexError(f'contig_map_to_list_dict failed for {chain=} {chain_type_map=} {err=} {len(keys)=} {len(contigs)=} {sorted(contigs)=}')

    return contig_lists

def safe_int(value: str) -> int | str:
    try:
        return int(value)
    except ValueError:
        return value

def reindex_by_contig(res_nr_map: dict, res_contig_map_chain: Residue_Map) -> dict:
    reindexed_map = {}
    for res_nr in res_nr_map:
        try:
            res_index = res_contig_map_chain.get_item(res_nr)[0] - 1
        except TypeError:
            continue
        reindexed_map[res_index] = res_nr_map[res_nr]
    return reindexed_map

def parsePDB(input_page: str) -> "Parsed_structure":
    """
    Parses a PDB-file and takes all atomic coordinates.

    Input:
    input_page: String ; content of a pdb file

    Output:
    coordinate_map: ,{Hetatm-Residue (inlcuding insertion_code):[Resname,{atomnr:(atomname,x,y,z)}]}]}
    """

    lines = input_page.split('\n')

    # Chain-indexed columns rather than dicts keyed by chain id: chain ids are
    # single characters from the fixed CHAIN_ID_ORDER alphabet, so 62 slots cover
    # any structure, and a chain's slot is a table lookup rather than a string
    # hash on every atom line. chain_order keeps the order chains were first met
    # in, which several consumers depend on.
    slots = MAX_NUMBER_OF_CHAINS
    chain_order: list[int] = []
    coordinate_map: list = [None] * slots
    res_contig_map: list = [None] * slots
    contig_help_map: list[int] = [0] * slots

    modres_map: list = [None] * slots

    ssbond_map: list = [None] * slots
    link_map: list = [None] * slots
    cis_conformation_map: list = [None] * slots
    cis_follower_map: list = [None] * slots

    chain_type_map: list = [None] * slots
    chain_type = '-'

    peptide_count: list = [None] * slots

    all_coords: list = [None] * slots

    # Keyed by chain number, like everything else; Parsed_structure.chain_keyed
    # turns them back into chain ids for the RIN lookup.
    ligands: set[tuple[int, int | str]] = set()
    metals: set[tuple[int, int | str]] = set()
    ions: set[tuple[int, int | str]] = set()
    rare_residues = set()
    b_factors: list = [None] * slots

    firstAltLoc = None

    for line in lines:
        if len(line) > 5:
            record_name: str = line[0:6].replace(" ", "")
            if record_name == "ENDMDL":
                break
            elif record_name == 'SEQRES':
                for tlc in line[19:].split():
                    tlc = tlc.strip()
                    if len(tlc) != 3:
                        continue
                    if tlc not in THREE_TO_ONE:
                        rare_residues.add(tlc)
        # ignore short lines
        if len(line) > 20:

            if record_name.count('ATOM') > 0 and record_name != 'ATOM':  # 100k atom bug fix
                atom_nr: int = int(f'{record_name[4:]}{line[6:11].replace(" ", "")}')
                record_name = 'ATOM'
            else:
                try:
                    atom_nr: int | None = int(line[6:11].replace(" ", ""))
                except ValueError:
                    atom_nr = None

            atom_name = line[12:16].replace(" ", "")
            res_name = line[17:20].replace(" ", "")

            if len(line) > 21:
                if record_name == 'MODRES':
                    chain_id = line[16]
                    res_nr = safe_int(line[18:23].replace(" ", ""))
                    res_name = line[24:27].replace(" ", "")
                    if modres_map[chain_number] is None:
                        modres_map[chain_number] = {}
                    if res_nr not in modres_map[chain_number]:
                        modres_map[chain_number][res_nr] = res_name

                if record_name == 'SSBOND':
                    chain_1 = line[15]
                    res_nr_1 = safe_int(line[17:22].replace(" ", ""))
                    chain_2 = line[29]
                    res_nr_2 = safe_int(line[31:36].replace(" ", ""))

                    ssbond_len = float(line[73:78].replace(' ', ''))
                    # The record names two chains; either may be outside the alphabet.
                    number_1 = chain_id_number(chain_1)
                    number_2 = chain_id_number(chain_2)
                    if number_1 != -1:
                        if ssbond_map[number_1] is None:
                            ssbond_map[number_1] = {}
                        ssbond_map[number_1][res_nr_1] = (chain_2, res_nr_2, ssbond_len)
                    if number_2 != -1:
                        if ssbond_map[number_2] is None:
                            ssbond_map[number_2] = {}
                        ssbond_map[number_2][res_nr_2] = (chain_1, res_nr_1, ssbond_len)

                if record_name == 'LINK  ':
                    atom_1 = line[12:16].replace(" ", "")
                    res_name_1 = line[17:20].replace(" ", "")
                    res_nr_1 = safe_int(line[22:27].replace(" ", ""))
                    chain_1 = line[21]

                    atom_2 = line[42:46].replace(" ", "")
                    res_name_2 = line[47:50].replace(" ", "")
                    res_nr_2 = safe_int(line[52:57].replace(" ", ""))
                    chain_2 = line[51]

                    altLoc_1 = line[16]
                    altLoc_2 = line[46]
                    if firstAltLoc is None and altLoc_1 != ' ':
                        firstAltLoc = altLoc_1  # The first found alternative Location ID is set as the major alternative location ID or firstAltLoc
                    if altLoc_1 != ' ' and altLoc_1 != firstAltLoc:  # Whenever an alternative Location ID is found, which is not firstAltLoc, then skip the line
                        continue
                    if altLoc_2 != ' ' and altLoc_2 != firstAltLoc:  # Whenever an alternative Location ID is found, which is not firstAltLoc, then skip the line
                        continue

                    link_dist = float(line[73:78].replace(" ", ""))

                    number_1 = chain_id_number(chain_1)
                    number_2 = chain_id_number(chain_2)
                    if number_1 != -1:
                        if link_map[number_1] is None:
                            link_map[number_1] = {}
                        link_map[number_1][res_nr_1] = (atom_1, res_name_1, atom_2, res_name_2, res_nr_2, chain_2, link_dist)
                    if number_2 != -1:
                        if link_map[number_2] is None:
                            link_map[number_2] = {}
                        link_map[number_2][res_nr_2] = (atom_2, res_name_2, atom_1, res_name_1, res_nr_1, chain_1, link_dist)

                if record_name == 'CISPEP':
                    res_name_1 = line[11:14].replace(" ", "")
                    chain_1 = line[15]
                    res_nr_1 = safe_int(line[17:22].replace(" ", ""))
                    res_name_2 = line[25:28].replace(" ", "")
                    chain_2 = line[29]
                    res_nr_2 = safe_int(line[31:36].replace(" ", ""))
                    angle = float(line[53:59].replace(" ", ""))

                    number_1 = chain_id_number(chain_1)
                    number_2 = chain_id_number(chain_2)
                    if number_1 != -1:
                        if cis_conformation_map[number_1] is None:
                            cis_conformation_map[number_1] = {}
                        cis_conformation_map[number_1][res_nr_1] = (res_name_2, chain_2, res_nr_2, angle)
                    if number_2 != -1:
                        if cis_follower_map[number_2] is None:
                            cis_follower_map[number_2] = {}
                        cis_follower_map[number_2][res_nr_2] = (res_name_1, chain_1, res_nr_1, angle)

                chain_id = line[21]

                # Chain ids are single characters from the fixed CHAIN_ID_ORDER alphabet;
                # anything else (a blank chain id above all) has no chain number and is
                # dropped rather than carried through as a key nothing can index.
                chain_number = chain_id_number(chain_id)
                if chain_number == -1:
                    continue

                if modres_map[chain_number] is None:
                    modres_map[chain_number] = {}

                res_nr = safe_int(line[22:27].replace(" ", ""))  # [22:27] includes the insertion_code

                if record_name == "ATOM" or record_name == "HETATM":
                    altLoc = line[16]
                    if firstAltLoc is None and altLoc != ' ':
                        firstAltLoc = altLoc  # The first found alternative Location ID is set as the major alternative location ID or firstAltLoc
                    if altLoc != ' ' and altLoc != firstAltLoc:  # Whenever an alternative Location ID is found, which is not firstAltLoc, then skip the line
                        continue

            if len(line) > 60:
                try:
                    b_factor = float(line[61:67].replace(" ", ""))
                except ValueError:
                    b_factor = 0.0
            else:
                b_factor = 0.0  # reset per line so a short line can't reuse the previous line's value
            if record_name == "ATOM" or record_name == 'MODRES' or record_name == "HETATM":
                if chain_type_map[chain_number] is None:
                    if record_name == "ATOM" or record_name == 'MODRES':
                        if len(res_name) == 1:
                            chain_type = "RNA"
                        elif len(res_name) == 2:
                            chain_type = "DNA"
                        elif len(res_name) == 3:
                            chain_type = "Protein"
                        chain_type_map[chain_number] = chain_type
                        peptide_count[chain_number] = [0, 0]
                    elif record_name == 'HETATM':
                        if res_name in THREE_TO_ONE or not sdsc_utils.boring(res_name) or (res_name in rare_residues):
                            chain_type_map[chain_number] = "Protein"
                            peptide_count[chain_number] = [0, 0]
                        elif len(res_name) == 1:
                            chain_type_map[chain_number] = "RNA"
                            peptide_count[chain_number] = [0, 0]
                        elif len(res_name) == 2:
                            chain_type_map[chain_number] = "DNA"
                            peptide_count[chain_number] = [0, 0]
                        else:
                            chain_type_map[chain_number] = 'MISC'


                if record_name == 'HETATM':
                    if res_name in THREE_TO_ONE or not sdsc_utils.boring(res_name) or (res_name in rare_residues):  # For a hetero peptide 'boring' hetero amino acids are allowed as well as other non boring molecules not in THREE_TO_ONE, which are hopefully some kind of anormal amino acids
                        peptide_count[chain_number][1] += 1
                    elif len(res_name) < 3:
                        peptide_count[chain_number][0] += 1

                elif record_name == "ATOM" or record_name == 'MODRES':
                    if res_name != 'UNK':
                        peptide_count[chain_number][0] += 1
                    else:
                        peptide_count[chain_number][1] += 1

                    if len(res_name) == 1:
                        chain_type_map[chain_number] = "RNA"
                    elif len(res_name) == 2:
                        chain_type_map[chain_number] = "DNA"

            if record_name == "ATOM" and len(line) > 50 and atom_name[0] not in ('H', 'D'):
                x = float(line[30:38].replace(" ", ""))
                y = float(line[38:46].replace(" ", ""))
                z = float(line[46:54].replace(" ", ""))
                if coordinate_map[chain_number] is None:
                    coordinate_map[chain_number] = [Residue_Map(), Residue_Map()]
                    chain_order.append(chain_number)
 
                    all_coords[chain_number] = []

                if not coordinate_map[chain_number][0].contains(res_nr):
                    coordinate_map[chain_number][0].add_item(res_nr, (res_name, []))

                coordinate_map[chain_number][0].get_item(res_nr)[1].append((atom_nr, x, y, z))

                if b_factors[chain_number] is None:
                    b_factors[chain_number] = {}
                if res_nr not in b_factors[chain_number]:
                    b_factors[chain_number][res_nr] = []
                b_factors[chain_number][res_nr].append(b_factor)

                all_coords[chain_number].append((x, z, y))

                if res_contig_map[chain_number] is None:
                    res_contig_map[chain_number] = Residue_Map()
                    res_contig_map[chain_number].add_item(res_nr, (1, res_name))
                    contig_help_map[chain_number] = 1
                elif not res_contig_map[chain_number].contains(res_nr):
                    contig_help_map[chain_number] += 1
                    res_contig_map[chain_number].add_item(res_nr, (contig_help_map[chain_number], res_name))

            if record_name == "HETATM" and len(line) > 50:
                x = float(line[30:38].replace(" ", ""))
                y = float(line[38:46].replace(" ", ""))
                z = float(line[46:54].replace(" ", ""))
                if coordinate_map[chain_number] is None:
                    coordinate_map[chain_number] = [Residue_Map(), Residue_Map()]
                    chain_order.append(chain_number)

                if res_nr in modres_map[chain_number] or (res_name in THREE_TO_ONE) or (res_name in rare_residues):  # If it is a modified residue, than add it to the normal residues...
                    if atom_name[0] in ('H', 'D'):
                        continue
                    if res_nr not in modres_map[chain_number]:
                        modres_map[chain_number][res_nr] = res_name
                    if not coordinate_map[chain_number][0].contains(res_nr):
                        coordinate_map[chain_number][0].add_item(res_nr, (res_name, []))
                    coordinate_map[chain_number][0].get_item(res_nr)[1].append((atom_nr, x, y, z))

                    if b_factors[chain_number] is None:
                        b_factors[chain_number] = {}
                    if res_nr not in b_factors[chain_number]:
                        b_factors[chain_number][res_nr] = []
                    b_factors[chain_number][res_nr].append(b_factor)

                    if all_coords[chain_number] is None:
                        all_coords[chain_number] = []

                    all_coords[chain_number].append((x, z, y))

                    if res_contig_map[chain_number] is None:
                        res_contig_map[chain_number] = Residue_Map()
                        res_contig_map[chain_number].add_item(res_nr, (1, res_name))
                        contig_help_map[chain_number] = 1
                    elif not res_contig_map[chain_number].contains(res_nr):
                        contig_help_map[chain_number] += 1
                        res_contig_map[chain_number].add_item(res_nr, (contig_help_map[chain_number], res_name))

                else:
                    if not coordinate_map[chain_number][1].contains(res_nr):  # If not, then add it to the ligands
                        coordinate_map[chain_number][1].add_item(res_nr, (res_name, []))
                    coordinate_map[chain_number][1].get_item(res_nr)[1].append((atom_nr, x, y, z))

                    if all_coords[chain_number] is None:
                        all_coords[chain_number] = []

                    all_coords[chain_number].append((x, z, y))

                    if res_name in METAL_ATOMS:
                        metals.add((chain_number, res_nr))
                    elif res_name in ION_ATOMS:
                        ions.add((chain_number, res_nr))
                    else:
                        ligands.add((chain_number, res_nr))


    box_map: list = [None] * slots
    for chain_number in chain_order:
        if all_coords[chain_number] is None:
            continue
        # PDB coordinates carry three decimals below 1e4, i.e. seven significant
        # digits, which is exactly what float32 holds. The distance kernels these
        # feed already work in float32.
        all_coords[chain_number] = np.array(all_coords[chain_number], dtype=np.float32)
        box_map[chain_number] = np.empty(6, dtype=np.float32)

        box_map[chain_number][0] = min(all_coords[chain_number][...,0])
        box_map[chain_number][1] = max(all_coords[chain_number][...,0])

        box_map[chain_number][2] = min(all_coords[chain_number][...,1])
        box_map[chain_number][3] = max(all_coords[chain_number][...,1])

        box_map[chain_number][4] = min(all_coords[chain_number][...,2])
        box_map[chain_number][5] = max(all_coords[chain_number][...,2])

    # New Peptide detection counts irregular amino acids
    for chain_number in range(slots):
        if peptide_count[chain_number] is None:
            continue
        if chain_type_map[chain_number] == 'DNA' or chain_type_map[chain_number] == 'RNA':
            continue

        if peptide_count[chain_number][0] <= peptide_count[chain_number][1] * 2:
            chain_type_map[chain_number] = 'Peptide'
        elif (peptide_count[chain_number][0] + peptide_count[chain_number][1]) < 300:  # Total number of atoms
            chain_type_map[chain_number] = 'Peptide'

    ordered_b_factors: list = [None] * slots
    for chain_number in chain_order:
        ordered_keys = coordinate_map[chain_number][0].get_ordered_keys()
        lens = []
        for key in ordered_keys:
            lens.append(len(coordinate_map[chain_number][0].get_item(key)[1]))
        if len(lens) > 0:
            max_atoms = max(lens)

            # float32 holds the coordinates exactly (see the box_map comment
            # above) and the atom number alongside them: the 100k-atom fix in
            # parsePDB caps atom numbers at 7 digits, well inside float32's exact
            # integer range of 2**24.
            residue_matrix: np.array = np.full((len(ordered_keys), max_atoms, 4), np.nan, dtype = np.float32)
            res_contigs = np.empty(len(ordered_keys), dtype='|S3')

            if chain_type_map[chain_number] == 'Protein':
                ordered_b_factors[chain_number] = np.full((len(ordered_keys), max_atoms), np.nan, dtype=np.float32)

                for res_index, key in enumerate(ordered_keys):
                    res_name, atom_quads = coordinate_map[chain_number][0].get_item(key)
                    res_contigs[res_index] = res_name
                    for index, atom_quad in enumerate(atom_quads):
                        try:
                            residue_matrix[res_index, index] = atom_quad
                        except IndexError as err:
                            raise IndexError(f'{err=} {chain_number=} {res_name=} {res_index=} {input_page.split('\n')[:100]=}')
                    ordered_b_factors[chain_number][res_index][:len(b_factors[chain_number][key])] = np.array(b_factors[chain_number][key], dtype=np.float32)

            coordinate_map[chain_number][0] = res_contigs, residue_matrix

            if modres_map[chain_number] is not None:
                modres_map[chain_number] = reindex_by_contig(modres_map[chain_number], res_contig_map[chain_number])

            if ssbond_map[chain_number] is not None:
                ssbond_map[chain_number] = reindex_by_contig(ssbond_map[chain_number], res_contig_map[chain_number])

            if link_map[chain_number] is not None:
                link_map[chain_number] = reindex_by_contig(link_map[chain_number], res_contig_map[chain_number])

            if cis_conformation_map[chain_number] is not None:
                cis_conformation_map[chain_number] = reindex_by_contig(cis_conformation_map[chain_number], res_contig_map[chain_number])

            if cis_follower_map[chain_number] is not None:
                cis_follower_map[chain_number] = reindex_by_contig(cis_follower_map[chain_number], res_contig_map[chain_number])
        else:
            coordinate_map[chain_number][0] = [[],[]]

        ordered_keys = coordinate_map[chain_number][1].get_ordered_keys()
        lens = []
        for key in ordered_keys:
            lens.append(len(coordinate_map[chain_number][1].get_item(key)[1]))
        if len(lens) > 0:
            max_atoms = max(lens)

            residue_matrix: np.array = np.full((len(ordered_keys), max_atoms, 4), np.nan, dtype = np.float32)
            res_contigs = np.empty(len(ordered_keys), dtype='|S3')

            for res_index, key in enumerate(ordered_keys):
                res_name, atom_quads = coordinate_map[chain_number][1].get_item(key)
                res_contigs[res_index] = res_name
                for index, atom_quad in enumerate(atom_quads):
                    residue_matrix[res_index, index] = atom_quad

            coordinate_map[chain_number][1] = res_contigs, residue_matrix
        else:
            coordinate_map[chain_number][1] = [], []

    # --- into the returned structure ------------------------------------------
    # Everything above is already indexed by chain number, so this only moves the
    # columns onto the container and records which chains were present.
    parsed = Parsed_structure()
    parsed.chain_numbers = np.array(chain_order, dtype=np.int64)

    for chain_number in chain_order:
        entry = coordinate_map[chain_number]
        parsed.residue_names[chain_number], parsed.residue_atoms[chain_number] = entry[0]
        parsed.hetero_names[chain_number], parsed.hetero_atoms[chain_number] = entry[1]

        if box_map[chain_number] is not None:
            parsed.box[chain_number] = box_map[chain_number]
        if chain_type_map[chain_number] is not None:
            parsed.chain_type[chain_number] = _PS_CHAIN_TYPE_CODES[chain_type_map[chain_number]]
        parsed.b_factors[chain_number] = ordered_b_factors[chain_number]
        parsed.res_contig[chain_number] = res_contig_map[chain_number]
        parsed.modres[chain_number] = modres_map[chain_number]
        parsed.ssbond[chain_number] = ssbond_map[chain_number]
        parsed.link[chain_number] = link_map[chain_number]
        parsed.cis_conformation[chain_number] = cis_conformation_map[chain_number]
        parsed.cis_follower[chain_number] = cis_follower_map[chain_number]

    parsed.ligands = ligands
    parsed.metals = metals
    parsed.ions = ions

    return parsed

def get_atomic_coverage(parsed: "Parsed_structure", chain_number: int) -> float:
    expected_number_of_atoms = 0
    resolved_number_of_atoms = 0
    for res_nr, res_name in enumerate(parsed.residue_names[chain_number]):
        res_name: str
        atoms = parsed.residue_atoms[chain_number][res_nr]
        try:
            one_letter = BIN_THREE_TO_ONE[res_name]
        except KeyError:
            one_letter = b'X'

        if one_letter == b'X':
            expected_number_of_atoms += 1
            continue

        if one_letter.decode('ascii') not in CORRECT_COUNT:
            expected_number_of_atoms += 1
            continue

        expected_number_of_atoms += CORRECT_COUNT[one_letter.decode('ascii')]
        resolved_number_of_atoms += len(atoms)
    if expected_number_of_atoms == 0:
        return 0
    return (resolved_number_of_atoms / expected_number_of_atoms)

@njit
def exact_top20_search(
        target_res_id: np.int32,
        top20_res: np.ndarray[np.int32],
        top20_dists: np.ndarray[np.float32],
        target_coords: np.ndarray,
        inter_coords: np.ndarray,
        distance_threshold: np.float32
        ):
    
    target_atom_quads: np.ndarray = target_coords[target_res_id]

    inside_sphere_r: list[int] = []
    inside_sphere_d: list[float] = []

    sub_ds: list[float] = []
    ress: list[int] = []
    target_atoms: list[int] = []
    chain_atoms: list[int] = []

    for index in range(len(top20_res)):
        res: int = top20_res[index]
        d: float = top20_dists[index]
        inside_ress: list[int] = []
        inside_dists: list[float] = []
        for atom_quad in inter_coords[res]:
            coord1 = atom_quad[1:4]
            if np.isnan(coord1[0]):
                continue
            for target_atom_quad in target_atom_quads:
                coord2 = target_atom_quad[1:4]
                if np.isnan(coord2[0]):
                    continue
                d = distance(coord1, coord2)
                if d < 1.2:
                    continue
                if d < distance_threshold:
                    inside_ress.append(res)
                    inside_dists.append(d)

                sub_ds.append(d)
                ress.append(res)
                target_atoms.append(target_atom_quad[0])
                chain_atoms.append(atom_quad[0])

        if len(inside_dists) > 0:
            min_index: int = np.argmin(np.array(inside_dists))
            min_res: int = inside_ress[min_index]
            min_d: float = inside_dists[min_index]
            inside_sphere_r.append(min_res)
            inside_sphere_d.append(min_d)

    if len(sub_ds) > 0:
        sub_ds: np.ndarray = np.array(sub_ds)
        min_index: int = np.argmin(sub_ds)
        min_sub_d: float = sub_ds[min_index]
        min_res: int = ress[min_index]
        min_atom_sub: int = target_atoms[min_index]
        min_atom_chain: int = chain_atoms[min_index]
    else:
        min_sub_d: float = np.nan
        min_res: int = -1
        min_atom_sub: int = -1
        min_atom_chain: int = -1

    inside_sphere_r: np.ndarray[np.int32] = np.array(inside_sphere_r, dtype=np.int32)
    inside_sphere_d: np.ndarray[np.float32] = np.array(inside_sphere_d, dtype = np.float32)
    return min_sub_d, min_res, min_atom_sub, min_atom_chain, inside_sphere_r, inside_sphere_d

def is_overlapping(x1: float, x2: float, y1: float, y2: float) -> bool:
    return max(x1,y1) <= min(x2,y2)

def box_check(
        box_1: tuple[int, int, int, int, int, int],
        box_2: tuple[int, int, int, int, int, int],
        distance_threshold: float = 5.0) -> bool:

    [min_x_1, max_x_1, min_y_1, max_y_1, min_z_1, max_z_1] = box_1
    [min_x_2, max_x_2, min_y_2, max_y_2, min_z_2, max_z_2] = box_2

    touching: bool = False
    if is_overlapping(min_x_1 - distance_threshold, max_x_1 + distance_threshold, min_x_2, max_x_2):
        touching = True
    if is_overlapping(min_y_1 - distance_threshold, max_y_1 + distance_threshold, min_y_2, max_y_2):
        touching = True
    if is_overlapping(min_z_1 - distance_threshold, max_z_1 + distance_threshold, min_z_2, max_z_2):
        touching = True

    return touching

@njit
def distance_pre_check(coord_1: np.ndarray, coord_2: np.ndarray, distance: np.float32) -> bool:
    if abs(coord_1[0] - coord_2[0]) > distance:
        return True
    if abs(coord_1[1] - coord_2[1]) > distance:
        return True
    if abs(coord_1[2] - coord_2[2]) > distance:
        return True    
    return False

@njit
def internal_build_fuzzy_dm_loop(
    residue_matrix_chain_1: np.ndarray,
    residue_matrix_chain_2: np.ndarray,
    chain_intern: bool,
    distance_threshold: np.float32,
    atom_list_1: np.ndarray,
    atom_list_2: np.ndarray
    ):
    fuzzy_dm_1 = np.full((len(residue_matrix_chain_1), len(residue_matrix_chain_2)), np.nan, dtype = np.float32)
    fuzzy_dm_2 = np.full((len(residue_matrix_chain_2), len(residue_matrix_chain_1)), np.nan, dtype = np.float32)

    for res_index in range(len(residue_matrix_chain_1)):
        test_coord: np.ndarray = residue_matrix_chain_1[res_index, 0][1:4]
        
        for res_index_2 in range(len(residue_matrix_chain_2)):
            if chain_intern and res_index == res_index_2:
                continue
            test_coord_2: np.ndarray = residue_matrix_chain_2[res_index_2, 0][1:4]

            if distance_pre_check(test_coord, test_coord_2, distance_threshold):
                continue

            d = distance(test_coord, test_coord_2)
            if d > distance_threshold:
                continue
            
            d = getMinDist(atom_list_1[res_index], atom_list_2[res_index_2])

            fuzzy_dm_1[res_index, res_index_2] = d
            if chain_intern:
                fuzzy_dm_1[res_index_2, res_index] = d
            else:
                fuzzy_dm_2[res_index_2, res_index] = d

    return fuzzy_dm_1, fuzzy_dm_2

# Key of the fuzzy distance matrix store: the two chain numbers.
_FUZZY_KEY = numba_types.UniTuple(numba_types.int64, 2)


@njit(cache=True)
def _fuzzy_box_check(box_1, box_2, distance_threshold):
    """box_check, in the kernel. Same three-axis test, same or-semantics."""
    touching = False
    if max(box_1[0] - distance_threshold, box_2[0]) <= min(box_1[1] + distance_threshold, box_2[1]):
        touching = True
    if max(box_1[2] - distance_threshold, box_2[2]) <= min(box_1[3] + distance_threshold, box_2[3]):
        touching = True
    if max(box_1[4] - distance_threshold, box_2[4]) <= min(box_1[5] + distance_threshold, box_2[5]):
        touching = True
    return touching


@njit(cache=True)
def _fuzzy_boxes_near(box_1, box_2, margin):
    """Whether the two chain boxes, expanded by margin, overlap on all three axes.

    With margin = the fuzzy distance threshold, a pair that fails this has an all-NaN fuzzy
    matrix: internal_build_fuzzy_dm_loop fills an entry only for residues whose first atoms are
    within the threshold on every axis (distance_pre_check), and a box spans every atom of its
    chain. An all-NaN row and no row read the same (_top20 skips NaN), so skipping such a pair
    changes no feature. _fuzzy_box_check alone, with its or-semantics, let two chains through
    when they overlapped on any one axis - in an assembly of hundreds of chains nearly every
    pair, at a dense residue x residue matrix each: 189 GiB for 7Y7A-1.
    """
    for axis in range(3):
        if max(box_1[2 * axis] - margin, box_2[2 * axis]) > min(box_1[2 * axis + 1] + margin, box_2[2 * axis + 1]):
            return False
    return True


@njit(cache=True)
def _calc_fuzzy_dm(chain_numbers, residue_atoms, box, chain_type, protein_code, analysed,
                   distance_threshold, box_threshold, fuzzy_dm):
    """The chain pairs of a complex that can be near each other, into a (chain, chain) keyed store.

    The pair walk is what used to sit in python around
    internal_build_fuzzy_dm_loop, reading three chain-keyed dicts per pair. The
    chains are columns now, so the whole thing runs here; the dict of dicts becomes
    one store keyed by the two chain numbers.

    A pair is built when it passes both box tests: _fuzzy_box_check keeps deciding which pairs
    take part, exactly as before, and _fuzzy_boxes_near drops those of them whose matrix could
    only be NaN - so every matrix that matters is the one it always was. Only what
    build_chain_columns reads is kept: the rows (target, other) of the analysed chains
    (analysed[chain] == 1). A pair of two chains that are not analysed - symmetry copies, say -
    is not built at all.
    """
    n_chains = chain_numbers.shape[0]
    for index_1 in range(n_chains):
        chain = chain_numbers[index_1]
        atom_list_1 = residue_atoms[chain]
        if atom_list_1.shape[0] == 0:
            continue

        # `processed_chains` in the python version: a pair is only built once, from
        # the first chain of the two that the outer loop reaches.
        for index_2 in range(index_1, n_chains):
            chain_2 = chain_numbers[index_2]
            if analysed[chain] == 0 and analysed[chain_2] == 0:
                continue
            if not (chain_type[chain] == protein_code or chain_type[chain_2] == protein_code):
                continue
            if not _fuzzy_box_check(box[chain], box[chain_2], box_threshold):
                continue
            if not _fuzzy_boxes_near(box[chain], box[chain_2], distance_threshold):
                continue

            atom_list_2 = residue_atoms[chain_2]
            if atom_list_2.shape[0] == 0:
                continue

            chain_intern = chain == chain_2
            fuzzy_dm_1, fuzzy_dm_2 = internal_build_fuzzy_dm_loop(
                atom_list_1, atom_list_2, chain_intern, distance_threshold,
                atom_list_1, atom_list_2)

            if analysed[chain] == 1:
                fuzzy_dm[(chain, chain_2)] = fuzzy_dm_1
            if not chain_intern and analysed[chain_2] == 1:
                fuzzy_dm[(chain_2, chain)] = fuzzy_dm_2


def calcFuzzyDM(
        parsed: "Parsed_structure",
        config: Config,
        distance_threshold: float):
    """Residue-level distance matrices of the analysed chains against every chain near them.

    Returns a numba typed dict keyed by (chain number, chain number), with the analysed chain
    first; use fuzzy_row(store, a, b) to read one out. A pair whose boxes are further apart than
    distance_threshold on any axis has no entry, which reads like the all-NaN matrix it would
    have been (_fuzzy_boxes_near).
    """
    residue_atoms = NumbaList()
    for number in range(parsed.n_chains):
        atoms = parsed.residue_atoms[number]
        if atoms is None or len(atoms) == 0:
            residue_atoms.append(_EMPTY_ATOMS)
        else:
            residue_atoms.append(np.ascontiguousarray(atoms, dtype=np.float32))

    analysed = np.zeros(parsed.n_chains, dtype=np.uint8)
    analysed[parsed.analysed_chain_numbers()] = 1

    fuzzy_dm = NumbaDict.empty(_FUZZY_KEY, numba_types.float32[:, ::1])
    _calc_fuzzy_dm(parsed.chain_numbers, residue_atoms, parsed.box, parsed.chain_type,
                   np.int8(_PS_PROTEIN), analysed, np.float32(distance_threshold),
                   np.float32(config.short_distance_threshold), fuzzy_dm)
    return fuzzy_dm


def fuzzy_row(fuzzy_dm, chain_number: int, other_chain_number: int):
    """The (chain, other) matrix, or None when the pair was never built."""
    key = (chain_number, other_chain_number)
    if key in fuzzy_dm:
        return fuzzy_dm[key]
    return None

@njit
def calc_min_dist_between_atomic_coordinates_w(
    atomic_coordinates_res_1: np.ndarray,
    atomic_coordinates_res_2: np.ndarray
    ) -> tuple[float, int, int]:

    min_d: float = float('inf')
    for p1, coord_1 in enumerate(atomic_coordinates_res_1):
        if np.isnan(coord_1[0]):
            continue
        for p2, coord_2 in enumerate(atomic_coordinates_res_2):
            if np.isnan(coord_2[0]):
                continue
            d: float = distance(coord_1, coord_2)
            if d < min_d:
                min_d = d
                min_atom_p_1: int = p1
                min_atom_p_2: int = p2

    return min_d, min_atom_p_1, min_atom_p_2

@njit
def calc_min_dist_between_atomic_coordinates(
    atomic_coordinates_res_1: np.ndarray,
    atomic_coordinates_res_2: np.ndarray
    ) -> float:

    min_d: float = float('inf')
    for coord_1 in atomic_coordinates_res_1:
        if np.isnan(coord_1[0]):
            continue
        for coord_2 in atomic_coordinates_res_2:
            if np.isnan(coord_2[0]):
                continue
            d: float = distance(coord_1, coord_2)
            if d < min_d:
                min_d = d

    return min_d

@njit
def getMinDist(
        atom_list_res_1: np.ndarray,
        atom_list_res_2: np.ndarray,
        ) -> float:
    
    atomic_coordinates_res_1: np.ndarray = atom_list_res_1[...,1:4]
    atomic_coordinates_res_2: np.ndarray = atom_list_res_2[...,1:4]

    min_d = calc_min_dist_between_atomic_coordinates(atomic_coordinates_res_1, atomic_coordinates_res_2)
    return min_d

@njit
def getMinDist_w_atom_names(
        atom_list_res_1: np.ndarray,
        atom_list_res_2: np.ndarray,
        
        ) -> tuple[float, int, int]:
    
    atom_nrs: np.ndarray = atom_list_res_1[...,0]
    atomic_coordinates_res_1: np.ndarray = atom_list_res_1[...,1:4]

    atom_nrs_2: np.ndarray = atom_list_res_2[...,0]
    atomic_coordinates_res_2: np.ndarray = atom_list_res_2[...,1:4]

    min_d, min_atom_p_1, min_atom_p_2 = calc_min_dist_between_atomic_coordinates_w(atomic_coordinates_res_1, atomic_coordinates_res_2)

    min_atom: int = int(atom_nrs[min_atom_p_1])
    min_atom2: int = int(atom_nrs_2[min_atom_p_2])

    return min_d, min_atom, min_atom2

def calculate_interfaces(
        IAmap: list[tuple[str, int, str, int, str, str , float]],
        parsed: "Parsed_structure"
        ) -> dict[str, list[tuple[str, np.ndarray[float]]]]:

    # IAmap comes out of the RIN files keyed by chain id, and the result goes on to
    # proteins.complexes keyed the same way, so the chain ids stay. Only the type
    # test moves onto the parsed columns: the two conditions the dict served were
    # "has a type at all" and "is a Protein", which are one set membership each.
    protein_chains = {parsed.chain_id(number) for number in parsed.protein_chain_numbers()}

    filtered_list = [(x[0], x[1], x[2], x[3], x[6]) for x in IAmap
                     if x[4] == 'combi' and x[5] == 'all'
                     and x[0] in protein_chains and x[2] in protein_chains]

    filtered_list = [x for x in filtered_list if x[0] != x[2]]

    interfaces: dict[str, dict[str, tuple[int, int, float]]] = {}

    for chain, res, chain_b, res_b, score in filtered_list:
        if chain not in interfaces:
            interfaces[chain] = {}
        if chain_b not in interfaces[chain]:
            interfaces[chain][chain_b] = []
        
        interfaces[chain][chain_b].append((res, res_b, score))

    ret_interfaces: dict[str, list[tuple[str, np.ndarray[np.int64], np.ndarray[np.float32]]]] = {}
    for chain in interfaces:
        ret_interfaces[chain] = []
        for chain_b in interfaces[chain]:
            triple_list = interfaces[chain][chain_b]

            rows = np.array([x[0] for x in triple_list], dtype=np.int32)
            cols = np.array([x[1] for x in triple_list], dtype=np.int32)
            # Interaction scores, so float32 is ample. These are both stored and
            # held concatenated in the ray object store during aggregation.
            vals = np.array([x[2] for x in triple_list], dtype=np.float32)

            # 1. Encode coordinates into a single 64-bit integer
            # We shift the row index by 32 bits to make space for the column index
            combined_keys = (rows.astype(np.int64) << 32) | cols.astype(np.int64)

            # 2. Sort everything by these keys once (before putting in Ray)
            sort_idx = np.argsort(combined_keys)
            sorted_keys = combined_keys[sort_idx]
            sorted_vals = vals[sort_idx]

            ret_interfaces[chain].append((chain_b, sorted_keys, sorted_vals))

    return ret_interfaces

@ray.remote(max_calls=1)
def annotate_wrapper(conf_dump, chunk: list[str]):
    config: Config = conf_dump
    reset_logger_for_remotes(config)
    return annotate(config, chunk, locked = True)

def annotate(config: Config, chunk: list[str], locked = False):

    total_times = []
    t0 = time.time()

    structural_analysis_list: list[tuple[str, dict[str, list[np.ndarray[float]]]]] = []
    interface_map: dict[str, dict[str, dict[str, interface_package.Interface]]] = {}
    # {structure_id: {chain: position_interactions.ChainGraph}}
    graph_map: dict[str, dict] = {}

    struct_bins = [[] for _ in range(20)]
    for structure_id in chunk:
        bin_nr = struct_id_to_bin_nr(structure_id)
        struct_bins[bin_nr].append(structure_id)

    structure_ids: dict[str, dict[str, int]] = {}

    cols = ['PDB', 'Structure_Id', 'Chain', 'Complex', 'Resolution']

    compl_id_pdb_id_dict = {}
    for db_nr, binned_structure_ids in enumerate(struct_bins):
        if len(binned_structure_ids) > 0:
            results = retrieve_structure_info_from_struct_ids(config, binned_structure_ids, db_nr, cols = cols)
            for row in results:
                struct_id, struct_db_id, chain, compl_db_id, resolution = row

                if resolution is None: #Emulate a resolution of 2.0A for AF structure and other models
                    resolution = 2.0

                if resolution > config.option_res_thresh:
                    continue

                if struct_id not in structure_ids:
                    structure_ids[struct_id] = {}
                    compl_id_pdb_id_dict[struct_id] = compl_db_id
                internal_struct_db_id = 100*struct_db_id + db_nr
                structure_ids[struct_id][chain] = internal_struct_db_id

    t0 = add_to_times(total_times, t0, label='retrieve structure info')

    comp_times = []

    total_loop_times = []
    for structure_id in chunk:
        if structure_id not in structure_ids:
            continue

        loop_times = []
        tl = time.time()
        tl0 = time.time()

        interfaces: dict[str, dict[str, interface_package.Interface]]
        structural_analysis_dict: dict[str, list[np.ndarray[float]]]
        try:
            (structural_analysis_dict, interaction_graphs, metal_profiles, ion_profiles, chain_chain_profiles,
             interfaces, times) = structuralAnalysis(structure_id, config)
        except Exception:
            # One structure that cannot be analysed (a broken file, a RIN that cannot be
            # computed) costs its own annotations, not the whole run: it gets no residue data,
            # which the aggregation treats like any structure without a residue store.
            import traceback
            config.errorlog.add_warning(
                f'Structural analysis of {structure_id} failed, the structure is skipped:\n{traceback.format_exc()}')
            continue

        interface_map[structure_id] = interfaces
        graph_map[structure_id] = interaction_graphs

        loop_times.append(times)
        tl = add_to_times(loop_times, tl, 'structuralAnalysis')

        # The four profile dicts used to be packed here and written to Complex.Profiles.
        # Nothing ever selected that column, so the pack and the UPDATE it fed are both
        # gone. The column is left in the schema so existing databases are unaffected.

        structural_analysis_list.append((structure_id, structural_analysis_dict))

        tl = add_to_times(loop_times, tl , 'process structural analysis results')
    
        total_loop_times = aggregate_times(total_loop_times, loop_times)

        tl1 = time.time()

        comp_times.append((structure_id,tl1-tl0))

        if config.verbosity >= 6:
            config.logger.info(f'Time for analyzing {structure_id} {tl1-tl0}')

    total_times.append(total_loop_times)

    t0 = add_to_times(total_times, t0, label='chain analysis loop')

    remote_insertResidues(structural_analysis_list, structure_ids, interface_map, config, locked=locked,
                          interaction_graphs=graph_map)

    t0 = add_to_times(total_times, t0, label='insertResidues')

    if len(comp_times) > 0:
        max_comp_time = sorted(comp_times, key=lambda x:x[1], reverse=True)[0]
    else:
        max_comp_time = (None, 0)

    return total_times, max_comp_time

def _degree_column(profile_matrix: np.ndarray, degree_index: int) -> np.ndarray:
    # Same semantics as Interaction_type.getDegree over a whole chain at once:
    # set_data_from_list truncates the degree with int(), and a missing (NaN) slot counts as 0.
    column = profile_matrix[:, degree_index]
    return np.where(np.isnan(column), 0.0, np.trunc(column))


def build_chain_profile_lookups(
        profiles: dict[str, tuple[np.ndarray, np.ndarray]]
        ) -> dict[str, tuple[np.ndarray, np.ndarray, np.ndarray]]:
    # Everything the sphere loops in analysis_chain need from a neighbouring residue's
    # interaction profile is a per-residue constant, derived once per complex so the inner
    # loops are array reads. profiles: chain -> (encoded profile matrix, valid rows), see
    # rin.profiles_from_document. A residue is in contact with another protein (or a homomer
    # chain) when its side chain has a contact with one.
    ppi_index = profile_degree_index('sc', CONTACT_FAMILY, 'Protein')
    hom_index = profile_degree_index('sc', CONTACT_FAMILY, 'Homomer')

    lookups: dict[str, tuple[np.ndarray, np.ndarray, np.ndarray, np.ndarray]] = {}

    for chain, (profile_matrix, valid) in profiles.items():
        has_ppi = _degree_column(profile_matrix, ppi_index) > 0
        has_hom = _degree_column(profile_matrix, hom_index) > 0

        interface_scores = total_interface_scores_from_matrix(profile_matrix, valid)

        # `valid` is carried out as well: the sphere loops test
        # `chain_profiles[res] is not None`, which is exactly this mask, and a kernel
        # cannot look at a list of objects.
        lookups[chain] = (has_ppi & valid, has_hom & valid, interface_scores, valid,
                          profile_matrix)

    return lookups



# --- the per-chain distance loop ---------------------------------------------
#
# Layout of the kernel's two result buffers. Distances are NaN where the python
# version left a None, and the degrees are -1 there.

_R_LIG_DIST = 0
_R_METAL_DIST = 1
_R_ION_DIST = 2
_R_CHAIN_DIST = 3
_R_RNA_DIST = 4
_R_DNA_DIST = 5
_R_INTER_MEDIAN_KD = 6
_R_INTER_DW_KD = 7
_R_INTER_MEDIAN_RSA = 8
_R_INTER_DW_RSA = 9
_R_INTER_INTERACTIONS_MEDIAN = 10
_R_INTER_INTERACTIONS_DW = 11
_R_INTER_WEIGHTS = 12
_R_INTRA_MEDIAN_KD = 13
_R_INTRA_DW_KD = 14
_R_INTRA_MEDIAN_RSA = 15
_R_INTRA_DW_RSA = 16
_R_INTRA_WEIGHTS = 17
_R_INTRA_INTERACTIONS_MEDIAN = 18
_R_INTRA_INTERACTIONS_DW = 19
_R_INTRA_INTERACTIONS_WEIGHTS = 20
_R_LEN = 21

_I_INTER_PPI = 0
_I_INTER_HOM = 1
_I_INTRA_PPI = 2
_I_INTRA_HOM = 3
_I_BROKEN_CHAIN = 4
_I_LEN = 5

_CHAIN_LOOP_OK = 0
_CHAIN_LOOP_NO_INTER_PROFILES = 1
_CHAIN_LOOP_NO_INTRA_PROFILES = 2


@njit(cache=True)
def _sum_float32(values):
    """sum() over a list of np.float32, which is a naive left-to-right float32 add.

    CPython's compensated summation only kicks in for exact python floats, and a
    float32 is not one, so the fallback `0 + x + y + ...` is what ran - in float32,
    because a python int and a python float are both weak next to it.
    """
    total = np.float32(0.0)
    for index in range(len(values)):
        total += values[index]
    return total


@njit(cache=True)
def _sum_float64(values):
    """Same, for the float64 lists: interface scores are float64, so score / dist is."""
    total = np.float64(0.0)
    for index in range(len(values)):
        total += values[index]
    return total


@njit(cache=True)
def _median(values):
    """base_utils.median over a numeric sequence, same halves and same rounding."""
    n = len(values)
    if n == 0:
        return np.nan
    ordered = np.sort(np.array(values))
    if n == 1:
        return ordered[0]
    if n % 2 == 0:
        return (ordered[(n // 2) - 1] + ordered[n // 2]) / 2.0
    return ordered[(n - 1) // 2]


@njit(cache=True)
def _top20(n_of_res, chain_intern, target_res_id, dist_matrix, top):
    """get_top20 in the kernel; the caller used to run this loop in python."""
    unsorted_res = []
    unsorted_dists = []
    for res in range(n_of_res):
        if chain_intern and res == target_res_id:
            continue
        d = dist_matrix[target_res_id, res]
        if np.isnan(d):
            continue
        unsorted_res.append(res)
        unsorted_dists.append(d)

    res_array = np.array(unsorted_res, dtype=np.int32)
    dist_array = np.array(unsorted_dists, dtype=np.float32)
    order = np.argsort(dist_array)
    return res_array[order][:top], dist_array[order][:top]


@njit(cache=True)
def _min_sub_dist(target_atoms, chain_atoms, fuzzy_row, has_fuzzy, target_res_id,
                  chain_intern, distance_threshold):
    """getMinSubDist, with its get_top20 and exact_top20_search folded in."""
    if has_fuzzy == 0:
        empty_r = np.empty(0, dtype=np.int32)
        empty_d = np.empty(0, dtype=np.float32)
        return np.nan, -1, -1, -1, empty_r, empty_d

    top20_res, top20_dists = _top20(len(chain_atoms), chain_intern, target_res_id,
                                    fuzzy_row, 20)
    if len(top20_res) == 0:
        empty_r = np.empty(0, dtype=np.int32)
        empty_d = np.empty(0, dtype=np.float32)
        return np.nan, -1, -1, -1, empty_r, empty_d

    return exact_top20_search(target_res_id, top20_res, top20_dists,
                              target_atoms, chain_atoms, distance_threshold)


# Slack on the sphere bound, far above the float32 error of the atom distances, so a pruned
# hetero residue can never be one the exact distance would have kept.
_SPHERE_MARGIN = 1e-3


@njit(cache=True)
def _bounding_sphere(atom_rows):
    """(x, y, z, radius) around the atom rows (atom number, x, y, z) that have coordinates:
    the centre is their mean, the radius the largest distance to it. All NaN without atoms."""
    sphere = np.full(4, np.nan, dtype=np.float64)
    n = 0
    cx = 0.0
    cy = 0.0
    cz = 0.0
    for index in range(atom_rows.shape[0]):
        x = atom_rows[index, 1]
        if np.isnan(x):
            continue
        cx += x
        cy += atom_rows[index, 2]
        cz += atom_rows[index, 3]
        n += 1
    if n == 0:
        return sphere
    cx /= n
    cy /= n
    cz /= n
    radius = 0.0
    for index in range(atom_rows.shape[0]):
        x = atom_rows[index, 1]
        if np.isnan(x):
            continue
        dx = x - cx
        dy = atom_rows[index, 2] - cy
        dz = atom_rows[index, 3] - cz
        d = math.sqrt(dx * dx + dy * dy + dz * dz)
        if d > radius:
            radius = d
    sphere[0] = cx
    sphere[1] = cy
    sphere[2] = cz
    sphere[3] = radius
    return sphere


@njit(cache=True)
def _spheres_apart(a, b, limit):
    """Whether every atom in sphere a is further than limit from every atom in sphere b.
    A sphere without atoms (NaN) never is, so its distances are still computed."""
    dx = a[0] - b[0]
    dy = a[1] - b[1]
    dz = a[2] - b[2]
    return math.sqrt(dx * dx + dy * dy + dz * dz) - a[3] - b[3] > limit + _SPHERE_MARGIN


@njit(cache=True)
def _chain_distance_loop(
        target_res_id, target_atoms, target_number,
        chain_order, branch, is_protein, has_dssp, has_profiles, has_fuzzy, type_code,
        atoms, fuzzy, kd, rsa, rsa_present, ppi, hom, interface_scores, profile_valid,
        het_atoms, het_kind, het_spheres, het_chain_sphere,
        milieu_threshold, intra_milieu_threshold, ligand_sphere,
        result, result_int):
    """Every chain of the complex, for one target residue.

    Replaces the python loop that walked the chain records: the two sphere passes,
    the neighbour accumulations and the hetero-residue distances. The ligand and
    chain distances are reduced to their per-category minima here rather than
    collected into dicts, because that is all get_shortest_distances did with them.

    The accumulation widths follow the python ones exactly: a distance comes out of
    exact_top20_search as float32, so `kd / dist` and the running weight totals are
    float32 sums, while `interface_score / dist` is float64 because the score is.
    """
    for index in range(result.shape[0]):
        result[index] = np.nan
    for index in range(result_int.shape[0]):
        result_int[index] = -1

    inter_kds = [np.float64(x) for x in range(0)]
    inter_dw_kds = [np.float32(x) for x in range(0)]
    inter_rsas = [np.float64(x) for x in range(0)]
    inter_dw_rsas = [np.float32(x) for x in range(0)]
    inter_interactions = [np.float64(x) for x in range(0)]
    inter_interactions_dw = [np.float64(x) for x in range(0)]
    inter_weights = np.float32(0.0)
    inter_ppi_degree = -1
    inter_hom_degree = -1

    min_ligand = np.nan
    min_metal = np.nan
    min_ion = np.nan
    min_chain = np.nan
    min_rna = np.nan
    min_dna = np.nan

    # The target residue's bounding sphere, computed at the first chain with hetero residues.
    residue_sphere = np.full(4, np.nan, dtype=np.float64)
    residue_sphere_known = False

    for order_index in range(chain_order.shape[0]):
        chain = chain_order[order_index]
        chain_branch = branch[chain]
        chain_atoms = atoms[chain]

        if chain_branch == 1:
            min_chain_dist, _min_res, _atom_sub, _atom_chain, sphere_r, sphere_d = _min_sub_dist(
                target_atoms, chain_atoms, fuzzy[chain], has_fuzzy[chain],
                target_res_id, False, milieu_threshold)

            # get_shortest_distances bucketed these by the chain's type, counting a
            # chain it had no type for as Protein.
            if not np.isnan(min_chain_dist):
                chain_type = type_code[chain]
                if chain_type == _CHAIN_TYPE_PROTEIN:
                    if np.isnan(min_chain) or min_chain_dist < min_chain:
                        min_chain = min_chain_dist
                elif chain_type == _CHAIN_TYPE_RNA:
                    if np.isnan(min_rna) or min_chain_dist < min_rna:
                        min_rna = min_chain_dist
                elif chain_type == _CHAIN_TYPE_DNA:
                    if np.isnan(min_dna) or min_chain_dist < min_dna:
                        min_dna = min_chain_dist

            if is_protein[chain] == 1 and has_dssp[chain] == 1 and len(sphere_r) > 0:
                chain_kd = kd[chain]
                chain_rsa = rsa[chain]
                chain_rsa_present = rsa_present[chain]
                chain_valid = profile_valid[chain]
                chain_ppi = ppi[chain]
                chain_hom = hom[chain]
                chain_scores = interface_scores[chain]
                for sphere_index in range(len(sphere_r)):
                    neighbour = sphere_r[sphere_index]
                    dist = sphere_d[sphere_index]
                    inter_weights += np.float32(1.0) / dist

                    inter_kds.append(chain_kd[neighbour])
                    inter_dw_kds.append(np.float32(chain_kd[neighbour]) / dist)
                    if chain_rsa_present[neighbour] == 1:
                        inter_rsas.append(chain_rsa[neighbour])
                        inter_dw_rsas.append(np.float32(chain_rsa[neighbour]) / dist)

                    if has_profiles[chain] == 0:
                        result_int[_I_BROKEN_CHAIN] = chain
                        return _CHAIN_LOOP_NO_INTER_PROFILES

                    if chain_valid[neighbour] == 1:
                        score = chain_scores[neighbour]
                        inter_interactions.append(score)
                        inter_interactions_dw.append(score / np.float64(dist))

                        if chain_ppi[neighbour] == 1:
                            if inter_ppi_degree == -1:
                                inter_ppi_degree = 1
                            else:
                                inter_ppi_degree += 1
                        if chain_hom[neighbour] == 1:
                            if inter_hom_degree == -1:
                                inter_hom_degree = 1
                            else:
                                inter_hom_degree += 1

        elif chain_branch == 2:
            if is_protein[chain] == 1:
                if has_dssp[chain] == 0:
                    continue

                _min_d, _min_res, _atom_sub, _atom_chain, sphere_r, sphere_d = _min_sub_dist(
                    target_atoms, chain_atoms, fuzzy[chain], has_fuzzy[chain],
                    target_res_id, True, milieu_threshold)

                intra_kds = [np.float64(x) for x in range(0)]
                intra_dw_kds = [np.float32(x) for x in range(0)]
                intra_rsas = [np.float64(x) for x in range(0)]
                intra_dw_rsas = [np.float32(x) for x in range(0)]
                intra_ppi_degree = -1
                intra_hom_degree = -1
                intra_weights = np.float32(0.0)

                chain_kd = kd[chain]
                chain_rsa = rsa[chain]
                chain_rsa_present = rsa_present[chain]
                chain_valid = profile_valid[chain]
                chain_ppi = ppi[chain]
                chain_hom = hom[chain]
                chain_scores = interface_scores[chain]

                for sphere_index in range(len(sphere_r)):
                    neighbour = sphere_r[sphere_index]
                    dist = sphere_d[sphere_index]
                    intra_weights += np.float32(1.0) / dist

                    intra_kds.append(chain_kd[neighbour])
                    intra_dw_kds.append(np.float32(chain_kd[neighbour]) / dist)
                    if chain_rsa_present[neighbour] == 1:
                        intra_rsas.append(chain_rsa[neighbour])
                        intra_dw_rsas.append(np.float32(chain_rsa[neighbour]) / dist)

                    # An absent profile chain used to surface as a TypeError rather
                    # than the KeyError the old handler caught, so it is simply a
                    # missing profile here.
                    if has_profiles[chain] == 1 and chain_valid[neighbour] == 1:
                        if chain_ppi[neighbour] == 1:
                            if intra_ppi_degree == -1:
                                intra_ppi_degree = 1
                            else:
                                intra_ppi_degree += 1
                        if chain_hom[neighbour] == 1:
                            if intra_hom_degree == -1:
                                intra_hom_degree = 1
                            else:
                                intra_hom_degree += 1

                result_int[_I_INTRA_PPI] = intra_ppi_degree
                result_int[_I_INTRA_HOM] = intra_hom_degree

                if intra_weights > 0:
                    result[_R_INTRA_MEDIAN_KD] = _median(intra_kds)
                    result[_R_INTRA_DW_KD] = _sum_float32(intra_dw_kds) / intra_weights
                    result[_R_INTRA_MEDIAN_RSA] = _median(intra_rsas)
                    result[_R_INTRA_DW_RSA] = _sum_float32(intra_dw_rsas) / intra_weights
                    result[_R_INTRA_WEIGHTS] = intra_weights

                _min_d, _min_res, _atom_sub, _atom_chain, sphere_r, sphere_d = _min_sub_dist(
                    target_atoms, chain_atoms, fuzzy[chain], has_fuzzy[chain],
                    target_res_id, True, intra_milieu_threshold)

                intra_interactions = [np.float64(x) for x in range(0)]
                intra_interactions_dw = [np.float64(x) for x in range(0)]
                intra_weights = np.float32(0.0)
                if len(sphere_r) > 0:
                    if has_profiles[chain] == 0:
                        result_int[_I_BROKEN_CHAIN] = chain
                        return _CHAIN_LOOP_NO_INTRA_PROFILES

                    for sphere_index in range(len(sphere_r)):
                        neighbour = sphere_r[sphere_index]
                        dist = sphere_d[sphere_index]
                        intra_weights += np.float32(1.0) / dist

                        if chain_valid[neighbour] == 1:
                            score = chain_scores[neighbour]
                            intra_interactions.append(score)
                            intra_interactions_dw.append(score / np.float64(dist))

                if intra_weights > 0:
                    result[_R_INTRA_INTERACTIONS_MEDIAN] = _median(intra_interactions)
                    result[_R_INTRA_INTERACTIONS_DW] = (
                        _sum_float64(intra_interactions_dw) / np.float64(intra_weights))
                    result[_R_INTRA_INTERACTIONS_WEIGHTS] = intra_weights

        # --- hetero residues, for every chain whatever branch it took. Only the ones within
        # ligand_sphere count, so those whose bounding sphere is provably further away are
        # skipped without their atom distances: in a complex with thousands of ligands (a
        # phycobilisome) measuring every residue against every ligand took hours.
        chain_het_kind = het_kind[chain]
        if chain_het_kind.shape[0] == 0:
            continue
        if not residue_sphere_known:
            residue_sphere = _bounding_sphere(target_atoms[target_res_id])
            residue_sphere_known = True
        if _spheres_apart(residue_sphere, het_chain_sphere[chain], ligand_sphere):
            continue
        chain_het_atoms = het_atoms[chain]
        chain_het_spheres = het_spheres[chain]
        for het_index in range(chain_het_kind.shape[0]):
            if _spheres_apart(residue_sphere, chain_het_spheres[het_index], ligand_sphere):
                continue
            min_d, _atom, _atom2 = getMinDist_w_atom_names(
                target_atoms[target_res_id], chain_het_atoms[het_index])
            if min_d > ligand_sphere or np.isnan(min_d):
                continue
            kind = chain_het_kind[het_index]
            if kind == _HET_KIND_METAL:
                if np.isnan(min_metal) or min_d < min_metal:
                    min_metal = min_d
            elif kind == _HET_KIND_ION:
                if np.isnan(min_ion) or min_d < min_ion:
                    min_ion = min_d
            else:
                if np.isnan(min_ligand) or min_d < min_ligand:
                    min_ligand = min_d

    result[_R_LIG_DIST] = min_ligand
    result[_R_METAL_DIST] = min_metal
    result[_R_ION_DIST] = min_ion
    result[_R_CHAIN_DIST] = min_chain
    result[_R_RNA_DIST] = min_rna
    result[_R_DNA_DIST] = min_dna

    result_int[_I_INTER_PPI] = inter_ppi_degree
    result_int[_I_INTER_HOM] = inter_hom_degree

    if inter_weights > 0:
        result[_R_INTER_MEDIAN_KD] = _median(inter_kds)
        result[_R_INTER_DW_KD] = _sum_float32(inter_dw_kds) / inter_weights
        result[_R_INTER_MEDIAN_RSA] = _median(inter_rsas)
        result[_R_INTER_DW_RSA] = _sum_float32(inter_dw_rsas) / inter_weights
        result[_R_INTER_INTERACTIONS_MEDIAN] = _median(inter_interactions)
        result[_R_INTER_INTERACTIONS_DW] = (
            _sum_float64(inter_interactions_dw) / np.float64(inter_weights))
        result[_R_INTER_WEIGHTS] = inter_weights

    return _CHAIN_LOOP_OK


# --- residue columns and the residue loop ------------------------------------
#
# The per-residue loop used to build a Residue object, set forty-odd attributes on
# it and call encode_to_numpy, which walked the Interaction_profile object tree to
# rebuild the same 132 floats every time. Everything it wrote is a fixed offset in
# the encoded row, so the loop fills an (n_residues x 195) matrix directly and the
# object never exists. The offsets come from Residue.values_per_slot, so they
# cannot drift from the class.

def _encoded_slot_offsets() -> dict[str, int]:
    offsets = {}
    position = 0
    for slot, width in zip(residue_package.Residue.data_slots,
                           residue_package.Residue.values_per_slot):
        offsets[slot] = position
        position += width
    return offsets


_SLOT_OFFSET: dict[str, int] = _encoded_slot_offsets()
_ENCODED_WIDTH: int = sum(residue_package.Residue.values_per_slot)

_O_RSA = _SLOT_OFFSET['RSA']
_O_MC_ACC = _SLOT_OFFSET['relative_main_chain_acc']
_O_SC_ACC = _SLOT_OFFSET['relative_side_chain_acc']
_O_SSA = _SLOT_OFFSET['SSA']
_O_PROFILE = _SLOT_OFFSET['interaction_profile']
_O_CENTRALITIES = _SLOT_OFFSET['centralities']
_O_INFLOW = _SLOT_OFFSET['inflow_map']
_O_PHI = _SLOT_OFFSET['phi']
_O_INTRA_SSBOND = _SLOT_OFFSET['intra_ssbond']
_O_INTER_SSBOND = _SLOT_OFFSET['inter_ssbond']
_O_SSBOND_LENGTH = _SLOT_OFFSET['ssbond_length']
_O_INTRA_LINK = _SLOT_OFFSET['intra_link']
_O_INTER_LINK = _SLOT_OFFSET['inter_link']
_O_LINK_LENGTH = _SLOT_OFFSET['link_length']
_O_CIS_CONFORMATION = _SLOT_OFFSET['cis_conformation']
_O_CIS_FOLLOWER = _SLOT_OFFSET['cis_follower']
_O_INTER_MEDIAN_KD = _SLOT_OFFSET['inter_chain_median_kd']
_O_INTRA_MEDIAN_KD = _SLOT_OFFSET['intra_chain_median_kd']
_O_INTER_INTERACTIONS_MEDIAN = _SLOT_OFFSET['inter_chain_interactions_median']
_O_INTRA_INTERACTIONS_MEDIAN = _SLOT_OFFSET['intra_chain_interactions_median']
_O_B_FACTOR = _SLOT_OFFSET['b_factor']
_O_PLDDT = _SLOT_OFFSET['pLDDT']
_O_MODRES = _SLOT_OFFSET['modres']
_O_AA = _SLOT_OFFSET['aa']
_O_LIG_DIST = _SLOT_OFFSET['lig_dist']
_O_INTRA_PPI_DEGREE = _SLOT_OFFSET['intra_chain_ppi_degree']
_O_INTRA_HOM_DEGREE = _SLOT_OFFSET['intra_chain_hom_degree']
_O_INTER_PPI_DEGREE = _SLOT_OFFSET['inter_chain_ppi_degree']
_O_INTER_HOM_DEGREE = _SLOT_OFFSET['inter_chain_hom_degree']

_N_CENTRALITY_VALUES = residue_package.Residue.values_per_slot[
    residue_package.Residue.data_slots.index('centralities')]
_N_INFLOW_VALUES = residue_package.Residue.values_per_slot[
    residue_package.Residue.data_slots.index('inflow_map')]
_N_PROFILE_VALUES = residue_package.Residue.values_per_slot[
    residue_package.Residue.data_slots.index('interaction_profile')]

_AA_ENCODES = residue_package.string_encodes[
    residue_package.Residue.data_slots.index('aa')]
_SSA_ENCODES = residue_package.string_encodes[
    residue_package.Residue.data_slots.index('SSA')]
_MODRES_ENCODES = residue_package.string_encodes[
    residue_package.Residue.data_slots.index('modres')]


def _aa_code_column(residue_names: np.ndarray) -> np.ndarray:
    """The encoded one-letter code per residue."""
    codes = np.empty(len(residue_names), dtype=np.float64)
    for index in range(len(residue_names)):
        three_letter = residue_names[index]
        one_letter = 'X'
        if three_letter in BIN_THREE_TO_ONE:
            decoded = BIN_THREE_TO_ONE[three_letter].decode('ascii')[0]
            if decoded in ONE_TO_THREE:
                one_letter = decoded
        codes[index] = _AA_ENCODES[one_letter]
    return codes


def _dssp_columns(target_dssp, has_target_dssp, dssp_enabled, n_residues):
    """The dssp rows as columns, plus how many leading residues actually get them.

    The python loop turned dssp off for the rest of the chain the first time a
    residue had no dssp row, so the rows apply to a prefix; that boundary is found
    once here instead of being rediscovered per residue.
    """
    values = np.full((n_residues, 9), np.nan, dtype=np.float64)
    if not dssp_enabled:
        return values, 0
    if not has_target_dssp:
        return values, 0

    limit = n_residues
    for index in range(n_residues):
        row = target_dssp[index]
        if row is None:
            limit = index
            break
        values[index, 0] = row[0]
        values[index, 1] = row[1]
        values[index, 2] = row[2]
        try:
            values[index, 3] = _SSA_ENCODES[row[3]]
        except KeyError as err:
            raise IndexError(f'slot_index=3 SSA entry={row[3]!r} {err=}')
        for offset in range(4, 9):
            values[index, offset] = row[offset]
    return values, limit


def _object_matrix(entries, width, n_residues):
    """A list of to_list()-able objects (or None) as a matrix plus a validity mask."""
    matrix = np.full((n_residues, width), np.nan, dtype=np.float64)
    valid = np.zeros(n_residues, dtype=np.uint8)
    if entries is None:
        return matrix, valid
    for index in range(n_residues):
        entry = entries[index]
        if entry is None:
            continue
        matrix[index] = entry.to_list()
        valid[index] = 1
    return matrix, valid


def _build_residue_columns(
        target_residue_names, target_dssp, has_target_dssp, dssp_enabled,
        target_profile_matrix, target_profile_valid, target_profiles, has_target_profiles,
        target_centralities, has_target_centralities,
        target_inflow, has_target_inflow,
        target_b_factors, target_modres, has_target_modres,
        ssbond_map, link_map, cis_conformation_map, cis_follower_map, target_chain):
    """Everything the residue loop writes that does not depend on the chain loop."""
    n_residues = len(target_residue_names)

    aa_code = _aa_code_column(target_residue_names)
    dssp_values, dssp_limit = _dssp_columns(
        target_dssp, has_target_dssp, dssp_enabled, n_residues)

    if has_target_profiles and target_profile_matrix is not None:
        profile_matrix = np.ascontiguousarray(target_profile_matrix, dtype=np.float64)
        profile_valid = np.ascontiguousarray(target_profile_valid).astype(np.uint8)
    elif has_target_profiles:
        profile_matrix, profile_valid = _object_matrix(
            target_profiles, _N_PROFILE_VALUES, n_residues)
    else:
        profile_matrix = np.full((n_residues, _N_PROFILE_VALUES), np.nan, dtype=np.float64)
        profile_valid = np.zeros(n_residues, dtype=np.uint8)

    # (matrix, valid rows) per chain, see rin.profiles_from_document.
    if has_target_centralities:
        centrality_matrix = np.ascontiguousarray(target_centralities[0], dtype=np.float64)
        centrality_valid = np.ascontiguousarray(target_centralities[1]).astype(np.uint8)
    else:
        centrality_matrix = np.full((n_residues, _N_CENTRALITY_VALUES), np.nan, dtype=np.float64)
        centrality_valid = np.zeros(n_residues, dtype=np.uint8)

    if has_target_inflow:
        inflow_matrix = np.ascontiguousarray(target_inflow[0], dtype=np.float64)
    else:
        inflow_matrix = np.full((n_residues, _N_INFLOW_VALUES), np.nan, dtype=np.float64)

    # nansum over the atoms of a residue, divided by how many were not NaN. The
    # stored b factors are float32 and the divisor was a python float, so both the
    # sum and the division happened in float32; widening them here would shift the
    # last bit.
    b_factor_matrix = np.asarray(target_b_factors)
    counts = (~np.isnan(b_factor_matrix)).sum(axis=1).astype(b_factor_matrix.dtype)
    with np.errstate(invalid='ignore', divide='ignore'):
        avg_b_factor = np.nansum(b_factor_matrix, axis=1) / counts

    modres_code = np.full(n_residues, np.nan, dtype=np.float64)
    if has_target_modres:
        for index in range(n_residues):
            if index not in target_modres:
                continue
            try:
                modres_code[index] = _MODRES_ENCODES[target_modres[index]]
            except KeyError:
                modres_code[index] = _MODRES_ENCODES['UNK']

    ssbond_length = np.full(n_residues, np.nan, dtype=np.float64)
    ssbond_intra = np.zeros(n_residues, dtype=np.uint8)
    link_intra = np.zeros(n_residues, dtype=np.uint8)
    link_present = np.zeros(n_residues, dtype=np.uint8)
    link_length = np.full(n_residues, np.nan, dtype=np.float64)
    cis_conformation = np.full(n_residues, np.nan, dtype=np.float64)
    cis_follower = np.full(n_residues, np.nan, dtype=np.float64)
    # The caller passes this chain's own maps, keyed by residue. The loop used to
    # ask a chain-keyed map for the tuple key (target_chain, target_res_id), which
    # it can never hold - so ssbond, link and both cis slots were never written.
    chain_ssbond = ssbond_map or {}
    chain_link = link_map or {}
    chain_cis_conformation = cis_conformation_map or {}
    chain_cis_follower = cis_follower_map or {}
    for index in range(n_residues):
        if index in chain_ssbond:
            chain_2, _res_nr_2, length = chain_ssbond[index]
            ssbond_length[index] = length
            ssbond_intra[index] = 1 if target_chain == chain_2 else 0
        if index in chain_link:
            link_present[index] = 1
            link_intra[index] = 1 if target_chain == chain_link[index][5] else 0
            link_length[index] = chain_link[index][6]
        if index in chain_cis_conformation:
            cis_conformation[index] = chain_cis_conformation[index][3]
        if index in chain_cis_follower:
            cis_follower[index] = chain_cis_follower[index][3]

    ssbond_present = ~np.isnan(ssbond_length)

    return (aa_code, dssp_values, dssp_limit, profile_matrix, profile_valid,
            centrality_matrix, centrality_valid, inflow_matrix,
            np.uint8(1 if has_target_inflow else 0), avg_b_factor, modres_code,
            ssbond_length, ssbond_present.astype(np.uint8), ssbond_intra,
            link_present, link_intra, link_length, cis_conformation, cis_follower)


@njit(cache=True)
def _residue_loop(
        n_residues, target_atom_matrix, target_number,
        chain_order, branch, is_protein, has_dssp, has_profiles, has_fuzzy, type_code,
        atoms, fuzzy, kd, rsa, rsa_present, ppi, hom, interface_scores, profile_valid_col,
        het_atoms, het_kind, het_spheres, het_chain_sphere,
        milieu_threshold, intra_milieu_threshold, ligand_sphere,
        aa_code, dssp_values, dssp_limit, profile_matrix, profile_valid,
        centrality_matrix, centrality_valid, inflow_matrix, inflow_present,
        avg_b_factor, modres_code, ssbond_length, ssbond_present, ssbond_intra,
        link_present, link_intra, link_length, cis_conformation, cis_follower,
        is_alphafold, encoded, chain_result, chain_result_int):
    """Every residue of the target chain, straight into the encoded matrix.

    Returns (status, residue) - the residue being the one the distance loop gave
    up on, or -1. The row of a residue it gave up on is still written, because the
    python loop only abandoned the chain on the *next* iteration and so had already
    appended that row.
    """
    for index in range(encoded.shape[0]):
        for column in range(encoded.shape[1]):
            encoded[index, column] = np.nan

    for res_id in range(n_residues):
        status = _chain_distance_loop(
            res_id, target_atom_matrix, target_number,
            chain_order, branch, is_protein, has_dssp, has_profiles, has_fuzzy,
            type_code, atoms, fuzzy, kd, rsa, rsa_present, ppi, hom,
            interface_scores, profile_valid_col, het_atoms, het_kind,
            het_spheres, het_chain_sphere,
            milieu_threshold, intra_milieu_threshold, ligand_sphere,
            chain_result, chain_result_int)

        row = encoded[res_id]

        # --- distances, once get_shortest_distances' own cutoff has been applied
        if status == _CHAIN_LOOP_OK:
            closest = np.inf
            for offset in range(_R_LIG_DIST, _R_DNA_DIST + 1):
                value = chain_result[offset]
                if not np.isnan(value) and value < closest:
                    closest = value
            if closest == np.inf:
                closest = 2.0
            if closest >= 1.2:
                for offset in range(6):
                    row[_O_LIG_DIST + offset] = chain_result[_R_LIG_DIST + offset]

        # --- what the distance loop aggregated
        if chain_result_int[_I_INTRA_PPI] != -1:
            row[_O_INTRA_PPI_DEGREE] = chain_result_int[_I_INTRA_PPI]
        if chain_result_int[_I_INTRA_HOM] != -1:
            row[_O_INTRA_HOM_DEGREE] = chain_result_int[_I_INTRA_HOM]
        if chain_result_int[_I_INTER_PPI] != -1:
            row[_O_INTER_PPI_DEGREE] = chain_result_int[_I_INTER_PPI]
        if chain_result_int[_I_INTER_HOM] != -1:
            row[_O_INTER_HOM_DEGREE] = chain_result_int[_I_INTER_HOM]

        if not np.isnan(chain_result[_R_INTRA_WEIGHTS]):
            row[_O_INTRA_MEDIAN_KD] = chain_result[_R_INTRA_MEDIAN_KD]
            row[_O_INTRA_MEDIAN_KD + 1] = chain_result[_R_INTRA_DW_KD]
            row[_O_INTRA_MEDIAN_KD + 2] = chain_result[_R_INTRA_MEDIAN_RSA]
            row[_O_INTRA_MEDIAN_KD + 3] = chain_result[_R_INTRA_DW_RSA]
        if not np.isnan(chain_result[_R_INTRA_INTERACTIONS_WEIGHTS]):
            row[_O_INTRA_INTERACTIONS_MEDIAN] = chain_result[_R_INTRA_INTERACTIONS_MEDIAN]
            row[_O_INTRA_INTERACTIONS_MEDIAN + 1] = chain_result[_R_INTRA_INTERACTIONS_DW]
        if not np.isnan(chain_result[_R_INTER_WEIGHTS]):
            row[_O_INTER_MEDIAN_KD] = chain_result[_R_INTER_MEDIAN_KD]
            row[_O_INTER_MEDIAN_KD + 1] = chain_result[_R_INTER_DW_KD]
            row[_O_INTER_MEDIAN_KD + 2] = chain_result[_R_INTER_MEDIAN_RSA]
            row[_O_INTER_MEDIAN_KD + 3] = chain_result[_R_INTER_DW_RSA]
            row[_O_INTER_INTERACTIONS_MEDIAN] = chain_result[_R_INTER_INTERACTIONS_MEDIAN]
            row[_O_INTER_INTERACTIONS_MEDIAN + 1] = chain_result[_R_INTER_INTERACTIONS_DW]

        # --- dssp, for the prefix of residues that had a row
        if res_id < dssp_limit:
            row[_O_RSA] = dssp_values[res_id, 0]
            row[_O_MC_ACC] = dssp_values[res_id, 1]
            row[_O_SC_ACC] = dssp_values[res_id, 2]
            row[_O_SSA] = dssp_values[res_id, 3]
            for offset in range(5):
                row[_O_PHI + offset] = dssp_values[res_id, 4 + offset]

        if profile_valid[res_id] == 1:
            for offset in range(profile_matrix.shape[1]):
                row[_O_PROFILE + offset] = profile_matrix[res_id, offset]

        if centrality_valid[res_id] == 1:
            for offset in range(centrality_matrix.shape[1]):
                row[_O_CENTRALITIES + offset] = centrality_matrix[res_id, offset]

        if inflow_present == 1:
            for offset in range(inflow_matrix.shape[1]):
                row[_O_INFLOW + offset] = inflow_matrix[res_id, offset]

        # --- bonds. The four flags are written whatever happens, because the python
        # version assigned True or False to them on every residue; link_length is
        # left alone because nothing ever set it (see the note at the call site).
        if ssbond_present[res_id] == 1:
            row[_O_SSBOND_LENGTH] = ssbond_length[res_id]
            row[_O_INTRA_SSBOND] = 1.0 if ssbond_intra[res_id] == 1 else 0.0
            row[_O_INTER_SSBOND] = 0.0 if ssbond_intra[res_id] == 1 else 1.0
        else:
            row[_O_INTRA_SSBOND] = 0.0
            row[_O_INTER_SSBOND] = 0.0

        if link_present[res_id] == 1:
            row[_O_INTRA_LINK] = 1.0 if link_intra[res_id] == 1 else 0.0
            row[_O_INTER_LINK] = 0.0 if link_intra[res_id] == 1 else 1.0
            row[_O_LINK_LENGTH] = link_length[res_id]
        else:
            row[_O_INTRA_LINK] = 0.0
            row[_O_INTER_LINK] = 0.0

        row[_O_CIS_CONFORMATION] = cis_conformation[res_id]
        row[_O_CIS_FOLLOWER] = cis_follower[res_id]

        row[_O_MODRES] = modres_code[res_id]
        row[_O_AA] = aa_code[res_id]

        if is_alphafold == 1:
            row[_O_PLDDT] = avg_b_factor[res_id]
        else:
            row[_O_B_FACTOR] = avg_b_factor[res_id]

        if status != _CHAIN_LOOP_OK:
            return status, res_id

    return _CHAIN_LOOP_OK, -1


# --- chain columns -----------------------------------------------------------
#
# The distance loop over a complex's chains used to walk a list of python tuples
# holding, per chain, a dssp list, a list of Interaction_profile objects, and
# chain-keyed dict lookups. None of that is addressable from a kernel, so every
# per-chain input is flattened here into a column indexed by the chain's number in
# the parsed structure (Parsed_structure.chain_list), one slot per chain.

_CHAIN_TYPE_PROTEIN = 0
_CHAIN_TYPE_RNA = 1
_CHAIN_TYPE_DNA = 2
_CHAIN_TYPE_OTHER = 3

_HET_KIND_LIGAND = 0
_HET_KIND_METAL = 1
_HET_KIND_ION = 2

_EMPTY_ATOMS = np.zeros((0, 1, 4), dtype=np.float32)
_EMPTY_FUZZY = np.zeros((0, 0), dtype=np.float32)
_EMPTY_F8 = np.zeros(0, dtype=np.float64)
_EMPTY_U1 = np.zeros(0, dtype=np.uint8)
_EMPTY_I1 = np.zeros(0, dtype=np.int8)
_EMPTY_SPHERES = np.zeros((0, 4), dtype=np.float64)


def _chain_type_code(chain_type):
    # get_shortest_distances counts a chain it has no type for as Protein, and puts
    # Protein and Peptide in the same bucket.
    if chain_type is None or chain_type == 'Protein' or chain_type == 'Peptide':
        return _CHAIN_TYPE_PROTEIN
    if chain_type == 'RNA':
        return _CHAIN_TYPE_RNA
    if chain_type == 'DNA':
        return _CHAIN_TYPE_DNA
    return _CHAIN_TYPE_OTHER


def _hydropathy_column(residue_names: np.ndarray) -> np.ndarray:
    """Kyte-Doolittle value per residue, as accumulate_kd_rsa derived it."""
    column = np.empty(len(residue_names), dtype=np.float64)
    for index in range(len(residue_names)):
        try:
            one_letter = BIN_THREE_TO_ONE[residue_names[index]].decode('ascii')[0]
        except KeyError:
            one_letter = 'X'
        column[index] = HYDROPATHY[one_letter]
    return column


def _rsa_column(chain_dssp):
    """RSA per residue plus the mask of rows dssp actually produced."""
    if chain_dssp is None:
        return _EMPTY_F8, _EMPTY_U1
    rsa = np.zeros(len(chain_dssp), dtype=np.float64)
    present = np.zeros(len(chain_dssp), dtype=np.uint8)
    for index, row in enumerate(chain_dssp):
        if row is None:
            continue
        rsa[index] = row[0]
        present[index] = 1
    return rsa, present


def _het_bounding_spheres(het_atoms: np.ndarray) -> tuple[np.ndarray, np.ndarray]:
    """The bounding sphere of each hetero residue of a chain (n_het, 4), and the one around
    all of them (4,)."""
    spheres = np.empty((het_atoms.shape[0], 4), dtype=np.float64)
    for index in range(het_atoms.shape[0]):
        spheres[index] = _bounding_sphere(het_atoms[index])
    return spheres, _bounding_sphere(het_atoms.reshape(-1, het_atoms.shape[-1]))


def _het_kind_column(het_names: np.ndarray) -> np.ndarray:
    """Which distance bucket each hetero residue falls into.

    get_shortest_distances split the ligand distances by name, off the identifier
    the loop formatted per hetero residue; the split only depends on the name, so
    it is decided once here and the identifier never has to be built.
    """
    kinds = np.empty(len(het_names), dtype=np.int8)
    for index in range(len(het_names)):
        raw = het_names[index]
        name = raw.decode('ascii') if isinstance(raw, bytes) else str(raw)
        if name in METAL_ATOMS:
            kinds[index] = _HET_KIND_METAL
        elif name in ION_ATOMS:
            kinds[index] = _HET_KIND_ION
        else:
            kinds[index] = _HET_KIND_LIGAND
    return kinds


def build_structure_columns(parsed, dssp_ordered, profiles, chain_profile_lookups):
    """The per-chain inputs of the distance loop that do not depend on the target.

    Only two of the sixteen columns vary with which chain is being analysed: the
    branch a chain takes (is it the target?) and the target's row of the fuzzy
    distance matrix. The other fourteen are properties of the chain alone, and
    rebuilding them for every analysed chain made this quadratic in the number of
    protein chains - decoding every residue name into a hydropathy value once per
    chain per target, and re-deriving each chain's dssp and profile columns the
    same way. They are built once per structure here instead.
    """
    n_slots = parsed.n_chains

    is_protein = np.zeros(n_slots, dtype=np.uint8)
    has_dssp = np.zeros(n_slots, dtype=np.uint8)
    has_profiles = np.zeros(n_slots, dtype=np.uint8)
    type_code = np.full(n_slots, _CHAIN_TYPE_PROTEIN, dtype=np.int8)
    n_residues = np.zeros(n_slots, dtype=np.int64)

    atoms = NumbaList()
    kd = NumbaList()
    rsa = NumbaList()
    rsa_present = NumbaList()
    ppi = NumbaList()
    hom = NumbaList()
    interface_scores = NumbaList()
    profile_valid = NumbaList()
    het_atoms = NumbaList()
    het_kind = NumbaList()
    # Bounding spheres (x, y, z, radius) of each hetero residue and of all hetero residues of
    # a chain, for the pruning in _chain_distance_loop.
    het_spheres = NumbaList()
    het_chain_sphere = np.full((n_slots, 4), np.nan, dtype=np.float64)
    for _ in range(n_slots):
        atoms.append(_EMPTY_ATOMS)
        kd.append(_EMPTY_F8)
        rsa.append(_EMPTY_F8)
        rsa_present.append(_EMPTY_U1)
        ppi.append(_EMPTY_U1)
        hom.append(_EMPTY_U1)
        interface_scores.append(_EMPTY_F8)
        profile_valid.append(_EMPTY_U1)
        het_atoms.append(_EMPTY_ATOMS)
        het_kind.append(_EMPTY_I1)
        het_spheres.append(_EMPTY_SPHERES)

    for number in parsed.chain_numbers.tolist():
        chain_id = parsed.chain_id(number)
        residue_names = parsed.residue_names[number]
        n_residues[number] = 0 if residue_names is None else len(residue_names)

        type_code[number] = _chain_type_code(parsed.type_name(number))
        is_protein[number] = 1 if parsed.is_protein(number) else 0

        if n_residues[number] > 0:
            atoms[number] = np.ascontiguousarray(parsed.residue_atoms[number], dtype=np.float32)
            kd[number] = _hydropathy_column(residue_names)

        if chain_id in dssp_ordered:
            has_dssp[number] = 1
            rsa[number], rsa_present[number] = _rsa_column(dssp_ordered[chain_id])

        if chain_id in profiles:
            has_profiles[number] = 1
        lookup = chain_profile_lookups.get(chain_id)
        if lookup is not None:
            chain_ppi, chain_hom, chain_scores, chain_valid, _matrix = lookup
            ppi[number] = np.ascontiguousarray(chain_ppi).astype(np.uint8)
            hom[number] = np.ascontiguousarray(chain_hom).astype(np.uint8)
            interface_scores[number] = np.ascontiguousarray(chain_scores, dtype=np.float64)
            profile_valid[number] = np.ascontiguousarray(chain_valid).astype(np.uint8)
        elif is_protein[number] == 1 and n_residues[number] > 0:
            # A protein chain the RIN has no profiles for (none of its residues is near a kept
            # chain instance): its residues count as residues without interaction data rather
            # than failing the analysis of every chain next to it.
            has_profiles[number] = 1
            ppi[number] = np.zeros(n_residues[number], dtype=np.uint8)
            hom[number] = np.zeros(n_residues[number], dtype=np.uint8)
            interface_scores[number] = np.zeros(n_residues[number], dtype=np.float64)
            profile_valid[number] = np.zeros(n_residues[number], dtype=np.uint8)

        het_names = parsed.hetero_names[number]
        if het_names is not None and len(het_names) > 0:
            het_atoms[number] = np.ascontiguousarray(parsed.hetero_atoms[number], dtype=np.float32)
            het_kind[number] = _het_kind_column(het_names)
            het_spheres[number], het_chain_sphere[number] = _het_bounding_spheres(het_atoms[number])

    static_flags = (is_protein, has_dssp, has_profiles, type_code, n_residues)
    static_columns = (atoms, kd, rsa, rsa_present, ppi, hom, interface_scores,
                      profile_valid, het_atoms, het_kind, het_spheres, het_chain_sphere)
    return static_flags, static_columns


def build_chain_columns(parsed, structure_columns, fuzzy_dist_matrix, target_number):
    """The two target-dependent columns, on top of the structure's own.

    branch says which of the distance loop's two paths a chain takes, and fuzzy
    carries the target's row of the residue distance matrix; both change with the
    chain being analysed. Everything else comes straight from build_structure_columns.
    """
    (is_protein, has_dssp, has_profiles, type_code, n_residues) = structure_columns[0]
    (atoms, kd, rsa, rsa_present, ppi, hom, interface_scores, profile_valid,
     het_atoms, het_kind, het_spheres, het_chain_sphere) = structure_columns[1]

    n_slots = parsed.n_chains
    branch = np.zeros(n_slots, dtype=np.int8)
    has_fuzzy = np.zeros(n_slots, dtype=np.uint8)
    fuzzy = NumbaList()
    for _ in range(n_slots):
        fuzzy.append(_EMPTY_FUZZY)

    for number in parsed.chain_numbers.tolist():
        if number != target_number and n_residues[number] > 0:
            branch[number] = 1
        elif number == target_number and parsed.residue_atoms[number] is not None:
            branch[number] = 2

        chain_fuzzy = fuzzy_row(fuzzy_dist_matrix, target_number, number)
        if chain_fuzzy is not None:
            fuzzy[number] = np.ascontiguousarray(chain_fuzzy, dtype=np.float32)
            has_fuzzy[number] = 1

    flags = (branch, is_protein, has_dssp, has_profiles, has_fuzzy, type_code)
    columns = (atoms, fuzzy, kd, rsa, rsa_present, ppi, hom, interface_scores,
               profile_valid, het_atoms, het_kind, het_spheres, het_chain_sphere)
    return np.asarray(parsed.chain_numbers, dtype=np.int64), flags, columns


def analysis_chain(
        target_chain: str,
        config: Config,
        profiles: dict[str, tuple[np.ndarray, np.ndarray]],
        centralities: dict[str, tuple[np.ndarray, np.ndarray]],
        inflow_map: dict[str, tuple[np.ndarray, np.ndarray]],
        analysis_dump,
        chain_profile_lookups: dict[str, tuple[np.ndarray, np.ndarray]] | None = None,
        structure_columns=None):
    dssp_ordered: dict[str, list[tuple[float, float, float, str]]]

    (pdb_id, parsed, fuzzy_dist_matrix, dssp, dssp_ordered, page_altered) = analysis_dump
    parsed: Parsed_structure
    target_number = parsed.chain_number(target_chain)
    errorlist = []

    if config.verbosity >= 5:
        if len(parsed.residue_names[target_number]) <= 1 or config.verbosity >= 7:
            config.logger.info(f'Call of analysis_chain: {pdb_id} {target_chain} {parsed.residue_names[target_number]=}')
        else:
            config.logger.info(f'Call of analysis_chain: {pdb_id} {target_chain} {len(parsed.residue_names[target_number])=}')

    structural_analysis_list: list[np.ndarray[float]] | None = []

    sub_loop_broken = False

    target_res_id: int

    total_loop_times = []

    if chain_profile_lookups is None:
        chain_profile_lookups = build_chain_profile_lookups(profiles)

    # Target-independent, so the caller builds it once per structure; rebuilding it
    # per analysed chain is what made this quadratic in the chain count.
    if structure_columns is None:
        structure_columns = build_structure_columns(
            parsed, dssp_ordered, profiles, chain_profile_lookups)

    # Everything getMinSubDist needs about a chain is constant across target residues:
    # res_chain is always target_chain, so its fuzzy_dist_matrix row is fixed, and both
    # coordinate_map lookups depend only on the chain. Resolved once here instead of on
    # every (residue, chain) pair.
    target_atom_lists = parsed.residue_atoms[target_number]
    target_residue_names = parsed.residue_names[target_number]

    # target_chain is fixed for the whole call, so every map keyed by it resolves once
    # here instead of on every residue. Presence is kept as an explicit flag rather than
    # a None check, so a stored None cannot change the branch that used to test `in`.
    has_target_dssp = target_chain in dssp_ordered
    target_dssp = dssp_ordered[target_chain] if has_target_dssp else None
    has_target_profiles = target_chain in profiles
    target_profiles = profiles[target_chain] if has_target_profiles else None
    # The encoded rows of those same profiles, built once per chain by
    # build_chain_profile_lookups. encode_to_numpy used to rebuild each row from the
    # object tree on every residue, which is the same 132 floats either way.
    target_lookup = chain_profile_lookups.get(target_chain)
    target_profile_matrix = target_lookup[4] if target_lookup is not None else None
    target_profile_valid = target_lookup[3] if target_lookup is not None else None
    has_target_centralities = target_chain in centralities
    target_centralities = centralities[target_chain] if has_target_centralities else None
    has_target_inflow = target_chain in inflow_map
    target_inflow = inflow_map[target_chain] if has_target_inflow else None
    target_modres = parsed.modres[target_number]
    has_target_modres = target_modres is not None
    # Unguarded in the original, so its KeyError must still only fire when the residue
    # loop would actually run.
    target_b_factors = parsed.b_factors[target_number] if len(target_residue_names) > 0 else None

    # Same idea for the other chain-keyed maps: none of these depend on the residue, so
    # they are resolved once per chain rather than on every (residue, chain) pair.
    # Presence flags again, so a stored None cannot flip a branch that tested `in`.
    chain_loop_iterations = 0

    # Every per-chain input the distance loop needs, as columns indexed by the
    # chain's number in the parsed structure, so the loop can run as one kernel.
    chain_order, chain_flags, chain_columns = build_chain_columns(
        parsed, structure_columns, fuzzy_dist_matrix, target_number)
    (col_branch, col_is_protein, col_has_dssp, col_has_profiles, col_has_fuzzy,
     col_type_code) = chain_flags
    (col_atoms, col_fuzzy, col_kd, col_rsa, col_rsa_present, col_ppi, col_hom,
     col_interface_scores, col_profile_valid, col_het_atoms, col_het_kind,
     col_het_spheres, col_het_chain_sphere) = chain_columns
    # The kernel indexes this one directly rather than through the column list.
    target_atom_matrix = (col_atoms[target_number] if target_number != -1
                          else _EMPTY_ATOMS)

    # Refilled by every residue rather than reallocated.
    chain_result = np.empty(_R_LEN, dtype=np.float64)
    chain_result_int = np.empty(_I_LEN, dtype=np.int64)

    n_residues = len(target_residue_names)

    # Everything the residue loop writes that does not come out of the distance
    # loop, gathered once for the chain. link_length is among them now: the python
    # version assigned the parsed distance to `residue.link_dist`, which is not one
    # of Residue's slots - Slotted_obj declares no __slots__, so that silently
    # created a shadow attribute and the encoded link_length was never written.
    residue_columns = _build_residue_columns(
        target_residue_names, target_dssp, has_target_dssp, dssp,
        target_profile_matrix, target_profile_valid, target_profiles, has_target_profiles,
        target_centralities, has_target_centralities,
        target_inflow, has_target_inflow,
        target_b_factors, target_modres, has_target_modres,
        parsed.ssbond[target_number], parsed.link[target_number],
        parsed.cis_conformation[target_number], parsed.cis_follower[target_number],
        target_chain)
    (aa_code, dssp_values, dssp_limit, profile_matrix, profile_valid,
     centrality_matrix, centrality_valid, inflow_matrix, inflow_present,
     avg_b_factor, modres_code, ssbond_length, ssbond_present, ssbond_intra,
     link_present, link_intra, link_length, cis_conformation, cis_follower) = residue_columns

    encoded = np.empty((n_residues, _ENCODED_WIDTH), dtype=np.float32)
    chain_result = np.empty(_R_LEN, dtype=np.float64)
    chain_result_int = np.empty(_I_LEN, dtype=np.int64)

    t_loop = time.time()
    loop_times = []

    chain_loop_iterations = n_residues * chain_order.shape[0]
    loop_status, broken_res_id = _residue_loop(
        n_residues, target_atom_matrix, np.int64(target_number),
        chain_order, col_branch, col_is_protein, col_has_dssp, col_has_profiles,
        col_has_fuzzy, col_type_code,
        col_atoms, col_fuzzy, col_kd, col_rsa, col_rsa_present, col_ppi, col_hom,
        col_interface_scores, col_profile_valid, col_het_atoms, col_het_kind,
        col_het_spheres, col_het_chain_sphere,
        np.float32(config.milieu_threshold), np.float32(config.intra_milieu_threshold),
        np.float32(config.ligand_interest_sphere),
        aa_code, dssp_values, np.int64(dssp_limit), profile_matrix, profile_valid,
        centrality_matrix, centrality_valid, inflow_matrix, inflow_present,
        avg_b_factor, modres_code, ssbond_length, ssbond_present, ssbond_intra,
        link_present, link_intra, link_length, cis_conformation, cis_follower,
        np.uint8(1 if is_alphafold_model(pdb_id) else 0),
        encoded, chain_result, chain_result_int)

    t_loop = add_to_times(loop_times, t_loop, label = 'residue loop')

    # Both reports were emitted by a particular residue, so which of them happened -
    # and in which order - follows from the residue each belongs to. The dssp report
    # belongs to residue dssp_limit, the give-up report to broken_res_id, and within
    # one residue the distance loop ran before the dssp block.
    last_residue = broken_res_id if loop_status != _CHAIN_LOOP_OK else n_residues - 1
    dssp_reported = dssp and dssp_limit < n_residues and dssp_limit <= last_residue

    def _report_dssp():
        atomic_coverage = get_atomic_coverage(parsed, target_number)
        if isinstance(atomic_coverage, str):
            errorlist.append(f'Error in get_atomic_coverage: {pdb_id}, {target_chain}\n{atomic_coverage}')
        elif atomic_coverage > 0.5 and not page_altered: #DSSP does not work for chains with missing atomic coordinates or chains over the 10K atoms mark, no need for a warning here
            errorlist.append(f"dssp error: chain not in dssp_dict; {pdb_id}; {target_chain}")

    if dssp_reported and dssp_limit < last_residue:
        _report_dssp()

    if loop_status == _CHAIN_LOOP_OK:
        structural_analysis_list = list(encoded)
    else:
        broken_chain = parsed.chain_id(chain_result_int[_I_BROKEN_CHAIN])
        if loop_status == _CHAIN_LOOP_NO_INTER_PROFILES:
            errorlist.append(f'(1) interacting_chain not in profiles: {pdb_id} {broken_chain} {list(profiles.keys())}')
        else:
            errorlist.append(f'(2) target_chain not in profiles: {pdb_id} {broken_chain} {list(profiles.keys())}')
        # The python loop noticed only on its next turn, so it kept the rows it had
        # already appended - including the one it gave up on - and only discarded
        # the chain if there was a next residue at all.
        if broken_res_id < n_residues - 1:
            structural_analysis_list = None
        else:
            structural_analysis_list = list(encoded)

    if dssp_reported and dssp_limit >= last_residue:
        _report_dssp()

    total_loop_times = aggregate_times(total_loop_times, loop_times)

    if config.verbosity >= 5:
        if structural_analysis_list is None or config.verbosity >= 7:
            config.logger.info(f'Results of analysis_chain: {pdb_id} {target_chain} {structural_analysis_list}')
        else:
            config.logger.info(f'Results of analysis_chain: {pdb_id} {target_chain} {len(structural_analysis_list)=}')

    if config.verbosity >= 4:
        # The per-(residue, chain) timing in this loop costs ~3 us an iteration and is
        # unconditional, so this is what sizes it against the phase total.
        config.logger.info(
            f'[analysis_chain] {pdb_id} {target_chain}: chain_loop_iterations={chain_loop_iterations:_} '
            f'residues={len(target_residue_names)} chains={chain_order.shape[0]}')

    return target_chain, structural_analysis_list, errorlist, total_loop_times


# A structure above any of these is reported phase by phase at verbosity 1 (_StructureProbe), so
# the last line an annotation worker writes before an OOM kill names the structure and phase.
LARGE_STRUCTURE_RESIDUES = 20_000
LARGE_STRUCTURE_RIN_ROWS = 1_000_000
LARGE_STRUCTURE_MEMORY = 16 * 1024**3


def _rss_bytes() -> int | None:
    """This process's RSS from /proc/self/statm: 0.02 ms against the ~10 ms of the USS read."""
    try:
        with open('/proc/self/statm') as statm:
            return int(statm.read().split()[1]) * os.sysconf('SC_PAGE_SIZE')
    except (OSError, ValueError, IndexError):
        return None


class _StructureProbe:
    """Seconds and worker memory after each phase of structuralAnalysis, plus the structure's size.

    A large structure - by its residues, its RIN rows or the worker's memory - is logged at
    verbosity 1 phase by phase as the phases complete, starting with those already behind it.
    At verbosity 2 every structure gets one summary line. Until a structure is logged, memory is
    the cheap RSS (never below USS, so the threshold can only trip early); from then on it is the
    USS of ray_utils.process_memory_breakdown.
    """

    def __init__(self, structure_id: str, config: Config):
        self.structure_id = structure_id
        self.config = config
        self.t = time.time()
        self.phases: list[tuple[str, float, str, int | None]] = []
        self.facts: dict[str, int] = {}
        self.loud = False

    def note(self, **facts: int) -> None:
        self.facts.update(facts)
        if (self.facts.get('residues', 0) >= LARGE_STRUCTURE_RESIDUES
                or self.facts.get('RIN rows', 0) >= LARGE_STRUCTURE_RIN_ROWS):
            self._go_loud()

    def mark(self, label: str) -> None:
        now = time.time()
        if self.loud:
            breakdown = process_memory_breakdown()
            self.phases.append((label, now - self.t, 'USS', None if breakdown is None else breakdown['uss']))
            self._log(self.phases[-1])
        else:
            rss = _rss_bytes()
            self.phases.append((label, now - self.t, 'RSS', rss))
            if rss is not None and rss >= LARGE_STRUCTURE_MEMORY:
                self._go_loud()
        self.t = now

    def done(self) -> None:
        if self.loud or self.config.verbosity >= 2:
            phases = ', '.join(f'{label} {seconds:.1f} s' for label, seconds, _, _ in self.phases)
            self._write(f'done ({phases}) {self._facts()}')

    def _go_loud(self) -> None:
        if self.loud:
            return
        self.loud = True
        for phase in self.phases:
            self._log(phase)

    def _log(self, phase: tuple[str, float, str, int | None]) -> None:
        label, seconds, measure, value = phase
        memory = '' if value is None else f', {measure} {value / 1024**3:.1f} GiB'
        self._write(f'{label}: {seconds:.1f} s{memory} {self._facts()}')

    def _facts(self) -> str:
        return '(' + ', '.join(f'{name} {value:,}' for name, value in self.facts.items()) + ')'

    def _write(self, text: str) -> None:
        if self.config.verbosity >= 1:
            self.config.logger.info(f'[annotate] {self.structure_id} {text}')


def structuralAnalysis(
        structure_id: str,
        config: Config,
        ):
    """The per-residue structural features of the kept protein chains of a structure.

    The structure comes from its mmCIF (structure_source.mmcif_source), parsed with
    structural_analysis.parse_structure; accessibility and secondary structure from DSSP run on
    it; interaction profiles, centralities, flow values and interfaces from its RIN document
    (rin.profiles_from_document).
    """
    verbosity: int = config.verbosity

    times = []
    ta = time.time()
    probe = _StructureProbe(structure_id, config)

    if verbosity >= 4:
        config.logger.info(f'Start structuralAnalysis of {structure_id=} {config.pdb_path=}')

    # An SQL model brings its RIN along: one select instead of two.
    source = structure_source.mmcif_source(structure_id, config, with_rin = True)
    if source is None:
        config.errorlog.add_warning(f'No mmCIF found for {structure_id}, structural analysis skipped')
        return {}, {}, {}, {}, {}, {}, times

    ta = add_to_times(times, ta, label = 'get structure file')
    probe.mark('structure file')

    parsed: Parsed_structure = structural_analysis.parse_structure(source, config)

    if config.verbosity >= 5:
        for chain_number in parsed.chain_numbers.tolist():
            config.logger.info(f'{structure_id=} chain={parsed.chain_id(chain_number)} kept={parsed.kept[chain_number]} '
                               f'{len(parsed.residue_names[chain_number])=}')

    ta = add_to_times(times, ta, label = 'parse structure file')
    probe.mark('parse')
    probe.note(**{
        'chains': len(parsed.chain_numbers),
        'analysed chains': len(parsed.analysed_chain_numbers()),
        'residues': sum(len(parsed.residue_ids[number] or ()) for number in parsed.chain_numbers.tolist()),
    })

    distance_threshold = 2. * config.short_distance_threshold

    fuzzy_dist_matrix = calcFuzzyDM(parsed, config, distance_threshold)

    ta = add_to_times(times, ta, label = 'calc fuzzy DM')
    probe.mark('fuzzy distances')

    # {chain: [(rsa, rel mc acc, rel sc acc, ss, phi, psi, tco, kappa, alpha) or None, ...]},
    # rows in the chain's residue order.
    dssp_ordered, dssp_errors = structural_analysis.run_dssp(parsed, config)
    dssp: bool = len(dssp_ordered) > 0
    if not dssp and verbosity >= 3:
        config.logger.info(f'DSSP failed for {structure_id}: {dssp_errors[:3]}')

    ta = add_to_times(times, ta, label = 'calc DSSP')
    probe.mark('dssp')

    # {chain: position_interactions.ChainGraph}, for Structure_N.Interaction_Graph_Data.
    interaction_graphs: dict = {}
    document = structure_source.rin_document(source, config)
    if document is None:
        config.errorlog.add_warning(f'No RIN for {structure_id}')
        rin_features = rin.RinFeatures(profiles = {}, centralities = {}, flows = {}, interfaces = {})
    else:
        probe.mark('rin document')
        probe.note(**{'RIN nodes': len(document['nodes']['kind']), 'RIN rows': len(document['edges']['a'])})
        node_columns = rin._node_columns(document, parsed)
        rin_features = rin.profiles_from_document(document, parsed, node_columns = node_columns)
        probe.mark('rin profiles')
        if getattr(config, 'position_interactions_enabled', False):
            # The residue data must not depend on this: a graph that cannot be built costs only
            # the graph.
            try:
                interaction_graphs = position_interactions.chain_graphs_from_document(
                    document, parsed, source.kind, node_columns)
            except Exception:
                import traceback
                config.errorlog.add_warning(
                    f'Interaction graphs of {structure_id} failed:\n{traceback.format_exc()}')
                interaction_graphs = {}
            probe.mark('interaction graphs')
            probe.note(**{'graph edges': sum(len(graph.edges) for graph in interaction_graphs.values())})
        del document, node_columns

    if verbosity >= 5:
        config.logger.info(f'Chains in profiles: {list(rin_features.profiles.keys())}')

    ta = add_to_times(times, ta, label = 'RIN profiles')

    interfaces = rin_features.interfaces

    analysis_dump = (structure_id, parsed, fuzzy_dist_matrix, dssp, dssp_ordered, False)

    structural_analysis_dict: dict[str, list[np.ndarray[float]]] = {}
    total_analysis_times = []

    # Depends only on profiles, so it is derived once per complex rather than once per
    # analysed chain.
    chain_profile_lookups = build_chain_profile_lookups(rin_features.profiles)
    # Same idea one level up: these columns describe the chains, not the chain
    # being analysed, so they are built once for the whole complex instead of
    # once per analysed chain.
    structure_columns = build_structure_columns(
        parsed, dssp_ordered, rin_features.profiles, chain_profile_lookups)

    for chain_number in parsed.analysed_chain_numbers():
        target_chain = parsed.chain_id(chain_number)

        target_chain, chain_structural_analysis_list, chain_errorlist, chain_analysis_times = analysis_chain(
            target_chain, config, rin_features.profiles, rin_features.centralities, rin_features.flows, analysis_dump,
            chain_profile_lookups=chain_profile_lookups, structure_columns=structure_columns)
        aggregate_times(total_analysis_times, chain_analysis_times)
        if chain_structural_analysis_list is None:
            config.errorlog.add_warning(f'Structural analysis failed for {structure_id=} {target_chain=} chain_type={parsed.type_name(chain_number)} {chain_errorlist=}')
            continue
        structural_analysis_dict[target_chain] = chain_structural_analysis_list
        if config.verbosity >= 5:
            config.logger.info(f'Received structural analysis results (1) from: {structure_id} {target_chain} {len(chain_structural_analysis_list)=} {chain_errorlist=}')

    times.append(total_analysis_times)

    ta = add_to_times(times, ta, label = 'analyze chains')
    probe.mark('chain analysis')
    probe.done()

    # The ligand, metal, ion and chain-chain profiles of the RINerator era are not part of the
    # result any more; their places are kept so the callers' unpacking stays as it is. The first
    # one now carries the interaction graphs.
    return structural_analysis_dict, interaction_graphs, {}, {}, {}, interfaces, times

def trim_down_backmaps(config: Config, proteins):
    removed_backmaps = 0
    for structure_id in proteins.complexes:
        chains_with_interfaces = set()
        for chain_a in proteins.complexes[structure_id].interfaces:
            chains_with_interfaces.add(chain_a)
            if chain_a not in proteins.structures[structure_id]:
                continue
            
            for chain_b in proteins.complexes[structure_id].interfaces[chain_a]:
                new_back_maps = {}
                for res in proteins.complexes[structure_id].interfaces[chain_a][chain_b].residues:
                    for prot_id in proteins.structures[structure_id][chain_a].backmaps:
                        if prot_id not in new_back_maps:
                            new_back_maps[prot_id] = Residue_Map()
                        try:
                            new_back_maps[prot_id].add_item(res, proteins.structures[structure_id][chain_a].backmaps[prot_id].get_item(res))
                        except (KeyError, IndexError):
                            pass
            proteins.structures[structure_id][chain_a].backmaps = new_back_maps

        for chain in proteins.complexes[structure_id].chains:
            if chain in chains_with_interfaces:
                continue
            if structure_id in proteins.structures:
                if chain in proteins.structures[structure_id]:
                    removed_backmaps += len(proteins.structures[structure_id][chain].backmaps)
                    proteins.structures[structure_id][chain].backmaps = {}
                    
    if config.verbosity >= 4:
        config.logger.info(f'Removed backmaps: {removed_backmaps}')
    return

# How long a chunk whose worker failed to start waits before it goes out again, by attempt.
# The chunk waits; the driver does not. These used to be a time.sleep inside the dispatch loop,
# once per failed start and one after another, and on a whole-PDB chunk 512 failed starts
# arriving in bursts stalled the driver for up to 4.3 h: every task that finished meanwhile left
# its core idle, because nothing was there to hand it the next chunk.
ANNOTATION_RETRY_BACKOFF_SECONDS = (30, 60, 120)

# How often paraAnnotate logs its occupancy at verbosity >= 2.
ANNOTATION_HEARTBEAT_SECONDS = 300


def annotation_retry_backoff(attempts: int) -> float:
    """Seconds a chunk waits before its attempt number 'attempts' (1-based) goes out."""
    index = min(max(attempts, 1), len(ANNOTATION_RETRY_BACKOFF_SECONDS)) - 1
    return ANNOTATION_RETRY_BACKOFF_SECONDS[index]


def take_due_retries(deferred: list, now: float) -> tuple[list, list]:
    """Split deferred (not_before, chunk, attempts) entries into (due, still_waiting)."""
    due = [entry for entry in deferred if entry[0] <= now]
    waiting = [entry for entry in deferred if entry[0] > now]
    return due, waiting


def annotation_chunksize(remaining_cost: int, config: Config) -> int:
    """Atoms one annotation chunk may carry.

    The cost-proportional part splits the remaining work over the cores with enough
    chunks left (the factor 8) that a slow one cannot leave the others idle at the end.
    On its own it scales the wrong way: the bigger the input, the bigger every chunk,
    because total_cost is the numerator. A whole-PDB run landed on 2.08M atoms per
    chunk, and annotate holds a chunk's whole structural_analysis_list before inserting
    it, so proc_n workers each sat on a chunk that large. That is what left the cgroup
    without the memory to start the next worker process and killed the run with ray's
    "Failed to startup worker after retrying 5 times".

    The cap breaks that dependency: per-worker peak memory is the same on a whole-PDB
    input as on a small one, paid for with more, cheaper chunks.

    Never 0. A remainder that floor-divides away would otherwise dispatch a chunk per
    complex, since chunk_cost >= 0 holds immediately.
    """
    chunksize = remaining_cost // (8 * config.proc_n)
    cap = getattr(config, 'annotation_chunk_atom_cap', 0)
    if cap > 0:
        chunksize = min(chunksize, cap)
    return max(1, chunksize)


def resolve_annotation_refs(ready, chunk_of_ref, attempts_of_ref, config, get=None):
    """Resolve the refs ray.wait handed back, keeping the run alive through a failed worker start.

    Returns (outs, retry_chunks): the results of the chunks that ran, and the
    (chunk, attempts) pairs whose worker ray never managed to start and which may
    therefore go out again.

    Resolved one ref at a time rather than as a batch. A RaySystemError names one lease,
    and the batched ray.get this replaces threw away the results of every other ready
    chunk along with it.

    Only RaySystemError is retried, and the distinction matters: it means ray could not
    bring a worker process up, so the task never ran and nothing of it was inserted. A
    RayTaskError or a WorkerCrashedError means the task did run and may have committed
    part of its residues through remote_insertResidues, so handing the chunk out again
    would insert them twice - those keep propagating and still fail the run.

    The usual cause is a start that does not register with the raylet in time: every chunk
    starts a fresh process (max_calls=1) from an environment on NFS, and many at once make
    some of them too slow. Asking again later gets the chunk through, instead of losing the
    hours that came before the stage.

    This function never waits: the caller defers the returned chunks (see
    annotation_retry_backoff) and keeps dispatching meanwhile. 'get' is injectable so the retry
    policy can be exercised without ray.
    """
    if get is None:
        get = ray.get

    outs = []
    retry_chunks: list[tuple[list[str], int]] = []
    retry_limit = getattr(config, 'annotation_retry_limit', 3)

    for ref in ready:
        chunk = chunk_of_ref.pop(ref, None)
        attempts = attempts_of_ref.pop(ref, 0)
        try:
            outs.append(get(ref))
        except ray.exceptions.RaySystemError as err:
            if chunk is None or attempts >= retry_limit:
                config.errorlog.add_error(
                    f'Ray failed to start a worker for an annotation chunk and it will '
                    f'not be retried again (attempts: {attempts}, limit: {retry_limit}). '
                    f'Check the raylet logs for workers that did not register in time; '
                    f'ray_worker_register_timeout_seconds and ray_worker_startup_concurrency '
                    f'govern that. {err}'
                )
                raise
            if config.verbosity >= 1:
                config.logger.warning(
                    f'Ray failed to start a worker for an annotation chunk of '
                    f'{len(chunk)} complexes (attempt {attempts + 1} of {retry_limit}); '
                    f'retrying in {annotation_retry_backoff(attempts + 1):.0f} s. {err}'
                )
            retry_chunks.append((chunk, attempts + 1))

    return outs, retry_chunks


def paraAnnotate(config: Config, proteins, indel_analysis_follow_up=False):

    ta = time.time()
    times = []

    # new structure for paralell annotation: give each annotation process a pdb and dict of chain and structure information,
    # all chains without structure information shall go into the database as fully annotated structures, which are not aligned (yet)
    # these are unmapped chains, or protein interaction partners, their presence in the database is necesary for the computation of the structural neighborhood
    # a new structure-structure entry has to be created and has to be inserted into the database before the residue insertion
    # homooligomer information is not present for such cases, this information has to be updated, if the chain is mapped at a later iteration or run

    size_list: list[tuple[str, int]] = []

    structure_list = proteins.get_structure_list()
    # Returned for the run's "N structures in total got analyzed".
    n_structures = len(structure_list)

    complex_list: list[str] = proteins.get_complex_list()

    n_of_stored_complexes = 0
    n_of_comps = 0

    total_cost: int = 0

    for pdb_id in complex_list:
        if proteins.is_complex_stored(pdb_id):
            n_of_stored_complexes += 1
            continue
        #s: int = len(proteins.get_complex_chains(pdb_id, only_protein=True))
        ac: int = proteins.get_atom_count(pdb_id)
        if ac is None:
            config.errorlog.add_warning('Complex with None as atom count: %s' % pdb_id)
            ac = 0
        
        size_list.append((pdb_id,ac))
        total_cost += ac

        if config.verbosity >= 6:
            config.logger.info(f'PDB entry {pdb_id} added to size_list, {ac=}')
        n_of_comps += 1

    chunksize: int = annotation_chunksize(total_cost, config)

    if config.verbosity >= 2:
        config.logger.info(f'Starting structural analysis with {n_of_comps} complexes. {n_of_stored_complexes} complexes are already stored. Chunksize: {chunksize}, n_of_chain_thresh: {config.n_of_chain_thresh}')
        config.logger.info(f'Total amount in structure_list: {len(structure_list)}. Total cost: {total_cost:_}, Threads: {config.proc_n}')

    size_list = sorted(size_list, key=lambda x:x[1] ,reverse=True)

    anno_result_ids = []

    if parallel_db_access(config):
        ray_init(config, stop_existing = False)
        conf_dump = ray.put(config)
    else:
        conf_dump = None

    n_started = 0
    started_cost = 0
    current_chunk: list[str] = []
    chunk_cost = 0

    # The chunk behind every pending ObjectRef, so a chunk whose worker ray never
    # managed to start can be handed out again instead of ending the run. Entries are
    # dropped as soon as the ref resolves, so this holds at most proc_n chunks.
    chunk_of_ref: dict = {}
    # Resubmissions already spent on that chunk, carried across from the failed ref.
    attempts_of_ref: dict = {}
    # When each pending ref went out, for the stage's utilisation summary.
    dispatch_time_of_ref: dict = {}
    first_dispatch_at = None

    def dispatch(chunk: list[str], target_list: list, cost_of_chunk: int, attempts: int = 0) -> None:
        """Hand one chunk to a worker, or run it here when ray is not in play.

        cost_of_chunk is the chunk's whole cost, not the last complex's: started_cost
        is what the dynamic chunksize below subtracts from total_cost, and adding one
        complex per chunk left it barely moving over a whole run. A resubmission passes
        0 - that cost was already counted when the chunk first went out.
        """
        nonlocal n_started, started_cost, first_dispatch_at
        if parallel_db_access(config):
            ref = annotate_wrapper.remote(conf_dump, chunk)
            chunk_of_ref[ref] = chunk
            attempts_of_ref[ref] = attempts
            dispatch_time_of_ref[ref] = time.time()
            if first_dispatch_at is None:
                first_dispatch_at = dispatch_time_of_ref[ref]
            target_list.append(ref)
            n_started += 1
            started_cost += cost_of_chunk
        else:
            target_list.append(annotate(config, chunk))

    input_procession_counter = 0
    for pdb_id, ac in size_list:
        if config.verbosity >= 5:
            config.logger.info(f'Scheduling remote structural analysis: {pdb_id=} {ac:_=}')
        input_procession_counter += 1
        cost = ac
        if config.proc_n < 2:
            cost = 0

        current_chunk.append(pdb_id)

        chunk_cost += cost
        if chunk_cost >= chunksize:
            dispatch(current_chunk, anno_result_ids, chunk_cost)
            current_chunk = []
            chunk_cost = 0

        if n_started >= config.proc_n:
            break

    if config.proc_n < 2 and len(current_chunk) > 0:
        anno_result_ids.append(annotate(config, current_chunk))
        current_chunk = []
        chunk_cost = 0

    if config.verbosity >= 2:
        ta = add_to_times(times, ta, label = f"{n_started=} {input_procession_counter=}")

    max_comp_time_structure = None
    struct_comp_times = []

    total_computed = 0

    loop_counter = 0

    #gc.disable()

    total_times = []

    # Chunks whose worker failed to start, as (not_before, chunk, attempts). They wait out their
    # backoff here while the loop keeps dispatching and collecting; see annotation_retry_backoff.
    deferred: list[tuple[float, list[str], int]] = []
    start_failures = 0
    # Occupancy of the stage, for the heartbeat and the closing summary. Before these the stage
    # logged nothing between its first and its last line at verbosity 3, so a CPU drop in it
    # could only be seen on the machine, never in the log.
    stage_t0 = time.time()
    next_heartbeat = stage_t0 + ANNOTATION_HEARTBEAT_SECONDS
    busy_seconds = 0.0

    while True:
        loop_counter += 1
        chunksize: int = annotation_chunksize(total_cost - started_cost, config)  # dynamically adjust chunksize
        finished = 0

        not_ready = []
        if len(anno_result_ids) > 0:
            if config.verbosity >= 5:
                config.logger.info(f'Before wait, loop counter: {loop_counter} {n_started=} {input_procession_counter=} ({len(size_list)=})')

            if parallel_db_access(config):
                # Woken in time for the next deferred chunk even if no task returns meanwhile.
                timeout = None
                if deferred:
                    timeout = max(0.0, min(entry[0] for entry in deferred) - time.time())
                ready, not_ready = ray.wait(anno_result_ids, timeout = timeout)

                if config.verbosity >= 5:
                    config.logger.info(f'Wait happened: {len(ready)=} {len(not_ready)=}')

                returned_at = time.time()
                for ref in ready:
                    dispatched_at = dispatch_time_of_ref.pop(ref, None)
                    if dispatched_at is not None:
                        busy_seconds += returned_at - dispatched_at

                chunk_struct_outs, retry_chunks = resolve_annotation_refs(
                    ready, chunk_of_ref, attempts_of_ref, config)
                # Every chunk going back out had its slot freed when its worker failed, and the
                # refill below hands that slot to new work while the chunk waits.
                n_started -= len(retry_chunks)
                start_failures += len(retry_chunks)
                for chunk, attempts in retry_chunks:
                    deferred.append((returned_at + annotation_retry_backoff(attempts), chunk, attempts))
            else:
                chunk_struct_outs = anno_result_ids

            for anno_times, max_comp_time in chunk_struct_outs:
                n_started -= 1  # finished chunks free 1 cost
                finished += 1
                struct_comp_times.append(max_comp_time)
                total_times = aggregate_times(total_times, anno_times)
        elif deferred:
            # Nothing is running and everything left is waiting out a backoff: the one case in
            # which the driver has nothing better to do than wait.
            time.sleep(max(0.0, min(entry[0] for entry in deferred) - time.time()))

        new_anno_result_ids = []

        # Deferred chunks whose backoff is over go out before new work.
        due, deferred = take_due_retries(deferred, time.time())
        for _not_before, chunk, attempts in due:
            dispatch(chunk, new_anno_result_ids, 0, attempts = attempts)

        for pdb_id, ac in size_list[input_procession_counter:]:
            input_procession_counter += 1
            cost = ac
            if config.proc_n < 2:
                cost = 0
            current_chunk.append(pdb_id)
            chunk_cost += cost
            if chunk_cost >= chunksize:
                dispatch(current_chunk, new_anno_result_ids, chunk_cost)
                current_chunk = []
                chunk_cost = 0
            if n_started >= config.proc_n:
                break

        if (input_procession_counter >= len(size_list)) and (len(current_chunk) > 0):
            dispatch(current_chunk, new_anno_result_ids, chunk_cost)
            current_chunk = []
            chunk_cost = 0

        anno_result_ids = new_anno_result_ids + not_ready

        if finished > 0:
            total_computed += finished
            if config.verbosity >= 5:
                config.logger.info(f'Newly finished structural analysis of {finished}. Total: {total_computed} Current package: {len(anno_result_ids)}, Amount of new started processes: {len(new_anno_result_ids)} Amount of pending processes: {len(not_ready)}')
                config.logger.info(f'RAM memory % used: {psutil.virtual_memory()[2]}')

        if config.verbosity >= 2 and time.time() >= next_heartbeat:
            next_heartbeat = time.time() + ANNOTATION_HEARTBEAT_SECONDS
            config.logger.info(
                f'[paraAnnotate] t={time.time() - stage_t0:.0f}s in_flight={len(anno_result_ids)}/{config.proc_n} '
                f'finished={total_computed} complexes_queued={max(0, len(size_list) - input_procession_counter)} '
                f'deferred={len(deferred)} start_failures={start_failures}')

        if (len(anno_result_ids) == 0 and input_procession_counter >= len(size_list)
                and not deferred):
            break

    if config.verbosity >= 2 and first_dispatch_at is not None:
        # Share of the cores the stage kept busy between its first dispatch and its last
        # return - the figure a CPU drop shows up in.
        wall = max(time.time() - first_dispatch_at, 1e-9)
        config.logger.info(
            f'[paraAnnotate] {total_computed} chunks over {wall:.0f}s, core utilisation '
            f'{100.0 * busy_seconds / (wall * max(1, config.proc_n)):.1f}% of {config.proc_n}, '
            f'{start_failures} failed worker starts retried')

    if config.verbosity >= 2:
        times.append(total_times)
        if len(struct_comp_times) > 0:
            max_comp_time_structure = sorted(struct_comp_times, key=lambda x:x[1], reverse=True)[0]
        ta = add_to_times(times, ta, label = f'Longest computation for: {max_comp_time_structure=}.')

    del conf_dump

    if config.verbosity >= 5:
        try:
            times_stat_file = f'{config.temp_folder}/../struct_wise_times.tsv'
            config.logger.info(f'Writing struct wise times to: {times_stat_file}')
            with open(times_stat_file, 'w') as f:
                f.write('\n'.join(f'{structure_id}\t{comp_time}' for structure_id, comp_time in struct_comp_times))
        except OSError:
            pass

    #insertComplexes(proteins, config)

    if config.verbosity >= 2:
        ta = add_to_times(times, ta, label = 'insertComplexes')
        print_times(times, label = 'paraAnnotate', logger=config.logger)

    classification(proteins, config, None)

    if not indel_analysis_follow_up:
        if config.verbosity >= 3:
            config.logger.info('Proteins object semi deconstruction')
        proteins.semi_deconstruct()

    gc.collect()
        
    return n_structures


# Return True, if the template is not good
def weakCriteria(seq, res, rel_aln_len, seq_thresh, res_thresh, rel_aln_len_thresh):

    if float(seq) <= 1.0:
        seq = float(seq) * 100.0
    if float(seq) < seq_thresh:
        return True
    if float(res) > res_thresh:
        return True
    if float(rel_aln_len) < rel_aln_len_thresh:
        return True
    return False


# template-structure: [pdb_id,seq_id,chain,aln_length,resolution,ligands,r-value,templateSelectionScore]


def good(structure, seq_threshold, resolution_threshold, cov_threshold):
    seq_id = structure['Seq_Id']
    resolution = structure['Resolution']
    cov = structure['Coverage']
    if weakCriteria(seq_id, resolution, cov, seq_threshold, resolution_threshold, cov_threshold):
        return False
    return True

