import re
import time
import numpy as np
from Bio import Align

from structman.base_utils import residue_consts
from structman.base_utils.config_class import Config


def toOne(res_name: bytes, only_natural: bool = False) -> bytes:
    if only_natural:
        if res_name in residue_consts.BIN_AA_TO_ONE:
            return residue_consts.BIN_AA_TO_ONE[res_name]
        # if res_name in residue_consts.NUCLEOTIDE_TO_ONE:
        #    return residue_consts.NUCLEOTIDE_TO_ONE[res_name]
        return b'.'
    if res_name in residue_consts.BIN_THREE_TO_ONE:
        return residue_consts.BIN_THREE_TO_ONE[res_name][0:1]
    elif res_name in residue_consts.BIN_NUCLEOTIDE_TO_ONE:
        return residue_consts.BIN_NUCLEOTIDE_TO_ONE[res_name]
    else:
        return b'X'


def consecutive(last_residue, res_nr):
    if last_residue is None:
        return True
    try:
        a = int(last_residue)
        b = int(res_nr)
    except:  # insertion codes
        return True
    return (b - a) == 1

# called by serializedPipeline, sdsc.structure


def createTemplateFasta(
        lines: list[bytes],
        template_name: str,
        chain: bytes,
        config,
        onlySeqResMap: bool = False,
        seqAndMap: bool = False,
        for_modeller: bool = False,
        could_be_empty: bool = False,
        rare_residues: set[bytes] | None = None):
    
    if rare_residues is None:
        rare_residues = set()
        
    seq: str = ""
    seq_res_map: list[bytes | int] = []
    used_res: set[int | bytes] = set()
    last_residue: int | bytes | None = None
    first_residue: int | bytes | None = None
    res_atom_count: int = 0
    dotted_res_name: bytes | None = None

    for line in lines:
        try:
            record_name: bytes = line[0:6].rstrip()
        except TypeError:
            config.errorlog.add_error(f'Error in createTemplateFasta: {line=}\n{lines=}')
            return

        if record_name.count(b'ATOM') > 0 and record_name != b'ATOM':  # 100k atom bug fix
            record_name = b'ATOM'
        atom_name: bytes = line[12:16].strip()
        # ignore hydrogen
        if atom_name[0:1] in (b'H', b'D', b''):
            continue
        res_name: bytes = line[17:20].strip()
        if len(line) > 21:
            chain_id: bytes = line[21:22]
            if chain_id == b' ':
                chain_id = chain

            res_nr: bytes = line[22:27].strip()  # this includes the insertion code

            if record_name == b'SEQRES':
                for tlc in line[19:].split():
                    tlc = tlc.strip()
                    if len(tlc) != 3:
                        continue
                    if tlc not in residue_consts.BIN_THREE_TO_ONE:
                        rare_residues.add(tlc)

            if chain != chain_id:
                continue

            if record_name == b"ATOM" or record_name == b'HETATM':
                if record_name == b'HETATM':
                    last_residue = res_nr
                    if (res_name not in residue_consts.BIN_THREE_TO_ONE) and (res_name not in rare_residues) and (res_name not in residue_consts.BIN_METAL_ATOMS):
                        continue
                if for_modeller:
                    if res_nr not in used_res:
                        if len(seq) > 0:
                            last_res: str = seq[-1]
                            if last_res != '-' and last_res != '.':
                                if residue_consts.CORRECT_COUNT[last_res] > res_atom_count:
                                    
                                    seq += '-'
                                elif residue_consts.CORRECT_COUNT[last_res] < res_atom_count:
                                    seq = f'{seq[:-1]}.'
                            res_atom_count: int = 0
                        if record_name == b"ATOM":
                            aa = toOne(res_name, only_natural=True).decode('ascii')
                        else:
                            #aa = '.'
                            aa = ''
                            dotted_res_name = res_name

                        res_atom_count += 1
                        # if consecutive(last_residue,res_nr):
                        seq = seq + aa
                        # else:
                        #    seq += '-%s' % aa
                        try:
                            seq_res_map.append(int(res_nr))
                        except:
                            seq_res_map.append(res_nr)
                        used_res.add(res_nr)
                        last_residue = res_nr
                        if first_residue is None:
                            first_residue = res_nr
                    elif atom_name != b'OXT':
                        res_atom_count += 1
                else:
                    if res_nr not in used_res:
                        aa = toOne(res_name).decode('ascii')
                        if aa not in residue_consts.ONE_TO_THREE:
                            aa = 'X'
                        seq = seq + aa
                        try:
                            seq_res_map.append(int(res_nr))
                        except:
                            seq_res_map.append(res_nr)
                        used_res.add(res_nr)
                        last_residue = res_nr
                        if first_residue is None:
                            first_residue = res_nr

    if for_modeller:
        if len(seq) > 0:
            last_res: str = seq[-1]
            if last_res != '-' and last_res != '.':
                if residue_consts.CORRECT_COUNT[last_res] > res_atom_count:
                    seq += '-'
                elif residue_consts.CORRECT_COUNT[last_res] < res_atom_count:
                    seq = f'{seq[:-1]}.'
            elif last_res == '.' and dotted_res_name in residue_consts.BIN_AA_TO_ONE:
                if residue_consts.CORRECT_COUNT[toOne(dotted_res_name, only_natural=True).decode('ascii')] == res_atom_count: #this happens, when the last residue is declared as HETATM, but fulfills all criteria for a natural residue
                    seq = f'{seq[:-1]}?'

    if len(seq_res_map) == 0 and not could_be_empty:
        page = b"\n".join(lines).decode("ascii")
        config.errorlog.add_warning(f'Warning: seq_res_map empty: {template_name} {chain}:\n{page}')

    if onlySeqResMap:
        return seq_res_map, last_residue, first_residue
    if seqAndMap:
        return seq_res_map, seq, last_residue, first_residue

    page = ">" + template_name + "\n" + seq

    template_fasta = "tmp.%s.fasta" % template_name
    f = open(template_fasta, "wb")
    f.write(page)
    f.close()

    return (template_fasta, seq_res_map)


def mutate_aligned_sequence(aligned_seq, pos, new_aa):
    aligned_seq_pos = 0
    seq_pos = 0
    for aa in aligned_seq:
        aligned_seq_pos += 1
        if aa != '-':
            seq_pos += 1
        if seq_pos == pos:
            pos_to_change = aligned_seq_pos - 1
            break

    mutated_aligned_seq = f'{aligned_seq[:pos_to_change]}{new_aa}{aligned_seq[(pos_to_change+1):]}'
    return mutated_aligned_seq

# gets also called by serializedPipeline
def getSubPos(config: Config,
              u_ac: str,
              target_aligned_sequence: str,
              template_aligned_sequence: str,
              seq_res_map: list[int | bytes],
              ignore_gaps: bool = False,
              lock=None
              ) -> tuple[np.ndarray, np.ndarray]:
    """The alignment in both directions.

    sub_infos is indexed by protein position (1-based, slot 0 unused) and holds the residue
    contig the position is aligned to, or -1. backmap is its inverse: indexed by residue
    contig (1-based, the row space of Parse_Data, Residue_Data and the interface keys
    (contig << 32) | contig_b; slot 0 unused), holding the aligned protein position or -1.
    align() turns the backmap's positions into Position db ids, and the interface
    aggregation reads it as backmap[contig].
    """
    target_aligned_sequence = target_aligned_sequence.replace("\n", "")
    template_aligned_sequence = template_aligned_sequence.replace("\n", "")

    backmap = np.full(len(seq_res_map) + 1, -1, dtype=np.int32)

    align_map: list[None | tuple[tuple[int | bytes, str, int], str]] = [None]
    n = 0
    tar_n = 0
    tem_n = 0

    aalist = []
    for char in target_aligned_sequence:
        tem_char = template_aligned_sequence[n]
        n += 1
        if tem_char != '-':
            tem_n += 1
        if char != '-':
            tar_n += 1
            aalist.append(char)
            if tem_char == '-':
                align_map.append(((None, '-', -1), char))
            else:
                if tem_n - 1 >= len(seq_res_map):
                    return ("Seq_res_map too short: %s, %s, %s" % (u_ac, tem_n, len(seq_res_map)))
                #seqres = seq_res_map[tem_n - 1]
                align_map.append(((seq_res_map[tem_n - 1], tem_char, tem_n), char))
                backmap[tem_n] = tar_n


    error_count = 0
    error_example = None
    sub_infos: list[int] = [-1] * len(align_map)

    for aa_pos, aa in enumerate(aalist):
        target_pos = aa_pos + 1
        
        sub_info = align_map[target_pos][0][2]

        if align_map[target_pos][1] != aa:

            if aa != '?':
                if not (aa == 'U' and align_map[target_pos][1] == 'C'):
                    if not (aa == 'O' and align_map[target_pos][1] == 'K'):
                        if not (aa == 'J' and align_map[target_pos][1] == 'I'):
                            error_count += 1
                            if error_example is None:
                                error_example = f'Amino acid of Mutation does not match with amino acid in the query protein: {u_ac}; {align_map[target_pos][1]}{target_pos} (found)'
                            

        if ignore_gaps and sub_info[0] is None:
            continue
        sub_infos[target_pos] = sub_info

    if error_count > 0:
        config.errorlog.add_warning(f'{error_count} number of warnings happed during getSubPos, representing warning message:\n{error_example}', lock=lock)

    # Residue numbers within one protein or template, so int32 is far more than
    # enough for both.
    sub_infos = np.array(sub_infos, dtype=np.int32)

    return (sub_infos, backmap)


# called by serializedPipeline.align
def backmap_to_position_ids(backmap: np.ndarray, pos_db_ids: np.ndarray) -> np.ndarray:
    """getSubPos' backmap with the protein positions replaced by their Position db ids.

    Still indexed by residue contig: the interface aggregation reads it as
    db_backmap[contig]. pos_db_ids carries a -1 sentinel at index 0; its real ids start
    at 1, matching the 1-based positions. Two kinds of entry have no position to point
    at and are folded onto that sentinel, so they come out as the -1 the aggregation
    side tests for:
      - backmap holds -1 where a residue aligns to a gap (and in slot 0), and a raw -1
        index would wrap onto the last position instead of reaching the sentinel.
      - a protein only has Position objects up to its highest requested position, so
        residues past that have no id.
    Position db ids stay below 2**31.
    """
    position_indices = np.where(backmap < 0, 0, backmap)
    position_indices[position_indices >= len(pos_db_ids)] = 0
    return pos_db_ids[position_indices].astype(np.int32, copy = False)


def getCovSI(full_length, target_seq, template_seq, count_gaps = False):
    if not count_gaps:
        target_length = len(target_seq.replace("-", ""))
        template_length = float((target_length - template_seq.count("-")))
    else:
        target_length = len(target_seq)
        template_length = len(template_seq)
    
    if template_length <= 0.:
        return None, None
    aln_length = template_length / float(full_length)
    i = 0
    identical = 0
    for res_a in target_seq:
        if i == len(template_seq):
            print(target_seq + '\n')
            print(template_seq)
        if template_seq[i] == res_a:
            identical += 1
        i += 1
    seq_id = float(identical) / template_length

    return (aln_length, seq_id)

def init_bp_aligner_class(open_gap_score = -10.0, extend_gap_score = -0.5, penalize_end_gaps = False):
    aligner = Align.PairwiseAligner()
    aligner.mode = 'global'
    aligner.substitution_matrix = Align.substitution_matrices.load("BLOSUM62")
    aligner.open_gap_score = open_gap_score
    aligner.extend_gap_score = extend_gap_score
    if not penalize_end_gaps:
        aligner.target_end_gap_score = 0.0
        aligner.query_end_gap_score = 0.0
    return aligner


# call_biopython_alignment reads these as their parent residues on both sides.
_RARE_RESIDUE_TABLE = str.maketrans('UOJ', 'CKI')


def compose_structural_mapping(
        target_seq: str,
        template_seq: str,
        qm_map: np.ndarray,
        q_contigs: np.ndarray,
        t_contigs: np.ndarray):
    """The protein mapped onto a template through its query model (foldseek.lolalign_stage).

    qm_map is the protein's mapping onto the query model in the layout of sub_infos;
    q_contigs/t_contigs are the aligned contigs of query model and template. Returns
    (coverage, seq_id, sub_infos, backmap) as alignBioPython does, or None if nothing maps.

    Coverage and identity: see mapping_statistics.
    """
    size = max(int(qm_map.max(initial = 0)), int(q_contigs.max(initial = 0))) + 1
    qm_to_template = np.full(size, -1, dtype = np.int32)
    qm_to_template[q_contigs] = t_contigs

    sub_infos = np.full(len(target_seq) + 1, -1, dtype = np.int32)
    mapped = qm_map > 0
    sub_infos[mapped] = qm_to_template[qm_map[mapped]]
    return mapping_statistics(target_seq, template_seq, sub_infos)


def mapping_statistics(target_seq: str, template_seq: str, sub_infos: np.ndarray):
    """(coverage, seq_id, sub_infos, backmap) of a mapping of the protein onto a template, as
    alignBioPython reports them; None if nothing maps or the mapping is not collinear.

    Coverage and identity are what getCovSI computes on the gapped strings of BPalign:
    coverage = aligned pairs / alignment columns, which is pairs / (len(target) + len(template)
    - pairs) whatever the order of the unaligned columns, and identity = identical pairs / pairs.
    """
    positions = np.flatnonzero(sub_infos > 0)
    n_pairs = len(positions)
    if n_pairs == 0:
        return None
    contigs = sub_infos[positions]
    if np.any(np.diff(contigs) <= 0) or contigs[-1] > len(template_seq):
        return None

    backmap = np.full(len(template_seq) + 1, -1, dtype = np.int32)
    backmap[contigs] = positions

    target_codes = np.frombuffer(target_seq.translate(_RARE_RESIDUE_TABLE).encode('ascii', 'replace'), dtype = np.uint8)
    template_codes = np.frombuffer(template_seq.translate(_RARE_RESIDUE_TABLE).encode('ascii', 'replace'), dtype = np.uint8)
    identical = int((target_codes[positions - 1] == template_codes[contigs - 1]).sum())

    seq_id = identical / n_pairs
    coverage = n_pairs / (len(target_seq) + len(template_seq) - n_pairs)
    return coverage, seq_id, sub_infos, backmap


# Per substitution matrix alphabet: the characters the aligner rejects.
_FOREIGN_LETTERS: dict[str, re.Pattern] = {}


def _alignable(seq: str, alphabet: str | None) -> str:
    """seq with the rare residues as their parents and every letter the aligner rejects as X."""
    seq = seq.upper().translate(_RARE_RESIDUE_TABLE)
    if alphabet is None:
        return seq
    pattern = _FOREIGN_LETTERS.get(alphabet)
    if pattern is None:
        pattern = re.compile(f'[^{re.escape(alphabet)}]')
        _FOREIGN_LETTERS[alphabet] = pattern
    return pattern.sub('X', seq)


def call_biopython_alignment(target_seq, template_seq, aligner_class = None):
    if aligner_class is None:
        aligner_class = init_bp_aligner_class()
    matrix = aligner_class.substitution_matrix
    alphabet = ''.join(matrix.alphabet) if matrix is not None else None
    target_seq = _alignable(target_seq, alphabet)
    template_seq = _alignable(template_seq, alphabet)
    alignments = aligner_class.align(target_seq, template_seq)
    target_aligned_sequence, template_aligned_sequence = alignments[0][0:2]
    return target_aligned_sequence, template_aligned_sequence

def BPalign(
        config: Config,
        u_ac: str,
        target_seq: str,
        template_seq: str,
        seq_res_map: list[bytes | int],
        ignore_gaps: bool =False,
        lock=None,
        aligner_class = None):
    #target_seq = target_seq.replace('U', 'C').replace('O', 'K').replace('J', 'I')
    if config.verbosity >= 8:
        print('Aligning:')
        print(target_seq)
        print(template_seq)
    try:
        align_out = call_biopython_alignment(target_seq, template_seq, aligner_class = aligner_class)
    except:
        return 'Alignment failed, %s:\n%s\n%s\n' % (u_ac, target_seq, template_seq)
    if len(align_out) > 0:
        (target_aligned_sequence, template_aligned_sequence) = align_out

    elif template_seq.count('XXX') > 0:
        return split_alignment(config, u_ac, target_seq, template_seq, seq_res_map, ignore_gaps=ignore_gaps, lock=lock, aligner_class = aligner_class)

    else:
        if config.verbosity >= 4:
            print('Alignment failed')
        return 'Alignment produced no Output, %s:\n%s\n%s\n' % (u_ac, target_seq, template_seq)

    sub_infos, backmap = getSubPos(config, u_ac, target_aligned_sequence, template_aligned_sequence, seq_res_map, ignore_gaps=ignore_gaps, lock=lock)

    return (target_aligned_sequence, template_aligned_sequence, sub_infos, backmap)

def find_unknown_portions(sequence):

    found_unknown_portion = False
    unknown_portions = []

    for pos, char in enumerate(sequence):
        if char == 'X':
            if not found_unknown_portion:
                found_unknown_portion = True
                portion_start = pos
        else:
            if found_unknown_portion:
                found_unknown_portion = False
                portion_end = pos
                unknown_portions.append([portion_start,portion_end])

    if found_unknown_portion:
        unknown_portions.append([portion_start, pos + 1])
    return unknown_portions

def split_sequence(unknown_portions, seq):
    min_length = 10
    sub_sequences = []
    for portion_number, (left, right) in enumerate(unknown_portions):
        if left == 0: #look at the left side of the unknown_portion
            continue
        r = left # the right side of the subsequence ends on the left side of the unknown_portion 
        if portion_number == 0: #the left side of the subsequence is the right side of the last portion or the beginning of the raw sequence
            l = 0
        else:
            l = unknown_portions[portion_number -1][1]

        if (r - l) >= 10: #if the subsequence is long enough, add it to list
            sub_sequences.append(seq[l:r])
        else: # if not, add to unknown_portion
            unknown_portions[portion_number][0] -= (r - l)

            if portion_number > 0:
                if unknown_portions[portion_number - 1][1] == unknown_portions[portion_number][0]:
                    unknown_portions[portion_number][0] = unknown_portions[portion_number - 1][0]
                    unknown_portions[portion_number - 1][1] = None
                    unknown_portions[portion_number - 1][0] = None

    if unknown_portions[-1][1] != len(seq):
        if (len(seq) - unknown_portions[-1][1]) >= 10:
            sub_sequences.append(seq[unknown_portions[-1][1]:])
        else:
            unknown_portions[-1][1] = len(seq)


    new_unknown_portions = []
    for portion in unknown_portions:
        if portion[0] is not None:
            new_unknown_portions.append(portion)

    return new_unknown_portions, sub_sequences

def fuse_sequences(seq_a, seq_b):
    if seq_a is None:
        return seq_b
    fused_seq = ''

    for pos, char_a in enumerate(seq_a):
        if char_a == '-':
            fused_seq += seq_b[pos]
        else:
            fused_seq += seq_a

    return fused_seq


def split_alignment(config, u_ac, target_seq, template_seq, seq_res_map, ignore_gaps=False, lock=None, aligner_class = None):
    unknown_portions = find_unknown_portions(template_seq)

    unknown_portions, sub_sequences = split_sequence(unknown_portions, template_seq)

    fused_template_sequence = None

    for pos, sub_seq in enumerate(sub_sequences):
        align_out = call_biopython_alignment(target_seq, sub_seq, aligner_class = aligner_class)

        if len(align_out) > 0:
            (target_aligned_sequence, template_aligned_sequence) = align_out

        else:
            if config.verbosity >= 4:
                print('Alignment failed')
            return 'Alignment produced no Output (after splitting), %s:\n%s\n%s\n' % (u_ac, target_seq, template_seq)

        if (pos == 0) and (unknown_portions[0][0] == 0): #for the first partial alignment, if we have a left terminal unknown portion: reinsert the portion into the partial alignment
            portion = template_seq[unknown_portions[0][1]:unknown_portions[0][0]]
            if template_aligned_sequence[:len(portion)].count('-') != len(portion): #we need a gap at least as large as the unknown portion
                return 'Split alignment error %s: cannot reinsert, %s into \n %s' % (u_ac, portion, template_aligned_sequence)
            for c_pos, char in enumerate(template_aligned_sequence):
                if char != '-':
                    first_non_gap = c_pos
                    break
            template_aligned_sequence = '%s%s%s' % (template_aligned_sequence[:(first_non_gap - len(portion))], portion, template_aligned_sequence[first_non_gap:])
            del unknown_portions[0]
        elif pos > 0: 
            portion = template_seq[unknown_portions[pos - 1][1]:unknown_portions[pos - 1][0]]
            for c_pos, char in enumerate(template_aligned_sequence):
                if char != '-':
                    first_non_gap = c_pos
                    break
            minimal_gap_size = (len(template_aligned_sequence) - first_non_gap) + len(portion)
            if fused_template_sequence[-minimal_gap_size:].count('-') != minimal_gap_size: #we need a gap at least as large as the unknown portion + the rest of the sub alignment
                return 'Split alignment error %s: cannot reinsert, %s and %s into \n %s' % (u_ac, portion, template_aligned_sequence, fused_template_sequence)
            template_aligned_sequence = '%s%s%s' % (template_aligned_sequence[:(first_non_gap - len(portion))], portion, template_aligned_sequence[first_non_gap:])

        fused_template_sequence = fuse_sequences(fused_template_sequence, template_aligned_sequence)

    template_aligned_sequence = fused_template_sequence

    sub_infos, backmap = getSubPos(config, u_ac, target_aligned_sequence, template_aligned_sequence, seq_res_map, ignore_gaps=ignore_gaps, lock=lock)

    return (target_aligned_sequence, template_aligned_sequence, sub_infos, backmap)

# truncates aseq by looking at terminal gaps of bseq
# called by modelling
def truncateSequences(aseq, bseq, flank_buffer = 0, remap_positions = None):
    aseq = aseq.replace("\n", "")
    bseq = bseq.replace("\n", "")
    full = len(bseq)
    bseq = bseq.lstrip("-")
    left = full - len(bseq)

    buffered_left = max([left-flank_buffer, 0])
    bseq = '-'*(left-buffered_left) + bseq

    bseq = bseq.rstrip("-")
    right = full - buffered_left - len(bseq)

    buffered_right = max([right-flank_buffer, 0])
    bseq = bseq + '-'*(right-buffered_right)

    aseq = aseq[buffered_left:(len(aseq) - buffered_right)]
    bseq = bseq

    if remap_positions is None:
        return (aseq, bseq, buffered_left)
    else:

        sav_positions, insertion_positions,  deletion_flanks = remap_positions

        if sav_positions is None:
            remapped_sav_positions = None
        else:
            remapped_sav_positions = []
            for sav_pos in sav_positions:
                remapped_sav_positions.append(sav_pos - buffered_left)
        
        if insertion_positions is None:
            remapped_insertion_positions = None
        else:
            remapped_insertion_positions = []
            for ins in insertion_positions:
                r_ins = []
                for ins_pos in ins:
                    r_ins.append(ins_pos - buffered_left)
                remapped_insertion_positions.append(r_ins)

        if deletion_flanks is None:
            remapped_deletion_flanks = None
        else:
            remapped_deletion_flanks = []
            for lf, rf in deletion_flanks:
                if lf is None:
                    rlf = None
                else:
                    rlf = lf - buffered_left
                if rf is None:
                    rrf = None
                else:
                    rrf = rf - buffered_left
                remapped_deletion_flanks.append((rlf, rrf))

        remapped_positions = [remapped_sav_positions, remapped_insertion_positions, remapped_deletion_flanks]

        return aseq, bseq, buffered_left, remapped_positions


def createAlignmentPir(target_name, target_aligned_sequence, template_name, template_aligned_sequence, chain, startres, endres, outfile=''):
    page = ">P1;%s\nsequence:%s:::::::0.00: 0.00\n%s*\n>P1;%s\nstructureX:%s:%s:%s:%s:%s:::-1.00:-1.00\n%s*" % (target_name, target_name, target_aligned_sequence, template_name, template_name, startres, chain, endres, chain, template_aligned_sequence)
    return page


# called by serializedPipeline
def alignBioPython(config, target_name, wildtype_sequence, template_name, template_page, chain, seq_info=None, ignore_gaps=False, lock=None, rare_residues=None, aligner_class = None):
    # preparing the alignment of the target and the template, by:
    t0 = time.time()
    if seq_info is None:
        (seq_res_map, template_seq, last_residue, first_residue) = createTemplateFasta(template_page, template_name, chain.encode('ascii'), config, seqAndMap=True, rare_residues=rare_residues)

        if len(seq_res_map) == 0:
            return 'Unable to create template fasta %s %s %s' % (target_name, template_name, chain)
    else:
        seq_res_map, template_seq = seq_info
        first_residue = None
        last_residue = None
    startres = seq_res_map[0]
    endres = seq_res_map[-1]

    t1 = time.time()
    align_out = BPalign(config, target_name, wildtype_sequence, template_seq, seq_res_map, ignore_gaps=ignore_gaps, lock=lock, aligner_class = aligner_class)

    if isinstance(align_out, str):
        return align_out

    (target_aligned_sequence, template_aligned_sequence, sub_infos, backmap) = align_out
    t2 = time.time()
    # write the alignment into the pir format, which can be used by the modeller
    (truncated_target_sequence, truncated_template_sequence, _) = truncateSequences(target_aligned_sequence, template_aligned_sequence)
    t3 = time.time()
    (aln_length, seq_id) = getCovSI(len(target_aligned_sequence), truncated_target_sequence, truncated_template_sequence)
    t4 = time.time()
    alignment_pir = createAlignmentPir(target_name, target_aligned_sequence, template_name, template_aligned_sequence, chain, startres, endres)
    t5 = time.time()

    times = [t1 - t0, t2 - t1, t3 - t2, t4 - t3, t5 - t4]
    return (aln_length, seq_id, sub_infos, backmap, alignment_pir, times, last_residue, first_residue)
