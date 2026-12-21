"""
Motif helper functions used by build_motif_db_4.py and build_motif_db_1_2.py.

Motifs are numpy arrays of shape (motif length, 4), with base probabilities
in A, C, G, T(U) order.

"""

import os
from collections import defaultdict, OrderedDict

import numpy as np


################################################################################

def read_in_meme_motifs(meme_file):
    """
    Read in MEME motif file.

    Returns ordered dictionary:
    motif_id -> probability matrix (positions x ACGT)

    >>> import tempfile
    >>> meme_file = os.path.join(tempfile.mkdtemp(), "m.meme")
    >>> _ = open(meme_file, "w").write(chr(10).join(["MEME version 5", "", "MOTIF m1 RBP1",
    ...     "letter-probability matrix: alength= 4 w= 2", " 1 0 0 0", " 0.25 0.25 0.25 0.25"]))
    >>> motifs_dic = read_in_meme_motifs(meme_file)
    >>> list(motifs_dic), motifs_dic["m1"].shape
    (['m1'], (2, 4))

    """
    assert os.path.exists(meme_file), "MEME file \"%s\" not found" %(meme_file)

    rows_dic = OrderedDict()
    motif_id = None

    with open(meme_file) as f:
        for line in f:
            cols = line.split()
            if line.startswith("MOTIF"):
                motif_id = cols[1]
                rows_dic[motif_id] = []
            elif motif_id and len(cols) == 4:
                try:
                    rows_dic[motif_id].append([float(x) for x in cols])
                except ValueError:
                    pass

    return OrderedDict((motif_id, np.array(rows)) for motif_id, rows in rows_dic.items())


################################################################################

IUPAC_PAIRS_DIC = {"AC": "M", "AG": "R", "AT": "W", "CG": "S", "CT": "Y", "GT": "K"}


def get_motif_consensus(motif_arr):
    """
    Get consensus string (RNA letters) of motif. Per position:
    base with >= 60%, IUPAC code of the two most likely bases if together
    >= 75%, B/D/H/V if one base < 5%, else N.

    >>> get_motif_consensus(np.eye(4))
    'ACGU'
    >>> get_motif_consensus(np.array([[.5, .5, 0, 0], [.25, .25, .25, .25], [.4, .3, .29, .01]]))
    'MNV'

    """
    consensus = ""

    for probs in motif_arr:
        order = np.argsort(-probs)
        if probs[order[0]] >= .6:
            consensus += "ACGU"[order[0]]
        elif probs[order[0]] + probs[order[1]] >= .75:
            consensus += IUPAC_PAIRS_DIC["".join(sorted("ACGT"[i] for i in order[:2]))]
        elif probs[order[3]] < .05:
            consensus += "BDHV"[order[3]]
        else:
            consensus += "N"

    return consensus


################################################################################

def get_motif_ic(motif_arr):
    """
    Get information content (bits) of each motif position.

    >>> get_motif_ic(np.array([[1, 0, 0, 0], [.25, .25, .25, .25]])).round(3).tolist()
    [2.0, 0.0]

    """
    clipped_arr = np.clip(motif_arr, 1e-9, 1)
    return 2 + (clipped_arr * np.log2(clipped_arr)).sum(1)


################################################################################

def trim_motif(motif_arr, min_ic=.2):
    """
    Remove uninformative positions (information content < min_ic) at both
    motif ends. Returns empty matrix if no position is informative.

    >>> trim_motif(np.array([[.25] * 4, [1, 0, 0, 0], [0, 1, 0, 0], [.25] * 4])).tolist()
    [[1.0, 0.0, 0.0, 0.0], [0.0, 1.0, 0.0, 0.0]]
    >>> trim_motif(np.array([[.25] * 4])).shape
    (0, 4)

    """
    informative_idx = np.flatnonzero(get_motif_ic(motif_arr) >= min_ic)

    if not len(informative_idx):
        return motif_arr[:0]

    return motif_arr[informative_idx[0]:informative_idx[-1] + 1]


################################################################################

def get_motif_similarity(motif_arr1, motif_arr2, min_overlap=4):
    """
    Get motif similarity: score of best ungapped alignment, information content
    weighted, 1 = same motif, ~0 = unrelated motifs. Alignments must overlap by
    min_overlap positions (or the length of the shorter motif).

    >>> motif_arr = np.eye(4)[[0, 1, 2, 3, 0, 1]]  # ACGTAC
    >>> round(float(get_motif_similarity(motif_arr, motif_arr)), 3)
    1.0
    >>> round(float(get_motif_similarity(motif_arr, np.eye(4)[[2, 3, 0, 1]])), 3)  # GTAC part of ACGTAC
    1.0
    >>> bool(get_motif_similarity(np.eye(4)[[0, 0, 0, 0]], np.eye(4)[[3, 3, 3, 3]]) < 0)  # AAAA vs. UUUU
    True

    """
    best_score = -1
    ic_arr1 = get_motif_ic(motif_arr1)
    ic_arr2 = get_motif_ic(motif_arr2)
    len1, len2 = len(motif_arr1), len(motif_arr2)

    for offset in range(-(len2 - 1), len1):
        start, end = max(0, offset), min(len1, offset + len2)
        if end - start < min(min_overlap, len1, len2):
            continue
        # Per position similarity (1 - total variation distance), and mean information content.
        pos_sim_arr = 1 - np.abs(motif_arr1[start:end] - motif_arr2[start-offset:end-offset]).sum(1) / 2
        pos_ic_arr = (ic_arr1[start:end] + ic_arr2[start-offset:end-offset]) / 2
        score = (pos_ic_arr * (pos_sim_arr - .35) / .65).sum() / min(ic_arr1.sum(), ic_arr2.sum())
        best_score = max(best_score, score)

    return best_score


################################################################################

def make_fimo_check(content_dir, max_pval):
    """
    Get fimo_check(motif_arr) function, which returns:
    (p-value of best possible match (worst over the 3 nucleotide frequency
    files of RBPBench), lowest expected share of motif instances passing
    max_pval (FIMO scoring: nsites 20, pseudocount 0.1)).

    content_dir: rbpbench/content folder (with fimo_nt_freqs.*.txt files).

    >>> content_dir = os.path.join(os.path.dirname(os.path.abspath(__file__)), "..", "rbpbench", "content")
    >>> fimo_check = make_fimo_check(content_dir, 0.0005)
    >>> best_pval, recall = fimo_check(np.eye(4)[[0, 1, 2, 3, 0, 1, 2, 3]])  # ACGTACGT
    >>> bool(best_pval < 0.0005), float(recall)
    (True, 1.0)
    >>> best_pval, recall = fimo_check(np.eye(4)[[0, 0, 0]])  # AAA, too short
    >>> bool(best_pval > 0.0005), float(recall)
    (True, 0.0)

    """
    bg_freqs_list = []
    for freqs_file in ("fimo_nt_freqs.ensembl_mpt.txt", "fimo_nt_freqs.ensembl_mpt_with_introns.txt", "fimo_nt_freqs.uniform.txt"):
        with open(os.path.join(content_dir, freqs_file)) as f:
            bg_freqs_list.append(np.array([float(line.split()[1]) for line in f if line[0] in "ACGTU"]))

    def fimo_check(motif_arr):
        worst_best_pval, min_recall = 0, 1
        motif_arr = motif_arr / motif_arr.sum(1, keepdims=True)

        for bg_freqs in bg_freqs_list:
            # FIMO integer scores (log-odds * 100).
            score_arr = np.round(100 * np.log2((motif_arr * 20 + .1 * bg_freqs) / 20.1 / bg_freqs)).astype(int)
            # score -> (probability under background, probability under motif).
            score_dist_dic = {0: (1., 1.)}
            for pos_scores, pos_probs in zip(score_arr, motif_arr):
                new_dist_dic = defaultdict(lambda: [0., 0.])
                for score, (bg_prob, motif_prob) in score_dist_dic.items():
                    for base_idx in range(4):
                        entry = new_dist_dic[score + pos_scores[base_idx]]
                        entry[0] += bg_prob * bg_freqs[base_idx]
                        entry[1] += motif_prob * pos_probs[base_idx]
                score_dist_dic = {score: tuple(probs) for score, probs in new_dist_dic.items()}
            # Scores passing max_pval (from best score down).
            sum_bg_prob = sum_motif_prob = 0
            for score in sorted(score_dist_dic, reverse=True):
                if sum_bg_prob + score_dist_dic[score][0] > max_pval:
                    break
                sum_bg_prob += score_dist_dic[score][0]
                sum_motif_prob += score_dist_dic[score][1]
            worst_best_pval = max(worst_best_pval, score_dist_dic[max(score_dist_dic)][0])
            min_recall = min(min_recall, sum_motif_prob)

        return worst_best_pval, min_recall

    return fimo_check


################################################################################

MEME_HEADER = ("MEME version 5\n\nALPHABET= ACGT\n\nstrands: +\n\nBackground letter frequencies\n"
               "A 0.250000 C 0.250000 G 0.250000 T 0.250000\n\n")


def get_meme_block(motif_id, rbp_id, motif_arr):
    """
    Get MEME motif block (rows normalized, 6 decimals, rounding rest added to
    the most likely base of each row).

    >>> print(get_meme_block("M1", "RBP1", np.array([[2., 0, 0, 0], [1, 1, 1, 1]])), end="")
    MOTIF M1 RBP1
    letter-probability matrix: alength= 4 w= 2 nsites= 20 E= 0
     1.000000  0.000000  0.000000  0.000000 
     0.250000  0.250000  0.250000  0.250000 
    <BLANKLINE>

    """
    motif_arr = motif_arr / motif_arr.sum(1, keepdims=True)
    block = "MOTIF %s %s\nletter-probability matrix: alength= 4 w= %i nsites= 20 E= 0\n" %(motif_id, rbp_id, len(motif_arr))

    for probs in motif_arr:
        probs = np.round(probs, 6)
        probs[np.argmax(probs)] += 1 - probs.sum()
        block += " " + "  ".join("%.6f" %(x) for x in probs) + " \n"

    return block + "\n"
