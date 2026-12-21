#!/usr/bin/env python3
"""
Test candidate regex motifs on eCLIP peaks (several patterns in one run).

Same test as g4_eclip_test.py (functions are imported from there): for every
peak set, windows around the peak centers (center +- --flank nt) are compared
with
  same_genes  windows of the same genes not overlapping peaks of this set
  other_rbps  peak windows of all other RBPs (same peak caller)
both matched by transcript region type (5'UTR, CDS, 3'UTR, other exon,
intron) and G and C content. Expected hits = sum over peak windows of the hit
rate among control windows with the same region type and G + C content bin.
A window counts as hit if the regex matches anywhere in it.

Usage: regex_eclip_test.py GENOME_FA TRANSCRIPT_REGIONS_DIR PEAKS_DIR
           PATTERNS_TSV OUT_TSV [--flank 50] [--top N] [--min-windows 300]

PATTERNS_TSV: columns name, regex, target_rbps, compare_to, source
(see regex_candidates.tsv). OUT_TSV: one row per peak set, control, pattern
(observed + expected windows with hits, O/E ratio, z-score). Summarize with
summarize_regex_eclip_test.py.

"""

import argparse
import os
import re
import sys

import numpy as np

sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import g4_eclip_test as ec


PATTERNS = []  # compiled patterns (set in main())


################################################################################

def get_pattern_features(seq, patterns=None):
    """
    Get 1.0 / 0.0 for each pattern: does it match anywhere in seq?
    patterns: compiled patterns (default: PATTERNS, set in main()).

    >>> get_pattern_features("ATGCATGA", [re.compile("TGCATG"), re.compile("TTT")])
    (1.0, 0.0)

    """
    patterns = PATTERNS if patterns is None else patterns
    return tuple(1.0 if pattern.search(seq) else 0.0 for pattern in patterns)


################################################################################

def read_in_patterns(patterns_tsv):
    """
    Read in patterns table (header line + # lines are skipped).

    Returns list of pattern names, list of compiled patterns.

    >>> names, patterns = read_in_patterns("regex_candidates.tsv")
    >>> names[0], patterns[0].pattern
    ('PUM_PRE', 'TGTA[ACT]ATA')

    """
    names, patterns = [], []

    with open(patterns_tsv) as f:
        for line in f:
            if line.startswith("#") or line.startswith("name\t") or not line.strip():
                continue
            cols = line.rstrip("\n").split("\t")
            names.append(cols[0])
            patterns.append(re.compile(cols[1]))

    return names, patterns


################################################################################

def main():
    global PATTERNS

    parser = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    parser.add_argument("genome_fa", help="Genome FASTA file")
    parser.add_argument("regions_dir", help="Transcript regions folder")
    parser.add_argument("peaks_dir", help="Folder with peak BED files (<RBP>_*.bed)")
    parser.add_argument("patterns_tsv", help="Patterns table")
    parser.add_argument("out_tsv", help="Output table")
    parser.add_argument("--flank", type=int, default=50, help="Window = peak center +- flank (default: %(default)s)")
    parser.add_argument("--top", type=int, help="Only use N highest scoring peak windows of each set")
    parser.add_argument("--min-windows", type=int, default=ec.MIN_WIN, help="Min. # peak windows of a set to be tested (default: %(default)s)")
    args = parser.parse_args()

    pattern_names, PATTERNS = read_in_patterns(args.patterns_tsv)

    ec.FLANK, ec.TOP_N = args.flank, args.top
    ec.WINDOW_FEATURES_FUNC, ec.ADD_SHUFFLED_FEATURE = get_pattern_features, False
    ec.init_genome_regions(args.genome_fa, args.regions_dir)

    control_arr, peak_sets_dic = ec.get_control_windows(args.peaks_dir)
    print("control windows:", len(control_arr), flush=True)

    peak_sets_dic = {f: v for f, v in peak_sets_dic.items() if len(v[0]) >= args.min_windows}
    rbp_dic = {f: os.path.basename(f).split("_")[0] for f in peak_sets_dic}
    feat_col = ec.N_INFO_COLS

    with open(args.out_tsv, "w") as f_out:
        f_out.write("dataset\trbp\tcontrol\tpattern\tn_windows\tn_matched\tperc_hit\tobs\texp\toe\tz\n")
        for peak_file, (peak_arr, peak_ivs) in peak_sets_dic.items():
            same_genes_idx = ec.get_same_genes_controls(control_arr, peak_arr, peak_ivs)
            other_files = [f for f in peak_sets_dic if rbp_dic[f] != rbp_dic[peak_file]]
            other_keys = np.concatenate([peak_sets_dic[f][0][:, 4] for f in other_files])
            other_y = np.concatenate([peak_sets_dic[f][0][:, feat_col:] for f in other_files])
            for control, ctrl_keys, ctrl_y in (("same_genes", control_arr[same_genes_idx, 4], control_arr[same_genes_idx, feat_col:]),
                                               ("other_rbps", other_keys, other_y)):
                obs, exp, z_scores, n_used = ec.get_obs_exp(peak_arr[:, 4], peak_arr[:, feat_col:], ctrl_keys, ctrl_y)
                for j, pattern_name in enumerate(pattern_names):
                    oe_ratio = obs[j] / exp[j] if exp[j] else float("nan")
                    f_out.write("\t".join([os.path.basename(peak_file)[:-4], rbp_dic[peak_file], control, pattern_name,
                                           str(len(peak_arr)), str(n_used), "%.3f" %(100 * peak_arr[:, feat_col + j].mean()),
                                           "%i" %(obs[j]), "%.2f" %(exp[j]), "%.3f" %(oe_ratio), "%.3g" %(z_scores[j])]) + "\n")


################################################################################

if __name__ == "__main__":
    main()
