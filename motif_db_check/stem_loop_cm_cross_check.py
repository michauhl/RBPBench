#!/usr/bin/env python3
"""
Test models whose own HTR-SELEX reads were not deposited, on paralog reads.

RBMS2 and RBMS3 have no reads in PRJEB25907, so their models are scored on the
reads of RBMS1, which binds the same UGCAUAAUG stem-loop. This is indirect
evidence only, so RBMS1_SLM1 is scored along with them for comparison.

Usage: stem_loop_cm_cross_check.py CM_FILE FQ_DIR RUN MOTIF_ID [MOTIF_ID ...]

e.g. stem_loop_cm_cross_check.py ../rbpbench/content/str_motifs.2.cm fq ERR2504434 \\
         RBMS1_SLM1 RBMS2_SLM1 RBMS3_SLM1 RBMS3_SLM2

"""

import argparse
import os
import random
import sys
import tempfile

sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
from stem_loop_cm_test import (read_in_fastq_reads, dinuc_shuffle, write_fasta, read_in_slm_cm_blocks,
                               get_cmsearch_scores, get_operating_point, FPR, FLOOR_CM)


N_READS = 20000


################################################################################

def main():
    parser = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    parser.add_argument("cm_file", help="Covariance models file (database 2)")
    parser.add_argument("fq_dir", help="Folder with <run>.fq.gz files")
    parser.add_argument("run_id", help="HTR-SELEX run whose reads are used")
    parser.add_argument("motif_ids", nargs="+", help="Stem-loop model IDs to test")
    args = parser.parse_args()

    rng = random.Random(7)
    cm_blocks_dic = read_in_slm_cm_blocks(args.cm_file)
    reads = read_in_fastq_reads(os.path.join(args.fq_dir, args.run_id + ".fq.gz"), N_READS, rng)
    shuffled = [dinuc_shuffle(seq, rng) for seq in reads]

    tmp_dir = tempfile.mkdtemp()
    seqs_fa = os.path.join(tmp_dir, "all.fa")
    write_fasta(reads + shuffled, seqs_fa)
    cm_file = os.path.join(tmp_dir, "all.cm")
    with open(cm_file, "w") as f:
        for motif_id in args.motif_ids:
            f.write(cm_blocks_dic[motif_id])
    scores_dic = get_cmsearch_scores(cm_file, seqs_fa)

    n_reads = len(reads)
    print("reads of %s, %i sequences, %i shuffles" %(args.run_id, n_reads, n_reads))
    for motif_id in args.motif_ids:
        pos_scores = [scores_dic.get((motif_id, "%i" %(i)), FLOOR_CM) for i in range(n_reads)]
        neg_scores = [scores_dic.get((motif_id, "%i" %(i)), FLOOR_CM) for i in range(n_reads, 2 * n_reads)]
        tp_rate, fp_rate, saturated = get_operating_point(pos_scores, neg_scores, FPR)
        print("  %-14s %6.2f%% of reads at <=%.1f%% false positives (%.1fx)%s" %(
            motif_id, 100 * tp_rate, 100 * FPR, tp_rate / fp_rate if fp_rate else float("inf"),
            "  saturated" if saturated else ""))


################################################################################

if __name__ == "__main__":
    main()
