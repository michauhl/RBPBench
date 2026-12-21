#!/usr/bin/env python3
"""
Create structure motif plots for all covariance models of motif database 2
(which includes the models of the other databases) in
rbpbench/content/motif_plots/ (<RBP>.<motif ID>.png, as for sequence motifs).

Note that rbpbench reports draw these plots directly from the models.

Usage: create_structure_motif_plots.py [--out-dir DIR]

"""

import argparse
import csv
import os
import sys

REPO_DIR = os.path.dirname(os.path.dirname(os.path.abspath(__file__)))
CONTENT_DIR = os.path.join(REPO_DIR, "rbpbench", "content")
sys.path.insert(0, REPO_DIR)
from rbpbench import benchlib


################################################################################

def main():
    parser = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    parser.add_argument("--out-dir", default=os.path.join(CONTENT_DIR, "motif_plots"),
                        help="Output folder (default: rbpbench/content/motif_plots)")
    args = parser.parse_args()

    blocks_dic = benchlib.read_in_cm_blocks(os.path.join(CONTENT_DIR, "str_motifs.2.cm"))
    with open(os.path.join(CONTENT_DIR, "rbp_motif2name_ids.2.txt")) as f:
        id2rbp_dic = {row[0]: row[1] for row in csv.reader(f, delimiter="\t")}

    os.makedirs(args.out_dir, exist_ok=True)
    for motif_id in blocks_dic:
        plot_out = os.path.join(args.out_dir, "%s.%s.png" %(id2rbp_dic[motif_id], motif_id))
        assert benchlib.create_structure_motif_plot(motif_id, blocks_dic, plot_out), "no plot for %s" %(motif_id)

    print("# structure motif plots created:", len(blocks_dic))


################################################################################

if __name__ == "__main__":
    main()
