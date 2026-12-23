#!/usr/bin/env python3
"""
Create sequence motif plots (sequence logos) of the built-in motif databases
in rbpbench/content/motif_plots/ (<RBP>.<motif ID>.png), as used in the
rbpbench reports (motif plots are copied from there, missing plots are
drawn on the fly with benchlib.create_motif_plot()).

Structure motif plots are created by create_structure_motif_plots.py.
By default, only missing plots are created (--overwrite to redraw all).
Motif IDs occurring in several databases with different matrices (any
probability difference > 0.01, i.e. beyond rounding) are reported (the plot
of the first database given via --db is used).

Usage:
create_sequence_motif_plots.py                       # missing plots, all databases
create_sequence_motif_plots.py --db 1 2 --overwrite  # redraw plots of databases 1 + 2
create_sequence_motif_plots.py --check               # only report missing / unused plots

"""

import argparse
import csv
import os
import sys

REPO_DIR = os.path.dirname(os.path.dirname(os.path.abspath(__file__)))
CONTENT_DIR = os.path.join(REPO_DIR, "rbpbench", "content")
sys.path.insert(0, REPO_DIR)
from rbpbench import benchlib

# Motif database number -> sequence motif file (as in rbpbench specify_motif_db()).
DB_MEME_FILES = {
    1: "human_rbp_motifs_compact.meme",
    2: "human_rbp_motifs_comprehensive.meme",
    11: "catRAPID_omics_v2.1_6plus_motifs.weak_rounded.ext.meme",
    12: "catRAPID_omics_v2.1_6plus_motifs.weak_rounded.ext.ucrbps.meme",
    13: "Ray2013_rbp_Homo_sapiens.dna_encoded.meme",
}


################################################################################

def read_motif2rbp(info_file):
    """
    Read motif ID -> RBP name mapping from rbp_motif2name_ids.<db>.txt.

    """
    with open(info_file) as f:
        return {row[0]: row[1] for row in csv.reader(f, delimiter="\t") if row and row[0] != "RBP_motif_ID"}


################################################################################

def blocks_differ(block1, block2, tol=0.01):
    """
    Check if two MEME motif blocks (header line + matrix rows) have
    different matrices (shape or any probability difference > tol).

    >>> b1 = ["letter-probability matrix: alength= 4 w= 1", " 0.25 0.25 0.25 0.25"]
    >>> blocks_differ(b1, ["letter-probability matrix: alength= 4 w= 1 nsites= 20", " 0.250001 0.25 0.25 0.249999"])
    False
    >>> blocks_differ(b1, ["letter-probability matrix: alength= 4 w= 1", " 0.7 0.1 0.1 0.1"])
    True

    """
    rows1 = [[float(x) for x in l.split()] for l in block1[1:] if l.strip()]
    rows2 = [[float(x) for x in l.split()] for l in block2[1:] if l.strip()]
    if len(rows1) != len(rows2) or any(len(r1) != len(r2) for r1, r2 in zip(rows1, rows2)):
        return True
    return any(abs(a - b) > tol for r1, r2 in zip(rows1, rows2) for a, b in zip(r1, r2))


################################################################################

def main():
    parser = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    parser.add_argument("--db", type=int, nargs="+", default=sorted(DB_MEME_FILES),
                        choices=sorted(DB_MEME_FILES), help="Motif database numbers (default: all)")
    parser.add_argument("--out-dir", default=os.path.join(CONTENT_DIR, "motif_plots"),
                        help="Output folder (default: rbpbench/content/motif_plots)")
    parser.add_argument("--overwrite", action="store_true", help="Redraw existing plots")
    parser.add_argument("--check", action="store_true", help="Only report missing plots and plots not used by any database")
    args = parser.parse_args()

    os.makedirs(args.out_dir, exist_ok=True)
    plot2block = {}  # plot file name -> (database number, motif ID, block)
    c_conflicts = 0
    for db_nr in args.db:
        blocks_dic = benchlib.read_in_meme_motifs(os.path.join(CONTENT_DIR, DB_MEME_FILES[db_nr]), empty_check=False)
        id2rbp_dic = read_motif2rbp(os.path.join(CONTENT_DIR, "rbp_motif2name_ids.%i.txt" %(db_nr)))
        for motif_id, block in blocks_dic.items():
            assert motif_id in id2rbp_dic, "motif %s (database %i) not in rbp_motif2name_ids.%i.txt" %(motif_id, db_nr, db_nr)
            plot = "%s.%s.png" %(id2rbp_dic[motif_id], motif_id)
            if plot in plot2block:
                if blocks_differ(plot2block[plot][2], block):
                    c_conflicts += 1
                    print("WARNING: %s differs between databases %i and %i (plot of database %i used)" %(
                          motif_id, plot2block[plot][0], db_nr, plot2block[plot][0]))
                continue
            plot2block[plot] = (db_nr, motif_id, block)

    # Plots of structure motifs (other script) are kept.
    str_plots = set()
    for db_nr in args.db:
        cm_file = os.path.join(CONTENT_DIR, "str_motifs.%i.cm" %(db_nr))
        if os.path.exists(cm_file):
            id2rbp_dic = read_motif2rbp(os.path.join(CONTENT_DIR, "rbp_motif2name_ids.%i.txt" %(db_nr)))
            for motif_id in benchlib.read_in_cm_blocks(cm_file, empty_check=False):
                str_plots.add("%s.%s.png" %(id2rbp_dic.get(motif_id, "-"), motif_id))
    existing = {f for f in os.listdir(args.out_dir) if f.endswith(".png")}
    missing = sorted(p for p in plot2block if p not in existing)
    unused = sorted(existing - set(plot2block) - str_plots)
    print("# sequence motifs: %i, # plots missing: %i, # plots not used by selected databases: %i, # matrix conflicts: %i" %(
          len(plot2block), len(missing), len(unused), c_conflicts))
    if args.check:
        for p in missing:
            print("missing: %s" %(p))
        for p in unused:
            print("unused: %s" %(p))
        return

    to_draw = sorted(plot2block) if args.overwrite else missing
    for i, plot in enumerate(to_draw):
        db_nr, motif_id, block = plot2block[plot]
        benchlib.create_motif_plot(motif_id, {motif_id: block}, os.path.join(args.out_dir, plot),
                                   plot_pdf=False, plot_png=True)
        if (i + 1) % 100 == 0:
            print("%i / %i plots created ... " %(i + 1, len(to_draw)))
    print("%i plots created in %s" %(len(to_draw), args.out_dir))


if __name__ == "__main__":
    main()
