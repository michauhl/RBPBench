#!/usr/bin/env python3
"""
Create TOMTOM motif similarity files (<sequence motif database>.tomtom_sim.tsv.gz)
of the built-in motif databases in rbpbench/content/, used by rbpbench
(e.g. enmo, nemo, tomtom modes) to compare sequence motifs.

Similarities are calculated as in benchlib.calc_tomtom_sim(): TOMTOM all
vs all motifs of a database (-norc -dist ed -thresh 1.0, min overlap 1),
similarity = -log10(p-value) of the best match of each motif pair.
Rerun after changing the sequence motifs of a database.

Usage:
create_tomtom_sim_files.py                  # all databases
create_tomtom_sim_files.py --db 1 2         # selected databases
create_tomtom_sim_files.py --db 1 --out-dir test_out --check
    (--check: compare with the current file in rbpbench/content/)

Requires tomtom (MEME suite) in PATH.

"""

import argparse
import gzip
import os
import shutil
import sys
import tempfile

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

def read_sim_file(sim_file):
    """
    Read similarity file into dictionary (motif1, motif2) -> similarity,
    with motif IDs of each pair sorted.

    """
    opener = gzip.open if sim_file.endswith(".gz") else open
    sim_dic = {}
    with opener(sim_file, "rt") as f:
        for line in f:
            cols = line.rstrip("\n").split("\t")
            if cols[2] == "similarity":
                continue
            # Unordered pair (rbpbench stores both orders).
            sim_dic[tuple(sorted([cols[0], cols[1]]))] = float(cols[2])
    return sim_dic


################################################################################

def compare_sim_files(new_file, old_file, tol=1e-3):
    """
    Compare two similarity files, return (# pairs new, # pairs old,
    # pairs only in one file, # pairs with relative difference > tol).

    """
    new_dic = read_sim_file(new_file)
    old_dic = read_sim_file(old_file)
    c_only = len(set(new_dic) ^ set(old_dic))
    c_diff = 0
    for pair in set(new_dic) & set(old_dic):
        a, b = new_dic[pair], old_dic[pair]
        if abs(a - b) > tol * max(abs(a), abs(b), 1):
            c_diff += 1
    return len(new_dic), len(old_dic), c_only, c_diff


################################################################################

def main():
    parser = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    parser.add_argument("--db", type=int, nargs="+", default=sorted(DB_MEME_FILES),
                        choices=sorted(DB_MEME_FILES), help="Motif database numbers (default: all)")
    parser.add_argument("--out-dir", default=CONTENT_DIR,
                        help="Output folder (default: rbpbench/content)")
    parser.add_argument("--check", action="store_true",
                        help="Compare new files with the current files in rbpbench/content")
    args = parser.parse_args()

    assert benchlib.is_tool("tomtom"), "tomtom not in PATH"
    os.makedirs(args.out_dir, exist_ok=True)

    for db_nr in args.db:
        meme_file = os.path.join(CONTENT_DIR, DB_MEME_FILES[db_nr])
        assert os.path.exists(meme_file), "motif file %s not found" %(meme_file)
        sim_name = DB_MEME_FILES[db_nr][:-len(".meme")] + ".tomtom_sim.tsv.gz"
        out_file = os.path.join(args.out_dir, sim_name)
        print("Database %i: run TOMTOM on %s ... " %(db_nr, DB_MEME_FILES[db_nr]))
        tmp_dir = tempfile.mkdtemp(prefix="tomtom_sim_")
        try:
            benchlib.run_tomtom(meme_file, meme_file, tmp_dir,
                                tomtom_bfile=False,
                                tomtom_thresh=1.0,
                                tomtom_evalue=False,
                                tomtom_m=False,
                                tomtom_min_overlap=1,
                                params="-norc -dist ed",
                                call_dic=None,
                                print_output=False,
                                error_check=False)
            tomtom_tsv = os.path.join(tmp_dir, "tomtom.tsv")
            assert os.path.exists(tomtom_tsv), "TOMTOM output %s not found" %(tomtom_tsv)
            pair2sim_dic, motif_ids_dic = benchlib.read_in_tomtom_tsv(tomtom_tsv)
            sim_tsv = os.path.join(tmp_dir, "tomtom_sim.tsv")
            benchlib.output_tomtom_sim_results(motif_ids_dic, pair2sim_dic, sim_tsv, header=True)
            # Write gzip without file name / time stamp (reproducible file).
            out_tmp = out_file + ".tmp"
            with open(sim_tsv, "rb") as f_in, open(out_tmp, "wb") as raw:
                with gzip.GzipFile(filename="", mode="wb", fileobj=raw, mtime=0) as f_out:
                    shutil.copyfileobj(f_in, f_out)
            os.replace(out_tmp, out_file)
        finally:
            shutil.rmtree(tmp_dir)
        print("Database %i: %i motifs, similarity file: %s" %(db_nr, len(motif_ids_dic), out_file))
        old_file = os.path.join(CONTENT_DIR, sim_name)
        if args.check and os.path.abspath(old_file) != os.path.abspath(out_file) and os.path.exists(old_file):
            c_new, c_old, c_only, c_diff = compare_sim_files(out_file, old_file)
            print("Check vs %s: %i / %i pairs, %i pairs only in one file, %i pairs with different similarity" %(
                  old_file, c_new, c_old, c_only, c_diff))


if __name__ == "__main__":
    main()
