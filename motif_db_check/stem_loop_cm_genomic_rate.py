#!/usr/bin/env python3
"""
Hit rate of the structure motifs on real genomic sequence.

Runs CMSEARCH with the settings RBPBench uses by default and reports hits per
Mb for every model in the file, so the stem-loop models can be compared with
the Rfam models that were already in the database (a model with a much higher
rate would flood the reports with hits).

Usage: stem_loop_cm_genomic_rate.py CM_FILE GENOME_FA OUT_TSV

e.g. stem_loop_cm_genomic_rate.py ../rbpbench/content/str_motifs.2.cm chr22.fa rate.tsv

"""

import argparse
import collections
import gzip
import os
import re
import subprocess
import tempfile


CMSEARCH_PARAMS = ["-g", "--tformat", "fasta", "--toponly", "--incT", "1", "-T", "1", "--default"]
CHUNK_LEN = 100000


################################################################################

def read_in_fasta(fasta_file):
    """
    Read in FASTA file (optionally gzipped), sequences in upper case.

    >>> fasta_file = os.path.join(tempfile.mkdtemp(), "g.fa")
    >>> _ = open(fasta_file, "w").write(">s1 x\\nacg\\nTT\\n>s2\\nNA\\n")
    >>> read_in_fasta(fasta_file)
    {'s1': 'ACGTT', 's2': 'NA'}

    """
    open_func = gzip.open if fasta_file.endswith(".gz") else open
    seq_parts_dic = {}
    seq_id = None

    with open_func(fasta_file, "rt") as f:
        for line in f:
            if line.startswith(">"):
                seq_id = line[1:].split()[0]
                seq_parts_dic[seq_id] = []
            else:
                seq_parts_dic[seq_id].append(line.strip().upper())

    return {k: "".join(v) for k, v in seq_parts_dic.items()}


################################################################################

def main():
    parser = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    parser.add_argument("cm_file", help="Covariance models file")
    parser.add_argument("genome_fa", help="Genomic sequence FASTA file (optionally gzipped)")
    parser.add_argument("out_tsv", help="Output table")
    args = parser.parse_args()

    # Write ACGT-only sequence in chunks.
    tmp_dir = tempfile.mkdtemp()
    chunks_fa = os.path.join(tmp_dir, "g.fa")
    total_nt = 0
    with open(chunks_fa, "w") as f:
        for seq_id, seq in read_in_fasta(args.genome_fa).items():
            seq = "".join(c for c in seq if c in "ACGT")
            total_nt += len(seq)
            for i in range(0, len(seq), CHUNK_LEN):
                f.write(">%s_%i\n%s\n" %(seq_id, i, seq[i:i + CHUNK_LEN]))
    total_mb = total_nt / 1e6
    print("searchable sequence: %.2f Mb" %(total_mb))

    tbl_file = os.path.join(tmp_dir, "hits.tbl")
    proc = subprocess.run(["cmsearch"] + CMSEARCH_PARAMS + ["--tblout", tbl_file, args.cm_file, chunks_fa],
                          capture_output=True, text=True)
    assert proc.returncode == 0, proc.stderr[-2000:]

    n_hits_dic, best_score_dic = collections.Counter(), {}
    with open(tbl_file) as f:
        for line in f:
            if line.startswith("#"):
                continue
            cols = line.split()
            n_hits_dic[cols[3]] += 1
            best_score_dic[cols[3]] = max(best_score_dic.get(cols[3], float("-inf")), float(cols[14]))

    with open(args.cm_file) as f:
        motif_ids = [m.group(1) for m in re.finditer(r"(?m)^ACC\s+(\S+)", f.read())]

    with open(args.out_tsv, "w") as f:
        f.write("motif_id\thits\thits_per_mb\tbest_bitscore\n")
        for motif_id in sorted(dict.fromkeys(motif_ids), key=lambda k: -n_hits_dic[k]):
            n_hits, best_score = n_hits_dic[motif_id], best_score_dic.get(motif_id, float("nan"))
            f.write("%s\t%i\t%.1f\t%.1f\n" %(motif_id, n_hits, n_hits / total_mb, best_score))
            print("%-14s %7i hits  %8.1f per Mb   best bit score %.1f" %(motif_id, n_hits, n_hits / total_mb, best_score))
    print("->", args.out_tsv)


################################################################################

if __name__ == "__main__":
    main()
