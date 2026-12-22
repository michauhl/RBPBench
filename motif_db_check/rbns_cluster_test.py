#!/usr/bin/env python3
"""
Test whether an RBP binds several copies of a short motif cooperatively, using
RNA Bind-n-Seq (RBNS) reads (e.g. ENCODE RBNS, 20 nt random region).

For pulldown and input reads, the fraction of reads with 0, 1, 2, >= 3
non-overlapping core motif sites is computed, and the enrichment
R = pulldown fraction / input fraction is reported. For reads with exactly 2
sites, R is reported by gap length (nt between the 2 sites), and for reads with
exactly 1 site (overlapping matches counted), R is reported by site start
position (to see read end effects, which also lower R for large gaps).

Used to define the NOVA1 YCAY spacing rule (NOVA1_RE1) from ENCODE NOVA1 RBNS
(ENCSR834CED, 5 nM pulldown ENCFF557ODA, input ENCFF357LTA, first ~3 million
reads each).

Usage: rbns_cluster_test.py PULLDOWN_FASTQ INPUT_FASTQ [--core '[CT]CA[CT]']
           [--read-len 20] [--max-reads N] [--min-gap-reads 200]

"""

import argparse
import gzip
import re
from collections import Counter


################################################################################

def get_site_starts(seq, pattern, motif_len):
    """
    Get start positions of non-overlapping core motif sites (greedy, left to
    right).

    >>> get_site_starts("TCATCATTTCAC", re.compile("[CT]CA[CT]"), 4)
    [0, 8]
    >>> get_site_starts("AAAA", re.compile("[CT]CA[CT]"), 4)
    []

    """
    starts, i = [], 0
    while True:
        m = pattern.search(seq, i)
        if not m:
            return starts
        starts.append(m.start())
        i = m.start() + motif_len


################################################################################

def read_seqs(fastq, max_reads=None):
    """
    Yield read sequences from FASTQ file (gzipped or not). Stops silently at a
    truncated end of a gzipped file (e.g. partial download).

    """
    opener = gzip.open if fastq.endswith(".gz") else open
    c = 0
    try:
        with opener(fastq, "rt") as f:
            for i, line in enumerate(f):
                if i % 4 == 1:
                    yield line.strip()
                    c += 1
                    if max_reads and c >= max_reads:
                        return
    except EOFError:
        return


################################################################################

def get_read_stats(fastq, pattern, motif_len, read_len, max_reads=None):
    """
    Count reads by # sites (0, 1, 2, 3 = >= 3), gap between sites (reads with 2
    sites), and site position (reads with exactly 1 site match, overlapping
    matches counted). Only reads of length read_len without N are used.

    """
    n_c, gap_c, pos_c, total = Counter(), Counter(), Counter(), 0
    for seq in read_seqs(fastq, max_reads=max_reads):
        if len(seq) != read_len or "N" in seq:
            continue
        total += 1
        starts = get_site_starts(seq, pattern, motif_len)
        n_c[min(len(starts), 3)] += 1
        if len(starts) == 2:
            gap_c[starts[1] - starts[0] - motif_len] += 1
        all_starts = [m.start() for m in re.finditer("(?=%s)" % pattern.pattern, seq)]
        if len(all_starts) == 1:
            pos_c[all_starts[0]] += 1
    return total, n_c, gap_c, pos_c


################################################################################

def main():
    parser = argparse.ArgumentParser(description="RBNS motif multiplicity / spacing test")
    parser.add_argument("pulldown_fastq", help="RBNS pulldown reads (FASTQ, .gz ok)")
    parser.add_argument("input_fastq", help="RBNS input library reads (FASTQ, .gz ok)")
    parser.add_argument("--core", default="[CT]CA[CT]", help="Core motif regex (fixed length) (default: %(default)s)")
    parser.add_argument("--read-len", type=int, default=20, help="Random region / read length (default: %(default)s)")
    parser.add_argument("--max-reads", type=int, help="Use only first N reads of each file")
    parser.add_argument("--min-gap-reads", type=int, default=200, help="Min. # input reads to report a gap / position (default: %(default)s)")
    args = parser.parse_args()

    pattern = re.compile(args.core)
    motif_len = len(re.sub(r"\[[^\]]*\]", "N", args.core))
    tp, np_, gp, pp = get_read_stats(args.pulldown_fastq, pattern, motif_len, args.read_len, args.max_reads)
    ti, ni, gi, pi = get_read_stats(args.input_fastq, pattern, motif_len, args.read_len, args.max_reads)
    assert tp and ti, "no reads of length %i found" % (args.read_len)

    def ratio(a, ta, b, tb):
        return (a / ta) / (b / tb) if b else float("nan")

    print("# reads used: pulldown %i, input %i" % (tp, ti))
    print("\nsites\tfrac_input\tfrac_pulldown\tR")
    for k in range(4):
        print("%s\t%.4f\t%.4f\t%.2f" % (str(k) + ("+" if k == 3 else ""), ni[k] / ti, np_[k] / tp, ratio(np_[k], tp, ni[k], ti)))
    print("\nreads with 2 sites, by gap (nt between sites)\ngap\tn_input\tR")
    for g in sorted(gi):
        if gi[g] >= args.min_gap_reads:
            print("%i\t%i\t%.2f" % (g, gi[g], ratio(gp[g], tp, gi[g], ti)))
    print("\nreads with 1 site, by site start position\npos\tn_input\tR")
    for p in sorted(pi):
        if pi[p] >= args.min_gap_reads:
            print("%i\t%i\t%.2f" % (p, pi[p], ratio(pp[p], tp, pi[p], ti)))


if __name__ == "__main__":
    main()
