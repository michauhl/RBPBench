#!/usr/bin/env python3
"""
Map each stem-loop model's RBP to its HTR-SELEX run (highest cycle of the
barcode the motif came from) and print a download list.

Usage: stem_loop_cm_pick_runs.py stem_loop_models.tsv ENA_TSV stem_loop_cm_runs.tsv

ENA_TSV is the read run report of the HTR-SELEX project, see download_sources.sh.

"""

import argparse
import re


MIN_BYTES = 200000  # min. FASTQ file size of a run


################################################################################

def read_in_wanted_barcodes(models_tsv):
    """
    Read in barcode + batch of each RBP: the one its primary motif comes from
    (else the last listed one).

    Returns dictionary:
    RBP -> (barcode, batch)

    >>> wanted_dic = read_in_wanted_barcodes("stem_loop_models.tsv")
    >>> wanted_dic["RBMS1"]
    ('TATTCA40NTCAG', 'AAG')

    """
    with open(models_tsv) as f:
        rows = [line.rstrip("\n").split("\t") for line in f]
    header = rows[0]
    rbp_i, barcode_i, batch_i, type_i = header.index("rbp"), header.index("barcode"), header.index("batch"), header.index("motif_type")

    wanted_dic = {}
    for row in rows[1:]:
        if row[rbp_i] not in wanted_dic or row[type_i] == "primary":
            wanted_dic[row[rbp_i]] = (row[barcode_i], row[batch_i])

    return wanted_dic


################################################################################

def parse_sample_alias(sample_alias):
    """
    Parse HTR-SELEX sample alias.

    Returns (RBP, barcode, batch, cycle), None if alias has another format.

    >>> parse_sample_alias("RBMS1_TATTCA40NTCAG_AAM_4")
    ('RBMS1', 'TATTCA40NTCAG', 'AAM', 4)
    >>> parse_sample_alias("RBM4-construct2_TGTT40NAGA_AAB_2")
    ('RBM4', 'TGTT40NAGA', 'AAB', 2)
    >>> parse_sample_alias("RBMS1_genomic") is None
    True

    """
    match = re.match(r"^([A-Z0-9]+)(?:-construct\d+)?_([ACGT]+40N[ACGT]+)_([A-Z]+)_(\d+)$", sample_alias)
    if not match:
        return None
    return match.group(1), match.group(2), match.group(3), int(match.group(4))


################################################################################

def main():
    parser = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    parser.add_argument("models_tsv", help="stem_loop_models.tsv (build_stem_loop_cms.py)")
    parser.add_argument("ena_tsv", help="ENA read run report of the HTR-SELEX project")
    parser.add_argument("out_tsv", help="Output runs table")
    args = parser.parse_args()

    wanted_dic = read_in_wanted_barcodes(args.models_tsv)

    # (RBP, barcode, batch, cycle, run ID, bytes, URL)
    runs = []
    with open(args.ena_tsv) as f:
        for line in f.readlines()[1:]:
            cols = line.rstrip("\n").split("\t")
            parsed = parse_sample_alias(cols[1])
            if parsed:
                runs.append(parsed + (cols[0], int(cols[4]), cols[5]))

    with open(args.out_tsv, "w") as f:
        f.write("rbp\trun\tbarcode\tbatch\tcycle\tbytes\turl\n")
        for rbp in sorted(wanted_dic):
            barcode, batch = wanted_dic[rbp]
            candidates = [r for r in runs if r[0] == rbp and r[1] == barcode and r[2] == batch and r[5] > MIN_BYTES]
            if not candidates:  # fall back to any run of this RBP
                candidates = [r for r in runs if r[0] == rbp and r[5] > MIN_BYTES]
            if not candidates:
                print("no run for", rbp, barcode, batch)
                continue
            best = max(candidates, key=lambda r: (r[3], r[5]))
            f.write("%s\t%s\t%s\t%s\t%i\t%i\t%s\n" %(rbp, best[4], best[1], best[2], best[3], best[5], best[6]))
            print("%-9s %s  %s %s cycle %i  %5.1f MB%s" %(
                rbp, best[4], best[1], best[2], best[3], best[5] / 1e6,
                "" if (best[1], best[2]) == (barcode, batch) else "   (other barcode: %s %s)" %(barcode, batch)))


################################################################################

if __name__ == "__main__":
    main()
