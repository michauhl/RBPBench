#!/usr/bin/env python3
"""
Summarize regex_eclip_test.py results.

For every pattern with target RBPs, and every peak set of a target RBP:
O/E + z-score of the pattern and of its core element (compare_to column of
PATTERNS_TSV), with both controls (same_genes, other_rbps), the % of peak
windows with a hit, and the rank of the peak set among all peak sets (by O/E
vs. other_rbps, 1 = highest). A regex is useful as database motif if it is
enriched in peaks of its target RBP (other_rbps O/E clearly > 1, high rank),
and more so than its core element (which a PWM already describes).

Usage: summarize_regex_eclip_test.py PATTERNS_TSV RESULTS_TSV [RESULTS_TSV ...]

Output table is printed to stdout.

"""

import argparse
import collections
import csv


################################################################################

def get_oe_ranks(results_dic):
    """
    Get rank of each peak set by O/E vs. other_rbps (1 = highest, nan = 0).

    results_dic: (dataset, control) -> result row (one pattern, one results file)

    Returns dictionary dataset -> rank, number of ranked peak sets.

    >>> results_dic = {("A", "other_rbps"): {"oe": "2.0"}, ("B", "other_rbps"): {"oe": "nan"},
    ...                ("C", "other_rbps"): {"oe": "5.1"}, ("A", "same_genes"): {"oe": "9.0"}}
    >>> get_oe_ranks(results_dic)
    ({'B': 3, 'A': 2, 'C': 1}, 3)

    """
    oe_list = sorted(((float(row["oe"]) if row["oe"] != "nan" else 0.0), dataset)
                     for (dataset, control), row in results_dic.items() if control == "other_rbps")
    n_sets = len(oe_list)

    return {dataset: n_sets - i for i, (_, dataset) in enumerate(oe_list)}, n_sets


################################################################################

def main():
    parser = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    parser.add_argument("patterns_tsv", help="Patterns table (regex_candidates.tsv format)")
    parser.add_argument("results_tsv", nargs="+", help="regex_eclip_test.py output table(s)")
    args = parser.parse_args()

    with open(args.patterns_tsv) as f:
        patterns = [row for row in csv.reader((line for line in f if not line.startswith("#")), delimiter="\t")][1:]

    results_dic = collections.defaultdict(dict)  # (results file, pattern) -> (dataset, control) -> row
    dataset2rbp_dic = {}
    for results_file in args.results_tsv:
        with open(results_file) as f:
            for row in csv.DictReader(f, delimiter="\t"):
                results_dic[(results_file, row["pattern"])][(row["dataset"], row["control"])] = row
                dataset2rbp_dic[row["dataset"]] = row["rbp"]

    print("\t".join(["results", "pattern", "dataset", "perc_hit", "oe_same_genes", "z_same_genes", "oe_other_rbps", "z_other_rbps",
                     "rank_other_rbps", "core", "core_perc_hit", "core_oe_other_rbps", "core_z_other_rbps", "core_rank_other_rbps"]))

    for name, regex, targets, core, source in patterns:
        targets = set(targets.split(","))
        for results_file in args.results_tsv:
            pattern_dic = results_dic[(results_file, name)]
            if not pattern_dic:
                continue
            ranks_dic, n_sets = get_oe_ranks(pattern_dic)
            core_dic, core_ranks_dic = {}, {}
            if core != "-" and results_dic[(results_file, core)]:
                core_dic = results_dic[(results_file, core)]
                core_ranks_dic, _ = get_oe_ranks(core_dic)
            for dataset in sorted({ds for ds, _ in pattern_dic if dataset2rbp_dic[ds] in targets}):
                same_row, other_row = pattern_dic[(dataset, "same_genes")], pattern_dic[(dataset, "other_rbps")]
                out_row = [results_file.split("/")[-1], name, dataset, same_row["perc_hit"], same_row["oe"], same_row["z"],
                           other_row["oe"], other_row["z"], "%i/%i" %(ranks_dic[dataset], n_sets)]
                if core_dic:
                    core_row = core_dic[(dataset, "other_rbps")]
                    out_row += [core, core_row["perc_hit"], core_row["oe"], core_row["z"], "%i/%i" %(core_ranks_dic[dataset], n_sets)]
                else:
                    out_row += ["-"] * 5
                print("\t".join(out_row))


################################################################################

if __name__ == "__main__":
    main()
