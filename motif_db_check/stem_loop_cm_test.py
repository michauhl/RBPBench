#!/usr/bin/env python3
"""
Test the stem-loop covariance models of database 2 on HTR-SELEX reads.

Positives: reads of the selection cycle the motif was derived from (ENA
PRJEB25907). The reads are sequenced antisense to the motif, so they are
reverse complemented, and duplicates are kept on purpose: in SELEX the bound
sequences are the ones that get amplified, so read abundance is part of the
enrichment signal.
Negatives: Altschul-Erikson dinucleotide-preserving shuffles of the same reads
(same length, same mono- and dinucleotide composition, base pairing destroyed).

For every RBP both the covariance models (cmsearch) and the sequence motifs of
database 2 (FIMO) are scored, so the question "does the structure model add
anything?" can be answered directly.

Criterion A (per model): at the strictest threshold that still admits no more
than 0.1% of the shuffles, the model must find at least 10 times more real
reads than shuffled ones.
Criterion B (per RBP): the sequence motifs alone are compared with sequence
motifs + models, both at the same realised false positive rate, so the models
have to add detections to count as useful.

Scores are tied at the ceiling for short sequence motifs (many reads contain a
perfect match), so thresholds are applied with >= and the realised false
positive rate is reported; a motif whose best score already admits more than
the budget is marked "saturated", i.e. it cannot be used at this specificity
and cannot contribute to the union either.

Writes stem_loop_cm_eval.tsv (per model) and stem_loop_cm_decision.tsv (per
RBP) to the given output directory, plus the raw scores per RBP.

Usage: stem_loop_cm_test.py CM_FILE MEME_FILE IDS_FILE RUNS_TSV FQ_DIR OUT_DIR [N_READS]

  CM_FILE    rbpbench/content/str_motifs.2.cm (only the <RBP>_SLM<n> models are tested)
  MEME_FILE  rbpbench/content/human_rbp_motifs_comprehensive.meme
  IDS_FILE   rbpbench/content/rbp_motif2name_ids.2.txt
  RUNS_TSV   stem_loop_cm_runs.tsv (stem_loop_cm_pick_runs.py)
  FQ_DIR     <run>.fq.gz files of these runs, see download_sources.sh

"""

import argparse
import bisect
import gzip
import json
import os
import random
import re
import subprocess
import tempfile


FPR = 0.001                          # false positive budget
MIN_ENRICH = 10.0                    # fold enrichment a model has to reach
FLOOR_CM, FLOOR_FIMO = -30.0, 0.0    # scores of reads without hit
COMPLEMENT = str.maketrans("ACGT", "TGCA")


################################################################################

def read_in_fastq_reads(fastq_gz, n_reads, rng):
    """
    Read in reads (reverse complemented, reads with N skipped) from gzipped
    FASTQ file, return n_reads random ones.

    >>> fastq_gz = os.path.join(tempfile.mkdtemp(), "r.fq.gz")
    >>> with gzip.open(fastq_gz, "wt") as f:
    ...     _ = f.write("@1\\nAACG\\n+\\nIIII\\n@2\\nANCG\\n+\\nIIII\\n@3\\nttga\\n+\\nIIII\\n")
    >>> sorted(read_in_fastq_reads(fastq_gz, 5, random.Random(1)))
    ['CGTT', 'TCAA']

    """
    reads = []

    with gzip.open(fastq_gz, "rt") as f:
        for i, line in enumerate(f, 1):
            if i % 4 == 2:
                seq = line.strip().upper()
                if seq and "N" not in seq:
                    reads.append(seq.translate(COMPLEMENT)[::-1])

    rng.shuffle(reads)

    return reads[:n_reads]


################################################################################

def dinuc_shuffle(seq, rng):
    """
    Altschul-Erikson: preserves first/last base and all dinucleotide counts.
    (Random last edges are drawn by shuffling all edges until they form a tree,
    at most 100 tries, else the sequence is returned unchanged.)

    >>> from collections import Counter
    >>> seq = "AACCGGTTACGTAGGCTTAA"
    >>> shuffled = dinuc_shuffle(seq, random.Random(2))
    >>> shuffled != seq, (shuffled[0], shuffled[-1]) == (seq[0], seq[-1])
    (True, True)
    >>> Counter(zip(seq, seq[1:])) == Counter(zip(shuffled, shuffled[1:]))
    True

    """
    if len(seq) < 4:
        return seq

    last_base = seq[-1]

    for _ in range(100):
        edges_dic = {}
        for base1, base2 in zip(seq, seq[1:]):
            edges_dic.setdefault(base1, []).append(base2)
        for base in edges_dic:
            rng.shuffle(edges_dic[base])
        # Last edges must lead to last_base.
        is_tree = True
        for base in edges_dic:
            node, visited = base, set()
            while node != last_base:
                if node in visited or node not in edges_dic:
                    is_tree = False
                    break
                visited.add(node)
                node = edges_dic[node][-1]
            if not is_tree:
                break
        if not is_tree:
            continue
        # Walk.
        used_dic = {base: 0 for base in edges_dic}
        shuffled, node = [seq[0]], seq[0]
        for _ in range(len(seq) - 1):
            next_node = edges_dic[node][used_dic[node]]
            used_dic[node] += 1
            shuffled.append(next_node)
            node = next_node
        return "".join(shuffled)

    return seq


################################################################################

def read_in_slm_cm_blocks(cm_file):
    """
    Read in covariance models of stem-loop models (<RBP>_SLM<n>) only.

    Returns dictionary:
    motif ID -> covariance model text

    >>> blocks_dic = read_in_slm_cm_blocks("../rbpbench/content/str_motifs.2.cm")
    >>> "RBMS1_SLM1" in blocks_dic, any(k.startswith("RF") for k in blocks_dic)
    (True, False)
    >>> blocks_dic["RBMS1_SLM1"].startswith("INFERNAL"), blocks_dic["RBMS1_SLM1"].count("INFERNAL")
    (True, 1)

    """
    blocks_dic = {}

    with open(cm_file) as f:
        cm_text = f.read()
    for block in re.split(r"(?m)^(?=INFERNAL)", cm_text):
        match = re.search(r"(?m)^NAME\s+(\S+_SLM\d+)", block)
        if match:
            blocks_dic.setdefault(match.group(1), []).append(block)

    return {k: "".join(v) for k, v in blocks_dic.items()}


################################################################################

def read_in_rbp_meme_ids(ids_file):
    """
    Read in sequence (MEME) motif IDs of each RBP from motif database info table.

    >>> rbp2ids_dic = read_in_rbp_meme_ids("../rbpbench/content/rbp_motif2name_ids.2.txt")
    >>> "PUM2_1" in rbp2ids_dic["PUM2"], "RF00032" in sum(rbp2ids_dic.values(), [])
    (True, False)

    """
    rbp2ids_dic = {}

    with open(ids_file) as f:
        for line in f:
            cols = line.rstrip("\n").split("\t")
            if cols[0] != "RBP_motif_ID" and cols[2] == "meme":
                rbp2ids_dic.setdefault(cols[1], []).append(cols[0])

    return rbp2ids_dic


################################################################################

def read_in_runs(runs_tsv):
    """
    Read in HTR-SELEX runs table (stem_loop_cm_runs.tsv).

    Returns dictionary:
    RBP -> (run ID, selection description)

    >>> read_in_runs("stem_loop_cm_runs.tsv")["DAZ1"]
    ('ERR2504110', 'TGGCCT40NATTT AAG cycle 3')

    """
    runs_dic = {}

    with open(runs_tsv) as f:
        for line in f.readlines()[1:]:
            cols = line.rstrip("\n").split("\t")
            runs_dic[cols[0]] = (cols[1], "%s %s cycle %s" %(cols[2], cols[3], cols[4]))

    return runs_dic


################################################################################

def write_fasta(seqs, out_fa):
    """Write sequences to FASTA file (sequence IDs = indices)."""
    with open(out_fa, "w") as f:
        for i, seq in enumerate(seqs):
            f.write(">%i\n%s\n" %(i, seq))


################################################################################

def get_cmsearch_scores(cm_file, seqs_fa):
    """
    Run cmsearch (top strand, bit score threshold -30, no filters).

    Returns dictionary:
    (motif ID, sequence ID) -> best bit score

    """
    tbl_file = os.path.join(os.path.dirname(seqs_fa), "hits.tbl")
    cmd = ["cmsearch", "-g", "--toponly", "--tformat", "fasta", "--max",
           "-T", "-30", "--incT", "-30", "--tblout", tbl_file, cm_file, seqs_fa]
    proc = subprocess.run(cmd, capture_output=True, text=True)
    assert proc.returncode == 0, proc.stderr[-1500:]

    scores_dic = {}
    with open(tbl_file) as f:
        for line in f:
            if line.startswith("#"):
                continue
            cols = line.split()
            if len(cols) >= 16:
                key = (cols[3], cols[0])
                scores_dic[key] = max(scores_dic.get(key, -1e9), float(cols[14]))

    return scores_dic


################################################################################

def get_fimo_scores(meme_file, seqs_fa, motif_ids):
    """
    Run FIMO for motif_ids (forward strand, p-value threshold 0.2).

    Returns dictionary:
    (motif ID, sequence ID) -> best score

    """
    motif_args = []
    for motif_id in motif_ids:
        motif_args += ["--motif", motif_id]
    cmd = ["fimo", "--norc", "--verbosity", "1", "--skip-matched-sequence",
           "--text", "--thresh", "0.2"] + motif_args + [meme_file, seqs_fa]
    proc = subprocess.run(cmd, capture_output=True, text=True)

    scores_dic = {}
    for line in proc.stdout.splitlines()[1:]:
        cols = line.split("\t")
        if len(cols) > 6:
            key = (cols[0], cols[2])
            scores_dic[key] = max(scores_dic.get(key, -1e9), float(cols[6]))

    return scores_dic


################################################################################

def get_fpr_levels(neg_scores):
    """
    Get [(threshold, false positive rate with >= threshold)], strictest first
    (returned with the sorted negative scores).

    >>> get_fpr_levels([1, 2, 2, 3])
    ([1, 2, 2, 3], [(3, 0.25), (2, 0.75), (1, 1.0)])

    """
    sorted_neg = sorted(neg_scores)
    n_neg = len(sorted_neg)

    return sorted_neg, [(thr, (n_neg - bisect.bisect_left(sorted_neg, thr)) / n_neg) for thr in sorted(set(sorted_neg), reverse=True)]


################################################################################

def get_operating_point(pos_scores, neg_scores, fpr):
    """
    Get (detection rate, realised false positive rate, saturated) at the
    loosest threshold with false positive rate <= fpr. Saturated: even the
    highest score admits more than fpr.

    >>> get_operating_point([3, 3, 2, 1], [1, 1, 1, 2], 0.25)
    (0.75, 0.25, False)
    >>> get_operating_point([3], [3, 3], 0.1)
    (1.0, 1.0, True)

    """
    _, fpr_levels = get_fpr_levels(neg_scores)
    sorted_pos = sorted(pos_scores)

    def get_detection_rate(thr):
        return (len(sorted_pos) - bisect.bisect_left(sorted_pos, thr)) / len(sorted_pos)

    best = None
    for thr, level_fpr in fpr_levels:
        if level_fpr <= fpr:
            best = (thr, level_fpr)
        else:
            break

    if best is None:  # even the top score is over budget
        thr, level_fpr = fpr_levels[0]
        return get_detection_rate(thr), level_fpr, True

    return get_detection_rate(best[0]), best[1], False


################################################################################

def get_union_detection(motif_ids, scores_dic, fpr):
    """
    Get detections when any motif fires, at a realised union FPR <= budget.

    Each motif gets the strictest threshold that keeps its own false positive
    rate at or below q, and q is raised until the union reaches the budget.
    Saturated motifs are not used.

    scores_dic: motif ID -> {"pos": positive scores, "neg": negative scores}

    Returns (detection rate, false positive rate).

    Two models that each find a different positive, and a different negative:

    >>> scores_dic = {"m1": {"pos": [5, 1, 1, 1], "neg": [1, 1, 1, 2]},
    ...               "m2": {"pos": [1, 5, 1, 1], "neg": [1, 1, 2, 1]}}
    >>> get_union_detection(["m1", "m2"], scores_dic, 0.5)
    (0.5, 0.5)
    >>> get_union_detection(["m1", "m2"], scores_dic, 0.1)  # both models saturated at this budget
    (0.0, 0.0)

    """
    motif_ids = [k for k in motif_ids if not get_operating_point(scores_dic[k]["pos"], scores_dic[k]["neg"], fpr)[2]]
    if not motif_ids:
        return 0.0, 0.0

    n_seqs = len(scores_dic[motif_ids[0]]["pos"])
    fpr_levels_dic = {k: get_fpr_levels(scores_dic[k]["neg"])[1] for k in motif_ids}

    def get_threshold(motif_id, max_fpr):
        best_thr = None
        for thr, level_fpr in fpr_levels_dic[motif_id]:
            if level_fpr <= max_fpr:
                best_thr = thr
            else:
                break
        return best_thr

    def get_rates(max_fpr):
        thr_dic = {k: get_threshold(k, max_fpr) for k in motif_ids}
        use_ids = [k for k in motif_ids if thr_dic[k] is not None]
        if not use_ids:
            return 0.0, 0.0
        n_pos_hits = sum(any(scores_dic[k]["pos"][i] >= thr_dic[k] for k in use_ids) for i in range(n_seqs))
        n_neg_hits = sum(any(scores_dic[k]["neg"][i] >= thr_dic[k] for k in use_ids) for i in range(n_seqs))
        return n_pos_hits / n_seqs, n_neg_hits / n_seqs

    # Bisection on per-motif FPR.
    low, high, best = 0.0, fpr, get_rates(0.0)
    for _ in range(20):
        mid = (low + high) / 2
        tp_rate, fp_rate = get_rates(mid)
        if fp_rate <= fpr:
            best, low = (tp_rate, fp_rate), mid
        else:
            high = mid

    return best


################################################################################

def main():
    parser = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    parser.add_argument("cm_file", help="Covariance models file (database 2)")
    parser.add_argument("meme_file", help="MEME motifs file (database 2)")
    parser.add_argument("ids_file", help="Motif database info table (database 2)")
    parser.add_argument("runs_tsv", help="HTR-SELEX runs table (stem_loop_cm_runs.tsv)")
    parser.add_argument("fq_dir", help="Folder with <run>.fq.gz files")
    parser.add_argument("out_dir", help="Output folder")
    parser.add_argument("n_reads", nargs="?", type=int, default=20000, help="Reads used per RBP (default: %(default)s)")
    args = parser.parse_args()

    os.makedirs(args.out_dir, exist_ok=True)
    rng = random.Random(7)
    runs_dic = read_in_runs(args.runs_tsv)
    rbp2meme_ids_dic = read_in_rbp_meme_ids(args.ids_file)
    cm_blocks_dic = read_in_slm_cm_blocks(args.cm_file)
    rbp2cm_ids_dic = {}
    for motif_id in cm_blocks_dic:
        rbp2cm_ids_dic.setdefault(motif_id.rsplit("_SLM", 1)[0], []).append(motif_id)

    print("reads found at <=%.1f%% false positives (fold enrichment)" %(100 * FPR))
    eval_rows, decision_rows = [], []

    for rbp in sorted(set(runs_dic) & set(rbp2cm_ids_dic)):
        run_id, selection = runs_dic[rbp]
        reads = read_in_fastq_reads(os.path.join(args.fq_dir, run_id + ".fq.gz"), args.n_reads, rng)
        shuffled = [dinuc_shuffle(seq, rng) for seq in reads]
        tmp_dir = tempfile.mkdtemp()
        seqs_fa = os.path.join(tmp_dir, "all.fa")
        write_fasta(reads + shuffled, seqs_fa)
        cm_file = os.path.join(tmp_dir, "all.cm")
        cm_ids = sorted(rbp2cm_ids_dic[rbp])
        meme_ids = rbp2meme_ids_dic.get(rbp, [])
        with open(cm_file, "w") as f:
            for motif_id in cm_ids:
                f.write(cm_blocks_dic[motif_id])
        cm_scores_dic = get_cmsearch_scores(cm_file, seqs_fa)
        fimo_scores_dic = get_fimo_scores(args.meme_file, seqs_fa, meme_ids)

        # Scores of reads (0 .. n-1) + shuffles (n .. 2n-1).
        def get_scores(scores_dic, motif_id, start, end, floor):
            return [scores_dic.get((motif_id, "%i" %(i)), floor) for i in range(start, end)]

        n_reads = len(reads)
        motif_scores_dic = {}
        for motif_id in cm_ids:
            motif_scores_dic[motif_id] = dict(type="cm", pos=get_scores(cm_scores_dic, motif_id, 0, n_reads, FLOOR_CM),
                                              neg=get_scores(cm_scores_dic, motif_id, n_reads, 2 * n_reads, FLOOR_CM))
        for motif_id in meme_ids:
            motif_scores_dic[motif_id] = dict(type="meme", pos=get_scores(fimo_scores_dic, motif_id, 0, n_reads, FLOOR_FIMO),
                                              neg=get_scores(fimo_scores_dic, motif_id, n_reads, 2 * n_reads, FLOOR_FIMO))
        with gzip.open(os.path.join(args.out_dir, "scores_%s.json.gz" %(rbp)), "wt") as f:
            json.dump(dict(rbp=rbp, run=run_id, selection=selection, motifs=motif_scores_dic), f)

        # Criterion A: per model.
        print("\n%s  (%s, %s, %i reads)" %(rbp, run_id, selection, n_reads))
        passed_ids = []
        for motif_id in cm_ids + sorted(meme_ids):
            is_cm = motif_scores_dic[motif_id]["type"] == "cm"
            tp_rate, fp_rate, saturated = get_operating_point(motif_scores_dic[motif_id]["pos"], motif_scores_dic[motif_id]["neg"], FPR)
            enrichment = tp_rate / fp_rate if fp_rate else float("inf")
            passed = is_cm and enrichment >= MIN_ENRICH and not saturated
            if passed:
                passed_ids.append(motif_id)
            print("  %-4s %-14s %6.2f%%  %7.1fx %s %s" %("CM" if is_cm else "PWM", motif_id, 100 * tp_rate, enrichment,
                                                       "saturated" if saturated else "         ",
                                                       "pass" if passed else ("fail" if is_cm else "")))
            if is_cm:
                eval_rows.append([rbp, motif_id, run_id, selection, "%.2f%%" %(100 * tp_rate),
                                  "%.3f%%" %(100 * fp_rate), "%.1f" %(enrichment), "pass" if passed else "fail"])

        # Criterion B: per RBP.
        tp_seq, fp_seq = get_union_detection(sorted(meme_ids), motif_scores_dic, FPR)
        tp_both, fp_both = get_union_detection(sorted(meme_ids) + passed_ids, motif_scores_dic, FPR)
        gain = "adds" if tp_both > tp_seq + 1e-12 else "no gain"
        print("  sequence motifs only : %6.2f%% of reads (%.3f%% shuffles)" %(100 * tp_seq, 100 * fp_seq))
        print("  + stem-loop models   : %6.2f%% of reads (%.3f%% shuffles)  -> %s" %(100 * tp_both, 100 * fp_both, gain))
        decision_rows.append([rbp, run_id, selection, "%.2f%%" %(100 * tp_seq), "%.2f%%" %(100 * tp_both),
                              str(len(passed_ids)), gain])

    with open(os.path.join(args.out_dir, "stem_loop_cm_eval.tsv"), "w") as f:
        f.write("RBP\tmotif_id\tENA_run\tselection\treads_found\tfalse_positives\tfold_enrichment\tverdict\n")
        for row in eval_rows:
            f.write("\t".join(row) + "\n")
    with open(os.path.join(args.out_dir, "stem_loop_cm_decision.tsv"), "w") as f:
        f.write("RBP\tENA_run\tselection\tsequence_motifs_only\tplus_stem_loop_models\tmodels_added\tverdict\n")
        for row in decision_rows:
            f.write("\t".join(row) + "\n")

    failed_ids = [row[1] for row in eval_rows if row[7] == "fail"]
    print("\n%i models tested, %i below %gx: %s" %(len(eval_rows), len(failed_ids), MIN_ENRICH, ", ".join(failed_ids) or "-"))
    print("models of RBPs without reads in the run table (not tested here, see stem_loop_cm_cross_check.py):",
          ", ".join(sorted(k for rbp in set(rbp2cm_ids_dic) - set(runs_dic) for k in rbp2cm_ids_dic[rbp])) or "-")
    print("->", args.out_dir)


################################################################################

if __name__ == "__main__":
    main()
