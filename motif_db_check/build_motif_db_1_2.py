#!/usr/bin/env python3
"""
Build motif databases 2 (comprehensive) and 1 (compact).

Usage: build_motif_db_1_2.py DB4_DIR RBPBENCH_REPO TRANSCRIPTS_FA GENOME_FA
                             TRANSCRIPT_REGIONS_DIR PEAKS_DIR OUT_DIR

DB4_DIR                 output folder of build_motif_db_4.py (working version "4")
TRANSCRIPTS_FA          transcript sequences (one transcript per gene)
GENOME_FA, TRANSCRIPT_REGIONS_DIR, PEAKS_DIR   see g4_eclip_test.py

Database 2 = version 4 + RNAcompete motifs of Ray et al. 2013 (legacy database
13), if their hits differ from all motifs of the same RBP already included.
Two motifs "report the same hits" if >= 80% of the hits of each motif overlap
with hits of the other one (6 Mb transcript sequence, FIMO default settings of
RBPBench). Added motifs have to pass the checks of build_motif_db_4.py.

Database 1 = at most 2 sequence motifs + 2 structure motifs per RBP.
Sequence motifs of an RBP are ranked by (in this order)
  1) eCLIP support: hits enriched in peaks of the RBP (>= 1.5x, z >= 3),
     compared to peaks of other RBPs with same region type + G and C content
  2) number of independent experiments (references)
  3) expected FIMO sensitivity >= 25%
  4) eCLIP enrichment, then motif ID order
The best motif is always taken, the second one is the next best motif that
  - reports mostly different hits (< 50% overlap in both directions), and
  - has own evidence: eCLIP support, or >= 2 experiments, or (RBP without eCLIP
    peaks) as many experiments as the best motif.
Structure motifs are ranked by their read test (stem_loop_cm_eval.tsv).

Regex motifs (REGEX_MOTIFS below, motif type "regex") are added to both
databases: written to regex_motifs.<db>.tsv, and appended to the info table
(rbp_motif2name_ids.<db>.txt, after MEME + CM motifs). Gene ID + function IDs
are taken from the RBP's other motifs ("-" for pseudo-RBP ID G4).

"""

import argparse
import csv
import glob
import multiprocessing as mp
import os
import random
import re
import subprocess
import sys
import tempfile
from collections import defaultdict, OrderedDict

import numpy as np

sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import g4_eclip_test as ec
from motif_utils import read_in_meme_motifs, get_motif_consensus, trim_motif, make_fimo_check, get_meme_block, MEME_HEADER


# Motif checks (as in build_motif_db_4.py).
MIN_LEN = 6              # min. motif length after trimming uninformative ends
MAX_P = 0.0005           # FIMO p-value threshold of RBPBench
MIN_RECALL = 0.25        # below: comment "low FIMO sensitivity"
MIN_RECALL_NEW = 0.10    # min. expected FIMO sensitivity of added motifs
# Hit overlaps.
SAME = .8                # mutual hit overlap of motifs reporting the same hits
OVER = .5                # max. hit overlap of second database 1 motif with best motif
TR_NT = 6000000          # transcript sequence used for hit overlaps (nt)
# eCLIP support.
TOP_PEAKS = 2000         # windows of best peaks used per peak set
MIN_PEAK_WINDOWS = 300   # min. # windows of a peak set
MIN_ECLIP_OE, MIN_ECLIP_Z = 1.5, 3
# RNAcompete RBP names (Ray et al. 2013) -> database names.
ALIAS_DIC = {"BRUNOL4": "CELF4", "BRUNOL5": "CELF5", "BRUNOL6": "CELF6", "HNRPLL": "HNRNPLL"}

INFO_HEADER = "RBP_motif_ID\tRBP_name\tMotif_type\tOrganism\tGene_ID\tFunction_IDs\tReference\tExperiment\tComments\n"


# Regex motifs: motif ID, RBP ID, regex (RNA letters are converted to DNA),
# references, experiments, comment.
REGEX_MOTIFS = [
    ("IGF2BP1_RE1", "IGF2BP1", "CGGAC.{10,25}[CA]CA[CU]", "22215810", "-", "bipartite KH34 zipcode element (CGGAC + [CA]CA[CU], 10-25 nt spacer)"),
    ("IGF2BP1_RE2", "IGF2BP1", "[CA]CA[CU].{10,25}CGGAC", "22215810", "-", "bipartite KH34 zipcode element (reverse element order)"),
    ("IGF2BP2_RE1", "IGF2BP2", "[GCA][AC]A[AUC][AU]CA", "23846655", "RNAcompete", "RNAcompete-derived regex"),
    ("IGF2BP3_RE1", "IGF2BP3", "GGC.{15,25}CA.{7,20}CA.{15,25}GGC.{2,8}[CA]{4}", "31118463", "-", "clustered multi-element binding pattern"),
    ("IGF2BP3_RE2", "IGF2BP3", "A[AC]A[ACU][AU]CA", "23846655", "RNAcompete", "RNAcompete-derived regex"),
    # Tested on ENCODE eCLIP peaks (regex_eclip_test.py, see README.md): enriched in peaks of the target RBP,
    # more than the core element alone.
    ("QKI_RE1", "QKI", "ACUAA[CU].{1,20}UAA[CU]", "16041388", "SELEX",
     "bipartite QKI response element NACUAAY-N(1-20)-UAAY; eCLIP: O/E 24-34 vs. peaks of other RBPs (core ACUAAY alone: 11-15)"),
    ("TARDBP_RE1", "TARDBP", "(UG){6,}", "11470789", "-",
     ">= 6 UG repeats (minimum for TDP-43 binding); eCLIP: O/E 7.0-10.9 vs. peaks of other RBPs ((UG)3: 3.7-4.5)"),
    ("ELAVL1_RE1", "ELAVL1", "UUAUUUAUU", "7891716", "-",
     "ARE nonamer (minimal destabilizing AU-rich element); assigned to ELAVL1 by eCLIP: O/E 6.5, rank 1 of 148 peak sets (AUUUA alone: 1.05); also enriched in peaks of other U-rich binders"),
    ("ELAVL1_RE2", "ELAVL1", "[AU]{2}UUAUUUAUU[AU]{2}", "29077946", "-",
     "ARE 13-mer WWUUAUUUAUUWW (proposed minimal functional ARE, as cited in ARED-Plus 29077946); eCLIP: O/E 12.4, rank 1 of 148 peak sets (nonamer UUAUUUAUU: 6.5; ARED pattern WWWWAUUUAWWWW: 3.2); hits are a subset of ELAVL1_RE1 hits"),
    ("MBNL1_RE1", "MBNL1", "[CU]GC[CU](?:.{0,12}[CU]GC[CU]){2}", "20071745", "SELEX",
     "cluster of 3 YGCY motifs within ~40 nt (YGCY: 20071745; cluster rule defined in motif_db_check, not from the paper); eCLIP: O/E 4.5, rank 1 of 148 peak sets (single YGCY: 1.08)"),
    # Not tested on eCLIP peaks (no ENCODE NOVA1 eCLIP data), spacing derived from ENCODE NOVA1 RBNS (rbns_cluster_test.py).
    ("NOVA1_RE1", "NOVA1", "[CU]CA[CU].{0,8}[CU]CA[CU]", "17065982;10811881", "RBNS_ENCODE",
     "2 YCAY motifs within 8 nt (YCAY clusters: 17065982; spacing rule defined in motif_db_check from ENCODE NOVA1 RBNS ENCSR834CED, not from the paper); RBNS (5 nM): reads with 1 YCAY 1.9-fold enriched, 2 YCAY 7.7-fold (similar for 0-8 nt gaps), >= 3 YCAY 23-fold; not tested on CLIP data (no ENCODE NOVA1 eCLIP)"),
    ("G4_RE1", "G4", "G{3,}[ACGT]{1,7}G{3,}[ACGT]{1,7}G{3,}[ACGT]{1,7}G{3,}", "-", "-",
     "putative G-quadruplex forming sequence (4 runs of >= 3 G, loops 1-7 nt); pseudo-RBP ID G4, not a protein"),
]


################################################################################

def get_regex_motif_rows(info_dic):
    """
    Get info table rows + regex_motifs.tsv rows for REGEX_MOTIFS
    (info_dic: motif ID -> info row). RNA letters are converted to DNA.
    Gene ID + function IDs are taken from the RBP's other motifs ("-" if the
    RBP has none).

    >>> info_dic = {"QKI_1": ["QKI_1", "QKI", "meme", "human", "ENSG00000112531", "SR;RSD", "1", "SELEX", "-"]}
    >>> info_rows, regex_rows = get_regex_motif_rows(info_dic)
    >>> [r for r in info_rows if r[1] == "QKI"][0][:8]
    ['QKI_RE1', 'QKI', 'regex', 'human', 'ENSG00000112531', 'SR;RSD', '16041388', 'SELEX']
    >>> [r for r in info_rows if r[1] == "G4"][0][4:6]
    ['-', '-']
    >>> [r for r in regex_rows if r[0] in ("QKI_RE1", "TARDBP_RE1")]
    [['QKI_RE1', 'ACTAA[CT].{1,20}TAA[CT]', 'sequence'], ['TARDBP_RE1', '(TG){6,}', 'sequence']]

    """
    rbp_info_dic = {}
    for row in info_dic.values():
        rbp_info_dic.setdefault(row[1], row)

    info_rows, regex_rows = [], []
    for motif_id, rbp, regex, pmids, experiments, comment in REGEX_MOTIFS:
        assert motif_id not in info_dic, "regex motif ID %s already used" %(motif_id)
        dna_regex = regex.replace("U", "T")
        re.compile(dna_regex)
        gene_id, func_ids = (rbp_info_dic[rbp][4], rbp_info_dic[rbp][5]) if rbp in rbp_info_dic else ("-", "-")
        info_rows.append([motif_id, rbp, "regex", "human", gene_id, func_ids, pmids, experiments, comment])
        regex_rows.append([motif_id, dna_regex, "sequence"])

    return info_rows, regex_rows


################################################################################

def read_in_info_rows(info_file):
    """
    Read in motif database info table rows (without header).

    >>> rows = read_in_info_rows("../rbpbench/content/rbp_motif2name_ids.2.txt")
    >>> rows[0][0] != "RBP_motif_ID", len(rows[0])
    (True, 9)

    """
    with open(info_file) as f:
        return [row for row in csv.reader(f, delimiter="\t") if row and row[0] != "RBP_motif_ID"]


################################################################################

def write_transcript_sample(tr_fa, out_fa, max_nt=TR_NT):
    """
    Write random transcripts (first 5000 nt, >= 200 nt) until max_nt is
    reached. Transcripts are placed on one coordinate axis, 100 nt apart.

    Returns dictionary transcript ID -> offset on the axis.

    """
    seqs = []
    with open(tr_fa) as f:
        for line in f:
            if line[0] == ">":
                seqs.append([line[1:].split()[0], []])
            else:
                seqs[-1][1].append(line.strip().upper().replace("U", "T"))
    random.Random(1).shuffle(seqs)

    offsets_dic = {}
    total_nt = 0
    with open(out_fa, "w") as f:
        for seq_id, seq_parts in seqs:
            seq = "".join(seq_parts)[:5000]
            if len(seq) < 200:
                continue
            f.write(">%s\n%s\n" %(seq_id, seq))
            offsets_dic[seq_id] = total_nt
            total_nt += len(seq) + 100
            if total_nt > max_nt:
                break

    return offsets_dic


################################################################################

def run_fimo(motifs_dic, seqs_fa, tmp_dir, content_dir, n_procs=10):
    """
    Run FIMO with default settings of RBPBench (n_procs runs in parallel).

    Returns dictionary:
    motif ID -> list of hits (sequence ID, start (0-based), end)

    """
    motif_ids = list(motifs_dic)
    bg_file = os.path.join(content_dir, "fimo_nt_freqs.ensembl_mpt.txt")
    procs = []

    for i in range(n_procs):
        meme_file = os.path.join(tmp_dir, "m%i.meme" %(i))
        with open(meme_file, "w") as f:
            f.write(MEME_HEADER + "".join(get_meme_block(k, "x", motifs_dic[k]) for k in motif_ids[i::n_procs]))
        cmd = "fimo --norc --verbosity 1 --skip-matched-sequence --text --bfile %s --thresh %s %s %s 2>/dev/null | cut -f1,3-5 > %s" \
              %(bg_file, MAX_P, meme_file, seqs_fa, meme_file + ".tsv")
        procs.append(subprocess.Popen(cmd, shell=True))
    for proc in procs:
        assert proc.wait() == 0, "FIMO call failed"

    hits_dic = defaultdict(list)
    for i in range(n_procs):
        with open(os.path.join(tmp_dir, "m%i.meme.tsv" %(i))) as f:
            for line in f:
                cols = line.rstrip("\n").split("\t")
                if cols[0] != "motif_id":
                    hits_dic[cols[0]].append((cols[1], int(cols[2]) - 1, int(cols[3])))

    return hits_dic


################################################################################

def get_covered_hits(hits1_arr, hits2_arr):
    """
    Which hits of motif 1 overlap a hit of motif 2 (>= 80% of the shorter
    motif)? Hit arrays: (start, end) rows, sorted by start, same hit length
    within each array.

    >>> hits1_arr = np.array([[0, 6], [100, 106]])
    >>> get_covered_hits(hits1_arr, np.array([[1, 7], [200, 206]])).tolist()  # 5 of 6 nt overlap
    [True, False]
    >>> get_covered_hits(hits1_arr, np.array([[2, 8]])).tolist()  # 4 of 6 nt overlap
    [False, False]

    """
    len1, len2 = hits1_arr[0, 1] - hits1_arr[0, 0], hits2_arr[0, 1] - hits2_arr[0, 0]
    min_ol = int(np.ceil(.8 * min(len1, len2)))

    # Motif 2 hits starting in [start1 + min_ol - len2, end1 - min_ol] overlap enough.
    return np.searchsorted(hits2_arr[:, 0], hits1_arr[:, 1] - min_ol, "right") > \
        np.searchsorted(hits2_arr[:, 0], hits1_arr[:, 0] + min_ol - len2, "left")


################################################################################

def get_eclip_windows(peaks_bed):
    """
    Get peak windows (best TOP_PEAKS first, see g4_eclip_test.py).

    Returns list of (matching key, window sequence).

    """
    windows = []
    used_bins = set()

    for _, chr_id, start, end, strand in ec.read_in_peaks(peaks_bed):
        center = (start + end) // 2
        if any((chr_id, strand, center // 101 + d) in used_bins for d in (-1, 0, 1)):
            continue
        annotation = ec.get_region_annotation(chr_id, strand, center)
        seq = ec.get_window_seq(chr_id, strand, center)
        if annotation is None or seq is None:
            continue
        used_bins.add((chr_id, strand, center // 101))
        windows.append((ec.get_match_key(annotation[0], seq), seq))
        if len(windows) >= TOP_PEAKS:
            break

    return windows


################################################################################

def get_eclip_support(motifs_dic, motif2rbp_dic, peaks_dir, tmp_dir, content_dir):
    """
    Get eCLIP support of motifs of RBPs with peaks: O/E (pseudocount 1) +
    z-score of windows with motif hits in peaks of the RBP, compared to peaks
    of other RBPs. For RBPs with several peak sets, the best supported set
    counts.

    Returns dictionary:
    motif ID -> (O/E, z-score, dataset)

    """
    peak_files = sorted(glob.glob(os.path.join(peaks_dir, "*.bed")))
    with mp.Pool(10) as pool:
        windows_dic = dict(zip(peak_files, pool.map(get_eclip_windows, peak_files, chunksize=1)))
    windows_dic = {f: w for f, w in windows_dic.items() if len(w) >= MIN_PEAK_WINDOWS}

    # All windows in one FASTA file, window ID = index.
    set_files = list(windows_dic)
    keys, set_idx = [], []
    n_windows = 0
    windows_fa = os.path.join(tmp_dir, "ec.fa")
    with open(windows_fa, "w") as f:
        for i, peak_file in enumerate(set_files):
            for key, seq in windows_dic[peak_file]:
                f.write(">%i\n%s\n" %(n_windows, seq))
                n_windows += 1
                keys.append(key)
                set_idx.append(i)
    keys, set_idx = np.array(keys, float), np.array(set_idx)
    set_rbps = [os.path.basename(f).split("_")[0] for f in set_files]
    print("eCLIP sets", len(set_files), "RBPs", len(set(set_rbps)), "windows", n_windows, flush=True)

    tested_dic = OrderedDict((k, m) for k, m in motifs_dic.items() if motif2rbp_dic[k] in set_rbps)
    hits_dic = run_fimo(tested_dic, windows_fa, tmp_dir, content_dir)
    support_dic = {}

    for motif_id in tested_dic:
        rbp = motif2rbp_dic[motif_id]
        hits_y = np.zeros((n_windows, 1))
        hits_y[sorted({int(hit[0]) for hit in hits_dic.get(motif_id, [])})] = 1
        other_sets = np.isin(set_idx, [i for i, r in enumerate(set_rbps) if r != rbp])
        results = []
        for i, set_rbp in enumerate(set_rbps):
            if set_rbp != rbp:
                continue
            in_set = set_idx == i
            obs, exp, z_scores, _ = ec.get_obs_exp(keys[in_set], hits_y[in_set], keys[other_sets], hits_y[other_sets])
            results.append(((obs[0] + 1) / (exp[0] + 1), z_scores[0], os.path.basename(set_files[i]).replace("_IDR_peaks.bed", "")))
        support_dic[motif_id] = max(results, key=lambda x: (x[0] >= MIN_ECLIP_OE and x[1] >= MIN_ECLIP_Z, x[0]))

    return support_dic


################################################################################

def main():
    parser = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    parser.add_argument("db4_dir", help="Output folder of build_motif_db_4.py")
    parser.add_argument("repo_dir", help="RBPBench repository folder")
    parser.add_argument("transcripts_fa", help="Transcript sequences (one transcript per gene)")
    parser.add_argument("genome_fa", help="Genome FASTA file")
    parser.add_argument("regions_dir", help="Transcript regions folder (see g4_eclip_test.py)")
    parser.add_argument("peaks_dir", help="Folder with eCLIP peak BED files (<RBP>_*.bed)")
    parser.add_argument("out_dir", help="Output folder")
    args = parser.parse_args()

    content_dir = os.path.join(args.repo_dir, "rbpbench/content")
    check_dir = os.path.join(args.repo_dir, "motif_db_check")
    fimo_check = make_fimo_check(content_dir, MAX_P)
    os.makedirs(args.out_dir, exist_ok=True)
    tmp_dir = tempfile.mkdtemp()

    info_dic = OrderedDict((row[0], row) for row in read_in_info_rows(os.path.join(args.db4_dir, "rbp_motif2name_ids.4.txt")))
    motifs_dic = read_in_meme_motifs(os.path.join(args.db4_dir, "human_rbp_motifs_curated_6plus.meme"))
    ray_motifs_dic = read_in_meme_motifs(os.path.join(content_dir, "Ray2013_rbp_Homo_sapiens.dna_encoded.meme"))
    ray_info_dic = {row[0]: row for row in read_in_info_rows(os.path.join(content_dir, "rbp_motif2name_ids.13.txt"))}
    motif2rbp_dic = {k: info_dic[k][1] for k in motifs_dic}
    motif2rbp_dic.update({k: ALIAS_DIC.get(ray_info_dic[k][1], ray_info_dic[k][1]) for k in ray_motifs_dic})
    rbp_info_dic = {row[1]: row for row in info_dic.values()}

    # Hits on transcripts (one coordinate axis).
    tr_fa = os.path.join(tmp_dir, "tr.fa")
    offsets_dic = write_transcript_sample(args.transcripts_fa, tr_fa)
    hits_dic = run_fimo(OrderedDict(list(motifs_dic.items()) + list(ray_motifs_dic.items())), tr_fa, tmp_dir, content_dir)
    hits_dic = {k: np.array(sorted((offsets_dic[seq_id] + s, offsets_dic[seq_id] + e) for seq_id, s, e in hits))
                for k, hits in hits_dic.items()}
    assert len(hits_dic) == len(motifs_dic) + len(ray_motifs_dic), "motifs without hits on transcripts"

    def get_overlap(motif_id1, motif_id2):
        """Fraction of motif 1 hits overlapping motif 2 hits."""
        return get_covered_hits(hits_dic[motif_id1], hits_dic[motif_id2]).mean()

    # Database 2: add RNAcompete motifs of Ray et al. 2013 if hits differ from all motifs of the RBP.
    rbp2motifs_dic = defaultdict(list)
    for motif_id in motifs_dic:
        rbp2motifs_dic[motif2rbp_dic[motif_id]].append(motif_id)
    ray_log = []

    for motif_id, motif_arr in ray_motifs_dic.items():
        rbp = motif2rbp_dic[motif_id]
        assert rbp in rbp_info_dic, "RNAcompete RBP %s not in database" %(rbp)
        rncmpt_id = motif_id.split("_")[-1]
        best_pval, recall = fimo_check(motif_arr)
        best_ol, best_id = max([(min(get_overlap(motif_id, k), get_overlap(k, motif_id)), k) for k in rbp2motifs_dic[rbp]], default=(0, "-"))
        cited = [k for k in rbp2motifs_dic[rbp] if k in info_dic and rncmpt_id in info_dic[k][8]]
        if best_ol >= SAME:
            decision = "same hits as existing motif"
        elif len(trim_motif(motif_arr)) < MIN_LEN or best_pval > MAX_P or recall < MIN_RECALL_NEW:
            decision = "not added: too short or not detectable with FIMO"
        else:
            decision = "added"
            rbp2motifs_dic[rbp].append(motif_id)
            motifs_dic[motif_id] = motif_arr
            comment = "RNAcompete matrix of Ray et al. 2013"
            if cited:
                comment += ", CISBP-RNA 2.0 version of same experiment: " + ", ".join(cited)
            if recall < MIN_RECALL:
                comment += "; low FIMO sensitivity (%i%%)" %(round(100 * recall))
            info_dic[motif_id] = [motif_id, rbp, "meme", "human", rbp_info_dic[rbp][4], rbp_info_dic[rbp][5], "23846655", "RNAcompete", comment]
        ray_log.append([motif_id, rbp, get_motif_consensus(motif_arr), decision, best_id, "%.2f" %(best_ol),
                        ",".join(cited) or "-", "%.2g" %(best_pval), "%.2f" %(recall)])

    with open(os.path.join(args.out_dir, "motif_db_2_rnacompete.tsv"), "w") as f:
        f.write("motif_id\trbp\tconsensus\tdecision\tmost_similar_motif\tmutual_hit_overlap\tsame_experiment_in_db\tperfect_match_pval\texpected_sensitivity\n")
        for row in ray_log:
            f.write("\t".join(row) + "\n")

    # eCLIP support.
    ec.init_genome_regions(args.genome_fa, args.regions_dir)
    eclip_dic = get_eclip_support(motifs_dic, motif2rbp_dic, args.peaks_dir, tmp_dir, content_dir)

    # Database 1: rank sequence motifs per RBP, take best + second motif.
    rank_dic, choice_dic = {}, {}
    for rbp, motif_ids in rbp2motifs_dic.items():
        for i, motif_id in enumerate(motif_ids):
            eclip = eclip_dic.get(motif_id)
            supported = bool(eclip and eclip[0] >= MIN_ECLIP_OE and eclip[1] >= MIN_ECLIP_Z)
            n_refs = len(set(info_dic[motif_id][6].split(";")) - {"-"})
            rank_dic[motif_id] = (supported, n_refs, fimo_check(motifs_dic[motif_id])[1] >= MIN_RECALL, eclip[0] if eclip else 0, -i)
        ranked_ids = sorted(motif_ids, key=lambda k: rank_dic[k], reverse=True)
        best_id = ranked_ids[0]
        choice_dic[best_id] = "best motif"
        for motif_id in ranked_ids[1:]:
            overlap = max(get_overlap(motif_id, best_id), get_overlap(best_id, motif_id))
            supported, n_refs = rank_dic[motif_id][:2]
            if overlap >= OVER:
                choice_dic[motif_id] = "-: overlaps %s (%.2f)" %(best_id, overlap)
            elif list(choice_dic.values()).count("second motif of " + rbp):
                choice_dic[motif_id] = "-: already two motifs"
            elif supported or n_refs >= 2 or (motif_id not in eclip_dic and n_refs >= rank_dic[best_id][1]):
                choice_dic[motif_id] = "second motif of " + rbp
            else:
                choice_dic[motif_id] = "-: less evidence than " + best_id

    # Database 1: best 2 structure motifs per RBP (fold enrichment in read test).
    rbp2cms_dic = defaultdict(list)
    with open(os.path.join(check_dir, "stem_loop_cm_eval.tsv")) as f:
        fold_dic = {row["motif_id"]: float(row["fold_enrichment"]) for row in csv.DictReader(f, delimiter="\t")
                    if re.fullmatch(r"[\d.]+", row["fold_enrichment"])}
    for motif_id, row in info_dic.items():
        if row[2] == "cm":
            rbp2cms_dic[row[1]].append(motif_id)
    db1_cm_ids = {k for cm_ids in rbp2cms_dic.values() for k in sorted(cm_ids, key=lambda k: -fold_dic.get(k, 0))[:2]}

    with open(os.path.join(args.out_dir, "motif_db_1_selection.tsv"), "w") as f:
        f.write("motif_id\trbp\tconsensus\tin_db_1\treason\texperiments\teclip_enrichment\teclip_z\teclip_dataset\thits_per_mb\n")
        for rbp in sorted(rbp2motifs_dic):
            for motif_id in rbp2motifs_dic[rbp]:
                eclip = eclip_dic.get(motif_id)
                choice = choice_dic[motif_id]
                eclip_cols = ["%.2f" %(eclip[0]), "%.1f" %(eclip[1]), eclip[2]] if eclip else ["-"] * 3
                f.write("\t".join([motif_id, rbp, get_motif_consensus(motifs_dic[motif_id]), "no" if choice[0] == "-" else "yes",
                                   choice.replace("-: ", "").replace(" of " + rbp, ""), str(rank_dic[motif_id][1])] +
                                  eclip_cols + ["%.0f" %(len(hits_dic[motif_id]) / 6)]) + "\n")
        for rbp in sorted(rbp2cms_dic):
            for motif_id in rbp2cms_dic[rbp]:
                f.write("\t".join([motif_id, rbp, "-", "yes" if motif_id in db1_cm_ids else "no", "structure motif",
                                   str(len(info_dic[motif_id][6].split(";"))), "-", "-", "-", "-"]) + "\n")

    # Write databases.
    def get_natural_key(motif_id):
        return (info_dic[motif_id][1], [(0, int(x), "") if x.isdigit() else (1, 0, x) for x in re.split(r"(\d+)", motif_id)])

    with open(os.path.join(args.db4_dir, "str_motifs.4.cm")) as f:
        cm_blocks = re.split(r"(?=^INFERNAL)", f.read(), flags=re.M)
    cm_blocks_dic = {re.search(r"^ACC\s+(\S+)", block, re.M).group(1): block for block in cm_blocks if block.strip()}
    regex_info_rows, regex_rows = get_regex_motif_rows(info_dic)

    for db_nr, in_db, meme_name in ((2, lambda k: True, "human_rbp_motifs_comprehensive.meme"),
                                    (1, lambda k: k in db1_cm_ids or choice_dic.get(k, "-")[0] != "-", "human_rbp_motifs_compact.meme")):
        meme_ids = sorted([k for k in info_dic if info_dic[k][2] == "meme" and in_db(k)], key=get_natural_key)
        cm_ids = [k for k in info_dic if info_dic[k][2] == "cm" and in_db(k)]
        with open(os.path.join(args.out_dir, meme_name), "w") as f:
            f.write(MEME_HEADER + "".join(get_meme_block(k, motif2rbp_dic[k], motifs_dic[k]) for k in meme_ids))
        with open(os.path.join(args.out_dir, "rbp_motif2name_ids.%i.txt" %(db_nr)), "w") as f:
            f.write(INFO_HEADER)
            for motif_id in meme_ids + cm_ids:
                f.write("\t".join(info_dic[motif_id]) + "\n")
            for row in regex_info_rows:
                f.write("\t".join(row) + "\n")
        with open(os.path.join(args.out_dir, "str_motifs.%i.cm" %(db_nr)), "w") as f:
            f.write("".join(cm_blocks_dic[k] for k in cm_ids))
        with open(os.path.join(args.out_dir, "regex_motifs.%i.tsv" %(db_nr)), "w") as f:
            f.write("RBP_motif_ID\tRegex\tRegex_type\n")
            for row in regex_rows:
                f.write("\t".join(row) + "\n")
        print("database", db_nr, "| motifs", len(meme_ids) + len(cm_ids) + len(regex_rows), "MEME", len(meme_ids), "CM", len(cm_ids),
              "regex", len(regex_rows), "| RBPs", len({info_dic[k][1] for k in meme_ids + cm_ids} | {r[1] for r in regex_info_rows}))

    print("RNAcompete:", {d: sum(r[3] == d for r in ray_log) for d in sorted({r[3] for r in ray_log})})
    eclip_rbps = [rbp for rbp in rbp2motifs_dic if any(k in eclip_dic for k in rbp2motifs_dic[rbp])]
    print("RBPs with eCLIP:", len(eclip_rbps), "| best motif supported:",
          sum(rank_dic[max(rbp2motifs_dic[rbp], key=lambda k: rank_dic[k])][0] for rbp in eclip_rbps))


################################################################################

if __name__ == "__main__":
    main()
