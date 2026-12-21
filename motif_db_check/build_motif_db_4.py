#!/usr/bin/env python3
"""
Build working version "4" of the curated motif database, from which the final
databases 1 + 2 (--motif-db 1 / 2) are made by build_motif_db_1_2.py.
"Databases 1 + 2" in this script + its output = legacy databases 11 + 12.

Usage: build_motif_db_4.py SRC_DIR RBPBENCH_REPO OUT_DIR

SRC_DIR contains:
  cis/RBP_Information_all_motifs.txt, cis/pwms_all_motifs/   CISBP-RNA 2.0 human bulk download
  dl/oRNAment_motif_ppms.meme, dl/Motif.Info.tsv             oRNAment v2 download
  attract/ATtRACT_db.txt                                     ATtRACT (assay infos for literature motifs)
(get them with download_sources.sh SRC_DIR)
Further inputs (in this folder): flagged_motifs.tsv, all_motifs.tsv (eCLIP AUCs), rbp_functions_added.tsv,
stem_loop_models.tsv

Steps
1) Take MEME motifs of database 2 (keep motif IDs). Remove motifs listed in
   flagged_motifs.tsv, RBNS motifs without support, motifs failing check.
2) Add directly measured human motifs (CISBP-RNA 2.0, oRNAment v2) under new
   motif IDs (numbers never used in databases 1 + 2 for another motif).
3) Same motif from several sources -> one motif, all references kept.
4) Reference + Experiment columns have same order (one experiment per reference).

Output files (OUT_DIR): human_rbp_motifs_curated_6plus.meme, rbp_motif2name_ids.4.txt,
motif_db_4_sources.tsv, motif_db_4_removed.tsv

"""

import argparse
import csv
import os
import re
import sys
from collections import defaultdict, Counter, OrderedDict

import numpy as np

sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
from motif_utils import (read_in_meme_motifs, get_motif_consensus, get_motif_ic, trim_motif,
                         get_motif_similarity, make_fimo_check, get_meme_block, MEME_HEADER)


# Motif checks (see make_fimo_check()).
MIN_LEN = 6              # min. motif length after trimming uninformative ends
MAX_P = 0.0005           # FIMO p-value threshold of RBPBench
MIN_RECALL = 0.25        # below: comment "low FIMO sensitivity"
MIN_RECALL_NEW = 0.10    # min. expected FIMO sensitivity of added motifs
# Motif similarity thresholds (get_motif_similarity()).
SAME = 0.80              # same motif -> merge
SUPPORT = 0.50           # oRNAment RBNS motif needs this similarity to another motif of the RBP

INFO_HEADER = "RBP_motif_ID\tRBP_name\tMotif_type\tOrganism\tGene_ID\tFunction_IDs\tReference\tExperiment\tComments\n"


################################################################################
# Provenance (references + experiments).

# PubMed ID -> assay (checked in title/abstract, or assay given in database 1 for this reference).
PMID2ASSAY_DIC = {
    "31724725": "RBNS_ENCODE", "29883606": "RBNS_ENCODE", "31226278": "eCLIP_ENCODE", "23846655": "RNAcompete",
    "37002329": "RNAcompete", "20371350": "PAR-CLIP", "26876937": "PAR-CLIP", "27378784": "CLIP_reanalysis",
    "22574288": "CLIP-seq", "25708366": "iCLIP", "22813749": "PAR-CLIP", "23706177": "PAR-CLIP", "27720645": "eCLIP",
    "26382853": "iCLIP", "26894958": "HITS-CLIP", "23235829": "PAR-CLIP", "26883358": "HITS-CLIP",
    "24332178": "HITS-CLIP", "25043050": "HITS-CLIP", "27365209": "iCLIP", "28596291": "PAR-CLIP",
    "21723171": "PAR-CLIP", "21723170": "PAR-CLIP", "19846595": "RIP-chip", "25366541": "PAR-CLIP",
    "24164894": "HITS-CLIP", "29387452": "PAR-CLIP", "26170170": "PAR-CLIP", "25219497": "PAR-iCLIP",
    "8388541": "splicing_assay", "31980632": "eCLIP", "24393468": "PAR-CLIP", "29073373": "dCLIP",
    "28329689": "PAR-CLIP", "18391021": "RNA_affinity_purification", "14981256": "RIP-chip",
    "https://doi.org/10.1101/034215": "PAR-CLIP", "31149892": "CLIP_reanalysis", "27773581": "CLIP-seq",
    "19124611": "splicing_assay", "28355180": "FLASH", "26001795": "PAR-CLIP", "22959275": "HITS-CLIP",
    "10075886": "binding_assay", "24898756": "HITS-CLIP", "11726560": "splicing_assay", "12165565": "splicing_assay",
    "10931943": "splicing_assay", "32016422": "PAR-CLIP", "12824367": "functional_SELEX", "9436904": "EMSA",
    "9037021": "SELEX", "22081015": "PAR-CLIP", "21358640": "iCLIP", "17682065": "RIP-chip", "21048981": "iCLIP",
    "25326705": "HITS-CLIP", "27940950": "HITS-CLIP", "25301781": "PAR-CLIP", "24401661": "PAR-CLIP",
    "34086933": "not_specified", "27956239": "RNAcompete", "28379442": "RNAcompete", "32762776": "RNAcompete",
    "26527002": "RNAcompete", "28697339": "RNAcompete", "40715457": "RNAcompete", "32703884": "HTR-SELEX",
    "22708079": "SEQRS", "30698747": "RNAcompete", "19561594": "RNAcompete", "9649504": "functional_SELEX",
    "10629063": "functional_SELEX", "16825284": "functional_SELEX"}
# Not original sources (database, compilation, review, or not human): only used if nothing else known.
SECONDARY_REFS_DIC = {"19296853": "motif_compilation", "11967553": "review", "27055826": "motif_compilation",
                      "19713957": "not_human"}
# ENCODE 2012 paper, given for eCLIP, but older than eCLIP (catRAPID ID: starBase_*).
WRONG_REFS = {"22955616"}
# ATtRACT experiment description keywords -> assay (first match counts).
ASSAY_KEYWORDS = [
    ("fluorescence-activated", "expression_cloning"), ("functional selex", "functional_SELEX"),
    ("rnacompete", "RNAcompete"), ("selex", "SELEX"), ("nmr", "NMR"), ("chemical shift", "NMR"),
    ("x-ray", "X-ray_structure"), ("crystallography", "X-ray_structure"), ("rip-chip", "RIP-chip"),
    ("genome-wide in vivo immuno", "RIP-chip"), ("par-clip", "PAR-CLIP"), ("emsa", "EMSA"),
    ("gel mobility", "EMSA"), ("filter bind", "filter_binding"), ("fluorescence", "fluorescence_binding"),
    ("elisa", "ELISA"), ("footprint", "RNA_footprinting"), ("crosslink", "UV_crosslinking"),
    ("cross-link", "UV_crosslinking"), ("cross link", "UV_crosslinking"), ("affinity", "RNA_affinity_purification"),
    ("pull-down", "RNA_affinity_purification"), ("pulldown", "RNA_affinity_purification"),
    ("northwestern", "northwestern"), ("western blot", "RNA_binding_blot"), ("immunoblot", "RNA_binding_blot"),
    ("splicing", "splicing_assay"), ("s100", "splicing_assay"), ("reporter", "reporter_assay"),
    ("immunoprecip", "immunoprecipitation"), ("cytometry", "expression_cloning"), ("cdna-rda", "mRNA_target_screen"),
    ("mutagen", "mutagenesis"), ("mutation", "mutagenesis"), ("mutant", "mutagenesis"),
    ("rna interference", "knockdown"), ("sirna", "knockdown")]
# Experiment column entries of database 1 / 2 that are assays.
ASSAY_TOKENS = ("PAR-CLIP", "iCLIP", "HITS-CLIP", "eCLIP", "SELEX", "RIP-Chip")
# Experiment column entries of database 1 / 2 that are databases (-> comment "via ...").
DB_TOKENS = ("SpliceAid-F", "RBPDB", "AEDB", "RBPMap", "cisBP-RNA", "PDB")


################################################################################
# Manual decisions.

# Dropped in addition to flagged_motifs.tsv.
EXTRA_DROP_DIC = {"OAS1_1": ("3_structure_rna", "RNA used for crystal structure (dsRNA sensor), not a sequence motif")}
# Gene symbol updates (CISBP-RNA, oRNAment -> database 1 / 2 symbols).
SYMBOLS_DIC = {"RO60": "TROVE2", "NUPL2": "NUP42", "RNF219": "OBI1", "RIGI": "DDX58", "PAPD1": "MTPAP",
               "HNRPLL": "HNRNPLL", "RBM9": "RBFOX2"}
# Poly(A) signal AAUAAA: kept although best match p-value is 0.00053 with intron-inclusive frequencies.
PAS_COMMENT = "no FIMO hits with --fimo-ntf-mode 2 at default p-value threshold (best p-value 0.00053)"
KEEP_DIC = {"FIP1L1_1": PAS_COMMENT}
# AWUAAA matrix of WDR33_1 only reports AUUAAA with default frequencies, thus replaced by AAUAAA (WDR33_2).
REPLACE_DIC = {"WDR33_1": (np.eye(4)[["ACGT".index(x) for x in "AATAAA"]], "WDR33_2",
                           "AAUAAA consensus from reference, replaces WDR33_1 (AWUAAA) of database 1; " + PAS_COMMENT)}
# Flagged (HNRNPL-like) but restored: CA repeats also enriched in AGGF1 K562 peaks without HNRNPL peak within 500 nt.
RESTORE_DIC = {"AGGF1_1": "CA repeats, eCLIP only, probably shared with or caused by HNRNPL"}


################################################################################

def read_in_attract_descriptions(attract_file):
    """
    Read in ATtRACT experiment descriptions of human RBPs.

    Returns dictionary:
    (gene name (upper case), PubMed ID) -> set of experiment descriptions

    """
    attract_dic = defaultdict(set)

    with open(attract_file) as f:
        for row in csv.reader(f, delimiter="\t"):
            if row[3] == "Homo_sapiens":
                attract_dic[(row[0].upper(), row[8])].add(row[6])

    return attract_dic


################################################################################

def get_assay(gene, pmid, exp_token, attract_dic):
    """
    Get assay of a reference: from PMID2ASSAY_DIC, else from ATtRACT experiment
    descriptions (ASSAY_KEYWORDS), else from the experiment column entry of
    database 1 / 2, else "binding_assay".

    >>> attract_dic = {("PUM2", "123"): {"Gel mobility shift"}}
    >>> get_assay("PUM2", "20371350", "-", attract_dic)
    'PAR-CLIP'
    >>> get_assay("pum2", "123", "-", attract_dic)
    'EMSA'
    >>> get_assay("PUM2", "456", "RIP-Chip", attract_dic)
    'RIP-chip'
    >>> get_assay("PUM2", "456", "RBPDB", attract_dic)
    'binding_assay'

    """
    if pmid in PMID2ASSAY_DIC:
        return PMID2ASSAY_DIC[pmid]

    descriptions = " ".join(sorted(attract_dic.get((gene.upper(), pmid), ()))).lower()
    for keyword, assay in ASSAY_KEYWORDS:
        if keyword in descriptions:
            return assay

    if exp_token in ASSAY_TOKENS:
        return exp_token.replace("RIP-Chip", "RIP-chip")

    return "binding_assay"


################################################################################

def get_old_refs(info_row, attract_dic):
    """
    Get references + comments of a motif from database 1 / 2.

    Returns:
    ordered dictionary reference -> experiment, list of comments

    >>> row = ["X_1", "X", "meme", "human", "-", "-", "20371350;22955616", "PAR-CLIP;RBPDB", "-"]
    >>> refs_dic, comments = get_old_refs(row, {})
    >>> dict(refs_dic), comments
    ({'20371350': 'PAR-CLIP'}, ['via RBPDB'])
    >>> row = ["X_1", "X", "meme", "human", "-", "-", "22955616", "eCLIP", "-"]
    >>> refs_dic, comments = get_old_refs(row, {})
    >>> dict(refs_dic), comments
    ({'24297251': 'eCLIP'}, ['starBase database reference; original reference not known'])
    >>> row = ["X_1", "X", "meme", "human", "-", "-", "31724725", "RBNS", "-"]
    >>> refs_dic, comments = get_old_refs(row, {})
    >>> dict(refs_dic), comments
    ({'29883606': 'RBNS_ENCODE'}, ['oRNAment (31724725)'])

    """
    gene, pmids, exp_tokens = info_row[1], info_row[6].split(";"), info_row[7].split(";")
    refs_dic = OrderedDict()
    comments = []

    for i, pmid in enumerate(pmids):
        exp_token = exp_tokens[i] if len(exp_tokens) == len(pmids) else ""
        if pmid in WRONG_REFS or pmid in SECONDARY_REFS_DIC or pmid == "-":
            continue
        if pmid == "31724725":  # oRNAment -> original RBNS reference
            refs_dic["29883606"] = "RBNS_ENCODE"
            comments.append("oRNAment (31724725)")
            continue
        refs_dic[pmid] = get_assay(gene, pmid, exp_token, attract_dic)

    if not refs_dic:
        for pmid in pmids:
            if pmid in SECONDARY_REFS_DIC:
                refs_dic[pmid] = SECONDARY_REFS_DIC[pmid]
                comments.append("no original reference known")
            elif pmid in WRONG_REFS:
                refs_dic["24297251"] = "eCLIP"
                comments.append("starBase database reference; original reference not known")

    if "34086933" in pmids:
        if len(refs_dic) > 1:
            del refs_dic["34086933"]
        else:
            comments.append("database reference (catRAPID omics v2.0), original reference not given")
    if "31226278" in refs_dic:
        comments.append("mCrossBase")

    dbs = sorted({token for token in exp_tokens if token in DB_TOKENS})
    if dbs:
        comments.append("via " + ",".join(dbs))

    return refs_dic, comments


################################################################################

def read_in_info_table(info_file):
    """
    Read in motif database info table (rbp_motif2name_ids.<db>.txt).

    Returns ordered dictionary:
    motif_id -> row (list of column values)

    >>> info_dic = read_in_info_table("../rbpbench/content/rbp_motif2name_ids.2.txt")
    >>> info_dic["PUM2_1"][:3]
    ['PUM2_1', 'PUM2', 'meme']

    """
    info_dic = OrderedDict()

    with open(info_file) as f:
        for line in f:
            cols = line.rstrip("\n").split("\t")
            if cols[0] != "RBP_motif_ID":
                info_dic[cols[0]] = cols

    return info_dic


################################################################################

def read_in_function_ids(content_dir, check_dir):
    """
    Read in RBP function annotations.

    Returns:
    function table (list of rows, header first), function description (lower case) -> function ID,
    RBP -> function IDs added in rbp_functions_added.tsv (for RBPs without annotation)

    """
    with open(os.path.join(content_dir, "rbp_functions.32728246.tsv")) as f:
        functions_table = list(csv.reader(f, delimiter="\t"))
    with open(os.path.join(content_dir, "rbp_function_list.32728246.tsv")) as f:
        desc2id_dic = {row[1].lower(): row[0] for row in csv.reader(f, delimiter="\t") if len(row) > 1}
    # Functions of RBPs without annotation in database 2 / rbp_functions.32728246.tsv (literature, UniProt).
    with open(os.path.join(check_dir, "rbp_functions_added.tsv")) as f:
        added_dic = {row["rbp"]: row["function_ids"] for row in csv.DictReader(f, delimiter="\t")}

    return functions_table, desc2id_dic, added_dic


################################################################################

def get_function_ids(rbp, functions_table, desc2id_dic, added_dic):
    """
    Get function IDs of an RBP (";"-separated, "-" if none).

    >>> table = [["RBP", "Splicing regulation", "Translation"], ["X", "1", "1"], ["Y", "0", "0"]]
    >>> desc2id_dic = {"splicing regulation": "SR", "translation": "TR"}
    >>> get_function_ids("X", table, desc2id_dic, {})
    'SR;TR'
    >>> get_function_ids("Y", table, desc2id_dic, {"Y": "RE"}), get_function_ids("Y", table, desc2id_dic, {})
    ('RE', '-')
    >>> get_function_ids("Z", table, desc2id_dic, {})
    '-'

    """
    if added_dic.get(rbp, "-") != "-":
        return added_dic[rbp]

    for row in functions_table[1:]:
        if row[0] == rbp:
            return ";".join(sorted(desc2id_dic[head.lower()] for head, value in zip(functions_table[0], row)
                                   if value == "1" and head.lower() in desc2id_dic)) or "-"

    return "-"


################################################################################

def read_in_cisbp_candidates(src_dir, gene_id_dic):
    """
    Read in directly measured CISBP-RNA 2.0 motifs (RBP status "D", no
    JPLE reconstructions) as candidates. Missing gene IDs (None values in
    gene_id_dic) are filled in from the CISBP-RNA info file.

    Returns:
    list of candidates (priority, RBP, matrix, reference, experiment, source ID, structured),
    list of motifs without PWM file (RBP, motif ID, author), # JPLE motifs skipped

    """
    info_file = os.path.join(src_dir, "cis/RBP_Information_all_motifs.txt")
    candidates, no_pwm_list = [], []
    n_jple = 0

    with open(info_file) as f:
        for row in csv.DictReader(f, delimiter="\t"):
            if row["Motif_ID"] == "." or row["RBP_Status"] != "D":
                continue
            if row["Motif_Type"] == "JPLE":  # reconstructed, not measured
                n_jple += 1
                continue
            rbp = SYMBOLS_DIC.get(row["RBP_Name"], row["RBP_Name"])
            gene_id_dic.setdefault(rbp, None)
            pwm_file = os.path.join(src_dir, "cis/pwms_all_motifs", row["Motif_ID"] + ".txt")
            motif_arr = np.zeros((0, 4))
            if os.path.exists(pwm_file):
                with open(pwm_file) as fp:
                    motif_arr = np.array([line.split()[1:5] for line in fp.read().splitlines()[1:] if line.strip()], float)
            if not len(motif_arr):
                no_pwm_list.append((rbp, row["Motif_ID"], row["MSource_Author"]))
                continue
            author, pmid = row["MSource_Author"], row["PMID"]
            db_id = list(csv.reader([row["DBID"]]))[0][0]
            structured = "structured" in db_id
            if author == "Cook":
                pmid = db_id.split("_")[1].split(".")[0]
                if pmid in ("12419250", "10094314") and rbp in ("HNRNPAB", "SNRPA"):  # see flagged_motifs.tsv
                    continue
                experiment = {"SELEX": "SELEX", "RIP-chip": "RIP-chip", "PAR-clip": "PAR-CLIP"}.get(row["Motif_Type"], row["Motif_Type"].replace(" ", "_"))
                priority = 5
            else:
                if author == "Sasse":
                    pmid = "40715457"  # journal version (39464061 = preprint)
                experiment = PMID2ASSAY_DIC[pmid]
                priority = {"RNAcompete": 1, "RBNS_ENCODE": 2, "HTR-SELEX": 4, "SEQRS": 4}[experiment]
            source_id = "CISBP-RNA 2.0 %s (%s)" %(row["Motif_ID"].split("_")[0], db_id)
            candidates.append((priority + (3 if structured else 0), rbp, motif_arr, pmid, experiment, source_id, structured))

    # Gene IDs (second DBID column is motif ID, first one gene ID).
    with open(info_file) as f:
        lines = f.readlines()
    header = lines[0].rstrip("\n").split("\t")
    for line in lines[1:]:
        cols = line.split("\t")
        rbp = SYMBOLS_DIC.get(cols[6], cols[6])
        if gene_id_dic.get(rbp, 1) is None:
            gene_id_dic[rbp] = cols[header.index("DBID")]

    return candidates, no_pwm_list, n_jple


################################################################################

def read_in_ornament_candidates(src_dir):
    """
    Read in directly measured human oRNAment v2 motifs as candidates
    (RNAcompete motifs are skipped, as they are all included in CISBP-RNA 2.0).

    Returns list of candidates (priority, RBP, matrix, reference, experiment, source ID, structured).

    """
    motifs_dic = read_in_meme_motifs(os.path.join(src_dir, "dl/oRNAment_motif_ppms.meme"))
    motifs_dic = {str(int(motif_id)): motif_arr for motif_id, motif_arr in motifs_dic.items()}
    candidates = []

    with open(os.path.join(src_dir, "dl/Motif.Info.tsv")) as f:
        for line in f.readlines()[1:]:
            cols = line.rstrip("\n").split("\t")
            if cols[3] != "Homo_sapiens" or cols[5] != "Direct":
                continue
            if cols[4] == "rnacompete":
                continue
            rbp = SYMBOLS_DIC.get(cols[2], cols[2])
            experiment, pmid = ("RBNS_ENCODE", "29883606") if cols[4] == "rbns" else ("RNAcompete", "23846655")
            candidates.append((3, rbp, motifs_dic[cols[0]], pmid, experiment, "oRNAment v2 motif %s" %(cols[0]), False))

    return candidates


################################################################################

def get_support(rbp, motif_arr, independent_dic):
    """
    Get best similarity of motif to independently measured motifs of the
    same RBP (None if there are none).

    >>> independent_dic = {"X": [np.eye(4)[[0, 1, 2, 3, 0, 1]]]}
    >>> round(float(get_support("X", np.eye(4)[[2, 3, 0, 1]], independent_dic)), 3)
    1.0
    >>> get_support("Y", np.eye(4)[[2, 3, 0, 1]], independent_dic) is None
    True

    """
    return max([get_motif_similarity(trim_motif(motif_arr), trim_motif(other_arr))
                for other_arr in independent_dic.get(rbp, []) if len(trim_motif(other_arr))], default=None)


################################################################################

def get_natural_key(motif_id, motifs_dic):
    """
    Sort key: RBP, then motif ID with numbers sorted numerically.

    >>> motifs_dic = {"X_10": {"rbp": "X"}, "X_2": {"rbp": "X"}, "A_3": {"rbp": "A"}}
    >>> sorted(motifs_dic, key=lambda k: get_natural_key(k, motifs_dic))
    ['A_3', 'X_2', 'X_10']

    """
    return (motifs_dic[motif_id]["rbp"], [int(x) if x.isdigit() else x for x in re.split(r"(\d+)", motif_id)])


################################################################################

def main():
    parser = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    parser.add_argument("src_dir", help="Folder with source downloads (download_sources.sh)")
    parser.add_argument("repo_dir", help="RBPBench repository folder")
    parser.add_argument("out_dir", help="Output folder")
    args = parser.parse_args()

    content_dir = os.path.join(args.repo_dir, "rbpbench/content")
    check_dir = os.path.join(args.repo_dir, "motif_db_check")
    fimo_check = make_fimo_check(content_dir, MAX_P)
    attract_dic = read_in_attract_descriptions(os.path.join(args.src_dir, "attract/ATtRACT_db.txt"))

    # Database 2 motifs + info, flagged motifs.
    old_motifs_dic = read_in_meme_motifs(os.path.join(content_dir, "catRAPID_omics_v2.1_6plus_motifs.weak_rounded.ext.ucrbps.meme"))
    info_dic = read_in_info_table(os.path.join(content_dir, "rbp_motif2name_ids.12.txt"))
    with open(os.path.join(check_dir, "flagged_motifs.tsv")) as f:
        flagged_dic = {row["motif_id"]: row for row in csv.DictReader(f, delimiter="\t")}

    # Gene IDs + function IDs of database 2 RBPs.
    gene_id_dic, func_ids_dic = {}, {}
    for row in info_dic.values():
        gene_id_dic[row[1]] = row[4]
        func_ids_dic[row[1]] = row[5]
    functions_table, desc2id_dic, added_func_dic = read_in_function_ids(content_dir, check_dir)

    def get_rbp_function_ids(rbp):
        if func_ids_dic.get(rbp, "-") not in ("-", ""):
            return func_ids_dic[rbp]
        return get_function_ids(rbp, functions_table, desc2id_dic, added_func_dic)

    # Candidate motifs.
    candidates, no_pwm_list, n_jple = read_in_cisbp_candidates(args.src_dir, gene_id_dic)
    candidates += read_in_ornament_candidates(args.src_dir)

    # Independent measurements per RBP, used as support for RBNS motifs from oRNAment
    # (those motifs include weak side motifs, which are not part of the published RBNS motifs).
    independent_dic = defaultdict(list)
    for cand in candidates:
        if not cand[5].startswith("oRNAment"):
            independent_dic[cand[1]].append(cand[2])
    for motif_id, row in info_dic.items():
        if motif_id in old_motifs_dic and motif_id not in flagged_dic and set(row[6].split(";")) != {"31724725"}:
            independent_dic[row[1]].append(old_motifs_dic[motif_id])

    # AUCs of database 1 motifs in eCLIP peaks of same RBP.
    with open(os.path.join(check_dir, "all_motifs.tsv")) as f:
        eclip_auc_dic = {row["motif_id"]: max(map(float, re.findall(r"AUC ([\d.]+)", row["eclip_own_peaks"])), default=0)
                         for row in csv.DictReader(f, delimiter="\t")}

    # Stem-loop covariance models built from the same HTR-SELEX experiments (build_stem_loop_cms.py).
    slm_ids_dic = {}
    with open(os.path.join(check_dir, "stem_loop_models.tsv")) as f:
        slm_rows = list(csv.DictReader(f, delimiter="\t"))
    for row in slm_rows:
        slm_ids_dic.setdefault(row["rbp"], []).append(row["motif_id"])

    # Step 1: database 2 motifs.
    motifs_dic = OrderedDict()  # motif_id -> motif infos
    removed_list = []           # (motif_id, RBP, consensus, category, reason)

    for motif_id, motif_arr in old_motifs_dic.items():
        row = info_dic[motif_id]
        rbp = row[1]
        if motif_id not in RESTORE_DIC and (motif_id in flagged_dic or motif_id in EXTRA_DROP_DIC):
            if motif_id in flagged_dic:
                category, reason = flagged_dic[motif_id]["category"], flagged_dic[motif_id]["reason"]
            else:
                category, reason = EXTRA_DROP_DIC[motif_id]
            removed_list.append((motif_id, rbp, get_motif_consensus(motif_arr), category, reason))
            continue
        if row[6] == "31724725":
            support = get_support(rbp, motif_arr, independent_dic)
            if support is not None and support < SUPPORT and eclip_auc_dic.get(motif_id, 0) < .6:
                removed_list.append((motif_id, rbp, get_motif_consensus(motif_arr), "5_unsupported_rbns",
                                     "Only in oRNAment; not similar to published RBNS motif or other motifs of the protein (best similarity %.2f)" %(support)))
                continue
        best_pval, recall = fimo_check(motif_arr)
        if motif_id in REPLACE_DIC:
            new_arr, new_id, new_comment = REPLACE_DIC[motif_id]
            new_best_pval, _ = fimo_check(new_arr)
            removed_list.append((motif_id, rbp, get_motif_consensus(motif_arr), "6_not_detectable",
                                 "only AUUAAA reported with default frequencies, replaced by %s (AAUAAA)" %(new_id)))
            refs_dic, comments = get_old_refs(row, attract_dic)
            motifs_dic[new_id] = dict(rbp=rbp, motif=new_arr, refs=refs_dic, comments=comments + [new_comment],
                                      sources=["database 1 (%s, modified)" %(motif_id)], best_pval=new_best_pval, recall=1, new=True)
            continue
        if motif_id not in KEEP_DIC and (len(trim_motif(motif_arr)) < MIN_LEN or best_pval > MAX_P):
            removed_list.append((motif_id, rbp, get_motif_consensus(motif_arr), "6_not_detectable",
                                 "%i positions after trimming uninformative ends, p-value of perfect match %.5f" %(len(trim_motif(motif_arr)), best_pval)))
            continue
        refs_dic, comments = get_old_refs(row, attract_dic)
        if motif_id in RESTORE_DIC:
            comments = comments + [RESTORE_DIC[motif_id]]
        if motif_id in KEEP_DIC:
            comments = comments + [KEEP_DIC[motif_id]]
            recall = 1  # sensitivity with frequency modes 1 + 3
        motifs_dic[motif_id] = dict(rbp=rbp, motif=motif_arr, refs=refs_dic, comments=comments,
                                    sources=["database %i" %(1 if "RNCMPT" not in motif_id else 2)],
                                    best_pval=best_pval, recall=recall, new=False)

    # Highest motif number used per RBP in databases 1 + 2 (new motifs get higher numbers).
    max_nr_dic = defaultdict(int)
    for motif_id, row in info_dic.items():
        match = re.match(re.escape(row[1]) + r"_(\d+)$", motif_id)
        if match:
            max_nr_dic[row[1]] = max(max_nr_dic[row[1]], int(match.group(1)))

    # Steps 2 + 3: add candidates (best first per RBP), or merge them with the same motif.
    stats_dic = Counter()
    undetectable_list = []

    for priority, rbp, motif_arr, pmid, experiment, source_id, structured in sorted(candidates, key=lambda c: (c[1], c[0], -get_motif_ic(c[2]).sum())):
        trimmed_arr = trim_motif(motif_arr)
        if len(trimmed_arr) < 4:
            continue
        own_list = [(get_motif_similarity(trimmed_arr, trim_motif(d["motif"])), k) for k, d in motifs_dic.items() if d["rbp"] == rbp]
        best_sim, best_id = max(own_list, default=(0, None))
        if best_sim >= SAME:
            motif_infos = motifs_dic[best_id]
            motif_infos["refs"].setdefault(pmid, experiment)
            motif_infos["sources"].append(source_id)
            stats_dic["merged"] += 1
            continue
        if source_id.startswith("oRNAment"):
            support = get_support(rbp, trimmed_arr, independent_dic)
            if support is not None and support < SUPPORT:
                stats_dic["RBNS unsupported"] += 1
                continue
        if structured and own_list:
            stats_dic["structured, not needed"] += 1
            continue
        best_pval, recall = fimo_check(trimmed_arr)
        if len(trimmed_arr) < MIN_LEN or best_pval > MAX_P or recall < MIN_RECALL_NEW:
            stats_dic["not detectable"] += 1
            undetectable_list.append((rbp, get_motif_consensus(trimmed_arr), source_id))
            continue
        max_nr_dic[rbp] += 1
        motif_id = "%s_%i" %(rbp, max_nr_dic[rbp])
        assert motif_id not in info_dic, "new motif ID %s already used in databases 1 + 2" %(motif_id)
        comments = []
        if structured:
            comments = ["structured motif (stem-loop), only sequence part used"]
            if rbp in slm_ids_dic:
                comments.append("stem-loop covariance model: %s" %(", ".join(slm_ids_dic[rbp])))
        motifs_dic[motif_id] = dict(rbp=rbp, motif=trimmed_arr, refs=OrderedDict([(pmid, experiment)]), comments=comments,
                                    sources=[source_id], best_pval=best_pval, recall=recall, new=True)
        stats_dic["added"] += 1

    # Output.
    motif_ids = sorted(motifs_dic, key=lambda k: get_natural_key(k, motifs_dic))
    os.makedirs(args.out_dir, exist_ok=True)

    with open(os.path.join(args.out_dir, "human_rbp_motifs_curated_6plus.meme"), "w") as f:
        f.write(MEME_HEADER)
        for motif_id in motif_ids:
            f.write(get_meme_block(motif_id, motifs_dic[motif_id]["rbp"], motifs_dic[motif_id]["motif"]))

    with open(os.path.join(args.out_dir, "rbp_motif2name_ids.4.txt"), "w") as f_info, \
         open(os.path.join(args.out_dir, "motif_db_4_sources.tsv"), "w") as f_src:
        f_info.write(INFO_HEADER)
        f_src.write("motif_id\trbp\tconsensus\tlength\tin_db_1_or_2\treferences\texperiments\tsources\tcomments\tperfect_match_pval\texpected_sensitivity\n")
        for motif_id in motif_ids:
            motif_infos = motifs_dic[motif_id]
            rbp = motif_infos["rbp"]
            comments = list(motif_infos["comments"])
            sources = [x for x in dict.fromkeys(motif_infos["sources"]) if not x.startswith("database")]
            if sources:
                comments.append(", ".join(sources[:3]) + (" + %i more" %(len(sources) - 3) if len(sources) > 3 else ""))
            if motif_infos["recall"] < MIN_RECALL:
                comments.append("low FIMO sensitivity (%i%%)" %(round(100 * motif_infos["recall"])))
            refs = ";".join(motif_infos["refs"])
            experiments = ";".join(motif_infos["refs"].values())
            comments_str = "; ".join(dict.fromkeys(comments)) or "-"
            f_info.write("\t".join([motif_id, rbp, "meme", "human", gene_id_dic.get(rbp) or "-", get_rbp_function_ids(rbp),
                                    refs, experiments, comments_str]) + "\n")
            f_src.write("\t".join([motif_id, rbp, get_motif_consensus(motif_infos["motif"]), str(len(motif_infos["motif"])),
                                   "no" if motif_infos["new"] else "yes", refs, experiments, "; ".join(motif_infos["sources"]),
                                   comments_str, "%.2g" %(motif_infos["best_pval"]), "%.2f" %(motif_infos["recall"])]) + "\n")
        # Covariance models of database 2.
        for motif_id, row in info_dic.items():
            if row[2] == "cm":
                f_info.write("\t".join(row) + "\n")
        # Stem-loop covariance models of the HTR-SELEX motifs (build_stem_loop_cms.py).
        for row in slm_rows:
            rbp = row["rbp"]
            f_info.write("\t".join([row["motif_id"], rbp, "cm", "human", gene_id_dic.get(rbp) or "-", get_rbp_function_ids(rbp),
                                    "32703884", "HTR-SELEX", row["comment"]]) + "\n")

    with open(os.path.join(args.out_dir, "motif_db_4_removed.tsv"), "w") as f:
        f.write("motif_id\trbp\tconsensus\tcategory\treason\n")
        for removed in removed_list:
            f.write("\t".join(removed) + "\n")

    # Statistics.
    rbps = {d["rbp"] for d in motifs_dic.values()}
    old_rbps = {info_dic[k][1] for k in old_motifs_dic}
    print("motifs", len(motifs_dic), "RBPs", len(rbps), "| removed", len(removed_list), Counter(x[3] for x in removed_list), "|", dict(stats_dic))
    print("RBPs lost:", sorted(old_rbps - rbps))
    print("RBPs new:", len(rbps - old_rbps), sorted(rbps - old_rbps))
    print("JPLE skipped", n_jple, "| no PWM", len(no_pwm_list), sorted({x[0] for x in no_pwm_list} - rbps))
    print("undetectable candidates, RBP not covered:", [x for x in undetectable_list if x[0] not in rbps])
    print("experiments", Counter(e for d in motifs_dic.values() for e in d["refs"].values()).most_common())
    print("low sensitivity", sum(d["recall"] < MIN_RECALL for d in motifs_dic.values()),
          "| gene ID missing", sorted(g for g in rbps if not gene_id_dic.get(g)))


################################################################################

if __name__ == "__main__":
    main()
