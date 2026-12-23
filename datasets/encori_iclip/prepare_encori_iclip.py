#!/usr/bin/env python3

import argparse
import json
import os
import re
import sys
import time

import requests


"""
Prepare iCLIP binding site sets from ENCORI (starBase, https://rnasysu.com/encori/,
Zhou et al.) for use with rbpbench (bias, batch, ...). ENCORI provides
uniformly processed CLIP-seq sets directly in hg38 (no liftover needed).

Steps:
1) Get ENCORI dataset table (dataset ID, RBP, CLIP type, cell type, treatment,
   accession, reference) for given assembly (cached in encori_datasets.<assembly>.tsv).
2) Keep datasets of given CLIP types (--seq-types, default: iCLIP) and cell
   types (--cell-lines, default: all), and flag perturbation experiments
   based on the free-text treatment field (knockdown/knockout, mutants,
   drugs, virus infection, stress, subcellular fractions, 4SU, patient
   tissue, ...; see get_perturbation_flag()). Flagged datasets are not
   selected unless --keep-perturbed is set.
3) Download BED files of remaining datasets (into raw_<assembly>/, re-used).
4) Convert to 6-column BED (<assembly>/): ENCORI files contain peaks
   (name tag -P-, 40 nt) and crosslink / truncation sites (-T-, 1 nt).
   --site-type selects peaks (default), xl, or all. ENCORI column 5 is a
   log10 p-value (more negative = stronger), output column 5 = -log10 p
   (higher = stronger, i.e., usable with rbpbench --top-sites).
5) Select one dataset (replicate) per RBP and cell type (most sites of
   chosen type, >= --min-sites), write sample table and rbpbench
   batch/bias input table: rbp_id<tab>method_id<tab>data_id<tab>bed_file
   with data_id = lowercase cell type.

Usage:
python -I datasets/encori_iclip/prepare_encori_iclip.py
python -I datasets/encori_iclip/prepare_encori_iclip.py --cell-lines HEK293 HeLa
ENCORI PAR-CLIP sets (HEK293) into separate folder:
python -I datasets/encori_iclip/prepare_encori_iclip.py --seq-types PAR-CLIP --cell-lines HEK293 --method-id parclip --out datasets/encori_parclip

Output (in folder of this script, or --out):
raw_hg38/                     downloaded ENCORI BED files
hg38/                         converted BED files (chosen site type)
encori_datasets.hg38.tsv      ENCORI dataset table (all CLIP types, cached)
encori_<method_id>_samples.tsv  considered datasets, incl. flags, # sites, selection
encori_<method_id>.batch_in.txt selected datasets (one per RBP + cell type)

"""

ENCORI_URL = "https://rnasysu.com/encori"
TABLE_COLS = ["dataSetId", "RBP", "SeqType", "CellTissue", "Treatment", "Source",
              "MainAccession", "SubAccession", "reference", "PubMedID"]

# Treatment field: perturbation (overridden by control terms), and hard
# perturbation (not overridden).
PERT_RE = re.compile(r"knock|\bKD\b|\bKO\b|-KO\b|siRNA|\bsi-|siTDP|infect|SARS|HIV|Zika|HCV|SINV|virus|"
                     r"arsenite|doxorubicin|Blu577|A771726|hypoxia|IFN|oxidativ|N-expressing|puromycoin|"
                     r"\bwith 5EC", re.IGNORECASE)
CTRL_RE = re.compile(r"control|scrambl|luciferase|\bNC\b|mock|untreated|vehicle|uninfected|normoxia", re.IGNORECASE)
HARD_RE = re.compile(r"mutant|\bdel\d|\d+del\d+|delCTD|TDPCTD|\b[A-Z]\d{2,4}[A-Z]\b|_C\d+A\b|hexanediol|"
                     r"cytoplasmic fraction|nucleus|cytosol|4SU|4thio|365 ?nm|background|FTLD|mitosis|minigene|"
                     r"HIV|SARS|Zika|HCV|SINV|low band", re.IGNORECASE)


################################################################################

def setup_argument_parser():
    """Setup argparse parser."""
    p = argparse.ArgumentParser(description="Prepare ENCORI iCLIP sets (hg38) for rbpbench")
    p.add_argument("--out", dest="out_dir", type=str, metavar='str',
                   default=os.path.dirname(os.path.abspath(__file__)),
                   help="Output folder (default: folder of this script)")
    p.add_argument("--assembly", dest="assembly", type=str, metavar='str', default="hg38",
                   help="ENCORI assembly (default: hg38)")
    p.add_argument("--seq-types", dest="seq_types", type=str, metavar='str', nargs='+',
                   default=["iCLIP"],
                   help="ENCORI CLIP types (SeqType) to include, e.g. iCLIP PAR-iCLIP FAST-iCLIP (default: iCLIP)")
    p.add_argument("--cell-lines", dest="cell_lines", type=str, metavar='str', nargs='+',
                   default=False,
                   help="Only include these ENCORI cell types (CellTissue), e.g. HEK293 HeLa (default: all)")
    p.add_argument("--site-type", dest="site_type", type=str, default="peaks",
                   choices=["peaks", "xl", "all"],
                   help="ENCORI site type to output: peaks (-P-, 40 nt), xl (crosslink/truncation sites, -T-, 1 nt), all (default: peaks)")
    p.add_argument("--min-sites", dest="min_sites", type=int, metavar='int', default=100,
                   help="Minimum # of sites (chosen site type) for a dataset to be selected (default: 100)")
    p.add_argument("--keep-perturbed", dest="keep_perturbed", default=False, action="store_true",
                   help="Also select datasets flagged as perturbation experiments (default: False)")
    p.add_argument("--all-reps", dest="all_reps", default=False, action="store_true",
                   help="Output all passing datasets per RBP + cell type (RBP IDs get _<dataset ID> suffix) instead of the one with most sites")
    p.add_argument("--method-id", dest="method_id", type=str, metavar='str', default="iclip",
                   help="Method ID for output batch table (default: iclip)")
    p.add_argument("--wait", dest="wait", type=float, metavar='float', default=1.0,
                   help="Seconds to wait between ENCORI downloads (default: 1)")
    return p


################################################################################

def get_perturbation_flag(treatment):
    """
    Return perturbation flag for ENCORI treatment text ("" if none).

    >>> get_perturbation_flag("WT, rep A")
    ''
    >>> get_perturbation_flag("control siRNA, rep1"), get_perturbation_flag("RBM7-LAP, siRNA luciferase, RNase I, DNAse I, rep1")
    ('', '')
    >>> get_perturbation_flag("SLBP knockdown, rep1")
    'knock'
    >>> get_perturbation_flag("TDP43-Q331K, none, NA, rep1")
    'Q331K'
    >>> get_perturbation_flag("HEK293-Flp-In-T-Rex, female, DDX3 R534H, control, rep1")
    'R534H'
    >>> get_perturbation_flag("Vehicle, Nucleus, rep1"), get_perturbation_flag("Uninfected, rep2"), get_perturbation_flag("Millipore MABE56 antibody, mock infection, rep1")
    ('Nucleus', '', '')
    >>> get_perturbation_flag("F-CDK11-nFLAG, 365nm UV, 4SU, rep1"), get_perturbation_flag("rRNA depleted， 2A8 antibody, RNase A, rep1")
    ('365nm', '')

    """
    m = HARD_RE.search(treatment)
    if m:
        return m.group(0)
    m = PERT_RE.search(treatment)
    if m and not CTRL_RE.search(treatment):
        return m.group(0)
    return ""


################################################################################

def get_data_id(cell_type):
    """
    Data ID from ENCORI cell type.

    >>> get_data_id("HEK293"), get_data_id("HeLa-Kyoto"), get_data_id("RS4_11")
    ('hek293', 'hela_kyoto', 'rs4_11')

    """
    return re.sub(r"[^a-z0-9]+", "_", cell_type.lower()).strip("_")


################################################################################

def get_encori_table(assembly, cache_file):
    """
    Get ENCORI CLIP dataset table (all CLIP types) for assembly, cached in
    cache_file. Returns list of dictionaries.

    """
    rows = []
    if not os.path.isfile(cache_file):
        print("Get ENCORI dataset table (%s) ... " %(assembly))
        r = requests.post(ENCORI_URL + "/ajaxphp/datatables/RBPdownloadResult.php",
                          data={"nameAssembly": assembly, "table": assembly + "_clipRef",
                                "draw": 1, "start": 0, "length": -1}, timeout=300)
        r.raise_for_status()
        try:
            data = r.json()["data"]
        except (ValueError, KeyError):
            sys.exit("ERROR: unexpected ENCORI dataset table response: %s" %(r.text[:300]))
        assert data, "empty ENCORI dataset table for assembly %s" %(assembly)
        with open(cache_file, "w") as f:
            f.write("\t".join(TABLE_COLS) + "\n")
            for d in data:
                f.write("\t".join(re.sub(r"\s+", " ", str(d.get(c, ""))).strip() for c in TABLE_COLS) + "\n")
    with open(cache_file) as f:
        header = f.readline().rstrip("\n").split("\t")
        for line in f:
            rows.append(dict(zip(header, line.rstrip("\n").split("\t"))))
    return rows


################################################################################

def download_encori_bed(assembly, dataset_id, out_file, timeout=300):
    """Download ENCORI dataset BED (skip if present). Return True if OK."""
    if os.path.isfile(out_file) and os.path.getsize(out_file) > 0:
        return True
    tmp_file = out_file + ".part"
    for i in range(3):
        try:
            with requests.get(ENCORI_URL + "/moduleDownload.php",
                              params={"source": "rbpbed", "type": "bed", "value": "%s;%s" %(assembly, dataset_id)},
                              stream=True, timeout=timeout) as r:
                r.raise_for_status()
                with open(tmp_file, "wb") as f:
                    for chunk in r.iter_content(chunk_size=1 << 20):
                        f.write(chunk)
            # Check content: BED lines or ENCORI comment header.
            with open(tmp_file, errors="replace") as f:
                head = f.read(2000)
            if not re.search(r"^chr\S*\t\d+\t\d+\t", head, re.MULTILINE) and "#" not in head[:5]:
                raise requests.exceptions.RequestException("unexpected content: %s" %(head[:100]))
            os.replace(tmp_file, out_file)
            return True
        except requests.exceptions.RequestException as e:
            print("Download of %s failed (%s), retry ... " %(dataset_id, str(e)))
            time.sleep(10)
    if os.path.exists(tmp_file):
        os.remove(tmp_file)
    return False


################################################################################

def convert_encori_bed(in_bed, out_bed, site_type="peaks"):
    """
    Convert ENCORI BED to 6-column BED with chosen site type, column 5 =
    -log10 p (higher = stronger). Returns counts dictionary
    (# peaks, # xl sites, # written).

    """
    c_dic = {"c_peaks": 0, "c_xl": 0, "c_other": 0, "c_out": 0}
    with open(in_bed, errors="replace") as f, open(out_bed, "w") as fo:
        for line in f:
            if line.lstrip().startswith("#") or not line.strip():
                continue
            cols = line.rstrip("\n").split("\t")
            if len(cols) < 6:
                continue
            m = re.search(r"-([A-Z])-\d+$", cols[3])
            tag = m.group(1) if m else ""
            if tag == "P":
                c_dic["c_peaks"] += 1
                keep = site_type in ["peaks", "all"]
            elif tag == "T":
                c_dic["c_xl"] += 1
                keep = site_type in ["xl", "all"]
            else:
                c_dic["c_other"] += 1
                keep = site_type == "all"
            if not keep:
                continue
            try:
                score = -float(cols[4])
            except ValueError:
                score = 0.0
            fo.write("%s\t%s\t%s\t%s\t%s\t%s\n" %(cols[0], cols[1], cols[2], cols[3], "%g" %(score), cols[5]))
            c_dic["c_out"] += 1
    return c_dic


################################################################################

def main():
    args = setup_argument_parser().parse_args()

    out_dir = os.path.abspath(args.out_dir)
    raw_dir = os.path.join(out_dir, "raw_%s" %(args.assembly))
    bed_dir = os.path.join(out_dir, args.assembly)
    for d in [out_dir, raw_dir, bed_dir]:
        if not os.path.isdir(d):
            os.makedirs(d)

    # 1) Dataset table.
    table = get_encori_table(args.assembly, os.path.join(out_dir, "encori_datasets.%s.tsv" %(args.assembly)))
    print("# ENCORI datasets (%s, all CLIP types): %i" %(args.assembly, len(table)))

    # 2) Filter.
    seq_types = set(args.seq_types)
    cell_lines = set(args.cell_lines) if args.cell_lines else False
    samples = [s for s in table if s["SeqType"] in seq_types and (not cell_lines or s["CellTissue"] in cell_lines)]
    assert samples, "no ENCORI datasets for --seq-types %s and --cell-lines %s" %(" ".join(args.seq_types), " ".join(args.cell_lines) if args.cell_lines else "all")
    for s in samples:
        s["perturbation"] = get_perturbation_flag(s["Treatment"])
        s["data_id"] = get_data_id(s["CellTissue"])
    c_pert = sum(1 for s in samples if s["perturbation"])
    print("# datasets (%s): %i (%i flagged as perturbation)" %(",".join(args.seq_types), len(samples), c_pert))

    # 3) Download + 4) convert.
    to_dl = [s for s in samples if args.keep_perturbed or not s["perturbation"]]
    print("Download + convert %i ENCORI BED files (site type: %s) ... " %(len(to_dl), args.site_type))
    for i, s in enumerate(to_dl):
        raw_bed = os.path.join(raw_dir, "%s.bed" %(s["dataSetId"]))
        present = os.path.isfile(raw_bed)
        if not download_encori_bed(args.assembly, s["dataSetId"], raw_bed):
            s["select_comment"] = "download failed"
            continue
        if not present and args.wait:
            time.sleep(args.wait)
        out_bed = os.path.join(bed_dir, "%s.%s.bed" %(s["dataSetId"], args.site_type))
        c_dic = convert_encori_bed(raw_bed, out_bed, site_type=args.site_type)
        s.update(c_dic)
        s["bed"] = out_bed
        if (i + 1) % 50 == 0:
            print("%i of %i done ... " %(i + 1, len(to_dl)))

    # 5) Select.
    group2cands = {}
    for s in samples:
        s["selected"] = "no"
        if s.get("select_comment"):
            continue
        if s["perturbation"] and not args.keep_perturbed:
            s["select_comment"] = "perturbation (%s)" %(s["perturbation"])
        elif s.get("c_out", 0) < args.min_sites:
            s["select_comment"] = "< %i sites" %(args.min_sites)
        else:
            group2cands.setdefault((s["RBP"], s["data_id"]), []).append(s)
    sel_list = []
    for rbp_id, data_id in sorted(group2cands):
        cands = sorted(group2cands[(rbp_id, data_id)], key=lambda x: -x["c_out"])
        if args.all_reps:
            for s in cands:
                s["selected"] = "yes"
                sel_list.append(("%s_%s" %(rbp_id, s["dataSetId"]), s))
        else:
            cands[0]["selected"] = "yes"
            sel_list.append((rbp_id, cands[0]))
            for s in cands[1:]:
                s["select_comment"] = "fewer sites than %s" %(cands[0]["dataSetId"])

    # Output tables.
    samples_out = os.path.join(out_dir, "encori_%s_samples.tsv" %(args.method_id))
    cols = ["dataSetId", "RBP", "SeqType", "CellTissue", "data_id", "Treatment", "perturbation",
            "MainAccession", "SubAccession", "reference", "PubMedID",
            "c_peaks", "c_xl", "c_out", "selected", "select_comment", "bed"]
    with open(samples_out, "w") as f:
        f.write("\t".join(cols) + "\n")
        for s in samples:
            f.write("\t".join(str(s.get(c, "")) for c in cols) + "\n")
    batch_out = os.path.join(out_dir, "encori_%s.batch_in.txt" %(args.method_id))
    with open(batch_out, "w") as f:
        for rbp_id, s in sel_list:
            f.write("%s\t%s\t%s\t%s\n" %(rbp_id, args.method_id, s["data_id"], s["bed"]))

    # Summary.
    dc = {}
    for rbp_id, s in sel_list:
        dc[s["data_id"]] = dc.get(s["data_id"], 0) + 1
    print("")
    print("# selected datasets: %i (%i RBPs)" %(len(sel_list), len(set(s["RBP"] for _, s in sel_list))))
    print("Selected per data ID (cell type): %s" %(", ".join("%s: %i" %(k, v) for k, v in sorted(dc.items(), key=lambda x: -x[1]))))
    print("Sample table:\n%s" %(samples_out))
    print("rbpbench batch/bias input table:\n%s" %(batch_out))
    print("")


################################################################################

if __name__ == "__main__":
    main()
