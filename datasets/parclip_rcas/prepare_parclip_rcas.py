#!/usr/bin/env python3

import argparse
import os
import re
import subprocess
import sys
import time

import requests


"""
Prepare PAR-CLIP binding site sets (clusters, hg19) from the RCAS
meta-analysis repository (https://github.com/BIMSBbioinfo/RCAS_meta-analysis,
Uyar et al. 2019, NAR 47(2):570), for use with rbpbench (bias, batch, ...).

Steps:
1) Download sampelInfo.txt (QC table) + cluster BED files of listed samples
   (into raw_hg19/, existing files are re-used).
2) Get cell line of each SRA/ENA run from ENA (cached in ena_runs.tsv).
   Cell line names are normalized (HEK 293, HEK-293, Flp-In T-REx 293 -> HEK293,
   293T, HEK293T cells -> HEK293T). Runs without ENA cell line info -> NA.
3) Lift over to hg38 (bin/bed_liftover.py, UCSC liftOver + chain file).
4) Select one run per RBP for given cell line(s) (--cell-lines, default
   HEK293): QC pass, >= --min-sites sites, highest ConversionSpecificity
   (T->C conversion specificity, RCAS QC table).
   PAR-CLIP background controls (G35, G45; ENA sample title "PAR-CLIP
   background") are excluded.
5) Write sample table (all runs + infos) and rbpbench batch/bias input table:
   rbp_id<tab>method_id<tab>data_id<tab>bed_file

BED column 5 = log10 read count of cluster (use with rbpbench bias
--top-sites, --bed-score-col 5).

Usage (run from anywhere):
python -I datasets/parclip_rcas/prepare_parclip_rcas.py

Output (in folder of this script, or --out):
raw_hg19/                      downloaded files (hg19)
hg38/                          lifted cluster BED files
hg19ToHg38.over.chain.gz       chain file
ena_runs.tsv                   ENA run infos (cached)
parclip_rcas_samples.tsv       all samples, incl. cell line, # sites, selection
parclip_hek293.batch_in.txt    selected runs (one per RBP)

"""

RCAS_RAW_URL = "https://raw.githubusercontent.com/BIMSBbioinfo/RCAS_meta-analysis/master"
ENA_URL = "https://www.ebi.ac.uk/ena/portal/api/filereport"


################################################################################

def setup_argument_parser():
    """Setup argparse parser."""
    p = argparse.ArgumentParser(description="Prepare RCAS meta-analysis PAR-CLIP sets (lifted to hg38) for rbpbench")
    p.add_argument("--out", dest="out_dir", type=str, metavar='str',
                   default=os.path.dirname(os.path.abspath(__file__)),
                   help="Output folder (default: folder of this script)")
    p.add_argument("--cell-lines", dest="cell_lines", type=str, metavar='str',
                   nargs='+', default=["HEK293"],
                   help="Select runs from these (normalized) cell lines, e.g. HEK293 HEK293T NA (default: HEK293)")
    p.add_argument("--data-id", dest="data_id", type=str, metavar='str',
                   default=False,
                   help="Data ID for output batch table (default: lowercase --cell-lines joined by _)")
    p.add_argument("--method-id", dest="method_id", type=str, metavar='str',
                   default="parclip",
                   help="Method ID for output batch table (default: parclip)")
    p.add_argument("--min-sites", dest="min_sites", type=int, metavar='int',
                   default=100,
                   help="Minimum # of sites (after liftover) for a run to be selected (default: 100)")
    p.add_argument("--all-runs", dest="all_runs", default=False, action="store_true",
                   help="Output all passing runs per RBP in batch table (RBP IDs get _<run> suffix) instead of best run per RBP")
    p.add_argument("--source", dest="source", type=str, metavar='str', default="hg19",
                   help="Assembly of RCAS BED files (default: hg19)")
    p.add_argument("--target", dest="target", type=str, metavar='str', default="hg38",
                   help="Target assembly (default: hg38)")
    return p


################################################################################

def normalize_cell_line(cl):
    """
    Normalize ENA cell line names.

    >>> normalize_cell_line("HEK 293"), normalize_cell_line("HEK-293"), normalize_cell_line("HEK293")
    ('HEK293', 'HEK293', 'HEK293')
    >>> normalize_cell_line("FlpIn T-Rex Human embryonic kidney 293 stable cell line")
    'HEK293'
    >>> normalize_cell_line("human embryonic kidney (HEK) 293 T-REx Flp-In cell lines")
    'HEK293'
    >>> normalize_cell_line("293T"), normalize_cell_line("HEK293T cells"), normalize_cell_line("")
    ('HEK293T', 'HEK293T', 'NA')

    """
    c = cl.strip()
    if not c:
        return "NA"
    cu = c.upper()
    if re.search(r"(^|[^0-9])293\s*-?T($|[^-A-Z])", cu) or "HEK293T" in cu.replace(" ", "").replace("-", ""):
        return "HEK293T"
    if "293" in cu:
        return "HEK293"
    return c


################################################################################

def normalize_rbp_id(rbp):
    """
    Normalize RBP name (isoform suffix removed).

    >>> normalize_rbp_id("FMR1iso7"), normalize_rbp_id("PUM2")
    ('FMR1', 'PUM2')

    """
    return re.sub(r"iso\d+$", "", rbp)


################################################################################

def download_file(url, out_file, timeout=300):
    """Download file (skip if present)."""
    if os.path.isfile(out_file) and os.path.getsize(out_file) > 0:
        return True
    tmp_file = out_file + ".part"
    for i in range(3):
        try:
            with requests.get(url, stream=True, timeout=timeout) as r:
                r.raise_for_status()
                with open(tmp_file, "wb") as f:
                    for chunk in r.iter_content(chunk_size=1 << 20):
                        f.write(chunk)
            os.replace(tmp_file, out_file)
            return True
        except requests.exceptions.RequestException as e:
            print("Download of %s failed (%s), retry ... " %(url, str(e)))
            time.sleep(10)
    if os.path.exists(tmp_file):
        os.remove(tmp_file)
    return False


################################################################################

def read_sample_info(in_file):
    """Read RCAS sampelInfo.txt into list of dictionaries."""
    rows = []
    with open(in_file) as f:
        header = f.readline().rstrip("\n").split("\t")
        for line in f:
            if not line.strip():
                continue
            cols = line.rstrip("\n").split("\t")
            rows.append(dict(zip(header, cols)))
    return rows


################################################################################

def get_ena_infos(acc_list, cache_file):
    """
    Get ENA run infos (cell line etc.) for run accessions, cached in
    cache_file. Returns run accession -> info dictionary.

    """
    fields = ["run_accession", "cell_line", "cell_type", "sample_title", "study_accession", "experiment_title"]
    ena_dic = {}
    if os.path.isfile(cache_file):
        with open(cache_file) as f:
            f.readline()
            for line in f:
                cols = line.rstrip("\n").split("\t")
                ena_dic[cols[0]] = dict(zip(fields, cols))
    new_accs = [a for a in acc_list if a not in ena_dic]
    if new_accs:
        print("Get cell line infos for %i runs from ENA ... " %(len(new_accs)))
    for acc in new_accs:
        try:
            r = requests.get(ENA_URL, params={"accession": acc, "result": "read_run",
                                              "fields": ",".join(fields), "format": "tsv"}, timeout=60)
            r.raise_for_status()
            lines = r.text.strip().split("\n")
            if len(lines) > 1:
                h = lines[0].split("\t")
                ena_dic[acc] = dict(zip(h, lines[1].split("\t")))
        except requests.exceptions.RequestException as e:
            print("WARNING: ENA lookup of %s failed (%s)" %(acc, str(e)))
    with open(cache_file, "w") as f:
        f.write("\t".join(fields) + "\n")
        for acc in sorted(ena_dic):
            f.write("\t".join(ena_dic[acc].get(x, "") for x in fields) + "\n")
    return ena_dic


################################################################################

def count_bed_sites(in_bed):
    """Count BED regions."""
    c = 0
    with open(in_bed) as f:
        for line in f:
            if line.strip() and not line.startswith(("#", "track", "browser")):
                c += 1
    return c


################################################################################

def main():
    args = setup_argument_parser().parse_args()

    out_dir = os.path.abspath(args.out_dir)
    raw_dir = os.path.join(out_dir, "raw_%s" %(args.source))
    lift_dir = os.path.join(out_dir, args.target)
    for d in [out_dir, raw_dir, lift_dir]:
        if not os.path.isdir(d):
            os.makedirs(d)
    data_id = args.data_id if args.data_id else "_".join(x.lower() for x in args.cell_lines)
    liftover_script = os.path.join(os.path.dirname(os.path.abspath(__file__)), "..", "..", "bin", "bed_liftover.py")
    liftover_script = os.path.abspath(liftover_script)
    assert os.path.isfile(liftover_script), "bed_liftover.py not found (%s)" %(liftover_script)

    # 1) Sample info + BED files.
    info_file = os.path.join(raw_dir, "sampelInfo.txt")
    assert download_file(RCAS_RAW_URL + "/rbp-binding-sites/sampelInfo.txt", info_file), "sampelInfo.txt download failed"
    samples = read_sample_info(info_file)
    print("# samples in sampelInfo.txt: %i" %(len(samples)))
    print("Download cluster BED files (%s) ... " %(args.source))
    c_fail = 0
    for s in samples:
        bed_name = "%s.clusters.bed" %(s["SRA"])
        s["raw_bed"] = os.path.join(raw_dir, bed_name)
        if not download_file(RCAS_RAW_URL + "/rbp-binding-sites/" + bed_name, s["raw_bed"]):
            s["raw_bed"] = ""
            c_fail += 1
    if c_fail:
        print("WARNING: %i BED file downloads failed" %(c_fail))

    # 2) ENA cell line infos.
    accs = sorted(set(s["SRA"] for s in samples if re.match(r"^[SDE]RR\d+$", s["SRA"])))
    ena_dic = get_ena_infos(accs, os.path.join(out_dir, "ena_runs.tsv"))
    for s in samples:
        e = ena_dic.get(s["SRA"], {})
        s["ena_cell_line"] = e.get("cell_line", "")
        s["cell_line"] = normalize_cell_line(s["ena_cell_line"])
        s["sample_title"] = e.get("sample_title", "")
        s["study"] = e.get("study_accession", "")

    # 3) Liftover.
    raw_beds = [s["raw_bed"] for s in samples if s["raw_bed"]]
    print("Lift over %i BED files (%s -> %s) ... " %(len(raw_beds), args.source, args.target))
    cmd = [sys.executable, "-I", liftover_script, "--in"] + raw_beds + ["--out", lift_dir,
           "--source", args.source, "--target", args.target, "--chain-dir", out_dir]
    res = subprocess.run(cmd, capture_output=True, text=True)
    if res.returncode != 0:
        sys.exit("ERROR: liftover failed:\n%s\n%s" %(res.stdout, res.stderr))
    lift_stats = {}
    for line in res.stdout.splitlines():
        cols = line.split("\t")
        if len(cols) == 7 and cols[0].endswith(".bed"):
            lift_stats[cols[0]] = cols[1:]
    for s in samples:
        s["hg38_bed"] = ""
        s["c_sites_in"] = 0
        s["c_sites"] = 0
        if s["raw_bed"]:
            name = os.path.basename(s["raw_bed"])
            s["hg38_bed"] = os.path.join(lift_dir, name)
            s["c_sites_in"] = int(lift_stats[name][0])
            s["c_sites"] = count_bed_sites(s["hg38_bed"])

    # 4) Select runs.
    sel_cl = set(args.cell_lines)
    rbp2cands = {}
    for s in samples:
        s["rbp_id"] = normalize_rbp_id(s["RBP"])
        s["selected"] = "no"
        s["select_comment"] = ""
        if "background" in s["sample_title"].lower():
            s["select_comment"] = "background control (no RBP)"
        elif s["cell_line"] not in sel_cl:
            s["select_comment"] = "cell line not selected"
        elif s.get("QC", "") != "pass":
            s["select_comment"] = "QC not pass"
        elif not s["hg38_bed"]:
            s["select_comment"] = "BED download failed"
        elif s["c_sites"] < args.min_sites:
            s["select_comment"] = "< %i sites" %(args.min_sites)
        else:
            rbp2cands.setdefault(s["rbp_id"], []).append(s)
    sel_list = []
    for rbp_id in sorted(rbp2cands):
        cands = sorted(rbp2cands[rbp_id], key=lambda x: (-float(x["ConversionSpecificity"]), -x["c_sites"]))
        if args.all_runs:
            for s in cands:
                s["selected"] = "yes"
                sel_list.append(("%s_%s" %(rbp_id, s["SRA"]), s))
        else:
            cands[0]["selected"] = "yes"
            sel_list.append((rbp_id, cands[0]))
            for s in cands[1:]:
                s["select_comment"] = "lower ConversionSpecificity than %s" %(cands[0]["SRA"])

    # 5) Output tables.
    samples_out = os.path.join(out_dir, "parclip_rcas_samples.tsv")
    cols = ["RBP", "rbp_id", "SRA", "Name", "QC", "ConversionSpecificity", "T2Cfraction", "Reads",
            "cell_line", "ena_cell_line", "sample_title", "study", "c_sites_in", "c_sites",
            "selected", "select_comment", "hg38_bed"]
    with open(samples_out, "w") as f:
        f.write("\t".join(cols) + "\n")
        for s in samples:
            f.write("\t".join(str(s.get(c, "")) for c in cols) + "\n")
    batch_out = os.path.join(out_dir, "parclip_%s.batch_in.txt" %(data_id))
    with open(batch_out, "w") as f:
        for rbp_id, s in sel_list:
            f.write("%s\t%s\t%s\t%s\n" %(rbp_id, args.method_id, data_id, s["hg38_bed"]))

    # Summary.
    cl_counts = {}
    for s in samples:
        cl_counts[s["cell_line"]] = cl_counts.get(s["cell_line"], 0) + 1
    print("")
    print("Cell lines (normalized, # runs): %s" %(", ".join("%s: %i" %(k, v) for k, v in sorted(cl_counts.items(), key=lambda x: -x[1]))))
    print("# sites in / after liftover: %i / %i" %(sum(s["c_sites_in"] for s in samples), sum(s["c_sites"] for s in samples)))
    print("# selected runs (%s): %i (%i RBPs)" %(",".join(args.cell_lines), len(sel_list), len(rbp2cands)))
    print("Sample table:\n%s" %(samples_out))
    print("rbpbench batch/bias input table:\n%s" %(batch_out))
    print("")


################################################################################

if __name__ == "__main__":
    main()
