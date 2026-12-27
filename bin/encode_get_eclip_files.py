#!/usr/bin/env python3

import argparse
import gzip
import hashlib
import json
import os
import sys
import urllib.error
import urllib.request


"""
Download eCLIP files from the ENCODE portal (https://www.encodeproject.org),
given one or more experiment accessions (e.g. ENCSR661ICQ).

Downloaded by default (--get):
idr        IDR thresholded peaks (BED narrowPeak, both replicates)
rep-peaks  single replicate peaks (BED narrowPeak, one file per replicate)
ctrl-bam   control (size-matched input, SMInput) alignments BAM of the
           control experiment linked to the experiment (possible_controls)

Additionally available: ip-bam (IP alignments BAM, one file per replicate).

Peak files can be converted to 6-column BED files for RBPBench
(--to-rbpbench-bed), using the narrowPeak signalValue (log2 fold change,
column 7) or p-value (-log10 p-value, column 8) as BED score.

Note that ENCODE eCLIP BAM files are paired-end, with R2 reads mapping to
the RNA strand (i.e., use --bam-pp-mode 2 in bed_sample_background_regions.py).

Dependencies:
none (Python standard library only)

"""

ENCODE_URL = "https://www.encodeproject.org"
USER_AGENT = "rbpbench-encode-download/1.0"


################################################################################

def setup_argument_parser():
    """Setup argparse parser."""
    help_description = """
    Download eCLIP files from the ENCODE portal, given one or more experiment
    accessions (--exp, e.g. ENCSR661ICQ). By default, IDR thresholded peaks,
    single replicate peaks, and the control (size-matched input) BAM file of
    the linked control experiment are downloaded (--get). Peak files can be
    converted to RBPBench-compatible 6-column BED files (--to-rbpbench-bed).

    """
    p = argparse.ArgumentParser(add_help=False,
                                prog="encode_get_eclip_files.py",
                                description=help_description,
                                formatter_class=argparse.MetavarTypeHelpFormatter)

    # Required arguments.
    p.add_argument("-h", "--help",
                   action="help",
                   help="Print help message")
    p.add_argument("--exp",
                   dest="exp_ids",
                   type=str,
                   metavar='str',
                   nargs='+',
                   default=[],
                   help="One or more ENCODE experiment accessions (e.g. --exp ENCSR661ICQ ENCSR661ICR). Alternatively use --exp-list")
    p.add_argument("--exp-list",
                   dest="exp_list",
                   type=str,
                   metavar='str',
                   default=False,
                   help="File with ENCODE experiment accessions (one accession per row). Can be combined with --exp")
    p.add_argument("--out",
                   dest="out_folder",
                   type=str,
                   metavar='str',
                   required=True,
                   help="Results output folder")
    # File selection options.
    p.add_argument("--get",
                   dest="get_types",
                   type=str,
                   nargs='+',
                   default=["idr", "rep-peaks", "ctrl-bam"],
                   choices=["idr", "rep-peaks", "ctrl-bam", "ip-bam"],
                   help="Which files to download. idr: IDR thresholded peaks (both replicates). rep-peaks: single replicate peaks. ctrl-bam: control (size-matched input) alignments BAM. ip-bam: IP alignments BAM (one per replicate). Note that BAM files are several GB in size (default: idr rep-peaks ctrl-bam)")
    p.add_argument("--assembly",
                   dest="assembly",
                   type=str,
                   metavar='str',
                   default="GRCh38",
                   help="Genome assembly of the files to download (e.g. GRCh38, hg19, mm10) (default: GRCh38)")
    # Conversion options.
    p.add_argument("--to-rbpbench-bed",
                   dest="to_rbpbench_bed",
                   default=False,
                   action="store_true",
                   help="Convert downloaded peak files to 6-column BED files for RBPBench (.rbpbench.bed), with --bed-score-col as BED score and target + biosample as region ID (default: False)")
    p.add_argument("--bed-score-col",
                   dest="bed_score_col",
                   type=int,
                   default=7,
                   choices=[7, 8],
                   help="narrowPeak column used as BED score for --to-rbpbench-bed. 7: signalValue (log2 fold change). 8: pValue (-log10 p-value) (default: 7)")
    # Other options.
    p.add_argument("--dry-run",
                   dest="dry_run",
                   default=False,
                   action="store_true",
                   help="Only report which files would be downloaded, without downloading them (default: False)")
    p.add_argument("--overwrite",
                   dest="overwrite",
                   default=False,
                   action="store_true",
                   help="Download files again even if they already exist in --out folder. By default, existing files are kept (i.e., interrupted downloads can be resumed on file level) (default: False)")
    p.add_argument("--no-md5-check",
                   dest="no_md5_check",
                   default=False,
                   action="store_true",
                   help="Do not check MD5 sums of downloaded files (default: False)")
    return p


################################################################################

def get_encode_json(path):
    """
    Get JSON data from ENCODE portal for given path (e.g. /experiments/
    ENCSR661ICQ/ or just the accession ENCSR661ICQ).

    """
    if not path.startswith("/"):
        path = "/experiments/%s/" %(path)
    url = "%s%s?format=json" %(ENCODE_URL, path.rstrip("/") + "/")
    req = urllib.request.Request(url, headers={"Accept": "application/json",
                                               "User-Agent": USER_AGENT})
    try:
        with urllib.request.urlopen(req, timeout=120) as response:
            return json.loads(response.read().decode("utf-8"))
    except urllib.error.HTTPError as e:
        assert False, "ENCODE request for \"%s\" failed with HTTP error %s. Please check the accession" %(url, str(e.code))
    except urllib.error.URLError as e:
        assert False, "ENCODE request for \"%s\" failed (%s). Please check your internet connection" %(url, str(e.reason))


################################################################################

def clean_label(label):
    """
    Clean up a label for use in file names (keep alphanumeric characters,
    dots and dashes, replace everything else by underscores).

    >>> clean_label("PUM2")
    'PUM2'
    >>> clean_label("K562 cell line")
    'K562_cell_line'
    >>> clean_label("eGFP-ZNF622")
    'eGFP-ZNF622'

    """
    out_label = ""
    for c in str(label):
        out_label += c if (c.isalnum() or c in ".-") else "_"
    return out_label


################################################################################

def get_exp_infos(exp_data):
    """
    Get experiment infos (target label, biosample term name, control
    experiment accessions) from ENCODE experiment JSON data.

    >>> exp_data = {"target": {"label": "PUM2"}, "biosample_ontology": {"term_name": "K562"}, "possible_controls": [{"accession": "ENCSR439GXW"}]}
    >>> infos = get_exp_infos(exp_data)
    >>> infos["target"], infos["biosample"], infos["controls"]
    ('PUM2', 'K562', ['ENCSR439GXW'])

    """
    target = clean_label(exp_data.get("target", {}).get("label", "unknown_target"))
    biosample = clean_label(exp_data.get("biosample_ontology", {}).get("term_name", "unknown_biosample"))
    controls = [c["accession"] for c in exp_data.get("possible_controls", [])
                if "accession" in c]
    return {"target": target, "biosample": biosample, "controls": controls}


################################################################################

def select_encode_files(files_list, assembly,
                        file_format=False,
                        file_format_type=False,
                        output_type=False,
                        n_replicates=False):
    """
    Select released ENCODE files from files_list (ENCODE experiment JSON
    "files" list) with given assembly and properties. n_replicates: number
    of biological replicates the file is based on (1: single replicate
    file, 2: file based on two replicates, e.g. IDR peaks). Returned files
    are sorted by biological replicate number.

    Note that ENCODE eCLIP IDR peaks have output_type "peaks" just like
    single replicate peaks, so they are identified by the number of
    biological replicates.

    >>> files_list = [{"accession": "F2", "file_format": "bed", "file_format_type": "narrowPeak", "assembly": "GRCh38", "biological_replicates": [2], "status": "released"},
    ...               {"accession": "F1", "file_format": "bed", "file_format_type": "narrowPeak", "assembly": "GRCh38", "biological_replicates": [1], "status": "released"},
    ...               {"accession": "FI", "file_format": "bed", "file_format_type": "narrowPeak", "assembly": "GRCh38", "biological_replicates": [1, 2], "status": "released"},
    ...               {"accession": "FB", "file_format": "bigBed", "file_format_type": "narrowPeak", "assembly": "GRCh38", "biological_replicates": [1], "status": "released"},
    ...               {"accession": "FH", "file_format": "bed", "file_format_type": "narrowPeak", "assembly": "hg19", "biological_replicates": [1], "status": "released"},
    ...               {"accession": "FR", "file_format": "bed", "file_format_type": "narrowPeak", "assembly": "GRCh38", "biological_replicates": [1], "status": "revoked"}]
    >>> [f["accession"] for f in select_encode_files(files_list, "GRCh38", file_format="bed", file_format_type="narrowPeak", n_replicates=1)]
    ['F1', 'F2']
    >>> [f["accession"] for f in select_encode_files(files_list, "GRCh38", file_format="bed", file_format_type="narrowPeak", n_replicates=2)]
    ['FI']
    >>> [f["accession"] for f in select_encode_files(files_list, "hg19", file_format="bed", n_replicates=1)]
    ['FH']

    """
    sel_files = []
    for f in files_list:
        if f.get("status") != "released" or f.get("no_file_available"):
            continue
        if f.get("assembly") != assembly:
            continue
        if file_format and f.get("file_format") != file_format:
            continue
        if file_format_type and f.get("file_format_type") != file_format_type:
            continue
        if output_type and f.get("output_type") != output_type:
            continue
        reps = f.get("biological_replicates", [])
        if n_replicates and len(reps) != n_replicates:
            continue
        sel_files.append(f)
    return sorted(sel_files, key=lambda x: x.get("biological_replicates", []))


################################################################################

def get_file_label(file_data, file_type):
    """
    Get label describing an ENCODE file (used in output file names).

    >>> get_file_label({"biological_replicates": [1, 2]}, "idr")
    'idr_peaks'
    >>> get_file_label({"biological_replicates": [2]}, "rep-peaks")
    'rep2_peaks'
    >>> get_file_label({"biological_replicates": [1]}, "ip-bam")
    'rep1_ip'
    >>> get_file_label({"biological_replicates": [1]}, "ctrl-bam")
    'rep1_control'

    """
    reps = file_data.get("biological_replicates", [])
    rep_str = "rep" + "_".join([str(r) for r in reps]) if reps else "rep_na"
    if file_type == "idr":
        return "idr_peaks"
    elif file_type == "rep-peaks":
        return "%s_peaks" %(rep_str)
    elif file_type == "ip-bam":
        return "%s_ip" %(rep_str)
    return "%s_control" %(rep_str)


################################################################################

def get_file_extension(file_data):
    """
    Get file extension of an ENCODE file from its download href.

    >>> get_file_extension({"href": "/files/ENCFF880MWQ/@@download/ENCFF880MWQ.bed.gz"})
    '.bed.gz'
    >>> get_file_extension({"href": "/files/ENCFF786ZZB/@@download/ENCFF786ZZB.bam"})
    '.bam'

    """
    file_name = os.path.basename(file_data["href"])
    parts = file_name.split(".")
    return "." + ".".join(parts[1:]) if len(parts) > 1 else ""


################################################################################

def download_encode_file(file_data, out_file, md5_check=True):
    """
    Download ENCODE file to out_file, and check its MD5 sum (if md5_check).
    Return downloaded file size in bytes.

    """
    url = ENCODE_URL + file_data["href"]
    req = urllib.request.Request(url, headers={"User-Agent": USER_AGENT})
    md5 = hashlib.md5()
    c_bytes = 0
    try:
        with urllib.request.urlopen(req, timeout=300) as response, open(out_file, "wb") as out:
            while True:
                chunk = response.read(1024 * 1024)
                if not chunk:
                    break
                out.write(chunk)
                md5.update(chunk)
                c_bytes += len(chunk)
    except (urllib.error.HTTPError, urllib.error.URLError) as e:
        if os.path.exists(out_file):
            os.remove(out_file)
        assert False, "download of \"%s\" failed (%s)" %(url, str(e))

    if md5_check and file_data.get("md5sum"):
        if md5.hexdigest() != file_data["md5sum"]:
            os.remove(out_file)
            assert False, "MD5 sum of downloaded file \"%s\" does not match ENCODE MD5 sum (file removed). Please try again" %(out_file)
    return c_bytes


################################################################################

def narrowpeak_to_bed6(in_file, out_bed, region_id, score_col=7):
    """
    Convert ENCODE narrowPeak file (plain or gzipped) to 6-column BED file,
    using narrowPeak column score_col (7: signalValue == log2 fold change,
    8: pValue == -log10 p-value) as BED score, and region_id as BED region
    ID. Return number of output regions.

    >>> import tempfile, os
    >>> tmp_in = tempfile.NamedTemporaryFile(mode="w", suffix=".bed", delete=False)
    >>> _ = tmp_in.write("chr1\\t100\\t150\\t.\\t0\\t-\\t4.35\\t3.11\\t-1\\t-1\\n")
    >>> _ = tmp_in.write("chr2\\t200\\t260\\t.\\t0\\t+\\t2.10\\t5.22\\t-1\\t-1\\n")
    >>> tmp_in.close()
    >>> tmp_out = tempfile.NamedTemporaryFile(suffix=".bed", delete=False).name
    >>> narrowpeak_to_bed6(tmp_in.name, tmp_out, "PUM2_K562", score_col=7)
    2
    >>> print(open(tmp_out).read().replace("\\t", " "), end="")
    chr1 100 150 PUM2_K562 4.35 -
    chr2 200 260 PUM2_K562 2.10 +
    >>> _ = narrowpeak_to_bed6(tmp_in.name, tmp_out, "PUM2_K562", score_col=8)
    >>> print(open(tmp_out).read().replace("\\t", " "), end="")
    chr1 100 150 PUM2_K562 3.11 -
    chr2 200 260 PUM2_K562 5.22 +
    >>> os.remove(tmp_in.name); os.remove(tmp_out)

    """
    open_func = gzip.open if in_file.endswith(".gz") else open
    c_out = 0
    with open_func(in_file, "rt") as f, open(out_bed, "w") as out:
        for line in f:
            if line.startswith("#") or not line.strip():
                continue
            cols = line.rstrip("\n").split("\t")
            assert len(cols) >= score_col, "narrowPeak file \"%s\" has < %i columns" %(in_file, score_col)
            c_out += 1
            out.write("%s\t%s\t%s\t%s\t%s\t%s\n" %(cols[0], cols[1], cols[2],
                                                   region_id, cols[score_col - 1],
                                                   cols[5]))
    return c_out


################################################################################

def format_size(c_bytes):
    """
    Format file size in bytes as human readable string.

    >>> format_size(512)
    '512 B'
    >>> format_size(130563)
    '127.5 KB'
    >>> format_size(1150149862)
    '1.1 GB'

    """
    size = float(c_bytes)
    for unit in ["B", "KB", "MB", "GB"]:
        if size < 1024 or unit == "GB":
            if unit == "B":
                return "%i %s" %(int(size), unit)
            return "%.1f %s" %(size, unit)
        size /= 1024


################################################################################

def collect_exp_files(exp_id, assembly, get_types):
    """
    Collect ENCODE files to download for one experiment. Return dictionary
    with experiment infos and list of selected files (each with added
    "file_type" and "experiment" keys).

    """
    print("Get ENCODE experiment %s infos ... " %(exp_id))
    exp_data = get_encode_json(exp_id)
    assert "files" in exp_data, "no files found for ENCODE accession \"%s\". Is this an experiment accession?" %(exp_id)
    exp_infos = get_exp_infos(exp_data)
    print("Target: %s | biosample: %s | assay: %s" %(exp_infos["target"],
                                                     exp_infos["biosample"],
                                                     exp_data.get("assay_term_name", "NA")))

    sel_files = []

    if "idr" in get_types:
        idr_files = select_encode_files(exp_data["files"], assembly,
                                        file_format="bed",
                                        file_format_type="narrowPeak",
                                        n_replicates=2)
        if not idr_files:
            print("WARNING: no IDR peaks (BED narrowPeak, 2 replicates, assembly %s) found for %s" %(assembly, exp_id))
        for f in idr_files:
            f["file_type"] = "idr"
            sel_files.append(f)

    if "rep-peaks" in get_types:
        rep_files = select_encode_files(exp_data["files"], assembly,
                                        file_format="bed",
                                        file_format_type="narrowPeak",
                                        n_replicates=1)
        if not rep_files:
            print("WARNING: no single replicate peaks (BED narrowPeak, assembly %s) found for %s" %(assembly, exp_id))
        for f in rep_files:
            f["file_type"] = "rep-peaks"
            sel_files.append(f)

    if "ip-bam" in get_types:
        bam_files = select_encode_files(exp_data["files"], assembly,
                                        file_format="bam",
                                        output_type="alignments",
                                        n_replicates=1)
        if not bam_files:
            print("WARNING: no IP alignments BAM (assembly %s) found for %s" %(assembly, exp_id))
        for f in bam_files:
            f["file_type"] = "ip-bam"
            sel_files.append(f)

    if "ctrl-bam" in get_types:
        if not exp_infos["controls"]:
            print("WARNING: no control experiment (possible_controls) linked to %s" %(exp_id))
        for ctrl_id in exp_infos["controls"]:
            print("Get ENCODE control experiment %s infos ... " %(ctrl_id))
            ctrl_data = get_encode_json(ctrl_id)
            ctrl_bams = select_encode_files(ctrl_data.get("files", []), assembly,
                                            file_format="bam",
                                            output_type="alignments")
            if not ctrl_bams:
                print("WARNING: no control alignments BAM (assembly %s) found for %s" %(assembly, ctrl_id))
            for f in ctrl_bams:
                f["file_type"] = "ctrl-bam"
                f["control_experiment"] = ctrl_id
                sel_files.append(f)

    for f in sel_files:
        f["experiment"] = exp_id

    return {"exp_infos": exp_infos, "files": sel_files}


################################################################################

def main():

    parser = setup_argument_parser()
    args = parser.parse_args()

    """
    Checks.

    """
    exp_ids = list(args.exp_ids)
    if args.exp_list:
        assert os.path.exists(args.exp_list), "--exp-list file \"%s\" not found" %(args.exp_list)
        with open(args.exp_list) as f:
            for line in f:
                exp_id = line.strip()
                if exp_id and not exp_id.startswith("#"):
                    exp_ids.append(exp_id)
    assert exp_ids, "no experiment accessions given. Please provide --exp and / or --exp-list"
    # Remove duplicates, keep order.
    exp_ids = list(dict.fromkeys(exp_ids))
    for exp_id in exp_ids:
        assert exp_id.startswith("ENCSR"), "given accession \"%s\" is not an ENCODE experiment accession (expected format: ENCSR661ICQ)" %(exp_id)

    if not os.path.exists(args.out_folder):
        os.makedirs(args.out_folder)

    files_tsv = os.path.join(args.out_folder, "encode_files.tsv")

    """
    Collect files to download.

    """
    exp2res_dic = {}
    for exp_id in exp_ids:
        exp2res_dic[exp_id] = collect_exp_files(exp_id, args.assembly, args.get_types)

    c_files = sum([len(res["files"]) for res in exp2res_dic.values()])
    c_bytes_total = sum([f.get("file_size", 0) for res in exp2res_dic.values()
                         for f in res["files"]])
    print("")
    print("# files to download: %i (%s)" %(c_files, format_size(c_bytes_total)))
    assert c_files, "no files found for download. Please check --exp, --assembly, and --get settings"

    """
    Download files.

    """
    out_rows = []
    c_downloaded = 0
    c_existing = 0

    for exp_id in exp_ids:
        res = exp2res_dic[exp_id]
        exp_infos = res["exp_infos"]
        name_prefix = "%s_%s_%s" %(exp_infos["target"], exp_infos["biosample"], exp_id)

        for file_data in res["files"]:
            label = get_file_label(file_data, file_data["file_type"])
            out_file_name = "%s.%s%s" %(name_prefix, label, get_file_extension(file_data))
            out_file = os.path.join(args.out_folder, out_file_name)

            print("")
            print("%s (%s, %s, %s)" %(out_file_name, file_data["accession"],
                                      file_data["file_type"],
                                      format_size(file_data.get("file_size", 0))))

            if args.dry_run:
                print("--dry-run set, skip download ... ")
            elif os.path.exists(out_file) and not args.overwrite:
                print("File already exists, skip download (use --overwrite to download again) ... ")
                c_existing += 1
            else:
                print("Download %s ... " %(ENCODE_URL + file_data["href"]))
                c_bytes = download_encode_file(file_data, out_file,
                                               md5_check=not args.no_md5_check)
                print("Downloaded %s ... " %(format_size(c_bytes)))
                c_downloaded += 1

            rbpbench_bed = ""
            if args.to_rbpbench_bed and file_data["file_type"] in ["idr", "rep-peaks"] and not args.dry_run:
                rbpbench_bed = os.path.join(args.out_folder, "%s.%s.rbpbench.bed" %(name_prefix, label))
                region_id = "%s_%s" %(exp_infos["target"], exp_infos["biosample"])
                c_regions = narrowpeak_to_bed6(out_file, rbpbench_bed, region_id,
                                               score_col=args.bed_score_col)
                print("Converted to RBPBench BED (# regions: %i, score column %i) ... " %(c_regions, args.bed_score_col))

            out_rows.append([exp_id, exp_infos["target"], exp_infos["biosample"],
                             file_data["file_type"], file_data["accession"],
                             file_data.get("control_experiment", "-"),
                             args.assembly,
                             ",".join([str(r) for r in file_data.get("biological_replicates", [])]),
                             str(file_data.get("file_size", 0)),
                             file_data.get("md5sum", "-"),
                             out_file_name,
                             os.path.basename(rbpbench_bed) if rbpbench_bed else "-"])

    with open(files_tsv, "w") as out:
        out.write("experiment\ttarget\tbiosample\tfile_type\tfile_accession\tcontrol_experiment\tassembly\treplicates\tfile_size\tmd5sum\tfile_name\trbpbench_bed\n")
        for row in out_rows:
            out.write("\t".join(row) + "\n")

    print("")
    print("# experiments: %i" %(len(exp_ids)))
    print("# files downloaded: %i" %(c_downloaded))
    if c_existing:
        print("# files already present (not downloaded again): %i" %(c_existing))
    print("")
    print("OUTPUT FILES")
    print("============")
    print("Downloaded files folder:\n%s" %(args.out_folder))
    print("Downloaded files table .tsv:\n%s" %(files_tsv))
    print("")


################################################################################

if __name__ == '__main__':
    main()
