#!/usr/bin/env python3

import argparse
import gzip
import os
import shutil
import subprocess
import sys
import tempfile

import requests


"""
Lift over BED regions between genome assemblies (default: hg19 -> hg38)
with UCSC liftOver (conda: ucsc-liftover). The UCSC chain file is downloaded
if not present (stored in --chain-dir, re-used in later runs).

By default, regions that change length during liftover (e.g. spanning
assembly indels or partially unmapped) are removed (disable via
--keep-len-changes), and regions lifted onto non-standard chromosomes
(alt, fix, random, chrUn) are removed (disable via --keep-nonstd-chr).

Examples:

Single BED file:
bed_liftover.py --in sites.hg19.bed --out sites.hg38.bed

Several BED files (output folder, same file names):
bed_liftover.py --in a.bed b.bed c.bed --out hg38_beds/

Other assemblies (mouse mm10 -> mm39):
bed_liftover.py --in sites.mm10.bed --out sites.mm39.bed --source mm10 --target mm39

"""


################################################################################

def setup_argument_parser():
    """Setup argparse parser."""
    help_description = """
    Lift over BED regions between genome assemblies (default hg19 -> hg38)
    using UCSC liftOver (conda install -c bioconda ucsc-liftover). Chain
    file is downloaded from UCSC if not present.
    """
    p = argparse.ArgumentParser(add_help=False,
                                prog="bed_liftover.py",
                                description=help_description,
                                formatter_class=argparse.MetavarTypeHelpFormatter)
    p.add_argument("-h", "--help",
                   action="help",
                   help="Print help message")
    p.add_argument("--in",
                   dest="in_files",
                   type=str,
                   metavar='str',
                   nargs='+',
                   required=True,
                   help="Input BED file(s) (>= 3 columns, plain or gzipped)")
    p.add_argument("--out",
                   dest="out",
                   type=str,
                   metavar='str',
                   required=True,
                   help="Output BED file (single --in file) or output folder (several --in files, same file names, .gz removed)")
    p.add_argument("--source",
                   dest="source",
                   type=str,
                   metavar='str',
                   default="hg19",
                   help="Source (input) genome assembly UCSC name (default: hg19)")
    p.add_argument("--target",
                   dest="target",
                   type=str,
                   metavar='str',
                   default="hg38",
                   help="Target (output) genome assembly UCSC name (default: hg38)")
    p.add_argument("--chain-file",
                   dest="chain_file",
                   type=str,
                   metavar='str',
                   default=False,
                   help="Use this chain file instead of downloading it from UCSC (default: download)")
    p.add_argument("--chain-dir",
                   dest="chain_dir",
                   type=str,
                   metavar='str',
                   default=False,
                   help="Folder to store downloaded chain file (re-used if present) (default: output folder)")
    p.add_argument("--min-match",
                   dest="min_match",
                   type=float,
                   metavar='float',
                   default=0.95,
                   help="liftOver -minMatch, minimum ratio of bases that must remap (default: 0.95)")
    p.add_argument("--keep-len-changes",
                   dest="keep_len_changes",
                   default=False,
                   action="store_true",
                   help="Keep regions that changed length during liftover (default: remove)")
    p.add_argument("--keep-nonstd-chr",
                   dest="keep_nonstd_chr",
                   default=False,
                   action="store_true",
                   help="Keep regions lifted onto non-standard chromosomes (alt, fix, random, chrUn) (default: remove)")
    p.add_argument("--unmapped-out",
                   dest="unmapped_out",
                   default=False,
                   action="store_true",
                   help="Also output liftOver unmapped regions (output file name + .unmapped) (default: False)")
    return p


################################################################################

def get_chain_file_name(source, target):
    """
    Return UCSC chain file name.

    >>> get_chain_file_name("hg19", "hg38")
    'hg19ToHg38.over.chain.gz'
    >>> get_chain_file_name("mm10", "mm39")
    'mm10ToMm39.over.chain.gz'

    """
    return "%sTo%s.over.chain.gz" %(source, target[0].upper() + target[1:])


################################################################################

def get_chain_file_url(source, target):
    """
    Return UCSC chain file download URL.

    >>> get_chain_file_url("hg19", "hg38")
    'https://hgdownload.soe.ucsc.edu/goldenPath/hg19/liftOver/hg19ToHg38.over.chain.gz'

    """
    return "https://hgdownload.soe.ucsc.edu/goldenPath/%s/liftOver/%s" %(source, get_chain_file_name(source, target))


################################################################################

def download_chain_file(source, target, chain_dir, timeout=300):
    """
    Download UCSC chain file into chain_dir (if not already present).
    Return chain file path.

    """
    chain_file = os.path.join(chain_dir, get_chain_file_name(source, target))
    if os.path.isfile(chain_file):
        print("Use present chain file %s ... " %(chain_file))
        return chain_file
    url = get_chain_file_url(source, target)
    print("Download chain file from %s ... " %(url))
    tmp_file = chain_file + ".part"
    try:
        with requests.get(url, stream=True, timeout=timeout) as r:
            r.raise_for_status()
            with open(tmp_file, "wb") as f:
                for chunk in r.iter_content(chunk_size=1 << 20):
                    f.write(chunk)
    except requests.exceptions.RequestException as e:
        if os.path.exists(tmp_file):
            os.remove(tmp_file)
        sys.exit("ERROR: chain file download failed (%s). Check --source/--target names (UCSC assembly names, e.g. hg19, hg38, mm10, mm39), or provide --chain-file" %(str(e)))
    # Check gzip + chain format.
    with gzip.open(tmp_file, "rt") as f:
        first = f.readline()
    if not first.startswith("chain"):
        os.remove(tmp_file)
        sys.exit("ERROR: downloaded file %s is not a chain file" %(url))
    os.replace(tmp_file, chain_file)
    return chain_file


################################################################################

def is_std_chr(chr_id):
    """
    Check if chromosome ID is standard (no alt, fix, random, chrUn, ...).

    >>> is_std_chr("chr1"), is_std_chr("chrX"), is_std_chr("chrM")
    (True, True, True)
    >>> is_std_chr("chr1_KI270706v1_random"), is_std_chr("chrUn_GL000220v1"), is_std_chr("chr19_KI270938v1_alt")
    (False, False, False)

    """
    return "_" not in chr_id and not chr_id.startswith("chrUn")


################################################################################

def is_gzipped(in_file):
    """Check if file is gzipped (magic bytes)."""
    with open(in_file, "rb") as f:
        return f.read(2) == b"\x1f\x8b"


################################################################################

def liftover_bed(in_bed, out_bed, chain_file,
                 min_match=0.95,
                 keep_len_changes=False,
                 keep_nonstd_chr=False,
                 unmapped_file=False):
    """
    Lift over BED file with UCSC liftOver. To track region lengths, the
    region index is temporarily stored in the BED name column (original
    name column restored in output). Returns counts dictionary.

    """
    tmp_dir = tempfile.mkdtemp(prefix="bed_liftover_", dir=os.path.dirname(os.path.abspath(out_bed)))
    tmp_in = os.path.join(tmp_dir, "in.bed")
    tmp_out = os.path.join(tmp_dir, "out.bed")
    tmp_unmapped = os.path.join(tmp_dir, "unmapped.bed")

    # Input with index as name column, keep original columns.
    orig_rows = []
    f_open = gzip.open if is_gzipped(in_bed) else open
    with f_open(in_bed, "rt") as f, open(tmp_in, "w") as fo:
        for line in f:
            if not line.strip() or line.startswith(("#", "track", "browser")):
                continue
            cols = line.rstrip("\n").split("\t")
            assert len(cols) >= 3, "BED file %s with < 3 columns" %(in_bed)
            idx = len(orig_rows)
            orig_rows.append(cols)
            new_cols = cols[:3] + [str(idx)]
            if len(cols) >= 6:
                # liftOver needs score + strand column for strand handling.
                new_cols += ["0", cols[5]]
            fo.write("\t".join(new_cols) + "\n")

    cmd = ["liftOver", "-minMatch=%s" %(str(min_match)), tmp_in, chain_file, tmp_out, tmp_unmapped]
    try:
        res = subprocess.run(cmd, capture_output=True, text=True)
    except FileNotFoundError:
        shutil.rmtree(tmp_dir)
        sys.exit("ERROR: liftOver not found. Install via: conda install -c bioconda ucsc-liftover")
    if res.returncode != 0:
        shutil.rmtree(tmp_dir)
        sys.exit("ERROR: liftOver failed:\n%s" %(res.stderr))

    c_dic = {"c_in": len(orig_rows), "c_out": 0, "c_unmapped": 0,
             "c_len_changed": 0, "c_nonstd_chr": 0, "c_multi": 0}
    seen_idx = set()
    with open(tmp_out) as f, open(out_bed, "w") as fo:
        for line in f:
            cols = line.rstrip("\n").split("\t")
            idx = int(cols[3])
            if idx in seen_idx:
                c_dic["c_multi"] += 1
                continue
            seen_idx.add(idx)
            orig = orig_rows[idx]
            new_len = int(cols[2]) - int(cols[1])
            orig_len = int(orig[2]) - int(orig[1])
            if not keep_len_changes and new_len != orig_len:
                c_dic["c_len_changed"] += 1
                continue
            if not keep_nonstd_chr and not is_std_chr(cols[0]):
                c_dic["c_nonstd_chr"] += 1
                continue
            out_cols = cols[:3] + orig[3:]
            if len(orig) >= 6:
                out_cols[5] = cols[5]
            fo.write("\t".join(out_cols) + "\n")
            c_dic["c_out"] += 1

    with open(tmp_unmapped) as f:
        for line in f:
            if not line.startswith("#"):
                c_dic["c_unmapped"] += 1
    if unmapped_file:
        shutil.copyfile(tmp_unmapped, unmapped_file)
    shutil.rmtree(tmp_dir)
    return c_dic


################################################################################

def main():
    parser = setup_argument_parser()
    args = parser.parse_args()

    for in_file in args.in_files:
        assert os.path.isfile(in_file), "--in file %s does not exist" %(in_file)
    assert 0 < args.min_match <= 1, "--min-match needs to be > 0 and <= 1"

    # Output files.
    if len(args.in_files) > 1 or os.path.isdir(args.out):
        out_dir = args.out
        if not os.path.isdir(out_dir):
            os.makedirs(out_dir)
        out_files = []
        for in_file in args.in_files:
            name = os.path.basename(in_file)
            if name.endswith(".gz"):
                name = name[:-3]
            out_files.append(os.path.join(out_dir, name))
        assert len(set(out_files)) == len(out_files), "--in file names need to be unique for output folder"
    else:
        out_dir = os.path.dirname(os.path.abspath(args.out))
        assert os.path.isdir(out_dir), "output folder %s does not exist" %(out_dir)
        out_files = [args.out]
    for in_file, out_file in zip(args.in_files, out_files):
        assert os.path.abspath(in_file) != os.path.abspath(out_file), "output file == input file (%s)" %(in_file)

    if shutil.which("liftOver") is None:
        sys.exit("ERROR: liftOver not found. Install via: conda install -c bioconda ucsc-liftover")

    # Chain file.
    if args.chain_file:
        assert os.path.isfile(args.chain_file), "--chain-file %s does not exist" %(args.chain_file)
        chain_file = args.chain_file
    else:
        chain_dir = args.chain_dir if args.chain_dir else out_dir
        if not os.path.isdir(chain_dir):
            os.makedirs(chain_dir)
        chain_file = download_chain_file(args.source, args.target, chain_dir)

    print("Lift over %i BED file(s) (%s -> %s) ... " %(len(args.in_files), args.source, args.target))
    print("file\tc_in\tc_out\tc_unmapped\tc_len_changed\tc_nonstd_chr\tperc_out")
    for in_file, out_file in zip(args.in_files, out_files):
        unmapped_file = out_file + ".unmapped" if args.unmapped_out else False
        c_dic = liftover_bed(in_file, out_file, chain_file,
                             min_match=args.min_match,
                             keep_len_changes=args.keep_len_changes,
                             keep_nonstd_chr=args.keep_nonstd_chr,
                             unmapped_file=unmapped_file)
        perc = 100 * c_dic["c_out"] / c_dic["c_in"] if c_dic["c_in"] else 0.0
        print("%s\t%i\t%i\t%i\t%i\t%i\t%.2f" %(os.path.basename(in_file), c_dic["c_in"], c_dic["c_out"],
              c_dic["c_unmapped"], c_dic["c_len_changed"], c_dic["c_nonstd_chr"], perc))

    print("")
    print("Chain file used:\n%s" %(chain_file))
    if len(out_files) == 1:
        print("Lifted BED file:\n%s" %(out_files[0]))
    else:
        print("Lifted BED files in:\n%s" %(out_dir))
    print("")


################################################################################

if __name__ == "__main__":
    main()
