#!/usr/bin/env python3

import argparse
import gzip
import os
import subprocess
import sys
import tempfile


"""
Download an ENCODE blacklist (Amemiya et al. 2019, Boyle lab,
https://github.com/Boyle-Lab/Blacklist/) and convert it to the 6-column
BED format used by rbpbench (rbpbench/content/hg38-blacklist.v2.6col.bed):
each region is output twice (+ and - strand), with the blacklist reason
(e.g. "Low Mappability", "High Signal Region") as name and score 0:

chr10	0	45700	Low Mappability	0	+
chr10	0	45700	Low Mappability	0	-

Usage:
get_encode_blacklist_bed.py --out hg38-blacklist.v2.6col.bed
get_encode_blacklist_bed.py --assembly mm10 --out mm10-blacklist.v2.6col.bed
get_encode_blacklist_bed.py --in hg38-blacklist.v2.bed.gz --out hg38-blacklist.v2.6col.bed

"""

BLACKLIST_URL = "https://github.com/Boyle-Lab/Blacklist/raw/master/lists/%s-blacklist.v2.bed.gz"
ASSEMBLIES = ["hg38", "hg19", "mm10", "dm6", "dm3", "ce11", "ce10"]


################################################################################

def convert_blacklist(in_file, out_file):
    """
    Convert blacklist BED (chr, start, end, reason; plain or gzipped) to
    6-column BED with both strands. Returns number of regions.

    >>> import tempfile
    >>> tmp = tempfile.NamedTemporaryFile("w", suffix=".bed", delete=False)
    >>> _ = tmp.write("chr10\\t0\\t45700\\tLow Mappability\\n")
    >>> tmp.close()
    >>> out = tmp.name + ".6col.bed"
    >>> convert_blacklist(tmp.name, out)
    1
    >>> [l.rstrip("\\n").split("\\t") for l in open(out)]
    [['chr10', '0', '45700', 'Low Mappability', '0', '+'], ['chr10', '0', '45700', 'Low Mappability', '0', '-']]
    >>> os.remove(tmp.name); os.remove(out)

    """
    with open(in_file, "rb") as f:
        gz = f.read(2) == b"\x1f\x8b"
    f_open = gzip.open if gz else open
    c_reg = 0
    with f_open(in_file, "rt") as f, open(out_file, "w") as OUT:
        for line in f:
            if line.startswith(("#", "track", "browser")) or not line.strip():
                continue
            cols = line.rstrip("\r\n").split("\t")
            assert len(cols) >= 3, "invalid BED line in %s:\n%s" %(in_file, line)
            reason = cols[3] if len(cols) > 3 and cols[3] else "blacklist"
            for pol in ["+", "-"]:
                OUT.write("%s\t%s\t%s\t%s\t0\t%s\n" %(cols[0], cols[1], cols[2], reason, pol))
            c_reg += 1
    return c_reg


################################################################################

def main():
    p = argparse.ArgumentParser(description="Download ENCODE blacklist and convert to 6-column BED (both strands) for rbpbench")
    p.add_argument("--out", dest="out_file", required=True, help="Output 6-column BED file")
    p.add_argument("--assembly", default="hg38", choices=ASSEMBLIES, help="Genome assembly of blacklist v2 (default: hg38)")
    p.add_argument("--in", dest="in_file", default=None, help="Use already downloaded blacklist BED (.bed or .bed.gz) instead of downloading")
    args = p.parse_args()

    tmp_dir = None
    in_file = args.in_file
    if in_file is None:
        url = BLACKLIST_URL %(args.assembly)
        tmp_dir = tempfile.mkdtemp(prefix="blacklist_")
        in_file = os.path.join(tmp_dir, os.path.basename(url))
        print("Download %s ... " %(url))
        ret = subprocess.run(["curl", "-sSfL", "--retry", "3", "-o", in_file, url])
        if ret.returncode != 0:
            sys.exit("ERROR: download failed")
    assert os.path.isfile(in_file), "blacklist file %s not found" %(in_file)
    c_reg = convert_blacklist(in_file, args.out_file)
    if tmp_dir:
        os.remove(in_file)
        os.rmdir(tmp_dir)
    print("# blacklist regions: %i (%i lines, both strands)" %(c_reg, 2 * c_reg))
    print("Output BED:\n%s" %(args.out_file))


if __name__ == "__main__":
    main()
