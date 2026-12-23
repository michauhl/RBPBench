#!/usr/bin/env python3

import argparse
import gzip
import os
import shutil
import subprocess
import sys
import tempfile


"""
Create the gene regions folder used by bed_guess_assembly.py
(rbpbench/content/gene_regions/): gene region BED files of the original
GENCODE assemblies (human hg38, mouse mm39), lifted over to older assemblies
(hg19, hg18, mm10, mm9) with bed_liftover.py (UCSC liftOver, conda:
ucsc-liftover; each lift goes directly from the original assembly, e.g.
mm39ToMm9.over.chain.gz), plus metadata.tsv:

species	assembly	source	version	file	comment
human	hg38	GENCODE	v50	gene_regions.hg38.gencode.v50.bed.gz	original
human	hg19	GENCODE	v50	gene_regions.hg19.gencode.v50.lifted_from_hg38.bed.gz	lifted_from_hg38
...

Gene regions are extracted with gtf_extract_gene_region_bed.py (standard
chromosomes, BED column 4 = gene ID). GENCODE GTFs are downloaded unless
given (--human-gtf, --mouse-gtf). Output .bed.gz files are written without
time stamp (reproducible). Lifted genes that changed length or landed on
non-standard contigs (chrUn_*, *_alt, ...) are kept (bed_liftover.py
--keep-len-changes --keep-nonstd-chr), matching the bundled files.

Usage:
create_gene_regions_folder.py --out-dir gene_regions
create_gene_regions_folder.py --human-version 51 --mouse-version M40 --out-dir gene_regions
create_gene_regions_folder.py --species human --human-gtf gencode.v50.annotation.gtf.gz --out-dir gene_regions

"""

GENCODE_URL = {
    "human": "https://ftp.ebi.ac.uk/pub/databases/gencode/Gencode_human/release_%s/gencode.v%s.annotation.gtf.gz",
    "mouse": "https://ftp.ebi.ac.uk/pub/databases/gencode/Gencode_mouse/release_%s/gencode.v%s.annotation.gtf.gz",
}
# species -> (original assembly, lifted assemblies)
ASSEMBLIES = {
    "human": ("hg38", ["hg19", "hg18"]),
    "mouse": ("mm39", ["mm10", "mm9"]),
}
BIN_DIR = os.path.dirname(os.path.abspath(__file__))


################################################################################

def gzip_file(in_file, out_file):
    """gzip in_file to out_file without file name / time stamp."""
    with open(in_file, "rb") as f_in, open(out_file, "wb") as raw:
        with gzip.GzipFile(filename="", mode="wb", fileobj=raw, mtime=0) as f_out:
            shutil.copyfileobj(f_in, f_out)


################################################################################

def count_lines(in_file):
    """Count lines of (gzipped) file."""
    f_open = gzip.open if in_file.endswith(".gz") else open
    with f_open(in_file, "rt") as f:
        return sum(1 for _ in f)


################################################################################

def run(cmd):
    """Run command (list), exit on error."""
    print(" ".join(cmd))
    ret = subprocess.run(cmd)
    if ret.returncode != 0:
        sys.exit("ERROR: command failed (exit code %i)" %(ret.returncode))


################################################################################

def get_metadata_row(species, assembly, version, file_name, lifted_from=None):
    """
    Metadata row for metadata.tsv.

    >>> get_metadata_row("human", "hg19", "v50", "gene_regions.hg19.gencode.v50.lifted_from_hg38.bed.gz", "hg38")
    ['human', 'hg19', 'GENCODE', 'v50', 'gene_regions.hg19.gencode.v50.lifted_from_hg38.bed.gz', 'lifted_from_hg38']

    """
    return [species, assembly, "GENCODE", version, file_name, "lifted_from_" + lifted_from if lifted_from else "original"]


################################################################################

def main():
    p = argparse.ArgumentParser(description="Create gene regions folder (gene region BEDs of several assemblies + metadata.tsv) for bed_guess_assembly.py")
    p.add_argument("--out-dir", required=True, help="Output folder (e.g. rbpbench/content/gene_regions)")
    p.add_argument("--species", nargs="+", default=["human", "mouse"], choices=["human", "mouse"], help="Species (default: human mouse)")
    p.add_argument("--human-version", default="50", help="GENCODE human release (default: 50)")
    p.add_argument("--mouse-version", default="M39", help="GENCODE mouse release (default: M39)")
    p.add_argument("--human-gtf", default=None, help="Use this human GENCODE GTF instead of downloading (set --human-version accordingly)")
    p.add_argument("--mouse-gtf", default=None, help="Use this mouse GENCODE GTF instead of downloading (set --mouse-version accordingly)")
    p.add_argument("--chain-dir", default=None, help="Folder with (or to store downloaded) UCSC chain files (default: temporary folder)")
    p.add_argument("--min-match", type=float, default=0.95, help="liftOver -minMatch (bed_liftover.py --min-match) (default: 0.95)")
    args = p.parse_args()

    os.makedirs(args.out_dir, exist_ok=True)
    tmp_dir = tempfile.mkdtemp(prefix="gene_regions_")
    chain_dir = args.chain_dir if args.chain_dir else tmp_dir
    os.makedirs(chain_dir, exist_ok=True)
    rows = []
    try:
        for species in args.species:
            version = args.human_version if species == "human" else args.mouse_version
            gtf = args.human_gtf if species == "human" else args.mouse_gtf
            if gtf is None:
                url = GENCODE_URL[species] %(version, version)
                gtf = os.path.join(tmp_dir, os.path.basename(url))
                print("Download %s ... " %(url))
                run(["curl", "-sSfL", "--retry", "5", "--retry-all-errors", "--retry-delay", "10", "-o", gtf, url])
            assert os.path.isfile(gtf), "GTF file %s not found" %(gtf)
            ver_str = "v" + version
            orig_asm, lift_asms = ASSEMBLIES[species]
            orig_bed = os.path.join(tmp_dir, "gene_regions.%s.bed" %(orig_asm))
            run([sys.executable, os.path.join(BIN_DIR, "gtf_extract_gene_region_bed.py"), "--gtf", gtf, "--out", orig_bed])
            orig_name = "gene_regions.%s.gencode.%s.bed.gz" %(orig_asm, ver_str)
            gzip_file(orig_bed, os.path.join(args.out_dir, orig_name))
            rows.append(get_metadata_row(species, orig_asm, ver_str, orig_name))
            print("%s: %i gene regions" %(orig_name, count_lines(orig_bed)))
            for asm in lift_asms:
                lift_bed = os.path.join(tmp_dir, "gene_regions.%s.bed" %(asm))
                run([sys.executable, os.path.join(BIN_DIR, "bed_liftover.py"), "--in", orig_bed, "--out", lift_bed,
                     "--source", orig_asm, "--target", asm, "--chain-dir", chain_dir, "--min-match", str(args.min_match),
                     "--keep-len-changes", "--keep-nonstd-chr"])
                lift_name = "gene_regions.%s.gencode.%s.lifted_from_%s.bed.gz" %(asm, ver_str, orig_asm)
                gzip_file(lift_bed, os.path.join(args.out_dir, lift_name))
                rows.append(get_metadata_row(species, asm, ver_str, lift_name, orig_asm))
                print("%s: %i gene regions" %(lift_name, count_lines(lift_bed)))
    finally:
        shutil.rmtree(tmp_dir)

    # Keep metadata rows of species not rebuilt.
    meta_file = os.path.join(args.out_dir, "metadata.tsv")
    old_rows = []
    if os.path.exists(meta_file):
        with open(meta_file) as f:
            for i, line in enumerate(f):
                cols = line.rstrip("\n").split("\t")
                if i and cols and cols[0] not in args.species:
                    old_rows.append(cols)
    with open(meta_file, "w") as f:
        f.write("species\tassembly\tsource\tversion\tfile\tcomment\n")
        for row in sorted(old_rows + rows, key=lambda r: (r[0] != "human", r[5] != "original")):
            f.write("\t".join(row) + "\n")
    print("Metadata:\n%s" %(meta_file))


if __name__ == "__main__":
    main()
