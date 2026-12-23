#!/usr/bin/env python3

import argparse
import gzip
import os
import re
import subprocess
import sys


"""
Prepare ClinVar SNV sets (GRCh38) for rbpbench variant, plus intron flank
regions near exons (splice site regions) as --in sites.

Steps:
1) Download ClinVar GRCh38 VCF (clinvar.vcf.gz, into raw/, re-used if present,
   --clinvar-vcf to use an existing file).
2) Keep SNVs with clinical significance (CLNSIG) pathogenic (Pathogenic,
   Likely_pathogenic, Pathogenic/Likely_pathogenic) or benign (Benign,
   Likely_benign, Benign/Likely_benign), and a review status with assertion
   criteria (>= 1 star, --min-stars). Conflicting / uncertain classifications
   are not used.
3) If --gtf is given: intron flank regions of MANE Select transcripts
   (Ensembl GTF tag "MANE_Select"), excluding the splice site dinucleotides:
   acceptor side = intron positions -3 to -(--flank-len) upstream of the
   3' splice site, donor side = intron positions +3 to +(--flank-len)
   downstream of the 5' splice site. Introns shorter than 2 * --flank-len
   are skipped.

Usage:
python -I datasets/clinvar/prepare_clinvar.py --gtf Homo_sapiens.GRCh38.112.gtf.gz

Output (in folder of this script, or --out):
raw/clinvar.vcf.gz              downloaded ClinVar VCF
clinvar_pathogenic.snvs.vcf     pathogenic / likely pathogenic SNVs
clinvar_benign.snvs.vcf         benign / likely benign SNVs
intron_acceptor_flanks.bed      intron flanks upstream of 3' splice sites (6-column BED)
intron_donor_flanks.bed         intron flanks downstream of 5' splice sites
clinvar_summary.tsv             SNV counts per class (all, in flanks)

"""

CLINVAR_URL = "https://ftp.ncbi.nlm.nih.gov/pub/clinvar/vcf_GRCh38/clinvar.vcf.gz"

PATHO_SET = {"Pathogenic", "Likely_pathogenic", "Pathogenic/Likely_pathogenic"}
BENIGN_SET = {"Benign", "Likely_benign", "Benign/Likely_benign"}

# ClinVar review status -> stars.
REVSTAT_STARS = {
    "practice_guideline": 4,
    "reviewed_by_expert_panel": 3,
    "criteria_provided,_multiple_submitters,_no_conflicts": 2,
    "criteria_provided,_single_submitter": 1,
    "criteria_provided,_conflicting_classifications": 1,
}


################################################################################

def get_clnsig_class(info):
    """
    Get class (pathogenic, benign, None) and review stars from VCF INFO field.

    >>> get_clnsig_class("ALLELEID=1;CLNREVSTAT=criteria_provided,_single_submitter;CLNSIG=Likely_pathogenic")
    ('pathogenic', 1)
    >>> get_clnsig_class("CLNREVSTAT=reviewed_by_expert_panel;CLNSIG=Benign")
    ('benign', 3)
    >>> get_clnsig_class("CLNREVSTAT=criteria_provided,_conflicting_classifications;CLNSIG=Conflicting_classifications_of_pathogenicity")
    (None, 1)
    >>> get_clnsig_class("CLNREVSTAT=no_assertion_criteria_provided;CLNSIG=Pathogenic")
    ('pathogenic', 0)

    """
    fields = dict(f.split("=", 1) for f in info.split(";") if "=" in f)
    sig = fields.get("CLNSIG", "")
    stars = REVSTAT_STARS.get(fields.get("CLNREVSTAT", ""), 0)
    cl = None
    if sig in PATHO_SET:
        cl = "pathogenic"
    elif sig in BENIGN_SET:
        cl = "benign"
    return cl, stars


################################################################################

def get_flank_regions(intron_s, intron_e, strand, flank_len, skip=2):
    """
    Get acceptor + donor side intron flank regions (0-based, end exclusive)
    of an intron (0-based start, end exclusive), excluding the first / last
    skip nt (splice site dinucleotides).

    >>> get_flank_regions(100, 300, "+", 50)
    ((250, 298), (102, 150))
    >>> get_flank_regions(100, 300, "-", 50)
    ((102, 150), (250, 298))
    >>> get_flank_regions(100, 180, "+", 50) is None
    True

    """
    if intron_e - intron_s < 2 * flank_len:
        return None
    left = (intron_s + skip, intron_s + flank_len)
    right = (intron_e - flank_len, intron_e - skip)
    if strand == "+":
        return right, left
    return left, right


################################################################################

def main():
    p = argparse.ArgumentParser(description="Prepare ClinVar SNV sets + intron flank regions for rbpbench variant")
    p.add_argument("--out", default=os.path.dirname(os.path.abspath(__file__)), help="Output folder (default: folder of this script)")
    p.add_argument("--clinvar-vcf", default=None, help="Use existing ClinVar GRCh38 VCF (.vcf.gz) instead of downloading")
    p.add_argument("--gtf", default=None, help="Ensembl GTF (with MANE_Select tags) to output intron flank regions")
    p.add_argument("--flank-len", type=int, default=50, help="Intron flank length (nt) next to splice sites (default: 50)")
    p.add_argument("--min-stars", type=int, default=1, help="Minimum ClinVar review status stars (default: 1)")
    args = p.parse_args()

    os.makedirs(args.out, exist_ok=True)
    vcf = args.clinvar_vcf
    if vcf is None:
        raw_dir = os.path.join(args.out, "raw")
        os.makedirs(raw_dir, exist_ok=True)
        vcf = os.path.join(raw_dir, "clinvar.vcf.gz")
        if not os.path.exists(vcf):
            print("Download %s ... " %(CLINVAR_URL))
            tmp = vcf + ".part"
            ret = subprocess.run(["curl", "-sSfL", "--retry", "3", "-o", tmp, CLINVAR_URL])
            if ret.returncode != 0:
                sys.exit("ERROR: download failed")
            os.rename(tmp, vcf)
    assert os.path.exists(vcf), "ClinVar VCF %s not found" %(vcf)

    out_vcfs = {cl: os.path.join(args.out, "clinvar_%s.snvs.vcf" %(cl)) for cl in ["pathogenic", "benign"]}
    counts = {"pathogenic": 0, "benign": 0}
    file_date = "-"
    print("Read ClinVar SNVs ... ")
    with gzip.open(vcf, "rt") as f, open(out_vcfs["pathogenic"], "w") as OUTP, open(out_vcfs["benign"], "w") as OUTB:
        outs = {"pathogenic": OUTP, "benign": OUTB}
        for line in f:
            if line.startswith("##fileDate="):
                file_date = line.strip().split("=", 1)[1]
            if line.startswith("#"):
                if line.startswith("##fileformat") or line.startswith("#CHROM"):
                    for o in outs.values():
                        o.write(line)
                continue
            cols = line.rstrip("\n").split("\t")
            if len(cols) < 8:
                continue
            ref, alt = cols[3], cols[4]
            if len(ref) != 1 or len(alt) != 1 or ref not in "ACGT" or alt not in "ACGT":
                continue
            cl, stars = get_clnsig_class(cols[7])
            if cl is None or stars < args.min_stars:
                continue
            outs[cl].write("\t".join(cols[:5] + [".", ".", "."]) + "\n")
            counts[cl] += 1
    print("ClinVar file date: %s" %(file_date))
    print("# pathogenic SNVs: %i, # benign SNVs: %i (>= %i stars)" %(counts["pathogenic"], counts["benign"], args.min_stars))

    summary = [["clinvar_file_date", file_date], ["min_stars", args.min_stars],
               ["pathogenic_snvs", counts["pathogenic"]], ["benign_snvs", counts["benign"]]]

    if args.gtf:
        print("Get intron flank regions of MANE Select transcripts ... ")
        tr_exons = {}
        opener = gzip.open if args.gtf.endswith(".gz") else open
        with opener(args.gtf, "rt") as f:
            for line in f:
                if line.startswith("#"):
                    continue
                cols = line.rstrip("\n").split("\t")
                if len(cols) < 9 or cols[2] != "exon" or 'tag "MANE_Select"' not in cols[8]:
                    continue
                m = re.search(r'transcript_id "([^"]+)"', cols[8])
                g = re.search(r'gene_name "([^"]+)"', cols[8])
                tid = m.group(1)
                chr_id = cols[0] if cols[0].startswith("chr") else "chr" + cols[0]
                if chr_id == "chrMT":
                    chr_id = "chrM"
                tr_exons.setdefault(tid, [chr_id, cols[6], g.group(1) if g else "-", []])[3].append((int(cols[3]) - 1, int(cols[4])))
        c_tr = len(tr_exons)
        flank_beds = {"acceptor": os.path.join(args.out, "intron_acceptor_flanks.bed"),
                      "donor": os.path.join(args.out, "intron_donor_flanks.bed")}
        c_fl = 0
        with open(flank_beds["acceptor"], "w") as OUTA, open(flank_beds["donor"], "w") as OUTD:
            for tid in sorted(tr_exons):
                chr_id, pol, gname, exons = tr_exons[tid]
                exons.sort()
                for i in range(len(exons) - 1):
                    fl = get_flank_regions(exons[i][1], exons[i + 1][0], pol, args.flank_len)
                    if fl is None:
                        continue
                    (a_s, a_e), (d_s, d_e) = fl
                    OUTA.write("%s\t%i\t%i\t%s;%s;acc\t0\t%s\n" %(chr_id, a_s, a_e, tid, gname, pol))
                    OUTD.write("%s\t%i\t%i\t%s;%s;don\t0\t%s\n" %(chr_id, d_s, d_e, tid, gname, pol))
                    c_fl += 1
        print("# MANE Select transcripts: %i, # introns with flanks: %i" %(c_tr, c_fl))
        summary += [["mane_transcripts", c_tr], ["introns_with_flanks", c_fl], ["flank_len", args.flank_len]]

    with open(os.path.join(args.out, "clinvar_summary.tsv"), "w") as OUT:
        for k, v in summary:
            OUT.write("%s\t%s\n" %(k, v))
    print("Done. Output in %s" %(args.out))


if __name__ == "__main__":
    main()
