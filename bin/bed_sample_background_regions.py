#!/usr/bin/env python3

import argparse
import json
import os
import random
import shutil
import statistics
import sys
from math import ceil

from rbpbench import benchlib


"""
Sample background (random negative) regions for a set of input regions
(--in BED), using the same background sampling as rbpbench enmo / nemo / reps
(--bg-mode 1: annotation-matched sampling based on --gtf annotations).

Additional options (not part of rbpbench modes): input site definition
(--mode, --max-len, overlap merging), filtering background regions by read
coverage in BAM files (--ctrl-bam, needs samtools), and by sequence
complexity (--bg-comp-thr). --bg-mode 4 outputs a mixture of
annotation-matched and shuffled background regions (--bg-mix-frac), --bg-mode 5
outputs the flanks of the input sites, and the
background set quality check (composition AUC) reports how well the two sets
can be separated by sequence composition alone.

Dependencies:
bedtools
samtools (only for --ctrl-bam)
fasta-shuffle-letters (MEME suite, only for --bg-mode 3 and 4)

"""


################################################################################

def setup_argument_parser():
    """Setup argparse parser."""
    help_description = """
    Given input regions (--in BED, genomic or transcript regions, strand-specific),
    sample background (random negative) regions with the same length distribution.
    By default (--bg-mode 1), background regions are sampled with the same
    region annotation profile as the input regions (annotation-matched sampling
    as in rbpbench enmo / nemo / reps, based on --gtf annotations: 3'UTR, CDS,
    5'UTR, intron classes, ncRNA classes, ...). For machine learning, --bg-mode 4
    is recommended, which outputs a mixture of annotation-matched and
    k-nt shuffled background regions (--bg-mix-frac). Background regions can
    further be filtered by read coverage (--ctrl-bam) and sequence complexity.
    Unless --no-qc is set, a background set quality check is run, reporting how
    well input sites and background regions can be separated by sequence
    composition alone (composition AUC).

    """
    p = argparse.ArgumentParser(add_help=False,
                                prog="bed_sample_background_regions.py",
                                description=help_description,
                                formatter_class=argparse.MetavarTypeHelpFormatter)

    # Required arguments.
    p.add_argument("-h", "--help",
                   action="help",
                   help="Print help message")
    p.add_argument("--in",
                   dest="in_sites",
                   type=str,
                   metavar='str',
                   required=True,
                   help="Input genomic or transcript regions BED file (>= 6 columns, strand-specific). Transcript regions need transcript IDs (present in --gtf) in column 1")
    p.add_argument("--genome",
                   dest="in_genome",
                   type=str,
                   metavar='str',
                   required=True,
                   help="Genomic sequences file (currently supported formats: FASTA)")
    p.add_argument("--gtf",
                   dest="in_gtf",
                   type=str,
                   metavar='str',
                   required=True,
                   help="Input GTF file with genomic annotations (compatible with --genome, e.g. from GENCODE or Ensembl)")
    p.add_argument("--out",
                   dest="out_folder",
                   type=str,
                   metavar='str',
                   required=True,
                   help="Results output folder")
    # Input site options.
    p.add_argument("--mode",
                   dest="site_mode",
                   type=int,
                   default=2,
                   choices=[1, 2, 3],
                   help="Define how to define input sites from --in regions. 1: take the center position of each region. 2: take the complete region. 3: take the upstream end position of each region. Sites are then extended via --ext (default: 2)")
    p.add_argument("--ext",
                   dest="ext_up_down",
                   type=str,
                   metavar='str',
                   default="0",
                   help="Up- and downstream extension of --in sites (after --mode site definition) in nucleotides (nt). Set e.g. --ext 30 for 30 nt on both sides, or --ext 20,10 for different up- and downstream extension (default: 0)")
    p.add_argument("--max-len",
                   dest="max_len",
                   type=int,
                   metavar='int',
                   default=None,
                   help="Maximum length of --in regions (before --mode site definition and --ext extension). Longer regions are removed (default: no length filter)")
    p.add_argument("--in-sc-col",
                   dest="in_score_col",
                   type=int,
                   metavar='int',
                   default=5,
                   help="--in BED score column used for score filtering (--in-sc-thr) and selecting best sites in case of overlaps. Stored BED score typically is log2 fold change or -log10 p-value of the region (default: 5)")
    p.add_argument("--in-sc-thr",
                   dest="in_sc_thr",
                   type=float,
                   metavar='float',
                   default=None,
                   help="Minimum site score (--in BED column 5, or set via --in-sc-col) for filtering (assuming higher score == better site) (default: None)")
    p.add_argument("--in-sc-thr-rev",
                   dest="in_sc_thr_rev_filter",
                   default=False,
                   action="store_true",
                   help="Reverse --in-sc-thr filtering and overlap site selection (i.e. the lower the better, e.g. if score column contains p-values) (default: False)")
    p.add_argument("--allow-overlaps",
                   dest="allow_overlaps",
                   default=False,
                   action="store_true",
                   help="Keep overlapping --in regions. By default, only the best-scoring region (see --in-sc-col) is kept for each group of overlapping regions (same strand) (default: False)")
    p.add_argument("--no-gene-filter",
                   dest="no_gene_filter",
                   default=False,
                   action="store_true",
                   help="Do not filter genomic --in regions by gene overlap. By default, only --in regions overlapping with --gtf genes (same strand) are kept (default: False)")
    p.add_argument("--keep-ids",
                   dest="keep_ids",
                   default=False,
                   action="store_true",
                   help="Keep --in BED column 4 region IDs (need to be unique) for output input regions (default: False)")
    p.add_argument("--pos-id-prefix",
                   dest="pos_id_prefix",
                   type=str,
                   metavar='str',
                   default="pos",
                   help="Input region ID prefix if new IDs are assigned (i.e., --keep-ids not set), e.g. pos_1, pos_2, ... (default: pos)")
    p.add_argument("--neg-id-prefix",
                   dest="neg_id_prefix",
                   type=str,
                   metavar='str',
                   default="neg",
                   help="Background region ID prefix, e.g. neg_1, neg_2, ... (default: neg)")
    # Background options.
    p.add_argument("--bg-mode",
                   dest="bg_mode",
                   type=int,
                   default=1,
                   choices=[1, 2, 3, 4, 5],
                   help="Define how to generate background regions with same length distribution as input sites. 1: sample annotation-matched background regions based on --gtf annotations assigned to input sites (same genomic / transcript region annotation profile, as in rbpbench enmo / nemo / reps). 2: sample random regions from transcript regions (based on --gtf, or --bg-incl-bed). 3: shuffle input site sequences (k-nt shuffling, see --bg-shuff-k), output as FASTA only. 4: mixture of 1 and 3 (set fraction via --bg-mix-frac), recommended for machine learning, as neither annotation-matched nor shuffled background regions alone can be separated from the input sites by a single shortcut (nucleotide composition for 1, real vs. shuffled sequence properties for 3). 5: flanks of the input sites (see --bg-flank-dist), the hardest background class, matched on gene, transcript, expression level, annotation and local composition by construction, and the class a sliding-window scanner actually meets; the pool holds at most 2 flanks per input site, so the background size is capped accordingly (default: 1)")
    p.add_argument("--bg-min-size",
                   dest="bg_min_size",
                   type=int,
                   metavar='int',
                   default=5000,
                   help="Minimum number of background regions to sample. Input set is multiplied until # of background regions >= --bg-min-size (and at least --bg-factor times). Note that background regions can be lost by filtering (N-containing, --bg-comp-thr, --ctrl-bam), or if sampling space is exhausted (default: 5000)")
    p.add_argument("--bg-factor",
                   dest="bg_factor",
                   type=int,
                   metavar='int',
                   default=1,
                   help="Minimum number of times the input set is used for sampling background regions (i.e., # background regions >= --bg-factor x # input sites). E.g. set higher if many background regions are expected to be filtered out by --ctrl-bam (default: 1)")
    p.add_argument("--bg-out-n",
                   dest="bg_out_n",
                   type=int,
                   metavar='int',
                   default=None,
                   help="Randomly select --bg-out-n background regions after filtering (e.g. same number as input sites). By default all remaining background regions are output (default: None)")
    p.add_argument("--bg-mask-bed",
                   dest="bg_mask_bed",
                   type=str,
                   metavar='str',
                   nargs='+',
                   default=False,
                   help="One or more BED files (.bed or .bed.gz, BED3 or BED6) with regions to exclude from background sampling (e.g. low-mappability regions from umap_low_mappability_bed.py, or other RBP binding sites). Regions without strand information are applied to both strands. Note that --in regions are always excluded (default: False)")
    p.add_argument("--bg-mask-blacklist",
                   dest="bg_mask_blacklist",
                   default=False,
                   action="store_true",
                   help="Add ENCODE blacklist regions (hg38) to excluded regions (default: False)")
    p.add_argument("--bg-incl-bed",
                   dest="bg_user_incl_bed",
                   type=str,
                   metavar='str',
                   default=False,
                   help="BED regions file (6-column format) defining from which regions to sample background regions. Only effective with --bg-mode 2 (by default, transcript regions from --gtf are used) (default: False)")
    p.add_argument("--bg-allow-sampled-overlap",
                   dest="allow_sampled_overlap",
                   default=False,
                   action="store_true",
                   help="Allow annotation-matched background regions (--bg-mode 1) to overlap each other. Can help to get the requested number of regions if sampling space is tight (default: False)")
    p.add_argument("--bg-same-genes",
                   dest="bg_same_genes",
                   default=False,
                   action="store_true",
                   help="Restrict annotation-matched background sampling (--bg-mode 1) to genes overlapping with --in sites (or transcripts containing --in sites for transcript sites). Background size is capped at 10x the number of input sites (overriding a larger --bg-min-size). If the sampling space of an annotation within these genes is exhausted, regions of the same annotation are sampled from all genes, before resorting to the fallback annotation (default: False)")
    p.add_argument("--bg-flank-dist",
                   dest="bg_flank_dist",
                   type=int,
                   metavar='int',
                   default=50,
                   help="Gap in nt between an input site and its flanking background regions (--bg-mode 5). Flanks have the same width as the site they flank, so the length distribution is matched without resampling. 0 abuts the site exactly, which is the hardest setting but puts sub-threshold signal into the background if peaks are broad or mis-centred: pass the relaxed / unthresholded peak set via --bg-mask-bed to drop those flanks (default: 50)")
    p.add_argument("--bg-shuff-k",
                   dest="bg_shuff_k",
                   type=int,
                   metavar='int',
                   default=2,
                   help="Define k for k-nt shuffling of input site sequences (--bg-mode 3) (default: 2)")
    p.add_argument("--bg-mix-frac",
                   dest="bg_mix_frac",
                   type=float,
                   metavar='float',
                   default=0.5,
                   help="Fraction of background regions generated by shuffling input site sequences (--bg-mode 3 style) for mixed background sets (--bg-mode 4). The remaining regions are sampled annotation-matched (--bg-mode 1 style). E.g. --bg-mix-frac 0.5 for half shuffled, half annotation-matched (default: 0.5)")
    p.add_argument("--bg-gc-match",
                   dest="bg_gc_match",
                   default=False,
                   action="store_true",
                   help="Match the GC content distribution of the background regions to the one of the input sites (--bg-mode 1, 2 and the sampled part of 4). Background regions are binned by GC content (--bg-gc-bin-width), and the largest subset keeping the input GC content distribution is selected. This removes GC content as a confounder, but reduces the background set size, so consider increasing --bg-min-size or --bg-factor (default: False)")
    p.add_argument("--bg-match-mode",
                   dest="bg_match_mode",
                   type=int,
                   default=1,
                   choices=[1, 2],
                   help="Define what to match for --bg-gc-match. 1: GC content distribution (bins of --bg-gc-bin-width). 2: mononucleotide composition, i.e., A, C, G and T frequencies (stricter, since GC content leaves the C vs G and A vs T composition unmatched; matched via propensity score over --bg-match-bins bins). NOTE that mode 2 can remove part of the binding signal for RBPs with strongly mononucleotide-biased motifs (e.g. poly-U or poly-A binders) (default: 1)")
    p.add_argument("--bg-match-bins",
                   dest="bg_match_bins",
                   type=int,
                   metavar='int',
                   default=20,
                   help="Number of propensity score bins used for --bg-match-mode 2. More bins match more closely but keep fewer background regions (default: 20)")
    p.add_argument("--bg-gc-bin-width",
                   dest="bg_gc_bin_width",
                   type=float,
                   metavar='float',
                   default=5.0,
                   help="GC content bin width (in percent) used for --bg-gc-match --bg-match-mode 1. Smaller values match more closely but keep fewer background regions (default: 5.0)")
    p.add_argument("--bg-comp-thr",
                   dest="bg_comp_thr",
                   type=float,
                   metavar='float',
                   default=None,
                   help="Minimum sequence complexity (normalized mono-nucleotide Shannon entropy, 0 to 1) of background regions, e.g. --bg-comp-thr 0.5 to remove low-complexity regions such as poly(A) stretches (default: no filtering)")
    p.add_argument("--tr-list",
                   dest="tr_list",
                   type=str,
                   metavar='str',
                   default=False,
                   help="File with transcript IDs (one ID per row) defining which transcripts to use from --gtf for annotations and background sampling. By default, the most prominent transcript of each gene is used")
    p.add_argument("--gtf-keep-all-bt",
                   dest="gtf_keep_all_bt",
                   default=False,
                   action="store_true",
                   help="Do not filter out --gtf genes based on gene biotype (currently filtered: artifact) (default: False)")
    # BAM coverage filter options.
    p.add_argument("--ctrl-bam",
                   dest="list_ctrl_bam",
                   type=str,
                   metavar='str',
                   nargs='+',
                   default=False,
                   help="One or more coordinate-sorted BAM files (e.g. eCLIP size-matched input or IP reads) used to filter background regions by read coverage (--min-bam-cov), i.e., keep only background regions where reads map (expressed / mappable regions). Only for genomic --in regions and --bg-mode 1 or 2. Requires samtools")
    p.add_argument("--min-bam-cov",
                   dest="min_bam_cov",
                   type=float,
                   metavar='float',
                   default=1,
                   help="Minimum number of --ctrl-bam reads overlapping a background region (default: 1)")
    p.add_argument("--bam-pp-mode",
                   dest="bam_pp_mode",
                   type=int,
                   default=1,
                   choices=[1, 2, 3],
                   help="Preprocessing of --ctrl-bam files. 1: no preprocessing (just merge if several given). 2: keep only R2 reads (e.g. for paired-end eCLIP data, where R2 reads map to the RNA strand). 3: keep only R1 reads (e.g. for iCLIP data) (default: 1)")
    p.add_argument("--bam-count-mode",
                   dest="bam_count_mode",
                   type=int,
                   default=1,
                   choices=[1, 2, 3],
                   help="Which --ctrl-bam reads to count for background regions. 1: reads on same strand as region. 2: reads on both strands. 3: reads on opposite strand (e.g. for paired-end eCLIP R1 reads, which map to the opposite strand). Note that with --bam-pp-mode 1 and paired-end data, R1 and R2 reads map to different strands (default: 1)")
    # Quality check options.
    p.add_argument("--no-qc",
                   dest="no_qc",
                   default=False,
                   action="store_true",
                   help="Do not run the background set quality check (composition AUC, GC + length comparison of input sites vs. background regions) (default: False)")
    p.add_argument("--qc-cv",
                   dest="qc_cv",
                   type=int,
                   metavar='int',
                   default=5,
                   help="Number of cross-validation folds for the background set quality check composition AUC (default: 5)")
    # Other options.
    p.add_argument("--random-seed",
                   dest="random_seed",
                   type=int,
                   metavar='int',
                   default=None,
                   help="Set a fixed random seed number (e.g. --random-seed 1) to obtain reproducible sampling results (default: None)")
    p.add_argument("--keep-tmp",
                   dest="keep_tmp",
                   default=False,
                   action="store_true",
                   help="Keep temporary files (in --out subfolder tmp_files) (default: False)")
    return p


################################################################################

def bed_get_location_ids(in_bed):
    """
    Get region location IDs (format: chr:s-e(strand), as in bedtools getfasta
    -s headers) for BED regions. Return dictionary location ID -> column 4 ID.

    """
    loc2id_dic = {}
    with open(in_bed) as f:
        for line in f:
            cols = line.rstrip("\n").split("\t")
            loc_id = "%s:%s-%s(%s)" %(cols[0], cols[1], cols[2], cols[5])
            loc2id_dic[loc_id] = cols[3]
    return loc2id_dic


################################################################################

def bed_remove_duplicate_regions(in_bed, out_bed):
    """
    Remove duplicate regions (same chr, start, end, strand), keeping first.
    Return number of removed regions.

    """
    seen = set()
    c_removed = 0
    with open(in_bed) as f, open(out_bed, "w") as out:
        for line in f:
            cols = line.rstrip("\n").split("\t")
            if len(cols) < 6:
                continue
            key = (cols[0], cols[1], cols[2], cols[5])
            if key in seen:
                c_removed += 1
                continue
            seen.add(key)
            out.write(line)
    return c_removed


################################################################################

def extract_bed_seqs(in_bed, in_fa, tmp_folder, tmp_prefix):
    """
    Extract sequences of BED regions from FASTA (bedtools getfasta -s).
    Return dictionary column 4 region ID -> sequence (uppercase DNA).
    Regions whose sequences could not be extracted are missing.

    """
    tmp_fa = os.path.join(tmp_folder, tmp_prefix + ".tmp.fa")
    benchlib.bed_extract_sequences_from_fasta(in_bed, in_fa, tmp_fa,
                                              print_warnings=True)
    loc2id_dic = bed_get_location_ids(in_bed)
    loc_seqs_dic = benchlib.read_fasta_into_dic_fast(tmp_fa,
                                                     convert_seq_mode=2,
                                                     id_check=True)
    seqs_dic = {}
    for loc_id, seq in loc_seqs_dic.items():
        if loc_id in loc2id_dic:
            seqs_dic[loc2id_dic[loc_id]] = seq
    os.remove(tmp_fa)
    return seqs_dic


################################################################################

def bed_keep_ids(in_bed, out_bed, ids_dic, new_id_prefix=None):
    """
    Keep BED rows with column 4 ID in ids_dic (in input order). If
    new_id_prefix is set, assign new IDs (new_id_prefix_1, ...).
    Return mapping old ID -> new ID.

    """
    old2new_dic = {}
    c_out = 0
    with open(in_bed) as f, open(out_bed, "w") as out:
        for line in f:
            cols = line.rstrip("\n").split("\t")
            if cols[3] not in ids_dic:
                continue
            c_out += 1
            new_id = cols[3]
            if new_id_prefix is not None:
                new_id = "%s_%i" %(new_id_prefix, c_out)
            old2new_dic[cols[3]] = new_id
            out.write("%s\t%s\t%s\t%s\t%s\t%s\n" %(cols[0], cols[1], cols[2], new_id, cols[4], cols[5]))
    return old2new_dic


################################################################################

def filter_bg_seqs_dic(seqs_dic, comp_thr=None):
    """
    Remove sequences that are empty or contain N, and (if comp_thr given)
    sequences with normalized mono-nucleotide Shannon entropy < comp_thr.
    Sequences are removed in-place. Return tuple of # removed N-containing
    and # removed low-complexity sequences.

    >>> seqs_dic = {"s1": "ACGTACGT", "s2": "ACGTNNGT", "s3": "AAAAAAAA", "s4": ""}
    >>> filter_bg_seqs_dic(seqs_dic, comp_thr=0.5)
    (2, 1)
    >>> sorted(seqs_dic)
    ['s1']

    """
    c_n = 0
    c_comp = 0
    for rid in list(seqs_dic.keys()):
        seq = seqs_dic[rid]
        if not seq or "N" in seq:
            c_n += 1
            del seqs_dic[rid]
            continue
        if comp_thr is not None:
            if benchlib.seq_calc_entropy(seq, k=1) < comp_thr:
                c_comp += 1
                del seqs_dic[rid]
    return c_n, c_comp


################################################################################

def subsample_seqs_dic(seqs_dic, n, rng):
    """
    Randomly select n sequences from seqs_dic (keeping their original
    order, assuming IDs with format prefix_number).

    >>> seqs_dic = {"bg_1": "A", "bg_2": "C", "bg_3": "G", "bg_4": "T"}
    >>> sorted(subsample_seqs_dic(seqs_dic, 2, random.Random(1)))
    ['bg_2', 'bg_3']
    >>> sorted(subsample_seqs_dic(seqs_dic, 10, random.Random(1)))
    ['bg_1', 'bg_2', 'bg_3', 'bg_4']

    """
    ids_list = sorted(seqs_dic, key=lambda x: int(x.split("_")[-1]))
    if n >= len(ids_list):
        return seqs_dic
    sel_ids = set(rng.sample(ids_list, n))
    return {rid: seqs_dic[rid] for rid in ids_list if rid in sel_ids}


################################################################################

def seqs_get_gc_list(seqs_list):
    """
    Get list of GC content percentages for list of sequences.

    >>> seqs_get_gc_list(["ACGT", "GGCC", "AATT"])
    [50.0, 100.0, 0.0]

    """
    gc_list = []
    for seq in seqs_list:
        seq = seq.upper()
        c_gc = seq.count("G") + seq.count("C")
        c_acgt = c_gc + seq.count("A") + seq.count("T")
        gc_list.append(round(100 * c_gc / c_acgt, 2) if c_acgt else 0.0)
    return gc_list


################################################################################

def plot_gc_distr(gc_list1, gc_list2, plot_out,
                  label1="Input sites",
                  label2="Background regions"):
    """
    Plot GC content distributions of two sequence sets.

    """
    from matplotlib import pyplot as plt

    plt.figure(figsize=(10, 6))
    plt.hist(gc_list1, bins=50, alpha=0.5, label=label1, density=True)
    plt.hist(gc_list2, bins=50, alpha=0.5, label=label2, density=True)
    plt.xlabel('GC content (%)')
    plt.ylabel('Density')
    plt.title('GC content distribution of sequence sets')
    plt.legend(loc='upper right')
    plt.savefig(plot_out)
    plt.close()


################################################################################

def main():

    parser = setup_argument_parser()
    args = parser.parse_args()

    """
    Checks.

    """
    assert os.path.exists(args.in_sites), "--in file \"%s\" not found" %(args.in_sites)
    assert os.path.exists(args.in_genome), "--genome file \"%s\" not found" %(args.in_genome)
    assert os.path.exists(args.in_gtf), "--gtf file \"%s\" not found" %(args.in_gtf)
    assert benchlib.is_tool("bedtools"), "bedtools not in PATH"
    benchlib.bed_check_format(args.in_sites, param_str="--in")
    assert benchlib.boundary_check(args.bg_min_size, 1, 1000000), "set --bg-min-size expected to be >= 1 and <= 1000000"
    assert benchlib.boundary_check(args.bg_factor, 1, 100), "set --bg-factor expected to be >= 1 and <= 100"
    assert benchlib.boundary_check(args.bg_shuff_k, 1, 5), "set --bg-shuff-k expected to be >= 1 and <= 5"
    assert benchlib.boundary_check(args.in_score_col, 1, 1000), "set --in-sc-col expected to be >= 1"
    if args.max_len is not None:
        assert args.max_len >= 1, "set --max-len expected to be >= 1"
    if args.bg_out_n is not None:
        assert args.bg_out_n >= 1, "set --bg-out-n expected to be >= 1"
    if args.bg_comp_thr is not None:
        assert benchlib.boundary_check(args.bg_comp_thr, 0.0, 1.0), "set --bg-comp-thr expected to be >= 0 and <= 1"
    if args.bg_user_incl_bed:
        assert args.bg_mode == 2, "--bg-incl-bed only effective with --bg-mode 2"
        assert os.path.exists(args.bg_user_incl_bed), "--bg-incl-bed file \"%s\" not found" %(args.bg_user_incl_bed)
        benchlib.bed_check_format(args.bg_user_incl_bed, param_str="--bg-incl-bed")
    if args.bg_mask_bed:
        for mask_bed in args.bg_mask_bed:
            assert os.path.exists(mask_bed), "--bg-mask-bed file \"%s\" not found" %(mask_bed)
    if args.bg_same_genes:
        assert args.bg_mode in [1, 4], "--bg-same-genes only effective with --bg-mode 1 or 4"
    if args.list_ctrl_bam:
        assert args.bg_mode in [1, 2, 4, 5], "--ctrl-bam only supported for --bg-mode 1, 2, 4 or 5"
        assert benchlib.is_tool("samtools"), "--ctrl-bam set, but samtools not in PATH"
        for bam_file in args.list_ctrl_bam:
            assert os.path.exists(bam_file), "--ctrl-bam file \"%s\" not found" %(bam_file)
    if args.bg_mode in [3, 4]:
        assert benchlib.is_tool("fasta-shuffle-letters"), "--bg-mode %i needs fasta-shuffle-letters (MEME suite) in PATH" %(args.bg_mode)
    assert benchlib.boundary_check(args.bg_mix_frac, 0.0, 1.0), "set --bg-mix-frac expected to be >= 0 and <= 1"
    assert benchlib.boundary_check(args.bg_gc_bin_width, 0.5, 50.0), "set --bg-gc-bin-width expected to be >= 0.5 and <= 50"
    assert benchlib.boundary_check(args.bg_match_bins, 2, 1000), "set --bg-match-bins expected to be >= 2 and <= 1000"
    if args.bg_gc_match:
        assert args.bg_mode != 3, "--bg-gc-match not available for --bg-mode 3 (shuffling already preserves GC content)"
    assert benchlib.boundary_check(args.qc_cv, 2, 100), "set --qc-cv expected to be >= 2 and <= 100"
    for id_prefix in [args.pos_id_prefix, args.neg_id_prefix]:
        assert id_prefix and not any(c.isspace() for c in id_prefix), "ID prefixes must be non-empty strings without whitespace"

    ext_up, ext_down = benchlib.get_ext_parts(args.ext_up_down)

    if args.random_seed is not None:
        random.seed(args.random_seed)

    benchlib_path = os.path.dirname(benchlib.__file__)
    blacklist_bed = os.path.join(benchlib_path, "content", "hg38-blacklist.v2.6col.bed")

    """
    Output files.

    """
    if not os.path.exists(args.out_folder):
        os.makedirs(args.out_folder)
    tmp_folder = os.path.join(args.out_folder, "tmp_files")
    if not os.path.exists(tmp_folder):
        os.makedirs(tmp_folder)

    pos_bed = os.path.join(args.out_folder, "input_sites.bed")
    pos_fa = os.path.join(args.out_folder, "input_sites.fa")
    neg_bed = os.path.join(args.out_folder, "background_regions.bed")
    neg_fa = os.path.join(args.out_folder, "background_regions.fa")
    bam_counts_bed = os.path.join(args.out_folder, "background_regions.ctrl_read_counts.bed")
    len_plot = os.path.join(args.out_folder, "region_length_distribution.png")
    sampling_report_json = os.path.join(args.out_folder, "sampling_report.json")
    neg_sources_tsv = os.path.join(args.out_folder, "background_regions.sources.tsv")
    qc_json = os.path.join(args.out_folder, "background_set_qc.json")
    gc_plot = os.path.join(args.out_folder, "gc_content_distribution.png")
    settings_json = os.path.join(args.out_folder, "settings.json")
    chr_len_file = os.path.join(tmp_folder, "reference_lengths.tmp.txt")
    tmp1_bed = os.path.join(tmp_folder, "in_sites.1.tmp.bed")
    tmp2_bed = os.path.join(tmp_folder, "in_sites.2.tmp.bed")
    tmp3_bed = os.path.join(tmp_folder, "in_sites.3.tmp.bed")
    tmp4_bed = os.path.join(tmp_folder, "in_sites.4.tmp.bed")
    gene_regions_bed = os.path.join(tmp_folder, "gene_regions.tmp.bed")
    bg_excl_bed = os.path.join(tmp_folder, "background_excluded_regions.tmp.bed")
    bg_incl_bed = os.path.join(tmp_folder, "background_included_regions.tmp.bed")
    bg_shuffle_in_bed = os.path.join(tmp_folder, "background_shuffle_in.tmp.bed")
    neg1_bed = os.path.join(tmp_folder, "background.1.tmp.bed")
    neg2_bed = os.path.join(tmp_folder, "background.2.tmp.bed")
    neg3_bed = os.path.join(tmp_folder, "background.3.tmp.bed")
    tr_seqs_fa = os.path.join(tmp_folder, "transcript_sequences.tmp.fa")
    in_ctrl_bam = os.path.join(tmp_folder, "ctrl_reads.tmp.bam")

    for out_file in [neg_bed, neg_fa, bam_counts_bed, sampling_report_json,
                     neg_sources_tsv, qc_json, gc_plot]:
        if os.path.exists(out_file):
            os.remove(out_file)

    """
    Reference lengths + chromosome ID style.

    """
    print("Get --genome chromosome IDs + sizes ... ")
    chr_len_dic = {}
    benchlib.genome_fasta_get_chr_sizes_file(args.in_genome, chr_len_file,
                                             check_ids=True,
                                             seq_len_dic=chr_len_dic)
    chr_ids_dic = {chr_id: 1 for chr_id in chr_len_dic}
    chr_style = benchlib.guess_chr_id_style(chr_ids_dic)

    # Genomic or transcript input sites?
    chr_ids_in_dic = benchlib.bed_read_chr_ids_dic(args.in_sites)
    assert chr_ids_in_dic, "--in BED seems to be empty"
    genomic_sites = any(chr_id in chr_ids_dic for chr_id in chr_ids_in_dic)
    if genomic_sites:
        print("--in regions are genomic regions ... ")
    else:
        print("--in regions are transcript regions ... ")
        assert not args.list_ctrl_bam, "--ctrl-bam only supported for genomic --in regions"

    """
    Read in --gtf gene + transcript infos.

    """
    skip_gene_biotype_dic = None
    if args.gtf_keep_all_bt:
        skip_gene_biotype_dic = False

    print("Read in gene features from --gtf ... ")
    tr2gid_dic = {}
    gid2gio_dic = benchlib.gtf_read_in_gene_infos(args.in_gtf,
                                                  tr2gid_dic=tr2gid_dic,
                                                  check_chr_ids_dic=chr_ids_dic,
                                                  skip_gene_biotype_dic=skip_gene_biotype_dic,
                                                  chr_style=chr_style,
                                                  empty_check=False)
    assert gid2gio_dic, "no gene infos read in from --gtf. Please provide a valid / compatible GTF file (e.g. from GENCODE or Ensembl)"
    print("# gene features read in from --gtf:", len(gid2gio_dic))

    if not genomic_sites:
        for tr_id in chr_ids_in_dic:
            assert tr_id in tr2gid_dic, "transcript ID \"%s\" from --in BED not found in --gtf. Please provide compatible --in and --gtf files" %(tr_id)

    if args.tr_list:
        assert os.path.exists(args.tr_list), "--tr-list file \"%s\" not found" %(args.tr_list)
        tr_ids_dic = benchlib.read_ids_into_dic(args.tr_list, check_dic=False)
        assert tr_ids_dic, "no IDs read in from --tr-list file"
        for tr_id in tr_ids_dic:
            assert tr_id in tr2gid_dic, "transcript ID \"%s\" from --tr-list not found in --gtf" %(tr_id)
            tr_ids_dic[tr_id] = tr2gid_dic[tr_id]
        print("# transcript IDs (read in from --tr-list):", len(tr_ids_dic))
    else:
        print("Select most prominent transcript for each gene ... ")
        tr_ids_dic = benchlib.select_mpts_from_gene_infos(gid2gio_dic,
                                basic_tag=False,
                                ensembl_canonical_tag=False,
                                prior_basic_tag=True,
                                prior_mane_select=True,
                                prior_lncrna_primary_tag=True,
                                only_tsl=False)
        assert tr_ids_dic, "most prominent transcript selection failed. Please contact developers"
        print("# transcript IDs (most prominent transcripts):", len(tr_ids_dic))

    # Transcripts containing --in sites (transcript sites).
    if not genomic_sites:
        for tr_id in chr_ids_in_dic:
            tr_ids_dic[tr_id] = tr2gid_dic[tr_id]

    print("Check minus-strand exon order in --gtf ... ")
    correct_min_ex_order = benchlib.gtf_check_exon_order(args.in_gtf)

    print("Read in transcript infos from --gtf ... ")
    tid2tio_dic = benchlib.gtf_read_in_transcript_infos(args.in_gtf,
                                                        tr_ids_dic=tr_ids_dic,
                                                        correct_min_ex_order=correct_min_ex_order,
                                                        chr_style=chr_style,
                                                        empty_check=False)
    assert tid2tio_dic, "no transcript infos read in from --gtf. Please contact developers"

    # Gene regions on transcript infos (for gene region annotations).
    for tid in tid2tio_dic:
        gid = tr2gid_dic[tid]
        tid2tio_dic[tid].gene_s = gid2gio_dic[gid].gene_s
        tid2tio_dic[tid].gene_e = gid2gio_dic[gid].gene_e

    tr_len_dic = {tid: tid2tio_dic[tid].tr_length for tid in tid2tio_dic}

    # Reference lengths for --in sites (chromosomes or transcripts).
    ref_len_dic = chr_len_dic
    seqs_fa = args.in_genome
    if not genomic_sites:
        ref_len_dic = tr_len_dic
        benchlib.output_chromosome_lengths_file(tr_len_dic, chr_len_file)
        print("Extract transcript sequences ... ")
        tr_seqs_dic = benchlib.get_transcript_sequences_from_gtf(tid2tio_dic, args.in_genome,
                                                                 tr_ids_dic=tr_ids_dic,
                                                                 tmp_out_folder=tmp_folder)
        benchlib.fasta_output_dic(tr_seqs_dic, tr_seqs_fa, split=True)
        seqs_fa = tr_seqs_fa
        del tr_seqs_dic

    """
    Process --in sites.
    1) Filter by gene overlap (genomic sites, unless --no-gene-filter).
    2) Filter by score / length, assign IDs.
    3) Select best-scoring site for overlapping sites (unless --allow-overlaps).
    4) Define sites (--mode) and extend (--ext).
    5) Remove duplicates + sites without extractable sequence.

    """
    print("Process --in sites ... ")
    in_sites_bed = args.in_sites
    if genomic_sites and not args.no_gene_filter:
        print("Filter --in sites by gene overlap ... ")
        benchlib.output_gene_regions_to_bed(gid2gio_dic, gene_regions_bed)
        benchlib.bed_intersect_files(args.in_sites, gene_regions_bed, tmp1_bed,
                                     params="-s -u")
        c_gene_ol = benchlib.count_lines_in_file(tmp1_bed)
        print("# --in sites overlapping with genes:", c_gene_ol)
        assert c_gene_ol, "no --in sites overlap with --gtf genes (same strand). Please provide compatible files (or set --no-gene-filter)"
        in_sites_bed = tmp1_bed

    stats_dic = benchlib.bed_define_sites(in_sites_bed, tmp2_bed,
                                          mode=2,
                                          max_len=args.max_len,
                                          sc_col=args.in_score_col,
                                          sc_thr=args.in_sc_thr,
                                          sc_thr_rev=args.in_sc_thr_rev_filter,
                                          keep_ids=args.keep_ids,
                                          id_prefix=args.pos_id_prefix,
                                          chr_len_dic=ref_len_dic)
    print("# --in sites read in:                 ", stats_dic["c_in"])
    print("# sites with unknown chromosome IDs:  ", stats_dic["c_chr_filter"])
    print("# sites with invalid coordinates:     ", stats_dic["c_invalid"])
    print("# sites removed by length (--max-len):", stats_dic["c_len_filter"])
    print("# sites removed by score (--in-sc-thr):", stats_dic["c_sc_filter"])
    assert stats_dic["c_out"], "no --in sites remaining after filtering"

    if not args.allow_overlaps:
        print("Select best-scoring sites in case of overlaps ... ")
        c_sel = benchlib.bed_select_top_scoring_overlaps(tmp2_bed, tmp3_bed,
                                                         rev_filter=args.in_sc_thr_rev_filter)
        print("# sites after overlap selection:      ", c_sel)
    else:
        shutil.copy(tmp2_bed, tmp3_bed)

    benchlib.bed_define_sites(tmp3_bed, tmp4_bed,
                              mode=args.site_mode,
                              ext_up=ext_up,
                              ext_down=ext_down,
                              keep_ids=True,
                              chr_len_dic=ref_len_dic)
    c_dupl = bed_remove_duplicate_regions(tmp4_bed, tmp2_bed)
    if c_dupl:
        print("# duplicated sites removed (after --mode / --ext):", c_dupl)

    print("Extract input site sequences ... ")
    pos_seqs_dic = extract_bed_seqs(tmp2_bed, seqs_fa, tmp_folder, "in_sites")
    bed_keep_ids(tmp2_bed, pos_bed, pos_seqs_dic)
    c_pos = len(pos_seqs_dic)
    assert c_pos, "no input site sequences extracted. Please provide compatible --in, --genome, and --gtf files"
    print("# final input sites:", c_pos)
    pos_ids_list = list(bed_get_location_ids(pos_bed).values())
    benchlib.fasta_output_dic({rid: pos_seqs_dic[rid] for rid in pos_ids_list}, pos_fa,
                              split=True)

    """
    Background regions.

    """
    # Number of times input set is used for sampling.
    bg_min_size = args.bg_min_size
    if args.bg_same_genes and bg_min_size > 10 * c_pos:
        bg_min_size = 10 * c_pos
        print("--bg-same-genes set: cap background size at 10x # input sites (%i instead of --bg-min-size %i) ... " %(bg_min_size, args.bg_min_size))
    if args.bg_mode == 5 and bg_min_size > 2 * c_pos:
        # Two flanks per site is the whole pool; asking for more cannot be met
        # from flanks, and quietly topping it up from another mode would make
        # the rung no longer a flank rung.
        bg_min_size = 2 * c_pos
        print("--bg-mode 5: cap background size at 2x # input sites (%i instead of --bg-min-size %i), two flanks per site being the entire pool ... " %(bg_min_size, args.bg_min_size))
    size_factor = max(args.bg_factor, ceil(bg_min_size / c_pos))
    if args.bg_mode == 3:
        size_factor = args.bg_factor
    n_total = size_factor * c_pos
    print("# background regions to generate: %i (%i x # input sites)" %(n_total, size_factor))

    # Split into sampled (genomic / transcript) and shuffled background regions.
    if args.bg_mode == 3:
        n_shuff = n_total
    elif args.bg_mode == 4:
        n_shuff = min(max(int(round(args.bg_mix_frac * n_total)), 0), n_total)
    else:
        n_shuff = 0
    n_sampled = n_total - n_shuff
    sampled_factor = ceil(n_sampled / c_pos) if n_sampled else 0
    if args.bg_mode == 4:
        print("--bg-mode 4 mixture (--bg-mix-frac %s): %i sampled + %i shuffled background regions ... " %(str(args.bg_mix_frac), n_sampled, n_shuff))

    neg_seqs_dic = {}  # Sampled (annotation-matched / random) background regions.
    shuff_seqs_dic = {}  # Shuffled background regions.
    sampling_summary = None
    excl_info = {}

    if n_sampled:

        # Excluded regions: (unprocessed) --in regions, final input sites, mask BEDs, blacklist.
        print("Collect regions to exclude from background sampling ... ")
        excl_beds = [args.in_sites, pos_bed]
        if args.bg_mask_bed:
            excl_beds += args.bg_mask_bed
        if args.bg_mask_blacklist:
            excl_beds.append(blacklist_bed)
        excl_info = benchlib.bed_prepare_mask_regions(excl_beds, ref_len_dic, bg_excl_bed)
        print("# excluded regions:", excl_info["c_out"])

        benchlib.merge_files([pos_bed] * sampled_factor, bg_shuffle_in_bed)

        if args.bg_mode == 1:
            print("Sample annotation-matched background regions ... ")
            tid2regl_dic = {}
            if not genomic_sites:
                tid2regl_dic = benchlib.get_mrna_region_lengths(tid2tio_dic)
            sampling_res = benchlib.sample_matched_annotation_random_regions(
                    tid2tio_dic, ref_len_dic, tmp_folder,
                    genomic_sites=genomic_sites,
                    use_ncrna_class_map=True,
                    tid2regl_dic=tid2regl_dic,
                    neg_seqs_bed_path=neg1_bed,
                    in_sites_bed_path=bg_shuffle_in_bed,
                    bg_excl_bed_path=bg_excl_bed,
                    random_seed=args.random_seed,
                    same_genes=args.bg_same_genes,
                    no_sampled_overlap=not args.allow_sampled_overlap)
            sampling_summary = sampling_res["summary"]
            shutil.copy(os.path.join(tmp_folder, "sampling_report.json"), sampling_report_json)

        elif args.bg_mode == 5:
            print("Sample flanking background regions (--bg-flank-dist %i) ... " %(args.bg_flank_dist))
            flank_stats = benchlib.bed_generate_flanking_negatives(
                    pos_bed, neg1_bed, ref_len_dic,
                    flank_dist=args.bg_flank_dist,
                    excl_bed=bg_excl_bed,
                    max_regions=n_sampled,
                    seed=args.random_seed,
                    tmp_folder=tmp_folder)
            print("# flank candidates:", flank_stats["c_candidates"])
            print("# flanks dropped (off sequence end):", flank_stats["c_dropped_out_of_bounds"])
            print("# flanks dropped (overlapping excluded regions):", flank_stats["c_excluded_by_mask"])
            if flank_stats["shortfall"]:
                print("WARNING: %i fewer flanking background regions than requested (%i); the pool is at most 2 per input site, and overlapping flanks were excluded" %(flank_stats["shortfall"], n_sampled))
            sampling_summary = flank_stats

        else:
            print("Sample random background regions ... ")
            incl_bed = args.bg_user_incl_bed
            if not incl_bed:
                incl_bed = bg_incl_bed
                with open(bg_incl_bed, "w") as out:
                    if genomic_sites:
                        for tid, tio in tid2tio_dic.items():
                            out.write("%s\t%i\t%i\t%s\t0\t%s\n" %(tio.chr_id, tio.tr_s - 1, tio.tr_e, tid, tio.tr_pol))
                    else:
                        for tid, tr_len in tr_len_dic.items():
                            out.write("%s\t0\t%i\t%s\t0\t+\n" %(tid, tr_len, tid))
            check = benchlib.bed_generate_random_negatives(bg_shuffle_in_bed, chr_len_file, neg1_bed,
                                                           incl_bed=incl_bed,
                                                           excl_bed=bg_excl_bed,
                                                           seed=args.random_seed)
            if not check:
                print("WARNING: less than requested # of background regions sampled (sampling space too small?)")

        c_sampled = benchlib.count_lines_in_file(neg1_bed)
        assert c_sampled, "no background regions sampled. Please contact developers"
        print("# sampled background regions:", c_sampled)

        # Unique IDs (bg-mode 2 regions have no unique IDs), remove duplicates.
        c_dupl = 0
        seen = set()
        with open(neg1_bed) as f, open(neg2_bed, "w") as out:
            for line in f:
                cols = line.rstrip("\n").split("\t")
                key = (cols[0], cols[1], cols[2], cols[5])
                if key in seen:
                    c_dupl += 1
                    continue
                seen.add(key)
                out.write("%s\t%s\t%s\tbg_%i\t0\t%s\n" %(cols[0], cols[1], cols[2], len(seen), cols[5]))
                if len(seen) >= n_sampled:
                    break
        if c_dupl:
            print("# duplicated background regions removed:", c_dupl)

        print("Extract background region sequences ... ")
        neg_seqs_dic = extract_bed_seqs(neg2_bed, seqs_fa, tmp_folder, "background")

    if n_shuff:

        print("Shuffle input site sequences (k = %i, %i regions) ... " %(args.bg_shuff_k, n_shuff))
        copies_fa = os.path.join(tmp_folder, "shuffle_in.tmp.fa")
        shuffled_fa = os.path.join(tmp_folder, "shuffled.tmp.fa")
        # Shuffled region IDs continue after sampled region IDs (bg_1, bg_2, ...).
        copies_dic = {}
        i = 0
        while len(copies_dic) < n_shuff:
            rid = pos_ids_list[i % c_pos]
            copies_dic["bg_%i" %(n_sampled + len(copies_dic) + 1)] = pos_seqs_dic[rid]
            i += 1
        benchlib.fasta_output_dic(copies_dic, copies_fa, split=True)
        benchlib.run_k_nt_shuffling(copies_fa, shuffled_fa,
                                    kmer_size=args.bg_shuff_k,
                                    tag="",
                                    seed=args.random_seed)
        shuff_seqs_dic = benchlib.read_fasta_into_dic_fast(shuffled_fa,
                                                           convert_seq_mode=2,
                                                           id_check=True)

    """
    Filter background regions.

    """
    c_n, c_comp = filter_bg_seqs_dic(neg_seqs_dic, comp_thr=args.bg_comp_thr)
    c_n_sh, c_comp_sh = filter_bg_seqs_dic(shuff_seqs_dic, comp_thr=args.bg_comp_thr)
    c_n += c_n_sh
    c_comp += c_comp_sh
    print("# background regions removed (N-containing or no sequence):", c_n)
    if args.bg_comp_thr is not None:
        print("# background regions removed (complexity < --bg-comp-thr %s): %i" %(str(args.bg_comp_thr), c_comp))
    assert neg_seqs_dic or shuff_seqs_dic, "no background regions remaining after sequence filtering"

    c_bam_filter = None
    if n_sampled and neg_seqs_dic:

        bed_keep_ids(neg2_bed, neg3_bed, neg_seqs_dic)

        if args.list_ctrl_bam:
            print("Prepare --ctrl-bam reads ... ")
            ctrl_bam = benchlib.bam_merge_filter_files(args.list_ctrl_bam, in_ctrl_bam,
                                                       pp_mode=args.bam_pp_mode,
                                                       tmp_out_folder=tmp_folder)
            print("Count --ctrl-bam reads overlapping background regions ... ")
            c_no_bam_chr = benchlib.bed_get_bam_read_counts(neg3_bed, ctrl_bam, bam_counts_bed,
                                                            chr_len_dic=chr_len_dic,
                                                            count_mode=args.bam_count_mode)
            if c_no_bam_chr:
                print("WARNING: %i background regions on chromosomes not present in --ctrl-bam header (read count 0)" %(c_no_bam_chr))
            c_bam_ok = benchlib.bed_filter_by_min_column_value(bam_counts_bed, neg2_bed, args.min_bam_cov)
            c_bam_filter = len(neg_seqs_dic) - c_bam_ok
            print("# background regions with read count >= --min-bam-cov %s: %i (removed: %i)" %(str(args.min_bam_cov), c_bam_ok, c_bam_filter))
            assert c_bam_ok, "no background regions remaining after --ctrl-bam read coverage filtering"
            bam_ids_dic = bed_get_location_ids(neg2_bed)
            neg_seqs_dic = {rid: neg_seqs_dic[rid] for rid in bam_ids_dic.values()}
            # Restore original order.
            bed_keep_ids(neg3_bed, neg2_bed, neg_seqs_dic)
        else:
            shutil.copy(neg3_bed, neg2_bed)

    # Match GC content distribution of sampled background to input sites.
    gc_match_stats_dic = None
    if args.bg_gc_match and neg_seqs_dic:
        if args.bg_match_mode == 1:
            print("Match background GC content distribution to input sites (bin width %s%%) ... " %(str(args.bg_gc_bin_width)))
        else:
            print("Match background mononucleotide composition to input sites (%i propensity score bins) ... " %(args.bg_match_bins))
        pos_sel_seqs_dic = {rid: pos_seqs_dic[rid] for rid in pos_ids_list}
        sel_ids, gc_match_stats_dic = benchlib.select_comp_matched_seq_ids(pos_sel_seqs_dic, neg_seqs_dic,
                                                                           match_mode=args.bg_match_mode,
                                                                           bin_width=args.bg_gc_bin_width,
                                                                           c_bins=args.bg_match_bins,
                                                                           random_seed=args.random_seed)
        neg_seqs_dic = {seq_id: neg_seqs_dic[seq_id] for seq_id in sel_ids}
        print("# background regions after composition matching: %i (removed: %i)" %(gc_match_stats_dic["c_selected"], gc_match_stats_dic["c_in"] - gc_match_stats_dic["c_selected"]))
        print("Mean GC content (input / background before / background after): %s / %s / %s" %(str(gc_match_stats_dic["mean_gc_pos"]), str(gc_match_stats_dic["mean_gc_before"]), str(gc_match_stats_dic["mean_gc_after"])))
        if gc_match_stats_dic["c_pos_unmatchable"]:
            print("WARNING: %i input sites are in composition bins without any background regions (bins not matched). Consider wider bins (--bg-gc-bin-width, --bg-match-bins), --bg-min-size or --bg-factor" %(gc_match_stats_dic["c_pos_unmatchable"]))
        if gc_match_stats_dic["c_selected"] < 0.5 * gc_match_stats_dic["c_in"]:
            print("WARNING: composition matching removed more than half of the background regions. Consider increasing --bg-min-size or --bg-factor, or wider bins (--bg-gc-bin-width, --bg-match-bins)")

        # Restore the requested mixture fraction (matching only shrinks the
        # sampled part, shuffled regions are composition-matched by construction).
        if args.bg_mode == 4 and shuff_seqs_dic and neg_seqs_dic and args.bg_mix_frac < 1.0:
            c_shuff_target = int(round(args.bg_mix_frac / (1 - args.bg_mix_frac) * len(neg_seqs_dic)))
            if c_shuff_target < len(shuff_seqs_dic):
                shuff_seqs_dic = subsample_seqs_dic(shuff_seqs_dic, c_shuff_target,
                                                    random.Random(args.random_seed))
                print("Reduced shuffled background regions to %i to keep --bg-mix-frac %s ... " %(len(shuff_seqs_dic), str(args.bg_mix_frac)))

    # Random subset (--bg-out-n).
    c_avail = len(neg_seqs_dic) + len(shuff_seqs_dic)
    if args.bg_out_n is not None:
        if args.bg_out_n < c_avail:
            rng = random.Random(args.random_seed)
            if neg_seqs_dic and shuff_seqs_dic:
                # Keep requested mixture fraction (--bg-mix-frac).
                n_out_sh = min(int(round(args.bg_mix_frac * args.bg_out_n)), len(shuff_seqs_dic))
                n_out_gen = min(args.bg_out_n - n_out_sh, len(neg_seqs_dic))
                n_out_sh = min(args.bg_out_n - n_out_gen, len(shuff_seqs_dic))
                neg_seqs_dic = subsample_seqs_dic(neg_seqs_dic, n_out_gen, rng)
                shuff_seqs_dic = subsample_seqs_dic(shuff_seqs_dic, n_out_sh, rng)
            elif neg_seqs_dic:
                neg_seqs_dic = subsample_seqs_dic(neg_seqs_dic, args.bg_out_n, rng)
            else:
                shuff_seqs_dic = subsample_seqs_dic(shuff_seqs_dic, args.bg_out_n, rng)
            print("Randomly selected %i background regions (--bg-out-n) ... " %(args.bg_out_n))
        else:
            print("WARNING: # remaining background regions (%i) <= --bg-out-n %i, output all" %(c_avail, args.bg_out_n))

    # Final output (new IDs with --neg-id-prefix).
    old2new_dic = {}
    if neg_seqs_dic:
        old2new_dic = bed_keep_ids(neg2_bed, neg_bed, neg_seqs_dic, new_id_prefix=args.neg_id_prefix)
    c_new_id = len(old2new_dic)
    for rid in sorted(shuff_seqs_dic, key=lambda x: int(x.split("_")[-1])):
        c_new_id += 1
        old2new_dic[rid] = "%s_%i" %(args.neg_id_prefix, c_new_id)

    all_neg_seqs_dic = dict(neg_seqs_dic)
    all_neg_seqs_dic.update(shuff_seqs_dic)
    out_neg_seqs_dic = {old2new_dic[rid]: all_neg_seqs_dic[rid]
                        for rid in sorted(all_neg_seqs_dic, key=lambda x: int(old2new_dic[x].split("_")[-1]))}
    benchlib.fasta_output_dic(out_neg_seqs_dic, neg_fa, split=True)
    c_neg = len(out_neg_seqs_dic)
    c_neg_sampled = len(neg_seqs_dic)
    c_neg_shuff = len(shuff_seqs_dic)
    print("# final background regions:", c_neg)
    if args.bg_mode == 4:
        print("# final background regions (sampled / shuffled): %i / %i (shuffled fraction: %s)" %(c_neg_sampled, c_neg_shuff, str(round(c_neg_shuff / c_neg, 4))))
        with open(neg_sources_tsv, "w") as out:
            out.write("region_id\tsource\n")
            for rid in sorted(all_neg_seqs_dic, key=lambda x: int(old2new_dic[x].split("_")[-1])):
                source = "shuffled" if rid in shuff_seqs_dic else "sampled"
                out.write("%s\t%s\n" %(old2new_dic[rid], source))

    print("Plot region length distributions ... ")
    benchlib.plot_seq_len_distr([len(s) for s in pos_seqs_dic.values()],
                                [len(s) for s in out_neg_seqs_dic.values()],
                                len_plot,
                                label1="Input sites",
                                label2="Background regions")

    """
    Background set quality check.

    """
    qc_info = None
    if not args.no_qc:
        print("Run background set quality check ... ")
        pos_seqs_list = [pos_seqs_dic[rid] for rid in pos_ids_list]
        neg_seqs_list = list(out_neg_seqs_dic.values())
        pos_gc_list = seqs_get_gc_list(pos_seqs_list)
        neg_gc_list = seqs_get_gc_list(neg_seqs_list)
        pos_len_list = [len(seq) for seq in pos_seqs_list]
        neg_len_list = [len(seq) for seq in neg_seqs_list]

        qc_info = {
            "input_sites": {
                "c_regions": len(pos_seqs_list),
                "mean_gc": round(statistics.mean(pos_gc_list), 2),
                "median_gc": round(statistics.median(pos_gc_list), 2),
                "mean_len": round(statistics.mean(pos_len_list), 2),
                "median_len": round(statistics.median(pos_len_list), 2),
            },
            "background_regions": {
                "c_regions": len(neg_seqs_list),
                "mean_gc": round(statistics.mean(neg_gc_list), 2),
                "median_gc": round(statistics.median(neg_gc_list), 2),
                "mean_len": round(statistics.mean(neg_len_list), 2),
                "median_len": round(statistics.median(neg_len_list), 2),
            },
        }

        auc_res = benchlib.calc_composition_auc(pos_seqs_list, neg_seqs_list,
                                       cv=args.qc_cv,
                                       random_seed=args.random_seed)
        if auc_res is None:
            print("WARNING: too few regions for composition AUC calculation (>= 10 per set needed)")
        else:
            qc_info["composition_auc"] = auc_res["auc"]
            qc_info["composition_auc_top_features"] = auc_res["top_features"]
            qc_info["composition_auc_interpretation"] = benchlib.get_auc_interpretation(auc_res["auc"], gc_matched=args.bg_gc_match, match_mode=args.bg_match_mode)

        plot_gc_distr(pos_gc_list, neg_gc_list, gc_plot)

        with open(qc_json, "w") as out:
            json.dump(qc_info, out, indent=2, sort_keys=True)
            out.write("\n")

        print("")
        print("BACKGROUND SET QUALITY CHECK")
        print("============================")
        print("Mean GC content (input sites / background regions): %s / %s" %(str(qc_info["input_sites"]["mean_gc"]), str(qc_info["background_regions"]["mean_gc"])))
        print("Median length  (input sites / background regions): %s / %s" %(str(qc_info["input_sites"]["median_len"]), str(qc_info["background_regions"]["median_len"])))
        if auc_res is not None:
            print("Composition AUC (sequence composition only classifier): %s" %(str(auc_res["auc"])))
            print("Top features (positive == higher in input sites): %s" %(", ".join(["%s: %s" %(name, str(coef)) for name, coef in auc_res["top_features"]])))
            print(benchlib.get_auc_interpretation(auc_res["auc"], gc_matched=args.bg_gc_match, match_mode=args.bg_match_mode))
        print("")

    """
    Settings + summary.

    """
    settings = {
        "script": os.path.basename(__file__),
        "command": sys.argv,
        "arguments": vars(args),
        "summary": {
            "genomic_sites": genomic_sites,
            "c_input_sites": c_pos,
            "size_factor": size_factor,
            "c_background_regions": c_neg,
            "c_background_regions_sampled": c_neg_sampled,
            "c_background_regions_shuffled": c_neg_shuff,
            "gc_matching": gc_match_stats_dic,
            "c_bg_removed_n": c_n,
            "c_bg_removed_complexity": c_comp,
            "c_bg_removed_bam_cov": c_bam_filter,
        },
    }
    if qc_info is not None:
        settings["summary"]["qc"] = qc_info
    if sampling_summary is not None:
        if args.bg_mode == 5:
            settings["summary"]["sampling"] = dict(sampling_summary)
        else:
            settings["summary"]["sampling"] = {key: sampling_summary[key] for key in
                                               ["requested", "sampled", "fallback_sampled", "alt_pool_sampled",
                                                "requested_by_annotation", "sampled_by_annotation"]}
    with open(settings_json, "w") as out:
        json.dump(settings, out, indent=2, sort_keys=True)
        out.write("\n")

    if not args.keep_tmp:
        shutil.rmtree(tmp_folder)

    print("")
    print("OUTPUT FILES")
    print("============")
    print("Settings + summary .json:\n%s" %(settings_json))
    print("Input sites .bed:\n%s" %(pos_bed))
    print("Input sites .fa:\n%s" %(pos_fa))
    if c_neg_sampled:
        print("Background regions .bed:\n%s" %(neg_bed))
    print("Background regions .fa:\n%s" %(neg_fa))
    if args.bg_mode == 4:
        print("Background regions sources .tsv:\n%s" %(neg_sources_tsv))
    if args.list_ctrl_bam:
        print("Background regions --ctrl-bam read counts .bed:\n%s" %(bam_counts_bed))
    if sampling_summary is not None:
        print("Sampling report .json:\n%s" %(sampling_report_json))
    print("Region length distribution plot .png:\n%s" %(len_plot))
    if qc_info is not None:
        print("GC content distribution plot .png:\n%s" %(gc_plot))
        print("Background set quality check .json:\n%s" %(qc_json))
    print("")


################################################################################

if __name__ == '__main__':
    main()
