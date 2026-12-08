#!/usr/bin/env python3

"""
Count k-mer frequencies of main annotation classes and transcript / UTR /
splice site border classes in one run. Output table
(region_kmer_frequencies.tsv) can be used as k-mer background frequencies
in RBPBench (see rbpbench/content/background_kmer_frequencies.*.tsv.gz).

Requirements: rbpbench, bedtools.

Main classes (k = --k-min .. --k-max):
    non-protein-coding transcript biotypes (plus pooled small_ncRNA class,
    see SMALL_NCRNA_CLASSES), mRNA, UTR5, CDS, UTR3, intron length /
    position groups, gene (unless --exclude-gene).
Border classes (k = 2 .. --k-border-max, windows spanning the border):
    UTR5_CDS, CDS_UTR3, EIB_5SS, EIB_3SS, G_T, T_G.
Flanking border classes (k = 1 .. 6, +/- --mb-ext / --eib-ext / --tb-ext nt):
    UTR5_CDS_50, CDS_UTR3_50, EIB_5SS_50, EIB_3SS_50, G_T_50, T_G_50.

--tr-list overrides all selection modes. --gene-list limits all selections.
--exclude-* switches affect main classes only, not border analyses.


Example call (to reproduce frequency files used by RBPBench).
python gtf_extract_all_annot_kmer_freqs.py --gtf /path/to/gencode.v50.annotation.gtf.gz --genome /path/to/hg38.fa --out gencode_v50_all_annot_kmer_freqs_out
python gtf_extract_all_annot_kmer_freqs.py --gtf /path/to/gencode.vM39.annotation.gtf.gz --genome /path/to/mm39.fa --out gencode_vM39_all_annot_kmer_freqs_out
rbpbench search --gtf /path/to/gencode.v50.annotation.gtf.gz --genome /path/to/hg38.fa  --kmer-enr-bg-file gencode_v50_all_annot_kmer_freqs_out/region_kmer_frequencies.tsv
...

NOTES:
1)
In order to work with rbpbench currently --eib-ext and --mb-ext should not be changed (keep 50).
2)
The G_T_50 / T_G_50 flank classes are computed but so far not used in rbpench
(rbpbench maps them to G_T / T_G, the classes for windows spanning the border)
3)
Overlapping isoforms are counted several times in the main classes:
--nc-mode 3 (default) uses all transcripts, so lncRNA exons shared by many isoforms count more than once. 
On the other hand, the border classes count each genomic window only once by default ..



"""

import argparse
import json
import os
import sys
import time
from collections import Counter
from itertools import groupby, product
from rbpbench import benchlib



# Transcript selection modes for different classes: 1: MPT, 2: longest, 3: all transcripts from GTF.
MODES_DIC = {"mb": 3, "eib": 3, "tb": 3, "nc": 3, "intron": 1, "gene": 1, "mrna": 1}

INTRON_POSITION_GROUPS = ("intron_5SS_100", "intron_3SS_100")
MRNA_BORDER_IDS = ("UTR5_CDS", "CDS_UTR3")
EIB_BORDER_IDS = ("EIB_5SS", "EIB_3SS")
TR_BORDER_IDS = ("G_T", "T_G")
# Flank extension expected by RBPBench k-mer class mappings (e.g. EIB_5SS_50).
RBPBENCH_FLANK_EXT = 50
# Flanking border classes are always counted for k = 1 .. 6.
FLANK_K_VALUES = (1, 2, 3, 4, 5, 6)
# Small non-coding RNA classes pooled into class small_ncRNA (if present).
SMALL_NCRNA_CLASSES = (
    "miRNA", "Mt_rRNA", "Mt_tRNA", "ribozyme", "rRNA",
    "scaRNA", "scRNA", "snoRNA", "snRNA", "sRNA", "vault_RNA",
)
VALID_BASES = set("ACGT")
# Show progress bars (disabled by --no-progress or if stderr is not a terminal).
SHOW_PROGRESS = True


################################################################################

class ProgressBar:
    """
    Simple progress bar printed to stderr (no extra dependencies).
    Progress is measured in units (e.g. nucleotides), while items
    (e.g. sequences) are counted separately for display. Redrawn at
    most every 0.2 sec. Nothing is printed if disabled or SHOW_PROGRESS
    is False.

    >>> pb = ProgressBar(100, "test", disable=True)
    >>> pb.update(60, 2)
    >>> pb.done_units, pb.done_items
    (60, 2)
    >>> pb.close()

    """

    def __init__(self, total, desc,
                 total_items=None,
                 item_name="seqs",
                 disable=False,
                 width=30,
                 stream=None):
        self.total = max(total, 0)
        self.desc = desc
        self.total_items = total_items
        self.item_name = item_name
        self.width = width
        self.stream = stream if stream is not None else sys.stderr
        self.enabled = SHOW_PROGRESS and not disable
        self.done_units = 0
        self.done_items = 0
        self.start_time = time.time()
        self.last_draw = 0.0
        if self.enabled:
            sys.stdout.flush()
            self._draw()

    def update(self, units=1, items=1):
        self.done_units += units
        self.done_items += items
        if self.enabled and time.time() - self.last_draw >= 0.2:
            self._draw()

    def _draw(self, end=""):
        self.last_draw = time.time()
        frac = min(1.0, self.done_units / self.total) if self.total else 1.0
        n_filled = int(round(frac * self.width))
        elapsed = int(self.last_draw - self.start_time)
        items_str = "%i" %(self.done_items)
        if self.total_items is not None:
            items_str += "/%i" %(self.total_items)
        self.stream.write("\r%s: |%s%s| %3i%% (%s %s, %i:%02i:%02i)%s" %(
                          self.desc, "#" * n_filled, "-" * (self.width - n_filled),
                          int(frac * 100), items_str, self.item_name,
                          elapsed // 3600, elapsed // 60 % 60, elapsed % 60, end))
        self.stream.flush()

    def close(self):
        if self.enabled:
            self.done_units = self.total
            self._draw(end="\n")
            self.enabled = False


################################################################################

def setup_argument_parser():
    """Setup argparse parser."""
    help_description = """
    Count k-mer frequencies of annotation classes (transcript biotypes, mRNA
    regions, intron groups, genes) and border classes (UTR/CDS, exon-intron,
    transcript borders) from --gtf and --genome. Output table can be used as
    k-mer background frequencies in RBPBench.

    """
    # Define argument parser.
    p = argparse.ArgumentParser(add_help=False,
                                prog="gtf_extract_all_annot_kmer_freqs.py",
                                description=help_description,
                                formatter_class=argparse.MetavarTypeHelpFormatter)

    # Required arguments.
    p.add_argument("-h", "--help",
                   action="help",
                   help="Print help message")
    p.add_argument("--gtf",
                   dest="in_gtf",
                   type=str,
                   metavar='str',
                   required = True,
                   help = "Input GTF file with genomic annotations to extract transcript data from. Note that only genes on standard chromosomes (1,2,..,X,Y,MT) are currently used")
    p.add_argument("--genome",
                   dest="in_genome",
                   type=str,
                   metavar='str',
                   required = True,
                   help = "Genomic sequences file (currently supported formats: FASTA)")
    p.add_argument("--out",
                   dest="out_folder",
                   type=str,
                   metavar='str',
                   required=True,
                   help="Output folder to store k-mer frequencies and extracted data")
    # Optional arguments.
    p.add_argument("--tr-list",
                   dest="tr_list",
                   type=str,
                   metavar='str',
                   nargs='+',
                   default = False,
                   help = "Supply list of transcript IDs, either via --tr-list ENST1 ENST2 or via --tr-list txt_file (one transcript ID per row) to define which transcripts to extract from --gtf (overrides all class selection modes)")
    p.add_argument("--gene-list",
                   dest="gene_list",
                   type=str,
                   metavar='str',
                   nargs='+',
                   default = False,
                   help = "Supply file with gene IDs, either via --gene-list ENSG1 ENSG2 or via --gene-list txt_file (one ID per row) to define which genes to extract from --gtf for all class selection modes")
    p.add_argument("--k-min",
                   dest="k_min",
                   type=int,
                   metavar='int',
                   default=1,
                   help="Minimum k-mer size to extract frequencies for (main classes) (default: 1)")
    p.add_argument("--k-max",
                   dest="k_max",
                   type=int,
                   metavar='int',
                   default=6,
                   help="Maximum k-mer size to extract frequencies for (main classes) (default: 6)")
    p.add_argument("--annot-mode",
                   dest="annot_mode",
                   type=int,
                   default=1,
                   choices=[1, 2],
                   help="What annotation classes to extract k-mer frequencies from. 1: use all annotations (except merging pseudogenes, TR and IG genes). 2: use more generic annotation classes, merging rare classes (WARNING: currently not compatible with rbpbench search!) (default: 1)")
    p.add_argument("--split-all-annot",
                   dest="split_all_annot",
                   default = False,
                   action = "store_true",
                   help = "Split all annotation classes. By default, some annotation classes (pseudogenes, TR and IG genes) are merged into broader categories. Only effective for --annot-mode 1 (default: False)")
    p.add_argument("--ignore-version-numbers",
                   dest="ignore_version_numbers",
                   default = False,
                   action = "store_true",
                   help = "Set to ignore ID version numbers in --gtf file, i.e., read in gene and transcript IDs without version numbers. This has to be set if input IDs have no version number but GTF file has (default: False)")
    p.add_argument("--skip-tec",
                   dest="skip_tec",
                   default = False,
                   action = "store_true",
                   help = "Skip genes with TEC (To be Experimentally Confirmed) gene biotype (default: False)")
    p.add_argument("--ignore-miss-tr",
                   dest="ignore_miss_tr",
                   default = False,
                   action = "store_true",
                   help = "Skip transcript IDs provided via --tr-list that are not in --gtf. By default throws an error (default: False)")
    p.add_argument("--no-progress",
                   dest="no_progress",
                   default=False,
                   action="store_true",
                   help="Do not show progress bars (progress bars are also disabled if stderr is not a terminal, e.g. redirected to file) (default: False)")
    p.add_argument("--chr-id-style",
                   dest="chr_id_style",
                   type=int,
                   default=1,
                   choices=[1, 2, 3],
                   help="Define to which chromosome ID style to convert chromosome IDs to. 1: do not change chromosome IDs. 2: convert to chr1,chr2,...,chrM style. 3: convert to 1,2,...,MT style (default: 1)")
    p.add_argument("--exclude-gene",
                   dest="exclude_gene",
                   default = False,
                   action = "store_true",
                   help = "Skip extraction of gene regions and gene k-mer counting (class gene). NOTE that RBPBench maps positions outside annotated transcripts to class gene, so class gene is needed for a complete RBPBench background table (default: False)")
    p.add_argument("--exclude-intron",
                   dest="exclude_intron",
                   default = False,
                   action = "store_true",
                   help = "Skip main intron classes; border analyses remain enabled (default: False)")
    p.add_argument("--exclude-mrna",
                   dest="exclude_mrna",
                   default = False,
                   action = "store_true",
                   help = "Skip mRNA, CDS, UTR5 and UTR3 output classes; still extract full spliced transcripts with non-protein_coding biotypes, including those with CDS (default: False)")
    p.add_argument("--mb-mode",
                   dest="mb_mode",
                   type=int,
                   default=MODES_DIC["mb"],
                   choices=[1, 2, 3],
                   help="Transcript selection for mRNA border classes (UTR5_CDS, CDS_UTR3). 1: MPT, 2: longest, 3: all. --tr-list overrides (default: %i)" %(MODES_DIC["mb"]))
    p.add_argument("--eib-mode",
                   dest="eib_mode",
                   type=int,
                   default=MODES_DIC["eib"],
                   choices=[1, 2, 3],
                   help="Transcript selection for exon-intron border classes (EIB_5SS, EIB_3SS). 1: MPT, 2: longest, 3: all. --tr-list overrides (default: %i)" %(MODES_DIC["eib"]))
    p.add_argument("--tb-mode",
                   dest="tb_mode",
                   type=int,
                   default=MODES_DIC["tb"],
                   choices=[1, 2, 3],
                   help="Transcript selection for transcript border classes (G_T, T_G). 1: MPT, 2: longest, 3: all. --tr-list overrides (default: %i)" %(MODES_DIC["tb"]))
    p.add_argument("--nc-mode",
                   dest="nc_mode",
                   type=int,
                   default=MODES_DIC["nc"],
                   choices=[1, 2, 3],
                   help="Transcript selection for non-protein_coding transcript biotype classes. 1: MPT, 2: longest, 3: all. --tr-list overrides (default: %i)" %(MODES_DIC["nc"]))
    p.add_argument("--intron-mode",
                   dest="intron_mode",
                   type=int,
                   default=MODES_DIC["intron"],
                   choices=[1, 2, 3],
                   help="Transcript selection for intron classes. 1: MPT, 2: longest, 3: all. --tr-list overrides (default: %i)" %(MODES_DIC["intron"]))
    p.add_argument("--gene-mode",
                   dest="gene_mode",
                   type=int,
                   default=MODES_DIC["gene"],
                   choices=[1, 2, 3],
                   help="Transcript selection defining genes for class gene (not effective with --exclude-gene). 1: MPT, 2: longest, 3: all. --tr-list overrides (default: %i)" %(MODES_DIC["gene"]))
    p.add_argument("--mrna-mode",
                   dest="mrna_mode",
                   type=int,
                   default=MODES_DIC["mrna"],
                   choices=[1, 2, 3],
                   help="Transcript selection for mRNA, UTR5, CDS, UTR3 classes. 1: MPT, 2: longest, 3: all. --tr-list overrides (default: %i)" %(MODES_DIC["mrna"]))
    p.add_argument("--k-border-max",
                   dest="k_border_max",
                   type=int,
                   default=6,
                   choices=[2, 3, 4, 5, 6],
                   help="Maximum k for border classes spanning the border (minimum always 2) (default: 6)")
    p.add_argument("--eib-ext",
                   dest="eib_ext",
                   type=int,
                   metavar='int',
                   default=RBPBENCH_FLANK_EXT,
                   help="Exon-intron border flank extension on each side in nt (k = 1 .. 6). NOTE that RBPBench expects 50 (class labels EIB_5SS_50, EIB_3SS_50) (default: %i)" %(RBPBENCH_FLANK_EXT))
    p.add_argument("--tb-ext",
                   dest="tb_ext",
                   type=int,
                   metavar='int',
                   default=RBPBENCH_FLANK_EXT,
                   help="Transcript border flank extension on each side in nt (k = 1 .. 6) (default: %i)" %(RBPBENCH_FLANK_EXT))
    p.add_argument("--mb-ext",
                   dest="mb_ext",
                   type=int,
                   metavar='int',
                   default=RBPBENCH_FLANK_EXT,
                   help="mRNA region border flank extension on each side in nt (k = 1 .. 6). NOTE that RBPBench expects 50 (class labels UTR5_CDS_50, CDS_UTR3_50) (default: %i)" %(RBPBENCH_FLANK_EXT))
    return p


################################################################################

def assigned_annotation(tr_type, annot_mode,
                        split_all_annot=False):
    """
    Map a transcript biotype to its output annotation class.

    >>> assigned_annotation("IG_V_gene", 1)
    'IG gene'
    >>> assigned_annotation("IG_V_gene", 1, split_all_annot=True)
    'IG_V_gene'
    >>> assigned_annotation("lncRNA", 1)
    'lncRNA'

    """
    if annot_mode == 2:
        return benchlib.valid_kmer_annot_dic.get(tr_type, "other (nc)RNA")
    if split_all_annot:
        return tr_type
    return benchlib.min_merge_kmer_annot_dic.get(tr_type, tr_type)


################################################################################

def intron_group_slices(intron_len):
    """
    Return intron group slices (0-based, end-exclusive, transcript
    orientation) for an intron of length intron_len.

    Length groups (benchlib.INTRON_LENGTH_GROUPS) are selected by the
    inclusive whole-intron length. For introns > 200 nt, length groups
    contain only the interior (excluding both 100 nt ends), and positional
    groups (intron_5SS_100, intron_3SS_100) cover the first and last 100 nt.

    >>> intron_group_slices(150)
    {'intron_1-200': (0, 150)}
    >>> intron_group_slices(500)
    {'intron_201-1000': (100, 400), 'intron_5SS_100': (0, 100), 'intron_3SS_100': (400, 500)}

    """
    groups_dic = {}
    for region_id, min_len, max_len in benchlib.INTRON_LENGTH_GROUPS:
        if intron_len >= min_len and (max_len is None or intron_len <= max_len):
            if intron_len <= 200:
                groups_dic[region_id] = (0, intron_len)
            else:
                groups_dic[region_id] = (100, intron_len - 100)
    if intron_len > 200:
        groups_dic["intron_5SS_100"] = (0, 100)
        groups_dic["intron_3SS_100"] = (intron_len - 100, intron_len)
    return groups_dic


################################################################################

def all_kmers(k, alphabet="ACGT"):
    """
    Yield all possible k-mers for the given alphabet (lexicographic order).

    >>> list(all_kmers(2, alphabet="AC"))
    ['AA', 'AC', 'CA', 'CC']

    """
    for chars in product(alphabet, repeat=k):
        yield "".join(chars)


################################################################################

def clean_sequence(seq):
    """
    Normalize an RNA/DNA sequence to uppercase DNA alphabet.

    >>> clean_sequence("acgu N\\n")
    'ACGTN'

    """
    return (str(seq).upper().replace("U", "T").replace(" ", "")
            .replace("\n", "").replace("\r", ""))


################################################################################

def count_seq_kmers(seq, k):
    """
    Count k-mers (only windows consisting of A, C, G, T) in sequence seq.
    Return Counter (k-mer -> count).

    >>> count_seq_kmers("ACGNAC", 2)
    Counter({'AC': 2, 'CG': 1})
    >>> count_seq_kmers("AC", 3)
    Counter()

    """
    counts = Counter(seq[i:i + k] for i in range(len(seq) - k + 1))
    if not set(seq) <= VALID_BASES:
        for kmer in list(counts):
            if not set(kmer) <= VALID_BASES:
                del counts[kmer]
    return counts


################################################################################

def count_kmers_by_annotation(seqs_dic, tr2annot_dic, k_values,
                              allowed_annot_ids=None,
                              desc=None):
    """
    Count k-mers separately for transcript annotation classes.

    seqs_dic:
        Transcript ID -> sequence mapping.
    tr2annot_dic:
        Transcript ID -> annotation class mapping (e.g. ENST... -> snoRNA).
    k_values:
        k-mer lengths to count (e.g. [1, 2, 3, 4, 5, 6]).
    allowed_annot_ids:
        Optional set of annotation classes to keep. If None, every
        annotation class present in tr2annot_dic is used.
    desc:
        If set, show progress bar with this description.

    Return counts_dic (annotation -> k -> Counter(kmer -> count)),
    totals_dic (annotation -> k -> total valid k-mer positions),
    stats_dic (processing statistics).

    Windows containing N or other non-ACGT symbols are skipped.

    >>> seqs_dic = {"t1": "ACGT", "t2": "AANA", "t3": "CC"}
    >>> tr2annot_dic = {"t1": "lncRNA", "t2": "lncRNA"}
    >>> counts_dic, totals_dic, stats_dic = count_kmers_by_annotation(seqs_dic, tr2annot_dic, [1, 2])
    >>> counts_dic["lncRNA"][2], totals_dic["lncRNA"]
    (Counter({'AC': 1, 'CG': 1, 'GT': 1, 'AA': 1}), {1: 7, 2: 4})
    >>> stats_dic["missing_annotation"]
    1

    """
    k_values = sorted(set(k_values))
    if not k_values or min(k_values) < 1:
        raise ValueError("All k values must be positive integers.")

    if allowed_annot_ids is None:
        annot_ids = set(tr2annot_dic.values())
    else:
        annot_ids = set(allowed_annot_ids)

    counts_dic = {annot_id: {k: Counter() for k in k_values} for annot_id in sorted(annot_ids)}
    totals_dic = {annot_id: {k: 0 for k in k_values} for annot_id in sorted(annot_ids)}

    stats_dic = {
        "processed_sequences": 0,
        "missing_annotation": 0,
        "excluded_annotation": 0,
        "empty_sequences": 0,
    }

    pbar = ProgressBar(sum(len(seq) for seq in seqs_dic.values()), desc,
                       total_items=len(seqs_dic), disable=desc is None)

    for tr_id, raw_seq in seqs_dic.items():
        pbar.update(len(raw_seq))
        annot_id = tr2annot_dic.get(tr_id)
        if annot_id is None:
            stats_dic["missing_annotation"] += 1
            continue
        if annot_id not in annot_ids:
            stats_dic["excluded_annotation"] += 1
            continue
        seq = clean_sequence(raw_seq)
        if not seq:
            stats_dic["empty_sequences"] += 1
            continue
        stats_dic["processed_sequences"] += 1

        for k in k_values:
            seq_counts = count_seq_kmers(seq, k)
            counts_dic[annot_id][k].update(seq_counts)
            totals_dic[annot_id][k] += sum(seq_counts.values())

    pbar.close()
    return counts_dic, totals_dic, stats_dic


################################################################################

def write_grouped_kmer_results(OUT, counts_dic, totals_dic, k_values):
    """
    Write one row for every possible k-mer in every annotation class
    (annotation classes sorted, k-mers in lexicographic order).
    Row format: region_id, k, kmer, count, total_positions.

    """
    k_values = sorted(set(k_values))
    for annot_id in sorted(counts_dic):
        for k in k_values:
            counts = counts_dic[annot_id][k]
            total_pos = totals_dic[annot_id][k]
            for kmer in all_kmers(k):
                OUT.write("%s\t%i\t%s\t%i\t%i\n" %(annot_id, k, kmer, counts.get(kmer, 0), total_pos))


################################################################################

def write_single_region_kmers(OUT, region_id, seqs_dic, k_values):
    """
    Count and write k-mers for a sequence dictionary representing one
    region class (e.g. CDS, UTR3, intron_1-200).

    """
    tr2annot_dic = {seq_id: region_id for seq_id in seqs_dic}
    counts_dic, totals_dic, stats_dic = count_kmers_by_annotation(seqs_dic, tr2annot_dic, k_values,
                                                                  allowed_annot_ids={region_id},
                                                                  desc="Count %s k-mers" %(region_id))
    write_grouped_kmer_results(OUT, counts_dic, totals_dic, k_values)
    return stats_dic


################################################################################

def write_border_kmer_results(OUT, counts_dic, k):
    """
    Write k-mer counts of border classes (class -> Counter) for a single k,
    using total counted k-mers as total_positions. Print totals.

    """
    nested_dic = {label: {k: counts} for label, counts in counts_dic.items()}
    totals_dic = {label: {k: sum(counts.values())} for label, counts in counts_dic.items()}
    write_grouped_kmer_results(OUT, nested_dic, totals_dic, [k])
    for label in counts_dic:
        print("k=%i: %s, %i valid k-mer positions" %(k, label, totals_dic[label][k]))


################################################################################

def read_ids_arg(ids_list, arg_name):
    """
    Read IDs given via command line list or file (first list element is
    file, one ID per row). Return ID -> 1 dictionary.

    >>> read_ids_arg(["ENST1", "ENST2"], "--tr-list")
    {'ENST1': 1, 'ENST2': 1}

    """
    ids_dic = {}
    if os.path.isfile(ids_list[0]):
        ids_dic = benchlib.read_ids_into_dic(ids_list[0], check_dic=False)
        assert ids_dic, "no IDs read in from provided %s file. Please provide a valid IDs file (one ID per row)" %(arg_name)
    else:
        for set_id in ids_list:
            ids_dic[set_id] = 1
        assert ids_dic, "no IDs read in from provided %s. Please provide IDs either via %s ID1 ID2 ... or via %s txt_file (one ID per row)" %(arg_name, arg_name, arg_name)
    return ids_dic


################################################################################

def select_tr_ids(select_mode, gid2gio_dic, tr2gid_dic):
    """
    Select transcript IDs from gene infos.
    select_mode 1: most prominent transcript (MPT) for each gene,
    2: longest transcript for each gene, 3: all transcripts.

    """
    if select_mode == 1:
        print("Select most prominent transcript (MPT) for each gene ... ")
        tr_ids_dic = benchlib.select_mpts_from_gene_infos(gid2gio_dic,
                                basic_tag=False,  # do not be strict (only_tsl=False too).
                                ensembl_canonical_tag=False,
                                prior_basic_tag=True,  # Prioritize basic tag transcript.
                                prior_mane_select=True,  # mane select if set trumps all.
                                prior_lncrna_primary_tag=True,  # for lncRNA genes prioritize gencode primary tagged transcripts.
                                only_tsl=False)
        assert tr_ids_dic, "most prominent transcript selection from gene infos failed. Please contact developers"
        print("# of transcript IDs (most prominent transcripts):", len(tr_ids_dic))
    elif select_mode == 2:
        print("Select longest transcript for each gene ... ")
        tr_ids_dic = benchlib.select_longest_tr_from_gene_infos(gid2gio_dic)
        assert tr_ids_dic, "longest transcript selection from gene infos failed. Please contact developers"
        print("# of transcript IDs (longest transcripts):", len(tr_ids_dic))
    else:
        print("Keep all transcripts (no selection) ... ")
        tr_ids_dic = dict(tr2gid_dic)
        assert tr_ids_dic, "selecting all transcripts from gene infos failed. Please contact developers"
        print("# of transcript IDs (all transcripts):", len(tr_ids_dic))
    return tr_ids_dic


################################################################################

def select_transcripts(args, select_modes):
    """
    Select transcripts for all given selection modes (or --tr-list, which
    overrides all modes, key "explicit"), reading --gtf gene and transcript
    infos only once.

    Return dictionary: selection key (mode or "explicit") ->
    transcript ID -> TranscriptInfo object.

    """
    tr_list_dic = {}
    if args.tr_list:
        print("Using transcript IDs from --tr-list ... ")
        tr_list_dic = read_ids_arg(args.tr_list, "--tr-list")
        print("# of transcript IDs read in from --tr-list:", len(tr_list_dic))

    gene_ids_dic = {}
    if args.gene_list:
        print("Using gene IDs list from --gene-list ... ")
        gene_ids_dic = read_ids_arg(args.gene_list, "--gene-list")
        print("# of gene IDs read in from --gene-list:", len(gene_ids_dic))

    print("Read in gene features from --gtf ... ")
    skip_gene_biotype_dic = {}
    if args.skip_tec:
        skip_gene_biotype_dic = {"TEC": 1}
    tr2gid_dic = {}
    gid2gio_dic = benchlib.gtf_read_in_gene_infos(args.in_gtf,
                                                  tr2gid_dic=tr2gid_dic,
                                                  chr_style=args.chr_id_style-1,
                                                  gene_ids_dic=gene_ids_dic,
                                                  skip_gene_biotype_dic=skip_gene_biotype_dic,
                                                  remove_version_numbers=args.ignore_version_numbers,
                                                  empty_check=False)
    assert gid2gio_dic, "no gene infos read in from --gtf. Please provide a valid/compatible GTF file (e.g. from Ensembl or ENCODE)"
    print("# gene features read in from --gtf:", len(gid2gio_dic))

    # Transcript IDs for each selection key.
    key2tr_ids_dic = {}
    if tr_list_dic:  # --tr-list overrides selection modes.
        c_found = 0
        for tr_id in tr_list_dic:
            if tr_id not in tr2gid_dic:
                if args.ignore_miss_tr:
                    print("Warning: transcript ID \"%s\" from provided --tr-list file does not appear in --gtf file (or if --gene-list supplied not in resulting subset). Skipping this transcript ID ..." %(tr_id))
                else:
                    assert False, "transcript ID \"%s\" from provided --tr-list file does not appear in --gtf file (or if --gene-list supplied not in resulting subset). Please provide compatible settings" %(tr_id)
            else:
                c_found += 1
        assert c_found, "none of the transcript IDs from provided --tr-list file appear in --gtf file (or if --gene-list supplied not in resulting subset). Please provide compatible inputs!"
        print("%% of surviving transcript IDs from --tr-list: %.2f%% (%i out of %i)" %(c_found / len(tr_list_dic) * 100, c_found, len(tr_list_dic)))
        key2tr_ids_dic["explicit"] = tr_list_dic
    else:
        for select_mode in sorted(set(select_modes)):
            key2tr_ids_dic[select_mode] = select_tr_ids(select_mode, gid2gio_dic, tr2gid_dic)

    # Check exon order (True if minus strand exon 1 is most downstream, not most upstream, which is the correct way).
    print("Check minus-strand exon order in --gtf ... ")
    try:
        correct_min_ex_order = benchlib.gtf_check_exon_order(args.in_gtf)
    except AssertionError as exc:
        # Single-exon or plus-only inputs do not establish minus exon order.
        if not str(exc).startswith("no minus strand exon regions found"):
            raise
        correct_min_ex_order = True
    if correct_min_ex_order:
        print("Correct order encountered ... ")
    else:
        print("Reverse order encountered ... ")

    # Read in transcript infos once for all selected transcripts.
    all_tr_ids_dic = {}
    for tr_ids_dic in key2tr_ids_dic.values():
        for tr_id in tr_ids_dic:
            all_tr_ids_dic[tr_id] = 1

    print("Read in transcript infos from --gtf ... ")
    tid2tio_dic = benchlib.gtf_read_in_transcript_infos(args.in_gtf,
                                                        tr_ids_dic=all_tr_ids_dic,
                                                        correct_min_ex_order=correct_min_ex_order,
                                                        chr_style=args.chr_id_style-1,
                                                        remove_version_numbers=args.ignore_version_numbers,
                                                        empty_check=False)
    assert tid2tio_dic, "no transcript infos read in from --gtf. Please provide a valid/compatible GTF file (e.g. from Ensembl or ENCODE) and if --tr-list is provided make sure given IDs are in GTF file"
    print("# transcript features read in from --gtf:", len(tid2tio_dic))

    # Selected transcript infos for each selection key (in --gtf order).
    key2tid2tio_dic = {}
    for key, tr_ids_dic in key2tr_ids_dic.items():
        if not args.ignore_miss_tr:
            for tr_id in tr_ids_dic:
                assert tr_id in tid2tio_dic, "transcript ID %s not in tid2tio_dic" %(tr_id)
        key2tid2tio_dic[key] = {tid: tio for tid, tio in tid2tio_dic.items() if tid in tr_ids_dic}

    return key2tid2tio_dic


################################################################################

def extract_bed_regions_seqs(regions, in_genome, out_bed, out_fa):
    """
    Write genomic regions (chr_id, start0, end1, strand, seq_id) to BED,
    extract sequences (strand-specific) via bedtools getfasta, check
    sequence lengths. Return sequences dictionary (seq_id -> sequence).

    """
    with open(out_bed, "w") as OUTBED:
        for chr_id, start, end, strand, seq_id in regions:
            OUTBED.write("%s\t%i\t%i\t%s\t0\t%s\n" %(chr_id, start, end, seq_id, strand))
    if not regions:
        open(out_fa, "w").close()
        return {}
    benchlib.bed_extract_sequences_from_fasta(out_bed, in_genome, out_fa,
                                              add_param="-name")
    seqs_dic = benchlib.read_fasta_into_dic_fast(out_fa, convert_seq_mode=2,
                                                 id_check=True, name_bed=True)
    for chr_id, start, end, strand, seq_id in regions:
        if len(seqs_dic.get(seq_id, "")) != end - start:
            raise ValueError("Missing or incomplete extracted sequence for %s" %(seq_id))
    return seqs_dic


################################################################################

def extract_regions(regions, in_genome, out_folder, file_stem):
    """
    Extract unique genomic regions (chr_id, start0, end1, strand) in strand
    orientation. Region IDs: file_stem_1, file_stem_2, ...

    """
    regions = sorted(set(regions))
    id_regions = [(chr_id, start, end, strand, "%s_%i" %(file_stem, idx))
                  for idx, (chr_id, start, end, strand) in enumerate(regions, 1)]
    return extract_bed_regions_seqs(id_regions, in_genome,
                                    os.path.join(out_folder, file_stem + ".bed"),
                                    os.path.join(out_folder, file_stem + ".fa"))


################################################################################

def write_fasta(out_fa, seqs_dic):
    """
    Write sequences to FASTA file (60 nt per line).

    """
    with open(out_fa, "w") as OUTFA:
        for seq_id, seq in seqs_dic.items():
            OUTFA.write(">%s\n" %(seq_id))
            for i in range(0, len(seq), 60):
                OUTFA.write(seq[i:i + 60] + "\n")


################################################################################

def filter_border_transcripts(tid2tio_dic, chr_len_dic):
    """
    Check transcripts used for genomic border classes (eib, tb) and skip 
    invalid ones (invalid strand, no exons, chromosome absent from 
    --genome, transcript beyond chromosome limits, overlapping or touching 
    exons, introns at chromosome ends).

    Return filtered dictionary (transcript ID -> TranscriptInfo) and 
    dictionary with skipped transcript IDs (transcript ID -> reason).

    >>> from types import SimpleNamespace
    >>> t1 = SimpleNamespace(chr_id="chr1", tr_pol="+", exon_coords=[[1, 20], [81, 90]])
    >>> t2 = SimpleNamespace(chr_id="chr1", tr_pol="+", exon_coords=[[1, 20], [21, 90]])
    >>> t3 = SimpleNamespace(chr_id="chr2", tr_pol="-", exon_coords=[[1, 20]])
    >>> t4 = SimpleNamespace(chr_id="chr1", tr_pol="-", exon_coords=[[50, 120]])
    >>> valid_dic, skipped_dic = filter_border_transcripts({"t1": t1, "t2": t2, "t3": t3, "t4": t4}, {"chr1": 100})
    >>> list(valid_dic)
    ['t1']
    >>> skipped_dic
    {'t2': 'overlapping or touching exons', 't3': 'chromosome absent from --genome', 't4': 'transcript beyond chromosome limits'}

    """
    valid_dic = {}
    skipped_dic = {}
    for tid, tio in tid2tio_dic.items():
        reason = None
        exons = sorted(tio.exon_coords)
        chr_len = chr_len_dic.get(tio.chr_id)
        if tio.tr_pol not in ("+", "-"):
            reason = "invalid strand"
        elif not exons:
            reason = "no exons"
        elif chr_len is None:
            reason = "chromosome absent from --genome"
        elif exons[0][0] < 1 or exons[-1][1] > chr_len:
            reason = "transcript beyond chromosome limits"
        else:
            for left, right in zip(exons, exons[1:]):
                intron_s, intron_e = left[1], right[0] - 1
                if intron_e <= intron_s:
                    reason = "overlapping or touching exons"
                    break
                if not 0 < intron_s < intron_e < chr_len:
                    reason = "intron at chromosome end"
                    break
        if reason is None:
            valid_dic[tid] = tio
        else:
            skipped_dic[tid] = reason
    return valid_dic, skipped_dic


################################################################################

def eib_border_regions(tid2tio_dic, k):
    """
    Return sorted unique exon-intron border regions
    (chr_id, border, strand, region_id, start0, end1) spanning +/- (k-1) nt
    around each border, clipped to adjacent exon / intron.

    >>> from types import SimpleNamespace
    >>> t = SimpleNamespace(chr_id="chr1", tr_pol="+", exon_coords=[[1, 20], [81, 100]])
    >>> eib_border_regions({"t": t, "dup": t}, 3)
    [('chr1', 20, '+', 'EIB_5SS', 18, 22), ('chr1', 80, '+', 'EIB_3SS', 78, 82)]

    """
    regions = set()
    for tio in tid2tio_dic.values():
        exons = sorted(tio.exon_coords)
        for left, right in zip(exons, exons[1:]):
            intron_s, intron_e = left[1], right[0] - 1
            if intron_e <= intron_s:
                raise ValueError("Overlapping or touching exons cannot define an intron")
            for border, low, high, region_id in (
                (intron_s, left[0] - 1, intron_e, "EIB_5SS" if tio.tr_pol == "+" else "EIB_3SS"),
                (intron_e, intron_s, right[1], "EIB_3SS" if tio.tr_pol == "+" else "EIB_5SS"),
            ):
                start = max(border - (k - 1), low)
                end = min(border + (k - 1), high)
                if end - start >= k:
                    regions.add((tio.chr_id, border, tio.tr_pol, region_id, start, end))
    return sorted(regions)


################################################################################

def tb_border_regions(tid2tio_dic, k, chr_len_dic):
    """
    Return sorted unique transcript border regions
    (chr_id, border, strand, region_id, start0, end1) spanning +/- (k-1) nt
    around transcript start (G_T) and end (T_G), clipped to first / last exon.

    >>> from types import SimpleNamespace
    >>> t = SimpleNamespace(chr_id="chr1", tr_pol="-", exon_coords=[[11, 20], [81, 90]])
    >>> tb_border_regions({"t": t}, 3, {"chr1": 100})
    [('chr1', 10, '-', 'T_G', 8, 12), ('chr1', 90, '-', 'G_T', 88, 92)]

    """
    regions = set()
    for tid, tio in tid2tio_dic.items():
        if tio.tr_pol not in ("+", "-"):
            raise ValueError("Invalid strand for transcript %s" %(tid))
        exons = sorted(tio.exon_coords)
        if not exons:
            raise ValueError("No exons for transcript %s" %(tid))
        chr_len = chr_len_dic.get(tio.chr_id)
        if chr_len is None:
            raise ValueError("Chromosome absent from genome: %s" %(tio.chr_id))
        left, right = exons[0], exons[-1]
        if left[0] < 1 or right[1] > chr_len:
            raise ValueError("Transcript %s extends beyond chromosome limits" %(tid))
        for border, low, high, region_id in (
            (left[0] - 1, 0, left[1], "G_T" if tio.tr_pol == "+" else "T_G"),
            (right[1], right[0] - 1, chr_len, "T_G" if tio.tr_pol == "+" else "G_T"),
        ):
            start = max(border - (k - 1), low)
            end = min(border + (k - 1), high)
            if start < border < end and end - start >= k:
                regions.add((tio.chr_id, border, tio.tr_pol, region_id, start, end))
    return sorted(regions)


################################################################################

def count_border_kmers(regions, seqs_dic, k, region_ids,
                       desc=None):
    """
    Count k-mers of border regions (sorted, as returned by
    eib_border_regions() / tb_border_regions(), sequence IDs
    region_id_idx). Each genomic window is counted once per border and
    strand (windows shared by several transcripts only once).

    >>> regions = [("chr1", 20, "+", "EIB_5SS", 18, 22), ("chr1", 20, "+", "EIB_5SS", 19, 22)]
    >>> seqs_dic = {"EIB_5SS_1": "ACGT", "EIB_5SS_2": "CGT"}
    >>> count_border_kmers(regions, seqs_dic, 3, ("EIB_5SS", "EIB_3SS"))
    {'EIB_5SS': Counter({'ACG': 1, 'CGT': 1}), 'EIB_3SS': Counter()}

    """
    counts_dic = {region_id: Counter() for region_id in region_ids}
    pbar = ProgressBar(len(regions), desc, total_items=len(regions),
                       item_name="regions", disable=desc is None)
    for _, group in groupby(enumerate(regions, 1), key=lambda item: item[1][:4]):
        seen_dic = {}
        for idx, (chr_id, border, strand, region_id, start, end) in group:
            pbar.update()
            seq_id = "%s_%i" %(region_id, idx)
            if seq_id not in seqs_dic:
                raise ValueError("Missing extracted sequence: %s" %(seq_id))
            seq = clean_sequence(seqs_dic[seq_id])
            if len(seq) != end - start:
                raise ValueError("Incorrect extracted sequence length: %s" %(seq_id))
            for offset in range(len(seq) - k + 1):
                window_s = start + offset if strand == "+" else end - offset - k
                if window_s in seen_dic:
                    continue
                seen_dic[window_s] = 1
                kmer = seq[offset:offset + k]
                if set(kmer) <= VALID_BASES:
                    counts_dic[region_id][kmer] += 1
    pbar.close()
    return counts_dic


################################################################################

def extract_and_count_border_kmers(regions, in_genome, out_folder, k, region_ids,
                                   desc=None):
    """
    Extract border region sequences (BED + FASTA border_regions.k{k}) and
    count border-spanning k-mers.

    """
    id_regions = [(chr_id, start, end, strand, "%s_%i" %(region_id, idx))
                  for idx, (chr_id, border, strand, region_id, start, end) in enumerate(regions, 1)]
    seqs_dic = extract_bed_regions_seqs(id_regions, in_genome,
                                        os.path.join(out_folder, "border_regions.k%i.bed" %(k)),
                                        os.path.join(out_folder, "border_regions.k%i.fa" %(k)))
    return count_border_kmers(regions, seqs_dic, k, region_ids, desc=desc)


################################################################################

def eib_flank_regions(tid2tio_dic, chr_len_dic, ext=50):
    """
    Return sorted unique +/- ext genomic regions around exon-intron borders
    (chr_id, border, strand, label, start0, end1), oriented by transcript strand.

    >>> from types import SimpleNamespace
    >>> t = SimpleNamespace(chr_id="chr1", tr_pol="+", exon_coords=[[1, 20], [81, 100]])
    >>> eib_flank_regions({"t": t, "duplicate": t}, {"chr1": 100})
    [('chr1', 20, '+', 'EIB_5SS_50', 0, 70), ('chr1', 80, '+', 'EIB_3SS_50', 30, 100)]
    >>> t.tr_pol = "-"
    >>> [r[3] for r in eib_flank_regions({"t": t}, {"chr1": 100})]
    ['EIB_3SS_50', 'EIB_5SS_50']

    """
    regions = set()
    for tid, tio in tid2tio_dic.items():
        if tio.tr_pol not in ("+", "-"):
            raise ValueError("Invalid strand for transcript %s" %(tid))
        chr_len = chr_len_dic.get(tio.chr_id)
        if chr_len is None:
            raise ValueError("Chromosome absent from genome: %s" %(tio.chr_id))
        exons = sorted(tio.exon_coords)
        for left, right in zip(exons, exons[1:]):
            start, end = left[1], right[0] - 1
            if not 0 < start < end < chr_len:
                raise ValueError("Invalid intron coordinates for transcript %s" %(tid))
            for border, label in (
                (start, "EIB_5SS_%i" %(ext) if tio.tr_pol == "+" else "EIB_3SS_%i" %(ext)),
                (end, "EIB_3SS_%i" %(ext) if tio.tr_pol == "+" else "EIB_5SS_%i" %(ext)),
            ):
                regions.add((tio.chr_id, border, tio.tr_pol, label,
                             max(0, border - ext), min(chr_len, border + ext)))
    return sorted(regions)


################################################################################

def tb_flank_regions(tid2tio_dic, chr_len_dic, ext=50):
    """
    Return sorted unique +/- ext genomic regions around transcript starts
    and ends (chr_id, border, strand, label, start0, end1).

    >>> from types import SimpleNamespace
    >>> t = SimpleNamespace(chr_id="chr1", tr_pol="+", exon_coords=[[11, 20], [81, 90]])
    >>> tb_flank_regions({"t": t, "duplicate": t}, {"chr1": 100})
    [('chr1', 10, '+', 'G_T_50', 0, 60), ('chr1', 90, '+', 'T_G_50', 40, 100)]
    >>> t.tr_pol = "-"
    >>> [r[3] for r in tb_flank_regions({"t": t}, {"chr1": 100})]
    ['T_G_50', 'G_T_50']

    """
    regions = set()
    for tid, tio in tid2tio_dic.items():
        if tio.tr_pol not in ("+", "-"):
            raise ValueError("Invalid strand for transcript %s" %(tid))
        exons = sorted(tio.exon_coords)
        if not exons:
            raise ValueError("No exons for transcript %s" %(tid))
        chr_len = chr_len_dic.get(tio.chr_id)
        if chr_len is None:
            raise ValueError("Chromosome absent from genome: %s" %(tio.chr_id))
        start, end = exons[0][0] - 1, exons[-1][1]
        if not 0 <= start < end <= chr_len:
            raise ValueError("Invalid transcript limits for %s" %(tid))
        for border, label in (
            (start, "G_T_%i" %(ext) if tio.tr_pol == "+" else "T_G_%i" %(ext)),
            (end, "T_G_%i" %(ext) if tio.tr_pol == "+" else "G_T_%i" %(ext)),
        ):
            regions.add((tio.chr_id, border, tio.tr_pol, label,
                         max(0, border - ext), min(chr_len, border + ext)))
    return sorted(regions)


################################################################################

def extract_and_count_flank_kmers(regions, in_genome, out_folder, ext, labels,
                                  desc=None):
    """
    Extract flank region sequences once (BED + FASTA border_regions.flank{ext})
    and count all k-mers in flanks for k = 1 .. 6.
    Return dictionary: k -> label -> Counter.

    """
    counts_dic = {k: {label: Counter() for label in labels} for k in FLANK_K_VALUES}
    id_regions = [(chr_id, start, end, strand, "%s_%i" %(label, idx))
                  for idx, (chr_id, border, strand, label, start, end) in enumerate(regions, 1)]
    seqs_dic = extract_bed_regions_seqs(id_regions, in_genome,
                                        os.path.join(out_folder, "border_regions.flank%i.bed" %(ext)),
                                        os.path.join(out_folder, "border_regions.flank%i.fa" %(ext)))
    pbar = ProgressBar(len(id_regions), desc, total_items=len(id_regions),
                       item_name="regions", disable=desc is None)
    for chr_id, start, end, strand, seq_id in id_regions:
        pbar.update()
        label = seq_id.rsplit("_", 1)[0]
        seq = clean_sequence(seqs_dic[seq_id])
        for k in FLANK_K_VALUES:
            counts_dic[k][label].update(count_seq_kmers(seq, k))
    pbar.close()
    return counts_dic


################################################################################

def genomic_path(tio, start, end):
    """
    Map a transcript slice (0-based start, end-exclusive) to ordered
    genomic positions (1-based).

    >>> from types import SimpleNamespace
    >>> t = SimpleNamespace(tr_pol="+", exon_coords=[[1, 3], [10, 12]])
    >>> genomic_path(t, 2, 5)
    (3, 10, 11)
    >>> t.tr_pol = "-"
    >>> genomic_path(t, 2, 5)
    (10, 3, 2)

    """
    positions = []
    offset = 0
    for left, right in sorted(tio.exon_coords, reverse=tio.tr_pol == "-"):
        exon_len = right - left + 1
        low, high = max(0, start - offset), min(exon_len, end - offset)
        if low < high:
            if tio.tr_pol == "+":
                positions.extend(range(left + low, left + high))
            else:
                positions.extend(range(right - low, right - high, -1))
        offset += exon_len
        if offset >= end:
            break
    if len(positions) != end - start:
        raise ValueError("Transcript slice extends beyond annotated exons")
    return tuple(positions)


################################################################################

def count_mrna_borders(tid2tio_dic, seqs_dic, tid2regl_dic, k,
                       OUTBED=None,
                       OUTFA=None,
                       flank_ext=None,
                       desc=None):
    """
    Count k-mers in windows spanning UTR5/CDS and CDS/UTR3 borders, or
    (flank_ext set) all k-mers in +/- flank_ext windows around borders
    (clipped to spliced transcript, may cross splice junctions and the
    other UTR/CDS border). Missing UTR/CDS borders are skipped. Windows
    with identical genomic paths are counted once per border and class.
    Optionally write border regions (transcript coordinates) to OUTBED /
    sequences to OUTFA.

    Return dictionary: class -> Counter.

    """
    region_ids = MRNA_BORDER_IDS
    if flank_ext is not None:
        region_ids = tuple("%s_%i" %(region_id, flank_ext) for region_id in MRNA_BORDER_IDS)
    counts_dic = {region_id: Counter() for region_id in region_ids}
    seen_dic = {region_id: set() for region_id in region_ids}

    pbar = ProgressBar(len(tid2regl_dic), desc, total_items=len(tid2regl_dic),
                       item_name="transcripts", disable=desc is None)
    for tid, (utr5_len, cds_len, utr3_len) in tid2regl_dic.items():
        pbar.update()
        if tid not in seqs_dic:
            raise ValueError("Missing transcript sequence: %s" %(tid))
        seq = clean_sequence(seqs_dic[tid])
        if min(utr5_len, cds_len, utr3_len) < 0 or len(seq) != utr5_len + cds_len + utr3_len:
            raise ValueError("Inconsistent mRNA region lengths for %s" %(tid))
        tio = tid2tio_dic[tid]
        for region_id, border, low, high in (
            ("UTR5_CDS", utr5_len, 0, utr5_len + cds_len),
            ("CDS_UTR3", utr5_len + cds_len, utr5_len, len(seq)),
        ):
            if not low < border < high:
                continue
            if flank_ext is not None:
                region_id = "%s_%i" %(region_id, flank_ext)
                start, end = max(0, border - flank_ext), min(len(seq), border + flank_ext)
            else:
                start, end = max(low, border - k + 1), min(high, border + k - 1)
            if end - start < k:
                continue
            record_id = "%s;%s" %(tid, region_id)
            if OUTBED is not None:
                OUTBED.write("%s\t%i\t%i\t%s\t0\t+\n" %(tid, start, end, record_id))
            if OUTFA is not None:
                OUTFA.write(">%s\n%s\n" %(record_id, seq[start:end]))
            path = genomic_path(tio, start, end)
            boundary = (path[border - start - 1], path[border - start])
            for offset in range(end - start - k + 1):
                key = (tio.chr_id, tio.tr_pol, boundary, path[offset:offset + k])
                if key in seen_dic[region_id]:
                    continue
                seen_dic[region_id].add(key)
                kmer = seq[start + offset:start + offset + k]
                if set(kmer) <= VALID_BASES:
                    counts_dic[region_id][kmer] += 1
    pbar.close()
    return counts_dic


################################################################################

def mrna_border_flank_counts(tid2tio_dic, seqs_dic, tid2regl_dic, out_folder, ext=50):
    """
    Count mRNA border flank k-mers for k = 1 .. 6 (writing flank BED / FASTA
    once). Return dictionary: k -> class -> Counter.

    """
    counts_dic = {}
    flank_bed = os.path.join(out_folder, "border_regions.flank%i.bed" %(ext))
    flank_fa = os.path.join(out_folder, "border_regions.flank%i.fa" %(ext))
    with open(flank_bed, "w") as OUTBED, open(flank_fa, "w") as OUTFA:
        counts_dic[1] = count_mrna_borders(tid2tio_dic, seqs_dic, tid2regl_dic, 1,
                                           OUTBED=OUTBED, OUTFA=OUTFA, flank_ext=ext,
                                           desc="Count mb flank k-mers (k=1)")
    for k in FLANK_K_VALUES[1:]:
        counts_dic[k] = count_mrna_borders(tid2tio_dic, seqs_dic, tid2regl_dic, k,
                                           flank_ext=ext,
                                           desc="Count mb flank k-mers (k=%i)" %(k))
    return counts_dic


################################################################################

def pool_small_ncrna(counts_dic, totals_dic, k_values):
    """
    Pool available small ncRNA classes (SMALL_NCRNA_CLASSES) into class
    small_ncRNA (original class rows are kept separately).

    >>> pool_small_ncrna({}, {}, [1])
    ({}, {})
    >>> counts_dic = {"miRNA": {1: Counter(A=2)}, "rRNA": {1: Counter(A=3, C=4)}}
    >>> pooled_dic, totals_dic = pool_small_ncrna(counts_dic, {"miRNA": {1: 2}, "rRNA": {1: 7}}, [1])
    >>> pooled_dic["small_ncRNA"][1]["A"], totals_dic["small_ncRNA"][1]
    (5, 9)

    """
    labels = [label for label in SMALL_NCRNA_CLASSES if label in counts_dic]
    if not labels:
        return {}, {}
    pooled_dic, pooled_totals_dic = {}, {}
    for k in k_values:
        pooled_dic[k] = Counter()
        pooled_totals_dic[k] = 0
        for label in labels:
            pooled_dic[k].update(counts_dic[label][k])
            pooled_totals_dic[k] += totals_dic[label][k]
    return {"small_ncRNA": pooled_dic}, {"small_ncRNA": pooled_totals_dic}


################################################################################

if __name__ == '__main__':

    parser = setup_argument_parser()
    args = parser.parse_args()

    if not 1 <= args.k_min <= args.k_max <= 6:
        parser.error("require 1 <= --k-min <= --k-max <= 6")
    for group in ("eib", "tb", "mb"):
        ext = getattr(args, group + "_ext")
        if ext < 1:
            parser.error("--%s-ext must be positive" %(group))
        if ext != RBPBENCH_FLANK_EXT and group in ("eib", "mb"):
            print("WARNING: --%s-ext %i set, but RBPBench expects flank classes with %i nt extension (e.g. EIB_5SS_%i). Output flank classes will not be used by RBPBench" %(group, ext, RBPBENCH_FLANK_EXT, RBPBENCH_FLANK_EXT))
    for in_file in (args.in_gtf, args.in_genome):
        if not os.path.isfile(in_file):
            parser.error("Input file not found: %s" %(in_file))
    assert benchlib.is_tool("bedtools"), "bedtools not in PATH"

    # Progress bars only if requested and stderr is a terminal.
    SHOW_PROGRESS = not args.no_progress and sys.stderr.isatty()

    out_folder = args.out_folder
    if not os.path.exists(out_folder):
        os.makedirs(out_folder)

    # Enabled classes.
    groups = ["nc", "mb", "eib", "tb"]
    if not args.exclude_mrna:
        groups.append("mrna")
    if not args.exclude_intron:
        groups.append("intron")
    if not args.exclude_gene:
        groups.append("gene")

    # Transcript selection for each class.
    select_modes = [getattr(args, group + "_mode") for group in groups]
    key2tid2tio_dic = select_transcripts(args, select_modes)

    group2tid2tio_dic = {}
    for group in groups:
        key = "explicit" if args.tr_list else getattr(args, group + "_mode")
        group2tid2tio_dic[group] = key2tid2tio_dic[key]
        print("%s: %i selected transcripts" %(group, len(group2tid2tio_dic[group])))
        with open(os.path.join(out_folder, "used_transcript_ids.%s.out" %(group)), "w") as OUT:
            for tid in group2tid2tio_dic[group]:
                OUT.write("%s\n" %(tid))

    all_selected_dic = {}
    for tid2tio_dic in group2tid2tio_dic.values():
        all_selected_dic.update(tid2tio_dic)
    with open(os.path.join(out_folder, "used_transcript_ids.out"), "w") as OUT:
        for tid in all_selected_dic:
            OUT.write("%s\n" %(tid))

    # Output settings.
    with open(os.path.join(out_folder, "settings.gtf_extract_all_annot_kmer_freqs.out"), "w") as OUT:
        for arg_name, arg_value in vars(args).items():
            OUT.write("%s\t%s\n" %(arg_name, arg_value))
    with open(os.path.join(out_folder, "settings.gtf_extract_all_annot_kmer_freqs.json"), "w") as OUT:
        json.dump(vars(args), OUT, indent=2, sort_keys=True)
        OUT.write("\n")

    # Transcript sequences (non-protein_coding transcripts + CDS-containing transcripts).
    nc_tid2tio_dic = {tid: tio for tid, tio in group2tid2tio_dic["nc"].items()
                      if tio.tr_biotype != "protein_coding"}
    group2tid2regl_dic = {}
    for group in ("mb", "mrna"):
        if group in group2tid2tio_dic:
            group2tid2regl_dic[group] = benchlib.get_mrna_region_lengths(group2tid2tio_dic[group])

    needed_tid2tio_dic = dict(nc_tid2tio_dic)
    for group, tid2regl_dic in group2tid2regl_dic.items():
        for tid in tid2regl_dic:
            needed_tid2tio_dic[tid] = group2tid2tio_dic[group][tid]

    seqs_dic = {}
    if needed_tid2tio_dic:
        print("Extract transcript sequences ... ")
        seqs_dic = benchlib.get_transcript_sequences_from_gtf(needed_tid2tio_dic, args.in_genome,
                                                              tr_ids_dic={tid: 1 for tid in needed_tid2tio_dic},
                                                              tmp_out_folder=out_folder)
        c_missing = len(set(needed_tid2tio_dic) - set(seqs_dic))
        if c_missing:
            raise ValueError("Failed to extract %i transcript sequences" %(c_missing))
    print("nc: %i non-protein_coding transcripts" %(len(nc_tid2tio_dic)))
    for group, tid2regl_dic in group2tid2regl_dic.items():
        print("%s: %i CDS-containing transcripts" %(group, len(tid2regl_dic)))

    # Rows for extracted_tr_biotype_occurrences.tsv.
    stats_rows = []
    main_k_values = list(range(args.k_min, args.k_max + 1))
    out_table = os.path.join(out_folder, "region_kmer_frequencies.tsv")

    OUT = open(out_table, "w")
    OUT.write("region_id\tk\tkmer\tcount\ttotal_positions\n")

    """
    Non-protein_coding transcript biotype classes.

    """
    nc_seqs_dic = {tid: seqs_dic[tid] for tid in nc_tid2tio_dic}
    nc_tr2annot_dic = {tid: assigned_annotation(tio.tr_biotype, args.annot_mode, args.split_all_annot)
                       for tid, tio in nc_tid2tio_dic.items()}
    write_fasta(os.path.join(out_folder, "transcript_seqs.ncrna.fa"), nc_seqs_dic)
    nc_counts_dic, nc_totals_dic, _ = count_kmers_by_annotation(nc_seqs_dic, nc_tr2annot_dic, main_k_values,
                                                                desc="Count ncRNA transcript k-mers")
    write_grouped_kmer_results(OUT, nc_counts_dic, nc_totals_dic, main_k_values)

    biotype2stats_dic = {}
    for tid, tio in nc_tid2tio_dic.items():
        c_seqs, c_nts = biotype2stats_dic.get(tio.tr_biotype, (0, 0))
        biotype2stats_dic[tio.tr_biotype] = (c_seqs + 1, c_nts + len(seqs_dic[tid]))
    for tr_biotype in sorted(biotype2stats_dic):
        stats_rows.append((tr_biotype, assigned_annotation(tr_biotype, args.annot_mode, args.split_all_annot),
                           biotype2stats_dic[tr_biotype][0], biotype2stats_dic[tr_biotype][1]))

    """
    mRNA, UTR5, CDS, UTR3 classes.

    """
    if "mrna" in group2tid2tio_dic:
        mrna_seqs_dic = {tid: seqs_dic[tid] for tid in group2tid2regl_dic["mrna"]}
        write_single_region_kmers(OUT, "mRNA", mrna_seqs_dic, main_k_values)
        stats_rows.append(("mRNA", "mRNA", len(mrna_seqs_dic), sum(len(seq) for seq in mrna_seqs_dic.values())))
        write_fasta(os.path.join(out_folder, "transcript_seqs.mrna.fa"), mrna_seqs_dic)

        part2seqs_dic = {"UTR5": {}, "CDS": {}, "UTR3": {}}
        with open(os.path.join(out_folder, "mrna_regions.bed"), "w") as OUTBED:
            for tid, region_lens in group2tid2regl_dic["mrna"].items():
                if sum(region_lens) != len(mrna_seqs_dic[tid]):
                    raise ValueError("Inconsistent mRNA region lengths: %s" %(tid))
                start = 0
                for label, region_len in zip(part2seqs_dic, region_lens):
                    if region_len:
                        part2seqs_dic[label][tid] = mrna_seqs_dic[tid][start:start + region_len]
                        OUTBED.write("%s\t%i\t%i\t%s\t0\t+\n" %(tid, start, start + region_len, label))
                    start += region_len
        for label, part_seqs_dic in part2seqs_dic.items():
            write_single_region_kmers(OUT, label, part_seqs_dic, main_k_values)
            stats_rows.append((label, label, len(part_seqs_dic), sum(len(seq) for seq in part_seqs_dic.values())))
            write_fasta(os.path.join(out_folder, "transcript_seqs.%s.fa" %(label.lower())), part_seqs_dic)

    """
    Intron length and position classes (unique intron regions).

    """
    if "intron" in group2tid2tio_dic:
        intron_regions = [(tio.chr_id, intron_s - 1, intron_e, tio.tr_pol)
                          for tio in group2tid2tio_dic["intron"].values()
                          for intron_s, intron_e in tio.intron_coords]
        print("Extract intron sequences ... ")
        intron_seqs_dic = extract_regions(intron_regions, args.in_genome, out_folder, "transcript_seqs.intron")
        intron_labels = [group[0] for group in benchlib.INTRON_LENGTH_GROUPS] + list(INTRON_POSITION_GROUPS)
        for label in intron_labels:
            label_seqs_dic = {}
            for seq_id, seq in intron_seqs_dic.items():
                bounds = intron_group_slices(len(seq)).get(label)
                if bounds is not None:
                    label_seqs_dic[seq_id] = seq[bounds[0]:bounds[1]]
            write_single_region_kmers(OUT, label, label_seqs_dic, main_k_values)
            stats_rows.append((label, label, len(label_seqs_dic), sum(len(seq) for seq in label_seqs_dic.values())))

    """
    Gene class (unique gene regions).

    """
    if "gene" in group2tid2tio_dic:
        gene_ids_dic = {tio.gene_id: 1 for tio in group2tid2tio_dic["gene"].values()}
        gid2gio_dic = benchlib.gtf_read_in_gene_infos(args.in_gtf,
                                                      gene_ids_dic=gene_ids_dic,
                                                      chr_style=args.chr_id_style-1,
                                                      remove_version_numbers=args.ignore_version_numbers)
        gene_regions = [(gio.chr_id, gio.gene_s - 1, gio.gene_e, gio.gene_pol) for gio in gid2gio_dic.values()]
        print("Extract gene sequences ... ")
        gene_seqs_dic = extract_regions(gene_regions, args.in_genome, out_folder, "gene_regions")
        write_single_region_kmers(OUT, "gene", gene_seqs_dic, main_k_values)
        stats_rows.append(("gene", "gene", len(gene_seqs_dic), sum(len(seq) for seq in gene_seqs_dic.values())))

    """
    Border classes: mRNA region borders (mb), exon-intron borders (eib),
    transcript borders (tb). First border-spanning windows for
    k = 2 .. --k-border-max, then flank classes for k = 1 .. 6.

    """
    chr_len_dic = benchlib.genome_fasta_get_chr_sizes(args.in_genome)
    group2folder_dic = {"mb": "mrna_borders", "eib": "eib", "tb": "tr_borders"}

    for group in ("mb", "eib", "tb"):
        border_folder = os.path.join(out_folder, group2folder_dic[group])
        if not os.path.exists(border_folder):
            os.makedirs(border_folder)
        tid2tio_dic = group2tid2tio_dic[group]
        ext = getattr(args, group + "_ext")

        # Skip transcripts with invalid genomic coordinates (instead of aborting run).
        if group in ("eib", "tb"):
            tid2tio_dic, skipped_dic = filter_border_transcripts(tid2tio_dic, chr_len_dic)
            if skipped_dic:
                reason2c_dic = Counter(skipped_dic.values())
                print("WARNING: %i of %i %s transcripts skipped (%s). Example IDs: %s" %(
                      len(skipped_dic), len(group2tid2tio_dic[group]), group,
                      ", ".join("%s: %i" %(reason, c) for reason, c in sorted(reason2c_dic.items())),
                      ", ".join(list(skipped_dic)[:5])))
            assert tid2tio_dic, "all %s transcripts skipped due to invalid genomic coordinates. Please check that --gtf and --genome are compatible (e.g. chromosome ID style, see --chr-id-style)" %(group)

        for k in range(2, args.k_border_max + 1):
            if group == "mb":
                with open(os.path.join(border_folder, "border_regions.k%i.bed" %(k)), "w") as OUTBED, \
                     open(os.path.join(border_folder, "border_regions.k%i.fa" %(k)), "w") as OUTFA:
                    counts_dic = count_mrna_borders(tid2tio_dic, seqs_dic, group2tid2regl_dic["mb"], k,
                                                    OUTBED=OUTBED, OUTFA=OUTFA,
                                                    desc="Count mb border k-mers (k=%i)" %(k))
            elif group == "eib":
                regions = eib_border_regions(tid2tio_dic, k)
                counts_dic = extract_and_count_border_kmers(regions, args.in_genome, border_folder, k,
                                                            EIB_BORDER_IDS,
                                                            desc="Count eib border k-mers (k=%i)" %(k))
            else:
                regions = tb_border_regions(tid2tio_dic, k, chr_len_dic)
                counts_dic = extract_and_count_border_kmers(regions, args.in_genome, border_folder, k,
                                                            TR_BORDER_IDS,
                                                            desc="Count tb border k-mers (k=%i)" %(k))
            write_border_kmer_results(OUT, counts_dic, k)

        if group == "mb":
            flank_counts_dic = mrna_border_flank_counts(tid2tio_dic, seqs_dic, group2tid2regl_dic["mb"],
                                                        border_folder, ext=ext)
        elif group == "eib":
            regions = eib_flank_regions(tid2tio_dic, chr_len_dic, ext=ext)
            flank_counts_dic = extract_and_count_flank_kmers(regions, args.in_genome, border_folder, ext,
                                                             ["%s_%i" %(region_id, ext) for region_id in EIB_BORDER_IDS],
                                                             desc="Count eib flank k-mers (k=1-6)")
        else:
            regions = tb_flank_regions(tid2tio_dic, chr_len_dic, ext=ext)
            flank_counts_dic = extract_and_count_flank_kmers(regions, args.in_genome, border_folder, ext,
                                                             ["%s_%i" %(region_id, ext) for region_id in TR_BORDER_IDS],
                                                             desc="Count tb flank k-mers (k=1-6)")
        for k, counts_dic in flank_counts_dic.items():
            write_border_kmer_results(OUT, counts_dic, k)

    """
    Pooled small ncRNA class.

    """
    pooled_counts_dic, pooled_totals_dic = pool_small_ncrna(nc_counts_dic, nc_totals_dic, main_k_values)
    write_grouped_kmer_results(OUT, pooled_counts_dic, pooled_totals_dic, main_k_values)

    OUT.close()

    with open(os.path.join(out_folder, "extracted_tr_biotype_occurrences.tsv"), "w") as OUT:
        OUT.write("tr_type\tassigned_type\tc_type\tc_type_nts\n")
        for row in stats_rows:
            OUT.write("\t".join(str(col) for col in row) + "\n")

    print("Output k-mer frequencies table:\n%s" %(out_table))
    print("Done.")
