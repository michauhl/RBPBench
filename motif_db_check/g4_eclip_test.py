#!/usr/bin/env python3
"""
Test G-quadruplex (G4) patterns on eCLIP peaks.

Question: do eCLIP peaks contain more G4 pattern hits than comparable regions,
and does a G4Hunter score (Bedrat et al. 2016) on the hits add information?

For every peak set, 101 nt windows around the peak centers are compared with
  same_genes  windows of the same genes not overlapping peaks of this set
  other_rbps  peak windows of all other RBPs (same peak caller)
both matched by transcript region (5'UTR, CDS, 3'UTR, other exon, intron) and
by G and C content, as G-rich regions contain more G4 patterns by chance:
expected hits = sum over peak windows of the hit rate among control windows of
the same region type and G + C content bin.
  shuffled    dinucleotide-preserving shuffles of the peak windows

Usage: g4_eclip_test.py GENOME_FA TRANSCRIPT_REGIONS_DIR PEAKS_DIR OUT_TSV
           [--flank 50] [--top N] [--pattern REGEX]

--flank    window = peak center +- flank
--top      only use N highest scoring peak windows of each set
--pattern  test this regex instead of the classic G4 pattern (to check with
           known motifs, e.g. TGTA[ACT]ATA for PUM2, that the test works; only
           "classic" columns are meaningful then)

TRANSCRIPT_REGIONS_DIR contains exon_intron_regions.bed (genomic) and
mrna_regions.bed (transcript coordinates), one transcript per gene.

The window + control functions are also used by regex_eclip_test.py and
build_motif_db_1_2.py (init_genome_regions() sets the module variables below).

"""

import argparse
import collections
import glob
import multiprocessing as mp
import os
import random
import re

import numpy as np


# Settings (set by main() or the importing script).
FLANK = 50                   # window = center +- FLANK (--flank)
TOP_N = None                 # only use TOP_N best peak windows per set (--top)
PATTERN_ONLY = False         # --pattern set: only report pattern hits, no G content prefilter
G_BIN, C_BIN = 3, 6          # G and C content bin size (nt)
MIN_POOL = 20                # min. # control windows with a key to use peak windows with this key
MIN_WIN = 300                # min. # peak windows of a set to be tested
REGION_TYPES = ["5'UTR", "CDS", "3'UTR", "exon", "intron"]
INTRON_IDX = REGION_TYPES.index("intron")
CLASSIC_RE = re.compile(r"G{3,}[ACGT]{1,7}G{3,}[ACGT]{1,7}G{3,}[ACGT]{1,7}G{3,}")
LONG_LOOP_RE = re.compile(r"G{3,}[ACGT]{1,15}G{3,}[ACGT]{1,15}G{3,}[ACGT]{1,15}G{3,}")
TWO_G_RE = re.compile(r"G{2,}[ACGT]{1,7}G{2,}[ACGT]{1,7}G{2,}[ACGT]{1,7}G{2,}")
COMPLEMENT = str.maketrans("ACGTN", "TGCAN")
BIN_SHIFT = 14               # region lookup bin size 2^14 nt

# Genome + regions (set by init_genome_regions(), shared with worker processes).
GENOME_DIC = {}              # chromosome -> sequence
CHR_IDX_DIC = {}             # chromosome -> index (for numeric window arrays)
REGIONS_DIC = {}             # (chromosome, strand) -> sorted [(start, end, region type index, gene index)]
REGION_BINS_DIC = {}         # (chromosome, strand) -> bin -> regions overlapping bin

# Window features (columns of window arrays after the 5 info columns
# chromosome index, plus strand, center, gene index, matching key).
# Features of G4 test: classic hit, G4Hunter score of best classic hit,
# long loop hit, two-G hit, best 25 nt G4Hunter window score.
FEATURE_NAMES = ["classic", "score", "long", "two", "win25"]
N_INFO_COLS = 5


################################################################################

def get_g4hunter_scores(seq):
    """
    Get per-nucleotide G4Hunter scores (Bedrat et al. 2016): G runs score
    +run length (max. 4) per G, C runs the negative, other bases 0.

    >>> get_g4hunter_scores("GGGGGACCAT")
    [4, 4, 4, 4, 4, 0, -2, -2, 0, 0]

    """
    scores = []

    for match in re.finditer(r"G+|C+|[^GC]+", seq):
        run_len = match.end() - match.start()
        score = {"G": 1, "C": -1}.get(match.group()[0], 0) * min(run_len, 4)
        scores += [score] * run_len

    return scores


################################################################################

def get_g4_features(seq):
    """
    Get window features: (classic G4 hit, G4Hunter score of best classic hit,
    long loop hit, two-G hit, best 25 nt G4Hunter window score).
    With PATTERN_ONLY, only the first value is set (CLASSIC_RE hit).

    >>> get_g4_features("GGGAGGGAGGGAGGG" + "A" * 20)
    (1, 2.4, 1, 1, 1.44)
    >>> get_g4_features("A" * 30)
    (0, 0.0, 0, 0, 0.0)

    """
    if PATTERN_ONLY:
        return (int(bool(CLASSIC_RE.search(seq))), 0.0, 0, 0, 0.0)

    # Not enough G for patterns (two-G pattern: 8 G, classic: 12 G).
    g_count = seq.count("G")
    if g_count < 8:
        return (0, 0.0, 0, 0, 0.0)

    cum_scores = np.concatenate([[0], np.cumsum(get_g4hunter_scores(seq))])
    best_win25 = float((cum_scores[25:] - cum_scores[:-25]).max() / 25)
    if g_count < 12:
        return (0, 0.0, 0, int(bool(TWO_G_RE.search(seq))), best_win25)

    best_score = 0.0
    classic_hit = 0
    for match in CLASSIC_RE.finditer(seq):
        classic_hit = 1
        hit_seq = match.group()
        best_score = max(best_score, sum(get_g4hunter_scores(hit_seq)) / len(hit_seq))

    return (classic_hit, best_score, int(bool(LONG_LOOP_RE.search(seq))), int(bool(TWO_G_RE.search(seq))), best_win25)


# Window feature function (regex_eclip_test.py sets its own), + whether to add
# the first feature of a dinucleotide shuffle of each peak window.
WINDOW_FEATURES_FUNC = get_g4_features
ADD_SHUFFLED_FEATURE = True


################################################################################

def dinuc_shuffle(seq, rng):
    """
    Altschul-Erikson dinucleotide-preserving shuffle (same first + last base,
    same dinucleotide counts).

    >>> seq = "AACCGGTTACGTAGGCTTAA"
    >>> shuffled = dinuc_shuffle(seq, random.Random(1))
    >>> shuffled != seq, shuffled[0] == seq[0], shuffled[-1] == seq[-1]
    (True, True, True)
    >>> collections.Counter(zip(seq, seq[1:])) == collections.Counter(zip(shuffled, shuffled[1:]))
    True

    """
    last_base = seq[-1]
    edges_dic = collections.defaultdict(list)
    for base1, base2 in zip(seq, seq[1:]):
        edges_dic[base1].append(base2)

    # Random last edges of all bases except the last one, forming a tree towards the last base.
    while True:
        last_edge_dic = {base: rng.choice(edges_dic[base]) for base in edges_dic if base != last_base}
        is_tree = True
        for base in last_edge_dic:
            node, n_steps = base, 0
            while node != last_base and n_steps < 6:
                node = last_edge_dic.get(node, last_base)
                n_steps += 1
            if node != last_base:
                is_tree = False
                break
        if is_tree:
            break

    # Shuffle remaining edges, last edges stay last.
    for base in edges_dic:
        edges = edges_dic[base]
        if base in last_edge_dic:
            edges.remove(last_edge_dic[base])
        rng.shuffle(edges)
        if base in last_edge_dic:
            edges.append(last_edge_dic[base])

    # Walk.
    used_dic = collections.Counter()
    shuffled = [seq[0]]
    node = seq[0]
    for _ in range(len(seq) - 1):
        next_node = edges_dic[node][used_dic[node]]
        used_dic[node] += 1
        shuffled.append(next_node)
        node = next_node

    return "".join(shuffled)


################################################################################

def read_in_genome(genome_fa):
    """
    Read in chromosome sequences (chr1-22, X, Y, upper case) from FASTA file.

    Returns dictionary:
    chromosome -> sequence

    """
    genome_dic = {}
    chr_id = None
    seq_parts = []

    with open(genome_fa) as f:
        for line in f:
            if line[0] == ">":
                if chr_id:
                    genome_dic[chr_id] = "".join(seq_parts)
                seq_id = line[1:].split()[0]
                chr_id = seq_id if re.fullmatch(r"chr(\d+|X|Y)", seq_id) else None
                seq_parts = []
            elif chr_id:
                seq_parts.append(line.strip().upper())

    if chr_id:
        genome_dic[chr_id] = "".join(seq_parts)

    return genome_dic


################################################################################

def read_in_regions(regions_dir):
    """
    Read in transcript regions (exon_intron_regions.bed + mrna_regions.bed of
    regions_dir), for chromosomes in GENOME_DIC.

    Returns:
    dictionary (chromosome, strand) -> sorted list of (start, end, region type index, gene index),
    number of genes

    """
    # Transcript ID -> region type -> (start, end) in transcript coordinates.
    mrna_regions_dic = collections.defaultdict(dict)
    with open(os.path.join(regions_dir, "mrna_regions.bed")) as f:
        for line in f:
            cols = line.split("\t")
            mrna_regions_dic[cols[0]][cols[3].rsplit(";", 1)[1]] = (int(cols[1]), int(cols[2]))

    exons_dic = collections.defaultdict(list)
    regions_dic = collections.defaultdict(list)
    gene_idx_dic = {}
    with open(os.path.join(regions_dir, "exon_intron_regions.bed")) as f:
        for line in f:
            cols = line.rstrip("\n").split("\t")
            if cols[0] not in GENOME_DIC:
                continue
            region_info, region_type = cols[3].rsplit(",", 1)
            tr_id = region_info.split(";")[0]
            gene_idx = gene_idx_dic.setdefault(region_info, len(gene_idx_dic))
            if region_type == "intron":
                regions_dic[(cols[0], cols[5])].append((int(cols[1]), int(cols[2]), INTRON_IDX, gene_idx))
            else:
                exons_dic[(tr_id, cols[0], cols[5], gene_idx)].append((int(cols[1]), int(cols[2])))

    # Exons -> UTR / CDS parts (genomic), or "exon" for non-coding transcripts.
    for (tr_id, chr_id, strand, gene_idx), exons in exons_dic.items():
        exons.sort(reverse=strand == "-")
        if tr_id not in mrna_regions_dic:
            regions_dic[(chr_id, strand)] += [(s, e, 3, gene_idx) for s, e in exons]
            continue
        tr_offset = 0
        for exon_s, exon_e in exons:
            for region_type, (tr_s, tr_e) in mrna_regions_dic[tr_id].items():
                ol_s, ol_e = max(tr_s, tr_offset), min(tr_e, tr_offset + exon_e - exon_s)
                if ol_s < ol_e:
                    if strand == "+":
                        gen_s, gen_e = exon_s + ol_s - tr_offset, exon_s + ol_e - tr_offset
                    else:
                        gen_s, gen_e = exon_e - (ol_e - tr_offset), exon_e - (ol_s - tr_offset)
                    regions_dic[(chr_id, strand)].append((gen_s, gen_e, REGION_TYPES.index(region_type), gene_idx))
            tr_offset += exon_e - exon_s

    return {k: sorted(v) for k, v in regions_dic.items()}, len(gene_idx_dic)


################################################################################

def init_genome_regions(genome_fa, regions_dir):
    """
    Read in genome + transcript regions into module variables GENOME_DIC,
    CHR_IDX_DIC, REGIONS_DIC, REGION_BINS_DIC.

    """
    global GENOME_DIC, CHR_IDX_DIC, REGIONS_DIC, REGION_BINS_DIC

    GENOME_DIC = read_in_genome(genome_fa)
    CHR_IDX_DIC = {chr_id: i for i, chr_id in enumerate(sorted(GENOME_DIC))}
    REGIONS_DIC, _ = read_in_regions(regions_dir)
    REGION_BINS_DIC = {}
    for chr_strand, regions in REGIONS_DIC.items():
        bins_dic = REGION_BINS_DIC[chr_strand] = collections.defaultdict(list)
        for region in regions:
            for bin_idx in range(region[0] >> BIN_SHIFT, (region[1] >> BIN_SHIFT) + 1):
                bins_dic[bin_idx].append(region)


################################################################################

def get_region_annotation(chr_id, strand, pos):
    """
    Get region at position: (region type index, gene index) of the region with
    highest priority (lowest region type index), None if outside of regions.

    >>> import g4_eclip_test as ec
    >>> ec.REGION_BINS_DIC = {("chr1", "+"): {0: [(0, 100, 4, 7), (50, 60, 1, 7)]}}
    >>> ec.get_region_annotation("chr1", "+", 55), ec.get_region_annotation("chr1", "+", 70)
    ((1, 7), (4, 7))
    >>> ec.get_region_annotation("chr1", "+", 200), ec.get_region_annotation("chr1", "-", 55)
    (None, None)
    >>> ec.REGION_BINS_DIC = {}

    """
    if (chr_id, strand) not in REGION_BINS_DIC:
        return None

    best = None
    for start, end, region_idx, gene_idx in REGION_BINS_DIC[(chr_id, strand)].get(pos >> BIN_SHIFT, ()):
        if start <= pos < end and (best is None or region_idx < best[0]):
            best = (region_idx, gene_idx)

    return best


################################################################################

def get_window_seq(chr_id, strand, pos):
    """
    Get window sequence (center pos +- FLANK, on strand). None if window is
    outside of chromosome or contains N.

    >>> import g4_eclip_test as ec
    >>> ec.GENOME_DIC, ec.FLANK = {"chr1": "AACCGTTNA"}, 2
    >>> ec.get_window_seq("chr1", "+", 3), ec.get_window_seq("chr1", "-", 3)
    ('ACCGT', 'ACGGT')
    >>> ec.get_window_seq("chr1", "+", 1), ec.get_window_seq("chr1", "+", 6)
    (None, None)
    >>> ec.GENOME_DIC, ec.FLANK = {}, 50

    """
    if pos - FLANK < 0:
        return None

    seq = GENOME_DIC[chr_id][pos - FLANK:pos + FLANK + 1]
    if len(seq) < 2 * FLANK + 1 or "N" in seq:
        return None

    return seq if strand == "+" else seq.translate(COMPLEMENT)[::-1]


################################################################################

def get_match_key(region_idx, seq):
    """
    Get matching key: region type index, G content bin, C content bin.

    >>> get_match_key(2, "GGGCCCCCCAT")  # region 2 (3'UTR), 3 G (bin 1), 6 C (bin 1)
    20101

    """
    return region_idx * 10000 + (seq.count("G") // G_BIN) * 100 + seq.count("C") // C_BIN


################################################################################

def sample_control_windows(job):
    """
    Sample control windows of one (chromosome, strand) (job: ((chromosome,
    strand), seed)): one per 40 nt of exonic regions, one per 250 nt of
    introns (1-25 per intron), only where the region is the annotated one.

    Returns array of windows (info columns + features).

    """
    (chr_id, strand), seed = job
    rng = random.Random("%s%s%i" %(chr_id, strand, seed))
    rows = []

    for start, end, region_idx, gene_idx in REGIONS_DIC[(chr_id, strand)]:
        if region_idx < INTRON_IDX:
            n_samples = max(1, (end - start) // 40)
        else:
            n_samples = min(25, max(1, (end - start) // 250))
        for _ in range(n_samples):
            pos = rng.randrange(start, end)
            if get_region_annotation(chr_id, strand, pos) != (region_idx, gene_idx):
                continue
            seq = get_window_seq(chr_id, strand, pos)
            if seq:
                rows.append((CHR_IDX_DIC[chr_id], strand == "+", pos, gene_idx, get_match_key(region_idx, seq)) + WINDOW_FEATURES_FUNC(seq))

    return np.array(rows, dtype=np.float64)


################################################################################

def read_in_peaks(peaks_bed):
    """
    Read in peaks on chromosomes of GENOME_DIC, best (highest column 5 score) first.

    Returns list of (score, chromosome, start, end, strand).

    """
    peaks = []

    with open(peaks_bed) as f:
        for line in f:
            cols = line.rstrip("\n").split("\t")
            if cols[0] in GENOME_DIC:
                peaks.append((float(cols[4]), cols[0], int(cols[1]), int(cols[2]), cols[5]))

    return sorted(peaks, reverse=True)


################################################################################

def get_peak_set_windows(peaks_bed):
    """
    Get windows around peak centers of a peak set (best peaks first; windows
    within +-1 bin of 101 nt of an already used window are skipped, at most
    TOP_N windows).

    Returns:
    array of windows (info columns + features (+ first feature of the shuffled
    window if ADD_SHUFFLED_FEATURE)), list of all peak intervals
    (chromosome index, plus strand, start, end)

    """
    rng = random.Random(os.path.basename(peaks_bed))
    rows, peak_ivs = [], []
    used_bins = set()

    for _, chr_id, start, end, strand in read_in_peaks(peaks_bed):
        peak_ivs.append((CHR_IDX_DIC[chr_id], strand == "+", start, end))
        if TOP_N and len(rows) >= TOP_N:
            continue
        center = (start + end) // 2
        if any((chr_id, strand, (center // 101) + d) in used_bins for d in (-1, 0, 1)):
            continue
        annotation = get_region_annotation(chr_id, strand, center)
        seq = get_window_seq(chr_id, strand, center)
        if annotation is None or seq is None:
            continue
        used_bins.add((chr_id, strand, center // 101))
        row = (CHR_IDX_DIC[chr_id], strand == "+", center, annotation[1], get_match_key(annotation[0], seq)) + WINDOW_FEATURES_FUNC(seq)
        if ADD_SHUFFLED_FEATURE:
            row += (WINDOW_FEATURES_FUNC(dinuc_shuffle(seq, rng))[0],)
        rows.append(row)

    return np.array(rows, dtype=np.float64), peak_ivs


################################################################################

def get_control_windows(peaks_dir, n_procs=10):
    """
    Get control windows (sorted) + windows of all peak sets (*.bed files in peaks_dir).

    Returns:
    control windows array, dictionary peak file -> (windows array, peak intervals)

    """
    peak_files = sorted(glob.glob(os.path.join(peaks_dir, "*.bed")))

    with mp.Pool(n_procs) as pool:
        control_arr = np.concatenate([x for x in pool.imap_unordered(sample_control_windows, [(k, 1) for k in sorted(REGIONS_DIC)]) if len(x)])
        peak_sets_dic = dict(zip(peak_files, pool.map(get_peak_set_windows, peak_files, chunksize=1)))

    control_arr = control_arr[np.lexsort(control_arr[:, :N_INFO_COLS].T)]

    return control_arr, peak_sets_dic


################################################################################

def get_same_genes_controls(control_arr, peak_arr, peak_ivs):
    """
    Get indices of control windows in genes of the peak windows, not
    overlapping (+-150 nt, 64 nt bins) any peak of the set.

    >>> control_arr = np.array([[0, 1, 1000, 5, 0], [0, 1, 5000, 5, 0], [0, 1, 5000, 6, 0]], float)
    >>> peak_arr = np.array([[0, 1, 1010, 5, 0]], float)
    >>> get_same_genes_controls(control_arr, peak_arr, [(0, True, 1000, 1020)]).tolist()
    [1]

    """
    genes = np.unique(peak_arr[:, 3])
    control_idx = np.flatnonzero(np.isin(control_arr[:, 3], genes))

    peak_bins = set()
    for chr_idx, plus_strand, start, end in peak_ivs:
        for bin_idx in range((start - 150) >> 6, ((end + 150) >> 6) + 1):
            peak_bins.add((chr_idx, plus_strand, bin_idx))

    keep = [(int(x[0]), bool(x[1]), int(x[2]) >> 6) not in peak_bins for x in control_arr[control_idx, :3]]

    return control_idx[keep]


################################################################################

def get_obs_exp(fg_keys, fg_y, ctrl_keys, ctrl_y):
    """
    Get observed + expected hits, z-score, # used windows (y arrays: n x m,
    m features).

    fg_keys, fg_y: keys + features of peak windows. ctrl_keys, ctrl_y: keys +
    features of control windows. Expected = sum over peak windows of the
    control hit rate with the same key (keys with < MIN_POOL control windows
    are not used).

    Two peak windows with key 1 (both hits) and one with key 2 (no hit),
    control hit rates 0.25 (key 1) and 1.0 (key 2):

    >>> ctrl_keys = np.array([1.] * 20 + [2.] * 20)
    >>> ctrl_y = np.array([[1.]] * 5 + [[0.]] * 15 + [[1.]] * 20)
    >>> obs, exp, z, n = get_obs_exp(np.array([1., 1., 2.]), np.array([[1.], [1.], [0.]]), ctrl_keys, ctrl_y)
    >>> obs.tolist(), exp.tolist(), round(float(z[0]), 3), n
    ([2.0], [1.5], 0.778, 3)

    """
    keys, key_idx = np.unique(ctrl_keys, return_inverse=True)
    n_per_key = np.bincount(key_idx).astype(float)
    mean_arr = np.stack([np.bincount(key_idx, weights=ctrl_y[:, j]) / n_per_key for j in range(ctrl_y.shape[1])], 1)

    fg_idx = np.searchsorted(keys, fg_keys)
    fg_idx[fg_idx == len(keys)] = 0
    use = (keys[fg_idx] == fg_keys) & (n_per_key[fg_idx] >= MIN_POOL)
    exp_arr = mean_arr[fg_idx[use]]
    obs_arr = fg_y[use]

    # Variance: binomial of peak windows + uncertainty of the control hit rates.
    var = (exp_arr * (1 - exp_arr)).sum(0) + \
        (np.bincount(fg_idx[use], minlength=len(keys))[:, None] ** 2 * mean_arr * (1 - mean_arr) / n_per_key[:, None])[n_per_key >= MIN_POOL].sum(0)
    z_scores = (obs_arr.sum(0) - exp_arr.sum(0)) / np.sqrt(np.maximum(var, 1e-9))

    return obs_arr.sum(0), exp_arr.sum(0), z_scores, int(use.sum())


################################################################################

G4_CATEGORIES = ["classic", "classic_lt1.2", "classic_1.2-1.5", "classic_1.5-1.8", "classic_ge1.8", "long_loop_only",
                 "two_g_only", "win25_1.2-1.5_not_classic", "win25_ge1.5_not_classic", "win25_ge1.5"]


def get_g4_categories(features_arr):
    """
    Get binary categories tested (G4_CATEGORIES), from features (classic,
    score, long, two, win25).

    >>> features_arr = np.array([[1, 1.6, 1, 1, 1.6], [0, 0, 1, 1, 1.3], [0, 0, 0, 1, 0]])
    >>> get_g4_categories(features_arr).astype(int).tolist()
    [[1, 0, 0, 1, 0, 0, 0, 0, 0, 1], [0, 0, 0, 0, 0, 1, 0, 1, 0, 0], [0, 0, 0, 0, 0, 0, 1, 0, 0, 0]]

    """
    classic, score, long_loop, two_g, win25 = features_arr.T
    classic = classic > 0

    return np.stack([classic,
                     classic & (score < 1.2),
                     classic & (score >= 1.2) & (score < 1.5),
                     classic & (score >= 1.5) & (score < 1.8),
                     classic & (score >= 1.8),
                     (long_loop > 0) & ~classic,
                     (two_g > 0) & ~classic & (long_loop == 0),
                     ~classic & (win25 >= 1.2) & (win25 < 1.5),
                     ~classic & (win25 >= 1.5),
                     win25 >= 1.5], 1).astype(float)


################################################################################

def main():
    global FLANK, TOP_N, CLASSIC_RE, PATTERN_ONLY

    parser = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    parser.add_argument("genome_fa", help="Genome FASTA file")
    parser.add_argument("regions_dir", help="Transcript regions folder")
    parser.add_argument("peaks_dir", help="Folder with peak BED files (<RBP>_*.bed)")
    parser.add_argument("out_tsv", help="Output table")
    parser.add_argument("--flank", type=int, default=50, help="Window = peak center +- flank (default: %(default)s)")
    parser.add_argument("--top", type=int, help="Only use N highest scoring peak windows of each set")
    parser.add_argument("--pattern", help="Test this regex instead of the classic G4 pattern")
    args = parser.parse_args()

    FLANK, TOP_N = args.flank, args.top
    if args.pattern:
        CLASSIC_RE, PATTERN_ONLY = re.compile(args.pattern), True
    init_genome_regions(args.genome_fa, args.regions_dir)

    control_arr, peak_sets_dic = get_control_windows(args.peaks_dir)
    print("control windows:", len(control_arr), "classic hits: %.3f%%" %(100 * control_arr[:, 5].mean()), flush=True)

    peak_sets_dic = {f: v for f, v in peak_sets_dic.items() if len(v[0]) >= MIN_WIN}
    feat_cols = slice(N_INFO_COLS, N_INFO_COLS + len(FEATURE_NAMES))
    shuffled_col = N_INFO_COLS + len(FEATURE_NAMES)
    control_y = get_g4_categories(control_arr[:, feat_cols])
    rbp_dic = {f: os.path.basename(f).split("_")[0] for f in peak_sets_dic}
    peak_y_dic = {f: get_g4_categories(v[0][:, feat_cols]) for f, v in peak_sets_dic.items()}

    with open(args.out_tsv, "w") as f_out:
        f_out.write("\t".join(["dataset", "control", "n_windows", "n_matched", "perc_classic", "perc_classic_shuffled"] +
                              ["%s_%s" %(c, x) for c in G4_CATEGORIES for x in ("obs", "exp", "z")]) + "\n")
        for peak_file, (peak_arr, peak_ivs) in peak_sets_dic.items():
            same_genes_idx = get_same_genes_controls(control_arr, peak_arr, peak_ivs)
            other_files = [f for f in peak_sets_dic if rbp_dic[f] != rbp_dic[peak_file]]
            other_keys = np.concatenate([peak_sets_dic[f][0][:, 4] for f in other_files])
            other_y = np.concatenate([peak_y_dic[f] for f in other_files])
            for control, ctrl_keys, ctrl_y in (("same_genes", control_arr[same_genes_idx, 4], control_y[same_genes_idx]),
                                               ("other_rbps", other_keys, other_y)):
                obs, exp, z_scores, n_used = get_obs_exp(peak_arr[:, 4], peak_y_dic[peak_file], ctrl_keys, ctrl_y)
                f_out.write("\t".join([os.path.basename(peak_file)[:-4], control, str(len(peak_arr)), str(n_used),
                                       "%.3f" %(100 * peak_arr[:, 5].mean()), "%.3f" %(100 * peak_arr[:, shuffled_col].mean())] +
                                      ["%.4g" %(v) for t in zip(obs, exp, z_scores) for v in t]) + "\n")


################################################################################

if __name__ == "__main__":
    main()
