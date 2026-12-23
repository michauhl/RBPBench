# motif_db_check

Scripts and tables used to check, build, and test the built-in RBPBench motif databases
(`--motif-db 1`, `--motif-db 2`, files in `rbpbench/content/`).
They are not needed to run RBPBench; they document how the databases were made and allow rebuilding them.

## Overview

```
download_sources.sh ──> SRC_DIR (CISBP-RNA 2.0, oRNAment v2, ATtRACT, HTR-SELEX tables + reads)
        │
        ├─ stem_loop_cm_pick_runs.py ─> stem_loop_cm_runs.tsv (HTR-SELEX runs to download)
        ├─ build_stem_loop_cms.py ────> stem-loop covariance models (version "4")
        │      └─ tested by stem_loop_cm_test.py, stem_loop_cm_cross_check.py, stem_loop_cm_genomic_rate.py
        │
build_motif_db_4.py ──> working version "4" (MEME motifs + info table)
        │
build_motif_db_1_2.py ──> databases 2 (comprehensive) + 1 (compact), incl. regex motifs
        │
create_structure_motif_plots.py ──> rbpbench/content/motif_plots/ (structure motif plots)
create_sequence_motif_plots.py ───> rbpbench/content/motif_plots/ (sequence motif logos)
create_tomtom_sim_files.py ───────> rbpbench/content/*.tomtom_sim.tsv.gz (motif similarities)
```

Tests on ENCODE eCLIP peaks (independent of the build): `g4_eclip_test.py`, `regex_eclip_test.py`.

## Scripts

| Script | What it does |
|---|---|
| `download_sources.sh OUT_DIR` | Downloads the motif sources (CISBP-RNA 2.0 human archive, oRNAment v2, ATtRACT), the HTR-SELEX base-pairing files (Jolma et al. 2020) and the HTR-SELEX reads used for testing. The supplemental tables of Jolma et al. 2020 have to be downloaded by hand (the script prints a note). |
| `build_motif_db_4.py SRC_DIR RBPBENCH_REPO OUT_DIR` | Builds working version "4": starts from the MEME motifs of legacy database 12, removes flagged motifs (`flagged_motifs.tsv`), adds directly measured human motifs from CISBP-RNA 2.0 and oRNAment v2 (new motif IDs), merges identical motifs from several sources (all references kept), adds function annotations (`rbp_functions_added.tsv`) and the stem-loop models (`stem_loop_models.tsv`). Writes `motif_db_4_sources.tsv` (source of every motif) and `motif_db_4_removed.tsv` (removed motifs + reason). |
| `build_motif_db_1_2.py DB4_DIR RBPBENCH_REPO TRANSCRIPTS_FA GENOME_FA TRANSCRIPT_REGIONS_DIR PEAKS_DIR OUT_DIR` | Builds the final databases. Database 2 = version 4 + RNAcompete motifs (legacy database 13) that report different hits than the motifs already included (`motif_db_2_rnacompete.tsv`). Database 1 = at most 2 sequence + 2 structure motifs per RBP, ranked by eCLIP support, number of experiments and expected FIMO sensitivity (`motif_db_1_selection.tsv`). Both databases get the regex motifs defined in the script (`REGEX_MOTIFS`, written to `regex_motifs.<db>.tsv` and appended to `rbp_motif2name_ids.<db>.txt`). |
| `motif_utils.py` | Helper functions shared by the build scripts (MEME reading, consensus strings, information content, trimming, motif similarity, FIMO checks). |
| `build_stem_loop_cms.py SRC_DIR OUT_CM OUT_TSV` | Builds covariance models for the HTR-SELEX stem-loop motifs (Jolma et al. 2020) from the loop matrices and stem pair frequencies of the paper (sampled sequences -> Stockholm alignment -> `cmbuild` + `cmcalibrate`). Only models that passed the read test are built. |
| `stem_loop_cm_pick_runs.py` | Maps every stem-loop motif to its HTR-SELEX sequencing run and writes the download list `stem_loop_cm_runs.tsv`. |
| `stem_loop_cm_test.py` | Tests the stem-loop models on HTR-SELEX reads vs. dinucleotide-shuffled reads, and checks whether they add detections to the sequence motifs of the same RBP. Results: `stem_loop_cm_eval.tsv` (per model), `stem_loop_cm_decision.tsv` (per RBP). |
| `stem_loop_cm_cross_check.py` | Same test for models without own reads (RBMS2, RBMS3), using reads of the paralog RBMS1 (indirect evidence). |
| `stem_loop_cm_genomic_rate.py` | Hits per Mb of genomic sequence for every covariance model (cmsearch with RBPBench default settings), to spot models that would flood the reports. |
| `create_structure_motif_plots.py` | Draws the structure motif plots (consensus structure + nucleotide probabilities) of all covariance models into `rbpbench/content/motif_plots/`. |
| `create_sequence_motif_plots.py [--db N ...] [--overwrite] [--check]` | Draws the sequence logos (`<RBP>.<motif ID>.png`) of all sequence motifs of databases 1, 2, 11, 12, 13 into `rbpbench/content/motif_plots/` (existing plots are kept unless `--overwrite`). `--check` only reports missing and unused plots, and motif IDs with different matrices in different databases. |
| `create_tomtom_sim_files.py [--db N ...] [--out-dir DIR] [--check]` | Recomputes the TOMTOM motif similarity files (`<database>.tomtom_sim.tsv.gz`, used for motif similarity heatmaps / clustering) of databases 1, 2, 11, 12, 13, with the same TOMTOM settings as `rbpbench` (all vs. all, `-thresh 1.0 -min-overlap 1 -norc -dist ed`). `--check` compares new and bundled similarities (unordered motif pairs). |
| `g4_eclip_test.py GENOME_FA TRANSCRIPT_REGIONS_DIR PEAKS_DIR OUT_TSV` | Tests whether eCLIP peak windows contain more G-quadruplex pattern hits (and higher G4Hunter scores) than matched control windows. With `--pattern REGEX`, any single regex can be tested. |
| `regex_eclip_test.py GENOME_FA TRANSCRIPT_REGIONS_DIR PEAKS_DIR PATTERNS_TSV OUT_TSV` | Same test for several regexes at once (patterns from `regex_candidates.tsv`), used to decide which regex motifs go into the databases. |
| `summarize_regex_eclip_test.py PATTERNS_TSV RESULTS_TSV ...` | Summarizes `regex_eclip_test.py` results for the target RBPs of each pattern, and compares each pattern with its core element. |
| `rbns_cluster_test.py PULLDOWN_FASTQ INPUT_FASTQ [--core REGEX]` | Tests on RNA Bind-n-Seq reads whether an RBP binds several copies of a short core motif cooperatively: enrichment (pulldown / input) of reads with 0, 1, 2, >= 3 sites, and of reads with 2 sites by gap length. Used to define the NOVA1 regex (no eCLIP data for NOVA1). |

### The eCLIP tests

For every peak set, windows around the peak centers (center ± `--flank`, default 50 nt) are compared with two kinds of control windows:

- `same_genes`: windows of the same genes that do not overlap peaks of the set
- `other_rbps`: peak windows of all other RBPs (same peak caller)

Controls are matched by transcript region type (5'UTR, CDS, 3'UTR, other exon, intron) and by G and C content, so the expected number of hits
accounts for sequence composition. The output gives observed and expected windows with hits, the observed / expected ratio (O/E), and a z-score.
`TRANSCRIPT_REGIONS_DIR` contains `exon_intron_regions.bed` and `mrna_regions.bed` (one transcript per gene); `PEAKS_DIR` contains one BED file per
peak set, named `<RBP>_<cell line>_...bed` (ENCODE eCLIP, CLIPper IDR or Skipper peaks).

`other_rbps` is the stricter control: it tells whether a pattern is specific for the RBP, and not just found in any CLIP peak
(CLIP peaks are biased towards certain sequences, e.g. U-rich regions).

## Tables

| Table | Content |
|---|---|
| `all_motifs.tsv` | Initial check of the legacy database motifs: consensus, references, category, eCLIP AUC on own peaks, best matching eCLIP datasets, similarity to oRNAment v2 / CISBP-RNA / mCrossBase motifs. Input of `build_motif_db_4.py`. |
| `flagged_motifs.tsv` | Motifs from `all_motifs.tsv` flagged as likely wrong (e.g. adapter sequences, motifs of other proteins), with reason. Removed by `build_motif_db_4.py`. |
| `missing_motifs.tsv` | Motifs of the source databases that were not in the legacy databases (result of the initial check). |
| `rbp_functions_added.tsv` | Function annotations added for RBPs without annotation, with evidence + references. |
| `stem_loop_models.tsv` | HTR-SELEX stem-loop motifs (Jolma et al. 2020) considered for covariance models. |
| `stem_loop_cm_runs.tsv` | HTR-SELEX sequencing run per stem-loop motif (download list). |
| `stem_loop_cm_eval.tsv`, `stem_loop_cm_decision.tsv` | Results of the stem-loop model read test (per model, per RBP). |
| `motif_db_4_sources.tsv`, `motif_db_4_removed.tsv` | Sources of all version 4 motifs, and removed motifs with reason. |
| `motif_db_2_rnacompete.tsv` | Decision for every RNAcompete motif (added to database 2 or not). |
| `motif_db_1_selection.tsv` | Decision for every database 2 motif (in database 1 or not), with eCLIP enrichment. |
| `g4_eclip_test.clipper_idr.tsv`, `g4_eclip_test.skipper.tsv` | G-quadruplex eCLIP test results (CLIPper IDR and Skipper peaks). |
| `regex_candidates.tsv` | Candidate regex motifs with target RBPs, core element to compare with, and source (PubMed ID, or "own" if the spacing / cluster rule was defined here). |
| `regex_eclip_test.<peaks>.flank<50/100>.tsv` | Regex eCLIP test results (CLIPper IDR / Skipper peaks, 101 / 201 nt windows); `*.cpe_min100.tsv`: CPE patterns with `--min-windows 100` (CPEB4 has < 300 peaks). |
| `regex_eclip_test.summary.tsv` | Summary for the target RBPs (`summarize_regex_eclip_test.py`): pattern vs. core element O/E, z-score, and rank among all peak sets. |
| `rbns_cluster_test.NOVA1.txt` | `rbns_cluster_test.py` results for NOVA1 YCAY sites (ENCODE RBNS ENCSR834CED, 5 nM pulldown vs. input, first ~3 million reads each). |

## Rebuilding the databases

```
bash download_sources.sh SRC
python build_stem_loop_cms.py SRC stem_loops.cm stem_loops.tsv     # optional, models are in rbpbench/content
python build_motif_db_4.py SRC /path/to/RBPBench DB4_OUT
cp /path/to/RBPBench/rbpbench/content/str_motifs.2.cm DB4_OUT/str_motifs.4.cm
python build_motif_db_1_2.py DB4_OUT /path/to/RBPBench transcripts.fa hg38.fa TRANSCRIPT_REGIONS_DIR PEAKS_DIR DB12_OUT
```

Then copy the database files from `DB12_OUT` to `rbpbench/content/` (`human_rbp_motifs_compact.meme`, `human_rbp_motifs_comprehensive.meme`,
`rbp_motif2name_ids.1.txt`, `rbp_motif2name_ids.2.txt`, `str_motifs.1.cm`, `str_motifs.2.cm`, `regex_motifs.1.tsv`, `regex_motifs.2.tsv`),
and recompute the TOMTOM similarity files (`create_tomtom_sim_files.py`) and motif plots (`create_sequence_motif_plots.py`,
`create_structure_motif_plots.py`) if motifs changed. `create_tomtom_sim_files.py` reproduces the bundled similarity files
(all motif pairs identical for databases 1 and 13).
`build_motif_db_1_2.py` reads the covariance models of version 4 from `DB4_OUT/str_motifs.4.cm` (not written by
`build_motif_db_4.py`). These are all covariance models listed in `DB4_OUT/rbp_motif2name_ids.4.txt`: the Rfam models
of legacy database 12 (`str_motifs.12.cm`) plus the stem-loop models (`build_stem_loop_cms.py`). Database 2 contains
all of them, so `str_motifs.2.cm` can be used as `str_motifs.4.cm` (models are looked up by accession).
Reruns of `build_motif_db_4.py` and `build_motif_db_1_2.py` were checked to give byte-identical output.
All scripts print their usage with `-h`.

## Doctests

The functions of the Python scripts have doctests where possible (functions running FIMO, cmsearch, cmbuild,
or reading the large source files have none). They use small inputs or files of this folder and
`rbpbench/content/`, no external tools. Run from this folder:

```
for f in *.py; do python -m doctest $f && echo "$f ok"; done
```

## Regex candidate test results (December 2026)

O/E vs. `other_rbps` (peaks of all other RBPs), CLIPper IDR / Skipper peaks, 101 nt windows; core = single element (what a PWM describes).
Positive control: Pumilio element `TGTA[ACT]ATA` in PUM2 peaks: O/E 10.6 / 8.8, rank 1.

| Pattern | Source | Target RBP | O/E pattern | O/E core | Top-ranked peak sets (other RBPs, O/E) | Verdict |
|---|---|---|---|---|---|---|
| QKI `ACTAA[CT].{1,20}TAA[CT]` | PMID 16041388 | QKI | 24-34 (rank 1-2) | 11-15 | next: SRSF1 5.6, HNRNPA1 4.0 | added (QKI_RE1) |
| TDP-43 `(?:TG){6,}` | PMID 11470789 | TARDBP | 7.0-10.9 (rank 1-2) | 3.7-4.5 | next: EIF4G2 2.6, IGF2BP1 6.2 (Skipper) | added (TARDBP_RE1) |
| ARE nonamer `TTATTTATT` | PMID 7891716 | ELAVL1 | 6.5 (rank 1) | 1.05 | NCBP2 5.3, NKRF 5.2; HNRNPC 6.3 (Skipper, no ELAVL1 set) | added (ELAVL1_RE1; U-rich binders also enriched) |
| ARE nonamer `TTATTTA[AT][AT]` | PMID 7969138 | ELAVL1 | 3.3 (rank 3) | 1.05 | | weaker than `TTATTTATT` |
| ARE 13-mer `[AT]{2}TTATTTATT[AT]{2}` | PMID 29077946 (WWUUAUUUAUUWW, ARED-Plus full text) | ELAVL1 | 12.4 (rank 1) | 6.5 (nonamer) | | added (ELAVL1_RE2; subset of the nonamer hits, 3.2% vs. 5.7% of ELAVL1 peaks) |
| ARED pattern `[AT]{4}ATTTA[AT]{4}` | PMID 29077946 / 11125104 (WWWW(AUUUA)WWWW) | ELAVL1 | 3.2 (rank 9) | 1.05 | | weaker than the nonamer |
| ARE nonamers | | KHSRP | 0.6-1.0 | 1.07 | | not enriched in KHSRP peaks |
| ARE cluster (2 ATTTA within 25 nt) | own | ELAVL1 | 2.0 | 1.05 | | weak |
| MBNL `[CT]GC[CT]` x3 within ~40 nt | own cluster rule (YGCY: PMID 20071745) | MBNL1 | 4.5 (rank 1) | 1.08 | next: DDX6 1.9 | added (MBNL1_RE1, own cluster rule) |
| CFIm `TGTA.{2,40}TGTA` | own spacing (PMID 21295486) | CPSF6 | 2.3 (rank 2) | 1.2-1.3 | PUM2 2.8, TARDBP 2.3 | not specific |
| CPE + PAS `TTTTA{1,2}T.{0,80}A[AT]TAAA` | own distance (PMID 18267074) | CPEB4 | 1.7-2.1 (201 nt, z ~ 3) | 1.1-1.2 | | weak (CPEB4: few peaks) |
| CELF1 GRE `TGTTTGTTTGT` | PMID 18243120 | CELF1 (no eCLIP data) | - | - | ELAVL1 18.8, HNRNPC 8.9 | cannot be tested for CELF1; enriched in U-rich binder peaks |

201 nt windows give the same picture (lower O/E, same ranks). NOVA (YCAY clusters) and ZFP36 could not be tested (no ENCODE eCLIP peaks).

The ARE 13-mers were added to the candidate table later (December 22, 2026), after the 13-mer patterns were found in the ARED-Plus full text
(the 2001 ARED abstract does not give the pattern); their rows were appended to the result tables.

### NOVA1 YCAY spacing from RNA Bind-n-Seq

Without NOVA eCLIP data, the YCAY cluster rule was derived from ENCODE NOVA1 RBNS (ENCSR834CED, 20 nt random region) with
`rbns_cluster_test.py` (`rbns_cluster_test.NOVA1.txt`). Enrichment R (5 nM pulldown / input) of reads with 0 / 1 / 2 / >= 3
non-overlapping YCAY sites: 0.48 / 1.9 / 7.7 / 23, i.e., several YCAY sites are bound cooperatively. For 2 sites, R is similar
for gaps of 0 to 8 nt (5.8-9.1), and decreases for larger gaps, partly because sites at read ends are bound less well in general
(single sites: R 0.7-1.6 at the read ends vs. 2.5 in the middle). Among single sites, UCAU is preferred (R: TCAT 3.0, CCAT 1.6,
TCAC 1.3, CCAC 0.9). This gave NOVA1_RE1 `[CT]CA[CT].{0,8}[CT]CA[CT]` (2 YCAY within 8 nt). Note that this is an in vitro
result: 20 nt reads say nothing about clusters spread over larger windows, and the regex has not been tested on CLIP data.
