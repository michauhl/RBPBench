<p align="left">
  <img src="docs/logo.png" width="240">
</p>

[![GitHub](https://img.shields.io/github/tag/michauhl/RBPBench.svg)](https://github.com/michauhl/RBPBench)
[![Bioconda](https://anaconda.org/bioconda/rbpbench/badges/version.svg)](https://anaconda.org/bioconda/rbpbench)
![Platform](https://img.shields.io/badge/platform-linux-lightgrey)


RBPBench is a multi-function tool to evaluate CLIP-seq and other related genomic region data 
using a comprehensive collection of known RNA-binding protein (RBP) binding motifs, 
together with informative sequence- (k-mer) and annotation-based statistics.
RBPBench can be used for a variety of purposes, from RBP motif search (database or 
user-supplied RBP motifs) in genomic regions, over motif enrichment and co-occurrence analysis, 
in-depth comparisons over multiple datasets, to benchmarking CLIP-seq peak caller methods as well 
as comparisons across cell types and CLIP-seq protocols. RBPBench supports both sequence and 
structure motifs, as well as regular expressions (sequence and structure patterns). 
Moreover, users can easily provide their own motif collections.


## Table of contents

- [Installation](#installation)
    - [Conda](#conda)
    - [Conda package installation](#conda-package-installation)
    - [Manual installation](#manual-installation)
- [Example runs](#example-runs)
    - [Motif search with single input dataset](#motif-search-with-single-input-dataset)
    - [Motif search with multiple input datasets](#motif-search-with-multiple-input-datasets)
    - [Comparisons between search results](#comparisons-between-search-results)
    - [Single motif enrichment and co-occurrences](#single-motif-enrichment-and-co-occurrences)
    - [Visualizing global motif preferences](#visualizing-global-motif-preferences)
    - [Additional modes](#additional-modes)
- [Documentation](#documentation)
    - [Program modes](#program-modes)
    - [Inputs](#inputs)
    - [Outputs](#outputs)
    - [Statistics](#statistics)
    - [Additional information](#additional-information)

## Installation

RBPBench was developed and tested on Linux (Ubuntu 22.04 LTS). Currently only Linux operating systems are supported. To install RBPBench, you first need to install the Conda package manager.

### Conda

If you do not have Conda on your system yet, you can e.g. install Miniconda, a free + lightweight Conda installer. Get Miniconda [here](https://docs.conda.io/en/latest/miniconda.html), choose the latest Miniconda3 Python Linux 64-bit installer and follow the installation instructions. To do it in the command line:

```
wget https://repo.anaconda.com/miniconda/Miniconda3-latest-Linux-x86_64.sh
bash Miniconda3-latest-Linux-x86_64.sh
```

In the end, Conda should be evocable on the command line via (possibly in a different version):

```
$ conda --version
conda 24.5.0
```


### Conda package installation

RBPBench is available as a Conda package, which makes installing it a breeze. 
We simply create a Conda environment and install RBPBench inside the environment:

```
conda create -n rbpbench -c conda-forge -c bioconda rbpbench
conda activate rbpbench
```

RBPBench should now be available inside the environment:

```
rbpbench -h
```

### Manual installation

Manual installation of RBPBench is only slightly more work. First we create the Conda environment with all necessary dependencies:

```
conda create -n rbpbench -c conda-forge -c bioconda python bedtools goatools infernal logomaker markdown matplotlib-venn meme plotly pybigwig scikit-learn scipy textdistance upsetplot venn
```

Next we activate the environment, clone the RBPBench repository, and install RBPBench:

```
conda activate rbpbench
git clone https://github.com/michauhl/RBPBench.git
cd RBPBench
python -m pip install . --ignore-installed --no-deps -vv
```

RBPBench should now be available inside the environment:

```
rbpbench -h
```

### RBPBench webserver

RBPBench is also available as a webserver on Galaxy (more infos soon).


## Example runs

**NOTE** that the figures and numbers of the following examples were generated with earlier RBPBench versions, i.e., with the motif database 
which is now selected via `--motif-db 11` (see [motif databases](#built-in-motif-databases)). Results with the current default database can thus differ.

To run the examples, we change to the cloned repository subfolder `RBPBench/test`
and download the genome FASTA file ([details](#genomic-sequences)), plus a 
fitting GTF file, e.g., from Ensembl ([details](#genomic-annotations)):

```
cd test/
wget --no-check-certificate https://hgdownload.cse.ucsc.edu/goldenpath/hg38/bigZips/hg38.fa.gz
gunzip hg38.fa.gz
wget https://ftp.ensembl.org/pub/release-112/gtf/homo_sapiens/Homo_sapiens.GRCh38.112.gtf.gz
```

We also unzip the collection of [ENCODE](https://www.encodeproject.org/) eCLIP CLIPper IDR peak 
region BED files (i.e., genomic RBP binding regions determined by CLIPper IDR method on RBP-specific eCLIP data), 
which we will use as example input files to demonstrate the various RBPBench modes:

```
unzip eclip_clipper_idr.zip
```

The folder content looks like this:

```
ls -1 eclip_clipper_idr
AGGF1_HepG2_IDR_peaks.bed
AGGF1_K562_IDR_peaks.bed
AKAP1_HepG2_IDR_peaks.bed
AKAP1_K562_IDR_peaks.bed
...
```

We can see that we have a total of 172 genomic region files to work with, comprised of 88 for K562 cell line, 
84 for HepG2 cell line, and a total of 110 different RBPs over the two cell lines:

```
ls -1 eclip_clipper_idr | wc -l
172
ls -1 eclip_clipper_idr | grep -c "K562"
88
ls -1 eclip_clipper_idr | grep -c "HepG2"
84
ls eclip_clipper_idr | cut -d'_' -f1 | sort | uniq | wc -l
110
```


### Motif search with single input dataset

#### Search with selected RBPs

For motif search in a single set of genomic input regions (typically CLIP-seq peak regions), 
we can use `rbpbench search` mode. This mode contains many useful functions 
and command line options (please check out the help prompt `rbpbench search -h` 
as well as the [documentation](#documentation) below for more details on the 
various functionalities of the different modes). In this first example, we take 
PUM2 eCLIP regions and search for motifs of PUM1, PUM2, RBFOX2 (see `rbpbench info` for
all available RBPs), as well as the regular expression `AATAAA` (known polyadenylation signal sequence, more on regex use [here](#regular-expressions)):

```
rbpbench search --in eclip_clipper_idr/PUM2_K562_IDR_peaks.bed --genome hg38.fa --gtf Homo_sapiens.GRCh38.112.gtf.gz --out test_search_pum2_ex1_out --rbps PUM2 PUM1 RBFOX2 --ext 10 --regex AATAAA
```

Here we also extend the input regions by 10 nt up- and downstream (`--ext 10`, for different up- and downstream use e.g. `--ext 0,20`) before search. 
**Fig. 1** shows a selection of plots generated in this example (found in HTML report file `report.rbpbench_search.html`, additional plots can be 
generated e.g. via `--set-rbp-id`). Detailed explanations on plot contents can be found in the generated HTML file. 
In the report, statistics come first, while general input sequence plots (sequence lengths, top k-mers, k-mer variation, sequences by k-mer content) are placed at the end. 
Note that apart from HTML reports, RBPBench also outputs various table files (e.g., motif hit regions, region annotations, RBP + motif hit statistics, 
more details e.g. [here](#hit-statistics-table-files)), which can later be used for comparing search results or again as input regions for motif search.


<img src="docs/search.ex1.1.png" width="800" />

**Fig. 1**: Example visualizations produced by `rbpbench search` (PUM2 example). 
**a:** RBP motif co-occurrences heat map. 
**b:** Input sequence length distribution plot.
**c:** Input sequences by k-mer content plot.
**d:** Region annotations per RBP.
**e:** mRNA region coverage profile.
**f:** Exon-intron overlap statistics.
**g:** Intronic regions intron border distances.
Note that for plotting purposes the interactive plots (here and subsequent figures) appear more cramped than in the HTML reports.

**Fig. 1a** shows the RBP motif co-occurrences heat map (color scale values are -log10 of Fisher's exact test p-value), 
visualizing significant RBP motif co-occurrences ([details](#co-occurrence-statistics)). 
We can see that PUM2 and PUM1 binding motifs frequently co-occur, which makes sense since their database motifs are very similar 
(to visualize all selected RBP motifs and show their hit statistics in a second HTML file, add `--plot-motifs` and 
inspect `motif_plots.rbpbench_search.html`, example entry shown in **Fig. 2**). 
We also see significant co-occurrences of `AATAAA` regex hits with PUM2 and PUM1, which too is reasonable since 
PUM2 binding sites tend to be in 3'UTR regions, often also towards their ends (as showcased in **Fig. 1e** and **Fig. 1f**).
In contrast, RBFOX2 motif hits are less frequent and show no significant co-occurrence (expected since RBFOX2 
is known to be involved in splicing regulation). **Fig. 1b** shows the distribution of input sequence lengths, including 
the sequences and motif hits for each sequence. 
**Fig. 1c** positions input sequences based on their k-mer contents (i.e., the closer two sequences in the plot, the more
similar their k-mer contents, default k=3). The hover box shows additional information for each sequence, including its sequence, genomic region annotations,
motif hits and nucleotide percentages. This way we can e.g. easily inspect general sequence characteristics of the input regions, or spot outliers.
**Fig. 1d** shows genomic region annotations for all input regions (*All* bar), as well as the regions with motif hits for each specified RBP.
**Fig. 1e** displays the coverage of mRNA regions (5'UTR, CDS, 3'UTR) by the input regions. 
**Fig. 1f** provides exon-intron overlap statistics of the input regions, including upstream and downstream proximate and distant 
intronic regions, exon-intron border regions, and also first, last, and single exon regions.
All three plots (**Fig. 1d-f**) confirm PUM2's known binding preferences 
(namely spliced exonic RNA, specifically 3'UTR regions, often towards the transcript 3' end, confirmed by high last exon coverage).
**Fig. 1g** displays the distances of intronic regions to their nearest intron border (one plot for upstream, one for downstream border regions).
The hover box again provides additional information for each region, including its sequence, annotations, border distances, 
intron numbers, lengths, and motif hits. As expected for PUM2, we only see a few intronic regions, possibly from missannotations, 
which based on the hover box information could be further checked in a genome viewer (e.g., [IGV](https://software.broadinstitute.org/software/igv/)).

<img src="docs/search.ex1.2.png" width="600" />

**Fig. 2**: Example entry for RBP RBFOX2 from `motif_plots.rbpbench_search.html`. 
The `--plot-motifs` HTML report (add `--plot-motifs` to the above call to create it) visualizes the selected motifs, 
provides literature references, as well as motif hit counts (including hit statistics for matched sequences) 
and genomic region annotations for the motif hit regions themselves.


#### Search with all RBPs

To search with all database RBP motifs in a single set of genomic input regions, we can use `--rbps ALL`. 
The motif database can be changed via `--motif-db` (details on motif selection [here](#motifs)), and the user can also define 
own motifs or even a motif database ([details](#custom-motif-database)). Moreover, the selected RBPs can be filtered by
annotated functions (`--functions`, [details](#rbp-functions)). For this example we use the SLBP eCLIP regions, 
select all RBPs, further filter them by some annotated functions, and also conduct a GO term enrichment analysis 
on the input regions:

```
rbpbench search --in eclip_clipper_idr/SLBP_K562_IDR_peaks.bed --genome hg38.fa --gtf Homo_sapiens.GRCh38.112.gtf.gz --out test_search_slbp_tr_rsd_tep_out --functions TR RSD TEP --rbps ALL --motif-db 11 --ext 20 --goa
```

Here we filter the selected RBPs (i.e., all RBPs) to keep only RBPs with the following annotated functions: translation regulation (TR),
RNA stability & decay (RSD), 3' end processing (TEP). This results in 91 RBPs for search (out of 257), 
with 260 motifs (out of 599). 

<img src="docs/search.ex2.1.png" width="800" />

**Fig. 3**: Example visualizations and statistics produced by `rbpbench search` (SLBP example). 
**a:** RBP motif co-occurrences heat map. 
**b:** RBP region score motif enrichment statistics (top 10).
**c:** GO enrichment analysis results.
**d:** mRNA region coverage profile.

**Fig. 3** shows some of the resulting plots and statistics from the HTML report. 
**Fig. 3a** again shows the RBP motif co-occurrences heat map, this time between the 91 selected RBPs.
**Fig. 3b** presents the RBP region score motif enrichment statistics table ([details](#input-region-score-motif-enrichment-statistics)).
This in short checks whether any of the RBP motifs (on RBP level) tend to occur more often in higher scoring input regions. 
As default, BED column 5 is used as score (change via `--bed-score-col`), which in the input examples is the log2 fold change of 
the CLIP-seq peak region. We can see that SLBP has the lowest p-value here, 
as expected (assuming that the region score is to some extent indicative of binding site quality 
or binding affinity), showing that the statistic can be useful e.g. to check for 
dataset quality, or for co-enriched RBP motifs. Region scores can be further taken advantage of by comparing k-mer distributions 
of top and bottom scoring input regions ([details](#comparing-top-scoring-and-bottom-scoring-sites-via-k-mer-distribution), plus **Fig. 6a** example).
**Fig. 3c** shows the GO term enrichment analysis results.
As expected for SLBP, we can see many chromatin related terms in the top GO terms (more on GOA settings [here](#go-term-analysis)).
**Fig. 3d** again depicts the mRNA region coverage profile, this time for SLBP (see **Fig. 1e** for PUM2 profile). 
Note that the relative mRNA region lengths in the plot can change, depending on the number of input regions and on 
which mRNAs these map. Also note that this plot becomes less informative if the percentage of input regions mapping to mRNA regions 
gets lower (info given in HTML figure legend, here: 82.0%). Most often, this is the case for intron-binding RBPs, where you typically
have low percentages of exonic regions and thus also low mRNA coverage.

An RBP combinations upset plot is also produced, which visualizes the most frequent RBP combinations in the input regions (i.e., motif hits from different RBPs that frequently occur together in the input regions):

<img src="docs/search.ex2.3.png" width="700" />

**Fig. 4**: RBP combinations upset plot produced by `rbpbench search` (SLBP example, with setting `--upset-plot-max-rbp-rank 10`). 

The upset plot conveniently shows the most frequent RBP combinations in the input regions (numbers on top: hit regions for RBP combination, 
numbers on right: total hit regions for each RBP), as well as annotations of these combination regions (if `--gtf` provided).
Several options control the upset plot statistics and appearance, e.g., the user can define what minimum and maximum number of RBPs should 
be in the combinations shown in the plot (`--upset-plot-min-degree`, `--upset-plot-max-degree`), or how many top combinations should 
be shown in total (`--upset-plot-max-subset-rank`). Note that the upset plot only shows inclusive intersections, i.e., each reported 
combination means *"regions containing motif hits for at least these RBPs"*, not *"regions containing motif hits for exactly these RBPs"*, 
which is more informative for our purposes.


To take a closer look at how motif hits are distributed around a specific RBP, we can further specify the RBP to focus on via `--set-rbp-id`:

```
rbpbench search --in eclip_clipper_idr/SLBP_K562_IDR_peaks.bed --genome hg38.fa --gtf Homo_sapiens.GRCh38.112.gtf.gz --out test_search_slbp_tr_rsd_tep_gh_out --functions TR RSD TEP  --rbps ALL --motif-db 11 --ext 20 --set-rbp-id SLBP --greatest-hits
```

Here we also enable `--greatest-hits`, meaning that for each input region and RBP only the motif hit with the 
lowest p-value gets reported. This has an impact on the co-occurrence heat map statistics, namely through 
changing the median minimum motif distance (used for filtering via `--min-motif-dist`, 
[details](#co-occurrence-statistics)), but also on the distance plots that get produced in the example (**Fig. 5**).
This way we can focus for each RBP motif on the best motif hit for each input region (by default all 
hits are included in the outputs and analysis).

<img src="docs/search.ex3.1.png" width="800" />

**Fig. 5**: Example visualizations and statistics produced by `rbpbench search` (SLBP example with `--set-rbp-id`). 
**a:** Set RBP SLBP motif distances plot. 
**b:** Motif distance statistics table.

**Fig. 5a** shows the distances of other RBP motifs relative to the set RBP (SLBP here), resulting in a 
coverage plot for each RBP that passes the filter thresholds (default minimum motif pair count 10, set via `--rbp-min-pair-count`).  
This plot is generated both on the RBP level, but also on the single RBP motif level (so for each motif associated 
with the set RBP, **Fig. 5a** shows RBP level).
**Fig. 5b** shows the RBP motifs most frequently observed in the neighborhood of the set RBP (here on motif level).
These plots give us an idea which motifs occur at which distances in the input regions. 
Since in short regions most motifs are near the set RBP motif anyway, the distance tables (RBP and motif level) also give the 
expected number of near motifs if the other motifs were placed uniformly at random inside their regions (given region length, 
motif length and set RBP motif position), and the observed / expected ratio (> 1: closer than expected by chance). 
E.g., for PUM2 eCLIP peaks (`--ext 20`), 4,330 of 4,536 other PUM2 motif hits were near the centered PUM2 motif, 
but this was expected for 4,103 (O/E 1.06). The O/E values are descriptive, since motif hits within a region are not independent.
To get a more fine-grained picture of co-occurrences on the single motif level, 
including signifying motif enrichment in input regions, 
we can use `rbpbench enmo` or `rbpbench nemo` (more details in the examples below and [here](#motifs)). 
Alternatively, single motifs can be selected in the various search modes using `--motifs` followed 
by the motif ID(s) of interest. For example, to select only the first two PUM2 motifs for search out of 
all selected RBP motifs:

```
rbpbench search --in eclip_clipper_idr/PUM2_K562_IDR_peaks.bed --genome hg38.fa --gtf Homo_sapiens.GRCh38.112.gtf.gz --out test_search_pum2_1_2_out --rbps ALL --motif-db 11 --ext 10 --motifs PUM2_1 PUM2_2
```



#### K-mer based statistics

K-mer based statistics make up a major part of RBPBench's output statistics (on top of and in combination with motif-based and annotation-based statistics). 
In `rbpbench search`, the HTML report includes various informative k-mer based statistics and plots, e.g. on k-mer distribution and variation in the input dataset, 
as well as k-mer enrichment over annotation-matched background (**Fig. 6**).

<img src="docs/search.ex2.2.png" width="800" />

**Fig. 6**: Example k-mer based visualizations produced by `rbpbench search` (SLBP example). 
**a:** Top vs bottom scoring regions k-mer distribution. 
**b:** Input sequences k-mer variation plot.
**c:** K-mer enrichment plot. Track 1: input region genomic sequence. Track 2: % regions k-mer (percentage of input regions containing the 6-mer). Track 3: # matches / 100 (6-mer occurrences per 100 6-mer positions in the input regions). Track 4: predicted hairpins (stem-loop arcs, labeled with free energy in kcal/mol). Track 5: 2-mer FG/BG log2FC. Track 6: 6-mer FG/BG log2FC. Track 7: 6-mer FG/MM log2FC. Track 8: 6-mer MM/BG log2FC. Track 9: genomic annotation track.


The first plot (**Fig. 6a**) shows the k-mer distribution of the top and bottom scoring input regions (set k=4, change via `--kmer-plot-k`). 
The hover box also gives the log2 ratio of top over bottom k-mer percentages (descriptive, no test).
We can see several k-mers that are enriched in the top scoring regions, such as CAAA, CCAA, CTTT, or AAAG. It is known that SLBP
binds a conserved stem loop element in histone mRNA 3'UTRs, and the reported k-mers are also highly conserved in and around the 
stem loop (reported e.g. in [this paper](https://pubmed.ncbi.nlm.nih.gov/11214174/)). The second plot (**Fig. 6b**) 
looks at the k-mers in the input regions, plotting for each k-mer the percentage of input regions it 
occurs in (y-axis) vs its enrichment beyond sequence composition (x-axis, log2 ratio of observed / expected k-mer counts, 
with expected counts based on the dinucleotide composition of each input region, for k >= 3). 
k-mers to the right of the dashed line thus occur more often than expected from the composition of the regions they occur in, 
i.e., their enrichment is not explained by e.g. AT richness or CpG depletion.
Moreover, the k-mers are colored by their correlation (Spearman) with the input region scores (k-mer ratios vs scores). 
This way we can identify k-mers that occur in many input regions (high site %), that are enriched beyond composition (positive log2 O/E),
and that are also enriched in the top scoring regions (higher correlation with scores). 
If all input region scores are identical (e.g. all 0), the k-mers are colored by their k-mer % instead.
Note that the figure above shows an earlier version of this plot (x-axis: coefficient of variation (CV) of k-mer ratios over the input regions). 
The CV is still given in the hover box, but mainly reflects k-mer frequency (frequent k-mers have low CVs).
Again, we can see an agreement with reported SLBP binding preferences, showing the known k-mers enriched in top scoring regions 
(although they are not necessarily the ones with highest site %).

The third plot (**Fig. 6c**) is part of the k-mer enrichment statistics produced if a GTF file is supplied. 
Details on how to interpret these statistics can be found [below](#k-mer-enrichment-statistics) as well as in the HTML report. 
In a nutshell, 3 descriptive values are calculated for each k-mer occurring in the input regions (foreground) to check whether these k-mers might present higher-order signals (i.e., possible binding motifs):

* Foreground/background enrichment (FG/BG log2FC): is the k-mer enriched in the foreground relative to the annotation-matched background?
* Foreground/foreground low-order composition enrichment (FG/MM log2FC): is the k-mer observed more often than expected from the foreground low-order (1-/2-mer) composition?
* Foreground low-order composition/background enrichment (MM/BG log2FC): does the foreground low-order composition make this k-mer more expected than the annotation-matched background does?

These values and their combinations thus allow us to evaluate whether given k-mers present higher-order signals, 
first by showing whether they are enriched over the background, and second by showing that their frequency is higher than expected given the foreground 1-/2-mer composition. 
For example, there might be 6-mers enriched over the background (high positive FG/BG log2FC), but these enrichments could be largely explained by the foreground 1-/2-mer composition (lower FG/MM log2FC).
In this case, the composition of the sites might be more important for RBP binding than the presence of some well defined motifs.
Back to the above plot, which depicts the SLBP eCLIP input region with the highest FG/BG log2FC value (output by default, set k=6, track 6), 
we can see that the most enriched 6-mers in the track (highest FG/BG log2FC values) form a peak centering on a known SLBP binding 
stem loop region (resembling Figure 1 stem loop from the [above paper](https://pubmed.ncbi.nlm.nih.gov/11214174/)), 
located in the 3'UTR of the histone gene H2AC6 (annotation track 9). The hairpin track (track 4, details [here](#hairpin-loop-scanner)) shows the predicted stem loop at this position, 
and tracks 2 and 3 show that the 6-mers overlapping it also occur frequently in the input regions.
Moreover, track 7 (FG/MM log2FC) values are high as well for these 6-mers,
meaning that low-order composition alone cannot fully explain their observed frequencies (hinting at higher-order enrichment).
Also, track 8 (MM/BG log2FC) values are relatively low, meaning that the foreground composition does not particularly favor these 6-mers (especially in the loop part).
The k-mer enrichment statistics (containing plots and tables) in the HTML report thus can provide us with deeper insights into potential binding preferences of the CLIPped RBP.




### Motif search with multiple input datasets

RBPBench also supports batch processing of multiple input datasets (`rbpbench batch`), i.e., 
to run motif search on multiple input datasets.
This allows us to learn more about 
general, group- or set-specific features for a large number of CLIP-seq (or similar methods) datasets, 
by inspecting the generated HTML batch report plots and statistics.
In addition, it can be used to generate the input files for benchmarking peak callers, 
or to e.g. do CLIP-seq protocol or cell type comparisons, using `rbpbench compare`.

A batch of input BED regions can be provided to `rbpbench batch` in several ways, e.g. completely via the command line.
However, for a large set of input datasets, the easiest way is to provide a table file where one specifies
the RBP used for search, the method ID and the data ID (to define what gets compared in `rbpbench compare`), and the path 
to the BED file. For example, the first three lines of our K562 (a cell type) eCLIP example table file look like this:

```
head -3 eclip_clipper_idr.k562.batch_in.txt
AGGF1	clipper_idr	K562_eclip	eclip_clipper_idr/AGGF1_K562_IDR_peaks.bed
AKAP1	clipper_idr	K562_eclip	eclip_clipper_idr/AKAP1_K562_IDR_peaks.bed
BUD13	clipper_idr	K562_eclip	eclip_clipper_idr/BUD13_K562_IDR_peaks.bed
```

To run `rbpbench batch` on all the 88 K562 eCLIP sets (one line per set) specified in the table file:

```
rbpbench batch --bed eclip_clipper_idr.k562.batch_in.txt --genome hg38.fa --gtf Homo_sapiens.GRCh38.112.gtf.gz --ext 10 --out batch_K562_eclip_clipper_idr_out --regex AATAAA
```

Note that we again use a regex, which conveniently allows us to check enrichment and co-occurrences of this regex in all input datasets. 
Also note that many of the generated batch statistics and plots are independent of motif hit statistics, i.e., they rather look 
at genomic annotations, occupied genes, or sequence content of input regions. This makes `rbpbench batch` a great solution for 
comparing a large number of existing CLIP-seq datasets to a specific dataset of your interest (e.g., also derived from CLIP-seq or similar protocols), 
to quickly check for differences and similarities between the datasets.

The RBP names do not have to be in the motif database, i.e., any name can be given in the first column of the table file (or via `--rbp-list`, or as part of the BED file name). 
For datasets with RBP names not in the database, motif search is skipped and only motif-independent statistics are reported. These datasets thus do not appear in the motif hit statistics 
(`rbp_hit_stats.tsv`, `motif_hit_stats.tsv`, `rbp_motif_region_annotation_stats.tsv`, and the corresponding HTML report sections), while regex statistics (`--regex`) are still reported for them 
(except for regex RBP motif co-occurrences). Note that RBP names are case-sensitive, and a warning is printed for each name not found in the database.

The output results folder again contains several table files (e.g., the hit statistics files used as inputs to `rbpbench compare`, [details](#hit-statistics-table-files)),
as well the HTML report file `report.rbpbench_batch.html`, containing various comparative plots and statistics. 
For the example call above, the following statistics and plots are included in the HTML report file 
(ordered by relevance: main results first, dataset relationships next, sequence statistics and per-dataset plots last):

1. Input datasets RBP region score motif enrichment statistics
2. Regular expression motif enrichment statistics
3. Regular expression RBP motif co-occurrence statistics
4. Input datasets genomic region annotations comparative plot
5. Input datasets genomic proximity heat map
6. Input datasets with closest genomic regions
7. Input datasets occupied transcript regions comparative plot
8. Input datasets occupied transcript regions similarity heat map
9. Input datasets occupied 5'UTR regions similarity heat map
10. Input datasets occupied CDS regions similarity heat map
11. Input datasets occupied 3'UTR regions similarity heat map
12. Input datasets occupied intron regions similarity heat map
13. K-mer enrichment compositional preference plot
14. K-mer enrichment top k-mers per dataset plot
15. Input datasets exon-intron overlap statistics
16. Input datasets exon-intron overlap comparative plot
17. Input datasets sequence length statistics
18. Input datasets nucleotide percentages statistics
19. Input datasets k-mer frequencies comparative plot
20. Input datasets k-mer variation comparative plot
21. Plus a genomic regions annotation plot for each input dataset
22. Additional region annotation statistics

If GO enrichment analysis is enabled (`--goa`), its results appear after the exon-intron overlap sections.

Detailed explanations can be found in the corresponding table and plot legends in the HTML file. 
**Fig. 7** shows the 2 plots related to k-mer sequence produced by the above call:

<img src="docs/batch.ex1.1.png" width="800" />

**Fig. 7**: Example sequence k-mer plots produced by `rbpbench batch` (K562 eCLIP datasets example).
**a:** Input datasets k-mer frequencies comparative plot.
**b:** Input datasets k-mer variation comparative plot.

**Fig. 7a** plot compares the input datasets by the k-mer frequencies of their site sequences 
(by default 5-mer frequencies, change via `--kmer-size`, 3D-PCA dimensionality reduction). 
In addition, for each dataset, the top 10 5-mer frequencies are given in the hover box 
(plus more infos like mono-nucleotide percentages). Also, the datasets are colored by 
their average sequence complexities (the higher the more even the mono-nucleotide percentages 
in the dataset, change to di-nucleotide percentages via `--seq-comp-k`).
This way we can quickly assess sequence similarities and dissimilarities between input datasets, 
or e.g. spot interesting outliers. 
**Fig. 7b** extends on the k-mer frequencies plot, this time comparing the datasets by their k-mer enrichment beyond sequence composition.
For each dataset and k-mer (default 3-mers, change via `--seq-var-kmer-size`), the log2 ratio of observed / expected k-mer counts is used as feature, 
with expected counts of each sequence based on its own dinucleotide composition. Datasets close to each other thus share k-mer preferences 
that are not explained by GC content or dinucleotide biases (e.g. RBPs with similar binding motifs). 
Axis labels list the k-mers with the strongest PCA loadings, and the report text gives the correlation of the principal components with GC content and median site length. 
Datasets are colored by their median site length (`--seq-var-color-mode 4`: GC content), and the hover box shows the top and bottom 10 k-mers by log2 O/E, 
GC content, as well as site length statistics. 
Note that the figure above shows an earlier version of this plot, which used k-mer site percentages as features (now `--seq-var-feat-mode 1`). 
These, like the k-mer variations (`--seq-var-feat-mode 2`), mainly reflect the GC content and site lengths of the datasets 
(on 86 K562 eCLIP datasets, PC1 vs GC content: |Spearman| = 0.94, PC2 vs median site length: 0.65). 

**Fig. 8** shows the 4 plots related to genomic annotations produced by the above call:

<img src="docs/batch.ex1.2.png" width="800" />

**Fig. 8**: Example genomic annotation plots produced by `rbpbench batch` (K562 eCLIP datasets example).
**a:** Input datasets exon-intron overlap comparative plot.
**b:** Input datasets occupied transcript regions comparative plot.
**c:** Input datasets occupied transcript regions similarity heat map.
**d:** Input datasets genomic region annotations comparative plot.

**Fig. 8a** plot shows the exon-intron overlap statistics for the input datasets, visualized as 2D PCA plot.
The closer two datasets (i.e., the dots representing them), the more similar the datasets are w.r.t. their exon-intron overlap statistics.
This allows us to quickly identify groups of RBPs with similar exon-intron binding characteristics, or to spot unusual RBPs.
Utilized exon-intron overlap categories are: exonic regions, intronic regions, 
intronic regions close to intron borders (upstream and downstream), 
intronic regions distant from intron borders (upstream and downstream),
exon-intron border regions (+/- 50 nt of exon-intron borders),
first exons, last exons, and single exon transcripts.
**Fig. 8b** plot again uses 3D-PCA, this time on the occupied transcript regions for each input dataset.
Here we can quickly identify e.g. datasets with very low numbers of occupied transcripts, or in general 
datasets with similar transcript occupancy profiles.
**Fig. 8c** further expands on occupied transcripts statistics, this time using the cosine similarity 
to measure the similarity in occupied transcripts between datasets. In addition, the datasets are ordered 
based on hierarchical clustering, resulting in similar datasets appearing close together on the axes.
This enables us to identify groups of datasets which have similar occupancy profiles. 
Since datasets occupying many transcripts get high cosine similarities with most other datasets, the hover box 
also gives the observed / expected number of shared occupied transcripts (expected: n1 * n2 / N, i.e., independent occupancy) 
and the log2 odds ratio. As only transcripts occupied by at least one dataset are considered, these values tend to be below 1 (0), 
so they are best used to compare dataset pairs with each other.
The plot is done separately for transcript regions, as well as 5'UTR, CDS, 3'UTR, and intron regions.
**Fig. 8d** gives us the genomic region annotations for each input dataset, using 2D-PCA to 
reduce dimensions. Moreover, datasets are colored by the highest percentage annotation, allowing 
us to identify groups of input datasets with similar binding characteristics (e.g., the blue dots 
represent datasets whose regions primarily overlap with 3'UTR regions). If a regex is supplied, 
this also shows up here, meaning over all datasets, the regex hit regions are annotated 
and appear in the plot.

##### Genomic proximity of input datasets

To see which input datasets have regions that overlap or lie close to each other on the genome, the report contains a genomic proximity heat map, 
plus a table with the closest dataset pairs. Only the region positions are compared (same strand), so no GTF file is needed. 
This differs from the occupied transcript regions heat map, which compares whether two datasets have regions on the same transcripts, no matter how far these are apart.

Two regions are close to each other if the distance between their center positions is <= 50 nt (change via `--prox-dist`). 
The proximity score of two datasets is the geometric mean of two fractions: the fraction of dataset 1 regions close to a dataset 2 region, and vice versa. 
It thus ranges from 0 (no close regions) to 1 (all regions close to each other), and large datasets do not get high scores just because of their size. 
For example, over 172 ENCODE eCLIP datasets, this shows high proximities for FMR1 + FXR2 (0.61), AGGF1 + HNRNPL (0.51), and U2AF1 + U2AF2 (0.49) in K562, 
while most dataset pairs have scores < 0.01. 
Note that close regions do not prove that two RBPs bind together: other explanations are similar binding motifs, common background signals, or co-purification of one RBP with the other.

The statistics for all dataset pairs are stored in `dataset_proximity_stats.tsv`: numbers and percentages of close regions for both datasets, 
the median distance to the closest region in the other dataset, the observed / expected ratio, and the size ratio (number of regions of the bigger set divided by the one of the smaller set).
The observed / expected ratio compares the number of close region pairs to 
the number expected from region pairs that are 1 to 10 kb away from each other, i.e., high values mean that the regions are close to each other, and not just located in the same genes.
Each pair is also tested for an excess of close region pairs (one-sided exact binomial test of the close pairs given all close + 1 to 10 kb pairs, 
Benjamini-Hochberg corrected over all dataset pairs, columns `pval`, `qval`, plus the counts `c_close_pairs`, `c_bg_pairs`, `exp_close_pairs`). 
As regions are often clustered (e.g. several regions in the same exon), the pairs are not independent, so q-values tend to be too small. 
They are mainly useful to filter out pairs with too few close regions for a reliable observed / expected ratio (e.g. obs / exp 1.4 from 4 close pairs, q = 0.39).
To disable the calculations, set `--no-prox-heatmap`.

**NOTE** that the proximity score gets lower the more the two dataset sizes differ, even if all regions of the smaller dataset are close to a region of the bigger one 
(as only a small part of the bigger dataset can be covered by the smaller one). The score thus answers "do the two datasets mark the same sites?", 
and not "are the regions of the smaller dataset contained in the bigger one?". For the latter question, look at the percentages of close regions of both datasets separately 
(e.g. 100% and 4%), which do not depend on the size of the other dataset, together with the size ratio. 
The observed / expected ratio is also largely independent of dataset size, but small datasets can reach high values more easily. 
The median distance in contrast is dominated by the bigger dataset, as it is calculated over the regions of both datasets.


### Comparisons between search results

To compare peak calling methods or in general conditions based on motif hit results, we can use the RBPBench search modes 
(typically `rbpbench search` or `rbpbench batch`).
For example, we can take the following input table for `rbpbench batch`:

```
cat batch_compare_test.batch_in.txt
PUM1	clipper_idr	k562_eclip	batch_compare_test/PUM1.k562_eclip.clipper_idr.bed
PUM1	dewseq_w100_s5	k562_eclip	batch_compare_test/PUM1.k562_eclip.dewseq_w100_s5.bed
RBFOX2	clipper_idr	hepg2_eclip	batch_compare_test/RBFOX2.hepg2_eclip.clipper_idr.bed
RBFOX2	clipper_idr	k562_eclip	batch_compare_test/RBFOX2.k562_eclip.clipper_idr.bed
```

Here we essentially have two comparisons defined for us (details on how to define comparisons [here](#comparing-different-search-results)):

1. compare the two peak calling methods `clipper_idr`, `dewseq_w100_s5` based on common RBP ID `PUM1` and condition `k562_eclip`
2. compare the two conditions `hepg2_eclip`, `k562_eclip` based on common RBP ID `RBFOX2` and peak calling method `clipper_idr`

We thus first run `rbpbench batch` to search for motifs in these datasets:

```
rbpbench batch --bed batch_compare_test.batch_in.txt --genome hg38.fa --ext 10 --out test_batch_out
```

Then we simply provide the batch search output folder to `rbpbench compare` (multiple folders can be supplied as well), 
and `rbpbench compare` will find all compatible combinations in these folders and do the comparisons via:

```
rbpbench compare --in test_batch_out --out test_compare_out
```

Each comparison (two in this example) gets its own section in the output HTML report file `test_compare_out/report.rbpbench_compare.html`. 
For each comparison, a comparison statistics table and a Venn diagram is created. The table has the following format:

| Column name | Description |
|:--------------:|:--------------:|
| Method/Data ID | Method/Data ID that gets compared (typically peak calling method or condition) |
| # regions | Number of input regions used for motif search |
| # motif hits | Number of unique motif hits in input regions (removed double counts) |
| % regions with motifs | Percentage of input regions with motif hits |
| % motif nucleotides | Percentage of unique motif nucleotides over effective input region size (overlapping regions merged) |
| # motif hits per 1000 nt | Number of motif hits over 1000 nt of called input region size (overlapping regions NOT merged) |
| Motif centrality O/E | Mean normalized distance of the motif hits to their region centers, over its expectation under uniform hit placement inside the same regions (95% CI in brackets) |
| Centrality p-value | P-value of the O/E ratio deviating from 1 (region-level cluster delta method) |

This information sums up the performance of the peak calling method, using the motif hit statistics
as performance metrics. More infos on motif hit statistics can be found [here](#handling-genomic-overlaps) (on unique hits) and [here](#hit-statistics-table-files) (on motif hit statistics). For the `PUM1` comparison:, we get the following table:

| Method ID | # regions | # motif hits | % regions with motifs | % motif nucleotides | # motif hits per 1000 nt |
|:--------------:|:--------------:|:--------------:|:--------------:|:--------------:|:--------------:|
| clipper_idr | 2661 | 438 | 12.33 | 1.52 | 2.04 |
| dewseq_w100_s5 | 1583 | 664 | 23.88 | 1.65 | 2.31 |

Note that the number of hits (in `rbpbench search`, `rbpbench batch ` etc.) is influenced by various search parameters, 
e.g., the input region extension (here `--ext 10`), or the motif hit threshold (for FIMO sequence motif search change via `--fimo-pval`). 
Longer input regions and more relaxed thresholds naturally lead to more motifs hits, and thus can change the comparison results, 
although the basic trends typically remain similar. 
In this example, we can see that for the PUM1 dataset, 23.88% of DEWSeq peak regions contain >= 1 PUM1 motif hit (CLIPper IDR 12.33%). We can also see that the number of motif hits over 1,000 nt called peak region size is higher for DEWSeq (2.31 vs. 2.04).

Note that `% regions with motifs` depends on region length: longer regions more often contain a motif hit, 
so a peak caller reporting wider regions scores higher on it without placing its regions any better. 
`% motif nucleotides` and `# motif hits per 1000 nt` are length-normalized and therefore the metrics to rank on 
when the compared methods report differently sized regions.

The `Motif centrality O/E` column adds a complementary, *positional* view that none of the hit count metrics capture: 
it asks where inside its region each motif hit sits, relative to uniform placement inside that same region 
(correcting for the edge effect that longer motifs cannot be placed near region ends). 
An O/E below 1 means the hits sit closer to the region centers than expected, i.e. the peak caller places its regions 
on the motifs; above 1 means the hits are pushed towards the region ends, i.e. the regions sit next to the motifs rather than on them. 
Because it is a ratio against each dataset's own regions, it does not depend on region length or region number at all, 
which makes it the most directly comparable statistic between peak callers. 
Each comparison additionally gets a motif hit position profile plot (observed vs. uniform expectation, one panel per compared method or dataset).

As for second comparison (RBP ID: `RBFOX2`, peak calling method: `clipper_idr`, comparing conditions / cell types HepG2 + K562), we get this table:

| Data ID | # regions | # motif hits | % regions with motifs | % motif nucleotides | # motif hits per 1000 nt |
|:--------------:|:--------------:|:--------------:|:--------------:|:--------------:|:--------------:|
| hepg2_eclip | 7477 | 7118 | 41.25 | 3.26 | 10.44 |
| k562_eclip | 3525 | 2768 | 32.94 | 2.55 | 8.27 |

We can see that the eCLIP data from the HepG2 cell type in general contains more 
motif hits (absolute and percentage-wise), 
which can hint at the quality of the experimental data.

As any given genomic motif hit can either be found only by one method, or be identified by any set (>=2) of methods, it makes sense to visualize this information as a Venn diagram.
For the two comparisons, the produced Venn diagrams looks like this:

<img src="docs/compare.ex1.1.png" width="700" />

**Fig. 9**: Venn diagrams produced by `rbpbench compare`.
**a:** Comparing motif hit overlap between peak calling methods `clipper_idr` and `dewseq_w100_s5` (PUM1 K562 ECLIP).
**b:** Comparing motif hit overlap between conditions `hepg2_eclip` and `k562_eclip` (i.e., RBFOX2 eCLIP in two different cell types HepG2, K562).
Motif hit numbers and percentages of total motif hits are shown for each Venn diagram area (method exclusive and intersection).

We can see that for the peak calling comparison (**Fig. 9a**), 31% of each method's unique motif hits overlap. 
In the second comparison (**Fig. 9b**, comparing cell types), we get an even lower overlap of 15%.
Both of these are valuable insights, which help us to better understand and interpret the data.

**Combined comparison summary.** If the same method IDs (or the same data IDs) are compared for several combinations 
(e.g. `clipper_idr` vs. `dewseq_w100_s5` for several RBPs), the report ends with a combined summary for each such group 
(>= 2 combinations). Its table lists, for each method / data ID, the median over combinations of the comparison metrics 
(# motif hits per 1000 nt, % regions with motifs, % motif nucleotides), in how many combinations the ID has the highest value ("wins"), 
and the median percentage of its motif hits that are also found for the other ID(s) (from the Venn diagrams). 
With >= 6 combinations, a paired test over combinations is added (Wilcoxon signed-rank test for 2 IDs, Friedman test for >= 3 IDs). 
With fewer combinations, no test is done (e.g. the Wilcoxon signed-rank test cannot reach p < 0.05 with < 6 pairs), so compare the win counts instead. 
A plot shows the per-combination values (one line per combination, one panel per metric), so it is easy to see whether one ID is 
consistently better. Lines are colored by the ID with the highest value. 
Note that `# motif hits per 1000 nt` is normalized for region number and length, and is therefore the most suitable metric for ranking, 
while `% regions with motifs` increases with region length. 
For example, comparing CLIPper IDR and DEWSeq peaks of PUM1, PUM2 and QKI (K562 eCLIP), DEWSeq peaks more often contain a motif 
(3 of 3 RBPs), but CLIPper IDR peaks have a higher motif hit density for PUM2 and QKI (hits per 1000 nt: 16.1 vs. 9.2, 11.2 vs. 6.5), 
i.e., the larger fraction of DEWSeq regions with motifs comes from longer regions. 
Per-combination values are stored in `combined_comparison_stats.rbpbench_compare.tsv`.



### Single motif enrichment and co-occurrences

#### ENMO mode

To get enrichment and co-occurrence statistics on single motif level, we can use `rbpbench enmo` and `rbpbench nemo`.
The difference is that `rbpbench enmo` checks for enriched motifs in the input regions, while 
`rbpbench nemo` checks for neighboring motifs in the input regions, including differential up- and downstream motif analysis. 
This makes `rbpbench nemo` especially well suited for analysing e.g. motif hit regions that were obtained from one of the 
other search modes, which optionally can be included or excluded in the motif search space. 
To check for enriched motifs and their co-occurrences in a set of input regions on a single motif level using `rbpbench enmo`:


```
rbpbench enmo --in eclip_clipper_idr/PUM2_K562_IDR_peaks.bed --genome hg38.fa --gtf Homo_sapiens.GRCh38.112.gtf.gz --out test_enmo_pum2_out --rbps ALL --ext 10 --min-motif-dist 10 --motif-sim-thr 2
```
Note that only the enriched motifs (passing the set p-value threshold `--enmo-pval-thr`) are reported and 
then included in the following co-occurrence analysis. Also note that reported p-values can differ between 
runs (due to sampling in background set generation, to keep results same set a `--random-seed`). **Fig. 10** shows 
the generated visualizations:

<img src="docs/enmo.ex1.1.png" width="800" />

**Fig. 10**: Example visualizations and statistics produced by `rbpbench enmo`.
**a:** Motif enrichment statistics, showing significantly enriched motifs in input regions.
**b:** Single motif co-occurrences heat map, showing significant co-occurrences between enriched motifs. 
**c:** Sequence motif similarity vs significance PCA plot. 
**d:** Sequence 5-mer percentages in the input and background dataset. 

As we can see in **Fig. 10a** (top 10 enriched motifs), the PUM2 motifs (+ one highly similar PUM1 motif) 
are the most enriched motifs in the input dataset, as expected. **Fig. 10b** shows the co-occurrence 
heat map for the enriched motifs. Note that we can further control what motifs are reported as significant here 
by additional parameters, most importantly `--cooc-pval-thr`, `--min-motif-dist`, and `--motif-sim-thr`.
The first is simply the p-value threshold (by default Benjamini-Hochberg corrected, change via `--cooc-pval-mode`), 
while `--min-motif-dist` is the median minimum motif distance between the pair of motifs in all input regions containing both, 
and `--motif-sim-thr` is the maximum motif pair similarity (by default calculated using TOMTOM, only for sequence motifs; `--motif-sim-mode 2` compares motifs of all types by their hit overlaps). The later two thus allow 
us to e.g. focus on motif pairs that are on average not too close to each other, and are also not too similar 
to each other. Note that for pairs that do not meet the set thresholds, their hover box in the heat map informs 
about the reason for filtering out the pair. **Fig. 10c** plots the motifs arranged by their similarity and 
colored by their significance, allowing us to identify groups of motifs with similar motif contents.
**Fig. 10d** compares the k-mer (here 5-mer) distribution between the input and the generated background regions.
Here we can also see that 5-mers similar to the PUM2 motifs appear more frequently in the input regions.
Generation of the background regions can be controlled with various parameters (see `rbpbench enmo -h` or 
[below](#input-region-motif-enrichment-statistics) for more details).


#### NEMO mode

To do motif enrichment analysis on regions neighboring the input regions (ideally short motif regions or single 
positions of interest), we can use `rbpbench nemo`.
By default, motif hits overlapping the input regions are not included in the analysis (change with `--allow-overlaps`).
Otherwise, available arguments are very much the same as for `rbpbench enmo`.
In this example, we will use the mRNA region end positions, and look at the adjacent up- and downstream regions. 
To get these, we will use some helper scripts that come bundled with RBPBench (details on available helper scripts [here](#helper-scripts)):

```
gtf_extract_mpt_region_bed.py --gtf Homo_sapiens.GRCh38.112.gtf.gz --out mrna_regions_hg38_out --mrna-only
bed_print_last_n_pos.py --in mrna_regions_hg38_out/mpt_regions.bed --ext 1 > mrna_region_end_pos.bed
```

Now let's run `rbpbench nemo` with an up- and downstream extension of `--ext 40` to the supplied mRNA end positions. Furthermore, we allow overlaps and restrict search to RBPs with annotated functions in 3' end processing (TEP), RNA stability & decay (RSD), and translation regulation (TR) (91 RBPs):

```
rbpbench nemo --in mrna_region_end_pos.bed --genome hg38.fa --gtf Homo_sapiens.GRCh38.112.gtf.gz --out test_nemo_mrna_ends_out --rbps ALL --ext 40 --min-motif-dist 10 --motif-sim-thr 2 --allow-overlaps --functions TEP RSD TR
```

**Fig. 11** shows us the resulting neighboring motif enrichment statistics table (only top 10 enriched motifs shown):

<img src="docs/nemo.ex1.1.png" width="800" />

**Fig. 11**: Neighboring motif enrichment statistics table (top 10 results) produced by `rbpbench nemo`.

We can see that the table is slightly expanded compared to the `rbpbench enmo` table. I.e., we now have additional 
info on whether motif hits tend to occur more in up- or downstream regions relative to the input regions (signified by 
Wilcoxon rank-sum test p-value, as well as a motif distance plot showing the distribution of motif hit center locations relative to the centered input regions).
A low test p-value in this table means that there is a preference for either up- or downstream binding (two-sided test).
The top enriched motifs are the motifs essentially describing the polyadenylation signal sequence (AATAAA), which is known 
to often occur near 3'UTR ends. This preference we can also nicely see in the motif distance plots (plus it is significant w.r.t. test p-value).
Looking at the regions downstream the annotated mRNA ends, we see a preference of T and GT-rich motifs (which continues as we would go beyond 
the top 10). These GT-rich (or actually GU-rich in RNA) elements (GREs) are too known to frequently occur at transcript ends, 
namely downstream the polyadenylation signal. Both elements have well known roles in the regulation of mRNA stability and degradation. 
The different up- and downstream sequence preferences can also be seen in the sequence motif similarities vs direction PCA plot (**Fig. 12**):

<img src="docs/nemo.ex2.1.png" width="500" />

**Fig. 12**: Sequence motif similarity vs direction PCA plot produced by `rbpbench nemo`.

This plot again shows us the motifs arranged by their similarity, but this time colored by the up- or downstream 
direction preference (e.g., the more negative the higher the upstream preference). As an example for a significant 
downstream preference, the hover box shows CSTF2_2 motif (from CSTF2 protein). CSTF2 is known to be a member of 
the cleavage stimulation factor (CSTF) complex, which recognizes GU-rich elements at mRNA ends and is involved 
in the 3' end cleavage and polyadenylation of pre-mRNAs.

To test the up- or downstream preference, `rbpbench nemo` compares the numbers of up- and downstream motif hits in the input context regions 
with the numbers in the background context regions (Fisher's exact test, two-sided, BH-corrected over motifs, table columns **up/down log2 OR** and **up/down q-value**, 
hover over the log2 odds ratio to see the hit counts). Positive log2 odds ratios mean that input hits are located upstream more often than background hits, 
negative ones downstream. Comparing to the background takes into account different up- and downstream context sizes (e.g. asymmetric `--ext`, or context regions 
clipped at transcript ends) and composition. Motif hits within the same region are not fully independent, so the q-values should be taken as a guide. 
The Wilcoxon rank-sum test p-value (comparing the per-position hit counts of up- and downstream context, input only, uncorrected) is still reported. 
In addition, the table lists the median absolute distance of motif hits to the site centers in input and background context regions (descriptive only), 
where a smaller input value means that the motif hits are located closer to the input sites. Negative average distances mean upstream, positive ones downstream. 
E.g., for RBFOX2 eCLIP peaks (K562, `--rbps ALL`, `--ext 30`), RBFOX2_2 (UGCAUG) had 357 upstream and 191 downstream hits in the input context regions, 
vs 107 and 102 in the background (up/down log2 odds ratio 0.83, q = 0.0038), with a median absolute distance of 45 vs 51 nt. 
The input context regions were also much more GC-rich than the background (mean GC content 55.5% vs 44.0%), and while RBFOX2_2 stayed strongly enriched 
after GC adjustment (log2 odds ratio 2.39 vs 2.53 adjusted), the enrichment of G-rich motifs was roughly halved (e.g. GTF2F1_1: 2.20 vs 1.04), 
and 34 of 111 significant motifs had a GC-adjusted CMH q-value > 0.05.


### Visualizing global motif preferences

#### Motif preferences in spliced full transcripts

To visualize motif preferences on a transcriptome-wide scale, e.g. for all mRNAs, we can use `rbpbench searchlongrna`.
This mode allows us to find motifs specifically on spliced full transcripts (similar to `rbpbench searchrna` on 
spliced transcript regions, description of all available modes [here](#program-modes)). For this first example, 
we again use the polyadenylation signal sequence, which we can provide as regex (`--regex AATAAA`), or by defining 
the sequence motif from the example [above](#nemo-mode). As sequence motif search with FIMO is faster than regex search,
we will use the `CSTF2_1` motif:

```
rbpbench searchlongrna --genome hg38.fa --gtf Homo_sapiens.GRCh38.112.gtf.gz --out test_searchlongrna_mrna_pas_out --rbps ALL --motif-db 11 --motifs CSTF2_1 --mrna-only
```

The resulting motif hit coverage profile for `CSTF2_1` (AATAAA) over all mRNAs is shown in **Fig. 13**:


<img src="docs/searchlongrna.ex1.1.png" width="750" />

**Fig. 13**: mRNA region motif hit coverage profile for motif `CSTF2_1`, produced by `rbpbench searchlongrna`.
Number of mRNAs used for plotting: 20,476 mRNAs. Median lengths of mRNA regions: 5'UTR = 127.0, CDS = 1215.0, 3'UTR = 914.0.

By default, all annotated mRNAs are used from the provided GTF file. However, we can also restrict the set of used mRNAs (by supplying our own transcript IDs list via `--tr-list`). Note that we need to specify `--mrna-only`, otherwise we will not get the coverage profile plot. The mode is still useful though, 
as one can filter the resulting motif hits BED file e.g. by `3'UTR`, to obtain only 3'UTR hits, and use these hit regions as input to `rbpbench searchrna` (transcript region search), or any of the single motif enrichment modes (`rbpbench enmo`, `rbpbench nemo`). As expected, we can clearly make out the strong prevalence of the AATAAA sequence at the end of 3'UTRs. In addition, we can see a smaller peak at the 3'UTR start, which is due to the partial match with the stop codon UAA (i.e., TAA). Note that RBPBench includes the stop codon in the CDS, and assigns motif hits to mRNA regions by their center position, so AATAAA hits overlapping a TAA stop codon end up in the first 3'UTR positions.

As an alternative example, let's use DDX3X which can be seen in **Fig. 8d** (if we would hover over its data point) 
as predominantly 5'UTR binding (followed by CDS). This trend in **Fig. 8d** is based on the DDX3X eCLIP region coverage, but we can also check whether this is true for its motifs:

```
rbpbench searchlongrna --genome hg38.fa --gtf Homo_sapiens.GRCh38.112.gtf.gz --out test_searchlongrna_mrna_ddx3x_out --rbps DDX3X --mrna-only --motif-db 2
```

<img src="docs/searchlongrna.ex2.1.png" width="750" />

**Fig. 14**: mRNA region motif hit coverage profiles for all DDX3X motifs, produced by `rbpbench searchlongrna`.

We can see that the DDX3X motifs are also found predominantly in 5'UTRs, as well as decreasingly in frequency along the CDS. Since we have more than one motif for DDX3X (i.e., two: `DDX3X_1`, `DDX3X_2`), profiles are plotted for each motif and then also the sum of profiles for the RBP in total. Furthermore, the motif hit coverage profile fits to what is known about DDX3X, namely that it is an RNA helicase involved e.g. in translation initiation. **Fig. 15** shows the two motifs:


<img src="docs/searchlongrna.ex2.2.png" width="600" />

**Fig. 15**: DDX3X database motifs together with hit statistics for matched sequences and literature references, produced by `rbpbench searchlongrna`.

We can see that the motifs (identified from eCLIP data), show a preference for GC-rich sequences, underlining DDX3X's role as an RNA helicase resolving RNA structure.

#### Motif hit densities and composition-corrected statistics

Raw motif hit counts and coverage profiles are strongly influenced by region lengths and sequence composition: 
3'UTRs and CDS are much longer than 5'UTRs, 5'UTRs are GC-rich (~63% GC over all MPT mRNAs), 
and 3'UTRs are AU-rich (~42% GC). GC-rich motifs (like the DDX3X motifs) are therefore expected to 
occur more often in 5'UTRs, and AU-rich motifs (e.g. PUM2, ELAVL1) more often in 3'UTRs, 
even without any biological preference. 
To account for this, `rbpbench searchlongrna --mrna-only` reports for each RBP (all motifs combined) and motif:

- **Region hit densities**: motif hits per 1,000 nt of 5'UTR, CDS, and 3'UTR sequence (plus whole mRNA), with 95% confidence intervals and percentage of mRNAs with hits (plot + table in the HTML report, all motifs in `region_hit_density_stats.tsv`). Confidence intervals treat transcripts as independent units (delta method on transcript-level hit counts), i.e., the variation of motif hit counts between transcripts is taken into account (results agree with transcript bootstrapping).
- **Region rate ratios**: density ratios between regions (3'UTR vs CDS, 5'UTR vs CDS, 3'UTR vs 5'UTR) with 95% CI and Benjamini-Hochberg corrected p-values (`mrna_region_rate_ratios.tsv`).
- **mRNA landmark profiles**: motif hit densities (hits / kb, normalized by the number of mRNA nucleotides covering each bin) around the start codon, stop codon, and transcript 3' end (window `--mrna-lm-ext`, default ±300 nt, bin size `--mrna-lm-bin`, default 10 nt, `mrna_landmark_profiles.tsv`).
- The motif hit statistics table additionally includes hits / kb, % transcripts with hits, and hits / kb per mRNA region.

Optionally (`--bg-shuffle <n>`), RBPBench also searches `n` shuffled copies of each mRNA region sequence 
(5'UTR, CDS, and 3'UTR shuffled separately, preserving dinucleotide frequencies by default, `--bg-shuffle-k`) 
to obtain the motif hit densities expected from sequence composition alone. This adds expected densities and 
observed / expected ratios (O/E, with 95% CI and corrected p-values) to the tables, expected profiles to the plots, 
and composition-corrected region rate ratios (ratio of the regions' O/E values). Note that shuffling destroys 
the codon structure, so CDS expected values also reflect codon constraints (e.g., motifs containing stop codons 
are depleted in real CDS). Searching the shuffled sequences roughly doubles the motif search time 
(e.g., 67 sec instead of 42 sec for PUM2 + DDX3X on all 20,476 MPT mRNAs with `--bg-shuffle 1`). 
For the DDX3X motif of the default database (`DDX3X_2`) on all mRNAs (`--rbps DDX3X --mrna-only --bg-shuffle 1`):

| Region | Hits / kb (95% CI) | Expected hits / kb | O/E (95% CI) |
| :-: | :-: | :-: | :-: |
| 5'UTR | 3.17 (3.07&ndash;3.27) | 1.25 | 2.53 (2.43&ndash;2.63) |
| CDS | 0.91 (0.90&ndash;0.93) | 0.51 | 1.78 (1.74&ndash;1.82) |
| 3'UTR | 0.37 (0.36&ndash;0.38) | 0.26 | 1.45 (1.41&ndash;1.49) |

The raw 5'UTR vs CDS rate ratio is 3.47 (3.34&ndash;3.60), i.e., 3.5 times more DDX3X motif hits per nt in 5'UTRs than in CDS. 
Corrected for composition, the ratio drops to 1.42 (1.36&ndash;1.49): most of the 5'UTR preference is explained by the GC-rich 
5'UTR sequence, but a significant preference remains. In contrast, for PUM2 motifs the composition-corrected 3'UTR vs CDS ratio is 
1.31 (1.27&ndash;1.34), compared to a raw ratio of 4.11 (4.00&ndash;4.21). 
For the `CSTF2_1` (AATAAA) example above, the landmark profile shows a ~45-fold higher hit density than expected (~30 vs 0.66 hits / kb) 
10&ndash;30 nt upstream of the transcript 3' end. 
By default, occupancy profiles pool motif hits over all mRNAs, so long regions (e.g. long 3'UTRs) contribute more hits. 
To weight each mRNA equally, set `--mrna-profile-mode 2` (mean per-transcript hit density). 

Note that all statistics refer to the searched transcripts: by default, the most prominent transcript of each gene, 
independent of its expression. For cell-type specific analyses, provide the expressed transcripts via `--tr-list`. 
To test whether motifs are enriched in specific transcripts (rather than regions), see `rbpbench sponge`.


#### Motif preferences in long genomic regions

To get motif hits for and look at motif preferences (GTF file needed) in long genomic regions (e.g., whole gene regions), 
we can utilize `rbpbench searchlong`. 
Besides visualizing the genomic region annotations for motif hits on the defined genomic regions, it also visualizes the normalized 
annotations. This means that the motif hit counts are normalized by the annotation region lengths found in the input regions. 
In other words, annotation counts are normalized depending on how much the annotation covers the input regions. This removes 
annotation region length biases introduced in long genomic input regions and can give a better idea of motif prevalences 
(given a reasonably large input size/number) in certain genomic regions (e.g., the motif tends to occur more often in introns, 3'UTR etc.).
Suppose we want to visualize this for two genomic regions (PUM2 + PCAT-1 transcript regions, introns included), together having a region length of 
837,078 nt:

```
cat tr_list.txt
ENST00000361078
ENST00000645463
```

Let's use these regions to find motifs, again for DDX3X as in the above **Fig. 13** + **Fig. 14** example, and visualize both annotations with `rbpbench searchlong`:
```
rbpbench searchlong --in tr_list.txt --genome hg38.fa --gtf Homo_sapiens.GRCh38.112.gtf.gz --rbps DDX3X --out searchlong_test_ddx3x_out
```

The resulting visualizations (stored in `searchlong_test_ddx3x_out/motif_plots.rbpbench_searchlong.html`) look the following:

<img src="docs/searchlong.ex1.1.png" width="700" />

**Fig. 16**: Genomic region annotations for DDX3X motif hits (standard vs normalized), produced by `rbpbench searchlong`. 
**a:** Genomic region annotations (standard, i.e., not normalized by annotation region lengths found in the input regions).
**b:** Genomic region annotations (normalized by annotation region lengths found in the input regions, shown as stacked bars in earlier RBPBench versions).

We can see that almost all DDX3X motif hits are located in intron regions (**Fig. 16a**). 
However, this does not tell us much about the prevalence of the motifs in certain regions, as the length of 
intron annotations is much longer than the length of exon annotations in the input regions.
For this we can look at the normalized annotations (**Fig. 16b**): now we can clearly see that the DDX3X 
motifs have a strong prevalence in 5'UTR regions, in agreement with the **Fig. 14** results.

#### searchlong motif hit density statistics

With `--gtf`, `rbpbench searchlong` reports the normalized annotation counts as motif hit densities 
(motif hits per 1,000 nt of each annotation in the searched regions, overlapping input regions merged, 
motif hit center position defines the annotation). For each RBP, the HTML report contains:

- **Annotation density plot + table**: hits / kb per annotation (5'UTR, CDS, 3'UTR, lncRNA, intron, unassigned genic, intergenic, ...) with 95% confidence intervals and the percentage of regions with hits (all annotations and motifs in `annotation_hit_density_stats.tsv`). Bars share a common baseline, so densities of all annotations and motifs can be compared directly. Confidence intervals treat the searched regions (e.g., genes) as independent units (delta method on region-level hit counts), since motif hits are strongly clustered by gene: in a test with 300 genes, intronic PUM2 CIs were ~8 times wider than simple Poisson CIs. CIs and p-values are only reported if &ge; 5 regions contain the annotation, so for the two-region example above, only densities are given.
- **Annotation rate ratios** relative to CDS (or intron if there is no CDS), with 95% CI and corrected p-values (`annotation_rate_ratios.tsv`).
- **Intron class densities**: first intron vs other introns, and intron length classes (&lt; 1 kb, 1&ndash;10 kb, &gt; 10 kb) (`intron_class_hit_density_stats.tsv`).
- **Landmark profiles**: hits / kb at the region 5' and 3' ends and around 5' and 3' splice sites of the selected transcripts (window `--lm-ext`, default &plusmn;300 nt, bin size `--lm-bin`, default 10 nt, `landmark_profiles.tsv`). E.g., for QKI motifs, a peak ~25 nt upstream of 3' splice sites (branch point region) becomes visible.
- The motif hit statistics table additionally includes hits / kb, % regions with hits, and hits / kb per main annotation.

As for `rbpbench searchlongrna`, densities are not corrected for sequence composition by default. Introns and 3'UTRs are AU-rich, 
while 5'UTRs and CDS are GC-rich, so GC-rich motifs are expected to be denser in exons, and AU-rich motifs in introns and 3'UTRs. 
Optionally, `--bg-shuffle <n>` searches `n` shuffled copies of each searched region, with each annotation segment (exon parts, introns, intergenic parts) 
shuffled separately (dinucleotide frequencies preserved by default, `--bg-shuffle-k`). This adds expected densities, O/E ratios, 
composition-corrected rate ratios, and expected landmark profiles. In a test with 300 randomly selected genes (17.3 Mb, PUM2, DDX3X, QKI), 
DDX3X motif hits were 7.7 times denser in 5'UTRs than in introns (2.88 vs 0.38 hits / kb), but O/E values were similar (2.34 vs 1.52), 
i.e., the 5'UTR preference is mostly explained by sequence composition. QKI motifs were depleted relative to the shuffled sequences in introns 
and 3'UTRs (O/E 0.77 and 0.64). Searching the shuffled copies increased the run time from 33 to 42 sec in this test. 
To test for motif enrichment in specific regions (e.g. genes) rather than annotations, see `rbpbench sponge`.


#### searchrna site statistics

`rbpbench searchrna` reports statistics on where the input transcript sites (e.g. CLIP-seq peaks mapped to transcripts) are located, 
and on the motif content of the sites. All motif statistics are on RBP level (all motifs of an RBP combined), for single-motif 
enrichment statistics use `rbpbench enmo`. Site positions are defined by the site center. The HTML report contains:

- **Site density per transcript region**: sites / kb per 5'UTR, CDS, 3'UTR, and ncRNA biotype of the bound transcripts (transcripts with &ge; 1 site), with 95% CIs (transcript-level delta method), and O/E ratios against uniform site placement on the same transcripts (50 random placements per site, same length). Rate ratios compare mRNA regions on the same transcripts (`site_region_density_stats.tsv`, `site_region_rate_ratios.tsv`). Since densities are calculated on bound transcripts only, short ncRNAs (e.g. miRNAs) get high densities by construction, and their O/E is 1 by construction (one region per transcript).
- **mRNA metagene and landmark profiles**: site center distribution along scaled 5'UTR, CDS, 3'UTR, and site densities around start codon, stop codon, and transcript 3' end (`--mrna-lm-ext`, `--mrna-lm-bin`, `site_landmark_profiles.tsv`), with expected profiles under uniform placement.
- **RBP motif enrichment in sites vs background**: % sites with motif hits and hits / kb compared to matched background windows (same transcript, same length, window center in the same region type, no overlap with sites, `--site-bg-mode 1`), or to k-mer shuffled site sequences (`--site-bg-mode 2`, `--site-bg-k`). O/E ratios with CIs from site-level delta method (`site_motif_enrichment_stats.tsv`).
- **Site score vs motif presence**: Wilcoxon rank-sum test of site scores (BED column 5 by default) between sites with and without motif hits, plus a site length-stratified version (van Elteren test over up to 5 length quantile strata, pooled within-stratum effect size). Longer sites contain more motif hits, and site length is often correlated with the site score, so the plain test can be biased. E.g., for ELAVL1 eCLIP peaks (K562, 3,299 sites on transcripts), motif sites were longer (median 73 vs 48 nt), and length was negatively correlated with the peak score (Spearman -0.14). The plain test showed no effect (p = 0.79, effect size 0.49), the length-stratified test a significant one (p = 0.0099, effect size 0.53). The length-stratified test is skipped if (almost) all sites have the same length (`site_score_motif_stats.tsv`). The test p-values also go to `rbp_hit_stats.tsv`.
- **Motif position within sites**: are motif hits closer to the site centers than expected under uniform placement inside the same sites? The normalized hit center distance to the site center is compared with its expectation given site and hit length, which accounts for the edge effect (`site_motif_centrality_stats.tsv`). E.g., for PUM2 eCLIP sites, PUM2 motif hits were more central than expected (O/E 0.90, 95% CI 0.89&ndash;0.92).
- **Motif hit rates per site region**: % sites with motif hits (Wilson CI) and hits / kb site sequence (length-adjusted) per site region (5'UTR, CDS, 3'UTR, ncRNA), chi-square test across regions (`site_region_motif_rates.tsv`). This replaces the region annotation counts plot.
- **Site scores per region**: score distributions per site region with Kruskal-Wallis test (`site_region_score_stats.tsv`).

The site statistics can be disabled via `--disable-site-stats`. For 5,058 PUM2 eCLIP sites and 4 RBPs, they added about 1 sec to the run time (42 vs 43 sec), 
(the background windows are searched for motifs as well).




### Additional modes


#### Plot nucleotide distribution at genomic positions

We can use `rbpbench dist` to plot the nucleotide distribution at genomic positions.
This can be used e.g. to check for potential nucleotide biases at CLIP-seq crosslink positions.

For illustration, we extract genomic stop codon positions from our ENSEMBL GTF file using 
the [helper script](#helper-scripts) `gtf_extract_tr_feat_bed.py`, 
and run `rbpbench dist` on the obtained stop codon regions BED file:

```
gtf_extract_tr_feat_bed.py --feat stop_codon --gtf Homo_sapiens.GRCh38.112.gtf.gz --out stop_codons.Homo_sapiens.GRCh38.112.bed --uniq-reg
rbpbench dist --in stop_codons.Homo_sapiens.GRCh38.112.bed --genome hg38.fa --out test_dist_out --ext 5
```

By default the upstream start position of the genomic input regions is used as 
position zero in the plot (change with `--cp-mode` option). The amount of up- and 
downstream context added is defined by `--ext`. 
The generated plot (`test_dist_out/nt_dist_zero_pos.png`) looks the following:

<img src="docs/dist.ext1.1.png" alt="Nucleotide distribution at stop codons"
	title="Nucleotide distribution at stop codons" width="500" />

**Fig. 17:** Nucleotide distribution (position probability matrix) at genomic stop codon positions (human transcript annotations, ENSEMBL GRCh38 release 112).

We can clearly identify the known stop codon triplet sequences (in DNA: TAA, TAG, TGA), starting 
at position 0.



#### Comparing conservation scores between two sets of genomic sites

It can be informative to compare the conservation scores of two sets of genomic sites.
`rbpbench con` allows us to do this, supporting both phastCons and phyloP conservation scores 
for the comparison. Two sets of genomic sites in BED format have to be provided 
(input sites via `--in`, control sites via `--ctrl-in`).
For each genomic site, several per-site measures are computed from the single position scores (NaN positions excluded): 
mean score, maximum score, fraction of conserved positions (phastCons >= `--phastcons-thr`, phyloP >= `--phylop-thr`), 
and fraction of accelerated positions (phyloP <= -`--phylop-thr`). The measure shown in the distribution plots is set via `--con-stat`, 
but all measures are tested and reported. If input and control sites have identical site IDs (BED column 4, e.g. control sites obtained by shifting input sites), 
they are treated as paired and compared via Wilcoxon signed-rank test, otherwise via Wilcoxon rank-sum test (set via `--pair-mode`). 
By default, a low p-value indicates that input sites have significantly higher conservation scores (`--wrs-mode 2`: lower, `--wrs-mode 3`: two-sided). 
In addition to the p-value, an effect size (explained [here](#input-region-score-motif-enrichment-statistics)) and a median-based location shift with bootstrap 95% confidence interval are reported (`con_test_stats.tsv`). 
Positional conservation profiles (mean score at each position relative to the site centers, +- `--profile-ext` nt, strand-aware) show where conservation differences occur. 
Since conservation strongly depends on genomic context, control sites should ideally come from similar genomic regions as the input sites. 
If `--gtf` is provided, input and control sites are annotated (most prominent transcript per gene, or `--tr-list` transcripts), 
and the report shows the annotation composition of both sets, warning if they differ substantially. 
The report also warns if the median site lengths differ by more than 1.5-fold (use `--center-ext` to compare fixed-size windows around site centers). 
This mode can thus be used e.g. to compare different sets of motif hit regions, 
or sets from different peak callers. An HTML report is produced to summarize and visually inspect the results.

Compatible phastCons and phyloP conservation score files (.bigWig format) can be downloaded from the UCSC, 
e.g. using the conservation scores obtained from alignments of 99 vertebrate genomes to the human genome:

```
wget https://hgdownload.cse.ucsc.edu/goldenpath/hg38/phyloP100way/hg38.phyloP100way.bw
wget https://hgdownload.cse.ucsc.edu/goldenpath/hg38/phastCons100way/hg38.phastCons100way.bw
```

Note that `rbpbench con` also works with just a phastCons or a phyloP file as input.

As an example, we can again use the mRNA region end positions as input sites (`mrna_region_end_pos.bed` from the example [above](#nemo-mode)), 
and for the control sites we can shift the end positions downstream by 50 nt:

```
bed_shift_regions.py --in mrna_region_end_pos.bed --num 50 > mrna_region_end_pos.50ds_shift.bed
```

This should result in a drop in conservation scores in the control sites. 
Since input and control sites share their site IDs, they are compared as pairs (Wilcoxon signed-rank test). 
We can simply check this with the following example call:

```
rbpbench con --in mrna_region_end_pos.bed --ctrl-in mrna_region_end_pos.50ds_shift.bed --phylop hg38.phyloP100way.bw --phastcons hg38.phastCons100way.bw --out mrna_region_end_pos_con_sc_out
```

Inspecting the conservation score distribution plots in `mrna_region_end_pos_con_sc_out/report.rbpbench_con.html` confirms the assumption 
(p-values and effect sizes):


<img src="docs/con.ex1.png" alt="Conservation score distribution comparison"
  title="Conservation score distribution comparison" width="800" />

**Fig. 18:** Comparison of phastCons and phyloP conservation score distributions between input sites (mRNA region end positions) and control sites (mRNA region end positions shifted downstream by 50 nt). `p`: Wilcoxon rank-sum test p-value, `effect size`: common language effect size, i.e., probability that a randomly chosen input site has a higher score than a randomly chosen control site (explained [here](#input-region-score-motif-enrichment-statistics)).


#### Motif positions and optimal site extension

Motif search in genomic sites (e.g. CLIP-seq peak regions) is often done on slightly extended sites (`--ext` in `rbpbench search` / `batch`), 
since peak boundaries do not always contain the complete binding motifs. `rbpbench optex` helps to choose this extension 
for a given dataset: it shows where the motifs of an RBP tend to lie relative to the input sites, and recommends an up- and 
downstream extension. Input sites are extended by `--flank-ext` nt (default: 100) on both sides, and motifs are searched only once in these windows. 
Motifs can be specified via `--rbp-id` (all motifs of the RBP in the motif database), `--motif-ids`, `--regex`, `--user-meme`, or `--user-cm`. 
For example, to check the motif positions of PUM2 motifs in the PUM2 K562 eCLIP sites:

```
rbpbench optex --in eclip_clipper_idr/PUM2_K562_IDR_peaks.bed --genome hg38.fa --rbp-id PUM2 --out pum2_optex_out
```

The HTML report (`pum2_optex_out/report.rbpbench_optex.html`) contains:

- Motif hit position profiles relative to the site centers (or the site upstream / downstream ends, via `--anchor`): observed motif hit density vs. 
  expected density in dinucleotide-shuffled windows, plus log2 O/E, with 95% bootstrap confidence intervals (resampling sites). If several motifs are searched, 
  per-motif profiles are shown as well, since motifs of the same RBP can have different positional preferences.
- Extension curves: cumulative excess motif hits (observed - expected) gained by extending the sites upstream or downstream. 
  By default (`--ext-bg 1`), the expected hits come from the motif hit rate in the distal half of the flanks, i.e., the local genomic background 
  (this accounts for motif-rich contexts like 3'UTRs; `--ext-bg 2` uses shuffled windows instead). The recommended extension is the smallest extension 
  capturing 90% (`--ext-frac`) of the maximum flank excess, reported with a bootstrap 95% confidence interval and a bootstrap p-value (set to 0 if p > `--ext-pval`).
- Motif statistics (observed / expected hits inside sites and in flanks, recommended extensions per motif), and the dependence of motif hits 
  on the site scores (`--bed-score-col`), without and with the recommended extension.

Flank positions overlapping other input sites (same strand) are excluded by default (disable via `--no-mask`), so that motifs of neighboring sites 
are not counted as flank motifs. Note that the recommendation is only meaningful if the selected motifs are enriched in the input sites 
(i.e., motifs of the RBP profiled in the dataset); otherwise the report warns about it. 
For the above PUM2 dataset (5,384 sites), PUM2 motifs are enriched around the site centers, with a shift towards the site upstream ends, 
and the recommended setting is `--ext 28,31` (95% CIs: 24-33 nt upstream, 19-38 nt downstream).
All statistics are also output as tables (`optex_recommendation.tsv`, `optex_profiles.tsv`, `optex_extension_curves.tsv`, `optex_motif_hits.tsv`).


#### Searching for sponge transcripts

To search for sponge transcripts (i.e., transcripts that serve as sponges for RBPs or miRNAs by harboring larger numbers of potential binding sites), we can use `rbpbench sponge`. Transcript sequences can be provided either as FASTA file, or else we can use the representative transcripts from all annotated genes (GTF + genome FASTA file needed). For example, to look for annotated transcripts with high match counts of the PUM2 consensus motif (Pumilio Response Element (PRE) of PUM2: UGUANAUA), we can run:

```
rbpbench sponge --regex 'TGTA[ACGT]ATA' --out test_sponge_search_gtf_out --genome hg38.fa --gtf Homo_sapiens.GRCh38.112.gtf.gz
```

For each transcript, `rbpbench sponge` reports the regex hit count, hits per kilo base (kb), and an expected hit count, which by default (`--bg-mode 1`) is the global hit rate (total hits / total length of all searched transcripts) times the transcript length. A one-sided p-value for observing at least the given hit count is then calculated from a negative binomial distribution (`--count-model 1`), with its dispersion estimated from the data. This accounts for hit counts varying more between transcripts than expected by chance. P-values are Benjamini-Hochberg corrected (`qval`), and transcripts are ranked by p-value (`--rank-by 1`). Contrary to ranking by hits per kb (`--rank-by 2`), this is not biased towards short transcripts (e.g. a 74 nt miRNA precursor with 2 hits has 27 hits per kb, but is not significant with q = 0.09), so no minimum transcript length needs to be set. The top 10 transcripts we get are the following:

| Transcript ID | Gene Name | Length | Hit Count | Hits per kb | Expected Hits | Fold Enrichment | q-value | % Repeat Hits | Max Window Hits | Transcript Biotype |
|:--------------:|:--------------:|:--------------:|:--------------:|:--------------:|:--------------:|:--------------:|:--------------:|:--------------:|:--------------:|:--------------:|
| ENST00000661959 | - | 4683 | 24 | 5.12 | 0.52 | 46.4 | 5.7e-14 | 100.0 | 8 | lncRNA |
| ENST00000446992 | DPP10-AS2 | 624 | 10 | 16.03 | 0.07 | 145.0 | 4.5e-11 | 10.0 | 7 | lncRNA |
| ENST00000411553 | HCG11 | 5696 | 16 | 2.81 | 0.63 | 25.4 | 8.5e-07 | 0.0 | 3 | lncRNA |
| ENST00000565493 | NORAD | 5401 | 15 | 2.78 | 0.60 | 25.1 | 1.8e-06 | 0.0 | 3 | lncRNA |
| ENST00000382440 | DAZ2 | 4065 | 12 | 2.95 | 0.45 | 26.7 | 1.2e-05 | 0.0 | 3 | protein_coding |
| ENST00000641352 | - | 4068 | 12 | 2.95 | 0.45 | 26.7 | 1.2e-05 | 0.0 | 2 | lncRNA |
| ENST00000407010 | CRPPA | 5742 | 13 | 2.26 | 0.63 | 20.5 | 6.1e-05 | 0.0 | 6 | protein_coding |
| ENST00000374865 | MRPL50 | 3336 | 10 | 3.00 | 0.37 | 27.1 | 7.5e-05 | 60.0 | 6 | protein_coding |
| ENST00000669865 | - | 2811 | 9 | 3.20 | 0.31 | 29.0 | 1.3e-04 | 0.0 | 7 | lncRNA |
| ENST00000619558 | - | 447 | 5 | 11.19 | 0.05 | 101.2 | 1.3e-04 | 60.0 | 5 | lncRNA |

It is known that NORAD, a highly conserved cytoplasmic lncRNA, can sequester PUMILIO proteins (PUM1 and PUM2) and modulate the expression of their target genes ([Lee et al. 2016](https://doi.org/10.1016/j.cell.2015.12.017)). This shows that a simple and fast search approach like this can be used to identify potential sponge transcripts for any given (RBP) motif of interest, which can then be further investigated. Note that the representative transcript of a gene can change between annotation versions: e.g. in GENCODE v50, the representative NORAD transcript is a short 870 nt isoform without PREs, so to include specific isoforms, provide them via `--tr-list`.

Several additional statistics help to judge the hits:

- **Repeat hits** (`rep_hits`, `perc_rep_hits`): if the genome FASTA (or `--fasta`) is soft-masked (repeat regions in lowercase, e.g. UCSC hg38.fa), hits with >= 50% (`--rep-min-frac`) of their nucleotides in repeat regions are counted as repeat hits. In the above example, all 24 hits of the top transcript are repeat-derived, i.e., likely copies of the same repeat element rather than independent binding sites. Repeat hits are flagged in the hits BED file (last column), and can be excluded from all statistics via `--exclude-rep-hits`.
- **Hit clusters** (`max_window_hits`, `cluster_pval`, `cluster_qval`): maximum number of non-overlapping hits inside a window of `--cluster-window` nt (default: 200), plus a scan statistic p-value (approximation by Wallenstein & Neff 1987, Statistics in Medicine) testing whether the hits on a transcript are more clustered than expected for uniformly distributed hits (for transcripts with >= `--cluster-min-hits` hits). Classical sponges like NORAD have their sites spread over the transcript, whereas significant clusters often point to repeats or other local sequence features.
- **Composition-controlled background** (`--bg-mode 2`): instead of the global hit rate, expected hit counts are derived from k-nt shuffled copies of each transcript (`--bg-shuff-k`, `--bg-shuff-n`), controlling for sequence composition (e.g. AU-rich transcripts are expected to contain more AU-rich motif hits). This makes the expected counts transcript-specific, at the cost of additional run time.

Instead of a regex, a single sequence or structure motif can be searched as well, either by selecting a motif from the motif database via `--motif-id` (e.g. `--motif-id PUM2_3` for a PUM2 sequence motif (PWM, searched with FIMO, `--fimo-pval`), `--motif-id RBFOX1_SLM1` for an RBFOX1 stem-loop structure motif (covariance model, searched with CMSEARCH, `--cmsearch-bs`), or `--motif-id IGF2BP1_RE1` for a database regex motif; select database via `--motif-db` or `--custom-db`), or by providing a file with one motif via `--user-meme` or `--user-cm`. Overlapping FIMO / CMSEARCH hits are resolved by keeping the best scoring hits (unless `--allow-overlaps` is set), and the same statistics as for regex hits are calculated (including `--bg-mode 2`, where the motif is searched in the shuffled sequences as well). Note that CMSEARCH is much slower than FIMO or regex search, so for structure motifs it can make sense to restrict the searched transcripts (e.g. via `--select-mode` or `--tr-list`). The same motif options are also available for `rbpbench isocomp`.

`rbpbench sponge` also produces a plot of hit count vs. transcript length (significant transcripts highlighted), a plot of hit positions along the top ranked transcripts (`--plot-top-n`, with UTR / CDS regions and repeat hits marked), and, for full transcripts, a plot comparing the percentages of hits in 5'UTR, CDS, and 3'UTR with the region length percentages over the top ranked mRNAs. Additional options are available, such as defining a minimum spacer length between regex hits (`--min-spacer-len`), or a minimum regex hit count per transcript (`--min-hit-count`) for transcripts to be included in the output table. Moreover, if GTF annotated transcripts are used, specific subsets can be selected for search via `--select-mode` (all, only mRNAs, only 3'UTRs). Also note that regular expressions can describe complex binding patterns, including variable length spacers, such as the IGF2BP3 binding motif `GGC.{15,25}CA.{7,20}CA.{15,25}GGC.{2,8}[CA]{4}` described in [Schneider et al. 2019](https://doi.org/10.1038/s41467-019-09769-8), and even structure patterns (see [regular expressions](#regular-expressions) for more details).

#### Comparing motif hits between transcript isoforms

To check whether there are differences in motif hits between transcript isoforms, we can use `rbpbench isocomp`. Again it is possible to provide transcript sequences via a FASTA file (`--fasta`), or to use annotated transcripts from a GTF file (given GTF and genome FASTA file). Moreover, the type of extracted sequences from the GTF file can be further defined: We can use either 3'UTR, 5'UTR, full mRNA, full non-coding, or all full transcripts from the GTF file (choose via `--select-mode`). For example, choosing all annotated 3'UTR sequences and again using the PUM2 consensus motif `TGTA[ACGT]ATA`:

```
rbpbench isocomp --regex "TGTA[ACGT]ATA" --out test_isocomp_gtf_out --genome hg38.fa --gtf Homo_sapiens.GRCh38.112.gtf.gz --select-mode 1 --exclude-rep-hits
```

Isoforms of a gene with identical sequences (e.g. many isoforms share the same 3'UTR) are first collapsed (listed in `collapsed_tr_ids` columns). Since isoforms usually share large parts of their sequence, motif hits are then mapped to the genome, and for each isoform pair, only the hits unique to each isoform (i.e., not present at the same genomic position in the other isoform) are compared. Two tests are performed for each pair:

- **Rate test** (`rate_pval`, `rate_qval`): are the unique hit rates of the two isoforms different? This is a two-sided binomial test of unique hit counts given the effective unique sequence lengths of both isoforms.
- **Enrichment test** (`enr_pval1/2`, `enr_qval1/2`): does the unique sequence of an isoform contain more hits than expected from the background hit rate (over all compared sequences)? This uses a negative binomial test (`--count-model`). It finds isoform-specific parts with many motif sites, e.g. extended 3'UTRs from alternative polyadenylation, even if the other isoform has (almost) no unique sequence, which leaves the rate test without power.

Results are summarized per gene (`compared_isoforms_genes.tsv`, ranked by gene p-value, i.e., most significant pair test after Bonferroni correction within the gene, BH corrected over genes). The isoform pairs table (`compared_isoforms.tsv`) contains all pairs with >= 1 unique hit (or only significant ones with `--only-sig-pairs`). For the top significant genes (`--plot-top-n`), isoform plots are generated (introns compressed), showing which hits are shared by all isoforms, present in some, or unique to an isoform. For the above example, 4 genes are significant (q < 0.05):

| Gene | Isoforms (unique) | Isoform 1 | Isoform 2 | Unique Hits 1 | Unique Hits 2 | Best Test | Gene q-value |
|:--------------:|:--------------:|:--------------:|:--------------:|:--------------:|:--------------:|:--------------:|:--------------:|
| CRPPA | 4 (4) | ENST00000399310 | ENST00000407010 | 0 | 13 | enrichment | 5.2e-04 |
| LNPEP | 2 (2) | ENST00000395770 | ENST00000231368 | 0 | 17 | enrichment | 3.7e-03 |
| PASK | 6 (6) | ENST00000234040 | ENST00000403638 | 0 | 7 | enrichment | 4.8e-02 |
| SLC38A2 | 3 (3) | ENST00000551374 | ENST00000256689 | 0 | 6 | enrichment | 4.8e-02 |

For LNPEP, all 17 PREs are located in the extended part of the long 3'UTR (8980 nt), while the short 3'UTR isoform (503 nt) contains none. Without `--exclude-rep-hits`, GLE1 would be the top gene, but all its 15 unique hits are located in repeat regions (repeat hits are flagged if the genome FASTA is soft-masked, see `rep_hits` columns, last column of hits BED file, and gray hits in isoform plots). Note that in case of user-supplied transcript sequences (via `--fasta`), the FASTA header needs to have the format `>transcript_id,gene_id` for successful isoform assignment. In this case, no genomic coordinates are available, so whole isoform hit counts are compared (approximation, since isoforms usually share sequence parts), and no isoform plots are generated.


#### Finding similar sequences based on motif hit and k-mer profiles

RBPBench's mode `rbpbench searchseq` offers the creation of motif hit and k-mer profiles for each input sequence, which in turn allows us to show similarities of input sequences based on these profiles (enable with `--profiles`). More specifically, PCA plots (one based on motif hits, one based on k-mer occurrences) are generated in the HTML report. Furthermore, a specific input sequence can be selected (`--profiles-seq-id`), which is then used as a reference, i.e., by highlighting it in the plots, as well as reporting the top n (set via `--profiles-top-n`) most similar other sequences.

Since raw motif hit counts and k-mer frequencies are largely driven by sequence composition (GC content) and length, profiles are corrected for these effects by default:

- **Hit counting**: overlapping hits of the same RBP (or motif, `--profiles-level 2`) on a sequence are resolved by hit score, keeping the best non-overlapping hits (disable with `--profiles-count-overlaps`).
- **Hit profiles** (`--profiles-norm 3`): log2 ratio of observed / expected hit count per sequence and RBP. Expected counts come from a Poisson regression model per RBP (sequence composition covariates, length offset), fitted on hit counts in k-nt shuffled copies of the input sequences (`--profiles-bg-mode 1`, `--profiles-bg-shuff-k`, `--profiles-bg-shuff-n`), or on the input sequences themselves (`--profiles-bg-mode 2`, faster). Hits per kb (`--profiles-norm 1`) or binary (`--profiles-norm 2`) profiles are also available.
- **k-mer profiles** (`--profiles-kmer-norm 2`): log2 ratio of observed / expected k-mer count, with expected counts based on the sequence's own di-nucleotide composition (k-mer percentages via `--profiles-kmer-norm 1`).
- **PCA, similarity, co-occurrence**: linear effects of GC content and sequence length are removed from each profile feature, followed by standardization (z-scores).

The HTML report and output tables include:

- **RBP/motif profile statistics** (`profile_stats.tsv`): fraction of sequences with hits, hit densities, and (`--profiles-bg-mode 1`) a two-sided test of observed vs. expected total hit count (negative binomial approximation, BH-corrected), as well as the top sequences per RBP.
- **Similarity statistics** (`profile_similarity.hits.tsv`, `profile_similarity.kmers.tsv`): corrected cosine similarity of each sequence to the `--profiles-seq-id` sequence, plus a null model based on `--profiles-ref-shuff-n` k-nt shuffled copies of the reference sequence (z-score, p-value, BH q-value). Raw cosine similarities are reported for comparison.
- **RBP/motif co-occurrence** (`profile_cooccurrence.tsv`): partial Spearman correlation of hit profile values (GC content and length effects removed), shown as clustered heatmap (top `--profiles-cooc-top-n` RBPs/motifs).
- **Profile tables**: wide format (`hit_profiles.tsv`, `kmer_profiles.tsv`, one column per RBP/motif or k-mer), plus long format hit profiles (`hit_profiles.long.tsv`, with observed / expected counts, log2 O/E, Pearson residuals, and per-sequence enrichment p-values).

For example, to generate motif hit + k-mer profiles for a set of input sequences in FASTA format (`input_seqs.fa`) and use the sequence `ENST00000270722` as a reference, we can run:

```
rbpbench searchseq --in input_seqs.fa --out searchseq_profiles_test_out --rbps ALL --profiles --profiles-level 1 --profiles-k 5 --profiles-top-n 20 --min-seq-len 100 --max-seq-len 5000 --profiles-seq-id 'ENST00000270722' --random-seed 1
```

Here we select all motifs in the database (`--rbps ALL`) and use some additional options, such as `--profiles-level` to define on which hit level to generate the motif hit profile (RBP or individual motif level), `--profiles-k` to set the k-mer size for the k-mer profiles, as well as controlling the minimum and maximum input sequence lengths to consider (`--min-seq-len`, `--max-seq-len`).


## Documentation

This documentation provides further details on RBPBench (version 1.2.x).

### Program modes

RBPBench is a multi-function tool featuring several modes of operation. 
To get an overview of the currently available modes:

```
$ rbpbench -h
usage: rbpbench [-h] [-v]
                {search,batch,compare,searchseq,searchregex,searchlong,searchrna,searchlongrna,enmo,nemo,con,sponge,isocomp,reps,bias,diff,variant,splice,streme,tomtom,goa,optex,dist,info}
                ...

Evaluate CLIP-seq and other related genomic region data using a comprehensive
collection of known RNA-binding protein (RBP) binding motifs, together with
informative sequence- (k-mer) and annotation-based statistics. RBPBench can be
used for a variety of purposes, from RBP motif search (database or user-
supplied RBP motifs) in genomic regions, over motif enrichment and co-
occurrence analysis, in-depth comparisons over multiple datasets, to
benchmarking CLIP-seq peak caller methods as well as comparisons across cell
types and CLIP-seq protocols. RBPBench supports both sequence and structure
motifs, as well as regular expressions (sequence and structure patterns).
Moreover, users can easily provide their own motif collections.

positional arguments:
  {search,batch,compare,searchseq,searchregex,searchlong,searchrna,searchlongrna,enmo,nemo,con,sponge,isocomp,reps,bias,diff,variant,splice,streme,tomtom,goa,optex,dist,info}
                        Program modes
    search              Search motifs in genomic sites
    batch               Search motifs on > 1 dataset
    compare             Compare different search results
    searchseq           Search motifs in sequences
    searchregex         Search regex in genomic sites or sequences
    searchlong          Search motifs in long genomic regions
    searchrna           Search motifs in spliced transcript sites
    searchlongrna       Search motifs in spliced full transcripts
    enmo                Check for enriched motifs in input sites
    nemo                Check for neighboring motifs in input sites
    con                 Compare conservation in genomic sites
    sponge              Check for sponge transcripts
    isocomp             Compare motif hits on transcript isoforms
    reps                Repeat element overlap analysis of genomic input
                        regions
    bias                Check for RBP-independent method (e.g. CLIP-seq
                        protocol / peak caller) biases
    diff                Compare binding sites of an RBP between two conditions
    variant             Check SNVs for RBP motif loss and gain
    splice              Check input sites for overlap with splicing events and
                        regions
    streme              Discover motifs in input sites using STREME
    tomtom              Compare motif(s) with database using TOMTOM
    goa                 Run GO enrichment analysis on gene list
    optex               Motif positions + optimal extension of sites
    dist                Plot nt distribution at genomic positions
    info                Inform about motif database content

options:
  -h, --help            show this help message and exit
  -v, --version         show program's version number and exit

```

##### Single and batch motif search

`rbpbench search` can be used to search for RBP binding motifs in genomic regions, selecting 
any number of RBPs (database or user-defined (sequence or structure), or regular expressions).
Various statistics are produced, e.g. on motif enrichment and co-occurrences, as well as 
sequence- and annotation-based statistics.
`rbpbench batch` is `rbpbench search` extended to multiple input files (BED files containing 
genomic regions), with one RBP to search for each input file. Informative HTML reports are produced 
in most of the modes, e.g. for `rbpbench batch` the input datasets are compared via 
various interactive plots and statistics to learn more about common as well as dataset-specific 
features. 

##### Compare search results

`rbpbench search` and `rbpbench batch` produce the RBP and motif hit statistics files which can 
then be input into `rbpbench compare` in order to benchmark peak callers, or generate comparisons 
between different cell types and CLIP-seq protocols. Again an HTML report is produced with plots 
for each possible comparison found in the input files.



##### Method and protocol bias check

`rbpbench bias` checks for RBP-independent differences (biases) between methods, e.g. CLIP-seq protocols or peak callers. 
Input is a table file in the same format as for `rbpbench batch` (columns: RBP ID, method ID, data ID, BED file path), 
e.g. with the protocol + peak caller as method ID (`eclip_clipper`, `eclip_skipper`, `parclip_paralyzer`) and the cell type as data ID. 
Datasets of the same RBP and data ID form a matched group, and features are compared between the method IDs over these groups. 
`--ignore-data-id` matches datasets by RBP ID only (e.g. PAR-CLIP in HEK293 vs eCLIP in K562), 
and `--compare data` compares data IDs (e.g. K562 vs HepG2) within the same RBP and method instead. 
Features per dataset are: number of sites, median site length, region annotation of the site centers (`--gtf`), 
and nucleotide + k-mer composition of fixed-size windows centered on the sites (`--win-ext`, default site center &plusmn; 25 nt), 
so that composition does not depend on the site lengths. The HTML report contains:

- a variance decomposition per feature (% of variance explained by the method vs by the RBP),
- a PCA plot of the datasets colored by method,
- paired comparisons for each pair of methods (median paired difference, Wilcoxon signed-rank test, BH-corrected over features, matched-pairs rank-biserial effect size). Matched groups of the same RBP (e.g. K562 and HepG2) are averaged first, so each RBP counts once in the test,
- a consistency table per data ID (or per method ID for `--compare data`), showing whether the differences have the same direction in each cell type (median paired difference, number of groups with higher value, uncorrected p-value),
- a site overlap comparison: overlap of the same RBP between two methods vs overlap with other RBPs within the same method. If different RBPs measured with the same method share more sites than the same RBP measured with different methods, the method dominates the sites.

As datasets with more sites also include weaker sites, `--top-sites` restricts each dataset to its top sites by score (BED column 5 by default). 

**Example 1: protocol bias (PAR-CLIP vs eCLIP).** 12 RBPs (CPSF6, CSTF2, CSTF2T, FMR1, FXR1, FXR2, IGF2BP1-3, LIN28B, PUM2, QKI) 
with both HEK293 PAR-CLIP clusters (from the [RCAS meta-analysis](https://github.com/BIMSBbioinfo/RCAS_meta-analysis), Uyar et al. 2019) 
and ENCODE eCLIP peaks (CLIPper IDR, K562 or HepG2) were compared (`--ignore-data-id --top-sites 1000`). 
PAR-CLIP sites were much less GC-rich (median 36.1% vs 49.7% GC, lower in all 12 RBPs, BH-corrected p = 0.002) and more U-rich 
(33.3% vs 25.5% T, higher in 11 of 12 RBPs), and all GC-containing 3-mers were depleted, in line with the 4SU-dependent crosslinking of PAR-CLIP. 
The method explained 33% of the GC content variance, and up to 44% for single 3-mers. 
PAR-CLIP sites were also more often in 3'UTRs (43.9% vs 21.0%) and less often in CDS (14.2% vs 39.8%). 
The same RBP shared only 0-7% of its top sites between the two protocols (clearest for the motif-driven RBPs QKI and PUM2, 7.4% and 6.4%, vs &le; 0.7% with other RBPs). 

**Example 2: peak caller differences (CLIPper vs Skipper).** Comparing CLIPper IDR and Skipper peaks from the same ENCODE eCLIP data 
(top 1,000 sites, 116 matched groups, 81 RBPs, K562 + HepG2), Skipper sites were slightly less GC-rich (median difference -4.3 percentage points, 
lower in 74 of 81 RBPs, consistent in K562 and HepG2). This difference is consistent, but small: the peak caller explained &le; 8.2% of the variance 
of all composition features, while the RBP explained 85-99%, and the same RBP shared 45% of its sites between the two peak callers (vs 0.7% with other RBPs). 
Comparing cell types instead (`--compare data`, K562 vs HepG2, 48 RBPs) gave even smaller differences (cell type &le; 3.4% of the variance). 

Note that method differences found this way include all processing differences (protocol, peak caller, read mapping), as well as 
lab and cell type differences if these differ (as in example 1). Scripts to prepare the PAR-CLIP sets used here (`datasets/parclip_rcas/`), 
as well as iCLIP and PAR-CLIP sets from [ENCORI](https://rnasysu.com/encori/) (`datasets/encori_iclip/`), are included. 

##### Differential binding between conditions

`rbpbench diff` compares the binding sites of one RBP between two conditions (e.g. wild type vs mutant RBP, or two cell types). 
Each condition is given as one or more BED files (replicates, `--a`, `--b`). Sites of the first BED file are kept if they are found 
in at least `--min-reps` replicates (default: all, site centers within `--match-dist` nt, same strand), and both conditions are then 
restricted to the same number of top sites by score (`--top-sites`, default: size of the smaller condition), so that differences 
are not just due to different site numbers. Sites without a site of the other condition nearby (all sites of all replicates) are called 
**lost** (only in A) or **gained** (only in B), the others **shared**. Lost and gained sites are then compared for region annotations (`--gtf`), 
nucleotide composition, k-mer and motif content (all database or selected RBP motifs, sequence + structure + regex motifs) of windows 
centered on the sites (`--win-ext`), as well as per gene site numbers (binomial test vs the global A/B site ratio), all with BH-corrected p-values. 

Different cell types differ in which genes are expressed, so many lost and gained sites simply reflect gene expression and not RBP binding. 
`--gene-mode 2` thus restricts the comparison to genes with sites in both conditions, and `--gene-mode 3` to expressed genes given by 
`--exp-genes` (one file for both conditions, or one per condition). For example, for DDX3X eCLIP (CLIPper IDR, K562 vs HepG2), 
`--gene-mode 2` reduced the lost / gained sites from 3,978 / 4,483 to 998 / 1,162, while the shared sites stayed nearly the same. 

**Example: TDP-43 wild type vs ALS mutant.** Comparing iCLIP data of TDP-43 wild type and the ALS-associated Q331K mutant 
(Hallegger et al. 2021, 2 replicates each, from [ENCORI](https://rnasysu.com/encori/), see `datasets/encori_iclip/`) 
gave 316 lost and 463 gained sites (of 6,199 compared sites per condition). Gained sites were more UG-rich 
(UGUGU in 82% vs 59% of site windows, q < 1e-9), while lost sites were more A-rich and enriched in UGAAUG-containing 5-mers 
(GAAUG 37% vs 13%, q < 1e-10). 

##### Variant effects on RBP motifs

`rbpbench variant` checks SNVs (`--vcf`, VCF or simple TSV format) for RBP motif loss and gain. 
For each SNV, motif hits overlapping the variant position are determined in the reference sequence and in the sequences with each 
of the three possible alternative bases (variant &plusmn; 40 nt, `--win-ext`). Variants can be restricted to RBP binding sites (`--in`), 
whose strand is then scanned (else the strand of overlapping genes from `--gtf`, or both strands). 
As thresholds and scores of sequence (FIMO), structure (cmsearch), and regex motifs are not comparable, the main readout is the 
**loss** or **gain** of a motif hit, using the threshold of each motif type. To avoid counting small changes around the threshold, 
a loss also requires a change of >= `--flip-margin` fold in the FIMO p-value (default: 10), or a bit score drop >= `--cm-margin` for 
structure motifs (gains vice versa). An RBP is lost if at least one of its motifs is lost and none of its motifs still has a hit. 
Score changes within each motif type (FIMO -log10 p-value, cmsearch bit score) are reported as secondary information. 

Observed loss / gain numbers per RBP (and per motif) are compared with expected numbers from a matched background (`--bg-mode`): 
by default (`--bg-mode 3`), nearby positions with the same reference base (within `--bg-dist` nt, inside the same `--in` site(s)), 
mutated to alternative bases drawn from the substitution spectrum of the input SNVs, i.e., testing whether the SNVs change motifs 
more often than nearby positions (e.g. because they are enriched in motifs). `--bg-mode 1` instead uses the other two alternative bases at 
the same positions, testing whether the observed alleles change motifs more than other alleles at the same positions (allele-specific effect). 
A second SNV set can be given as control (`--bg-vcf`, e.g. benign variants as control for pathogenic variants). It is analyzed in the same way 
(same `--in` sites and settings), and loss / gain rates (% SNVs with event) of each RBP and motif are compared between the two sets (Fisher's exact test). 
Note that this controls for regions (via `--in`), but not for positional differences within regions (provide matched SNV sets for this). 
Outputs are tables of variant motif effects, RBP effects, and RBP + motif loss / gain statistics, as well as an HTML report. SNVs are processed in chunks (`--chunk-size`) to limit memory usage. 

**Example: ClinVar splice region variants.** ClinVar SNVs (GRCh38, >= 1 star) in intron flanks next to 5' splice sites 
(intron positions +3 to +50 of MANE Select transcripts, see `datasets/clinvar/`) were compared, pathogenic / likely pathogenic (1,809 SNVs, `--vcf`) 
vs benign / likely benign (10,000 sampled, `--bg-vcf`), with `--in` = flank regions. Pathogenic SNVs much more often destroyed motifs of the 
U5 snRNP / 5' splice site proteins (PRPF8: 28.2% vs 0.8% of SNVs, EFTUD2: 17.1% vs 0.4%, PPIG: 20.2% vs 0.8%, q < 1e-200). Compared to nearby flank 
positions (`--bg-mode 3`), these losses were enriched in pathogenic SNVs (PRPF8: 510 observed vs 34 expected) and depleted in benign SNVs (81 vs 239), 
in line with benign variants avoiding the 5' splice site consensus. Note that this also reflects the positions of the variants within the flanks 
(pathogenic variants cluster at positions +3 to +6). 
As a calibration check, 5,968 random SNVs inside RBFOX2 eCLIP sites gave no significant RBP (all q > 0.05). 

##### Additional motif search modes

Additional more specialised search modes are available as well:
`rbpbench searchseq` allows inputting FASTA sequences to search for motifs, as well as showing 
motif hit and k-mer similarities in an HTML report over all input sequences.
`rbpbench searchregex` allows regular expression (regex) search in genomic regions or sequences, 
and supports single as well as multiple regexes (more details on regexes [here](#regular-expressions)).
Note that regex search is also possible in 
the other search modes, e.g. combined with the database sequence and structure motifs.
`rbpbench searchlong` allows searching long genomic regions for RBP motifs and visualize 
motif prevalences in genomic regions (e.g. whether a motif tends to occur more often in introns, 
5'UTRs, 3'UTRs, etc., as motif hit densities with confidence intervals, rate ratios, intron class densities, 
and splice site profiles, optionally corrected for sequence composition via `--bg-shuffle`).
`rbpbench searchrna` enables RBP motif search in transcript regions, i.e., in spliced transcripts, 
which can be useful for studying e.g. RBP binding on mRNAs.
Transcript IDs in `--in` (column 1) need to match the `--gtf` transcript IDs. If they contain version numbers 
(e.g. `ENST00000450305.2`) but the GTF IDs do not, use `--in-remove-tr-vn` to remove them.
`rbpbench searchlongrna` similarly allows for RBP motif search in spliced transcripts, but broadens 
the search to all transcripts (or a user-defined set) of the GTF provided transcriptome (optionally only on mRNAs),
and e.g. outputs mRNA region preferences of the specified motifs (5'UTR, CDS, 3'UTR coverages, hit densities, region rate ratios, 
landmark profiles, optionally corrected for sequence composition via `--bg-shuffle`).

##### Single motif enrichment search modes

The next two modes, `rbpbench enmo` and `rbpbench nemo`, further zoom in on single motif level 
analysis of motif enrichment and co-occurrence. 
While `rbpbench enmo` looks at enriched motifs over background sequences in general, 
`rbpbench nemo` goes one step further and searches for significantly enriched neighboring motifs. 
I.e., given some genomic or transcript positions, `rbpbench nemo` checks whether there are enriched 
motifs up- or downstream of the input positions, and also tests for statistical preference regarding
up- or downstream occurrence.

Besides testing whether input sites contain a motif (&ge; 1 hit) more often than background sites, both modes test 
two more properties of each motif, as binding of some RBPs depends on the number and density of (often short) motif sites 
(e.g. YCAY clusters for NOVA1, YGCY clusters for MBNL1): 
the **cluster test** (Fisher's exact test) compares the numbers of input and background sites with a motif hit cluster 
(&ge; 3 non-overlapping hits inside 50 nt, set via `--cluster-min-hits` and `--cluster-window`), 
and the **density test** (Wilcoxon rank-sum test) compares the hit densities (hits per kb) of input and background sites with &ge; 1 hit, 
i.e., given a motif site, are there more sites? Results are listed in a separate HTML report table, and in `motif_enrichment_stats.tsv`. 
Short motifs usually do not produce FIMO hits at default p-value thresholds, so provide them as regular expressions (e.g. `--regex [CT]GC[CT]`). 
As hit clusters and densities depend strongly on sequence composition, a composition-matched background is recommended for these tests 
(`--bg-same-genes`, or `--bg-mode 3` for dinucleotide-shuffled input sequences).

##### Splicing analysis

`rbpbench splice` checks where input sites (e.g. CLIP-seq peak regions) lie relative to splice sites, and whether they 
are enriched around certain splicing events. Events are divided into subregions (splice sites, branch point region, proximal and deep introns, 
exons), and for each subregion the fraction of events with input sites is compared between target and control events.
By default, events are derived from the GTF file (cassette exons, retained introns, exitrons, microexons, poison exon candidates), 
and compared to matched control events (constitutive exons, introns not annotated as retained):

```
rbpbench splice --in peaks.bed --genome hg38.fa --gtf gencode.annotation.gtf.gz --out splice_out
```

To test regulated events, supply the output files of rMATS (SE, RI, A5SS, A3SS, MXE) or IRFinder via `--events` (unchanged events 
are used as control), or a BED file with introns (`--event-type RI`) or exons (`--event-type SE`), 
optionally with control regions (`--events-ctrl`). RBPBench does not run these tools itself. E.g. for a knockdown experiment, with the knockdown as rMATS sample 1:

```
rbpbench splice --in peaks.bed --genome hg38.fa --gtf gencode.annotation.gtf.gz \
    --events SE.MATS.JC.txt RI.MATS.JC.txt --ev-sample-labels knockdown control --out splice_events_out
```

Several datasets can be compared with `--in-table` (instead of `--in`), a table with two tab-separated columns (dataset ID, BED file path). 
The HTML report then contains dataset x subregion heatmaps. Use the complete GTF annotation (including transcripts with biotypes `retained_intron` and 
`nonsense_mediated_decay`). Reference transcripts can be changed via `--tr-mode` or `--tr-list`.

**Exitrons** (exonic introns, [Marquez et al. 2015](https://doi.org/10.1101/gr.186585.114)) are introns inside protein-coding exons: 
they are spliced out in one isoform, but are protein-coding sequence in another one. Unlike classical retained introns, 
which usually introduce premature stop codons, exitron splicing changes the protein (and keeps the reading frame if the exitron length is a multiple of 3). 
RBPBench derives exitrons from the GTF as reference introns inside the coding sequence (CDS) of a spliced coding isoform, 
which lie completely inside a coding part (exon + CDS) of another protein-coding transcript of the gene (reference transcript or `basic` tag). 
With GENCODE v50 and the default reference transcripts, this gives 246 exitrons (56% with length multiple of 3, compared to ~33% expected by chance). 
Many exitrons are not annotated, so exitrons detected from RNA-seq data can be tested as well (`--events exitrons.bed --event-type RI`).

##### Checking for similar database motifs

If you have one or more sequence motifs of interest (MEME motif format or regex) and want to know if there are similar motifs 
in the database, you can run `rbpbench tomtom` (incorporating MEME's TOMTOM). 
This mode also informs us whether the reported motif hits are enriched in certain RBP functions (e.g., 
for regex input `--in TTTTTT`, the top 3 enriched functions are: splicing regulation, 
translation regulation, and RNA stability & decay). 

##### More modes

```rbpbench con``` is used to compare conservation scores in two sets of genomic sites. For example, 
we can compare different sets of motif hit regions, or sets from different peak callers.
```rbpbench sponge``` allows to search for sponge transcripts, i.e., transcripts that serve as sponges for RBPs or microRNAs.
```rbpbench isocomp``` can be used to check whether there are differences in motif hits between transcript isoforms of a gene.
```rbpbench optex``` shows where the motifs of an RBP tend to lie relative to the input sites, and recommends an up- and downstream extension of the sites for motif search (see [example](#motif-positions-and-optimal-site-extension)).
```rbpbench streme``` allows to discover new motifs using STREME from MEME suite. 
```rbpbench goa``` enables us to run GO term enrichment analysis (GOA) on a set of genes, e.g. obtained 
from the output tables of other modes (like genes covered by input regions from ```rbpbench search```
or ```rbpbench batch```). Note that some of the modes also can run GOA, optimized for the specific mode
(see [GO term analysis](#go-term-analysis)).
Furthermore, we can use `rbpbench dist` to plot the nucleotide distribution at genomic positions, 
and ```rbpbench info``` informs about database RBP motifs and annotated RBP functions.

##### Connecting modes

All motif search modes additionally output motif hit regions in BED format. These files for each hit also contain the matched sequence, 
plus the genomic region annotation (if a GTF file was supplied). This way, the motif hit regions themselves 
(or a subset of interest after filtering, e.g. certain matched sequences or only motifs residing in 3'UTRs)
can again be used as input regions for the other modes, allowing for easily refined hypothesis checking.


### Inputs

#### Motifs

Motifs for search can be sequence motifs ([MEME motif format](https://meme-suite.org/meme/doc/meme-format.html), example see [below](#user-provided-motif-search)), 
structure motifs (covariance models obtained through [Infernal](https://github.com/EddyRivasLab/infernal)),
or [regular expressions](#regular-expressions) (given via `--regex` argument).
Search motifs are selected via `--rbps`, e.g., to select PUM1 (sequence) and SLBP (structure) motifs `--rbps PUM1 SLBP`.
To select all database motifs, set `--rbps ALL` (internal motif database can be changed via `--motif-db`, 
a custom motif database can be supplied too). Additionally, a regular expression (regex) (e.g. `AATAAA`) can be added to 
search via `--regex AA[AG]AA`. To search only for a regular expression, set `--rbps REGEX --regex AA[AG]AA`. Co-occurrence 
and enrichment statistics are calculated on the RBP level in all modes, except `rbpbench enmo` and `rbpbench nemo`, 
which enable enrichment and co-occurrence statistics on single motif level ([details](#co-occurrence-statistics)). 
Alternatively, single motifs for search can be selected via `--motifs`, e.g. `--motifs CSTF1_1 DDX3X_1`, and sequence motifs (MEME motif format)
can be filtered by their length using `--motif-min-len` and `--motif-max-len`.
To list and visualize all selected motifs, use `--plot-motifs` (in some modes automatically output).
RBP motifs can also be filtered by their annotated RBP functions. To only include RBPs with e.g. annotated 3' end processing
function, set `--functions TEP` (for available functions and annotations, run `rbpbench info`).
Moreover, if you have a motif of interest (or a regex), and want to know if there are similar motifs in the database, you can 
use `rbpbench tomtom` (using MEME SUITE TOMTOM). This mode also informs us whether the reported motif hits 
are enriched in certain RBP functions (e.g. for regex input `--in TTTTTT`, the top 3 enriched functions are:
splicing regulation, translation regulation, and RNA stability & decay). 

##### Built-in motif databases

The following motif databases can be selected via `--motif-db` (to list all RBPs and motifs of a database, run e.g. `rbpbench info --motif-db 2`):

| `--motif-db` | Motif database ID | # RBPs | # motifs | Content |
|---|---|---|---|---|
| 1 (default) | `human_rbp_motifs_compact` | 302 | 452 | Compact selection of database 2, with at most 2 sequence + 2 structure motifs per RBP, plus the 12 regex motifs of database 2 |
| 2 | `human_rbp_motifs_comprehensive` | 302 | 833 | Curated human RBP motifs from [catRAPID omics v2.1](https://doi.org/10.1093/nar/gkab393), [CISBP-RNA 2.0](https://pubmed.ncbi.nlm.nih.gov/41160875/), [oRNAment v2](https://pubmed.ncbi.nlm.nih.gov/43010843/), and RNAcompete ([Ray et al. 2013](https://pubmed.ncbi.nlm.nih.gov/23846655/), [Ray et al. 2023](https://pubmed.ncbi.nlm.nih.gov/37002329/)), plus structure motifs (Rfam, HTR-SELEX stem-loops) |
| 11 | `catrapid_omics_v2.1_human_6plus_ext` | 257 | 599 | Previous database 1. Human RBP motifs from [catRAPID omics v2.1](https://doi.org/10.1093/nar/gkab393) |
| 12 | `catrapid_omics_v2.1_human_6plus_ext_ucrbps` | 279 | 627 | Previous database 2. Database 11 + motifs of unconventional RBPs ([Ray et al. 2023](https://pubmed.ncbi.nlm.nih.gov/37002329/)) + Rfam structure motifs (IRE, SECIS) |
| 13 | `ray2013_human_rbps_rnacompete` | 80 | 102 | Previous database 3. RNAcompete motifs from [Ray et al. 2013](https://pubmed.ncbi.nlm.nih.gov/23846655/) |

**NOTE** that the database numbers changed: databases 1, 2, and 3 of RBPBench versions < 1.2 are now databases 11, 12, and 13. 
To reproduce earlier results, set `--motif-db 11` (the previous default), 12, or 13 (except that 5 Rfam structure motifs for ACO1, IREB2, and SECISBP2 were added to database 12).

**Which database to use?** Database 1 is suited for most analyses: it contains the same RBPs as database 2, but fewer motifs which report similar hits, 
so fewer tests are carried out in motif enrichment analyses (`rbpbench enmo`, `rbpbench nemo`) and reports are easier to read. 
Database 2 is the better choice if you want to search with all known motifs of an RBP.

**Database 1** was selected from database 2 by ranking the sequence motifs of each RBP by 1) eCLIP support (motif hits at least 1.5-fold enriched in ENCODE eCLIP peaks of the RBP, 
compared to peaks of other RBPs with same transcript region type and G + C content), 2) number of independent experiments, and 3) expected FIMO sensitivity. 
The best motif is always included. The next best one is included if it reports mostly different hits (less than 50% overlap with hits of the best motif) and has its own evidence 
(eCLIP support, at least two experiments, or, for RBPs without eCLIP peaks, as many experiments as the best motif). eCLIP support could be determined for the 98 RBPs with eCLIP peaks available. 
Structure motifs are ranked by their test on HTR-SELEX reads (see [structure motifs](#structure-motifs)). 
The decision for each motif can be found in `motif_db_check/motif_db_1_selection.tsv`.

**Regex motifs** (databases 1 and 2): both databases contain 12 regex motifs (motif type `regex`, stored in `rbpbench/content/regex_motifs.<motif-db>.tsv`, 
see [regex motifs in motif databases](#regex-motifs-in-motif-databases)): the bipartite IGF2BP1 zipcode element `CGGAC.{10,25}[CA]CA[CT]` 
and `[CA]CA[CT].{10,25}CGGAC` ([Patel et al. 2012](https://pubmed.ncbi.nlm.nih.gov/22215810/)), the IGF2BP3 multi-element pattern 
`GGC.{15,25}CA.{7,20}CA.{15,25}GGC.{2,8}[CA]{4}` ([Schneider et al. 2019](https://pubmed.ncbi.nlm.nih.gov/31118463/)), 
the RNAcompete-derived IGF2BP2 and IGF2BP3 regexes `[GCA][AC]A[ATC][AT]CA` and `A[AC]A[ACT][AT]CA` ([Ray et al. 2013](https://pubmed.ncbi.nlm.nih.gov/23846655/)), 
the bipartite QKI response element `ACTAA[CT].{1,20}TAA[CT]` ([Galarneau & Richard 2005](https://pubmed.ncbi.nlm.nih.gov/16041388/)), 
TDP-43 (TARDBP) UG repeats `(TG){6,}` (at least six repeats, [Buratti & Baralle 2001](https://pubmed.ncbi.nlm.nih.gov/11470789/)), 
the AU-rich element nonamer `TTATTTATT` for ELAVL1 ([Zubiaga et al. 1995](https://pubmed.ncbi.nlm.nih.gov/7891716/)), 
the AU-rich element 13-mer `[AT]{2}TTATTTATT[AT]{2}` for ELAVL1 (WWUUAUUUAUUWW, as cited in [Bakheet et al. 2018](https://pubmed.ncbi.nlm.nih.gov/29077946/)), 
a cluster of three MBNL1 YGCY motifs within ~40 nt `[CT]GC[CT](?:.{0,12}[CT]GC[CT]){2}` (YGCY: [Goers et al. 2010](https://pubmed.ncbi.nlm.nih.gov/20071745/); the cluster rule is our own), 
two NOVA1 YCAY motifs within 8 nt `[CT]CA[CT].{0,8}[CT]CA[CT]` (YCAY clusters: [Ule et al. 2006](https://pubmed.ncbi.nlm.nih.gov/17065982/); spacing rule derived by us from ENCODE NOVA1 RNA Bind-n-Seq data), 
and the G-quadruplex (G4) pattern `G{3,}[ACGT]{1,7}G{3,}[ACGT]{1,7}G{3,}[ACGT]{1,7}G{3,}` (four runs of at least three Gs, loops of 1 to 7 nt). 
The G4 regex is stored under the pseudo-RBP ID `G4` (select via `--rbps G4`), since it describes a structure which is bound by many different proteins. 
Note that in a test on ENCODE eCLIP peaks, peaks of known G4-binding RBPs were not enriched in G4 hits, so G4 hits should not be interpreted as evidence for binding of a specific RBP.
The QKI, TDP-43, ELAVL1, and MBNL1 regexes were selected from a larger set of candidates by testing them on ENCODE eCLIP peaks: 
in peaks of their RBP, they are 4.5- to 34-fold enriched compared to peaks of other RBPs (matched for region type and G + C content), 
and more strongly than their single core element, which a sequence motif describes (e.g. QKI: 24-34-fold vs. 11-15-fold for `ACTAAY` alone). 
The ELAVL1 13-mer (12.4-fold) is more specific than the nonamer (6.5-fold), but finds fewer peaks (its hits are a subset of the nonamer hits). 
The NOVA1 regex could not be tested this way (no NOVA1 eCLIP data). In NOVA1 RNA Bind-n-Seq, reads with one YCAY are 1.9-fold enriched, 
reads with two YCAY 7.7-fold (similar for 0 to 8 nt between them), and reads with three or more 23-fold, i.e., NOVA1 binds several YCAY sites cooperatively. 
Details: `motif_db_check/README.md`.

**Database 2** differs from database 12 in the following points:

- Motifs which likely are wrong or do not describe the sequence preference of the RBP were removed (e.g. adapter sequences, motifs assigned to 
the wrong protein, or RNAs from crystal structures of proteins that bind independent of sequence).
- 200 motifs were added, all of them directly measured for the human protein (RNAcompete, RNA Bind-n-Seq, HTR-SELEX, SELEX). Motifs inferred from similar proteins are not included.
- All sequence motifs have at least 6 positions (after trimming uninformative ends for added motifs), and their best match is reported by FIMO at the default p-value threshold (0.0005) 
for all three built-in nucleotide frequency settings (`--fimo-ntf-mode`). The only exceptions are the poly(A) signal motifs (AAUAAA) of FIP1L1 (`FIP1L1_1`) and 
WDR33 (`WDR33_2`, which replaces the less specific `WDR33_1` from database 11), which get no hits with `--fimo-ntf-mode 2`.
- 37 RNAcompete motifs of database 13 were added, as they report different hits than the motifs already included for the same RBP. 
The other 65 report the same hits as an included motif (at least 80% of the hits overlap in both directions, see `motif_db_check/motif_db_2_rnacompete.tsv`).
- 38 stem-loop structure motifs (covariance models) were added for 27 RBPs, in addition to the 6 Rfam models of database 12 
(see [structure motifs](#structure-motifs)).
- The `Reference` column lists original publications instead of databases where known, and the `Experiment` column lists the type of experiment for each reference (same order), 
e.g. `29883606;32703884` and `RBNS_ENCODE;HTR-SELEX`. The `Comments` column contains the source database + motif ID, and further infos, e.g. `low FIMO sensitivity` if less than 25% of the sites described by the motif 
are expected to be reported at the default p-value threshold (mostly short or degenerate motifs).

##### Structure motifs

[HTR-SELEX](https://pubmed.ncbi.nlm.nih.gov/32703884/) identified stem-loop binding motifs for a set of RBPs, 
but motif databases such as CISBP-RNA only provide the sequence part of these motifs, so the base pairing is lost. 
For all 27 database 2 RBPs with such a stem-loop motif, the structure was therefore added back 
as covariance models (motif IDs `<RBP>_SLM<n>`, searched with CMSEARCH like the Rfam models). 
The models were built from the published stem-loop models (loop position weight matrix + base pair frequencies of the stem, 
Supplemental Tables S3 + S4 of the paper, stem length from the authors' `basepairingInfo` data), 
by sampling sequences from them and running `cmbuild` + `cmcalibrate` (`motif_db_check/build_stem_loop_cms.py`).

Each model was tested on the HTR-SELEX reads of the experiment it was derived from (ENA PRJEB25907), against 
dinucleotide-preserving shuffles of the same reads (`motif_db_check/stem_loop_cm_test.py`, results in 
`motif_db_check/stem_loop_cm_eval.tsv`). All 38 added models recover 
at least 10 times more real reads than shuffled ones (10-820 fold) at a threshold admitting 0.1% of the shuffled reads. 
For each of the 24 testable RBPs the structure models find binding sites that the sequence motifs miss at the same specificity 
(`motif_db_check/stem_loop_cm_decision.tsv`), e.g. RBFOX1 0.6% -> 40%, RBFOX3 16% -> 31%, RALY 0% -> 82% of reads. 
RBMS2 and RBMS3 have no reads deposited, so their 3 models were tested on the reads of their paralog RBMS1 instead 
(142-178 fold), which binds the same UGCAUAAUG stem-loop. 
Four further models were built but not included, because they stayed below the 10-fold threshold 
(`DAZ1_SLM3`, `RBMY1F_SLM2`, `HNRNPCL1_SLM1`, `ZC3H12B_SLM2`). 
Note that the covariance models are more specific but less sensitive than the sequence motifs, so both are kept.

Since many of the stem-loop models are short (11-25 nt), medium-scoring hits can get lost in the final CMSEARCH filter step with default settings. 
This mainly affects models of RBFOX1, RBMS2, RBMS3, RBMY1E, RBMY1J, RC3H1, and YBX1, while the Rfam models are not affected. 
For a more sensitive search, set `--cmsearch-mode 3`, which relaxes this filter (CMSEARCH options `--default --F6 0.001`) at similar runtime. 
As this also increases the number of chance hits, it is best combined with a higher bit score threshold (e.g. `--cmsearch-bs 10`). 
`--cmsearch-mode 2` turns off all filters, but is much slower and thus only recommended for small input datasets.

Reports show structure motifs as consensus structure with the nucleotide probabilities at each position, and as sequence logo with the structure in dot-bracket notation below. 
Lines connect paired positions (the thicker the line, the more likely a canonical base pair). 
This also works for user-supplied covariance models (`--user-cm`). The plots of the database models can be found in `rbpbench/content/motif_plots/`, e.g. for RBFOX1:

<img src="rbpbench/content/motif_plots/RBFOX1.RBFOX1_SLM1.png" alt="RBFOX1 structure motif plot" title="RBFOX1 structure motif plot" width="500" />

RBPs without [functions](#rbp-functions) in databases 11 and 12 were additionally annotated where possible, so selections via `--functions` can contain more RBPs in databases 1 and 2.

Motif IDs are consistent between all databases, i.e., motifs with the same ID are identical, and added motifs got new IDs. 
Motif numbers of an RBP in databases 1 and 2 thus can have gaps (e.g. ELAVL1 starts with `ELAVL1_2`). 
The motif information table files can be found in `rbpbench/content/` (`rbp_motif2name_ids.<motif-db>.txt`, e.g. `rbp_motif2name_ids.1.txt`).

#### Regular expressions

The `--regex` argument conveniently allows to search for user-defined sequence and structure patterns in genomic regions, transcript regions, or sequences.
A regular expression string can be either a simple sequence motif string like `AATAAA`, but also more complex ones, e.g. `[CA]CA[CT].{10,25}CGGAC` or `G{3,}[ACGT]{1,7}G{3,}[ACGT]{1,7}G{3,}[ACGT]{1,7}G{3,}` (which matches putative G-quadruplex (G4) forming sequences, i.e., four runs of at least three Gs, separated by loops of 1 to 7 nt). Since G-quadruplexes are formed by stacked G-tetrads (Hoogsteen base pairs), 
they cannot be described by covariance models or the base pair-based structure patterns described below, but their sequence pattern can be searched via `--regex`. The full [IUPAC nucleotide code](https://www.bioinformatics.org/sms/iupac.html) is supported by `--regex`, 
i.e., one can write either `AA[ACGT][AG]TT` or `AANRTT`. 

Moreover, `--regex` accepts **structure patterns**,
such as `AA((((ARNA))))CCC` (where `(` and `)` denote base pairs), `AA(((A[A)))CC(((C]C)))CC` (where `[` and `]` denote pseudoknot base pairs), 
and even structure patterns with variable length and nucleotide content spacers in it, such as `AA(((AA(((.)))CC)))CC` (where `.` denotes the variable spacer part).
Furthermore, if a structure pattern is given, a minimum GC base pair fraction (`--regex-min-gc`), a maximum GU base pair fraction (`--regex-max-gu`),
and a minimum and maximum spacer length (`--regex-spacer-min`, `--regex-spacer-max`) can be defined to fine-tune the structure pattern search.
Regexes (sequence or structure patterns) can also be stored as motifs (motif type `regex`) in custom motif databases 
(see [regex motifs in motif databases](#regex-motifs-in-motif-databases)).
Structure pattern search is exhaustive, i.e., all sequence positions and spacer lengths are checked. 
To report only the best hit, each hit gets a stem free energy (`stem_dg`, kcal/mol), 
calculated as the sum of Turner 2004 nearest neighbor stacking energies of all base pairs 
plus terminal A-U/G-U penalties at both ends of each helix.
Loop energies are not included, so `stem_dg` essentially measures helix stability 
and is meant to compare hits of the same structure pattern.
By default, hits that share base-paired positions are resolved by keeping the hit with the lowest `stem_dg` 
(ties are broken by more base pairs, then shorter spacer, then upstream position).
Hits that share only unpaired positions (spacer or pattern nucleotides) are both kept. 
To report all hits instead, use `--regex-allow-overlaps`.
Note that only bracket positions are treated as base pairs, so specified pattern nucleotides 
(e.g. `GGC(.)GCC`) do not contribute to `stem_dg`, nor to `--regex-min-gc` and `--regex-max-gu`.

Here is an example for the structure pattern `((((.))))` (`--regex-spacer-min 3 --regex-spacer-max 8`) 
on the sequence `AAGGCCCTTTTCAGGGCCAA` (containing the histone mRNA stem-loop). With `--regex-allow-overlaps`, 
5 hits are reported:

| Hit sequence | # base pairs | Spacer length | `stem_dg` |
|---|---|---|---|
| `AAGGCCCTTTT` | 4 | 3 | -1.0 |
| `GGCCCTTTTCAGGGCC` | 4 | 8 | -10.0 |
| `GCCCTTTTCAGGGC` | 4 | 6 | -10.0 |
| `CCCTTTTCAGGG` | 4 | 4 | -8.2 |
| `CCTTTTCAGGG` | 4 | 3 | -5.5 |

As all of them share base-paired positions, by default only the most stable hit (`GCCCTTTTCAGGGC`, 
`stem_dg` -10.0, shorter spacer than the tied `GGCCCTTTTCAGGGCC` hit) is reported.
To further extend stems as long as bases pair, `--regex-maximal-stems` can be enabled.
This works for stems that do not have specified pattern nucleotides next to them (e.g. `((((.))))` works inwards and outwards, 
while `((((A.R))))` only works outwards etc.). Inward extension respects set `--regex-spacer-min`, so extension is stopped 
once `--regex-spacer-min` is reached. In the above example, `--regex-maximal-stems` 
will thus report the full 6 bp histone stem-loop hit (`GGCCCTTTTCAGGGCC`, spacer length 4, `stem_dg` -14.9).
For structure pattern hits, the output BED file of motif hits (`motif_hits.rbpbench_search.bed`) 
contains the negative `stem_dg` in column 7 (i.e., the higher, the more stable the stem), 
followed by -1.0 (column 8), and the GC and GU base pair fractions (columns 9 and 10).

#### Genomic regions

Genomic input regions have to be provided in BED format. The first 6 columns 
are mandatory and are expected to mean the following: chromosome ID, 
genomic region start position (0-based index),
genomic region end position (1-based index), 
region ID, region score, region strand (plus(+) or minus(-) strand).
Here's a valid input example from the `test` folder:

```
$ head -5 eclip_clipper_idr/PUM1_K562_IDR_peaks.bed 
chr20	62139082	62139128	PUM1_K562_IDR	3.43241573178832	-
chr20	62139146	62139197	PUM1_K562_IDR	3.35874858317445	-
chr7	6156853	6157005	PUM1_K562_IDR	4.85347590189745	+
chr15	82404676	82404753	PUM1_K562_IDR	4.1721908622051	+
chr1	19094999	19095025	PUM1_K562_IDR	5.11052671530143	-
```

Additional columns (> 6) will be ignored, although the region score column 
can be different from column 5 (default). You can specify which column should be used 
as region score via `--bed-score-col` (used for Wilcoxon rank-sum test and optionally for 
filtering out regions by `--bed-sc-thr`).
Before motif search, the input regions are filtered and optionally extended via `--ext` 
(e.g. `--ext 20` for up- and downstream extension of 20 nt or `--ext 30,10` for different up- 
and downstream extension).
Regions with invalid chromosome IDs are removed. Furthermore, duplicated regions are merged 
into one region (same chromosome ID + start + end + strand).

#### Transcript regions

Transcript region input is also supported (`rbpbench searchrna`, `rbpbench enmo`, `rbpbench nemo`).
Here the input regions look the following:
```
ENST00000645463	100	150	s1	0	+
ENST00000645463	300	350	s2	0	+
ENST00000561978	450	500	s3	0	+
```

The defined transcript IDs need to be present in the supplied GTF file (`--gtf`).
This allows motif search and subsequent statistics (enrichment, co-occurrence, GO term analysis etc.) 
directly on the transcript regions, which enables us to examine motif binding directly on the 
spliced transcripts.

#### Genomic sequences

Genomic sequences have to be provided in FASTA format. For example, the human 
genome sequence (`hg38.fa`) can be obtained from [here](https://hgdownload.cse.ucsc.edu/goldenpath/hg38/bigZips).
To download in the command line and unpack:

```
wget https://hgdownload.cse.ucsc.edu/goldenpath/hg38/bigZips/hg38.fa.gz
gunzip hg38.fa.gz
```

#### Genomic annotations

Many of the statistics require a genomic annotations file in GTF format in order to be generated. 
RBPBench was tested mainly using GTF files downloaded from [Ensembl](http://www.ensembl.org/info/data/ftp/index.html), 
but you can also provide a GTF file from  e.g. [GENCODE](https://www.gencodegenes.org/human/). 
For the examples we downloaded the following GTF file:

```
wget https://ftp.ensembl.org/pub/release-112/gtf/homo_sapiens/Homo_sapiens.GRCh38.112.gtf.gz
```

#### User-provided motif search

Both sequence (MEME motif format) and structure (covariance model .cm) motifs can be supplied by the user 
on top of the database RBPs (using `--rbps USER` option together with `--user-meme` or `--user-cm`).
This way, the motifs can be used together with the database motifs for search and comparative statistics.
For example, to supply a structure motif (SLBP) via `--user-cm` (the example motif files can be found in the RBPBench repository subfolder `RBPBench/test`):

```
rbpbench search --in SLBP_K562_IDR_peaks.bed --rbps USER --out SLBP_user_search_out --genome hg38.fa --user-cm SLBP_USER.cm --user-rbp-id SLBP_USER
```

In the same way, we can supply sequence motif(s) (PUM1) via `--user-meme`, and e.g. also combine it with any of the database RBPs (here PUM2 and RBFOX2):

```
rbpbench search --in eclip_clipper_idr/PUM1_K562_IDR_peaks.bed --rbps USER PUM2 RBFOX2 --out PUM1_user_search_out --genome hg38.fa --user-meme PUM1_USER.meme --user-rbp-id PUM1_USER
```

Note that the MEME motif(s) should be stored in plain text format. Here a header section is followed by any number of motif blocks. An example for a simple motif (`ACGT`) with the header section followed by the motif block:

```
MEME version 5

ALPHABET= ACGT

strands: +

Background letter frequencies
A 0.250000 C 0.250000 G 0.250000 T 0.250000

MOTIF motif_id
letter-probability matrix: alength= 4 w= 4 nsites= 20 E= 0
1.0 0.0 0.0 0.0
0.0 1.0 0.0 0.0
0.0 0.0 1.0 0.0
0.0 0.0 0.0 1.0
```

The header part is mostly optional for RBPBench (except for modes `rbpbench enmo` and `rbpbench nemo`!). Default background letter frequencies can be defined via `--fimo-ntf-mode` or supplied via `--fimo-ntf-file`. A motif block needs to start with the line `MOTIF`. The following `motif_id` string is used as the motif ID in RBPBench. After the `letter-probability matrix ..` line (format details [here](https://meme-suite.org/meme/doc/meme-format.html#min_motif_pspm)), the actual nucleotide probabilities are given (each line for one position, with the order: `A C G T`).


#### Custom motif database

Apart from the built-in motif database and the option of user-supplied RBP motifs, 
it is also possible to define a custom motif database, which can then be applied just like the built-in motif database. 
The following command line parameters deal with defining a custom motif database:

```
  --custom-db str       Provide custom motif database folder. Alternatively, provide single files via --custom-db-meme, 
                        --custom-db-cm, --custom-db-info
  --custom-db-id str    Set ID/name for provided custom motif database via --custom-db (default: "custom")
  --custom-db-meme str
                        Provide custom motif database MEME/DREME motif format file (plain text format, not XML) containing 
                        sequence motifs
  --custom-db-cm str    Provide custom motif database covariance model (.cm) file containing covariance model(s)
  --custom-db-info str  Provide custom motif database info table file containing RBP ID -> motif ID -> motif type assignments
```

The database can be input as a folder (`--custom-db db_folder_path`), which needs to contain an `info.txt` file, 
as well as a sequence motifs file (`seq_motifs.meme`, MEME motif format), and/or
a structure motifs file (`str_motifs.cm`, covariance model format), and/or 
a regex motifs file (`regex_motifs.tsv`, see [regex motifs](#regex-motifs-in-motif-databases) below). 
The `info.txt` is a table file containing the RBP ID to motif ID mappings. 
Here is an example of a valid `info.txt` (minimum 3 columns required: RBP_motif_ID, RBP_name, Motif_type) file content:

```
$ cat db_folder_path/info.txt
RBP_motif_ID	RBP_name	Motif_type
A1CF_1	A1CF	meme
A1CF_2	A1CF	meme
ACIN1_1	ACIN1	meme
ACIN1_2	ACIN1	meme
ACO1_1	ACO1	meme
RF00032	SLBP	cm
```

You can also specify additional columns, which are used for the internal default databases, and are taken into account, 
e.g., when filtering by [RBP functions](#rbp-functions), or when providing literature references in the HTML report files:

```
RBP_motif_ID	RBP_name	Motif_type	Organism	Gene_ID	Function_IDs	Reference	Experiment	Comments
A1CF_1	A1CF	meme	human	ENSG00000148584	RM;RSD;RE	31724725;10669759	RBNS_ENCODE;RBPDB	-
A1CF_2	A1CF	meme	human	ENSG00000148584	RM;RSD;RE	31724725	RBNS_ENCODE	-
ACIN1_1	ACIN1	meme	human	ENSG00000100813	-	27365209	iCLIP	-
ACIN1_2	ACIN1	meme	human	ENSG00000100813	-	27365209	iCLIP	-
ACO1_1	ACO1	meme	human	ENSG00000122729	RSD;TR	8021254	cisBP-RNA	-
RF00032	SLBP	cm	human	ENSG00000163950	TEP;VRR	34086933	catRAPID_omics_v2.1	-
```

`Motif_type` defines whether a motif is a sequence motif (`meme`, expected to be found in `seq_motifs.meme`), 
a structure motif (`cm`, expected to be found in `str_motifs.cm`), or a regex motif (`regex`, expected to be found in `regex_motifs.tsv`).
An ID / name for the custom database can be defined as well via `--custom-db-id`.
Alternatively, the files can be input separately via `--custom-db-info`, 
`--custom-db-meme`, and `--custom-db-cm`. For example, all human RBP motifs from [CISBP-RNA](https://cisbp-rna.ccbr.utoronto.ca) can be found in the `test/` folder, and we can simply use them as a custom database like this:

```
rbpbench search --in input_sites.bed --genome hg38.fa --out test_cisbp_rna_search_out --rbps ALL --ext 10 --custom-db-meme cisbp_rna_human_rbp_motifs.meme --custom-db-info cisbp_rna_human_rbp_motifs.info.txt --motif-min-len 6 --motif-max-len 7
```
Here we also filter the input sequence motifs by length to allow only motifs of length 6 or 7 nt to be included in the search.

The MEME motif database file (given via `--custom-db-meme`) should be in plain text format. Here a header section (optional except for `rbpbench nemo` and `rbpbench enmo`) is followed by any number of motif blocks. An example for two simple motifs (`ACGT`, `TGCA`) without the header and two motif blocks:

```
MOTIF motif1 rbp1
letter-probability matrix: alength= 4 w= 4 nsites= 20 E= 0
1.0 0.0 0.0 0.0
0.0 1.0 0.0 0.0
0.0 0.0 1.0 0.0
0.0 0.0 0.0 1.0

MOTIF motif2 rbp1
letter-probability matrix: alength= 4 w= 4 nsites= 20 E= 0
0.0 0.0 0.0 1.0
0.0 0.0 1.0 0.0
0.0 1.0 0.0 0.0
1.0 0.0 0.0 0.0
```

Default background letter frequencies for motif search can be defined via `--fimo-ntf-mode` or supplied via `--fimo-ntf-file`. 
A motif block starts with `MOTIF`, followed by the motif ID and RBP ID strings. The motif + RBP ID combination tells RBPBench which motif belong to which RBP (here `rbp1` is represented by motifs `motif1` and `motif2`) and has to be unique (IDs have to match IDs in `--custom-db-info` table file).

##### Regex motifs in motif databases

Besides sequence motifs (MEME format) and structure motifs (covariance models), a motif database can also contain 
regular expressions (regex motifs, motif type `regex`). This is useful for binding preferences which are not well described 
by a position weight matrix or a covariance model, e.g. motifs with variable length spacers, or structure patterns 
(see [regular expressions](#regular-expressions)). Regex motifs are stored in a separate table file 
(`regex_motifs.tsv` inside the `--custom-db` folder, or `rbpbench/content/regex_motifs.<motif-db>.tsv` for the built-in databases), 
and are listed in the info table like the other motifs (with `Motif_type` set to `regex`):

```
$ cat db_folder_path/info.txt
RBP_motif_ID	RBP_name	Motif_type
RBFOX2_2	RBFOX2	meme
RBFOX2_RE1	RBFOX2	regex
RF00032	SLBP	cm
SLBP_RE1	SLBP	regex
G4_RE1	G4TEST	regex

$ cat db_folder_path/regex_motifs.tsv
RBP_motif_ID	Regex	Regex_type
RBFOX2_RE1	TGCATG	sequence
SLBP_RE1	((((((...))))))	structure
G4_RE1	G{3,}[ACGT]{1,7}G{3,}[ACGT]{1,7}G{3,}[ACGT]{1,7}G{3,}	sequence
```

`Regex_type` can be `sequence` (standard regex, IUPAC codes allowed), `structure` (structure pattern), 
or `auto` (or `-`, or column omitted: auto-detect, like `--regex-type 1`). Regex motifs are searched together with the other 
database motifs in all modes using the motif database (`search`, `batch`, `searchseq`, `searchlong`, `searchrna`, `searchlongrna`, 
`enmo`, `nemo`, `optex`), and their hits are counted for their RBP like sequence motif hits. 
Since all regex hits have the same score, they are not affected by `--fimo-pval` or `--greatest-hits`, 
and they are not filtered by motif length (`--motif-min-len`, `--motif-max-len`). Structure pattern regex motifs use 
the `--regex-*` search settings (e.g. `--regex-spacer-min`, `--regex-spacer-max`, `--regex-min-gc`), 
and, like structure patterns supplied via `--regex`, get a stem free energy (`stem_dg`) to resolve overlapping hits. 
In the HTML reports, regex motifs are shown with their regex string instead of a motif plot.
Note that a regex supplied via `--regex` can be used in addition to database regex motifs.
A small test database with sequence, structure, and regex motifs can be found in `test/ci/regex_test_db/`.
Built-in databases 1 and 2 contain 12 regex motifs (see [built-in motif databases](#built-in-motif-databases)).


If you have some short sequences or regular expressions (regexes), you can also quickly create a MEME format motif 
database out of these (alternatively use `rbpbench searchregex` which supports multiple regexes as input). Only thing needed is a table file containing regexes and associated RBP/motif IDs:

```
$ cat custom_motifs.tsv
rbp_id	motif_id	regex
RBPX	RBPX_1	AAA[CG]A
RBPX	RBPX_2	AAA[CGT]C
RBPY	RBPY_1	ACGT[ACGT]
```

To create the database folder, we use one of the helper scripts:

```
create_custom_meme_motif_db.py --in custom_motifs.tsv --out custom_db_out
```

Afterwards the folder can be used as described above via `--custom-db` option, and you can specify any RBPs or motifs you want to search for from the database:

```
rbpbench search --in genomic_regions.bed --genome hg38.fa --gtf Homo_sapiens.GRCh38.112.gtf.gz --rbps ALL --custom-db custom_db_out --out custom_db_search_out --ext 10 --plot-motifs --fimo-pval 0.005
```

Here we used `--plot-motifs` to visualize the motifs and `--rbps ALL`, meaning all motifs from the custom database are included in search. To search only for specific motifs from the specified database, simply add `--motifs RBPX_1 RBPX_2`. Note that RBPBench's default FIMO threshold to filter out motif hits is optimized for 6-nt or longer sequence motifs. If your motifs are shorter, consider setting a more relaxed threshold (e.g., like in the example `--fimo-pval 0.005`). However, keep in mind that a relaxed setting also results in predicting more non-perfect hits, especially for longer motifs.
You can easily check by inputting sequences with motifs you expect to be predicted into `rbpbench searchseq` with `--custom-db` option.


#### FIMO p-value thresholds and nucleotide frequencies

The default FIMO p-value threshold for filtering DREME/MEME motif hits is set to a value so that motifs with 6 positions or more are detectable,
because the default motif database contains motifs with 6 or more positions. Note that when you use shorter motifs, you likely will 
have to adapt the set threshold (option `--fimo-pval`) to get motif hits (motifs with < 6 positions naturally are less specific and will lead to a lot more hits).
Another way to control this is to set the minimum and maximum lengths of the motifs to be loaded from the database (by default all, 
define with `--motif-min-len`, `--motif-max-len`).
What p-value a motif hit reported by FIMO gets also depends on the set background nucleotide frequencies (FIMO option: `--bfile`). 
By default, frequencies obtained from human ENSEMBL transcripts (excluding introns, A most prominent nucleotide)
are used. You can change the preset via `--fimo-ntf-mode` (other options: transcripts including introns, or uniform distribution). 
Alternatively, you can provide your own background frequencies file via `--fimo-ntf-file`.

#### Filtering by expressed genes

In `rbpbench search`, the specified RBP motifs can be further filtered by a list of expressed genes,
provided via `--exp-gene-list`. This way, only RBPs are selected for search which are also expressed 
in a specific condition. The format of the given `--exp-gene-list` file should be one gene ID per line, 
and the gene ID needs to be from ENSEMBL with no version numbers. For example:

```
$ cat expressed_genes.txt
ENSG00000099783
ENSG00000100320
...
```

Furthermore, the genomic input regions BED file (`--in`) can be filtered by those regions (`--exp-gene-filter`), 
to only keep `--in` regions overlapping with the expressed genes. In some cases it might also be interesting 
to only keep `--in` regions that do NOT overlap with the expressed genes (`--exp-gene-filter-mode 2`).


### Outputs

RBPBench depending on the mode outputs various useful output files (e.g. motif hits BED, 
region annotations, hit statistics files, HTML reports with statistics and visualizations).

#### Hit statistics table files

RBPBench's motif search modes (e.g. `rbpbench search`, `rbpbench batch`) 
output hit statistics table files which can later be used to 
do comparisons between peak callers or other specified conditions (e.g., cell types, CLIP-seq protocols).
RBPBench  outputs the RBP binding motif hit statistics into two table files 
stored in the results output folder (`--out`):

```
RBP hit stats .tsv:
results_output_folder/rbp_hit_stats.tsv
Motif hit stats .tsv:
results_output_folder/motif_hit_stats.tsv
```

The first file (RBP hit stats) contains comprehensive hit statistics for each RBP 
(one row per RBP), 
while the motif hits stats file contains hit statistics for each single motif hit 
(one row per motif hit).

The RBP hit statistics file `rbp_hit_stats.tsv` contains the following columns:


| Column name | Description |
|:--------------:|:--------------:|
| data_id | Set Data ID (`--data-id`). More [here](#comparing-different-search-results) |
| method_id | Set method ID (`--method-id`). More [here](#comparing-different-search-results) |
| run_id | Set run ID (`--run-id`) |
| motif_db | Selected motif database for search (`--motif-db`) |
| rbp_id | RBP ID (i.e., RBP name), e.g. `PUM1` |
| c_regions | Number of input genomic regions used for search (after filtering and extension operations) |
| mean_reg_len | Mean length of genomic regions |
| median_reg_len | Median length of genomic regions |
| min_reg_len | Minimum length of genomic regions |
| max_reg_len | Maximum length of genomic regions |
| called_reg_size | Called size of genomic regions (including overlaps) |
| effective_reg_size | Effective size of genomic regions (removed overlaps) |
| c_reg_with_hits | Number of regions with motif hits from rbp_id |
| perc_reg_with_hits | Percentage of regions with motif hits from rbp_id |
| c_motif_hits | Total number of motif hits from rbp_id |
| c_uniq_motif_hits | Number of unique motif hits from rbp_id (removed double counts) |
| c_uniq_motif_nts | Number of unique motif nucleotides from rbp_id (removed overlaps) |
| perc_uniq_motif_nts_cal_reg | Percentage of unique motif nucleotides over called region size |
| perc_uniq_motif_nts_eff_reg | Percentage of unique motif nucleotides over effective region size |
| uniq_motif_hits_cal_1000nt | Number of motif hits over 1000 nt of called region size |
| uniq_motif_hits_eff_1000nt | Number of motif hits over 1000 nt of effective region size |
| wc_pval | [Wilcoxon rank-sum test p-value](#input-region-score-motif-enrichment-statistics) to test whether motif hit regions tend to feature higher scores | 
| effect_size | [Effect size](#input-region-score-motif-enrichment-statistics) (common language effect size) for Wilcoxon rank-sum test (0.5: no effect, also used if rbp_id has no hit regions) |
| seq_motif_ids | Sequence motif IDs. Empty (`-`) if rbp_id has no sequence motifs  | 
| seq_motif_hits | Sequence motif hit counts (count for each motif ID) | 
| str_motif_ids | Structure motif IDs. Empty (`-`) if rbp_id has no structure motifs  | 
| str_motif_hits | Structure motif hit counts (count for each motif ID) | 
| internal_id | Internal ID (unique for each rbp_id run), used for connecting table results  | 


The motif hit statistics file `motif_hit_stats.tsv` contains the following columns:

| Column name | Description |
|:--------------:|:--------------:|
| data_id | Set Data ID (`--data-id`). More [here](#comparing-different-search-results) |
| method_id | Set method ID (`--method-id`). More [here](#comparing-different-search-results) |
| run_id | Set run ID (`--run-id`) |
| motif_db | Selected motif database for search (`--motif-db`) |
| region_id | Genomic region ID containing the hit, e.g. `chr1:228458485-228458560(+)` |
| rbp_id | RBP ID (i.e., RBP name), e.g. `SLBP` |
| motif_id | Motif ID |
| chr_id | chromosome ID |
| gen_s | genomic motif hit start (1-based) |
| gen_e | genomic motif hit end (1-based) |
| strand | Chromosome strand (+ or - strand) |
| region_s | region motif hit start (1-based) |
| region_e | region motif hit end (1-based) |
| region_len | Region length |
| uniq_count | Unique motif hit count |
| fimo_score | FIMO score (for sequence motif hits) |
| fimo_pval | FIMO p-value (for sequence motif hits) |
| cms_score | cmsearch score (for structure motif hits) |
| cms_eval | cmsearch e-value (for structure motif hits) |
| matched_seq | matched motif hit sequence |
| internal_id | Internal ID (unique for each rbp_id run), used for connecting table results  | 


#### Motif hits BED files

Motif hits are also output in BED format in each search mode. 
This together with the input regions BED allows for quick studying of motif occurrences 
in a genome viewer (e.g., [IGV](https://software.broadinstitute.org/software/igv/)). 
Additionally, the motif hits BED file can be further filtered by matched sequence (BED column 12) 
or genomic region annotation (BED column 11 if `--gtf` was provided, e.g. filter by `3'UTR` to keep only
3'UTR hits). These motif hit regions can then again be used as search mode input regions, allowing 
for refined hypothesis testing.

There are various settings for controlling motif hit search. E.g., a FIMO p-value threshold for reporting
sequence motif hits (`--fimo-pval`), or a CMSEARCH bit score threshold for reporting structure motif 
hits (`--cmsearch-bs`, also see `--cmsearch-mode`). Furthermore, `--greatest-hits` enabled 
results in only the best hit (lowest p-value, highest bit score) being reported for each input region.



### Statistics

#### Input region score motif enrichment statistics

Given a set of input regions with associated scores (by default BED column 5 is used, change via `--bed-score-col`),
RBPBench for each selected RBP checks whether motif-containing input regions 
have significantly higher scores (using Wilcoxon rank-sum test).
This means that a low test p-value for a given RBP indicates that higher-scoring regions are more likely to contain motif hits of the respective RBP. If we assume that the score (e.g. log2 fold change) is somehow correlated with RBP binding affinity,
the test thus can give clues on which RBPs preferentially bind to the provided regions.
Note that the test is only informative if the scores are themselves informative w.r.t. RBP binding (e.g., not all the same), 
or e.g. if not all or too many of the input regions contain motif hits. 
For p-value interpretation, the test **effect size** (common language effect size) is provided as well. 
It has a range from 0 to 1, and denotes the probability that a randomly chosen hit region has a higher score than a randomly chosen non-hit region (ties count half). 
An effect size of 0.5 means there is no effect, > 0.5 means hit region scores tend to be higher, and < 0.5 means hit region scores tend to be lower 
(e.g., 0.75 means that in 75% of hit / non-hit region pairs, the hit region has the higher score). 
RBPs without hit regions get an effect size of 0.5.

Since longer regions are more likely to contain motif hits, and region length is often correlated with the score (e.g. CLIP-seq peak length 
with peak significance), the plain test can be biased. Therefore, if region lengths differ, RBPBench (`rbpbench search`, `rbpbench batch`, 
`rbpbench searchrna`) additionally reports a **length-stratified** version: regions are split into up to 5 length quantile strata, and only regions 
of similar length are compared (van Elteren test, i.e., stratified Wilcoxon rank-sum test, plus pooled within-stratum effect size). 
E.g., for ELAVL1 eCLIP peaks (K562, 8,830 peaks), motif-containing peaks were longer (median 83 vs 49 nt), and peak length was negatively correlated 
with the peak score (Spearman -0.11). The plain test showed no effect (p = 0.99, effect size 0.48), the length-stratified test a significant one 
(p = 0.025, effect size 0.51). Likewise for QKI (p = 0.11 vs 0.0073). Tables in the HTML reports are sorted by the length-stratified p-value 
(change via `--wrs-sort 2`). The length-stratified results are output to `rbp_score_motif_stats.tsv` (`rbpbench search`) and 
`score_motif_stats.tsv` (`rbpbench batch`, RBP motifs and `--regex`).

In `rbpbench search` (RBP region score motif enrichment table, over RBPs) and `rbpbench batch` (over datasets), the score motif enrichment tables additionally contain Benjamini-Hochberg corrected q-values over all RBPs (search) or datasets (batch) 
(plain and length-stratified test), as well as the number of unique motif (or regex) hits per 1000 nt of input regions (overlapping regions merged). Unlike the percentage of 
hit regions, the latter does not depend on region length, and is thus better suited to compare datasets with different region lengths 
(e.g. from different peak callers). The regex RBP motif co-occurrence table (`--regex`) gives the log2 odds ratio (with 95% CI), 
a region length-adjusted log2 odds ratio (Mantel-Haenszel over up to 5 region length quantile strata) with the corresponding 
Cochran-Mantel-Haenszel test p-value, and q-values of the Fisher's exact test p-values (sorted by p-value, also output to 
`regex_rbp_cooc_stats.tsv`). E.g., for the ELAVL1 K562 eCLIP peaks and regex `TGTA.ATA`, the log2 odds ratio was 0.04, 
but -0.52 after length adjustment (neither significant), i.e., the slight co-occurrence is explained by region length.

The test results are output in the [output tables](#hit-statistics-table-files), as well as in the HTML reports.
The test can also check for significantly lower scores (change via `--wrs-mode`). Moreover, in `rbpbench batch`, 
the test can be applied for a user-defined regex (via `--regex`). This conveniently allows us to check, 
e.g. over all eCLIP datasets, whether a given regex is significantly enriched in any dataset (results again output to HTML report).


#### Co-occurrence statistics

To test for the co-occurrence of RBP motifs in a set of input regions, 
Fisher's exact test is applied, effectively counting the number of occupied and non-occupied regions 
for each pair of RBPs. This is done on the RBP level (`rbpbench search`, `rbpbench searchrna`),
meaning that all motifs assigned to the same RBP are aggregated in the statistic, 
but can also be done on the single motif level for a more fine-grained analysis (`rbpbench enmo`, `rbpbench nemo`). 
Co-occurrence results are output as interactive heat maps into the respective HTML reports.
Co-occurrence p-value threshold and multiple testing correction method can be adapted via 
`--cooc-pval-thr` and `--cooc-pval-mode` (default: Benjamini Hochberg). 
Moreover, Fisher exact test alternative hypothesis can be changed (`--fisher-mode`) from greater to 
two-sided or less, so instead of reporting
significantly higher co-occurrences, we can e.g. instead report significantly lower co-occurrences 
(i.e., the RBPs or motifs that tend NOT to co-occur together).
Since reported motifs between RBPs can often be very similar, a minimum median distance 
between the motif hits is required for a pair to be reported as significant (`--min-motif-dist`, default: 5 nt). 
For each region containing hits of both RBPs, the minimum distance between their motif hit centers is calculated, 
and the median over these regions is used. This allows us to ignore significant co-occurrences between very similar 
or overlapping motifs (i.e., the same sites matched by both motifs, which are reported as not significant in the heat map). 
The hover box also shows the percentage of co-hit regions with overlapping hits (closest hits within 5 nt).

Since with many input regions even weak co-occurrences become highly significant, an effect size is reported as well: 
the log2 odds ratio of the co-occurrence (with 95% confidence interval). Unlike the p-value, the odds ratio does not depend 
on the number of regions, and (unlike the phi coefficient, also shown in the hover box) it does not depend on how frequent the two motifs are, 
so it can be compared across RBP pairs. By default, pairs need a log2 odds ratio >= 1 (i.e., co-occurrence odds at least 2-fold increased, `--cooc-min-log2-or`) 
and >= 5 co-hit regions (`--cooc-min-hit-regions`) to be reported as significant. The heat map can also be colored by log2 odds ratio instead of -log10 p-value (`--cooc-color-mode 2`).
Moreover, longer regions tend to contain more motif hits of any RBP, which can lead to co-occurrences simply due to 
region length differences. Therefore, a length-adjusted log2 odds ratio (Mantel-Haenszel, over 5 region length strata) 
and the corresponding Cochran-Mantel-Haenszel (CMH) test p-value are reported as well. Setting `--cooc-test 2` uses the CMH test 
(and the length-adjusted odds ratio for filtering and coloring) instead of Fisher's exact test. 
All statistics are also output to the co-occurrence statistics table (`rbp_cooc_stats.tsv` / `motif_cooc_stats.tsv`).
Another way of influencing co-occurrences
is to filter the input regions by their region score (if the score is meaningful), which can 
be done via `--bed-sc-thr`.

Considering the single motif level co-occurrences (`rbpbench enmo`, `rbpbench nemo`), 
co-occurrence attribution is more strict, since it is only checked for motifs which are significantly enriched 
in the input regions (details [here](#input-region-motif-enrichment-statistics)). 
Furthermore, in addition to `--min-motif-dist`, co-occurrences can be filtered 
by motif pair similarity (`--motif-sim-thr`), which 
allows us to focus on co-occurrences with more dissimilar motifs. 
How similarity is measured is set by `--motif-sim-mode`:

- `--motif-sim-mode 1` (default): TOMTOM similarity (-log10 p-value) between MEME sequence motifs (PWMs).
Structure (CM) and regex motifs cannot be compared this way, so pairs involving them are never filtered, and they are left out of the
motif similarity PCA plots. The reports list the significant motifs this applies to.
- `--motif-sim-mode 2`: hit overlap similarity between motifs of all types (sequence, structure, regex), calculated from the
hits found in the input and background regions of the run. For motifs A and B, similarity = (# A hits overlapping a B hit + # B hits overlapping an A hit) / (# A hits + # B hits),
ranging from 0 (hits never overlap) to 1 (every hit overlaps a hit of the other motif). Two hits overlap if the overlap covers at least
`--motif-sim-min-ol` (default 0.5) of the shorter hit. `--motif-sim-thr` then is a value between 0 and 1 (e.g. 0.5).
Note that this similarity measures shared binding sites in the given data, not similar motif definitions: motifs with
few hits give noisy values, and a long structure motif hit can contain hits of unrelated short sequence motifs.


#### K-mer enrichment statistics

To obtain individual k-mer enrichment statistics in `rbpbench search` mode, observed k-mer frequencies of input regions (foreground) are compared to their expected annotation-matched background frequencies. These are computed (details [below](#k-mer-fold-change-value-calculation)) by using background frequencies from reference genome annotations together with the observed genomic region annotations of the input regions (defined via supplied `--gtf` file). For example, an input region located partially in CDS and 3'UTR leads to different expected k-mer frequencies/counts compared to a region located in CDS only. 
This background correction helps to differentiate between k-mer content potentially relevant for RBP binding and k-mer content that is simply very common in input regions from a certain genomic annotation background. By observing k-mers of different lengths, we can further check if binding depends more on low-order sequence composition (1-mer and 2-mer differences foreground vs background), or also on higher-order sequence motifs (5-mer or 6-mer differences). Three different fold change values are used to assess k-mer enrichment:

* **Foreground / background fold change (FG/BG)**: Measures the overall enrichment of a k-mer in the foreground relative to the annotation-matched background ([calculation](#k-mer-fold-change-value-calculation)).
* **Foreground / Markov model fold change (FG/MM)**: Measures the enrichment of a k-mer beyond what is expected from foreground low-order composition ([calculated](#modeling-low-order-sequence-composition) by first-order Markov model using observed foreground 1-/2-mer frequencies). A high value indicates higher-order sequence enrichment that cannot be fully explained by low-order composition.
* **Markov model / background fold change (MM/BG)**: Measures the shift in expected k-mer frequency caused by the foreground low-order composition relative to the annotation-matched background. A high value indicates that the foreground low-order composition favors the k-mer.

To make enrichment and depletion symmetric around zero, log2 fold change values are used in the output statistics and plots (`~ 0` → no enrichment, `> 0` → enrichment, `< 0` → negative enrichment / depletion). The following tables describe the meaning of these values and how to interpret them individually and combined.


**Table:** Interpretation of the three different fold change values for a specific k-mer (typically k>=5 for higher-order enrichment check).
Foreground low-order composition: 1-/2-mer composition of input regions.


| Value | Intuitive meaning | If > 0 |
|---|---|---|
| **FG/BG log2FC** | Is the k-mer enriched in the **actual foreground** relative to the annotation-matched background? | Yes, the k-mer is enriched in the input regions relative to matched genomic sequence |
| **FG/MM log2FC** | Is the k-mer observed more often than expected from the **foreground low-order composition**? | Yes, low-order composition alone cannot fully explain its observed frequency; there is higher-order enrichment |
| **MM/BG log2FC** | Does the **foreground low-order composition** make this k-mer more expected than the annotation-matched background does? | Foreground 1-/2-mer composition favors this k-mer relative to BG |


**Table:** Interpretation of different fold change value combinations for a specific k-mer (typically k>=5 for higher-order enrichment check). 
Label *high* means that the k-mer has a positive value and ranks among the top k-mers in the respective background statistics table (tables shown in HTML report). Label *low* means low positive value, possibly close to zero.

| FG/BG log2FC | FG/MM log2FC | MM/BG log2FC | Interpretation |
|-------------:|-------------:|-------------:|----------------|
| high | low | high | mainly compositional enrichment |
| high | high | low | mainly higher-order/motif-like enrichment |
| very high | high | high | both compositional and higher-order preference |
| high | very high | negative | strong higher-order enrichment despite unfavorable low-order composition |
| high | negative | very high | purely compositional enrichment |


Full fold change statistics (k=1..6, for all non-zero k-mers) can be found in *kmer_enrichment_stats.tsv* output table (inside `rbpbench search` output folder). Note that if the number of input regions (`rbpbench search --in`) is small, computed k-mer fold change values can become more inaccurate / unrealistically high due to a lack of foreground k-mer positions. In these cases a maximum set k of 5 both for the tables and plots (`--kmer-enr-k 5 --kmer-enr-plot-k 5`) could work better.



#### K-mer fold change value calculation

To calculate the foreground (FG) / background (BG) fold change value (i.e., observed k-mer count / expected k-mer count), we need to calculate the expected count.
Whereas the observed count FG is simply how many times the k-mer occurs in the input regions, the expected count BG is obtained by recording 
for each annotation class the number of k-mers in the foreground, and multiply this by the background frequency of the k-mer from the annotation class, 
obtained from reference genome annotations (default annotation used: "human (gencode v50)" GTF file).
Formally, the expected count of a k-mer is calculated as:

$$
E_m = \sum_{a \in A} N_a^{FG} \cdot f_{m,a}^{BG}
$$

where:

- $E_m$: Expected count of k-mer $m$ in the foreground (input regions).
- $A$: Set of genomic annotation classes occurring in the foreground (e.g., CDS, 3′UTR, intron).
- $N_a^{FG}$: Total number of valid foreground k-mer positions assigned to annotation $a$.
- $f_{m,a}^{BG}$: Background frequency of k-mer $m$ in annotation $a$.


For example, suppose we have the 5-mer `TGCAT`, and the input regions contain:

| Annotation | FG k-mer positions | BG frequency of TGCAT | Expected count |
|------------|-------------------:|----------------------:|---------------:|
| CDS        | 30,000             | 0.0020                | 60             |
| 3′UTR      | 50,000             | 0.0010                | 50             |
| Intron     | 20,000             | 0.0005                | 10             |
| **Total**  | **100,000**        |                       | **120**        |

The expected count of `TGCAT` is calculated as:

$$E_{\mathrm{TGCAT}} = 30000 \cdot 0.002 + 50000 \cdot 0.001 + 20000 \cdot 0.0005 = 120$$


If `TGCAT` is observed 240 times in the foreground, the fold change relative to the annotation-matched background is:

$$
FC_{FG/BG} = \frac{240}{120} = 2
$$

And the corresponding log2 fold change is:

$$
\log_2 FC_{FG/BG} = \log_2(2) = 1
$$

Thus, `TGCAT` is **2× more frequent than expected** from the annotation-matched genomic background.

In the current implementation, a variety of different annotation classes are considered for calculating expected k-mer counts / frequencies, including 
`CDS`, `3'UTR`, `5'UTR`, numerous ncRNA classes, 
individual intron subclasses (`intron_5SS_100`, `intron_3SS_100`, `intron_1-200`, `intron_201-1000`, `intron_1001-5000`, `intron_5001-10000`, `intron_10001-plus`) 
to separate 5'/3' splice sites and various intron length groups,
, as well as different border classes (transitions between annotations, like intron to exon, UTR to CDS, transcript to gene region etc.).


#### Modeling low-order sequence composition

To calculate the expected count for a k-mer based on the low-order (1-/2-mer) sequence composition of the foreground sequences (i.e., input regions), 
a first-order Markov model (MM) is used. The expected frequency of a k-mer $m = x_1x_2\dots x_k$ is calculated as:

$$
P_{MM}(m) = P(x_1) \prod_{i=2}^{k} P(x_i \mid x_{i-1})
$$

where:

- $P(x_1)$: Frequency of the first nucleotide in the foreground sequences.
- $P(x_i \mid x_{i-1})$: Conditional probability of nucleotide $x_i$ following nucleotide $x_{i-1}$, estimated from foreground 2-mer counts.
- $P_{MM}(m)$: Expected frequency of k-mer $m$ under the first-order Markov model.

For example, the expected frequency of the 5-mer `TGCAT` is:

$$
P_{MM}(\mathrm{TGCAT}) =
P(T) \cdot P(G \mid T) \cdot P(C \mid G) \cdot P(A \mid C) \cdot P(T \mid A)
$$

The expected count is obtained by multiplying this probability by the total number of valid foreground k-mer positions:

$$
E_m^{MM} = N_{FG} \cdot P_{MM}(m)
$$

Combining this expected count (MM) with the [above](#k-mer-fold-change-value-calculation) calculated counts (FG, BG) gives us **FG/MM log2FC** and **MM/BG log2FC** (value descriptions [here](#k-mer-enrichment-statistics)).



#### Hairpin loop scanner

The k-mer enrichment region plots in the `rbpbench search` HTML report also include a hairpins track, 
showing small, stable stem-loops (e.g. histone stem-loop bound by SLBP) found in the plotted input regions.
Small hairpin loops are found by checking every sequence position as hairpin loop start (loop lengths 3 to 8 nt, any loop sequence), 
with the restriction that the closing bases can pair. Outward extension from the closing base pair continues 
(Watson-Crick and G-U pairs), up to 10 base pairs, and stems with at least 7 base pairs can contain one 
mismatch or 1 nt bulge (with at least 2 base pairs on both sides). 
For each candidate loop (i.e., each closing pair), the stem variant with the lowest free energy is kept, 
considering stems with 5 to 10 base pairs, with or without defect (on equal energy, the longer stem is kept).
Overlapping hairpins (sharing at least one position between their outermost base pairs, loop included) 
are resolved by keeping the most stable ones.
Hairpin free energies (kcal/mol, 37°C) are computed with a simplified nearest neighbor model using 
Turner 2004 parameters (as in ViennaRNA): stacking energies, terminal A-U/G-U penalties, bulge and 1x1 mismatch energies, 
hairpin loop initiation and terminal mismatch energies, plus special hairpin loop energies (e.g., for stable tetraloops). 
Dangling ends and the structural context outside the hairpin are not considered. 
Hairpins with a free energy <= -5.0 kcal/mol are reported. 


#### Input region motif enrichment statistics

Not to be confused with the region score statistic [above](#input-region-score-motif-enrichment-statistics), 
input region motif enrichment statistics are calculated in the modes `rbpbench enmo`, `rbpbench nemo`, 
using the motif occurrences in the input region dataset and comparing it to their occurrences 
in a background dataset (again via Fisher's exact test). The background set can be generated in 
various ways, either by sampling from foreground (input region) annotation-matched background regions (default, `--bg-mode 1`),
by sampling completely random background regions from the genome or transcriptome (`--bg-mode 2`),
or by shuffling the input sequences (`--bg-mode 3`).
Various options to modify background set generation exist: 
`--bg-min-size` to sample additional background regions; 
`--bg-mask-bed` to define regions from which no background regions should be sampled;
`--bg-incl-bed` to define regions from which to sample background regions (only effective with `--bg-mode 2`);
`--bg-shuff-factor`, `--bg-shuff-k` to customize shuffling;
and some more options (`--bg-mask-blacklist`, `--random-seed`, check `rbpbench enmo -h` for details).
Similarly to the co-occurrence statistics, p-value threshold and multiple testing correction method 
can be adapted (`--enmo-pval-thr`, `--enmo-pval-mode`, `--nemo-pval-thr`, `--nemo-pval-mode`), 
and `--fisher-mode` is also available.

The background sites match the input sites in length (and for `--bg-mode 1` in region annotation), but not in sequence composition. 
`rbpbench enmo` therefore shows a table comparing input and background sites (number, median length, GC content, region annotation percentages), 
and reports GC content-adjusted statistics in addition to Fisher's exact test: a Mantel-Haenszel log2 odds ratio over up to 5 GC content 
quantile strata (of input + background sites), next to the unadjusted log2 odds ratio, plus the Cochran-Mantel-Haenszel test q-value 
(BH-corrected). These are informative only: significance and sorting are still based on Fisher's exact test. If the adjusted log2 odds ratio is much 
closer to 0 than the unadjusted one, the enrichment is largely explained by GC content differences. E.g., for ELAVL1 eCLIP peaks (K562, `--rbps ALL`, `--ext 10`), 
input sites had a mean GC content of 34.2% vs 41.8% in the background. The U-rich ELAVL motifs stayed strongly enriched (ELAVL1_2: log2 odds ratio 4.24 vs 4.02 adjusted), 
while 10 of 105 significant motifs were no longer supported after adjustment (e.g. CAPRIN1_1: 0.36 vs -0.64). For motifs with strong GC content, the adjustment 
can be too strong, since the motif itself increases the site GC content. The adjusted statistics are not calculated for `--bg-mode 3` (di-nucleotide 
shuffling keeps GC content) and can be disabled via `--disable-gc-adj` (also output to `motif_enrichment_stats.tsv`). 
The k-mer distribution plots (input vs background) give the log2 ratio of input over background k-mer percentages in the hover box.
`rbpbench nemo` reports the same comparison table and GC content-adjusted statistics, calculated on the context regions without the input sites 
(i.e., only the sequence parts where motif hits are counted).




#### Additional region annotations

Additional region annotation statistics are output in the HTML reports of `rbpbench search` and `rbpbench batch`. These include 
the percentages of input regions that overlap with: regions outside of gene regions, putative promoter regions, as well as user-defined
regions (via `--add-annot-bed`, with the option `--add-annot-comp` to use the complement of the provided regions). Promoter regions 
can be further defined via `--prom-ext` (by default using regions 1000 nt upstream to 100 nt downstream of the transcript start positions),
`--prom-min-tr-len` (minimum transcript length for promoter region extraction, by default all lengths), and `--prom-mrna-only` (using only mRNA transcript regions, by default all selected transcripts, details [here](#most-prominent-transcript-selection)). 
These statistics are useful to check whether the input regions are located in the expected genomic regions.
For example, high percentages of input regions located outside gene regions or inside promoter regions can point at dataset issues (assuming RBPs bind primarily to gene/transcript regions) or distinct protein functions (e.g., binding to nascent transcripts).





### Additional information

#### Handling genomic overlaps

As input genomic regions can overlap (also due to extending them via `--ext`), RBPBench 
considers both the called genomic region size as well as the effective genomic 
region size. While the called size ignores overlaps, the effective size 
only counts unique input regions (i.e., merging overlapping parts, only counting
them once). This also holds for the reported motif hits, where **unique** counts 
refer to effective counts. For example, a motif at a specific genomic location 
can appear several times in the input data. The unique count takes care of this 
and counts it only once. This is important e.g. when comparing the results 
of different peak callers. Another interesting statistic (full list of statistics and descriptions [here](#hit-statistics-table-files)) 
is e.g. the number of unique motif hits over 1000 nt of called and effective region size. 
This gives us an idea of how many motifs are included in the regions, normalized over 
the total size of the regions (called or effective size).


#### Comparing different search results

Both single (`rbpbench search`) and batch search (`rbpbench batch`) results 
(i.e., their output folders) can be combined and compared using `rbpbench compare`. 
What search results are going to be compared is defined by the set method and 
data IDs (in `rbpbench search` via `--method-id`, `--data-id`, 
in `rbpbench batch` best to use input table via `--bed`, see example [above](#motif-search-with-multiple-input-datasets)).
`rbpbench compare` essentially looks for compatible combinations in the provided search output folders.
There are two types of possible comparisons:

1. compare search results based on common data ID and RBP ID (thus comparing different methods IDs)
2. compare search results based on common method ID and RBP ID (thus comparing different data IDs)

So whenever there are search results encountered in the provided search output folders, 
`rbpbench compare` looks for cases where the RBP ID is the same, plus either the 
method ID or the data ID being fixed. For example, suppose we have the following table
that we can use as input to `rbpbench batch`:

```
cat batch_compare_test.batch_in.txt
PUM1	clipper_idr	k562_eclip	batch_compare_test/PUM1.k562_eclip.clipper_idr.bed
PUM1	dewseq_w100_s5	k562_eclip	batch_compare_test/PUM1.k562_eclip.dewseq_w100_s5.bed
RBFOX2	clipper_idr	hepg2_eclip	batch_compare_test/RBFOX2.hepg2_eclip.clipper_idr.bed
RBFOX2	clipper_idr	k562_eclip	batch_compare_test/RBFOX2.k562_eclip.clipper_idr.bed
```
Column 1 is the RBP ID, column 2 the method ID, column 3 the data ID, and column 4 the path 
to the BED file containing the genomic regions (typically binding regions of the RBP determined through CLIP-seq).
In this example, method ID describes the peak calling methods, while data ID describes the CLIP-seq protocol + cell type 
combination. From these, we get the following to comparisons:

1. compare the peak calling methods (i.e., their results) `clipper_idr`, `dewseq_w100_s5` with 
common data ID `k562_eclip` and RBP ID `PUM1`
2. compare the conditions (i.e., eCLIP on two cell types HepG2 and K562) `hepg2_eclip`, `k562_eclip` with common method ID `clipper_idr` and RBP ID `RBFOX2`

For the first comparison, we thus have two datasets (i.e., two different peak calling methods) that get compared, 
and for the second two datasets (i.e., two different conditions). Each comparison is output by `rbpbench compare` 
in a separate section of the output HTML file.



#### RBP functions

The selected RBPs can be further filtered by their annotated RBP functions prior to search.
Currently the following RBP functions appear in the database:

```
Function ID                     Function description
EJC                           Exon Junction Complex
MRP                             microRNA processing
MTR                    mitochondrial RNA regulation
PSG                        P-body / stress granules
RBT                    Ribosome & basic translation
RE                                       RNA export
RL                                 RNA localization
RM                                 RNA modification
RRP                                 rRNA processing
RSD                           RNA stability & decay
SNT                     snoRNA / snRNA / telomerase
SR                              Splicing regulation
SS                                      Spliceosome
TEP                               3' end processing
TR                           Translation regulation
TRR                                 tRNA regulation
VRR                            Viral RNA regulation
```

For example, to select all RBPs with annotated 3' end processing and RNA stability & decay functions, 
specify in any search mode `--rbps ALL --functions TEP RSD`.
To see which RBPs are assigned to which functions, run `rbpbench info`. 

The RBP functions were taken from [Van Nostrand et al. 2020](https://www.nature.com/articles/s41586-020-2077-3) (Supplementary Data 1, manual literature-based annotation of RBP functions). 
In motif databases 1 and 2, functions were added manually for 99 RBPs without functions in this source, based on literature and UniProt entries. 
The evidence for each of these RBPs can be found in `motif_db_check/rbp_functions_added.tsv`. 37 RBPs in these databases remain without annotated function.


#### GO term analysis

GO term (enrichment) analysis (GOA) can also be performed with RBPBench (see `--goa` and related options). 
What target genes are selected for enrichment in GO terms depends on the set mode and command line options.
E.g. in `rbpbench search`, by default GOA is performed on all genes covered by input regions. 
This can be changed via `--goa-cooc-mode`, allowing to select only genes with motif hits from any specified 
RBPs or from all specified RBPs to test different hypotheses.
This differs from `rbpbench batch`, where GOA is performed on genes with input regions from all input datasets
(further restricted via `--goa-only-cooc`, focussing only on genes with motif containing input regions from all datasets).
A third way to run GOA is offered by `rbpbench searchlongrna`, which searches transcripts (e.g. all or selected 
sets of mRNA transcripts) for motifs, and then uses the transcripts (i.e., its underlying genes) with motif hits 
(either by any RBP or all RBPs `--goa-only-cooc`) as target genes for GOA.
We can thus test diverse hypotheses by taking advantage of RBPBench's various program modes.
If you just want to perform GOA on some specific gene list, use `rbpbench goa`.
Some useful options are: `--goa-max-child` (e.g. `--goa-max-child 200` to filter out very broad GO terms),
`--goa-min-depth` (e.g. `--goa-min-depth 5` minimum depth for significant GO terms), 
or `--goa-pval` (set GOA p-value threshold).

**Statistics.** By default, GO terms are tested with Fisher's exact test (via goatools, counts propagated 
to parent terms), followed by Benjamini-Hochberg correction. Only GO terms with 10 to 500 annotated background 
genes are tested (`--goa-min-size`, `--goa-max-size`, set to 0 to disable). This filter is applied before multiple 
testing correction, which removes very broad, uninformative terms and reduces the multiple testing burden.
Besides p-values, the results report effect sizes: fold enrichment (observed / expected number of target genes 
in a term) and log2 odds ratio with 95% confidence interval. Use `--goa-min-fold` (e.g. `--goa-min-fold 1.5`) 
to only report terms with a minimum fold enrichment.

**Background genes.** By default, all genes from `--gtf` are used as background. Since only expressed genes 
can be bound, a list of genes expressed in the respective cell type (`--goa-bg-gene-list`) is usually the better 
background. If GOA is restricted to genes with motif hits (`rbpbench search --goa-cooc-mode 2/3`, `rbpbench searchrna --goa-cooc-mode 2/3`, 
`rbpbench batch --goa-only-cooc`, `rbpbench searchlongrna --goa-only-cooc`), all target genes before motif 
hit filtering are used as background (`--goa-cooc-bg 1`, default). This way GOA tests whether genes with motif 
hits differ from target genes in general. With the standard background (`--goa-cooc-bg 2`), results mostly 
reflect the target genes themselves: e.g. for PUM2 eCLIP (K562), 86% of the target genes contain PUM2 motif 
hits, giving 1,845 significant terms with the standard background, but only 1 with all target genes as background 
(cytosolic ribosome, depleted, i.e., bound ribosomal protein genes rarely contain PUM2 motifs).
In `rbpbench searchlongrna`, background genes are the genes of the searched transcripts.

**Gene length bias.** Longer genes have a higher chance to contain binding sites or motif hits, so GO terms 
associated with long genes can appear enriched irrespective of binding preferences. The HTML report shows 
the median length of target vs. background genes, and the fraction of genes that are target genes per gene 
length decile (with a warning for considerable length bias). E.g. for PUM2 eCLIP, target genes are 2.2 times 
longer than background genes (median), and the fraction of bound genes increases from 0.1% (shortest decile) 
to 22% (9th decile). `--goa-len-corr` corrects for this bias like GOseq: the probability of a gene to be a target 
gene is estimated as a function of its length, and the Wallenius non-central hypergeometric distribution is 
used instead of Fisher's exact test (reporting length-adjusted fold enrichments). Gene length is the genomic 
gene length for genomic modes (`search`, `batch`), the longest transcript length for `searchrna`, and 
the searched region length (transcript, 3'UTR, CDS, or 5'UTR) for `searchlongrna`. In `rbpbench goa`, 
choose via `--goa-len-type`. For PUM2, length correction reduces the number of significant terms by about 
45%, while the top terms (cell cycle, RNA splicing, mRNA processing, kinetochore) remain.

**Redundancy reduction.** Significant GO terms are often highly redundant (parent / child terms with largely 
the same target genes). Therefore terms are clustered: going from the most to the least significant term, a term 
joins the cluster of a more significant representative term (same class and direction) if at least 80% of its 
target genes are also target genes of the representative (`--goa-cluster-sim`, 0 disables clustering). The HTML table 
only shows the representative of each cluster (hover over the **# terms** column to see the other terms), use 
`--goa-html-all` to show all terms. For PUM2, 2,036 significant terms are grouped into 735 clusters. 
The output .tsv table always contains all significant terms, including cluster assignments.

**Reproducibility.** The HTML report lists the GO release (from the obo file), the gene ID to GO ID mapping file, 
the number of target genes without GO annotation (not used), and the number of tested terms. 
By default (`--goa-obo-mode 1`), the most recent GO release (go-basic.obo) is downloaded for each run, so results can change between runs 
with new GO releases. If the download fails, the GO release bundled with RBPBench is used instead (noted in the report). 
`--goa-obo-mode 2` always uses the bundled GO release. The gene ID to GO ID mapping is always a local file: by default the bundled 
Ensembl BioMart mapping (GRCh38.p14), or a file given via `--goa-gene2go-file` (format: `gene_id<tab>go_id1,go_id2,...`, plain or gzipped). 
The report lists the mapping source and date (for user files taken from optional header lines `# source: ...` and `# date: YYYY-MM-DD`), 
the number of gene-GO annotations dropped because their GO IDs are not in the GO release (e.g. obsolete terms), 
and notes if the GO release is newer than the mapping (GO terms added since then have no gene annotations).
To build an up-to-date mapping table from Ensembl BioMart (incl. source and date header lines), use:

```
biomart_get_gene2go_table.py --out ensembl_gene_id2go_ids.biomart.tsv.gz
rbpbench goa ... --goa-gene2go-file ensembl_gene_id2go_ids.biomart.tsv.gz
```

`--dataset` selects other species (e.g. `mmusculus_gene_ensembl`), and `--host` a fixed Ensembl release via its archive host 
(e.g. `https://jun2026.archive.ensembl.org`). The BioMart query can take more than 10 minutes. Incomplete downloads are detected (completion stamp) and retried.


#### Most prominent transcript selection

In order to obtain genomic region annotations on the transcript level, 
by default one representative transcript (i.e., the most prominent transcript (MPT))
is chosen for each gene in the GTF file. MPT selection aims to select the transcript 
with the strongest experimental support. Currently, for a pair of transcripts from 
the same gene, to decide which one is "more prominent":

1. Choose transcript with "MANE_select" ([details](http://www.ensembl.org/info/genome/genebuild/mane.html)) tag if present
2. If "MANE_select" tag not present, choose transcript with "basic" tag
3. If both have "basic" tag, choose transcript with higher transcript support level (TSL)
4. If same TSL, choose transcript with "Ensembl_canonical" tag
5. If both have "Ensembl_canonical" tag, choose the longer transcript as current MPT

This is done for all possible pairs, which leaves one transcript as MPT in the end for each gene.
Regions that do not overlap with the selected transcript regions are assigned to "unassigned genic" if they 
still overlap gene regions, and otherwise "intergenic".
Note that for lncRNA genes, MPT selection favors transcripts with the `gencode_primary` tag if present.
Alternatively, a list of transcript IDs can be supplied `--tr-list`, bypassing the MPT selection.
Which region annotations are to be considered can be further defined via `--tr-types`, and the 
minimum region annotation overlap can be set via `--gtf-feat-min-overlap`.


#### Comparing top scoring and bottom scoring sites via k-mer distribution

In `rbpbench search`, we can further analyze the input regions by looking at their k-mer contents (see **Fig. 6a** example).
Specifically, we can split the input sequences based on their site scores, and see if the k-mer 
distributions differ between the top scoring and bottom scoring sites. This usually works well 
if the BED region scores (default in column 5, change via `--bed-score-col`) are somehow indicative 
of the binding site quality, and thus also the presence of known binding motifs. This presence 
(or change in k-mer contents) can then be observed in the k-mer distribution plot. Further options 
include setting k (`--kmer-plot-k`), or change the splitting behavior via setting `--kmer-tb-plot-top-n`
and/or `--kmer-tb-plot-bottom-n`. This way, we can e.g. compare the top 1000 scoring (`--kmer-tb-plot-top-n 1000`) 
with the bottom 1000 scoring (`--kmer-tb-plot-bottom-n 1000`) sites.


#### Helper scripts

Various helper scripts are available via the command line. Use the `-h` option to display detailed usage information (e.g., `bed_merge_ol_reg.py -h`).

| Script | Description |
|---|---|
| `batch_get_common_dataset_gene_ids.py` | Extracts gene IDs shared across all datasets from the `gene_region_occupancies.tsv` file in an RBPBench batch output folder |
| `bed_extend_regions.py` | Extends genomic regions in a BED file by a specified number of nucleotides up- and downstream |
| `bed_guess_assembly.py` | Guesses the genome assembly associated with a BED file |
| `bed_liftover.py` | Lifts over BED regions between genome assemblies (default: `--source hg19 --target hg38`) using UCSC liftOver (`conda install -c bioconda ucsc-liftover`). Downloads the UCSC chain file if not present, removes regions that change length or map to non-standard chromosomes |
| `bed_merge_ol_reg.py` | Merges overlapping or bookended genomic regions in a BED file and outputs merged regions to new BED file |
| `bed_print_first_n_pos.py` | Extracts the first *n* positions of each region in a BED file |
| `bed_print_last_n_pos.py` | Extracts the last *n* positions of each region in a BED file |
| `bed_shift_regions.py` | Shifts genomic regions in a BED file by a specified number of nucleotides up- or downstream. |
| `biomart_get_gene2go_table.py` | Builds a gene ID to GO IDs mapping table from Ensembl BioMart (with source and date header lines), for use with `--goa-gene2go-file` |
| `biomart_get_gene_infos_table.py` | Builds the gene infos table (gene ID, name, synonyms, biotype, description) from Ensembl BioMart, as bundled (gzipped) in `rbpbench/content/ensembl_gene_infos.biomart.GRCh38.p14.tsv.gz` |
| `create_gene_regions_folder.py` | Rebuilds the gene regions folder used by `bed_guess_assembly.py` (`rbpbench/content/gene_regions/`) from GENCODE GTFs (human hg38 + lifted hg19, hg18; mouse mm39 + lifted mm10, mm9) |
| `create_custom_meme_motif_db.py` | Generates a custom MEME motif database for use in all search modes with `--custom-db` option |
| `get_encode_blacklist_bed.py` | Downloads the ENCODE blacklist (Amemiya et al. 2019) of a genome assembly and converts it to the 6-column BED format (both strands) used for background masking (`--bg-mask-blacklist`), as bundled in `rbpbench/content/hg38-blacklist.v2.6col.bed` |
| `get_genomic_conservation_scores.py` | Extracts genomic conservation scores for regions provided in a BED file |
| `gtf_extract_all_annot_kmer_freqs.py` | Calculates k-mer frequencies (k = 1 .. 6) for annotation classes (transcript biotypes, mRNA regions, intron groups, genes) and border classes (UTR/CDS, exon-intron, transcript borders) given a GTF file and corresponding genome FASTA. The output table (`region_kmer_frequencies.tsv`) can be used as k-mer enrichment background via `--kmer-enr-bg-file` |
| `gtf_extract_exon_intron_border_bed.py` | Extracts exon-intron border positions from a GTF file and stores them in BED file |
| `gtf_extract_exon_intron_region_bed.py` | Extracts exon or intron regions from a GTF file and stores them in BED file |
| `gtf_extract_gene_region_bed.py` | Extracts gene regions from a GTF file and stores them in BED file |
| `gtf_extract_mpt_region_bed.py` | Extracts most prominent transcript (MPT) regions from a GTF file, optionally including separate BED files for 5'UTR, CDS, and 3'UTR regions |
| `gtf_extract_tr_feat_bed.py` | Extracts specific transcript features (e.g., stop codons) from a GTF file and stores them in BED file |
| `gtf_extract_transcript_data.py` | Extracts transcript information from a GTF file, including exon/intron regions, mRNA regions, and transcript sequences |
| `gtf_get_gene_region_nt_freqs.py` | Calculates nucleotide frequencies across all gene regions given a GTF file and corresponding genome FASTA |
| `gtf_get_gene_transcripts.py` | Extracts transcript information for a specified list of genes from a GTF file and saves it in TSV format |
| `gtf_get_mpt_nt_freqs.py` | Calculates nucleotide frequencies across most prominent transcript (MPT) sequences, excluding introns, using a GTF file and genome FASTA |
| `gtf_get_mpt_with_introns_nt_freqs.py` | Calculates nucleotide frequencies across most prominent transcript (MPT) sequences, including introns, using a GTF file and genome FASTA |

Nucleotide frequency files generated by the respective scripts can be used with FIMO via the `--fimo-ntf-file` and `--fimo-ntf-mode` options.
