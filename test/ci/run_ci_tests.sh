#!/usr/bin/env bash
#
# RBPBench CI tests (used by .github/workflows/tests.yml, can also be run locally).
#
# Runs benchlib doctests plus short test runs of the main RBPBench modes on a
# small test dataset (chr22:18.5-22 Mb, rest of chr22 masked with N).
#
# Usage (from repository root, with rbpbench installed in active environment):
#   bash test/ci/run_ci_tests.sh [output_folder]
#

set -euo pipefail

REPO_DIR="$(cd "$(dirname "${BASH_SOURCE[0]}")/../.." && pwd)"
DATA_DIR="${REPO_DIR}/test/ci"
OUT_DIR="${1:-${REPO_DIR}/test/ci/ci_test_out}"

rm -rf "${OUT_DIR}"
mkdir -p "${OUT_DIR}"
cd "${OUT_DIR}"

# Check that output file exists and is not empty.
check_file() {
    if [ ! -s "$1" ]; then
        echo "TEST FAILED: expected output file \"$1\" missing or empty"
        exit 1
    fi
    echo "OK: $1"
}

run_step() {
    echo ""
    echo "================================================================"
    echo "$1"
    echo "================================================================"
}

# Test data.
gunzip -c "${DATA_DIR}/mini_genome.chr22.fa.gz" > genome.fa
GENOME="${OUT_DIR}/genome.fa"
GTF="${DATA_DIR}/mini_annotation.chr22.gtf.gz"
PUM1_BED="${DATA_DIR}/PUM1_K562.chr22_mini.bed"
PUM2_BED="${DATA_DIR}/PUM2_K562.chr22_mini.bed"
RBFOX2_K562_BED="${DATA_DIR}/RBFOX2_K562.chr22_mini.bed"
RBFOX2_HEPG2_BED="${DATA_DIR}/RBFOX2_HepG2.chr22_mini.bed"
TR_BED="${DATA_DIR}/tr_regions.chr22_mini.bed"


run_step "Tool versions"
python --version
rbpbench --version
bedtools --version
samtools --version | head -1
fimo --version
cmsearch -h | head -2


run_step "benchlib doctests"
# Doctests use relative paths to rbpbench/test_data, so run from rbpbench folder.
(cd "${REPO_DIR}/rbpbench" && python -m doctest benchlib.py)
python -m doctest "${REPO_DIR}/bin/bed_liftover.py" "${REPO_DIR}/bin/biomart_get_gene2go_table.py" \
    "${REPO_DIR}/bin/biomart_get_gene_infos_table.py" "${REPO_DIR}/bin/create_gene_regions_folder.py" \
    "${REPO_DIR}/bin/get_encode_blacklist_bed.py" "${REPO_DIR}/bin/bed_sample_background_regions.py" \
    "${REPO_DIR}/bin/encode_get_eclip_files.py"
echo "OK: doctests passed"


run_step "rbpbench info"
rbpbench info > info.txt
check_file info.txt
for db in 1 2 11 12 13; do
    rbpbench info --motif-db ${db} > info.${db}.txt
    check_file info.${db}.txt
done


run_step "rbpbench search"
rbpbench search --in "${RBFOX2_K562_BED}" --genome "${GENOME}" --gtf "${GTF}" \
    --rbps PUM1 PUM2 RBFOX2 SLBP --regex AATAAA --ext 10 --plot-motifs --set-rbp-id RBFOX2 \
    --out search_out
check_file search_out/report.rbpbench_search.html
check_file search_out/motif_plots.rbpbench_search.html
check_file search_out/rbp_hit_stats.tsv
check_file search_out/rbp_score_motif_stats.tsv
grep -q "len_strat_pval" search_out/rbp_score_motif_stats.tsv || { echo "ERROR: length-stratified score test columns missing"; exit 1; }
head -1 search_out/rbp_score_motif_stats.tsv | grep -q "wrs_qval" || { echo "ERROR: q-value columns missing in rbp_score_motif_stats.tsv"; exit 1; }
grep -q "Near motifs O/E" search_out/report.rbpbench_search.html || { echo "ERROR: near motifs O/E missing in motif distance table"; exit 1; }
# Sequence QC sections at the end of the report.
awk '/id="rbp-enrich-stats"/{r=NR} /id="seq-len-plot"/{l=NR} /id="kmer-enr-stats"/{k=NR} END{exit !(r && l && r < l && (!k || k < l))}' search_out/report.rbpbench_search.html \
    || { echo "ERROR: unexpected search report section order"; exit 1; }
check_file search_out/motif_hits.rbpbench_search.bed
grep -q "log2_or_len_adj" search_out/rbp_cooc_stats.tsv || { echo "ERROR: co-occurrence effect size columns missing"; exit 1; }
rbpbench search --in "${RBFOX2_K562_BED}" --genome "${GENOME}" --rbps PUM1 PUM2 RBFOX2 SLBP \
    --cooc-test 2 --cooc-color-mode 2 --cooc-min-log2-or 0.5 --min-motif-dist 0 --wrs-sort 2 --out search_cooc_or_out
check_file search_cooc_or_out/rbp_cooc_stats.tsv


run_step "rbpbench search + batch + enmo + nemo (custom database with regex motifs)"
# Custom database with MEME, CM, and regex motifs (regex_motifs.tsv, motif type "regex"),
# including an RBP with only a regex motif (G4TEST).
REGEX_DB="${DATA_DIR}/regex_test_db"
rbpbench search --in "${RBFOX2_K562_BED}" --genome "${GENOME}" --gtf "${GTF}" \
    --rbps ALL --custom-db "${REGEX_DB}" --ext 10 --plot-motifs --out search_regex_db_out
check_file search_regex_db_out/motif_plots.rbpbench_search.html
for motif_id in RBFOX2_RE1 SLBP_RE1 G4_RE1; do
    if ! cut -f 7 search_regex_db_out/motif_hit_stats.tsv | grep -qx "${motif_id}"; then
        echo "ERROR: no hits for database regex motif ${motif_id}"; exit 1
    fi
done
printf "G4TEST\tclipper_idr\tk562_eclip\t%s\n" "${PUM2_BED}" > batch_regex_in.txt
printf "RBFOX2\tclipper_idr\tk562_eclip\t%s\n" "${RBFOX2_K562_BED}" >> batch_regex_in.txt
rbpbench batch --bed batch_regex_in.txt --genome "${GENOME}" --gtf "${GTF}" \
    --custom-db "${REGEX_DB}" --ext 10 --out batch_regex_db_out
check_file batch_regex_db_out/report.rbpbench_batch.html
rbpbench enmo --in "${RBFOX2_K562_BED}" --genome "${GENOME}" --gtf "${GTF}" \
    --rbps ALL --custom-db "${REGEX_DB}" --ext 10 --random-seed 1 --out enmo_regex_db_out
check_file enmo_regex_db_out/report.rbpbench_enmo.html
rbpbench enmo --in "${RBFOX2_K562_BED}" --genome "${GENOME}" --gtf "${GTF}" \
    --rbps ALL --custom-db "${REGEX_DB}" --ext 10 --random-seed 1 --motif-sim-mode 2 --motif-sim-thr 0.5 --out enmo_sim_mode2_out
check_file enmo_sim_mode2_out/report.rbpbench_enmo.html
grep -q "Motif similarity vs significance PCA plot" enmo_sim_mode2_out/report.rbpbench_enmo.html || { echo "ERROR: motif similarity section missing in enmo --motif-sim-mode 2 report"; exit 1; }
rbpbench nemo --in "${RBFOX2_K562_BED}" --genome "${GENOME}" --gtf "${GTF}" \
    --rbps ALL --custom-db "${REGEX_DB}" --ext 30 --random-seed 1 --out nemo_regex_db_out
check_file nemo_regex_db_out/report.rbpbench_nemo.html
# GC content-matched background (--bg-gc-match) + background check table.
rbpbench enmo --in "${RBFOX2_K562_BED}" --genome "${GENOME}" --gtf "${GTF}" \
    --rbps PUM1 PUM2 RBFOX2 --ext 10 --random-seed 1 --bg-gc-match --bg-gc-bin-width 10 --out enmo_gc_match_out
check_file enmo_gc_match_out/report.rbpbench_enmo.html
grep -q "Composition AUC" enmo_gc_match_out/report.rbpbench_enmo.html || { echo "ERROR: composition AUC missing in enmo report"; exit 1; }
grep -q "GC content distribution of the background was matched" enmo_gc_match_out/report.rbpbench_enmo.html || { echo "ERROR: --bg-gc-match info missing in enmo report"; exit 1; }
rbpbench nemo --in "${RBFOX2_K562_BED}" --genome "${GENOME}" --gtf "${GTF}" \
    --rbps PUM1 PUM2 RBFOX2 --ext 30 --random-seed 1 --bg-gc-match --bg-gc-bin-width 10 --out nemo_gc_match_out
check_file nemo_gc_match_out/report.rbpbench_nemo.html
grep -q "Composition AUC" nemo_gc_match_out/report.rbpbench_nemo.html || { echo "ERROR: composition AUC missing in nemo report"; exit 1; }
# Mononucleotide composition-matched background (--bg-match-mode 2).
rbpbench enmo --in "${RBFOX2_K562_BED}" --genome "${GENOME}" --gtf "${GTF}" \
    --rbps PUM1 PUM2 RBFOX2 --ext 10 --random-seed 1 --bg-gc-match --bg-match-mode 2 --bg-match-bins 10 --out enmo_mono_match_out
check_file enmo_mono_match_out/report.rbpbench_enmo.html
grep -q "mononucleotide composition (A, C, G, T frequencies) of the background was matched" enmo_mono_match_out/report.rbpbench_enmo.html || { echo "ERROR: --bg-match-mode 2 info missing in enmo report"; exit 1; }


run_step "rbpbench search + enmo (motif database 2)"
rbpbench search --in "${RBFOX2_K562_BED}" --genome "${GENOME}" --gtf "${GTF}" \
    --rbps ALL --motif-db 2 --ext 10 --plot-motifs --out search_db2_out
check_file search_db2_out/report.rbpbench_search.html
check_file search_db2_out/motif_plots.rbpbench_search.html
check_file search_db2_out/html_motif_plots/RBFOX1.RBFOX1_SLM1.png
rbpbench enmo --in "${RBFOX2_K562_BED}" --genome "${GENOME}" --gtf "${GTF}" \
    --rbps PUM1 PUM2 RBFOX2 TIA1 --motif-db 2 --ext 10 --random-seed 1 --out enmo_db2_out
check_file enmo_db2_out/report.rbpbench_enmo.html


run_step "rbpbench batch"
printf "PUM1\tclipper_idr\tk562_eclip\t%s\n" "${PUM1_BED}" > batch_in.txt
printf "PUM2\tclipper_idr\tk562_eclip\t%s\n" "${PUM2_BED}" >> batch_in.txt
printf "RBFOX2\tclipper_idr\tk562_eclip\t%s\n" "${RBFOX2_K562_BED}" >> batch_in.txt
printf "RBFOX2\tclipper_idr\thepg2_eclip\t%s\n" "${RBFOX2_HEPG2_BED}" >> batch_in.txt
rbpbench batch --bed batch_in.txt --genome "${GENOME}" --gtf "${GTF}" \
    --ext 10 --regex AATAAA --out batch_out
check_file batch_out/report.rbpbench_batch.html
check_file batch_out/rbp_hit_stats.tsv
check_file batch_out/score_motif_stats.tsv
grep -q "regex" batch_out/score_motif_stats.tsv || { echo "ERROR: regex length-stratified score test rows missing"; exit 1; }
head -1 batch_out/score_motif_stats.tsv | grep -q "len_strat_qval" || { echo "ERROR: q-value columns missing in score_motif_stats.tsv"; exit 1; }
check_file batch_out/regex_rbp_cooc_stats.tsv
head -1 batch_out/regex_rbp_cooc_stats.tsv | grep -q "log2_or_len_adj" || { echo "ERROR: length-adjusted odds ratio missing in regex_rbp_cooc_stats.tsv"; exit 1; }
grep -q "Shared regions observed" batch_out/html_report_plots/tr_occ_cooc_heatmap.plotly.html || { echo "ERROR: occupancy O/E missing in similarity heat map"; exit 1; }
# Report sections ordered by relevance (score motif enrichment before sequence length statistics).
awk '/id="motif-enrich-stats"/{m=NR} /id="seq-len-stats"/{l=NR} END{exit !(m && l && m < l)}' batch_out/report.rbpbench_batch.html \
    || { echo "ERROR: unexpected batch report section order"; exit 1; }
check_file batch_out/dataset_proximity_stats.tsv
head -1 batch_out/dataset_proximity_stats.tsv | grep -q "qval" || { echo "ERROR: q-value column missing in dataset_proximity_stats.tsv"; exit 1; }
check_file batch_out/html_report_plots/dataset_proximity_heatmap.plotly.html
# RBP ID not in motif database (motif-independent statistics only).
printf "PUM1\tclipper_idr\tk562_eclip\t%s\n" "${PUM1_BED}" > batch_in2.txt
printf "NEWRBP\tclipper_idr\tk562_eclip\t%s\n" "${PUM2_BED}" >> batch_in2.txt
rbpbench batch --bed batch_in2.txt --genome "${GENOME}" --gtf "${GTF}" \
    --ext 10 --regex AATAAA --out batch_no_motif_out
check_file batch_no_motif_out/report.rbpbench_batch.html
check_file batch_no_motif_out/all_region_annotation_stats.tsv
check_file batch_no_motif_out/score_motif_stats.tsv
if cut -f 2 batch_no_motif_out/regex_rbp_cooc_stats.tsv | grep -q "NEWRBP"; then
    echo "ERROR: RBP ID without motifs found in regex_rbp_cooc_stats.tsv"; exit 1
fi
if cut -f 5 batch_no_motif_out/rbp_hit_stats.tsv | grep -q "NEWRBP"; then
    echo "ERROR: RBP ID without motifs found in rbp_hit_stats.tsv"; exit 1
fi


run_step "rbpbench compare"
rbpbench compare --in batch_out --out compare_out
check_file compare_out/report.rbpbench_compare.html
# Combined comparison summary: same two method IDs for two RBPs (PUM1, PUM2).
printf "PUM1\tmethod_a\tk562_eclip\t%s\n" "${PUM1_BED}" > batch_cmp_in.txt
printf "PUM1\tmethod_b\tk562_eclip\t%s\n" "${PUM2_BED}" >> batch_cmp_in.txt
printf "PUM2\tmethod_a\tk562_eclip\t%s\n" "${PUM2_BED}" >> batch_cmp_in.txt
printf "PUM2\tmethod_b\tk562_eclip\t%s\n" "${PUM1_BED}" >> batch_cmp_in.txt
rbpbench batch --bed batch_cmp_in.txt --genome "${GENOME}" --ext 10 --out batch_cmp_out
rbpbench compare --in batch_cmp_out --out compare_cmp_out
check_file compare_cmp_out/combined_comparison_stats.rbpbench_compare.tsv
grep -q "Combined comparison summary" compare_cmp_out/report.rbpbench_compare.html || { echo "TEST FAILED: combined comparison summary missing in compare report"; exit 1; }
# Motif centrality columns, plot and a non-empty O/E value for the comparison.
head -1 compare_cmp_out/comparison_stats.rbpbench_compare.tsv | grep -q "mean_norm_center_dist" || { echo "TEST FAILED: centrality columns missing in comparison stats table"; exit 1; }
awk -F'\t' 'NR==2 && $11 != "-" && $13 != "-" {found=1} END {exit !found}' compare_cmp_out/comparison_stats.rbpbench_compare.tsv || { echo "TEST FAILED: no motif centrality values in comparison stats table"; exit 1; }
grep -q "Motif centrality O/E" compare_cmp_out/report.rbpbench_compare.html || { echo "TEST FAILED: motif centrality column missing in compare report"; exit 1; }
ls compare_cmp_out/html_report_plots/motif_centrality.*.png >/dev/null 2>&1 || { echo "TEST FAILED: motif centrality plot missing in compare report"; exit 1; }


run_step "rbpbench enmo"
rbpbench enmo --in "${RBFOX2_K562_BED}" --genome "${GENOME}" --gtf "${GTF}" \
    --rbps PUM1 PUM2 RBFOX2 --ext 10 --random-seed 1 --out enmo_out
check_file enmo_out/report.rbpbench_enmo.html
head -1 enmo_out/motif_enrichment_stats.tsv | grep -q "gc_log2_or_adj" || { echo "ERROR: GC-adjusted columns missing in motif_enrichment_stats.tsv"; exit 1; }
grep -q "Input vs background sites comparison" enmo_out/report.rbpbench_enmo.html || { echo "ERROR: background check table missing in enmo report"; exit 1; }
rbpbench enmo --in "${RBFOX2_K562_BED}" --genome "${GENOME}" --gtf "${GTF}" \
    --rbps PUM1 PUM2 RBFOX2 --ext 10 --random-seed 1 --disable-gc-adj --out enmo_no_gc_out
check_file enmo_no_gc_out/report.rbpbench_enmo.html


run_step "rbpbench nemo"
rbpbench nemo --in "${RBFOX2_K562_BED}" --genome "${GENOME}" --gtf "${GTF}" \
    --rbps PUM1 PUM2 RBFOX2 --ext 30 --random-seed 1 --out nemo_out
check_file nemo_out/report.rbpbench_nemo.html
head -1 nemo_out/motif_enrichment_stats.tsv | grep -q "updown_fisher_qval" || { echo "ERROR: up/down test columns missing in nemo motif_enrichment_stats.tsv"; exit 1; }
head -1 nemo_out/motif_enrichment_stats.tsv | grep -q "gc_log2_or_adj" || { echo "ERROR: GC-adjusted columns missing in nemo motif_enrichment_stats.tsv"; exit 1; }
grep -q "Input vs background context regions comparison" nemo_out/report.rbpbench_nemo.html || { echo "ERROR: background check table missing in nemo report"; exit 1; }
rbpbench nemo --in "${RBFOX2_K562_BED}" --genome "${GENOME}" --gtf "${GTF}" \
    --rbps PUM1 PUM2 RBFOX2 --ext 10,40 --random-seed 1 --disable-gc-adj --out nemo_asym_no_gc_out
check_file nemo_asym_no_gc_out/report.rbpbench_nemo.html


run_step "rbpbench splice"
rbpbench splice --in "${RBFOX2_K562_BED}" --genome "${GENOME}" --gtf "${GTF}" --out splice_out
check_file splice_out/report.rbpbench_splice.html
check_file splice_out/splice_region_distribution.tsv
printf "RBFOX2_K562\t%s\nRBFOX2_HepG2\t%s\nPUM2_K562\t%s\n" "${RBFOX2_K562_BED}" "${RBFOX2_HEPG2_BED}" "${PUM2_BED}" > splice_in.txt
# Introns of mini annotation as input events.
gunzip -c "${GTF}" | awk -F'\t' '$3=="exon" && $7=="+" {split($9,a,"transcript_id \""); split(a[2],b,"\""); if (b[1]==t && $4-1>e) print $1"\t"e"\t"$4-1"\tintron\t0\t+"; t=b[1]; e=$5}' | sort -u > introns.bed
awk 'NR%2' introns.bed > introns.target.bed
awk 'NR%2==0' introns.bed > introns.ctrl.bed
rbpbench splice --in-table splice_in.txt --genome "${GENOME}" --gtf "${GTF}" \
    --events introns.target.bed --events-ctrl introns.ctrl.bed --event-type RI --out splice_events_out
check_file splice_events_out/report.rbpbench_splice.html
check_file splice_events_out/splice_event_stats.tsv
check_file splice_events_out/splice_cobinding_stats.tsv


run_step "rbpbench searchrna"
rbpbench searchrna --in "${TR_BED}" --genome "${GENOME}" --gtf "${GTF}" \
    --rbps PUM1 PUM2 RBFOX2 --out searchrna_out
check_file searchrna_out/motif_hits.rbpbench_searchrna.bed
check_file searchrna_out/site_region_density_stats.tsv
check_file searchrna_out/site_motif_enrichment_stats.tsv
check_file searchrna_out/site_score_motif_stats.tsv
check_file searchrna_out/site_motif_centrality_stats.tsv
check_file searchrna_out/site_region_motif_rates.tsv
grep -q "site-motif-enr" searchrna_out/report.rbpbench_searchrna.html || { echo "TEST FAILED: site statistics missing in searchrna report"; exit 1; }
rbpbench searchrna --in "${TR_BED}" --genome "${GENOME}" --gtf "${GTF}" \
    --rbps PUM2 --regex TGTA.ATA --site-bg-mode 2 --out searchrna_shuf_out
check_file searchrna_shuf_out/site_motif_enrichment_stats.tsv


run_step "searchlong annotation statistics (densities, rate ratios, intron classes, landmarks, shuffled background)"
CHR22=$(grep -m1 "^>" genome.fa | sed 's/^>//; s/ .*//')
printf "%s\t19000000\t19600000\tlong1\t0\t+\n%s\t20000000\t20500000\tlong2\t0\t-\n%s\t20400000\t20700000\tlong3\t0\t-\n" "${CHR22}" "${CHR22}" "${CHR22}" > long_regions.bed
rbpbench searchlong --in long_regions.bed --genome "${GENOME}" --gtf "${GTF}" --rbps PUM2 QKI SLBP --regex TGTA.ATA \
    --bg-shuffle 1 --out searchlong_out
check_file searchlong_out/annotation_hit_density_stats.tsv
check_file searchlong_out/annotation_rate_ratios.tsv
check_file searchlong_out/intron_class_hit_density_stats.tsv
check_file searchlong_out/landmark_profiles.tsv
check_file searchlong_out/html_motif_plots/annotation_density_plot.PUM2.png
check_file searchlong_out/html_motif_plots/landmark_profiles.PUM2.png
grep -q "O/E (95% CI)" searchlong_out/motif_plots.rbpbench_searchlong.html || { echo "TEST FAILED: O/E column missing in searchlong report"; exit 1; }
rbpbench searchlong --in long_regions.bed --genome "${GENOME}" --rbps PUM2 --out searchlong_nogtf_out
check_file searchlong_nogtf_out/annotation_hit_density_stats.tsv


run_step "searchlongrna mRNA region statistics (densities, rate ratios, landmarks, shuffled background)"
rbpbench searchlongrna --genome "${GENOME}" --gtf "${GTF}" --rbps PUM2 SLBP --regex TGTA.ATA \
    --mrna-only --bg-shuffle 1 --mrna-profile-mode 2 --out searchlongrna_mrna_out
check_file searchlongrna_mrna_out/region_hit_density_stats.tsv
check_file searchlongrna_mrna_out/mrna_region_rate_ratios.tsv
check_file searchlongrna_mrna_out/mrna_landmark_profiles.tsv
check_file searchlongrna_mrna_out/html_motif_plots/mRNA_region_density_plot.PUM2.png
check_file searchlongrna_mrna_out/html_motif_plots/mRNA_landmark_profiles.PUM2.png
grep -q "O/E (95% CI)" searchlongrna_mrna_out/motif_plots.rbpbench_searchlongrna.html || { echo "TEST FAILED: O/E column missing in searchlongrna report"; exit 1; }
rbpbench searchlongrna --genome "${GENOME}" --gtf "${GTF}" --rbps PUM2 --out searchlongrna_tr_out
check_file searchlongrna_tr_out/region_hit_density_stats.tsv


run_step "GO enrichment analysis (search, batch, searchrna, searchlongrna, goa)"
# --goa-pval 1 so that the (small) test gene set yields GO terms to report.
rbpbench search --in "${PUM2_BED}" --genome "${GENOME}" --gtf "${GTF}" --rbps PUM2 --ext 10 \
    --goa --goa-obo-mode 2 --goa-pval 1 --goa-min-size 2 --goa-len-corr --out search_goa_out
check_file search_goa_out/goa_results.tsv
grep -q "GOA settings" search_goa_out/report.rbpbench_search.html || { echo "TEST FAILED: GOA settings missing in search report"; exit 1; }
head -1 search_goa_out/goa_results.tsv | grep -q "fold_len_adj" || { echo "TEST FAILED: fold_len_adj column missing in goa_results.tsv"; exit 1; }
head -2 batch_in.txt > batch_goa_in.txt
rbpbench batch --bed batch_goa_in.txt --genome "${GENOME}" --gtf "${GTF}" --ext 10 \
    --goa --goa-obo-mode 2 --goa-pval 1 --goa-min-size 0 --goa-max-size 0 --out batch_goa_out
check_file batch_goa_out/goa_results.tsv
rbpbench search --in "${PUM2_BED}" --genome "${GENOME}" --gtf "${GTF}" --rbps PUM2 --ext 10 \
    --goa --goa-obo-mode 2 --goa-pval 1 --goa-min-size 2 --goa-min-fold 1.2 --goa-cooc-mode 2 --out search_goa2_out
check_file search_goa2_out/goa_results.tsv
rbpbench searchrna --in "${TR_BED}" --genome "${GENOME}" --gtf "${GTF}" --rbps PUM1 PUM2 RBFOX2 \
    --goa --goa-obo-mode 2 --goa-pval 1 --goa-min-size 2 --goa-cooc-mode 2 --goa-html-all --out searchrna_goa_out
check_file searchrna_goa_out/goa_results.tsv
rbpbench searchlongrna --genome "${GENOME}" --gtf "${GTF}" --rbps PUM2 \
    --goa --goa-obo-mode 2 --goa-pval 1 --goa-min-size 2 --goa-len-corr --out searchlongrna_goa_out
check_file searchlongrna_goa_out/goa_results_on_motif_hit_transcripts.tsv
cut -f1 search_goa_out/target_region_annotations.tsv | tail -n +2 > goa_genes.txt
rbpbench goa --in goa_genes.txt --gtf "${GTF}" --goa-obo-mode 2 --goa-pval 1 --goa-min-size 2 \
    --goa-len-corr --goa-len-type 2 --goa-cluster-sim 0 --out goa_out
check_file goa_out/goa_results.tsv
check_file goa_out/goa_results.rbpbench_goa.html


run_step "rbpbench searchseq"
bedtools getfasta -fi "${GENOME}" -bed "${RBFOX2_K562_BED}" -s -fo seqs.fa
rbpbench searchseq --in seqs.fa --rbps PUM1 PUM2 RBFOX2 --out searchseq_out
check_file searchseq_out/motif_hits.rbpbench_searchseq.bed


run_step "rbpbench searchseq --profiles"
PROF_REF=$(grep -m1 ">" seqs.fa | sed 's/>//; s/[ :()]//g')
rbpbench searchseq --in seqs.fa --rbps PUM1 PUM2 RBFOX2 ELAVL1 QKI --out searchseq_prof_out \
    --profiles --profiles-k 3 --profiles-seq-id "${PROF_REF}" --profiles-ref-shuff-n 10 --random-seed 1
check_file searchseq_prof_out/report.rbpbench_searchseq.html
check_file searchseq_prof_out/profile_stats.tsv
check_file searchseq_prof_out/hit_profiles.long.tsv
check_file searchseq_prof_out/profile_similarity.hits.tsv
check_file searchseq_prof_out/profile_similarity.kmers.tsv


run_step "rbpbench searchregex"
rbpbench searchregex --in "${RBFOX2_K562_BED}" --genome "${GENOME}" \
    --regex TGCATG --make-uniq-headers --out searchregex_out
check_file searchregex_out/motif_hits.rbpbench_searchregex.bed


run_step "rbpbench sponge (GTF + genome, global + shuffled background)"
rbpbench sponge --regex 'TGTA[ACGT]ATA' --genome "${GENOME}" --gtf "${GTF}" \
    --out sponge_out
check_file sponge_out/sponge_transcripts_ranked.tsv
check_file sponge_out/motif_hits.rbpbench_sponge.bed
check_file sponge_out/hit_count_vs_length.png
check_file sponge_out/top_transcripts_hit_positions.png
check_file sponge_out/top_transcripts_mrna_region_hits.png
rbpbench sponge --regex 'TGTA[ACGT]ATA' --fasta sponge_out/transcript_seqs.fa \
    --bg-mode 2 --random-seed 1 --min-hit-count 1 --out sponge_fasta_out
check_file sponge_fasta_out/sponge_transcripts_ranked.tsv
check_file sponge_fasta_out/top_transcripts_hit_positions.png


run_step "rbpbench sponge + isocomp (database sequence + structure motifs)"
rbpbench sponge --motif-id PUM2_3 --genome "${GENOME}" --gtf "${GTF}" \
    --out sponge_meme_out
check_file sponge_meme_out/sponge_transcripts_ranked.tsv
check_file sponge_meme_out/top_transcripts_hit_positions.png
rbpbench isocomp --motif-id RBFOX1_SLM1 --genome "${GENOME}" --gtf "${GTF}" \
    --select-mode 3 --out isocomp_cm_out
check_file isocomp_cm_out/compared_isoforms_genes.tsv


run_step "rbpbench isocomp (GTF + genome, FASTA)"
rbpbench isocomp --regex 'TGTA' --genome "${GENOME}" --gtf "${GTF}" \
    --select-mode 3 --out isocomp_out
check_file isocomp_out/compared_isoforms.tsv
check_file isocomp_out/compared_isoforms_genes.tsv
check_file isocomp_out/motif_hits.rbpbench_isocomp.bed
if ! ls isocomp_out/isoform_plots/*.png > /dev/null 2>&1; then
    echo "TEST FAILED: no isoform plots in isocomp_out/isoform_plots"
    exit 1
fi
echo "OK: isocomp_out/isoform_plots/*.png"
rbpbench isocomp --regex 'TGTA[ACGT]ATA' --fasta isocomp_out/transcript_seqs.fa \
    --out isocomp_fasta_out
check_file isocomp_fasta_out/compared_isoforms_genes.tsv


run_step "rbpbench tomtom"
rbpbench tomtom --in TGTAAATA --out tomtom_out
check_file tomtom_out/tomtom.tsv


run_step "rbpbench con"
# Input sites with unique IDs + paired control sites (shifted 100 nt downstream, same IDs).
awk 'BEGIN{OFS="\t"}{print $1,$2,$3,"site"NR,$5,$6}' "${PUM2_BED}" > con_in.bed
awk 'BEGIN{OFS="\t"}{if($6=="+"){$2+=100;$3+=100}else{$2-=100;$3-=100} print}' con_in.bed > con_ctrl.bed
# Small synthetic phastCons / phyloP bigWig files (scores only around sites, input sites more conserved).
python - con_in.bed "${GENOME}" <<'PYEOF'
import sys, random
import pyBigWig
random.seed(1)
bed_file, genome_fa = sys.argv[1], sys.argv[2]
chr_lens = {}
chr_id = None
with open(genome_fa) as f:
    for line in f:
        if line.startswith(">"):
            chr_id = line[1:].split()[0]
            chr_lens[chr_id] = 0
        else:
            chr_lens[chr_id] += len(line.strip())
sites = {}
for line in open(bed_file):
    cols = line.split("\t")
    sites.setdefault(cols[0], []).append((int(cols[1]), int(cols[2])))
for bw_file, mode in [("con_phastcons.bw", "pc"), ("con_phylop.bw", "pp")]:
    bw = pyBigWig.open(bw_file, "w")
    bw.addHeader(sorted(chr_lens.items()))
    for chr_id in sorted(chr_lens):
        if chr_id not in sites:
            continue
        wins = sorted((max(0, s - 300), min(chr_lens[chr_id], e + 300)) for s, e in sites[chr_id])
        merged = []
        for s, e in wins:
            if merged and s <= merged[-1][1]:
                merged[-1][1] = max(merged[-1][1], e)
            else:
                merged.append([s, e])
        for s, e in merged:
            vals = []
            for pos in range(s, e):
                in_site = any(ss <= pos < se for ss, se in sites[chr_id])
                if mode == "pc":
                    vals.append(random.uniform(0.6, 1.0) if in_site else random.uniform(0.0, 0.4))
                else:
                    vals.append(random.gauss(2.0, 1.0) if in_site else random.gauss(0.0, 1.0))
            bw.addEntries(chr_id, s, values=vals, span=1, step=1)
    bw.close()
PYEOF
rbpbench con --in con_in.bed --ctrl-in con_ctrl.bed --phastcons con_phastcons.bw \
    --phylop con_phylop.bw --gtf "${GTF}" --out con_out
check_file con_out/report.rbpbench_con.html
check_file con_out/con_test_stats.tsv
check_file con_out/con_profiles.png
grep -q "signed-rank" con_out/con_test_stats.tsv || { echo "ERROR: paired sites not detected"; exit 1; }
rbpbench con --in con_in.bed --ctrl-in con_ctrl.bed --phylop con_phylop.bw \
    --pair-mode 3 --wrs-mode 3 --center-ext 10 --con-stat 2 --out con_unpaired_out
grep -q "rank-sum" con_unpaired_out/con_test_stats.tsv || { echo "ERROR: unpaired test not used"; exit 1; }


run_step "rbpbench optex"
rbpbench optex --in "${PUM2_BED}" --genome "${GENOME}" --rbp-id PUM2 --out optex_out
check_file optex_out/report.rbpbench_optex.html
check_file optex_out/optex_recommendation.tsv
check_file optex_out/optex_profiles.tsv
check_file optex_out/optex_extension_curves.tsv
check_file optex_out/optex_motif_hits.tsv
check_file optex_out/optex_profile.png
check_file optex_out/optex_extension_curves.png
grep -q "^all_motifs" optex_out/optex_recommendation.tsv || { echo "ERROR: combined motif statistics missing"; exit 1; }
rbpbench optex --in "${PUM2_BED}" --genome "${GENOME}" --regex TGTAHATA --anchor 3 \
    --ext-bg 2 --flank-ext 50 --n-boot 200 --no-mask --out optex_regex_out
check_file optex_regex_out/report.rbpbench_optex.html
rbpbench optex --in "${PUM2_BED}" --genome "${GENOME}" --motif-ids RF00032 PUM2_1 \
    --anchor 2 --flank-ext 40 --n-boot 200 --out optex_motif_ids_out
check_file optex_motif_ids_out/optex_motif_profiles.png



run_step "rbpbench bias"
# Second "method": same sites, extended by 20 nt on both sides (simulating a peak caller with wider peaks).
: > bias_in.txt
for spec in "PUM1:k562:${PUM1_BED}" "PUM2:k562:${PUM2_BED}" "RBFOX2:k562:${RBFOX2_K562_BED}" "RBFOX2:hepg2:${RBFOX2_HEPG2_BED}"; do
    IFS=":" read -r rbp ct bed <<< "${spec}"
    awk 'BEGIN{OFS="\t"} {s=$2-20; if (s<0) s=0; print $1,s,$3+20,$4,$5,$6}' "${bed}" > "bias_${rbp}_${ct}.wide.bed"
    printf "%s\tcaller_a\t%s\t%s\n%s\tcaller_b\t%s\t%s\n" "${rbp}" "${ct}" "${bed}" "${rbp}" "${ct}" "${OUT_DIR}/bias_${rbp}_${ct}.wide.bed" >> bias_in.txt
done
rbpbench bias --in bias_in.txt --genome "${GENOME}" --gtf "${GTF}" --min-sites 10 --out bias_out
check_file bias_out/report.rbpbench_bias.html
check_file bias_out/bias_dataset_features.tsv
check_file bias_out/bias_paired_stats.tsv
check_file bias_out/bias_overlap_stats.tsv
check_file bias_out/bias_paired_stats_by_data_id.tsv
grep -q "Median site length" bias_out/bias_paired_stats.tsv || { echo "ERROR: site length feature missing in bias paired stats"; exit 1; }
rbpbench bias --in bias_in.txt --genome "${GENOME}" --gtf "${GTF}" --min-sites 10 --top-sites 20 --compare data --out bias_data_out
check_file bias_data_out/report.rbpbench_bias.html


run_step "rbpbench diff"
# Second replicate: same sites shifted by 5 nt (within --match-dist).
awk 'BEGIN{OFS="\t"} {print $1,$2+5,$3+5,$4,$5,$6}' "${RBFOX2_K562_BED}" > diff_k562_rep2.bed
rbpbench diff --a "${RBFOX2_K562_BED}" diff_k562_rep2.bed --b "${RBFOX2_HEPG2_BED}" --a-id K562 --b-id HepG2 \
    --genome "${GENOME}" --gtf "${GTF}" --rbps RBFOX2 PUM1 --min-class-sites 5 --min-gene-sites 2 --out diff_out
for f in report.rbpbench_diff.html diff_sites.tsv diff_region_stats.tsv diff_composition_stats.tsv diff_motif_stats.tsv diff_gene_stats.tsv; do
    check_file "diff_out/${f}"
done
rbpbench diff --a "${RBFOX2_K562_BED}" --b "${RBFOX2_HEPG2_BED}" --genome "${GENOME}" --gtf "${GTF}" \
    --gene-mode 2 --no-motifs --min-class-sites 5 --out diff_gm2_out
check_file diff_gm2_out/report.rbpbench_diff.html
# Expressed genes: all genes with a site in either condition (from mode 2 site table).
awk -F"\t" 'NR>1 && $0 ~ /ENSG/ {for (i=1;i<=NF;i++) if ($i ~ /^ENSG/) print $i}' diff_out/diff_sites.tsv | sort -u > diff_exp_genes.txt
rbpbench diff --a "${RBFOX2_K562_BED}" --b "${RBFOX2_HEPG2_BED}" --genome "${GENOME}" --gtf "${GTF}" \
    --gene-mode 3 --exp-genes diff_exp_genes.txt --no-motifs --min-class-sites 5 --out diff_gm3_out
check_file diff_gm3_out/report.rbpbench_diff.html


run_step "rbpbench variant"
# SNVs at every 7th position of the RBFOX2 sites (alt = next base in ACGT order), as VCF.
awk 'BEGIN{OFS="\t"} {print $1,$2,$3,"s"NR,0,$6}' "${RBFOX2_K562_BED}" > variant_sites.bed
bedtools makewindows -b variant_sites.bed -w 1 -s 7 | bedtools getfasta -fi "${GENOME}" -bed - -tab | \
    awk 'BEGIN{OFS="\t"; print "##fileformat=VCFv4.2"; print "#CHROM\tPOS\tID\tREF\tALT"; n["A"]="C"; n["C"]="G"; n["G"]="T"; n["T"]="A"}
         {split($1,a,/[:-]/); b=toupper($2); if (b in n) print a[1],a[2]+1,".",b,n[b]}' > variant_test.vcf
rbpbench variant --vcf variant_test.vcf --in variant_sites.bed --gtf "${GTF}" --genome "${GENOME}" \
    --rbps RBFOX2 PUM1 QKI --out variant_out
for f in report.rbpbench_variant.html variant_motif_effects.tsv variant_rbp_effects.tsv variant_rbp_stats.tsv variant_motif_stats.tsv; do
    check_file "variant_out/${f}"
done
grep -q "RBFOX2" variant_out/variant_rbp_stats.tsv || { echo "ERROR: no RBFOX2 statistics in variant_rbp_stats.tsv"; exit 1; }
# TSV input, no --in / --gtf (both strands scanned), allele-specific background.
grep -v "^#" variant_test.vcf | awk 'BEGIN{OFS="\t"} {print $1,$2,$4,$5}' > variant_test.tsv
rbpbench variant --vcf variant_test.tsv --genome "${GENOME}" --rbps RBFOX2 PUM1 --bg-mode 1 --out variant_bg1_out
check_file variant_bg1_out/report.rbpbench_variant.html
# Background SNV set (--bg-vcf): alt = previous base in ACGT order.
grep -v "^#" variant_test.vcf | awk 'BEGIN{OFS="\t"; p["A"]="T"; p["C"]="A"; p["G"]="C"; p["T"]="G"} {print $1,$2,$4,p[$4]}' > variant_test_bg.tsv
rbpbench variant --vcf variant_test.vcf --bg-vcf variant_test_bg.tsv --vcf-id set1 --bg-vcf-id set2 --in variant_sites.bed \
    --genome "${GENOME}" --rbps RBFOX2 PUM1 --chunk-size 300 --out variant_bgvcf_out
check_file variant_bgvcf_out/variant_compare_rbp_stats.tsv
check_file variant_bgvcf_out/variant_rbp_stats.bg_vcf.tsv
grep -q "Comparison with background SNVs" variant_bgvcf_out/report.rbpbench_variant.html || { echo "ERROR: --bg-vcf comparison missing in variant report"; exit 1; }

echo ""
echo "ALL CI TESTS PASSED"
