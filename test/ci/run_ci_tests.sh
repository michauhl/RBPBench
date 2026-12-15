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
fimo --version
cmsearch -h | head -2


run_step "benchlib doctests"
# Doctests use relative paths to rbpbench/test_data, so run from rbpbench folder.
(cd "${REPO_DIR}/rbpbench" && python -m doctest benchlib.py)
echo "OK: doctests passed"


run_step "rbpbench info"
rbpbench info > info.txt
check_file info.txt


run_step "rbpbench search"
rbpbench search --in "${RBFOX2_K562_BED}" --genome "${GENOME}" --gtf "${GTF}" \
    --rbps PUM1 PUM2 RBFOX2 SLBP --regex AATAAA --ext 10 --plot-motifs \
    --out search_out
check_file search_out/report.rbpbench_search.html
check_file search_out/motif_plots.rbpbench_search.html
check_file search_out/rbp_hit_stats.tsv
check_file search_out/motif_hits.rbpbench_search.bed


run_step "rbpbench batch"
printf "PUM1\tclipper_idr\tk562_eclip\t%s\n" "${PUM1_BED}" > batch_in.txt
printf "PUM2\tclipper_idr\tk562_eclip\t%s\n" "${PUM2_BED}" >> batch_in.txt
printf "RBFOX2\tclipper_idr\tk562_eclip\t%s\n" "${RBFOX2_K562_BED}" >> batch_in.txt
printf "RBFOX2\tclipper_idr\thepg2_eclip\t%s\n" "${RBFOX2_HEPG2_BED}" >> batch_in.txt
rbpbench batch --bed batch_in.txt --genome "${GENOME}" --gtf "${GTF}" \
    --ext 10 --regex AATAAA --out batch_out
check_file batch_out/report.rbpbench_batch.html
check_file batch_out/rbp_hit_stats.tsv


run_step "rbpbench compare"
rbpbench compare --in batch_out --out compare_out
check_file compare_out/report.rbpbench_compare.html


run_step "rbpbench enmo"
rbpbench enmo --in "${RBFOX2_K562_BED}" --genome "${GENOME}" --gtf "${GTF}" \
    --rbps PUM1 PUM2 RBFOX2 --ext 10 --random-seed 1 --out enmo_out
check_file enmo_out/report.rbpbench_enmo.html


run_step "rbpbench nemo"
rbpbench nemo --in "${RBFOX2_K562_BED}" --genome "${GENOME}" --gtf "${GTF}" \
    --rbps PUM1 PUM2 RBFOX2 --ext 30 --random-seed 1 --out nemo_out
check_file nemo_out/report.rbpbench_nemo.html


run_step "rbpbench searchrna"
rbpbench searchrna --in "${TR_BED}" --genome "${GENOME}" --gtf "${GTF}" \
    --rbps PUM1 PUM2 RBFOX2 --out searchrna_out
check_file searchrna_out/motif_hits.rbpbench_searchrna.bed


run_step "rbpbench searchseq"
bedtools getfasta -fi "${GENOME}" -bed "${RBFOX2_K562_BED}" -s -fo seqs.fa
rbpbench searchseq --in seqs.fa --rbps PUM1 PUM2 RBFOX2 --out searchseq_out
check_file searchseq_out/motif_hits.rbpbench_searchseq.bed


run_step "rbpbench searchregex"
rbpbench searchregex --in "${RBFOX2_K562_BED}" --genome "${GENOME}" \
    --regex TGCATG --make-uniq-headers --out searchregex_out
check_file searchregex_out/motif_hits.rbpbench_searchregex.bed


run_step "rbpbench tomtom"
rbpbench tomtom --in TGTAAATA --out tomtom_out
check_file tomtom_out/tomtom.tsv


echo ""
echo "ALL CI TESTS PASSED"
