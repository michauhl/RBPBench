#!/usr/bin/env bash
# Download source files for build_motif_db_4.py (CISBP-RNA 2.0, oRNAment v2, ATtRACT).
# Usage: download_sources.sh OUT_DIR
set -euo pipefail
OUT="$1"; mkdir -p "$OUT/dl" "$OUT/cis" "$OUT/attract"; cd "$OUT"
UA="Mozilla/5.0"
ORN="https://rnabiology.ircm.qc.ca/oRNAmentv2/static/download"
CIS="https://cisbp-rna.ccbr.utoronto.ca"
for f in oRNAment_motif_ppms.meme Motif.Info.tsv; do curl -fsSL -A "$UA" -o "dl/$f" "$ORN/$f"; done
curl -fsSL -k -A "$UA" -o dl/ATtRACT.zip https://attract.cnic.es/attract/static/ATtRACT.zip
unzip -o -q -DD dl/ATtRACT.zip -d attract
# CISBP-RNA creates the human archive on request.
curl -fsSL -k -A "$UA" -o dl/cisbp.html --data-urlencode "selSpec=Homo_sapiens" --data "Spec[]=RBP_Information&Spec[]=PFMs" \
    --data-urlencode "submit=Download Species Archive!" "$CIS/bulk_archive.php"
curl -fsSL -k -g -A "$UA" -o dl/cis.zip "$CIS/$(grep -oE 'tmp/Homo[^"]*' dl/cisbp.html | head -1)"
unzip -o -q -DD dl/cis.zip -d cis
# Stem-loop models of the HTR-SELEX motifs (Jolma et al. 2020), for build_stem_loop_cms.py:
# base-pairing percentages from the authors' repository, and the supplemental tables.
curl -fsSL -A "$UA" -o basepairingInfo.zip https://raw.githubusercontent.com/zhjilin/rmap/HEAD/Scripts-HTR/1.MotifPresentation/basepairingInfo.zip
if [ ! -f Supplemental_Tables_S1-S8.xlsx ]; then
    echo "NOTE: download Supplemental_Tables_S1-S8.xlsx (Supplemental Tables S1-S8 of" >&2
    echo "      https://genome.cshlp.org/content/30/7/962, PMID 32703884) into $OUT by hand," >&2
    echo "      the journal server refuses automated downloads." >&2
fi
# HTR-SELEX reads for stem_loop_cm_test.py: run report of the project, and the
# selection reads of the runs picked by stem_loop_cm_pick_runs.py (~170 MB).
curl -fsSL -o ena_PRJEB25907.tsv "https://www.ebi.ac.uk/ena/portal/api/filereport?accession=PRJEB25907&result=read_run&fields=run_accession,sample_alias,experiment_title,library_name,fastq_bytes,fastq_ftp,submitted_ftp&format=tsv"
RUNS="$(dirname "$(readlink -f "$0")")/stem_loop_cm_runs.tsv"
mkdir -p fq
while IFS=$'\t' read -r rbp run barcode batch cycle bytes url; do
    [ "$rbp" = "rbp" ] && continue
    [ "$(stat -c %s "fq/$run.fq.gz" 2>/dev/null || echo 0)" = "$bytes" ] && continue
    # For a few runs the fastq file is missing, then the submitted file works.
    sub="$(awk -F'\t' -v r="$run" '$1==r{print $7}' ena_PRJEB25907.tsv)"
    ok=0
    for u in "$url" "$sub"; do
        [ -z "$u" ] && continue
        curl -fsS -o "fq/$run.fq.gz" "https://$u" </dev/null || continue
        gzip -t "fq/$run.fq.gz" 2>/dev/null && { ok=1; break; }
    done
    [ "$ok" = 1 ] || echo "WARNING: could not download reads of $rbp ($run)" >&2
done < "$RUNS"

echo "Done. # CISBP-RNA matrices: $(ls cis/pwms_all_motifs | wc -l), # read files: $(ls fq | wc -l)"
