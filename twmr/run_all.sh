#!/bin/bash
# =============================================================================
# run_all.sh  (final version, 2026-12-02)
# Runs the whole analysis from the prepared input files, in order. Run it from the pipeline folder:
#   bash twmr/run_all.sh <run folder (new)> <gene list> <outcome file> <full T2D file>
# Example:
#   bash twmr/run_all.sh runs/t2d_final data/cm_genes.txt data/t2d_suzuki2024_eur_rs.tsv "/path/to/EUR_Metal_LDSC-CORR_Neff.v2.txt"
# Optional: TWMR_JOBS=<cores> (default 12); TWMR_FROM=<step> restarts an existing run at that step (4 to 8).
# See README.md for the inputs each step needs.
# =============================================================================
set -euo pipefail
[ $# -eq 4 ] || { sed -n '2,9p' "$0"; exit 1; }
RUN="$1"; GENES="$2"; OUTCOME="$3"; T2D_FULL="$4"; J="${TWMR_JOBS:-12}"; FROM="${TWMR_FROM:-1}"; HERE="$(cd "$(dirname "$0")" && pwd)"; RES="$RUN/results"
for t in python3 Rscript plink gcta; do command -v "$t" > /dev/null || { echo "ERROR: $t not found"; exit 1; }; done
for f in "$GENES" "$OUTCOME" "$T2D_FULL"; do [ -s "$f" ] || { echo "ERROR: missing $f"; exit 1; }; done
step() { echo; echo "===== $(date +%H:%M:%S) $*"; }
EQTL="${TWMR_EQTL:-data/cis-eQTL_significant_20181017.txt.gz}"; PANEL="${TWMR_PANEL:-ref/cache}"
if [ "$FROM" -le 1 ]; then step "1. SNP filters and database";        python3 "$HERE/twmr_v3.py" prep --run "$RUN" --outcome "$OUTCOME" --eqtl "$EQTL" --panel "$PANEL"; fi
if [ "$FROM" -le 2 ]; then step "2. Models (instruments, genes, LD)"; python3 "$HERE/twmr_v3.py" build --run "$RUN" --genes "$GENES" --jobs "$J"; fi
PANEL_N="$(grep '^panel_n=' "$RUN/settings.txt" | cut -d= -f2)"; mkdir -p "$RES"
if [ "$FROM" -le 3 ]; then step "3. Estimates and heterogeneity (LD panel n = $PANEL_N)"; TWMR_JOBS="$J" Rscript "$HERE/MR_v5.R" "$PANEL_N" "$RES/estimates.tsv" "$RUN/genes"; fi
step "4. Gene lists";                            python3 "$HERE/make_results.py" lists "$RUN" "$RES"
step "5. Steiger directionality";                Rscript "$HERE/steiger_v3.R" "$RES/estimates.tsv" "$RES/followup_genes.txt" "$RES/steiger.tsv" "$RUN/genes"
step "6. Colocalization";                        bash "$HERE/coloc_v3.sh" "$PWD" "$T2D_FULL" "$RES/followup_genes.txt" "$RES/coloc.tsv"
step "7. Independent check with the MendelianRandomization package (significant genes)"
rm -rf "$RES/mr_check"; mkdir -p "$RES/mr_check"
while read -r g; do [ -n "$g" ] && Rscript "$HERE/check_gene_mr.R" "$RUN/genes" "$g" "$RES/estimates.tsv" "$RES/mr_check/$g.tsv" > /dev/null < /dev/null; done < "$RES/significant_genes.txt"
awk -F'\t' 'FNR==1{f=FILENAME; sub(/.*\//,"",f); sub(/\.tsv$/,"",f); if(NR==1) print "gene\t"$0; next} {print f"\t"$0}' "$RES"/mr_check/ENSG*.tsv > "$RES/mr_package_check.tsv"
step "8. Final gene table";                      python3 "$HERE/make_results.py" table "$RUN" "$RES"
step "done. Results are in $RES"
