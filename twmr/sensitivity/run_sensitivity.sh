#!/bin/bash
# run_sensitivity.sh  (final version, 2026-12-02)
# Usage (from the pipeline folder, after the main run): bash twmr/sensitivity/run_sensitivity.sh <run folder> <gene list>
# Rebuilds the models under each alternative choice (one change at a time) and re-estimates them.
# Variants: base (repeats the main analysis as a self-check), min2 / min4 (2 or 4 shared eQTLs needed to compare two genes,
# instead of 3), fewest (among correlated neighbors keep the one sharing fewer eQTLs with the focal gene), sharedall (gene
# correlation over all shared eQTLs, not only mutually independent ones), strength (instruments pruned by strength only,
# without giving priority to the focal gene's).
# Writes <run>/sens_est_<variant>.tsv, one row per gene that could reach significance (P < 1e-3 at some stage).
set -euo pipefail
[ $# -eq 2 ] || { echo "usage: bash run_sensitivity.sh <run folder> <gene list>"; exit 1; }
RUN="$1"; GENES="$2"; J="${TWMR_JOBS:-12}"; HERE="$(cd "$(dirname "$0")" && pwd)"
PANEL_N="$(grep '^panel_n=' "$RUN/settings.txt" | cut -d= -f2)"
variant() {   # tag, then environment settings
  local tag="$1"; shift
  echo "===== $(date +%H:%M:%S) variant: $tag  ($*)"
  env "$@" python3 "$HERE/twmr_v3_sens.py" build --run "$RUN" --genes "$GENES" --jobs "$J" --tag "$tag" | tail -1
  TWMR_JOBS="$J" Rscript "$HERE/sensitivity_v3.R" "$PANEL_N" "$RUN/genes_$tag" "$RUN/sens_est_$tag.tsv"
}
variant base      TWMR_MIN_SHARED=3
if diff -rq "$RUN/genes" "$RUN/genes_base" > /dev/null; then echo "CHECK: base variant reproduces the main models exactly"; else echo "CHECK FAILED: base variant differs from the main models"; exit 1; fi
variant min2      TWMR_MIN_SHARED=2
variant min4      TWMR_MIN_SHARED=4
variant fewest    TWMR_NEIGHBOR_ORDER=fewest
variant sharedall TWMR_SHARED_SET=all
variant strength  TWMR_PRUNE_PRIORITY=strength
echo "===== $(date +%H:%M:%S) done"
