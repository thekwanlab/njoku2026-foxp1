#!/usr/bin/env bash
# Run from project root: bash scripts/run_cell_cdfs.sh
# Runs scripts/cell_cdfs.R once per staining panel; outputs go to results/cell_cdfs/<panel>/
set -euo pipefail

for panel in CUX1_CTIP2_FOG2 FOXP1_RORB ID2_EdU14.5_SOX5 EDU14-R_RORA-B_RORB-G; do
  echo "=== $panel ==="
  Rscript scripts/cell_cdfs.R "$panel"
done
