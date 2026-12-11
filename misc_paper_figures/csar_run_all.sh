#!/usr/bin/env bash
# Runs csar_disabled_by_foxp1.py once per cell type.
# Run this from the misc_paper_figures folder. The two python scripts
# (csar_disabled_by_foxp1.py and summarize_all_celltypes.py) should be in
# misc_paper_figures/scripts/ :
#     bash run_all_celltypes.sh

set -euo pipefail

SCRIPT_DIR="scripts"   # folder holding both python scripts, relative to misc_paper_figures
SCRIPT="$SCRIPT_DIR/csar_disabled_by_foxp1.py"
SUMMARY_SCRIPT="$SCRIPT_DIR/summarize_all_celltypes.py"
CELLTYPE_SPECIFIC_AR_DIR="../../p7_sc_multiome_atlas/analysis/bonsai_clustering/celltype_specific_accessibility"
FOXP1_BINDING="../wildtype_cutnrun/macs2/merged.filtered.narrowPeak"
H3K4ME1_DOWN="../foxp1_cko_h3k4me1_cutntag/diffbind_files/downDB_sites.bed"
OUT_ROOT="figures/csar_foxp1_action"

# Stop early if an input is missing.
for f in "$SCRIPT" "$SUMMARY_SCRIPT" "$FOXP1_BINDING" "$H3K4ME1_DOWN"; do
    [ -e "$f" ] || { echo "ERROR: cannot find $f (are you in misc_paper_figures?)" >&2; exit 1; }
done

shopt -s nullglob
files=("$CELLTYPE_SPECIFIC_AR_DIR"/*.sorted.bed)
[ ${#files[@]} -gt 0 ] || { echo "ERROR: no *.sorted.bed files found in $CELLTYPE_SPECIFIC_AR_DIR" >&2; exit 1; }

for celltype_specific_AR in "${files[@]}"; do
    celltype=$(basename "$celltype_specific_AR" .sorted.bed)
    echo "=== $celltype ==="
    python3 "$SCRIPT" \
        --celltype_specific_AR "$celltype_specific_AR" \
        --foxp1_binding "$FOXP1_BINDING" \
        --h3k4me1_down "$H3K4ME1_DOWN" \
        --out "$OUT_ROOT/$celltype" > /dev/null
done

echo "=== all celltypes (summary bar charts) ==="
python3 "$SUMMARY_SCRIPT" --results_root "$OUT_ROOT"

echo
echo "Done."
echo "  Per cell type: $OUT_ROOT/<celltype>/"
echo "  All cell types: $OUT_ROOT/all_celltypes/"