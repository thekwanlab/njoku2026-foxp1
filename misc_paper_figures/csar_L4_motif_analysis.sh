#!/usr/bin/env bash
#
#SBATCH -J homer_foxp1_L4
#SBATCH --mail-type=BEGIN,END,FAIL
#SBATCH --output=logs/%x-%j.slurm.log
#SBATCH --nodes=1
#SBATCH --cpus-per-task=4
#SBATCH --mem=16G
#SBATCH --time=1:00:00
#SBATCH --account=kykwan0
#SBATCH --partition=standard
#SBATCH --qos=normal
#
# csar_L4_motif_analysis.sh
#
# HOMER motif analysis of L4 IT regions that overlap BOTH Foxp1 binding and
# H3K4me1 loss ("foxp1_binding and h3k4me1_down"), run against three
# different backgrounds:
#
#   1. bg_foxp1_only   : regions overlapped by "foxp1_binding only"
#   2. bg_all_other    : every other region in the overlap table
#   3. bg_wt_cutnrun   : all peaks in ../wildtype_cutnrun/macs2/merged.filtered.narrowPeak
#
# NOTE: csar_run_all.sh must be run first. It produces the input table
#       figures/csar_foxp1_action/L4_IT/overlap_table.tsv
#
# Usage (from the same directory you ran csar_run_all.sh from):
#   mkdir -p logs                      # Slurm needs this folder to exist before the job starts
#   sbatch csar_L4_motif_analysis.sh
#
# It can also be run directly with bash, outside Slurm.
#
# All results are written to figures/csar_L4_motifs/

set -euo pipefail

# ---------------------------------------------------------------------------
# Settings
# ---------------------------------------------------------------------------
OVERLAP_TABLE="figures/csar_foxp1_action/L4_IT/overlap_table.tsv"
WT_PEAKS="../wildtype_cutnrun/macs2/merged.filtered.narrowPeak"
OUT_DIR="figures/csar_L4_motifs"

GENOME="mm10"
SIZE=200          # region size HOMER uses around each peak center
N_MOTIFS=15       # number of de novo motifs to find (-S)

# Number of CPU cores for HOMER (-p). Uses, in order:
#   1. THREADS if you set it yourself (THREADS=16 bash csar_L4_motif_analysis.sh)
#   2. the CPUs Slurm gave this job (--cpus-per-task above)
#   3. 1 if neither is set
THREADS="${THREADS:-${SLURM_CPUS_PER_TASK:-1}}"

TARGET_LABEL="foxp1_binding and h3k4me1_down"
FOXP1_ONLY_LABEL="foxp1_binding only"

# ---------------------------------------------------------------------------
# Checks
# ---------------------------------------------------------------------------
if ! command -v findMotifsGenome.pl >/dev/null 2>&1; then
    echo "ERROR: findMotifsGenome.pl (HOMER) not found in PATH." >&2
    exit 1
fi

if [[ ! -s "$OVERLAP_TABLE" ]]; then
    echo "ERROR: $OVERLAP_TABLE not found or empty. Run csar_run_all.sh first." >&2
    exit 1
fi

if [[ ! -s "$WT_PEAKS" ]]; then
    echo "ERROR: wildtype peak file $WT_PEAKS not found or empty." >&2
    exit 1
fi

mkdir -p "$OUT_DIR/region_files"

echo "Started:  $(date)"
echo "Host:     $(hostname)"
echo "Job ID:   ${SLURM_JOB_ID:-not running under Slurm}"
echo "Threads:  $THREADS"
echo

# ---------------------------------------------------------------------------
# Build region files
#
# The overlap table has no unique region names (the name column is "."),
# so we create a 6-column BED (chrom, start, end, unique_id, score, strand)
# that HOMER can read. The table is tab-separated, so splitting on tabs keeps
# the "overlapped_by" values with spaces in them intact.
# ---------------------------------------------------------------------------

# Write regions from the overlap table to a BED file.
#   $1 = mode: "equal" keeps rows whose overlapped_by == label,
#              "notequal" keeps rows whose overlapped_by != label
#   $2 = label
#   $3 = id prefix
#   $4 = output file
table_to_bed () {
    local mode="$1" label="$2" prefix="$3" out="$4"
    awk -F'\t' -v OFS='\t' -v mode="$mode" -v label="$label" -v prefix="$prefix" '
        NR == 1 { next }   # skip header
        {
            keep = (mode == "equal") ? ($9 == label) : ($9 != label)
            if (keep) {
                n++
                print $1, $2, $3, prefix "_" n, ".", "+"
            }
        }' "$OVERLAP_TABLE" > "$out"
}

TARGET_BED="$OUT_DIR/region_files/target_foxp1_and_h3k4me1_down.bed"
BG_FOXP1_ONLY_BED="$OUT_DIR/region_files/bg_foxp1_binding_only.bed"
BG_ALL_OTHER_BED="$OUT_DIR/region_files/bg_all_other_regions.bed"
BG_WT_BED="$OUT_DIR/region_files/bg_wt_cutnrun_peaks.bed"

table_to_bed equal    "$TARGET_LABEL"     target    "$TARGET_BED"
table_to_bed equal    "$FOXP1_ONLY_LABEL" foxp1only "$BG_FOXP1_ONLY_BED"
table_to_bed notequal "$TARGET_LABEL"     other     "$BG_ALL_OTHER_BED"

# Wildtype CUT&RUN peaks: keep only the first 3 columns and add IDs/strand.
awk -v OFS='\t' '
    $0 ~ /^(#|track|browser)/ { next }
    NF >= 3 { n++; print $1, $2, $3, "wtpeak_" n, ".", "+" }
' "$WT_PEAKS" > "$BG_WT_BED"

# Report region counts and stop if any set is empty.
echo "Region counts:"
for f in "$TARGET_BED" "$BG_FOXP1_ONLY_BED" "$BG_ALL_OTHER_BED" "$BG_WT_BED"; do
    n=$(wc -l < "$f")
    printf "  %-60s %s\n" "$(basename "$f")" "$n"
    if [[ "$n" -eq 0 ]]; then
        echo "ERROR: $f has no regions." >&2
        exit 1
    fi
done | tee "$OUT_DIR/region_counts.txt"

# ---------------------------------------------------------------------------
# Run HOMER
# ---------------------------------------------------------------------------
run_homer () {
    local bg="$1" name="$2"
    local out="$OUT_DIR/$name"
    echo
    echo "=== Running HOMER: $name ($(date)) ==="
    echo "  target     : $TARGET_BED"
    echo "  background : $bg"
    echo "  output     : $out"
    findMotifsGenome.pl \
        "$TARGET_BED" \
        "$GENOME" \
        "$out" \
        -size "$SIZE" -S "$N_MOTIFS" \
        -p "$THREADS" \
        -bg "$bg" \
        2>&1 | tee "$OUT_DIR/${name}.log"
}

# 1. Target vs "foxp1_binding only" regions
run_homer "$BG_FOXP1_ONLY_BED" "1_vs_foxp1_binding_only"

# 2. Target vs all other regions in the overlap table
run_homer "$BG_ALL_OTHER_BED"  "2_vs_all_other_regions"

# 3. Target vs all wildtype CUT&RUN peaks
run_homer "$BG_WT_BED"         "3_vs_wt_cutnrun_peaks"

echo
echo "Finished: $(date)"
echo "Results are in $OUT_DIR/"