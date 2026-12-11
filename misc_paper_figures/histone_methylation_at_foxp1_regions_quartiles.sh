#!/usr/bin/env bash
#
#SBATCH -J foxp1_histones_quartiles
#SBATCH --mail-type=BEGIN,END,FAIL
#SBATCH --output=logs/%x-%j.slurm.log
#SBATCH --nodes=1
#SBATCH --cpus-per-task=8
#SBATCH --mem=56G
#SBATCH --time=1:00:00
#SBATCH --account=kykwan0
#SBATCH --partition=standard
#SBATCH --qos=normal
#
# Heatmaps of H3K4me3 / H3K4me1 signal at Foxp1 CUT&RUN peaks, split into
# quartiles of Foxp1 signal (deeptools 3.5.1)
#
# Makes one figure:
#   quartiles.png / .pdf   All Foxp1 peaks, ranked by Foxp1 signal and split
#                          into N_groups equal-sized groups (default 4):
#                          top 25%, next 25%, next 25%, lowest 25%.
#                          Each group shows a random subsample of
#                          N_plotted_per_group of its regions, in rank order.
#
# Usage:
#   ./histone_methylation_at_foxp1_quartiles.sh             # computeMatrix + subset + plotHeatmap
#   ./histone_methylation_at_foxp1_quartiles.sh --resume    # reuse existing full matrix, subset + plot only
#   ./histone_methylation_at_foxp1_quartiles.sh -r -p 1000  # plot 1000 regions per quartile
#

set -Eeo pipefail

# ---------------------------------------------------------------- CLI ------
# Defaults (change here, or override on the command line)
N_groups=4                  # 4 = quartiles
N_plotted_per_group=1000
subsample_seed=1            # fixed, so the same regions are picked on every run

usage() {
    cat <<EOF
Usage: $(basename "$0") [--resume] [-p N_PLOTTED] [-g N_GROUPS] [--help]
  -r, --resume           Skip computeMatrix and plot from the existing matrix
  -p, --n-plotted NUM    Regions plotted per group, randomly picked from that
                         group and kept in rank order (default: ${N_plotted_per_group})
  -g, --n-groups NUM     Number of equal-sized groups (default: ${N_groups}, i.e. quartiles)
  -h, --help             Show this message
EOF
}

# Check that an option was given a positive whole number
need_positive_int() {
    if [[ ! "$2" =~ ^[1-9][0-9]*$ ]]; then
        echo "ERROR: $1 needs a positive whole number, got '${2}'" >&2
        usage >&2
        exit 1
    fi
}

resume=false
while [[ $# -gt 0 ]]; do
    case "$1" in
        -r|--resume)    resume=true; shift ;;
        -p|--n-plotted) need_positive_int "$1" "${2:-}"; N_plotted_per_group="$2"; shift 2 ;;
        -g|--n-groups)  need_positive_int "$1" "${2:-}"; N_groups="$2"; shift 2 ;;
        -h|--help)      usage; exit 0 ;;
        *)              echo "Unknown option: $1" >&2; usage >&2; exit 1 ;;
    esac
done

# ------------------------------------------------------------ config -------
outdir="figures/histone_methylation_at_foxp1_regions/quartiles"
if [[ "$N_groups" -eq 4 ]]; then
    base="quartiles"
else
    base="groups_x${N_groups}"
fi
# Every region, sorted by Foxp1. This is the same matrix the strides script
# makes, so --resume will also reuse that one if it can't find its own copy.
full_matrix="${outdir}/all_regions.sorted_by_foxp1.mat.gz"
strides_full_matrix="figures/histone_methylation_at_foxp1_regions/subsample-strides/all_regions.sorted_by_foxp1.mat.gz"
groups_matrix="${outdir}/${base}.mat.gz"              # subsampled groups, one region group per quartile
groups_labels_file="${outdir}/${base}.labels.txt"

# Total heatmap height (cm). All groups share this height, so raise it if
# each group looks too squashed. deeptools default: 28
heatmap_height=28

# Color range for each signal, in the same order as `samples`.
#   zmin: lower end of each colorbar
#   zmax: upper end of each colorbar. Leave empty to calculate it: for each
#         signal separately, the `zmax_percentile` of its values across ALL
#         regions (every quartile, not just the plotted subsample). To set it
#         by hand, list one value per signal, e.g.  zmax=( 5 40 12 )
zmin=( 0 0 0 )
zmax=( )
zmax_percentile=98
zmax_file="${outdir}/${base}.zmax.txt"                # calculated zmax values, one per signal

regions=(
    /nfs/turbo/umms-kykwan/projects/foxp1_seq/wildtype_cutnrun/macs2/merged.filtered.narrowPeak
)
samples=(
    /nfs/turbo/umms-kykwan/projects/foxp1_seq/wildtype_cutnrun/scaled_bdg_bigwig/merged.bw
    /nfs/turbo/umms-kykwan/projects/foxp1_seq/foxp1_cko_h3k4me3_cutntag/scaled_bdg_bigwig/ctrl_merged.bw
    /nfs/turbo/umms-kykwan/projects/foxp1_seq/foxp1_cko_h3k4me1_cutntag/scaled_bdg_bigwig/ctrl_merged.bw
)
# Keep in the same order as `samples`
sample_labels=( "Foxp1" "H3K4me3" "H3K4me1" )

# ----------------------------------------------------------- logging -------
mkdir -p "$outdir" logs
logfile="logs/${base}_$(date +%Y%m%d_%H%M%S).log"
exec > >(tee -a "$logfile") 2>&1

log() { printf '[%s] %s\n' "$(date '+%F %T')" "$*"; }
trap 'rc=$?; log "ERROR: line ${LINENO} exited with status ${rc}: ${BASH_COMMAND}"' ERR

log "Working in ${PWD}"
log "Log file: ${logfile}"
log "Resume mode: ${resume}"

module load python3.9-anaconda
log "deeptools version: $(deeptools --version 2>&1)"

# ------------------------------------------------------- computeMatrix -----
if [[ "$resume" == true ]]; then
    if [[ ! -s "$full_matrix" ]]; then
        if [[ -s "$strides_full_matrix" ]]; then
            log "No matrix in ${outdir}, reusing the one from the strides script"
            full_matrix="$strides_full_matrix"
        else
            log "ERROR: --resume given but matrix not found: ${full_matrix}"
            log "       (also checked ${strides_full_matrix})"
            exit 1
        fi
    fi
    log "Skipping computeMatrix, using existing ${full_matrix}"
else
    if [[ ${#samples[@]} -ne ${#sample_labels[@]} ]]; then
        log "ERROR: ${#samples[@]} samples but ${#sample_labels[@]} labels"
        exit 1
    fi
    for f in "${regions[@]}" "${samples[@]}"; do
        [[ -r "$f" ]] || { log "ERROR: cannot read input: $f"; exit 1; }
    done

    matrix_args=(
        --referencePoint center
        -R "${regions[@]}"
        -S "${samples[@]}"
        --samplesLabel "${sample_labels[@]}"
        --sortRegions descend
        --sortUsing mean
        --sortUsingSamples 1            # 1-based: rank regions by Foxp1 signal only
        -b 3000
        -a 3000
        --numberOfProcessors max
        -o "$full_matrix"
    )
    log "Running: computeMatrix reference-point $(printf '%q ' "${matrix_args[@]}")"
    computeMatrix reference-point "${matrix_args[@]}"
    log "Wrote ${full_matrix}"
fi

# ------------------------------------------- split into quartiles ----------
# The full matrix is already sorted by Foxp1 (highest first), so splitting
# the rows into N_groups equal-sized blocks gives the quartiles:
#   group 1 = top 25% of Foxp1 signal, ..., group 4 = lowest 25%.
# If the total isn't divisible by N_groups, the groups differ by at most 1 row.
# Each group becomes its own region group, so plotHeatmap draws them stacked
# in one figure on one color scale. Each group keeps a random subsample of
# N_plotted_per_group rows, in rank order, so each region gets its own row of
# pixels instead of being blended with its neighbours.
# This uses deeptools' own reader/writer so the matrix header stays correct.
log "Splitting regions into ${N_groups} groups, plotting ${N_plotted_per_group} per group -> ${groups_matrix}"
python - "$full_matrix" "$groups_matrix" "$groups_labels_file" \
         "$N_groups" "$N_plotted_per_group" "$subsample_seed" \
         "$zmax_file" "$zmax_percentile" <<'PY'
import sys
import numpy as np
from deeptools import heatmapper

src, dst, labels_file = sys.argv[1:4]
n_groups, n_plot, seed = int(sys.argv[4]), int(sys.argv[5]), int(sys.argv[6])
zmax_file, zmax_pct = sys.argv[7], float(sys.argv[8])
rng = np.random.default_rng(seed)

hm = heatmapper.heatmapper()
hm.read_matrix_file(src)
m = hm.matrix

if len(m.group_boundaries) > 2:
    sys.exit("ERROR: matrix has more than one region group; "
             "this step assumes a single regions file.")

all_values = m.matrix
all_regions = m.regions
total = all_values.shape[0]
if total < n_groups:
    sys.exit(f"ERROR: only {total} regions, can't split into {n_groups} groups")

# Row numbers where each group starts/ends, splitting as evenly as possible
edges = np.linspace(0, total, n_groups + 1).round().astype(int)
print(f"{total} regions in total, about {total // n_groups} per group")

picked = []          # row numbers (into the full matrix) that get plotted
boundaries = [0]
labels = []
for k in range(n_groups):
    start, end = int(edges[k]), int(edges[k + 1])
    size = end - start
    if n_plot < size:
        rows = np.sort(rng.choice(np.arange(start, end), size=n_plot, replace=False))
    else:
        print(f"WARNING: group {k + 1} has only {size} regions; plotting all of them")
        rows = np.arange(start, end)
    picked.extend(rows.tolist())
    boundaries.append(len(picked))
    if n_groups == 4:
        name = f"Q{k + 1}"
    else:
        name = f"Group {k + 1}"
    labels.append(f"{name}: ranks {start + 1}-{end} ({len(rows)} shown)")

m.matrix = all_values[picked, :]
m.regions = [all_regions[i] for i in picked]
m.group_boundaries = boundaries
m.group_labels = labels
hm.save_matrix(dst)

with open(labels_file, "w") as fh:
    fh.write("\n".join(labels) + "\n")
print(f"Wrote {len(labels)} groups, plotting {len(picked)} regions in total")
for lab in labels:
    print("  " + lab)

# --- upper color limit for each signal, calculated separately per signal
# across ALL regions (deeptools' own default pools all signals together)
b = m.sample_boundaries
used = np.ma.filled(all_values, np.nan)   # missing data -> NaN, then ignored
zmax = [float(np.nanpercentile(used[:, b[i]:b[i + 1]], zmax_pct))
        for i in range(len(b) - 1)]
with open(zmax_file, "w") as fh:
    fh.write(" ".join(f"{z:.4g}" for z in zmax) + "\n")
print(f"Calculated zMax ({zmax_pct:g}th percentile per signal): "
      + ", ".join(f"{s}={z:.4g}" for s, z in zip(m.sample_labels, zmax)))
PY
log "Wrote ${groups_matrix}"

# ------------------------------------------------------ color ranges -------
if [[ ${#zmax[@]} -eq 0 ]]; then
    read -ra zmax < "$zmax_file"
    log "Using calculated zMax: ${zmax[*]}"
else
    log "Using zMax set in config: ${zmax[*]}"
fi
if [[ ${#zmin[@]} -ne ${#sample_labels[@]} || ${#zmax[@]} -ne ${#sample_labels[@]} ]]; then
    log "ERROR: need one zmin and one zmax per signal (${#sample_labels[@]}); got ${#zmin[@]} and ${#zmax[@]}"
    exit 1
fi
log "Color ranges: $(for i in "${!sample_labels[@]}"; do printf '%s %s-%s; ' "${sample_labels[$i]}" "${zmin[$i]}" "${zmax[$i]}"; done)"

# --------------------------------------------------------- plotHeatmap -----
# Arguments: matrix file, output path without extension, file type,
# then one or more region labels (one per region group in the matrix).
# Any extra plotHeatmap options can go in the `extra_heatmap_args` array.
plot_heatmap() {
    local mat="$1"
    local out="${2}.${3}"
    shift 3
    local region_labels=( "$@" )

    local heatmap_args=(
        --matrixFile "$mat"
        -o "$out"
        --sortRegions keep              # keep the Foxp1 order from computeMatrix
        --missingDataColor white
        # --colorList "white,#c70001" "white,#0065b8" "white,#6628b5"
        --colorMap Reds Blues Purples
        --zMin "${zmin[@]}"             # one color range per signal
        --zMax "${zmax[@]}"
        --boxAroundHeatmaps yes
        --whatToShow "heatmap and colorbar"   # one colorbar under each signal
        --xAxisLabel ""
        --regionsLabel "${region_labels[@]}"
        "${extra_heatmap_args[@]}"
    )
    log "Running: plotHeatmap $(printf '%q ' "${heatmap_args[@]}")"
    plotHeatmap "${heatmap_args[@]}"
    log "Wrote ${out}"
}

mapfile -t group_labels < "$groups_labels_file"
extra_heatmap_args=( --heatmapHeight "$heatmap_height" )
plot_heatmap "$groups_matrix" "${outdir}/${base}" png "${group_labels[@]}"
plot_heatmap "$groups_matrix" "${outdir}/${base}" pdf "${group_labels[@]}"

log "Done"