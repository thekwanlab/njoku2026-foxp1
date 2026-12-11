#!/usr/bin/env bash
#
#SBATCH -J foxp1_histones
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
# Heatmaps of H3K4me3 / H3K4me1 signal at Foxp1 CUT&RUN peaks (deeptools 3.5.1)
#
# Usage:
#   ./histone_methylation_at_foxp1_regions.sh            # computeMatrix + plotHeatmap
#   ./histone_methylation_at_foxp1_regions.sh --resume   # reuse existing matrix, plot only
#

set -Eeo pipefail

# ---------------------------------------------------------------- CLI ------
usage() {
    cat <<EOF
Usage: $(basename "$0") [--resume] [--help]
  -r, --resume   Skip computeMatrix and plot from the existing matrix
  -h, --help     Show this message
EOF
}

resume=false
while [[ $# -gt 0 ]]; do
    case "$1" in
        -r|--resume) resume=true; shift ;;
        -h|--help)   usage; exit 0 ;;
        *)           echo "Unknown option: $1" >&2; usage >&2; exit 1 ;;
    esac
done

# ------------------------------------------------------------ config -------
outdir="figures/histone_methylation_at_foxp1_regions"
prefix="random_5000"
matrix="${outdir}/${prefix}.mat.gz"

# Color range for each signal, in the same order as `samples`.
#   zmin: lower end of each colorbar
#   zmax: upper end of each colorbar. Leave empty to calculate it: for each
#         signal separately, the `zmax_percentile` of its values across all
#         regions in the matrix. To set it by hand, list one value per
#         signal, e.g.  zmax=( 5 40 12 )
zmin=( 0 0 0 )
zmax=( )
zmax_percentile=98
zmax_file="${outdir}/${prefix}.zmax.txt"        # calculated zmax values, one per signal

regions=(
    # /nfs/turbo/umms-kykwan/projects/foxp1_seq/wildtype_cutnrun/macs2/merged.filtered.narrowPeak
    "data/foxp1_regions_${prefix}.narrowPeak"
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
logfile="logs/${prefix}_$(date +%Y%m%d_%H%M%S).log"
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
    if [[ ! -s "$matrix" ]]; then
        log "ERROR: --resume given but matrix not found: ${matrix}"
        exit 1
    fi
    log "Skipping computeMatrix, using existing ${matrix}"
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
        --sortUsingSamples 1            # 1-based: sort by Foxp1
        -b 3000
        -a 3000
        --numberOfProcessors max
        -o "$matrix"
    )
    log "Running: computeMatrix reference-point $(printf '%q ' "${matrix_args[@]}")"
    computeMatrix reference-point "${matrix_args[@]}"
    log "Wrote ${matrix}"
fi

# ------------------------------------------------------ color ranges -------
# Only calculate zmax when it wasn't set by hand in the config.
# Each signal gets its own upper limit (deeptools' own default pools all
# signals together into one range).
if [[ ${#zmax[@]} -eq 0 ]]; then
    log "Calculating zMax (${zmax_percentile}th percentile per signal) -> ${zmax_file}"
    python - "$matrix" "$zmax_file" "$zmax_percentile" <<'PY'
import sys
import numpy as np
from deeptools import heatmapper

src, zmax_file, zmax_pct = sys.argv[1], sys.argv[2], float(sys.argv[3])

hm = heatmapper.heatmapper()
hm.read_matrix_file(src)
m = hm.matrix

b = m.sample_boundaries
values = np.ma.filled(m.matrix, np.nan)   # missing data -> NaN, then ignored
zmax = [float(np.nanpercentile(values[:, b[i]:b[i + 1]], zmax_pct))
        for i in range(len(b) - 1)]
with open(zmax_file, "w") as fh:
    fh.write(" ".join(f"{z:.4g}" for z in zmax) + "\n")
print(f"Calculated zMax ({zmax_pct:g}th percentile per signal): "
      + ", ".join(f"{s}={z:.4g}" for s, z in zip(m.sample_labels, zmax)))
PY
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
plot_heatmap() {
    local filetype="${1:-png}"
    local out="${outdir}/${prefix}.${filetype}"

    local heatmap_args=(
        --matrixFile "$matrix"
        -o "$out"
        --sortRegions keep
        --missingDataColor white
        # --colorList "white,#c70001" "white,#0065b8" "white,#6628b5"
        --colorMap Reds Blues Purples
        --zMin "${zmin[@]}"             # one color range per signal
        --zMax "${zmax[@]}"
        --boxAroundHeatmaps yes
        --whatToShow "heatmap and colorbar"   # one colorbar under each signal
        --xAxisLabel ""
        --regionsLabel "Foxp1 Binding Regions"
    )
    log "Running: plotHeatmap $(printf '%q ' "${heatmap_args[@]}")"
    plotHeatmap "${heatmap_args[@]}"
    log "Wrote ${out}"
}

plot_heatmap png
plot_heatmap pdf

log "Done"