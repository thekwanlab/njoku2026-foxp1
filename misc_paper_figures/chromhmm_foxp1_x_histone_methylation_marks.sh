#!/usr/bin/env bash
#
#SBATCH -J chromhmm
#SBATCH --mail-type=BEGIN,END,FAIL
#SBATCH --output=logs/%x-%j.slurm.log
#SBATCH --nodes=1
#SBATCH --cpus-per-task=1
#SBATCH --mem=8G
#SBATCH --time=1:00:00
#SBATCH --account=kykwan0
#SBATCH --partition=standard
#SBATCH --qos=normal
#
# One-off analysis: ChromHMM annotation + pie charts for regions where
# Foxp1 overlaps H3K4me3, and where Foxp1 overlaps H3K4me1.

set -euo pipefail

module load python3.9-anaconda
module load Bioinformatics bedtools2/2.31.1-zl7ag52

# ---- EDIT THIS: path to the chromHMM_region_analysis.py script ----
ANALYSIS_SCRIPT="/nfs/turbo/umms-kykwan/projects/programs/chromhmm-region-analysis/chromHMM_region_analysis.py"

FOXP1=/nfs/turbo/umms-kykwan/projects/foxp1_seq/wildtype_cutnrun/macs2/merged.filtered.narrowPeak
ME3=/nfs/turbo/umms-kykwan/projects/foxp1_seq/foxp1_cko_h3k4me3_cutntag/macs2/ctrl_merged.filtered.broadPeak
ME1=/nfs/turbo/umms-kykwan/projects/foxp1_seq/foxp1_cko_h3k4me1_cutntag/macs2/ctrl_merged.filtered.broadPeak

OUT_BASE=figures/genomic_annotations

run_one () {
    local mark_name=$1   # me1 or me3
    local mark_file=$2
    local outdir=${OUT_BASE}/foxp1_x_h3k4${mark_name}
    mkdir -p "$outdir"

    # Find the regions where Foxp1 and the histone mark overlap.
    # Keep only chrom/start/end, then sort and merge so no region is counted twice.
    bedtools intersect -a "$FOXP1" -b "$mark_file" \
        | cut -f1-3 \
        | sort -k1,1 -k2,2n \
        | bedtools merge -i - \
        > "${outdir}/foxp1_x_h3k4${mark_name}_overlap.bed"

    echo "h3k4${mark_name}: $(wc -l < "${outdir}/foxp1_x_h3k4${mark_name}_overlap.bed") overlapping regions"

    # Make the ChromHMM annotation, pie charts and summary CSV (default ChromHMM file)
    python "$ANALYSIS_SCRIPT" \
        --regions "${outdir}/foxp1_x_h3k4${mark_name}_overlap.bed" \
        --output_dir "$outdir"
}

run_one me3 "$ME3"
run_one me1 "$ME1"

echo "Done. Results are in ${OUT_BASE}/"