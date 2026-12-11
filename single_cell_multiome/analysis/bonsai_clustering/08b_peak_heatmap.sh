#!/usr/bin/env bash

echo "Working in ${PWD}"
# sleep 5

deeptools --version

if [ ! -f "diffbind_files/L2-5_IT_macs2/L2-5_IT_atac_peaks.bed" ];  then
    module load Bioinformatics py-macs2/2.2.4-4abp2hm
    macs2 --version

    # generate regions for analysis
    macs2 callpeak \
        -t atac_exports/fragments/cluster_lump_L2-5_IT_cKO_F.bed \
            atac_exports/fragments/cluster_lump_L2-5_IT_cKO_M.bed \
            atac_exports/fragments/cluster_lump_L2-5_IT_ctrl_F.bed \
            atac_exports/fragments/cluster_lump_L2-5_IT_ctrl_M.bed \
        -f BEDPE \
        -n L2-5_IT_atac \
        --outdir diffbind_files/L2-5_IT_macs2/ \
        -g mm \
        --keep-dup all \
        --seed 0 \
        --nomodel

    cut -f1-3 diffbind_files/L2-5_IT_macs2/L2-5_IT_atac_peaks.narrowPeak \
        > diffbind_files/L2-5_IT_macs2/L2-5_IT_atac_peaks.bed
    rm diffbind_files/L2-5_IT_macs2/L2-5_IT_atac_peaks.xls \
        diffbind_files/L2-5_IT_macs2/L2-5_IT_atac_peaks.narrowPeak \
        diffbind_files/L2-5_IT_macs2/L2-5_IT_atac_summits.bed
else
    echo 'MACS2 output already exists: diffbind_files/L2-5_IT_macs2/5_IT_atac_peaks.bed'
    echo 'Skipping peak calling'
fi

module purge
module load python3.9-anaconda

celltypes=(
    "lump_L2-5_IT"
    "L5_ET"
    "L6_CT"
)

for celltype in "${celltypes[@]}"; do
    echo $celltype
    mkdir -p \
        diffbind_files/${celltype} \
        figures/diffbind_figures

    echo "Computing heatmap matrix for $celltype"
    computeMatrix reference-point \
        --referencePoint center \
        -R diffbind_files/L2-5_IT_macs2/L2-5_IT_atac_peaks.bed \
        -S atac_exports/fragments_RPKM_bigwig/genotype_${celltype}_ctrl.bw \
            atac_exports/fragments_RPKM_bigwig/genotype_${celltype}_cKO.bw \
        -o diffbind_files/${celltype}/peak_heatmap.mat.gz \
        -b 1000 -a 1000 \
        --sortRegions keep \
        --numberOfProcessors max

    plot_heatmap_filetype() {
        filetype=$1
        if [ -z $1 ]
        then
            filetype="png"
        fi

        echo "Running deeptools plotHeatmap to figures/diffbind_figures/peak_heatmap_${celltype}.$filetype"
        plotHeatmap \
            --matrixFile diffbind_files/${celltype}/peak_heatmap.mat.gz \
            -o figures/diffbind_figures/peak_heatmap_${celltype}.$filetype \
            --sortRegions descend \
            --missingDataColor white \
            --colorMap Oranges \
            --boxAroundHeatmaps yes \
            --whatToShow 'plot and heatmap' \
            --xAxisLabel '' \
            --regionsLabel "L2-5 IT Specific Accessibility sites" \
            --samplesLabel 'Control' 'cKO' \
            --legendLocation 'upper-left'
    }

    plot_heatmap_filetype png
    plot_heatmap_filetype pdf
done


