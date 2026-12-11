#!/usr/bin/env bash

echo "Working in ${PWD}"
# sleep 2

module load python3.9-anaconda
deeptools --version

write_matrix() {
    # if [ ! -f matrices/q2_cobinding/q2_cobinding.mat.gz ]
    if [ 1 ]
    then
        echo "Heatmap matrix for q2_cobinding does not exist"
        echo 'Running deeptools computeMatrix'
        echo 'This may take a while. Consider using multiple processors'

        computeMatrix reference-point \
            --referencePoint TSS \
            -R files/Q2_wt_expr_tss.bed \
            -S /nfs/turbo/umms-kykwan/projects/foxp1_seq/wildtype_cutnrun/scaled_bdg_bigwig/merged.bw \
                /nfs/turbo/umms-kykwan/projects/foxp1_seq/wildtype_cutnrun/scaled_bdg_bigwig/9471-ML-1_ACAGTGATCT-ACCGAGATCT_S1.bw \
                /nfs/turbo/umms-kykwan/projects/foxp1_seq/GEO/GSM7921615_ChIP_mm_E18_FOXP1_1.bw \
                /nfs/turbo/umms-kykwan/projects/foxp1_seq/GEO/GSM7921613_ChIP_mm_E18_BCL11A_1.bw \
            -o matrices/q2_cobinding/q2_cobinding.mat.gz \
            -b 3000 -a 3000 \
            --binSize 20 \
            --sortRegions keep \
            --numberOfProcessors max
    fi
}

plot_heatmap_filetype() {
    filetype=$1

    echo "Running deeptools plotHeatmap to figures/q2_cobinding/q2_cobinding.${filetype}"
    plotHeatmap \
        --matrixFile matrices/q2_cobinding/q2_cobinding.mat.gz \
        -o figures/q2_cobinding.${filetype} \
        --whatToShow 'plot and heatmap' \
        --sortRegions descend \
        --regionsLabel "TSS of Q2 Genes by WT Expr"\
        --samplesLabel "Kwan Foxp1 merge" "Kwan Foxp1 single" "Reub. Foxp1" "Reub. Bcl11a" \
        --legendLocation 'upper-left' \
        --missingDataColor white \
        --colorMap Greys \
        --boxAroundHeatmaps yes
}

make_heatmap() {
    write_matrix
    plot_heatmap_filetype png
    # plot_heatmap_filetype pdf
    echo ""
}

make_heatmap