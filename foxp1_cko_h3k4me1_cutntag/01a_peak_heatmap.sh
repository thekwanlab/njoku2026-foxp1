#!/usr/bin/env bash

echo "Working in ${PWD}"
sleep 2

module load python3.9-anaconda
deeptools --version


if [ ! -f diffbind_files/peak_heatmap.mat.gz ]
then
    echo 'Heatmap matrix does not exist'
    echo 'Running deeptools computeMatrix'
    echo 'This may take a while. Consider using multiple processors'

    computeMatrix reference-point \
        --referencePoint center \
        -R diffbind_files/upDB_sites.bed diffbind_files/downDB_sites.bed \
        -S scaled_bdg_bigwig/ctrl_merged.bw scaled_bdg_bigwig/cko_merged.bw \
        -o diffbind_files/peak_heatmap.mat.gz \
        -b 3000 -a 3000 \
        --sortRegions keep \
        --numberOfProcessors 4
fi

read num_upDB_sites fname <<< $(wc -l diffbind_files/upDB_sites.bed)
read num_downDB_sites fname <<< $(wc -l diffbind_files/downDB_sites.bed)

plot_heatmap_filetype() {
    filetype=$1
    if [ -z $1 ]
    then
        filetype="png"
    fi

    echo "Running deeptools plotHeatmap to diffbind_figures/peak_heatmap.${filetype}"
    plotHeatmap \
        --matrixFile diffbind_files/peak_heatmap.mat.gz \
        -o diffbind_figures/peak_heatmap.$filetype \
        --sortRegions no \
        --missingDataColor white \
        --colorMap Purples \
        --boxAroundHeatmaps yes \
        --whatToShow 'plot and heatmap' \
        --xAxisLabel '' \
        --regionsLabel "Positive DB Regions (${num_upDB_sites})" "Negative DB Regions (${num_downDB_sites})" \
        --samplesLabel 'Control' 'KO' \
        --legendLocation 'upper-left'
}

plot_heatmap_filetype png
plot_heatmap_filetype pdf