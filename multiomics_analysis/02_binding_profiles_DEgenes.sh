#!/usr/bin/env bash
#
#SBATCH -J foxp1_coverage_by_GEX_logFC
#SBATCH --mail-type=BEGIN,END,FAIL
#SBATCH --output=logs/%x-%j.slurm.log
#SBATCH --nodes=1
#SBATCH --cpus-per-task=8
#SBATCH --mem=56G
#SBATCH --time=1:00:00
#SBATCH --account=kykwan0
#SBATCH --partition=standard
#SBATCH --qos=normal

echo "Working in ${PWD}"
# sleep 2

module load python3.9-anaconda
deeptools --version

write_matrix() {
    mark_name=$1
    bw_file=$2

    if [ ! -f matrices/de_genes/${mark_name}.mat.gz ]
    # if [ 1 ]
    then
        echo "Heatmap matrix for ${mark_name} does not exist"
        echo 'Running deeptools computeMatrix'
        echo 'This may take a while. Consider using multiple processors'

        computeMatrix reference-point \
            --referencePoint TSS \
            -R files/down_gene_tss.bed \
                files/up_gene_tss.bed \
                files/nochange_low_gene_tss.bed \
                files/nochange_high_gene_tss.bed \
            -S ${bw_file} \
            -o matrices/de_genes/${mark_name}.mat.gz \
            -b 3000 -a 3000 \
            --binSize 20 \
            --sortRegions keep \
            --numberOfProcessors max
    fi

    read num_downDE_genes fname <<< $(wc -l files/down_gene_tss.bed)
    read num_upDE_genes fname <<< $(wc -l files/up_gene_tss.bed)
    read num_nochangeLOW_genes fname <<< $(wc -l files/nochange_low_gene_tss.bed)
    read num_nochangeHIGH_genes fname <<< $(wc -l files/nochange_high_gene_tss.bed)
}

plot_heatmap_filetype() {
    mark_name=$1
    filetype=$2

    echo "Running deeptools plotHeatmap to figures/de_genes/${mark_name}.${filetype}"
    plotHeatmap \
        --matrixFile matrices/de_genes/${mark_name}.mat.gz \
        -o figures/de_genes/${mark_name}.${filetype} \
        --whatToShow 'plot and heatmap' \
        --perGroup \
        --sortRegions descend \
        --regionsLabel "Down Regulated" "Up Regulated" "No Change (low expr)" "No Change (high expr)" \
        --samplesLabel ${mark_name} \
        --legendLocation 'upper-left' \
        --missingDataColor white \
        --colorMap Reds \
        --boxAroundHeatmaps yes
}

make_heatmap() {
    mark_name=$1
    bw_file=$2

    write_matrix $mark_name $bw_file
    plot_heatmap_filetype $mark_name png
    plot_heatmap_filetype $mark_name pdf
    echo ""
}

make_heatmap Foxp1 /nfs/turbo/umms-kykwan/projects/foxp1_seq/wildtype_cutnrun/scaled_bdg_bigwig/merged.bw
make_heatmap H3K4me1 /nfs/turbo/umms-kykwan/projects/mll/h3k4_me1_cutntag/scaled_bdg_bigwig/ctrl_merged.bw
make_heatmap H3K4me3 /nfs/turbo/umms-kykwan/projects/mll/h3k4_me3_cutntag/scaled_bdg_bigwig/ctrl_merged.bw
make_heatmap Arid1a /nfs/turbo/umms-kykwan/projects/bigwig_exploration_may_2023/atac/scaled_bdg_bigwig/Arid1a.bw
make_heatmap Sox5 /nfs/turbo/umms-kykwan/projects/bigwig_exploration_may_2023/atac/scaled_bdg_bigwig/Sox5.bw
make_heatmap H3.3 /nfs/turbo/umms-kykwan/projects/bigwig_exploration_may_2023/atac/scaled_bdg_bigwig/H33.bw
make_heatmap P2_H2B_GFP /nfs/turbo/umms-kykwan/projects/bigwig_exploration_may_2023/h2b_gfp/scaled_bdg_bigwig/abcam.bw
make_heatmap P0_ATACseq /nfs/turbo/umms-kykwan/projects/bigwig_exploration_may_2023/p0_atac/macs2_bigwig/cre-6_treat_pileup.bw
make_heatmap H3K27me3 /nfs/turbo/umms-kykwan/projects/bigwig_exploration_may_2023/h3akbk/macs2_bigwig/cre-_K27_#3F_treat_pileup.bw
make_heatmap CTCF /nfs/turbo/umms-kykwan/projects/foxp1_seq/multiomics_analysis/ENCODE_data/ctcf.bw
make_heatmap H3K27ac /nfs/turbo/umms-kykwan/projects/foxp1_seq/multiomics_analysis/ENCODE_data/h3k27ac.bw
make_heatmap H3K9me3 /nfs/turbo/umms-kykwan/projects/foxp1_seq/multiomics_analysis/ENCODE_data/h3k9me3.bw
make_heatmap H3K36me3 /nfs/turbo/umms-kykwan/projects/foxp1_seq/multiomics_analysis/ENCODE_data/h3k36me3.bw
make_heatmap H3K9ac /nfs/turbo/umms-kykwan/projects/foxp1_seq/multiomics_analysis/ENCODE_data/h3k9ac.bw
make_heatmap WGBS_forward /nfs/turbo/umms-kykwan/projects/foxp1_seq/multiomics_analysis/ENCODE_data/wbgs_plus_strand.bw
make_heatmap WGBS_reverse /nfs/turbo/umms-kykwan/projects/foxp1_seq/multiomics_analysis/ENCODE_data/wbgs_minus_strand.bw
make_heatmap Mll /nfs/turbo/umms-kykwan/projects/mll/mll_cutnrun/scaled_bdg_bigwig/ctrl_merged.bw
make_heatmap E18_Foxp1_not_our_chipseq /nfs/turbo/umms-kykwan/projects/foxp1_seq/GEO/GSM7921615_ChIP_mm_E18_FOXP1_1.bw

make_heatmap NeruoG2 /nfs/turbo/umms-kykwan/projects/foxp1_seq/multiomics_analysis/CHIP_ATLAS_data/DRX209271_NeuroG2.bw
make_heatmap MYC /nfs/turbo/umms-kykwan/projects/foxp1_seq/multiomics_analysis/CHIP_ATLAS_data/SRX318856_myc.bw
make_heatmap NeuroD2_1 /nfs/turbo/umms-kykwan/projects/foxp1_seq/multiomics_analysis/CHIP_ATLAS_data/SRX1979968_NeuroD2_1.bw
make_heatmap NeuroD2_2 /nfs/turbo/umms-kykwan/projects/foxp1_seq/multiomics_analysis/CHIP_ATLAS_data/SRX1979969_NeuroD2_2.bw
make_heatmap TBR1_2 /nfs/turbo/umms-kykwan/projects/foxp1_seq/multiomics_analysis/CHIP_ATLAS_data/SRX4632659_TBR1_2.bw
make_heatmap YY1 /nfs/turbo/umms-kykwan/projects/foxp1_seq/multiomics_analysis/CHIP_ATLAS_data/SRX5509062_YY1.bw
make_heatmap NeuroD1_1 /nfs/turbo/umms-kykwan/projects/foxp1_seq/multiomics_analysis/CHIP_ATLAS_data/SRX13166183_NeuroD1_1.bw
make_heatmap NeuroD1_2 /nfs/turbo/umms-kykwan/projects/foxp1_seq/multiomics_analysis/CHIP_ATLAS_data/SRX13166189_NeuroD1_2.bw
make_heatmap NR2F1 /nfs/turbo/umms-kykwan/projects/foxp1_seq/multiomics_analysis/CHIP_ATLAS_data/SRX13377215_NR2F1.bw
make_heatmap SATB1 /nfs/turbo/umms-kykwan/projects/foxp1_seq/multiomics_analysis/CHIP_ATLAS_data/SRX13440915_SATB1.bw
make_heatmap SATB2 /nfs/turbo/umms-kykwan/projects/foxp1_seq/multiomics_analysis/CHIP_ATLAS_data/SRX14989148_SATB2.bw
make_heatmap TBR1_1 /nfs/turbo/umms-kykwan/projects/foxp1_seq/multiomics_analysis/CHIP_ATLAS_data/SRX22670282_TBR1_1.bw
make_heatmap TCF4_1 /nfs/turbo/umms-kykwan/projects/foxp1_seq/multiomics_analysis/CHIP_ATLAS_data/SRX22670285_TCF4_1.bw
make_heatmap TCF4_2 /nfs/turbo/umms-kykwan/projects/foxp1_seq/multiomics_analysis/CHIP_ATLAS_data/SRX22670286_TCF4_2.bw
