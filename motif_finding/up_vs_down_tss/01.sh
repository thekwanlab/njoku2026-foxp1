# module load Bioinformatics homer/4.11.1-3coenyl

##############################################
# find motifs from BED regions
##############################################

# down tss motifs, compared to up tss
smalljob findMotifsGenome.pl \
    /nfs/turbo/umms-kykwan/projects/foxp1_seq/multiomics_analysis/files/down_gene_tss.bed \
    mm10 \
    /nfs/turbo/umms-kykwan/projects/foxp1_seq/motif_finding/up_vs_down_tss/down_tss_motifs/ \
    -size 200 -S 15 \
    -bg /nfs/turbo/umms-kykwan/projects/foxp1_seq/multiomics_analysis/files/up_gene_tss.bed

# down tss motifs, compared to whole genome background
smalljob findMotifsGenome.pl \
    /nfs/turbo/umms-kykwan/projects/foxp1_seq/multiomics_analysis/files/down_gene_tss.bed \
    mm10 \
    /nfs/turbo/umms-kykwan/projects/foxp1_seq/motif_finding/up_vs_down_tss/down_tss_motifs_wgbg/ \
    -size 200 -S 15

# up tss motifs, compared to down tss
smalljob findMotifsGenome.pl \
    /nfs/turbo/umms-kykwan/projects/foxp1_seq/multiomics_analysis/files/up_gene_tss.bed \
    mm10 \
    /nfs/turbo/umms-kykwan/projects/foxp1_seq/motif_finding/up_vs_down_tss/up_tss_motifs/ \
    -size 200 -S 15 \
    -bg /nfs/turbo/umms-kykwan/projects/foxp1_seq/multiomics_analysis/files/down_gene_tss.bed

# up tss motifs, compared to whole genome background
smalljob findMotifsGenome.pl \
    /nfs/turbo/umms-kykwan/projects/foxp1_seq/multiomics_analysis/files/up_gene_tss.bed \
    mm10 \
    /nfs/turbo/umms-kykwan/projects/foxp1_seq/motif_finding/up_vs_down_tss/up_tss_motifs_wgbg/ \
    -size 200 -S 15

##############################################
# find motifs from gene names and their promoter regions
##############################################

# down gene promoter motifs, compared to up gene promoters, only based on gene names
smalljob findMotifs.pl \
    /nfs/turbo/umms-kykwan/projects/foxp1_seq/motif_finding/up_vs_down_tss/input_files/down_genes.txt \
    mouse \
    /nfs/turbo/umms-kykwan/projects/foxp1_seq/motif_finding/up_vs_down_tss/down_tss_motifs_by_genename/ \
    -S 15 \
    -bg /nfs/turbo/umms-kykwan/projects/foxp1_seq/motif_finding/up_vs_down_tss/input_files/up_genes.txt

# down gene promoter motifs, compared to all other genes background, only based on gene names
smalljob findMotifs.pl \
    /nfs/turbo/umms-kykwan/projects/foxp1_seq/motif_finding/up_vs_down_tss/input_files/down_genes.txt \
    mouse \
    /nfs/turbo/umms-kykwan/projects/foxp1_seq/motif_finding/up_vs_down_tss/down_tss_motifs_by_genename_agbg/ \
    -S 15 \
    -bg /nfs/turbo/umms-kykwan/projects/foxp1_seq/motif_finding/up_vs_down_tss/input_files/not_down_genes.txt

# up gene promoter motifs, compared to down gene promoters, only based on gene names
smalljob findMotifs.pl \
    /nfs/turbo/umms-kykwan/projects/foxp1_seq/motif_finding/up_vs_down_tss/input_files/up_genes.txt \
    mouse \
    /nfs/turbo/umms-kykwan/projects/foxp1_seq/motif_finding/up_vs_down_tss/up_tss_motifs_by_genename/ \
    -S 15 \
    -bg /nfs/turbo/umms-kykwan/projects/foxp1_seq/motif_finding/up_vs_down_tss/input_files/not_up_genes.txt

# up gene promoter motifs, compared to all other genes background, only based on gene names
smalljob findMotifs.pl \
    /nfs/turbo/umms-kykwan/projects/foxp1_seq/motif_finding/up_vs_down_tss/input_files/up_genes.txt \
    mouse \
    /nfs/turbo/umms-kykwan/projects/foxp1_seq/motif_finding/up_vs_down_tss/up_tss_motifs_by_genename_agbg/ \
    -S 15 \
    -bg /nfs/turbo/umms-kykwan/projects/foxp1_seq/motif_finding/up_vs_down_tss/input_files/not_up_genes.txt