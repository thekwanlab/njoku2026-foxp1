awk 'BEGIN{OFS="\t"} {print $4, $1, $2, $3, $6}' \
    /nfs/turbo/umms-kykwan/projects/foxp1_seq/single_cell_multiome/analysis/initial/atac_diffbind_files_separated_by_annotation/enh_down_dar_sites.bed \
    > enh_down_dar_sites.peak
awk 'BEGIN{OFS="\t"} {print $4, $1, $2, $3, $6}' \
    /nfs/turbo/umms-kykwan/projects/foxp1_seq/single_cell_multiome/analysis/initial/atac_diffbind_files_separated_by_annotation/tss_down_dar_sites.bed \
    > tss_down_dar_sites.peak

smalljob findMotifsGenome.pl \
    ./enh_down_dar_sites.peak \
    mm10 \
    /nfs/turbo/umms-kykwan/projects/foxp1_seq/motif_finding/foxp1_down_dars/enh \
    -size 200 -S 15 \
    -bg /nfs/turbo/umms-kykwan/projects/foxp1_seq/single_cell_multiome/analysis/initial/cluster_bigwigs/macs2/atac_fragments_cluster_0123_L2-4-IT_lump_merged.filtered.narrowPeak

smalljob findMotifsGenome.pl \
    ./tss_down_dar_sites.peak \
    mm10 \
    /nfs/turbo/umms-kykwan/projects/foxp1_seq/motif_finding/foxp1_down_dars/tss \
    -size 200 -S 15 \
    -bg /nfs/turbo/umms-kykwan/projects/foxp1_seq/single_cell_multiome/analysis/initial/cluster_bigwigs/macs2/atac_fragments_cluster_0123_L2-4-IT_lump_merged.filtered.narrowPeak