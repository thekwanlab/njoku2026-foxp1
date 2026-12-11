In `foxp1_seq/bulk_rna_seq_p7` we identified genes up or down regulated in Foxp1 knockouts. We can find the TSSs of those genes. Here we search for differential motifs between Up gene TSSs and Down gene TSSs

Some motifs are found by comparing the TSS regions of the upregulated genes against the TSS regions of the downregulated genes. These are labeled such as `down_tss_motifs`

There are 4 ways to find motifs for TSS related regions

1. Provide BED regions of TSS sites
    1. Cmpare TSS regions of the down regulated genes against the TSS regions of the up regulated genes - ie `down_tss_motifs`
    1. Compare TSS regions of the down regulated genes against the entire genome (wgbg - whole genome background) - ie `down_tss_motifs_wgbg`
1. Provide Gene names and let Homer find its own TSS and promoter regions
    1. Compare down regulated genes against up regulated genes - ie `down_tss_motifs_by_genename`
    1. Compare down regulated genes against all genes (agbg - all genes background) - ie `down_tss_motifs_by_genename_agbg`

