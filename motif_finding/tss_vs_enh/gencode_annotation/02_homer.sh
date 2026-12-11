smalljob findMotifsGenome.pl \
    /nfs/turbo/umms-kykwan/projects/foxp1_seq/motif_finding/tss_vs_enh/input_files/primed_enhancer_binding_regions.peak \
    mm10 \
    /nfs/turbo/umms-kykwan/projects/foxp1_seq/motif_finding/tss_vs_enh/enhpr_motifs/ \
    -size 200 -S 15 \
    -bg /nfs/turbo/umms-kykwan/projects/foxp1_seq/motif_finding/tss_vs_enh/input_files/tss_binding_regions.peak

smalljob findMotifsGenome.pl \
    /nfs/turbo/umms-kykwan/projects/foxp1_seq/motif_finding/tss_vs_enh/input_files/tss_binding_regions.peak \
    mm10 \
    /nfs/turbo/umms-kykwan/projects/foxp1_seq/motif_finding/tss_vs_enh/tss_motifs/ \
    -size 200 -S 15 \
    -bg /nfs/turbo/umms-kykwan/projects/foxp1_seq/motif_finding/tss_vs_enh/input_files/primed_enhancer_binding_regions.peak