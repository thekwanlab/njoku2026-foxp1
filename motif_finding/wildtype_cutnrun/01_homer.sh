smalljob findMotifsGenome.pl \
    ../../wildtype_cutnrun/macs2/9471-ML-1_ACAGTGATCT-ACCGAGATCT_S1_peaks.filtered.narrowPeak \
    mm10 \
    S1/ \
    -size 200 -S 15

smalljob findMotifsGenome.pl \
    ../../wildtype_cutnrun/macs2/9471-ML-1_GCCAATATCT-ACCGAGATCT_S2_peaks.filtered.narrowPeak \
    mm10 \
    S2/ \
    -size 200 -S 15

smalljob findMotifsGenome.pl \
    ../../wildtype_cutnrun/macs2/9471-ML-1_CAGATCATCT-ACCGAGATCT_S3_peaks.filtered.narrowPeak \
    mm10 \
    S3/ \
    -size 200 -S 15

smalljob findMotifsGenome.pl \
    ../../wildtype_cutnrun/macs2/9471-ML-1_GCCAATATCT-ACCGAGATCT_S2_peaks.filtered.narrowPeak \
    mm10 \
    S4/ \
    -size 200 -S 15

smalljob findMotifsGenome.pl \
    ../../wildtype_cutnrun/macs2/merged.filtered.narrowPeak \
    mm10 \
    merged/ \
    -size 200 -S 15