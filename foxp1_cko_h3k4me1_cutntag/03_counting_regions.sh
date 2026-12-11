#!/usr/bin/env bash
set -euo pipefail

module load Bioinformatics bedtools2/2.30.0-svcfwbm &> /dev/null
UUID=$(uuidgen)
LOG="logs/counting_regions.log"
CHROM_SIZES="/nfs/turbo/umms-kykwan/projects/reference/gtf/GRCm38.ERCC.chrom.sizes"

transcription_factor_name="Foxp1"
transcription_factor_peaks="/nfs/turbo/umms-kykwan/projects/foxp1_seq/wildtype_cutnrun/macs2/merged.filtered.narrowPeak"
methylation_name="H3K4me1"
methylation_peaks="/nfs/turbo/umms-kykwan/projects/foxp1_seq/foxp1_cko_h3k4me1_cutntag/macs2/ctrl_merged.filtered.broadPeak"
methylation_peaks_downregulated="diffbind_files/downDB_sites.bed"
methylation_peaks_upregulated="diffbind_files/upDB_sites.bed"

# Fresh log file
echo > $LOG

echo ${transcription_factor_name} binding regions >> $LOG
echo -e "$(cat $transcription_factor_peaks | wc -l)\t ${transcription_factor_name} binding regions"

echo ${transcription_factor_name} binding regions intersecting ${methylation_name} regions >> $LOG
tmp_output="/tmp/${UUID}_${transcription_factor_name}_union_${methylation_name}.bed"
bedtools sort -g $CHROM_SIZES -i $methylation_peaks | \
    bedtools intersect -wa -u -g $CHROM_SIZES \
    -a $transcription_factor_peaks \
    -b stdin \
    1> $tmp_output 2>> $LOG
echo -e "$(cat $tmp_output | wc -l)\t ${transcription_factor_name} binding regions intersecting ${methylation_name} regions"

echo ${transcription_factor_name} binding regions intersecting negative differential ${methylation_name} regions >> $LOG
tmp_output="/tmp/${UUID}_${transcription_factor_name}_union_down_${methylation_name}.bed"
bedtools sort -g $CHROM_SIZES -i $methylation_peaks_downregulated | \
    bedtools intersect -wa -u -g $CHROM_SIZES \
    -a $transcription_factor_peaks \
    -b stdin \
    1> $tmp_output 2>> $LOG
echo -e "$(cat $tmp_output | wc -l)\t ${transcription_factor_name} binding regions intersecting negative differential ${methylation_name} regions"

echo ${transcription_factor_name} binding regions intersecting positive differential ${methylation_name} regions >> $LOG
tmp_output="/tmp/${UUID}_${transcription_factor_name}_union_up_${methylation_name}.bed"
bedtools sort -g $CHROM_SIZES -i $methylation_peaks_upregulated | \
    bedtools intersect -wa -u -g $CHROM_SIZES \
    -a $transcription_factor_peaks \
    -b stdin \
    1> $tmp_output 2>> $LOG
echo -e "$(cat $tmp_output | wc -l)\t ${transcription_factor_name} binding regions intersecting positive differential ${methylation_name} regions"

echo ${methylation_name} regions >> $LOG
echo -e "$(cat $methylation_peaks | wc -l)\t ${methylation_name} regions"

echo negative differential ${methylation_name} regions >> $LOG
echo -e "$(cat $methylation_peaks_downregulated | wc -l)\t negative differential ${methylation_name} regions"

echo positive differential ${methylation_name} regions >> $LOG
echo -e "$(cat $methylation_peaks_upregulated | wc -l)\t positive differential ${methylation_name} regions"

echo ${methylation_name} regions intersecting ${transcription_factor_name} binding regions >> $LOG
tmp_output="/tmp/${UUID}_${methylation_name}_union_${transcription_factor_name}.bed"
bedtools sort -g $CHROM_SIZES -i $methylation_peaks | \
    bedtools intersect -wa -u -g $CHROM_SIZES \
    -a stdin \
    -b $transcription_factor_peaks \
    1> $tmp_output 2>> $LOG
echo -e "$(cat $tmp_output | wc -l)\t ${methylation_name} regions intersecting ${transcription_factor_name} binding regions"

echo negative differential ${methylation_name} regions intersecting ${transcription_factor_name} binding regions >> $LOG
tmp_output="/tmp/${UUID}_down_${methylation_name}_union_${transcription_factor_name}.bed"
bedtools sort -g $CHROM_SIZES -i $methylation_peaks_downregulated | \
    bedtools intersect -wa -u -g $CHROM_SIZES \
    -a stdin \
    -b $transcription_factor_peaks \
    1> $tmp_output 2>> $LOG
echo -e "$(cat $tmp_output | wc -l)\t negative differential ${methylation_name} regions intersecting ${transcription_factor_name} binding regions"

echo positive differential ${methylation_name} regions intersecting ${transcription_factor_name} binding regions >> $LOG
tmp_output="/tmp/${UUID}_up_${methylation_name}_union_${transcription_factor_name}.bed"
bedtools sort -g $CHROM_SIZES -i $methylation_peaks_upregulated | \
    bedtools intersect -wa -u -g $CHROM_SIZES \
    -a stdin \
    -b $transcription_factor_peaks \
    1> $tmp_output 2>> $LOG
echo -e "$(cat $tmp_output | wc -l)\t positive differential ${methylation_name} regions intersecting ${transcription_factor_name} binding regions"