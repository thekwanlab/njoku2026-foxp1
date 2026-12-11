#!/usr/bin/env bash

module load Bioinformatics bedtools2/2.31.1-zl7ag52

tss=../foxp1_cko_h3k4me1_cutntag/diffbind_files/TSS.bed
cons=./diffbind_files/consensus_sites.bed

# Count TSSs that overlap at least one consensus region (each TSS counted once)
n_hit=$(grep -v -E '^(#|track|browser)' "$tss" | cut -f1-3 | sort -u | bedtools intersect -u -a stdin -b "$cons" | wc -l)
n_all=$(grep -v -E '^(#|track|browser)' "$tss" | cut -f1-3 | sort -u | wc -l)

awk -v h="$n_hit" -v a="$n_all" 'BEGIN{printf "%d of %d TSSs overlapped (%.2f%%)\n", h, a, 100*h/a}'
