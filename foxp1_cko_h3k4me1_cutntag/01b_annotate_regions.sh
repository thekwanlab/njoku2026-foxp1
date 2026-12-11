#!/usr/bin/env bash

module load Bioinformatics bedops/2.4.41
bedops --version

echo 'Generating TSS regions bed file'
# awk -vOFS='\t' '($8 == "gene") { print $1, $2, $2 + 1, substr($15, 2, length($15)-3), $5 }' \
#     /nfs/turbo/umms-kykwan/projects/reference/gtf/gencode_annotations.bed \
#     > diffbind_files/TSS.bed
awk -vOFS='\t' '($8 == "gene") { 
        if ($6 == "+") { print $1, $2, $2 + 1, substr($15, 2, length($15)-3), $5 } 
        else { print $1, $3 - 1, $3, substr($15, 2, length($15)-3), $5 }
    }' \
    /nfs/turbo/umms-kykwan/projects/reference/gtf/gencode_annotations.bed \
    > diffbind_files/TSS.bed

echo 'Sorting peak sites bed file'
sort-bed diffbind_files/allDB_sites.bed > diffbind_files/allDB_sites.sorted.bed

echo 'Finding closest features'
closest-features --closest --delim '\t' \
    diffbind_files/allDB_sites.sorted.bed diffbind_files/TSS.bed \
    | awk '{ print $4, $9 }' \
    > diffbind_files/DB_site_nearest_gene_lookup.tsv