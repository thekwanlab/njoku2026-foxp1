#!/bin/bash

# Directory containing the .motif files
REGIONS_DIRECTORY="binding_regions_by_annotation"
RESULTS_DIRECTORY="motif_results"

mkdir -p $RESULTS_DIRECTORY

# Iterate over each file with .motif extension in the specified directory
for file in "$REGIONS_DIRECTORY"/*.bed; do
    echo $file
    base_name=$(basename "$file" .bed)
    smalljob findMotifsGenome.pl $file mm10 "${RESULTS_DIRECTORY}/${base_name}/" -size 200
done
