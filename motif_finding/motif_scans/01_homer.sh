#!/bin/bash

# Directory containing the .motif files
DIRECTORY="motifs"

# Iterate over each file with .motif extension in the specified directory
for file in "$DIRECTORY"/*.motif; do
    echo $file
    base_name=$(basename "$file" .motif)
    scanMotifGenomeWide.pl $file mm10 -bed > "$base_name.mm10.sites.bed"
done
