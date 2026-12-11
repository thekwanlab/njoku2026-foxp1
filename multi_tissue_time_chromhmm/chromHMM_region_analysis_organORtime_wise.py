#!/usr/bin/env python3

# ChromHMM Analysis Wrapper Function
# Analyzes chromatin state distributions in genomic regions vs whole genome
# Created by Xinran Tian

# To run this script, use command:
# python chromHMM_region_analysis.py \
#   --regions <regions> \
#   --output_dir  <output_dir> \
#   --chromhmm <annotation>

# Imports
import sys
import os
import argparse
import numpy as np
import pandas as pd
import matplotlib.pyplot as plt
import PIL
import pyBigWig
from collections import Counter

# Configuration: Change as needed
ANNOTATION_1 = "/nfs/turbo/umms-kykwan/projects/reference/chromhmm/chromhmm_15state_forebrain_annotation"
ANNOTATION_2 = "/nfs/turbo/umms-kykwan/projects/reference/chromhmm/chromhmm_15state_organs_annotation"

LABEL_COLOR_MAP = {
    'Quies':  '#DED9DD',
    'QuiesG': '#847E82',
    'EnhLo1': '#fcfa85',
    'EnhLo2': '#fcfa85',
    'EnhPois1': '#BDB170',
    'EnhPois2': '#BDB170',
    'Enh': '#FAE200',
    'TssA': '#F60403',
    'TssAFlnk1': '#ff4501',
    'TssAFlnk2': '#ff4501',
    'TssBiv': '#c54f4c',
    'Tx1': '#077C0A',
    'Tx2': '#077C0A',
    'HetCons': '#4F007F',
    'HetFac': "#7205B6"
}

# Define Annotation Class
class Annotation:
    def __repr__(self):
        return f"<Annotation {self.label} : {self.start}-{self.end}>"
    def __str__(self):
        return "Annotation"

    # Initiate a dictionary with a single key-value pair {'NA': 0}
    # Stores the labels in this dictionay as a class variable
    label_lookup = dict(NA=0)

    def __init__(self, start=0, end=0, label='NA'):
        self.start = start
        self.end = end
        self.label = label
        self.label_enum = self.lookup_or_add_label()
        
    def lookup_or_add_label(self):
        if self.label in self.label_lookup:
            return self.label_lookup[self.label]
        else:
            new_enum = max(self.label_lookup.values()) + 1
            self.label_lookup[self.label] = new_enum
            return new_enum

# fetch the arguments
def get_arguments():
    parser = argparse.ArgumentParser(description="Analyze ChromHMM annotations in genomic regions")
    parser.add_argument('--regions', required=True, help='Path to BED-like file with genomic regions')
    parser.add_argument('--output_dir', required=True, help='Directory to save pie charts and summary CSV')
    args = parser.parse_args()
    return args

# =================== Core Analysis Function ===================

# validate if the argument exists
def validate_inputs(regions, output_dir, annotation):
    if not os.path.exists(regions):
        print(f"Error: Regions file '{regions}' not found")
        sys.exit(1)
    
    if not os.path.exists(annotation):
        print(f"Error: ChromHMM file '{annotation}' not found")
        sys.exit(1)
    
    # Create output directory if it doesn't exist
    os.makedirs(output_dir, exist_ok=True)
    print(f"Regions file: {regions}")
    print(f"ChromHMM file: {annotation}")
    print(f"Output directory: {output_dir}")

# Wrapper function of chromHMM region analysis
def analyze_chromhmm_regions(regions, output_dir, annotation):
    # Check if regions have 'chr', 'start', and 'end' columns
    REQUIRED_COLUMNS = ['chr', 'start', 'end']
    
    # Loading the regions
    if isinstance(regions, pd.DataFrame):
        regions_df = regions.copy()
        missing_columns = [col for col in REQUIRED_COLUMNS if col not in regions_df.columns]
        if missing_columns:
            raise ValueError(f"DataFrame is missing required columns: {', '.join(missing_columns)}")
        else:
            regions_df = regions_df[REQUIRED_COLUMNS]
    else:
        regions_df = pd.read_table(regions, header=None, names=REQUIRED_COLUMNS)
    
    # Loading the chromHMM annotation file
    bb = pyBigWig.open(annotation)
    print(f"Analyzing: {annotation}")
    
    # Collect the annotations label numbers across peak regions (each row) into matrix mat
    print("Processing regions....")
    region_labels = []  # Stores label enums for each region
    for _, row in regions_df.iterrows():
        region_chr = row['chr']
        region_start = row['start']
        region_end = row['end']
        try:
            entries = bb.entries(region_chr, region_start, region_end)
            if entries is None:
                region_labels.append(Annotation(region_start, region_end, 'NA').label)
                continue
        except Exception:
            region_labels.append(Annotation(region_start, region_end, 'NA').label)
            continue
        max_overlap = 0
        dominant_annotation = Annotation(region_start, region_end, 'NA')
        for start, end, label_str in entries:
            label = label_str.split('\t')[0]
            overlap = max(0, min(end, region_end) - max(start, region_start))
            if overlap > max_overlap:
                max_overlap = overlap
                dominant_annotation = Annotation(start, end, label)

        region_labels.append(dominant_annotation.label)
    
    # Prepare local pie chart data: count the number of occurrences within merged peaks
    label_counts = Counter(region_labels)
    annotation_counts = pd.DataFrame.from_dict(label_counts, orient='index', columns=['count']).reset_index()
    annotation_counts.columns = ['annotation', 'count']
    print("Calculating local annotations...")
    annotation_counts = annotation_counts.set_index('annotation', drop=False)
    annotation_counts = annotation_counts.drop('NA')

    annotation_counts['% within regions'] = annotation_counts['count'] / annotation_counts['count'].sum() * 100
    
    return annotation_counts[['annotation', '% within regions']]

# ============================ Folder Processor =================================

def generate_local_pie_for_folder(regions_file, annotation_dir, output_dir, tag):
    REQUIRED_COLUMNS = ['chr', 'start', 'end']
    regions_df = pd.read_table(regions_file, header=None, names=REQUIRED_COLUMNS)
    summary_list = []
    pie_data = []

    files = sorted([f for f in os.listdir(annotation_dir) if f.endswith('.bb') or f.endswith('.bigBed')])
    
    for f in files:
        annotation_path = os.path.join(annotation_dir, f)
        base_name = os.path.splitext(f)[0]
        print(f"\n>> Running analysis for {tag}: {base_name}")

        summary_df = analyze_chromhmm_regions(regions_df, output_dir, annotation_path)

        # Parse organ and time from file name
        split_parts = f.split('.')
        organ = split_parts[0] if len(split_parts) > 0 else 'Unknown'
        time = split_parts[1] if len(split_parts) > 1 else 'Unknown'

        # Add metadata
        summary_df['organ'] = organ
        summary_df['time'] = time
        summary_df['source_file'] = f

        summary_list.append(summary_df)
        pie_data.append((summary_df['% within regions'], summary_df['annotation'], f"{tag}: {base_name}"))

    return pie_data, summary_list


# =========================== Final Figure + CSV ============================

def build_combined_figure_and_csv(regions, output_dir):
    time_pies, time_summaries = generate_local_pie_for_folder(regions, ANNOTATION_1, output_dir, tag="Time")
    organ_pies, organ_summaries = generate_local_pie_for_folder(regions, ANNOTATION_2, output_dir, tag="Organ")

    total_pies = max(len(time_pies), len(organ_pies))
    fig, axes = plt.subplots(2, total_pies, figsize=(total_pies * 4, 8))

    if total_pies == 1:
        axes = np.array([[axes[0]], [axes[1]]])

    # Row 1: Time
    for i, (counts, labels, title) in enumerate(time_pies):
        colors = [LABEL_COLOR_MAP.get(label, 'lightgray') for label in labels]
        axes[0][i].pie(counts, labels=labels, autopct='%1.1f%%', colors=colors)
        axes[0][i].set_title(title, fontsize=9)

    # Row 2: Organ
    for i, (counts, labels, title) in enumerate(organ_pies):
        colors = [LABEL_COLOR_MAP.get(label, 'lightgray') for label in labels]
        axes[1][i].pie(counts, labels=labels, autopct='%1.1f%%', colors=colors)
        axes[1][i].set_title(title, fontsize=9)
        
    # Hide any unused subplots
    for row_axes in axes:
        for ax in row_axes:
            if not ax.has_data():
                ax.axis('off')

    fig.suptitle("ChromHMM Local Annotation Distribution\nRow 1: Time | Row 2: Organ", fontsize=14)
    fig.tight_layout(rect=[0, 0.05, 1, 0.95])

    pie_path = os.path.join(output_dir, 'combined_annotation_pies')
    fig.savefig(pie_path + '.png', format='png')
    fig.savefig(pie_path + '.pdf', format='pdf')
    print(f"\n[✓] Combined pie chart saved: {out_fig}")

    all_summaries = time_summaries + organ_summaries
    final_summary_df = pd.concat(all_summaries, axis=0)
    csv_path = os.path.join(output_dir, 'combined_annotation_summary.csv')
    final_summary_df.to_csv(csv_path, index=False, header=True)
    print(f"[✓] Combined summary CSV saved: {csv_path}")
      

if __name__ == '__main__':
    args = get_arguments()
    for annotation in [ANNOTATION_1, ANNOTATION_2]:
        validate_inputs(args.regions, args.output_dir, annotation)
    build_combined_figure_and_csv(args.regions, args.output_dir)