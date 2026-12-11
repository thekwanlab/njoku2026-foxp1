#!/usr/bin/env python3

# ChromHMM Analysis Run chart for forebrain with different timepoints
# Created by Xinran Tian

import pandas as pd
import matplotlib.pyplot as plt
from matplotlib.ticker import LogLocator, ScalarFormatter
import seaborn as sns
import os

# --- Setup ---
LABEL_COLOR_MAP = {
    'Quies':  '#DED9DD',
    'QuiesG': '#847E82',
    'EnhLo1': '#fcfa85',
    'EnhLo2': '#edec5a',
    'EnhPois1': '#BDB170',
    'EnhPois2': '#8f8654',
    'Enh': '#FAE200',
    'TssA': '#F60403',
    'TssAFlnk1': '#ff4501',
    'TssAFlnk2': '#ba3606',
    'TssBiv': '#e05955',
    'Tx1': '#077C0A',
    'Tx2': '#09b50d',
    'HetCons': '#4F007F',
    'HetFac': "#7205B6"
}

time_order = ['e11', 'e12', 'e13', 'e14', 'e15', 'e16', 'p0']
output_dir = './results'

# --- Load and preprocess ---
df = pd.read_csv('./results/combined_annotation_summary.csv')
df_forebrain = df.loc[df['organ'] == 'FOREBRAIN'].copy()
df_forebrain['time'] = pd.Categorical(df_forebrain['time'], categories=time_order, ordered=True)

# --- Function to plot ---
def plot_run_chart(df_subset, suffix='all', log_scale=False):
    pivot_df = df_subset.pivot_table(index='time', columns='annotation', values='% within regions')
    pivot_df = pivot_df.clip(lower=1e-2)  # Avoid zeros or negative values

    plt.figure(figsize=(12, 6))
    sns.set_theme(style="whitegrid")

    for annotation in pivot_df.columns:
        color = LABEL_COLOR_MAP.get(annotation, 'gray')
        plt.plot(pivot_df.index, pivot_df[annotation], marker='o', label=annotation, color=color)

    plt.xlabel("Timepoint")
    plt.ylabel("% of regions")
    plt.title("Forebrain Annotation Analysis" + (" (No Quies/QuiesG)" if suffix in ['no_quies', 'log_no_quies'] else ""))
    plt.yscale('log') if log_scale else None
    ax=plt.gca()
    # Only show major ticks at 1 and 10
    ax.set_yticks([1, 10])
    ax.set_yticklabels(['1', '10'])
    ax.yaxis.set_minor_locator(LogLocator(base=10.0, subs='auto', numticks=10))
    ax.tick_params(axis='y', which='both', direction='out', left=True, right=False)
    plt.legend(bbox_to_anchor=(1.05, 1), loc='upper left', ncol=1, fontsize='small')
    plt.tight_layout()

    # Save both PNG and PDF
    png_path = os.path.join(output_dir, f'forebrain_annotation_run_chart_{suffix}.png')
    pdf_path = os.path.splitext(png_path)[0] + '.pdf'
    plt.savefig(png_path, dpi=300)
    plt.savefig(pdf_path, format='pdf', bbox_inches='tight')
    plt.close()

# --- Plot both versions ---
# 1. All annotations
plot_run_chart(df_forebrain, suffix='all')

# # 2. Excluding Quies & QuiesG
df_no_quies = df_forebrain[~df_forebrain['annotation'].isin(['Quies', 'QuiesG'])]
plot_run_chart(df_no_quies, suffix='no_quies')
plot_run_chart(df_no_quies, suffix='log_no_quies', log_scale=True)