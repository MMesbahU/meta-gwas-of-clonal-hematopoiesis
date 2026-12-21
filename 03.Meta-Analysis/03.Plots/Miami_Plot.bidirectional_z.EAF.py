#!/usr/bin/env python
## Bidirectional (Miami-style) Manhattan plot
## Direction is encoded by the sign of Z (plotted above/below the x-axis)
## instead of by marker shape.
## EAF
import sys
import pandas as pd
import matplotlib.pyplot as plt
import numpy as np
from scipy import stats

# Read input and output paths from arguments
input_file = sys.argv[1]
output_plot = sys.argv[2]
title_var = sys.argv[3]
EAF_threshold = float(sys.argv[4])

# Load GWAS summary data
df = pd.read_csv(input_file, sep='\t', compression='gzip', usecols=['SNPID', 'EAF', 'Z', 'P', 'N'])

# Split the SNPID column into CHR and BP
df[['CHR', 'BP', 'REF', 'ALT']] = df['SNPID'].str.split(':', expand=True)
df['CHR'] = df['CHR'].str.replace('chr', '').astype(int)
df['BP'] = df['BP'].astype(int)

# Set the threshold for significance
threshold = 5e-8

# Keep EAF within EAF_threshold
eaf_low_bound = EAF_threshold
eaf_high_bound = float(1 - EAF_threshold)
df = df[(df['EAF'] >= eaf_low_bound) & (df['EAF'] <= eaf_high_bound)]

# Sort data by chromosome and position
df = df.sort_values(by=['CHR', 'BP']).reset_index(drop=True)
df['ind'] = range(len(df))  # For plotting

# Signed -log10(P): sign of Z sets the direction (up = +Z, down = -Z)
df['negLog10P'] = -np.log10(df['P'])
df['signed_y'] = df['negLog10P'] * np.sign(df['Z'])

# Set color scheme for chromosomes - alternating black / gray
chromosome_colors = {i: 'black' if i % 2 == 0 else 'gray' for i in sorted(df['CHR'].unique())}

# Define chromosome ticks for x-axis
ticks = [df[df['CHR'] == chrom]['ind'].mean() for chrom in sorted(df['CHR'].unique())]
labels = list(range(1, 23))

# Calculate statistics for filtering
mean_n = df['N'].mean()
std_n = df['N'].std()
median_n = df['N'].median()
mad_n = stats.median_abs_deviation(df['N'])
min_n = df['N'].min()
max_n = df['N'].max()
q1, q3 = df['N'].quantile([0.25, 0.75])
iqr_n = q3 - q1

# Print N summary statistics
print(f"Mean of N: {mean_n}")
print(f"Median of N: {median_n}")
print(f"Min of N: {min_n}")
print(f"Max of N: {max_n}")
print(f"Standard Deviation of N: {std_n}")
print(f"Median Absolute Deviation of N: {mad_n}")
print(f"IQR of N: {iqr_n}")

# Function to create a bidirectional (Miami-style) Manhattan plot and save it
def plot_manhattan(df, output_path, title):
    fig, ax = plt.subplots(figsize=(12, 8.5))

    # Plot each chromosome with specific color
    for chrom in sorted(df['CHR'].unique()):
        df_chrom = df[df['CHR'] == chrom]
        chrom_color = chromosome_colors[chrom]

        # Plot non-significant points - direction comes from signed_y, not shape
        below_thresh = df_chrom[df_chrom['P'] >= threshold]
        ax.scatter(below_thresh['ind'], below_thresh['signed_y'], c=chrom_color, marker='.', alpha=0.3)

        # Plot significant points, split by EAF
        above_thresh_dark = df_chrom[(df_chrom['P'] < threshold) & (df_chrom['EAF'] >= 0.01) & (df_chrom['EAF'] <= 0.99)]
        above_thresh_light = df_chrom[(df_chrom['P'] < threshold) & ((df_chrom['EAF'] < 0.01) | (df_chrom['EAF'] > 0.99))]

        # 'tab:blue' for EAF between 0.01 and 0.99, 'tab:cyan' for EAF outside this range
        ax.scatter(above_thresh_dark['ind'], above_thresh_dark['signed_y'], c='tab:blue', marker='o', s=20, alpha=0.9)
        ax.scatter(above_thresh_light['ind'], above_thresh_light['signed_y'], c='tab:cyan', marker='o', s=20, alpha=0.5)

    # Threshold lines (mirrored) and zero line
    ax.axhline(y=-np.log10(threshold), color='gray', linestyle='--', label=r'$P = 5 \times 10^{-8}$')
    ax.axhline(y=np.log10(threshold), color='gray', linestyle='--')
    ax.axhline(y=0, color='black', linestyle='-', linewidth=0.8)

    ax.set_ylabel(r'Signed $-\log_{10}(P)$  (+Z above / -Z below)')
    ax.set_xticks(ticks)
    ax.set_xticklabels(labels, fontsize=6, fontweight='bold')
    ax.set_title(title)

    # Legend for significant SNPs (EAF categories only - direction is now positional)
    ax.scatter([], [], c='tab:blue', marker='s', alpha=0.9, label='EAF>=1%')
    ax.scatter([], [], c='tab:cyan', marker='s', alpha=0.5, label='0.1%<EAF<1%')

    ax.legend(loc='upper right')

    ###################
    plt.subplots_adjust(left=0.1, right=0.9, top=0.9, bottom=0.1)

    plt.savefig(output_path, dpi=300)

    plt.close(fig)

###################################################
# Generate and save plot
plot_manhattan(df, output_plot, title_var)
