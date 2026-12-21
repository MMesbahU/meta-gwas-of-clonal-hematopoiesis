#!/usr/bin/env python

import sys
import pandas as pd
import matplotlib.pyplot as plt
import numpy as np
from scipy import stats
# import matplotlib.lines as mlines
# Read input and output paths from arguments
input_file = sys.argv[1]
output_plot = sys.argv[2]
# output_plot_mean_3sd = sys.argv[2]
# output_plot_median_3mad = sys.argv[3]
# output_plot_iqr = sys.argv[4]
title_var = sys.argv[3]
EAF_threshold = float(sys.argv[4])
# X_percent = float(sys.argv[7])

# Load GWAS summary data
df = pd.read_csv(input_file, sep='\t', compression='gzip', usecols=['SNPID', 'EAF', 'Z', 'P', 'N'])

# Split the SNPID column into CHR and BP
df[['CHR', 'BP', 'REF', 'ALT']] = df['SNPID'].str.split(':', expand=True)
df['CHR'] = df['CHR'].str.replace('chr', '').astype(int)
df['BP'] = df['BP'].astype(int)

# Set the threshold for significance
threshold = 5e-8

# Keep EAF EAF_threshold

eaf_low_bound = EAF_threshold
eaf_high_bound = float( 1 - EAF_threshold)
df = df[(df['EAF'] >= eaf_low_bound) & (df['EAF'] <= eaf_high_bound)]

# Sort data by chromosome and position
df = df.sort_values(by=['CHR', 'BP']).reset_index(drop=True)
df['ind'] = range(len(df))  # For plotting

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

# Define bounds for each filtering criterion
mean_3sd_lower, mean_3sd_upper = mean_n - 3 * std_n, mean_n + 3 * std_n
median_3mad_lower, median_3mad_upper = median_n - 3 * mad_n, median_n + 3 * mad_n
iqr_lower, iqr_upper = q1 - 1.5 * iqr_n, q3 + 1.5 * iqr_n

# Print N summary statistics
print(f"Mean of N: {mean_n}")
print(f"Median of N: {median_n}")
print(f"Min of N: {min_n}")
print(f"Max of N: {max_n}")
print(f"Standard Deviation of N: {std_n}")
print(f"Mean ± 3 SD: [{mean_3sd_lower}, {mean_3sd_upper}]")
print(f"Median Absolute Deviation of N: {mad_n}")
print(f"Median ± 3 MAD: [{median_3mad_lower}, {median_3mad_upper}]")
print(f"IQR of N: {iqr_n}")
print(f"IQR Range (Q1 - 1.5*IQR, Q3 + 1.5*IQR): [{iqr_lower}, {iqr_upper}]")

# Filter datasets based on each criterion
# df_mean_3sd = df[(df['N'] >= mean_3sd_lower)]
# df_median_3mad = df[(df['N'] >= median_3mad_lower) ]
# df_iqr = df[(df['N'] >= iqr_lower)]

# keep SNPs with x% N e.g. 80%
# df = df[(df['N'] >= (max_n * X_percent) )]

# The break is placed somewhere in this window (in -log10(P) units) - keeps it near
# the low end of the significant signal rather than wherever the single largest gap
# happens to be, which could otherwise land close to the peak
BREAK_SEARCH_LOW = 20
BREAK_SEARCH_HIGH = 60
# Preferred clearance (in -log10(P) units) to keep on each side of the break so it
# doesn't land right on top of a data point. Shrunk automatically when the widest
# available gap in the window is smaller than this.
BREAK_MARGIN = 1.5

# Find an axis-break position within [BREAK_SEARCH_LOW, BREAK_SEARCH_HIGH], to isolate
# an extreme outlier peak (e.g. a locus with a very low P-value) without compressing/
# distorting the rest of the plot. Always breaks if there is a point past the window -
# picks the widest available gap intersecting the window (clipped to its bounds) even
# when the signal is dense there, rather than giving up.
def find_axis_break(df):
    sig_logp = np.sort(-np.log10(df.loc[df['P'] < threshold, 'P'].values))

    # Nothing far enough past the search window to be worth isolating
    if len(sig_logp) == 0 or sig_logp[-1] <= BREAK_SEARCH_HIGH:
        return None, None

    window_vals = sig_logp[(sig_logp >= BREAK_SEARCH_LOW) & (sig_logp <= BREAK_SEARCH_HIGH)]

    if len(window_vals) == 0:
        # No data anywhere in the window - safe to break in the middle of it
        break_low = BREAK_SEARCH_LOW + BREAK_MARGIN
        break_high = BREAK_SEARCH_HIGH - BREAK_MARGIN
    else:
        # Widest gap between consecutive points that overlaps the window at all,
        # clipped to the window bounds - guarantees a break even when the signal
        # is continuous through the window (no fully-empty gap available)
        gaps = np.diff(sig_logp)
        overlaps_window = (sig_logp[:-1] < BREAK_SEARCH_HIGH) & (sig_logp[1:] > BREAK_SEARCH_LOW)
        candidate_gaps = np.where(overlaps_window, gaps, -np.inf)
        max_gap_idx = np.argmax(candidate_gaps)

        gap_start = max(sig_logp[max_gap_idx], BREAK_SEARCH_LOW)
        gap_end = min(sig_logp[max_gap_idx + 1], BREAK_SEARCH_HIGH)
        margin = min(BREAK_MARGIN, max(gap_end - gap_start, 0) / 2)
        break_low = gap_start + margin
        break_high = gap_end - margin

    top_ylim = sig_logp[-1] * 1.05
    return (break_low, break_high), top_ylim

# Function to create a Manhattan plot (with an optional broken y-axis) and save it
def plot_manhattan(df, output_path, title):
    break_bounds, top_ylim = find_axis_break(df)

    if break_bounds is None:
        fig, ax_bottom = plt.subplots(figsize=(12, 8.5))
        axes = [ax_bottom]
    else:
        fig, (ax_top, ax_bottom) = plt.subplots(
            2, 1, figsize=(12, 8.5), sharex=True,
            gridspec_kw={'height_ratios': [1, 4], 'hspace': 0.08}
        )
        axes = [ax_top, ax_bottom]

    # Plot each chromosome with specific color
    for chrom in sorted(df['CHR'].unique()):
        df_chrom = df[df['CHR'] == chrom]
        chrom_color = chromosome_colors[chrom]

        # Non-significant points
        below_thresh = df_chrom[df_chrom['P'] >= threshold]
        below_y = -np.log10(below_thresh['P'])

        # Significant points based on EAF and Z score direction
        above_thresh_pos_dark = df_chrom[(df_chrom['P'] < threshold) & (df_chrom['Z'] > 0) & (df_chrom['EAF'] >= 0.01) & (df_chrom['EAF'] <= 0.99)]
        above_thresh_pos_light = df_chrom[(df_chrom['P'] < threshold) & (df_chrom['Z'] > 0) & ((df_chrom['EAF'] < 0.01) | (df_chrom['EAF'] > 0.99))]
        above_thresh_neg_dark = df_chrom[(df_chrom['P'] < threshold) & (df_chrom['Z'] < 0) & (df_chrom['EAF'] >= 0.01) & (df_chrom['EAF'] <= 0.99)]
        above_thresh_neg_light = df_chrom[(df_chrom['P'] < threshold) & (df_chrom['Z'] < 0) & ((df_chrom['EAF'] < 0.01) | (df_chrom['EAF'] > 0.99))]

        pos_dark_y = -np.log10(above_thresh_pos_dark['P'])
        pos_light_y = -np.log10(above_thresh_pos_light['P'])
        neg_dark_y = -np.log10(above_thresh_neg_dark['P'])
        neg_light_y = -np.log10(above_thresh_neg_light['P'])

        # Plot on every axis (matplotlib clips points outside each axis' own ylim)
        for ax in axes:
            ax.scatter(below_thresh['ind'], below_y, c=chrom_color, marker='.', alpha=0.3)

            # Use 'tab:blue' for EAF between 0.01 and 0.99, and 'tab:cyan' for EAF outside this range
            ax.scatter(above_thresh_pos_dark['ind'], pos_dark_y, c='tab:blue', marker='o', s=18, alpha=0.9)
            ax.scatter(above_thresh_pos_light['ind'], pos_light_y, c='tab:cyan', marker='o', s=18, alpha=0.5)
            ax.scatter(above_thresh_neg_dark['ind'], neg_dark_y, c='tab:blue', marker='v', s=18, alpha=0.9)
            ax.scatter(above_thresh_neg_light['ind'], neg_light_y, c='tab:cyan', marker='v', s=18, alpha=0.5)

    # Threshold line and formatting
    ax_bottom.axhline(y=-np.log10(threshold), color='gray', linestyle='--', label=r'$P = 5 \times 10^{-8}$')
    ax_bottom.set_ylabel('-log10(P-value)')
    ax_bottom.set_xticks(ticks)
    ax_bottom.set_xticklabels(labels, fontsize=6, fontweight='bold')

    if break_bounds is None:
        ax_bottom.set_ylim(bottom=0)
        ax_bottom.set_title(title)
    else:
        break_low, break_high = break_bounds
        ax_bottom.set_ylim(bottom=0, top=break_low)
        ax_top.set_ylim(bottom=break_high, top=top_ylim)
        ax_top.set_title(title)

        # Hide the spines between the two axes and the top axis' x-axis
        ax_top.spines['bottom'].set_visible(False)
        ax_bottom.spines['top'].set_visible(False)
        ax_top.tick_params(axis='x', bottom=False, labelbottom=False)

        # Diagonal break marks on both axes
        d = 0.5
        break_kwargs = dict(marker=[(-1, -d), (1, d)], markersize=12, linestyle='none',
                             color='k', mec='k', mew=1, clip_on=False)
        ax_top.plot([0, 1], [0, 0], transform=ax_top.transAxes, **break_kwargs)
        ax_bottom.plot([0, 1], [1, 1], transform=ax_bottom.transAxes, **break_kwargs)

    # Legend for significant SNPs with unfilled shapes and color-coded text labels

    # Unfilled 'o' marker for +ve Z with gray outline
    ax_bottom.scatter([], [], edgecolor='gray', facecolor='none', marker='o', label='+ve Z-score')

    # Unfilled 'v' marker for -ve Z with gray outline
    ax_bottom.scatter([], [], edgecolor='gray', facecolor='none', marker='v', label='-ve Z-score')

    # EAF categories
    ax_bottom.scatter([], [], c='tab:blue', marker='s', alpha=0.9, label='EAF>=1%')
    ax_bottom.scatter([], [], c='tab:cyan', marker='s', alpha=0.5, label='0.1%<EAF<1%')

    # Placed outside the plotting area (to the right) so it never overlaps data points
    ax_bottom.legend(loc='upper left', bbox_to_anchor=(1.01, 1.0), borderaxespad=0.)

    ###################
    plt.subplots_adjust(left=0.1, right=0.8, top=0.9, bottom=0.1)

    plt.savefig(output_path, dpi=300)

    plt.close(fig)

###################################################
# Generate and save plots for each filtered dataset
# plot_manhattan(df_mean_3sd, output_plot_mean_3sd, title_var)

# plot_manhattan(df_median_3mad, output_plot_median_3mad, title_var)

# plot_manhattan(df_iqr, output_plot_iqr, title_var)

plot_manhattan(df, output_plot, title_var)
