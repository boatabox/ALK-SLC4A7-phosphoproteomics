"""Residue-specific volcano plots."""
import argparse
from pathlib import Path
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np
from adjustText import adjust_text

# Load data from the text file
parser = argparse.ArgumentParser(description="volcano plots")
parser.add_argument("input", type=Path)
parser.add_argument("--out", type=Path, required=True)
args = parser.parse_args()
args.out.mkdir(parents=True, exist_ok=True)
data = np.atleast_1d(np.genfromtxt(args.input, delimiter='\t', dtype=None, names=True, encoding=None))

# Extract relevant columns using the correct column names
if 'fc_15min' in data.dtype.names and 'q_15min' in data.dtype.names:
    fc_15min = data['fc_15min']
    neg_log_q_15min = data['q_15min']  # Use the provided -log(q) values
    gene_names = data['gene_name']  # Use 'gene_name' instead of 'gene name'
    pt = data['pt']  # Column 14 (pt)
    ps = data['ps']  # Column 13 (ps)
else:
    raise ValueError("Column names not found in the data. See data/README.md.")

# Set a significance threshold (you can adjust this as needed)
significance_threshold = -np.log10(0.05)

def create_volcano_plot(pt_value, color):
    # Filter data based on 'pt' value
    mask = pt == pt_value
    fc_filtered = fc_15min[mask]
    neg_log_q_filtered = neg_log_q_15min[mask]
    gene_names_filtered = gene_names[mask]
    ps_filtered = ps[mask]

    # Exclude data points with both x and y values equal to 0
    non_zero_indices = (fc_filtered != 0) | (neg_log_q_filtered != 0)
    fc_filtered = fc_filtered[non_zero_indices]
    neg_log_q_filtered = neg_log_q_filtered[non_zero_indices]
    gene_names_filtered = gene_names_filtered[non_zero_indices]
    ps_filtered = ps_filtered[non_zero_indices]

    # Calculate significance based on q-value
    is_significant = neg_log_q_filtered >= significance_threshold

    # Sort the data points by fold change (descending order)
    sorted_indices = np.argsort(fc_filtered)[::-1]
    fc_filtered = fc_filtered[sorted_indices]
    neg_log_q_filtered = neg_log_q_filtered[sorted_indices]
    gene_names_filtered = gene_names_filtered[sorted_indices]
    ps_filtered = ps_filtered[sorted_indices]
    is_significant = is_significant[sorted_indices]

    # Create a volcano plot with the specified color
    plt.figure(figsize=(10, 6))
    plt.scatter(fc_filtered, neg_log_q_filtered, c=color, alpha=0.5)
    plt.axhline(y=significance_threshold, color='red', linestyle='--')
    plt.xlabel('Log2 fold change (15 min)')
    plt.ylabel('-log10(q-value) (15min)')
    plt.title(f'Volcano Plot for {pt_value}')
    plt.grid(True)

    # Set the y-axis limits to start from 0
    plt.ylim(bottom=0)

    # Initialize lists to store label positions and labels for the top 10 FC upregulated significant proteins
    label_positions = []
    labels = []

    # Add labels for the top 10 FC upregulated significant proteins with lines connecting to the dots
    count = 0
    i = 0
    while count < 10 and i < len(fc_filtered):
        if is_significant[i]:
            x, y = fc_filtered[i], neg_log_q_filtered[i]
            label = f'{gene_names_filtered[i]} ({ps_filtered[i]})'
            labels.append(plt.text(x, y, label, fontsize=10, color='black', ha='center', va='bottom'))
            label_positions.append((x, y))
            count += 1
        i += 1

    # Use adjustText to arrange labels without overlap
    adjust_text(labels, arrowprops=dict(arrowstyle='->', color='black', lw=1))

    # Add significant threshold label outside the plot
    plt.text(plt.xlim()[1] + 0.1, significance_threshold, '', color='red')

    plt.tight_layout()

    # Save or display the plot
    plt.savefig(args.out / f'volcano_plot_{pt_value}.png')
    plt.close()

# Define the colors for 'S', 'Y', and 'T'
colors = ['#0087B0', '#00A08A', '#DA5E50']

# Create volcano plots for 'S', 'Y', and 'T' using the specified colors
create_volcano_plot('S', colors[0])
create_volcano_plot('Y', colors[1])
create_volcano_plot('T', colors[2])
