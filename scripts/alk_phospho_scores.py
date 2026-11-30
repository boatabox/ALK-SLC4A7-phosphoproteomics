"""Total and SD phosphosite score profiles for ALK."""
import argparse
from pathlib import Path
import matplotlib
matplotlib.use("Agg")
import pandas as pd
import matplotlib.pyplot as plt
import numpy as np


def plot_mean_sd(site_scores, time_units, group, out):
    """Plot the mean and population SD across sites, separately by residue."""
    records = []
    for i, residue in enumerate(['Y', 'T', 'S']):
        fig, ax = plt.subplots(figsize=(12, 8))
        scores = np.asarray(site_scores[residue], dtype=float)
        if scores.size:
            if np.isinf(scores).any():
                raise ValueError("Infinite phosphosite score")
            center = np.nanmean(scores, axis=0)
            sd = np.nanstd(scores, axis=0, ddof=0)
            lower, upper = center - sd, center + sd
            color = ['#1f77b4', '#ff7f0e', '#2ca02c'][i]
            ax.semilogx(time_units, center, label=f"{group} - {residue}", linewidth=2, color=color)
            ax.fill_between(time_units, lower, upper, alpha=0.2, color=color)
            ax.legend()
            for t, c, lo, hi, n in zip(time_units, center, lower, upper,
                                        np.sum(~np.isnan(scores), axis=0)):
                records.append((group, residue, t, c, lo, hi, n))
        ax.set(xlabel="Minutes (Log Scale)", ylabel="Mean phosphosite score",
               title=f"Phosphorylation type {residue}: mean ± SD")
        ax.grid(True)
        fig.savefig(out / f"mean_sd_{residue}.svg", bbox_inches="tight")
        plt.close(fig)
    pd.DataFrame(records, columns=['group', 'residue', 'time_min', 'center', 'lower', 'upper', 'n_sites']).to_csv(
        out / 'profile_bounds.tsv', sep='\t', index=False)

# Load your data from the input text file into a DataFrame
parser = argparse.ArgumentParser(description="phospho score calculation")
parser.add_argument("input", type=Path, help="Prepared wide TSV; see data/README.md")
parser.add_argument("--timepoints", default="article", choices=["article"])
parser.add_argument("--out", type=Path, required=True)
args = parser.parse_args()
args.out.mkdir(parents=True, exist_ok=True)
data = pd.read_csv(args.input, sep="\t")

# Define a list of time point columns, excluding the 0 min time point
time_columns = ["fc 15min", "fc 1h", "fc 3h", "fc 6h", "fc 24h"]

# Define time units in minutes, starting from 15 min
time_units = [15, 60, 180, 360, 1440]
required = {"gene name", "pt", *time_columns, *("q " + c.split()[-1] for c in time_columns)}
if not required.issubset(data.columns):
    raise ValueError(f"Missing columns: {required - set(data.columns)}")

# Define proteins of interest
proteins_of_interest = ['ALK']

# Define phosphorylation types
phospho_types = ['Y', 'T', 'S']
site_scores = {residue: [] for residue in phospho_types}

# Define custom color palette similar to Nature Genetics
color_palette = ['#1f77b4', '#ff7f0e', '#2ca02c', '#d62728']

# Line thickness
line_thickness = 4  # Adjust this value to make the lines thicker

# Iterate through phosphorylation types
for phospho_type in phospho_types:
    # Create a figure and axis for the plot
    plt.figure(figsize=(12, 3))

    for i, protein_of_interest in enumerate(proteins_of_interest):
        # Initialize a list to store phosphoscores for all rows
        all_phosphoscores = []

        # Iterate through the rows of the DataFrame for the specific protein and phosphorylation type
        for index, row in data[(data["gene name"] == protein_of_interest) & (data["pt"] == phospho_type)].iterrows():
            # Initialize an empty list to store phosphoscores
            phosphoscores = []

            # Iterate through the time columns and calculate phosphoscores if the column exists
            for time_column in time_columns:
                q_column = "q " + time_column.split()[-1]
                if time_column in data.columns and q_column in data.columns:
                    phosphoscore = row[time_column] * row[q_column]
                    phosphoscores.append(phosphoscore)
                else:
                    # Append a placeholder value (e.g., 0) for missing time columns
                    phosphoscores.append(0)

            # Append phosphoscores to the list for all rows
            all_phosphoscores.append(phosphoscores)

        # Check if there is at least one non-empty slice for the current protein and phosphorylation type
        if all_phosphoscores:
            site_scores[phospho_type].extend(all_phosphoscores)
            # Calculate the addition of phosphoscores (sum) for the protein
            sum_phosphoscore = np.nansum(all_phosphoscores, axis=0)  # Use np.nansum to handle NaN values

            # Create a label for the protein
            protein_label = f"{protein_of_interest} - {phospho_type}"

            # Plot the sum line for the protein with the corresponding color and adjusted linewidth
            plt.semilogx(time_units, sum_phosphoscore, label=protein_label, linewidth=line_thickness, color=color_palette[i])

    # Set labels and title for the plot
    plt.xlabel("Minutes (Log Scale)")
    plt.ylabel("Total Phosphoscore (Sum)")
    plt.title(f"Total Phosphoscores (Sum) - Phosphorylation Type {phospho_type}")

    # Add horizontal gridlines at specific timepoints
    for time_point in time_units:
        plt.axvline(time_point, color='gray', linestyle='--', linewidth=1.5)

    # Remove original gridlines on both axes
    plt.grid(False)

    # Place the legend outside the plot area to the right
    plt.legend(loc='center left', bbox_to_anchor=(1, 0.5))

    # Show the plot for the current phosphorylation type
    plt.savefig(args.out / f"ALK_{phospho_type}.svg", bbox_inches="tight")
    plt.close()

# Plot mean ± SD from the same individual site scores.
plot_mean_sd(site_scores, time_units, 'ALK', args.out)

# Combined residue-type total profiles with site-level SD (Fig. 1B-style).
# The control is the zero log-fold-change reference, displayed at x=1
# solely to allow the reference point on a logarithmic time axis.
fig, ax = plt.subplots(figsize=(6, 4))
records = []
colors = {'Y': '#00A651', 'T': '#DA5E50', 'S': '#0087B0'}
for residue in ['Y', 'S', 'T']:
    scores = np.asarray(site_scores[residue], dtype=float)
    if not scores.size:
        continue
    n = np.sum(~np.isnan(scores), axis=0)
    center = np.nansum(scores, axis=0)
    center[n == 0] = np.nan
    sd = np.nanstd(scores, axis=0, ddof=0)
    lower, upper = center - sd, center + sd
    ax.semilogx([1, *time_units], np.r_[0, center], color=colors[residue], label=f'p{ {"Y":"Tyr","S":"Ser","T":"Thr"}[residue]}')
    ax.fill_between([1, *time_units], np.r_[0, lower], np.r_[0, upper], color=colors[residue], alpha=0.2)
    records.extend(zip([residue]*len(time_units), time_units, center, sd, lower, upper, n))
for t in time_units:
    ax.axvline(t, color='gray', linestyle='--', linewidth=.6)
ax.set(xlabel='Minutes (log scale; control shown at 1)', ylabel='Total phosphosite score')
if records:
    ax.legend()
fig.savefig(args.out / 'total_sd.svg', bbox_inches='tight')
plt.close(fig)
pd.DataFrame(records, columns=['residue','time_min','total','sd','lower','upper','n_sites']).to_csv(args.out / 'total_sd.tsv', sep='\t', index=False)
