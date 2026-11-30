"""Summed phosphosite scores and SD shading by residue type."""
import argparse
from pathlib import Path
import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt
import numpy as np
import pandas as pd

parser = argparse.ArgumentParser(description=__doc__)
parser.add_argument('input', type=Path, help='Tab-delimited plist.txt; see data/README.md')
parser.add_argument('--timepoints', choices=['article', 'notebook'], default='article',
                    help='Use notebook only for the original column-to-axis mapping')
parser.add_argument('--out', type=Path, required=True)
parser.add_argument('--genes', type=Path, help='Adaptor gene list, one symbol per line')
args = parser.parse_args()
args.out.mkdir(parents=True, exist_ok=True)
data = pd.read_csv(args.input, sep='\t')
proteins_of_interest = [
    'FRS1', 'FRS2', 'GAB1', 'GAB2', 'GAB3', 'SHC1', 'SHC2', 'SHC3', 'CRKL',
    'CASKIN1', 'IRS1', 'IRS2', 'IRS3', 'IRS4', 'IRS5', 'IRS6', 'SHP1', 'SHP2',
    'CASKIN2', 'CNK1', 'CNK2', 'NUMB', 'PEAK1', 'PEAK2'
]
# Ignore whitespace in annotations; keep gene symbols otherwise unchanged.
data['gene name'] = data['gene name'].str.strip()
if args.genes:
    proteins_of_interest = list(dict.fromkeys(g.strip() for g in args.genes.read_text().splitlines() if g.strip()))

# The article time points. The notebook option explicitly preserves the
# original positional mapping of the old plist headers to the plotted times.
time_units = [1, 15, 60, 180, 360, 1440]
columns = ['1min', '15min', '1h', '3h', '6h', '24h']
if args.timepoints == 'notebook':
    columns = ['1min', '15min', '30min', '1h', '6h', '24h']
required = {'gene name', 'pt'} | {prefix + t for t in columns[1:] for prefix in ('fc ', 'q ')}
if not required.issubset(data.columns):
    raise ValueError(f'Missing columns: {required - set(data.columns)}')
if ('fc 1min' in data.columns) != ('q 1min' in data.columns):
    raise ValueError('Provide both reference columns or neither')

phospho_types = ['Y', 'T', 'S']
line_colors = ['#00A08A', '#DA5E50', '#0087B0']
total_phospho_scores = {r: np.zeros(len(time_units)) for r in phospho_types}
std_deviation = {r: np.zeros(len(time_units)) for r in phospho_types}
counts = {r: np.zeros(len(time_units), dtype=int) for r in phospho_types}
for residue in phospho_types:
    for gene in proteins_of_interest:
        selected = data[(data['gene name'] == gene) & (data['pt'] == residue)]
        if selected.empty:
            continue
        phospho_scores = []
        for _, row in selected.iterrows():
            scores = []
            for t in columns:
                fc, q = 'fc ' + t, 'q ' + t
                # The q column already contains negative-log-transformed q.
                scores.append(float(row[fc]) * float(row[q]) if fc in data.columns else 0.0)
            phospho_scores.append(scores)
        a = np.asarray(phospho_scores, dtype=float)
        if np.isinf(a).any():
            raise ValueError('Infinite phosphosite score')
        total_phospho_scores[residue] += np.nansum(a, axis=0)
        # For a single protein this is its site-level population SD. For
        # multiple proteins this is the sum of their individual SDs.
        std_deviation[residue] += np.nanstd(a, axis=0, ddof=0)
        counts[residue] += np.sum(~np.isnan(a), axis=0)
        if "fc 1min" not in data.columns:
            counts[residue][0] = 0

fig, ax = plt.subplots(figsize=(12, 6))
records = []
for residue, color in zip(phospho_types, line_colors):
    center = total_phospho_scores[residue]
    sd = std_deviation[residue]
    # The reference value is assigned for plotting, not divided by control.
    center[0] = 1
    lower, upper = center - sd, center + sd
    ax.plot(time_units, center, label=f'Total {residue} Phosphoscore', linewidth=4, color=color)
    ax.fill_between(time_units, lower, upper, color=color, alpha=0.2)
    records.extend(zip([residue]*len(time_units), time_units, columns, center, sd,
                       lower, upper, counts[residue]))
for time_point in time_units:
    ax.axvline(time_point, color='gray', linestyle='--', linewidth=1.5)
ax.set_xlabel('Time (Log-minutes)', fontsize=20, fontweight='bold')
ax.set_ylabel('Phosphoscore', fontsize=20, fontweight='bold')
ax.set_title('Adaptor proteins', fontsize=24, fontweight='bold')
ax.tick_params(labelsize=14)
ax.set_xscale('log')
for ext in ('svg', 'pdf', 'png'):
    fig.savefig(args.out / f'total_sd.{ext}', bbox_inches='tight')
plt.close(fig)
pd.DataFrame(records, columns=['residue', 'time_min', 'input_time_label', 'total',
                              'sd_width', 'lower', 'upper', 'n_sites']).to_csv(
    args.out / 'total_sd.tsv', sep='\t', index=False)
