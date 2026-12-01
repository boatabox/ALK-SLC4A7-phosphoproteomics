"""Phosphosite fold-change and significance dot plots."""
import argparse
from pathlib import Path
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import pandas as pd
import numpy as np
from matplotlib.colors import TwoSlopeNorm
from matplotlib.colorbar import ColorbarBase

parser = argparse.ArgumentParser(description="phosphosite dot plot")
parser.add_argument("input", type=Path, help="Prepared wide TSV; see data/README.md")
parser.add_argument("--sites", type=Path, required=True, help="Site IDs, one per line in figure order")
parser.add_argument("--timepoints", default="article", choices=["article"])
parser.add_argument("--allow-missing", action="store_true", help="Omit dots with missing FC or q; do not impute")
parser.add_argument("--color-limit", type=float, default=3, help="Symmetric log2 fold-change color scale")
parser.add_argument("--out", type=Path, required=True)
args = parser.parse_args()
args.out.parent.mkdir(parents=True, exist_ok=True)
source = pd.read_csv(args.input, sep="\t", dtype={"site_id": str})
if source.site_id.duplicated().any():
    raise ValueError("Duplicate site IDs in input")
source = source.set_index("site_id")
entries = [x.strip().split("\t", 1) for x in args.sites.read_text().splitlines() if x.strip()]
ids = [x[0] for x in entries]
display_labels = [x[-1] for x in entries]
if not ids or len(ids) != len(set(ids)):
    raise ValueError("Provide a nonempty list of unique site IDs")
labels = ["15min", "1h", "3h", "6h", "24h"]
data = [(site, source.loc[site, ["fc " + t for t in labels]].astype(float).tolist(),
          source.loc[site, ["q " + t for t in labels]].astype(float).tolist()) for site in ids]
df = pd.DataFrame(data, columns=["Site", "FoldChange", "QValue"])
fc = np.array(df["FoldChange"].tolist(), dtype=float)
q = np.array(df["QValue"].tolist(), dtype=float)
if np.isinf(fc).any() or np.isinf(q).any() or np.any(q[np.isfinite(q)] < 0):
    raise ValueError("Invalid scores: transformed q must be nonnegative and finite when present")
if not args.allow_missing and (np.isnan(fc).any() or np.isnan(q).any()):
    raise ValueError("Resolve missing values or use --allow-missing to omit missing dots")
if args.color_limit <= 0:
    raise ValueError("Color limit must be positive")
fig, ax = plt.subplots(figsize=(5, max(3, len(ids)*0.27)))
norm = TwoSlopeNorm(vcenter=0, vmin=-args.color_limit, vmax=args.color_limit)
cmap = plt.cm.RdBu_r
for i in range(len(ids)):
    for j in range(len(labels)):
        if np.isfinite(fc[i,j]) and np.isfinite(q[i,j]):
            ax.scatter(j, i, s=q[i,j]*300, color=cmap(norm(fc[i,j])), edgecolor='black', linewidth=2.5, alpha=.7)
ax.set_xticks(range(len(labels)), labels)
ax.set_yticks(range(len(ids)), display_labels)
# The site list is in top-to-bottom panel order.
ax.invert_yaxis()
fig.colorbar(plt.cm.ScalarMappable(norm=norm,cmap=cmap), ax=ax, label='Log2 fold change')
handles = [ax.scatter([], [], s=k*300, color='gray', edgecolor='black', linewidth=.4, label=str(k)) for k in [1,2,3,4]]
ax.legend(handles=handles, title='-log10(q-value)', loc='upper left', bbox_to_anchor=(1.34, .55), labelspacing=1.5)
fig.savefig(args.out, bbox_inches='tight')
plt.close(fig)
