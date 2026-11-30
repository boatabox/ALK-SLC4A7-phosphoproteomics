"""Residue distribution at 15 min (Fig. S1B)."""
import argparse
from pathlib import Path
import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt
import pandas as pd

p = argparse.ArgumentParser(description=__doc__)
p.add_argument('--out', type=Path, required=True)
p.add_argument('--counts', type=Path, help='Optional TSV with residue, increased, decreased columns')
a = p.parse_args()
a.out.mkdir(parents=True, exist_ok=True)
# Counts shown in Fig. S1B.
d = pd.read_csv(a.counts, sep='\t') if a.counts else pd.DataFrame({'residue':['pSer','pThr','pTyr'], 'increased':[3715,424,173], 'decreased':[4331,686,134]})
d = d.set_index('residue').loc[['pSer','pThr','pTyr']]
for direction in ['increased','decreased']:
    sizes = d[direction].to_numpy(dtype=float)
    if not ((sizes >= 0).all() and (sizes % 1 == 0).all() and sizes.sum() > 0):
        raise ValueError('Counts must be nonnegative integers with a positive total')
    fig, ax = plt.subplots(figsize=(3.35,3.35))
    wedges, _ = ax.pie(sizes, startangle=140, colors=['#0087B0','#DA5E50','#00A08A'], wedgeprops={'edgecolor':'black','linewidth':.4})
    ax.set_title(f'{direction.capitalize()} phosphorylation (ALKAL2, 15 min)')
    ax.legend(wedges, [f'{label} (N={int(size)})' for label,size in zip(d.index,sizes)], loc='center left', bbox_to_anchor=(1,.5))
    ax.axis('equal')
    fig.savefig(a.out / f'{direction}.svg', bbox_inches='tight')
    plt.close(fig)
d.to_csv(a.out / 'counts.tsv', sep='\t')
