"""Prepare network score matrices from the wide phosphosite table."""
import argparse
from pathlib import Path
import pandas as pd

p = argparse.ArgumentParser(description=__doc__)
p.add_argument('input', type=Path)
p.add_argument('--genes', type=Path, required=True)
p.add_argument('--timepoints', choices=['article'], default='article')
p.add_argument('--out', type=Path, required=True)
a = p.parse_args()
d = pd.read_csv(a.input, sep='\t', dtype={'site_id': str})
if d.site_id.isna().any() or d.site_id.duplicated().any():
    raise ValueError('Missing or duplicate site identifiers')
genes = {line.strip() for line in a.genes.read_text().splitlines() if line.strip()}
x = d[d['gene name'].isin(genes)]
if x.empty:
    raise ValueError('No matched genes')
times = ['15min','1h','3h','6h','24h']
out = x[['site_id']].copy()
for t in times:
    out[t] = pd.to_numeric(x['fc '+t], errors='raise') * pd.to_numeric(x['q '+t], errors='raise')
a.out.parent.mkdir(parents=True, exist_ok=True)
out.to_csv(a.out, sep='\t', index=False)
