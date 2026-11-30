"""Reorder three phosphoproteome tracks for chromosome visualization (Fig. S1A)."""
import argparse
from pathlib import Path

p = argparse.ArgumentParser(description=__doc__)
p.add_argument('input', type=Path, help='Headerless six-column file: three track values, chromosome, start, end')
p.add_argument('--out', type=Path, required=True)
a = p.parse_args()
a.out.mkdir(parents=True, exist_ok=True)
tracks = [[], [], []]
for number,line in enumerate(a.input.read_text().splitlines(),1):
    if not line.strip():
        continue
    cols = line.split()
    if len(cols) != 6:
        raise ValueError(f'Expected six columns at row {number}')
    for i in range(3):
        tracks[i].append(' '.join(cols[3:6]+[cols[i]]))
for i, rows in enumerate(tracks,1):
    (a.out / f'output_{i}.txt').write_text('\n'.join(rows)+'\n')
