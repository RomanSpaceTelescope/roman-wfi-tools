"""Pick F158 tiles for injection, stratified by the tile's median exposure time (from the forced catalogue).
In each depth bin, take the tiles with the most detections (well-filled, not footprint slivers).
Usage: python select_tiles.py CATALOG.parquet  -> prints a comma list"""
import sys, numpy as np, pandas as pd
c = pd.read_parquet(sys.argv[1], columns=['tile', 'texp_f158'])
g = c.groupby('tile').agg(t=('texp_f158', 'median'), n=('texp_f158', 'size')); g['t'] /= 3600
BINS = [(0, 0.25, 5), (0.25, 0.5, 5), (0.5, 2, 5), (2, 8, 5), (8, 40, 6)]
pick = []
for lo, hi, k in BINS:
    s = g[(g.t >= lo) & (g.t < hi)].sort_values('n', ascending=False)
    pick += list(s.index[:k])
    print(f'# {lo}-{hi} h: ' + ' '.join(f'{t}({g.t[t]:.2f}h)' for t in s.index[:k]), file=sys.stderr)
print(','.join(pick))
