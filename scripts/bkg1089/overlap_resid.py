"""Where do overlapping inputs still disagree after the sky solve? (1089 EP9 P1)
Reads mosaic_overlaps.csv (`resid` = data - model per pair, post surface fit when
--sky-surface was used) and mosaic_inputs.csv / mosaic_footprint.csv.
Per input: x_i from  x_i - x_j = resid_ij  (least squares, mean 0) = the offset one
would add by hand to remove what is left.  usage: overlap_resid.py ROOT OUT.png [CSV_DIR]"""
import sys, numpy as np, pandas as pd
import matplotlib; matplotlib.use('Agg')
import matplotlib.pyplot as plt
from matplotlib.patches import Polygon
from matplotlib.collections import PatchCollection
plt.rcParams['font.family'] = 'serif'
root, out = sys.argv[1], sys.argv[2]
F = ['F062', 'F087', 'F106', 'F158', 'F184']
fig, ax = plt.subplots(2, 3, figsize=(16, 9)); ax = ax.ravel(); rows = []
for a, f in zip(ax, F):
    d = f'{root}/filter_{f}_n04'
    inp = pd.read_csv(f'{d}/mosaic_inputs.csv'); ov = pd.read_csv(f'{d}/mosaic_overlaps.csv')
    fp = pd.read_csv(f'{d}/mosaic_footprint.csv')
    ov = ov[ov.used & np.isfinite(ov.resid)]
    n = len(inp); A = np.zeros((len(ov) + 1, n))
    for k, (i, j) in enumerate(zip(ov.i, ov.j)):
        A[k, i], A[k, j] = 1, -1
    A[-1] = 1e3 / n
    w = np.r_[1 / np.maximum(ov.err_eff.values, 1e-4), 1.0]
    x = np.linalg.lstsq(A * w[:, None], np.r_[ov.resid.values, 0] * w, rcond=None)[0]
    ref = inp[inp.exposure == inp.exposure.min()].set_index('in_sca')
    pat, cen = [], {}
    for k, r in inp.iterrows():
        poly = fp[fp.sca == r.in_sca].sort_values('point')[['x', 'y']].values + \
            [r.x0 - ref.loc[r.in_sca, 'x0'], r.y0 - ref.loc[r.in_sca, 'y0']]
        pat.append(Polygon(poly)); cen[k] = poly.mean(0)
    v = 0.01
    pc = PatchCollection(pat, cmap='RdBu_r', alpha=.55, edgecolor='k', lw=.4)
    pc.set_array(x); pc.set_clim(-v, v); a.add_collection(pc)
    for k, c in cen.items():
        a.text(*c, f"{int(inp.in_sca[k])}\n{x[k]*1e3:+.0f}", ha='center', va='center', fontsize=5)
    a.autoscale_view(); a.set_aspect('equal'); a.set_xticks([]); a.set_yticks([])
    rr = ov.resid.values
    a.set_title(f"{f}: pair resid rms {1e3*np.sqrt(np.mean(rr**2)):.1f}, max {1e3*np.abs(rr).max():.1f} (1e-3 MJy/sr)", fontsize=9)
    plt.colorbar(pc, ax=a, fraction=.04, label='offset to add by hand (MJy/sr)')
    t = inp[['visit_id', 'exposure', 'in_sca']].copy(); t['filter'] = f; t['hand_offset'] = x; rows.append(t)
ax[-1].axis('off')
fig.suptitle('1089 EP9 P1: what the overlaps still disagree on after --sky-surface 2 per SCA '
             '(label = SCA, offset in 1e-3 MJy/sr)')
fig.tight_layout(); fig.savefig(out, dpi=110)
pd.concat(rows).to_csv(out.replace('.png', '.csv'), index=False); print(out)
