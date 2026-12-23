"""Money plots: --sky overlap-gain gains of the 1089 EP9 P2 full mosaic (array 98894).
python scripts/halo1089/plot_gains.py  ->  notes/figures/halo1089/gain_*.png"""
import json, os
import numpy as np, pandas as pd
import matplotlib; matplotlib.use('Agg')
import matplotlib.pyplot as plt
from matplotlib.patches import Rectangle
from astropy.io import fits
from astropy.wcs import WCS
plt.rcParams.update({'font.family': 'serif', 'font.size': 10})
BASE = 's3-nexus/01089/mosaics/ep9_pass2_full_gain'
OUT = 'notes/figures/halo1089'; os.makedirs(OUT, exist_ok=True)
F = ['F062', 'F106', 'F184', 'F213']
w = WCS(fits.Header.fromstring(json.load(open('roman-grids/p01089_ep9p2_full.json'))['wcs']))
STAR = w.all_world2pix(316.234, 43.926, 0)
HOLE = w.all_world2pix(316.284273, 43.913520, 0)
D = {f: pd.read_csv(f'{BASE}/filter_{f}_n84/mosaic_inputs.csv', dtype={'visit_id': str}) for f in F}

fig, ax = plt.subplots(figsize=(8, 4.2))
for f, c in zip(F, ['#2b6cb0', '#2f855a', '#c05621', '#9b2c2c']):
    d = D[f]; v = d.visit_id.str[-3:].astype(int)
    ax.scatter(v + 0.15 * (F.index(f) - 1.5), d.sky_gain, s=4, color=c, alpha=0.35)
    m = d.groupby(v).sky_gain.median(); ax.plot(m.index, m.values, '-', color=c, lw=1.8, label=f)
    b = d[(d.sky_gain - 1).abs() > 0.5]
    if f != 'F062':
        ax.scatter(b.visit_id.str[-3:].astype(int), b.sky_gain, s=60, facecolor='none', edgecolor=c, lw=1.5)
ax.axhline(1, color='k', lw=0.7, ls=':'); ax.axhline(0, color='k', lw=0.5)
ax.set_xlabel('visit within observation'); ax.set_ylabel('fitted sky gain g  (d → g·d − o)')
ax.set_title('1089 EP9 P2 mosaic, --sky overlap-gain (no prior): per-input gains\n'
             'circles: |g−1|>0.5 (SCA 17 under the saturated star); medians wave ±25 % (F062 ±60 %)')
ax.legend(ncol=4, loc='lower right'); fig.tight_layout(); fig.savefig(f'{OUT}/gain_vs_visit.png', dpi=150)

fig, axs = plt.subplots(1, 4, figsize=(16, 4.4), sharey=True)
for ax, f in zip(axs, F):
    d = D[f]
    for _, r in d.iterrows():
        g = r.sky_gain
        ax.add_patch(Rectangle((r.x0 / 1e3, r.y0 / 1e3), 4.4, 4.4, lw=0,
                               color=plt.cm.coolwarm(np.clip((g - 0.4) / 1.2, 0, 1)), alpha=0.35))
    ax.plot(*np.array(STAR) / 1e3, '*', ms=14, mfc='yellow', mec='k')
    ax.plot(*np.array(HOLE) / 1e3, 'x', ms=9, color='k', mew=2)
    ax.set_xlim(0, 106.1); ax.set_ylim(0, 97.4); ax.set_aspect('equal')
    ax.set_title(f); ax.set_xlabel('grid x (kpx)')
axs[0].set_ylabel('grid y (kpx)')
sm = plt.cm.ScalarMappable(cmap='coolwarm', norm=plt.Normalize(0.4, 1.6))
fig.colorbar(sm, ax=axs, label='sky gain', shrink=0.8)
fig.suptitle('Input-SCA gains over the mosaic (star = 91k-px saturated star, × = hole the user reported)')
fig.savefig(f'{OUT}/gain_map.png', dpi=130, bbox_inches='tight')
print('ok')
