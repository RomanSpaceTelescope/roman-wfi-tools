"""Money plots for the halo practice run (job 102345): 4 mosaics + radial profile.
python scripts/halo1089/plot_practice.py -> notes/figures/halo1089/practice_*.png"""
import os
import numpy as np, pandas as pd
import matplotlib; matplotlib.use('Agg')
import matplotlib.pyplot as plt
from astropy.io import fits
from astropy.wcs import WCS
plt.rcParams.update({'font.family': 'serif', 'font.size': 10})
B = '/mnt/smdc-rom-com-ops/rrn-ops/mrizzo/01089/analysis/halo_practice'
OUT = 'notes/figures/halo1089'
RUNS = [('raw', 'overlap-gain'), ('raw', 'overlap'), ('halo', 'overlap-gain'), ('halo', 'overlap')]
STAR = (316.234, 43.926)
ims = {}
for s, k in RUNS:
    h = fits.open(f'{B}/mosaic_{s}_{k}/filter_F106_n12/filter_F106_n12_bin1.fits')
    ims[s, k] = (h[0].data.astype(float), WCS(h[0].header))
# star centre: brightest point near STAR in raw image, fallback to the nominal position
d0, w0 = ims['raw', 'overlap']
x0, y0 = w0.all_world2pix(*STAR, 0)
sky = np.nanmedian(d0); sig = 1.4826 * np.nanmedian(abs(d0 - sky))
lo, hi = sky - 2 * sig, sky + 60 * sig
fig, axs = plt.subplots(2, 2, figsize=(11, 11))
for ax, (s, k) in zip(axs.ravel(), RUNS):
    d = ims[s, k][0]
    ax.imshow(np.arcsinh((d - lo) / (5 * sig)), origin='lower', cmap='gray',
              vmin=0, vmax=np.arcsinh((hi - lo) / (5 * sig)))
    g = pd.read_csv(f'{B}/mosaic_{s}_{k}/filter_F106_n12/mosaic_inputs.csv').sky_gain
    ax.set_title(f'{s} L2, --sky {k}   (gains {g.min():.2f}–{g.max():.2f})')
    ax.plot(x0, y0, '+', color='r', ms=12); ax.set_xticks([]); ax.set_yticks([])
fig.suptitle('1089 EP9 P2 F106, 10′×10′ around the 91k-px saturated star (asinh, same stretch)')
fig.tight_layout(); fig.savefig(f'{OUT}/practice_4panel.png', dpi=110)

# radial profile (ring medians, in sky sigma) around the star
fig, ax = plt.subplots(figsize=(7, 4.5))
yy, xx = np.indices(d0.shape)
r = np.hypot(xx - x0, yy - y0)
edges = np.unique(np.geomspace(20, 2700, 40).astype(int))
for (s, k), c, ls in zip(RUNS, ['#9b2c2c', '#c05621', '#2b6cb0', '#2f855a'], ['--', '-', '--', '-']):
    d = ims[s, k][0]
    sk = np.nanmedian(d[r > 2500])
    m = [np.nanmedian(d[(r >= a) & (r < b)]) - sk for a, b in zip(edges[:-1], edges[1:])]
    ax.plot(0.5 * (edges[1:] + edges[:-1]) * 0.11, np.array(m) / sig, ls, color=c, label=f'{s}, {k}')
ax.axhline(0, color='k', lw=0.6); ax.set_xscale('log'); ax.set_yscale('symlog', linthresh=0.5)
ax.set_xlabel('radius from star (arcsec)'); ax.set_ylabel('ring median − sky (sky σ)')
ax.set_title('Halo around the star in the four mosaics'); ax.legend()
fig.tight_layout(); fig.savefig(f'{OUT}/practice_profile.png', dpi=150)
print('star px', x0, y0, 'sky', sky, 'sig', sig)
