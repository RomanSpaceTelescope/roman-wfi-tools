"""Zoom on the star: raw vs halo vs halo+STPSF core (overlap sky). -> notes/figures/halo1089/practice_stpsf_zoom.png"""
import numpy as np, matplotlib; matplotlib.use('Agg'); import matplotlib.pyplot as plt
from astropy.io import fits; from astropy.wcs import WCS
plt.rcParams.update({'font.family': 'serif', 'font.size': 10})
B = '/mnt/smdc-rom-com-ops/rrn-ops/mrizzo/01089/analysis/halo_practice'
R = [('raw', 'mosaic_raw_overlap'), ('halo, core blank', 'mosaic_halo_overlap'), ('halo + STPSF core', 'mosaic_halostpsf_overlap')]
fig, axs = plt.subplots(2, 3, figsize=(13, 9))
for row, half in zip(axs, (900, 300)):
    for ax, (t, d) in zip(row, R):
        h = fits.open(f'{B}/{d}/filter_F106_n12/filter_F106_n12_bin1.fits'); im = h[0].data.astype(float)
        x, y = WCS(h[0].header).all_world2pix(316.234, 43.926, 0); x, y = int(x), int(y)
        c = im[y - half:y + half, x - half:x + half]
        ax.imshow(np.arcsinh((c - 0.52) / 1.0), origin='lower', cmap='gray', vmin=0, vmax=np.arcsinh(3000))
        ax.set_title(f'{t}  ({2 * half * 0.11:.0f}″)'); ax.set_xticks([]); ax.set_yticks([])
fig.suptitle('1089 EP9 P2 F106 bright star, --sky overlap (asinh, same stretch; core = model, display only)')
fig.tight_layout(); fig.savefig('notes/figures/halo1089/practice_stpsf_zoom.png', dpi=110)
