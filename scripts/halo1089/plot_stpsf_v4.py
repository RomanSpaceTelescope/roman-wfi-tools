"""v1 vs v2 STPSF core fill (overlap sky): zooms + azimuthal profile.
-> notes/figures/halo1089/practice_stpsf_v4_zoom.png, practice_stpsf_v4_profile.png"""
import numpy as np, matplotlib; matplotlib.use('Agg'); import matplotlib.pyplot as plt
from astropy.io import fits; from astropy.wcs import WCS
plt.rcParams.update({'font.family': 'serif', 'font.size': 10})
B = '/mnt/smdc-rom-com-ops/rrn-ops/mrizzo/01089/analysis/halo_practice'
R = [('raw', 'mosaic_raw_overlap'), ('halo, core blank', 'mosaic_halo_overlap'),
     ('v1: per-image flux, fade 1–1.5 r_in', 'mosaic_halostpsf_overlap'),
     ('v2: group flux, to 3 r_in', 'mosaic_halostpsf2_overlap'),
     ('v4: halo-free STPSF core', 'mosaic_halostpsf4_overlap'),
     ('v4, overlap-gain', 'mosaic_halostpsf4_overlap-gain')]
ims = {}
for t, d in R:
    h = fits.open(f'{B}/{d}/filter_F106_n12/filter_F106_n12_bin1.fits'); im = h[0].data.astype(float)
    x, y = WCS(h[0].header).all_world2pix(316.234, 43.926, 0); ims[t] = (im, int(x), int(y))
fig, axs = plt.subplots(2, 6, figsize=(25, 9))
for row, half in zip(axs, (900, 300)):
    for ax, (t, _) in zip(row, R):
        im, x, y = ims[t]; c = im[y - half:y + half, x - half:x + half]
        ax.imshow(np.arcsinh((c - 0.52) / 1.0), origin='lower', cmap='gray', vmin=0, vmax=np.arcsinh(3000))
        ax.set_title(f'{t}\n({2 * half * 0.11:.0f}″)'); ax.set_xticks([]); ax.set_yticks([])
fig.suptitle('1089 EP9 P2 F106 bright star, --sky overlap (asinh, same stretch; core = model, display only)')
fig.tight_layout(); fig.savefig('notes/figures/halo1089/practice_stpsf_v4_zoom.png', dpi=100)
fig, ax = plt.subplots(figsize=(7, 5)); edges = np.unique(np.round(np.logspace(0, np.log10(1500), 60)))
out = {}
for t, _ in R:
    im, x, y = ims[t]; half = 1500; c = im[y - half:y + half, x - half:x + half]
    yy, xx = np.mgrid[-half:half, -half:half]; r = np.hypot(xx, yy)
    med = [np.nanmedian(c[(r >= a) & (r < b)]) - 0.52 for a, b in zip(edges[:-1], edges[1:])]
    rc = 0.5 * (edges[:-1] + edges[1:]) * 0.11; out[t] = (rc, np.array(med))
    ax.plot(rc, np.abs(med), label=t)
ax.set_xscale('log'); ax.set_yscale('log'); ax.set_xlabel('radius (″)'); ax.set_ylabel('|ring median − sky| (MJy/sr)')
ax.legend(fontsize=8); ax.set_title('F106 bright star, azimuthal median'); fig.tight_layout()
fig.savefig('notes/figures/halo1089/practice_stpsf_v4_profile.png', dpi=110)
for t in out:
    rc, m = out[t]; print(t, ' '.join(f'{rr:.0f}″:{mm:.3g}' for rr, mm in zip(rc[::6], m[::6])))
