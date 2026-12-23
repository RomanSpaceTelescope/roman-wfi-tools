"""Per filter and run: tiles around a sky position, fraction of NaN / zero-weight pixels
in a box, plus a 4-panel cutout per run (bin 8). Usage: check_tiles.py RA DEC HALF_ARCSEC OUTPNG"""
import sys, glob, os, numpy as np
from astropy.io import fits
from astropy.wcs import WCS
import matplotlib; matplotlib.use('Agg'); import matplotlib.pyplot as plt
plt.rcParams['font.family'] = 'serif'
ra, dec, half, out = float(sys.argv[1]), float(sys.argv[2]), float(sys.argv[3]), sys.argv[4]
base = 's3-nexus/01089/mosaics'
runs = ['ep9_pass2_full_gain', 'ep9_pass2_full_v5']
filts = ['F062', 'F106', 'F184', 'F213']
B = 8
fig, ax = plt.subplots(2, 4, figsize=(16, 8.5))
for i, r in enumerate(runs):
    for j, f in enumerate(filts):
        tiles = sorted(glob.glob(f'{base}/{r}/filter_{f}_n84/tiles/*.fits'))
        hit = []
        for t in tiles:
            h = fits.getheader(t, 1) if fits.getheader(t).get('NAXIS', 0) == 0 else fits.getheader(t)
            w = WCS(h); nx, ny = h['NAXIS1'], h['NAXIS2']
            x, y = w.world_to_pixel_values(ra, dec)
            hp = half / 0.1006
            if x + hp > 0 and x - hp < nx and y + hp > 0 and y - hp < ny:
                hit.append((t, x, y, hp))
        # assemble on the frame of the first tile (tiles share one TAN grid)
        hp = half / 0.1006; n = int(2 * hp) // B * B
        img = np.full((n, n), np.nan, np.float32)
        for t, x, y, _ in hit:
            with fits.open(t, memmap=True) as hl:
                d = hl[0].data if hl[0].data is not None else hl[1].data
                x0, y0 = int(round(x - hp)), int(round(y - hp))
                xs, ys = max(0, x0), max(0, y0)
                xe, ye = min(d.shape[1], x0 + n), min(d.shape[0], y0 + n)
                if xe > xs and ye > ys:
                    sub = d[ys:ye, xs:xe]
                    tgt = img[ys - y0:ye - y0, xs - x0:xe - x0]
                    m = np.isfinite(sub) & ~np.isfinite(tgt)
                    tgt[m] = sub[m]
        nanf = np.mean(~np.isfinite(img))
        bimg = np.nanmean(img.reshape(n // B, B, n // B, B), axis=(1, 3))
        med = np.nanmedian(bimg)
        print(f'{r:22s} {f}: {len(hit)} tiles, NaN fraction in box {nanf:.3%}, median {med:.3f}')
        a = ax[i, j]
        a.imshow(np.arcsinh((bimg - med) / 0.05), origin='lower', cmap='gray', vmin=-1, vmax=6)
        a.imshow(np.where(np.isfinite(bimg), np.nan, 1), origin='lower', cmap='autumn', alpha=0.8)
        a.set_title(f'{r.replace("ep9_pass2_full_", "")}  {f}  NaN {nanf:.1%}')
        a.set_xticks([]); a.set_yticks([])
fig.suptitle(f'1089 EP9 P2 around RA {ra:.5f} Dec {dec:.5f} (±{half:.0f}″, bin {B}; red = no data)')
fig.tight_layout(); fig.savefig(out, dpi=110)
