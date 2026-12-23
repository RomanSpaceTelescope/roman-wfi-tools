"""Blue-V box: original F106 mosaic vs --outlier-reject vs --clean-mask (WFI10 F106 badmap).
Band (for the numbers) = pixels the outlier test changed (|diff| > 0), closed by 6 px, as in the earlier test;
ring = 10-40 px around it. Prints mean excess and >5 sigma fractions; writes stamps."""
import sys, numpy as np, matplotlib; matplotlib.use('Agg'); import matplotlib.pyplot as plt
from astropy.io import fits; from astropy.wcs import WCS; from scipy import ndimage
plt.rcParams['font.family'] = 'serif'
orig, outl, mask, mask13, out = sys.argv[1:6]
def load(p): h = fits.open(p, memmap=True)[0]; return h.data, WCS(h.header)
do, wo = load(orig); d1, w1 = load(outl); d2, w2 = load(mask); d3, _ = load(mask13)
# same grid: offset of the cut-outs inside the full mosaic from the reference pixel
x0, y0 = [int(round(v)) for v in wo.wcs.crpix - w1.wcs.crpix]
ny, nx = d1.shape; a0 = np.array(do[y0:y0 + ny, x0:x0 + nx], float)
assert np.allclose(w2.wcs.crpix, w1.wcs.crpix)
ims = {'original': a0, '--outlier-reject': np.array(d1, float), 'mask: all F106 (min of 24)': np.array(d2, float), 'mask: plan 13 visit 001 (min of 3)': np.array(d3, float)}
fin = np.all([np.isfinite(v) for v in ims.values()], axis=0)
band = ndimage.binary_closing(fin & (np.abs(a0 - ims['--outlier-reject']) > 0), iterations=6) & fin
ring = ndimage.binary_dilation(band, iterations=40) & ~ndimage.binary_dilation(band, iterations=10) & fin
yy, xx = np.nonzero(band); cy, cx = int(np.median(yy)), int(np.median(xx))
fig, ax = plt.subplots(1, 4, figsize=(21, 5.8))
for a, (k, v) in zip(ax, ims.items()):
    sky = np.nanmedian(v[ring]); s = 1.4826 * np.nanmedian(np.abs(v[ring] - sky))
    e = v - sky; m = np.nanmean(e[band])
    f5b, f5r = 100 * np.mean(e[band] > 5 * s), 100 * np.mean(e[ring] > 5 * s)
    print(f'{k:30s} mean excess {m:.4f} ({m / s:.2f} sigma_px)  >5s band {f5b:.1f} %  ring {f5r:.1f} %')
    sl = np.s_[max(cy - 700, 0):cy + 700, max(cx - 700, 0):cx + 700]
    a.imshow(ndimage.gaussian_filter(np.nan_to_num(e[sl]), 3), origin='lower', cmap='gray', vmin=-0.3 * s, vmax=1.5 * s)
    a.set_title(f'{k}\nband excess {m / s:.2f} σ, >5σ {f5b:.1f} % (ring {f5r:.1f} %)', fontsize=11); a.set_xticks([]); a.set_yticks([])
fig.suptitle('1084 F106, WFI10 corner band (smoothed σ = 3 px, same stretch in σ units)')
fig.tight_layout(); fig.savefig(out, dpi=110)
