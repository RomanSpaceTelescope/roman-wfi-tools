"""Large-scale background maps of the five 1089 EP9 P1 mosaics from the bin-8 FITS:
bin 32 (nanmedian, sources drop out), median filter 15 px (~480 native px), one panel per filter."""
import sys, numpy as np, matplotlib; matplotlib.use('Agg')
import matplotlib.pyplot as plt
from astropy.io import fits
from scipy import ndimage as ndi
plt.rcParams['font.family'] = 'serif'
D = sys.argv[1]; out = sys.argv[2]
F = ['F062', 'F087', 'F106', 'F158', 'F184']
fig, ax = plt.subplots(2, 3, figsize=(15, 8)); ax = ax.ravel()
for a, f in zip(ax, F):
    s = fits.getdata(f'{D}/filter_{f}_n04/filter_{f}_n04_bin8.fits').astype(np.float32)
    ny, nx = (s.shape[0]//4)*4, (s.shape[1]//4)*4
    b = np.nanmedian(s[:ny, :nx].reshape(ny//4, 4, nx//4, 4), axis=(1, 3))
    m = np.isfinite(b); fill = np.where(m, b, np.nanmedian(b))
    bg = ndi.median_filter(fill, size=15); bg[~m] = np.nan
    lo, hi = np.nanpercentile(bg, [2, 98])
    im = a.imshow(bg, origin='lower', vmin=lo, vmax=hi, cmap='viridis')
    a.set_title(f'{f}: {hi-lo:.3g} MJy/sr (2-98%)'); a.set_xticks([]); a.set_yticks([])
    plt.colorbar(im, ax=a, fraction=.04)
ax[-1].axis('off'); fig.suptitle('1089 EP9 P1: large-scale background (bin 32, median filter 15)')
fig.tight_layout(); fig.savefig(out, dpi=110); print(out)
