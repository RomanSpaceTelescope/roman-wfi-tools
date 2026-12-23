"""Paper figure: PID 1084 area (deg^2) reaching 5σ point-source depth >= m, all five filters.
usage: python fig_depth_area.py DEPTH_DIR OUT_STEM [PSF_DEPTH_DIR]
With PSF_DEPTH_DIR: PSF-fit depth maps drawn dashed (aperture solid); CSV gets a 'kind' column.
DEPTH_DIR holds depth5_<F>_bin8.fits from scripts/depth1084/depth_contours_t.py (exposure-time noise model)."""
import sys, glob, csv
import numpy as np
import matplotlib; matplotlib.use('Agg'); import matplotlib.pyplot as plt
from astropy.io import fits
from astropy.wcs import WCS
plt.rcParams.update({'font.family': 'serif', 'mathtext.fontset': 'dejavuserif', 'font.size': 9})
d, out = sys.argv[1], sys.argv[2]; dp = sys.argv[3] if len(sys.argv) > 3 else None
COL = {'F087': '#3b4cc0', 'F106': '#2a9df4', 'F129': '#2ca02c', 'F158': '#ff7f0e', 'F184': '#c0392b'}
fig, ax = plt.subplots(figsize=(3.5, 2.8))
grid = np.arange(24.0, 29.6, 0.01); rows = []; LV = (26, 26.5, 27, 27.5, 28, 28.5, 29)
for F, c in COL.items():
    for kind, dd, ls in (("aperture", d, "-"), ("psf", dp, "--")):
        if dd is None: continue
        fn = glob.glob(f'{dd}/depth5_{F}_bin*.fits')[0]
        D = fits.getdata(fn).astype(float); w = WCS(fits.getheader(fn)).celestial
        pa = (abs(w.proj_plane_pixel_scales()[0].to_value('deg'))) ** 2
        v = np.sort(D[np.isfinite(D)])
        area = (len(v) - np.searchsorted(v, grid)) * pa
        ax.plot(grid, area, ls, c=c, lw=1.4 if ls == "-" else 1.1, label=F if ls == "-" else None)
        rows.append([F, kind] + [f'{(v >= m).sum() * pa:.3f}' for m in LV] + [f'{v.max():.2f}'])
if dp: ax.plot([], [], 'k-', lw=1.2, label='aperture'); ax.plot([], [], 'k--', lw=1.1, label='PSF fit')
ax.set_yscale('log'); ax.set_ylim(0.01, 3); ax.set_xlim(25.5, 29.4 if dp else 28.3)
ax.set_xlabel(r'5$\sigma$ point-source depth $m_5$ (AB)'); ax.set_ylabel(r'area with depth $\geq m_5$ (deg$^2$)')
ax.grid(alpha=.3, which='both', lw=.4); ax.legend(frameon=False, fontsize=7, loc='lower left', ncol=2)
fig.tight_layout()
for e in ('pdf', 'png'): fig.savefig(f'{out}.{e}', dpi=200)
with open(f'{out}.csv', 'w') as f:
    wr = csv.writer(f); wr.writerow(['filter', 'kind'] + [f'A_ge{m:g}' for m in LV] + ['max_depth']); wr.writerows(rows)
for r in rows: print(*r)
