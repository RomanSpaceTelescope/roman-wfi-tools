"""5σ depth (v2 maps, bin8) inside the two Pixel Clarity cutout boxes, satjump mosaics."""
import numpy as np, pandas as pd
from astropy.io import fits; from astropy.wcs import WCS
M = 's3-nexus/01084/mosaics_full_satjump_20261212/depth_v2/'
BOX = {'Cutout 1': (15 * 17.680444, 15 * 17.664519, 73.080916, 73.148747),
       'Cutout 2': (15 * 17.570630, 15 * 17.555584, 72.936806, 73.001356)}
rows = []
for f in ['F087', 'F106', 'F129', 'F158', 'F184']:
    h = fits.open(f'{M}depth5_{f}_bin8.fits')[0]; w = WCS(h.header); d = h.data
    yy, xx = np.indices(d.shape)
    for k, (r0, r1, d0, d1) in BOX.items():
        r0, r1 = min(r0, r1), max(r0, r1)
        x, y = w.wcs_world2pix([r0, r1, r0, r1], [d0, d0, d1, d1], 0)
        sl = (slice(max(int(y.min()), 0), int(y.max()) + 1), slice(max(int(x.min()), 0), int(x.max()) + 1))
        ra, de = w.wcs_pix2world(xx[sl], yy[sl], 0); v = d[sl]
        m = (ra > r0) & (ra < r1) & (de > d0) & (de < d1) & np.isfinite(v)
        v = v[m]
        rows.append(dict(filter=f, box=k, npix=v.size, depth5_median=np.median(v) if v.size else np.nan,
                         p16=np.percentile(v, 16) if v.size else np.nan, p84=np.percentile(v, 84) if v.size else np.nan))
r = pd.DataFrame(rows); r.to_csv('s3-nexus/01084/mosaics_full_satjump_20261212/filter_F158_n213/cutout_depth_pcpatches.csv', index=False)
print(r.to_string())
