#!/usr/bin/env python
"""Deep-field outline (F158 aperture m5 >= 27.5 mask, tab_depth_deepfield.py) -> npz of RA/Dec polygons + area + centre.
usage: deepfield_outline.py deepfield_mask_F158ap_ge27.5.fits out.npz"""
import sys, numpy as np
from astropy.io import fits
from astropy.wcs import WCS
import matplotlib; matplotlib.use("Agg"); import matplotlib.pyplot as plt
h = fits.open(sys.argv[1])[0]; w = WCS(h.header); m = h.data > 0
fig = plt.figure(); cs = plt.contour(m.astype(float), levels=[0.5]); plt.close(fig)
segs = [s for s in cs.allsegs[0] if len(s) > 30]
res = {}
for i, s in enumerate(segs):
    ra, dec = w.wcs_pix2world(s[:, 0] + 1, s[:, 1] + 1, 1); res[f"ra{i}"] = ra % 360; res[f"dec{i}"] = dec
yy, xx = np.nonzero(m); cra, cdec = w.wcs_pix2world([xx.mean() + 1], [yy.mean() + 1], 1)
area = m.sum() * (8 * 0.11 / 3600) ** 2
np.savez(sys.argv[2], n=len(segs), area_deg2=area, cra=cra[0] % 360, cdec=cdec[0], **res)
print(len(segs), "polygons (n pts:", [len(s) for s in segs], ") area deg2", round(area, 3), "centre", cra[0], cdec[0])
