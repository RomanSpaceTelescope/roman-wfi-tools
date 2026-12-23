#!/usr/bin/env python
"""F158 coverage outline (exposure time > 0) of the 1084 full mosaic -> npz of RA/Dec polygons for the sky-plot figure.
usage: f158_outline.py exptime_filter_F158_n213_bin8.fits out.npz [block=4]"""
import sys, numpy as np
from astropy.io import fits
from astropy.wcs import WCS
from scipy import ndimage as ndi
import matplotlib; matplotlib.use("Agg")
import matplotlib.pyplot as plt
src, out = sys.argv[1], sys.argv[2]
blk = int(sys.argv[3]) if len(sys.argv) > 3 else 4
h = fits.open(src)[0]; w = WCS(h.header)
d = np.nan_to_num(h.data, nan=0) > 0
ny, nx = d.shape; ny -= ny % blk; nx -= nx % blk
c = d[:ny, :nx].reshape(ny // blk, blk, nx // blk, blk).mean((1, 3)) > 0.3
c = ndi.binary_closing(c, iterations=3)
c = ndi.binary_fill_holes(np.pad(c, 1))[1:-1, 1:-1]
fig = plt.figure(); cs = plt.contour(c.astype(float), levels=[0.5]); plt.close(fig)
segs = [s for s in cs.allsegs[0] if len(s) > 30]
res = {}
for i, s in enumerate(segs):
    x = (s[:, 0] * blk + (blk - 1) / 2) + 1; y = (s[:, 1] * blk + (blk - 1) / 2) + 1
    ra, dec = w.wcs_pix2world(x, y, 1)
    res[f"ra{i}"] = ra % 360; res[f"dec{i}"] = dec
np.savez(out, n=len(segs), **res)
print(len(segs), "polygons; area deg2 ~", c.sum() * (blk * 8 * 0.11 / 3600) ** 2)
