"""Negative-image mosaic folder for the false-detection test: the chosen F158 tiles are copied with data -> 2·sky − data
(sky = the tile's clipped median), so real sources become holes and every positive detection is noise or an artefact
(the per-pixel noise is unchanged, the sky level is kept). Other tiles are symlinks (roman-phot pads tiles with them; only
detections > 150 px inside a negated tile are counted).
Usage: python make_neg.py MOSAIC_ROOT RUN_DIR --tiles a,b,c"""
import os, sys, argparse, numpy as np
from astropy.io import fits
ap = argparse.ArgumentParser(); ap.add_argument('mosaic_root'); ap.add_argument('run'); ap.add_argument('--tiles', required=True)
a = ap.parse_args(); LAB = 'filter_F158_n213'; src = f'{a.mosaic_root}/{LAB}'; dst = f'{a.run}/{LAB}'
os.makedirs(f'{dst}/tiles', exist_ok=True); want = a.tiles.split(',')
for f in os.listdir(src):
    if f != 'tiles' and not os.path.lexists(f'{dst}/{f}'):
        os.symlink(f'{src}/{f}', f'{dst}/{f}')
for p in sorted(os.listdir(f'{src}/tiles')):
    t = p.rsplit('_', 1)[1][:-5]; out = f'{dst}/tiles/{p}'
    if os.path.lexists(out):
        os.remove(out)
    if t not in want:
        os.symlink(f'{src}/tiles/{p}', out); continue
    h = fits.open(f'{src}/tiles/{p}'); d = h[0].data.astype(np.float32)
    v = d[(h['NEXP'].data > 0) & np.isfinite(d)][::7]
    for _ in range(5):
        m, s = np.median(v), 1.4826 * np.median(np.abs(v - np.median(v))); v = v[np.abs(v - m) < 3 * s]
    h[0].data = (2 * np.median(v) - d).astype(np.float32); h.writeto(out, overwrite=True); h.close(); print(t, flush=True)
