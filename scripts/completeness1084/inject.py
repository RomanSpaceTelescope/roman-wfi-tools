"""Injection-recovery completeness for the PID 1084 F158 detection (roman-phot --mosaic-dir).

Builds a fake mosaic folder RUN/filter_F158_n213/ whose tiles/ are symlinks to the real tiles, except the chosen tiles,
which are copies with artificial sources added to the science plane (ERR, NEXP untouched). Fakes:
  * points  : the stellar ePSF P0 of F158 (cell 261p72x37y67, 21x21 native px), scaled so its r<=10 px sum = F·EE(1.1"),
              F = total flux (STPSF EE from stpsf_ee.json), shifted to a random sub-pixel position;
  * galaxies: Sérsic n = 1 (70 %) or 4 (30 %), intrinsic r_e log-normal, median 0.20" at F158 = 24 shrinking 0.02"/mag,
              0.2 dex scatter, axis ratio U(0.3, 1), random angle, rendered 5x oversampled and convolved with P0.
Magnitudes uniform in 21-30 (total AB). Positions: random, at least 150 px inside the tile (roman-phot pads tiles with 128 px
of their neighbours, which carry no fakes), NEXP > 0, >= 12 px from every real detection and >= 25 px from other fakes, so a
detection within 2 px of a fake is that fake.
Usage: python inject.py MOSAIC_ROOT CATALOG.parquet EPSF_DIR RUN_DIR --tiles x07y10,... --seed S --n 500"""
import os, sys, json, argparse, numpy as np, pandas as pd
from astropy.io import fits
from scipy import ndimage as ndi
from scipy.signal import fftconvolve
from scipy.spatial import cKDTree
from scipy.special import gammaincinv

ap = argparse.ArgumentParser()
for k in ('mosaic_root', 'catalog', 'epsf_dir', 'run'):
    ap.add_argument(k)
ap.add_argument('--tiles', required=True); ap.add_argument('--seed', type=int, default=1)
ap.add_argument('--n', type=int, default=500); ap.add_argument('--fpoint', type=float, default=0.5)
a = ap.parse_args()
rng = np.random.default_rng(a.seed)
LAB = 'filter_F158_n213'; src = f'{a.mosaic_root}/{LAB}'; dst = f'{a.run}/{LAB}'
os.makedirs(f'{dst}/tiles', exist_ok=True)
for f in os.listdir(src):                                   # top-level csv etc.
    if f != 'tiles' and not os.path.exists(f'{dst}/{f}'):
        os.symlink(f'{src}/{f}', f'{dst}/{f}')
want = a.tiles.split(',')
P = np.load(f'{a.epsf_dir}/epsf_261p72x37y67_F158.npz')['P0'].astype(float)
yy, xx = np.mgrid[-10:11, -10:11]; P /= P[np.hypot(xx, yy) <= 10].sum()   # r<=10 px sum = 1
EE11 = json.load(open(f'{a.epsf_dir}/stpsf_ee.json'))['F158']['EE_1.1']
det = pd.read_parquet(a.catalog, columns=['x_mosaic', 'y_mosaic'])
tree = cKDTree(det[['x_mosaic', 'y_mosaic']].values)
PIX = 0.11


def sersic_stamp(re_px, n, q, th, sub=5, half=None):
    half = half or int(min(max(8 * re_px, 12), 60))
    g = (np.arange(-half * sub, (half + 1) * sub) + 0.5 - sub / 2) / sub     # pixel-centred subgrid
    X, Y = np.meshgrid(g, g)
    xr = X * np.cos(th) + Y * np.sin(th); yr = -X * np.sin(th) + Y * np.cos(th)
    r = np.hypot(xr, yr / q); b = gammaincinv(2 * n, 0.5)
    I = np.exp(-b * ((r / re_px) ** (1 / n) - 1))
    I = I.reshape(2 * half + 1, sub, 2 * half + 1, sub).sum((1, 3))
    return I / I.sum()


rows = []
for path in sorted(os.listdir(f'{src}/tiles')):
    t = path.rsplit('_', 1)[1][:-5]
    out = f'{dst}/tiles/{path}'
    if os.path.lexists(out):
        os.remove(out)
    if t not in want:
        os.symlink(f'{src}/tiles/{path}', out); continue
    h = fits.open(f'{src}/tiles/{path}')
    hdr = h[0].header; x0, y0 = hdr['MOSX0'], hdr['MOSY0']
    data = h[0].data.astype(np.float32); nexp = h['NEXP'].data
    to_ujy = 1e12 * (PIX / 206264.806) ** 2               # MJy/sr → µJy per pixel (0.11" grid)
    ny, nx = data.shape; placed = []
    tries = 0
    while len(placed) < a.n and tries < 200 * a.n:
        tries += 1
        x = rng.uniform(150, nx - 150); y = rng.uniform(150, ny - 150)
        if nexp[int(y), int(x)] <= 0 or not np.isfinite(data[int(y), int(x)]):
            continue
        if tree.query([x + x0, y + y0])[0] < 12:
            continue
        if placed and min(np.hypot(x - p[0], y - p[1]) for p in placed) < 25:
            continue
        placed.append((x, y))
    for (x, y) in placed:
        mag = rng.uniform(21, 30); F = 10 ** (-0.4 * (mag - 23.9))          # µJy total
        kind = 'point' if rng.random() < a.fpoint else 'galaxy'
        ix, iy = int(round(x)), int(round(y)); dx, dy = x - ix, y - iy
        if kind == 'point':
            S = ndi.shift(P, (dy, dx), order=3, mode='constant') * F * EE11
            re = n = q = th = np.nan
        else:
            n = 1.0 if rng.random() < 0.7 else 4.0
            re = 10 ** (np.log10(0.20 - 0.02 * (mag - 24)) + 0.2 * rng.standard_normal()) / PIX
            re = float(np.clip(re, 0.3, 20)); q = rng.uniform(0.3, 1); th = rng.uniform(0, np.pi)
            G = sersic_stamp(re, n, q, th)
            G = ndi.shift(G, (dy, dx), order=1, mode='constant')
            S = fftconvolve(G, P, mode='same')
            S *= F * EE11 / S.sum()      # like the points: light beyond the 1.1" PSF stamp (1 - EE11) not rendered
        hs = S.shape[0] // 2
        sl = (slice(iy - hs, iy + hs + 1), slice(ix - hs, ix + hs + 1))
        data[sl] += (S / to_ujy).astype(np.float32)
        rows.append(dict(tile=t, x=x, y=y, x_mosaic=x + x0, y_mosaic=y + y0, mag_in=mag, kind=kind, re_px=re,
                         n_sersic=n, q=q, theta=th, nexp=int(nexp[iy, ix])))
    h[0].data = data
    h.writeto(out, overwrite=True); h.close()
    print(t, len(placed), 'fakes', flush=True)
pd.DataFrame(rows).to_csv(f'{a.run}/truth.csv', index=False)
