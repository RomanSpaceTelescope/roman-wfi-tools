"""Per-band (forced-photometry) completeness for the 1084 F158-selected catalogue.

The catalogue measures F087/F106/F129/F184 at the F158 positions, so the completeness of band X is
P(S/N_X > k | F158-detected, m_X). For an existing F158 injection run (RUN/truth.csv, the F158 fakes and their detection),
this script adds a fake at each F158 fake position in band X, same kind / shape, the band's stellar ePSF, and an
independent magnitude m_X ~ U(21, 30). Writes OUT/filter_X/tiles (injected copies of the truth tiles, symlinks for the rest)
and OUT/truth_X.csv. Forced photometry then runs with F158 = RUN's injected F158 and its detection catalogue.
Usage: python inject_band.py MOSAIC_ROOT EPSF_DIR RUN OUT --band F106 --seed S"""
import os, json, argparse, numpy as np, pandas as pd
from astropy.io import fits
from scipy import ndimage as ndi
from scipy.signal import fftconvolve
from scipy.special import gammaincinv

ap = argparse.ArgumentParser()
for k in ('mosaic_root', 'epsf_dir', 'run', 'out'):
    ap.add_argument(k)
ap.add_argument('--band', required=True); ap.add_argument('--seed', type=int, default=11)
a = ap.parse_args()
LABS = {'F087': 'filter_F087_n12', 'F106': 'filter_F106_n24', 'F129': 'filter_F129_n48', 'F184': 'filter_F184_n108'}
CELL = {'F087': '261p72x38y70'}
B = a.band; LAB = LABS[B]; rng = np.random.default_rng(a.seed + 100 * list(LABS).index(B))
src = f'{a.mosaic_root}/{LAB}'; dst = f'{a.out}/{LAB}'; os.makedirs(f'{dst}/tiles', exist_ok=True)
for f in os.listdir(src):
    if f != 'tiles' and not os.path.lexists(f'{dst}/{f}'):
        os.symlink(f'{src}/{f}', f'{dst}/{f}')
P = np.load(f'{a.epsf_dir}/epsf_{CELL.get(B, "261p72x37y67")}_{B}.npz')['P0'].astype(float)
h_ = P.shape[0] // 2; yy, xx = np.mgrid[-h_:h_ + 1, -h_:h_ + 1]; P /= P[np.hypot(xx, yy) <= 10].sum()
EE11 = json.load(open(f'{a.epsf_dir}/stpsf_ee.json'))[B]['EE_1.1']
tr = pd.read_csv(f'{a.run}/truth.csv')
PIX = 0.11; to_ujy = 1e12 * (PIX / 206264.806) ** 2


def sersic_stamp(re_px, n, q, th, sub=5):
    half = int(min(max(8 * re_px, 12), 60))
    g = (np.arange(-half * sub, (half + 1) * sub) + 0.5 - sub / 2) / sub
    X, Y = np.meshgrid(g, g)
    xr = X * np.cos(th) + Y * np.sin(th); yr = -X * np.sin(th) + Y * np.cos(th)
    r = np.hypot(xr, yr / q); b = gammaincinv(2 * n, 0.5)
    I = np.exp(-b * ((r / re_px) ** (1 / n) - 1)).reshape(2 * half + 1, sub, 2 * half + 1, sub).sum((1, 3))
    return I / I.sum()


rows = []
for path in sorted(os.listdir(f'{src}/tiles')):
    t = path.rsplit('_', 1)[1][:-5]; out = f'{dst}/tiles/{path}'
    if os.path.lexists(out):
        os.remove(out)
    g = tr[tr.tile == t]
    if not len(g):
        os.symlink(f'{src}/tiles/{path}', out); continue
    h = fits.open(f'{src}/tiles/{path}'); hdr = h[0].header
    dx0, dy0 = hdr['MOSX0'], hdr['MOSY0']
    data = h[0].data.astype(np.float32); nexp = h['NEXP'].data; ny, nx = data.shape
    for e in g.itertuples():
        x, y = e.x_mosaic - dx0, e.y_mosaic - dy0                     # same sky position (shared grid)
        ix, iy = int(round(x)), int(round(y))
        if not (40 <= ix < nx - 40 and 40 <= iy < ny - 40) or nexp[iy, ix] <= 0:
            continue
        mag = rng.uniform(21, 30); F = 10 ** (-0.4 * (mag - 23.9))
        ddx, ddy = x - ix, y - iy
        if e.kind == 'point':
            S = ndi.shift(P, (ddy, ddx), order=3, mode='constant') * F * EE11
        else:
            G = ndi.shift(sersic_stamp(e.re_px, e.n_sersic, e.q, e.theta), (ddy, ddx), order=1, mode='constant')
            S = fftconvolve(G, P, mode='same'); S *= F * EE11 / S.sum()
        hs = S.shape[0] // 2
        data[iy - hs:iy + hs + 1, ix - hs:ix + hs + 1] += (S / to_ujy).astype(np.float32)
        rows.append(dict(tile=t, x_mosaic=e.x_mosaic, y_mosaic=e.y_mosaic, kind=e.kind, mag_in_f158=e.mag_in,
                         band=B, mag_in=mag, nexp=int(nexp[iy, ix])))
    h[0].data = data; h.writeto(out, overwrite=True); h.close()
    print(B, t, (pd.DataFrame(rows).tile == t).sum() if rows else 0, 'fakes', flush=True)
pd.DataFrame(rows).to_csv(f'{a.out}/truth_{B}.csv', index=False)
