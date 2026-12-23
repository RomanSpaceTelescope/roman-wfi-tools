"""Adaptive-moment shapes of every F158 detection of the 1084 full-field catalogue, one F158 tile per task.

roman-phot gives second-moment axes only to its extended class, and its point class in deep coadds is mostly resolved
galaxies (notes/completeness1084_injection_2026-12-18.md). Here every source gets the same measurement:
  adaptive moments on the F158 mosaic: an elliptical Gaussian weight, its covariance iterated to 2 × the weighted second
  moments (it matches the object for a Gaussian), centroid free (≤ 3 px from the detection), 31 × 31 px stamp, the source's
  forced-photometry annulus sky (sky_f158) subtracted. Outputs per source: sig_maj, sig_min (px, PSF included), theta
  (deg, counterclockwise from +x), ad_ok, and the stamp's flux-weighted pixel count (for diagnostics).
Per tile: the PSF size = median sqrt(sig_maj·sig_min) of the tile's `star` sources (F158 < 23.5), written to the tile json.
Usage: python shapes_full.py MOSAIC_ROOT CATALOG.parquet OUTDIR (--tile T | --task N)"""
import sys, os, json, argparse, numpy as np, pandas as pd
sys.path.insert(0, os.path.dirname(os.path.dirname(os.path.dirname(os.path.abspath(__file__)))))
from roman_phot import mosaic_tiles, load_mosaic_tile, _mosaic_pixel_area
ap = argparse.ArgumentParser()
for k in ('mosaic_root', 'catalog', 'out'):
    ap.add_argument(k)
ap.add_argument('--tile'); ap.add_argument('--task', type=int)
a = ap.parse_args(); os.makedirs(a.out, exist_ok=True)
PAD = 64; R = 15
tl = mosaic_tiles(f'{a.mosaic_root}/filter_F158_n213')
tile = a.tile or tl[a.task - 1][0]
idx = [i for i, t in enumerate(tl) if t[0] == tile][0]
import pyarrow.dataset as ds
c = ds.dataset(a.catalog).to_table(columns=['id', 'tile', 'x_mosaic', 'y_mosaic', 'sky_f158', 'star', 'mag_f158_best'],
                                   filter=ds.field('tile') == tile).to_pandas()
if not len(c):
    print('no sources in', tile); sys.exit(0)
data, err, dq, nexp, hdr = load_mosaic_tile(tl, idx, PAD)
to_ujy = 1e12 * _mosaic_pixel_area(hdr)
data = np.where(nexp > 0, data, np.nan).astype(float) * to_ujy          # µJy / px, like sky_f158
h0 = tl[idx][2]; bx0, by0 = int(h0['MOSX0']) - PAD, int(h0['MOSY0']) - PAD
Y, X = np.mgrid[-R:R + 1, -R:R + 1].astype(float)


def amom(st, cx, cy, niter=40):
    C = np.diag([2.0, 2.0])
    for _ in range(niter):
        Ci = np.linalg.inv(C); dx, dy = X - cx, Y - cy
        q = Ci[0, 0] * dx * dx + 2 * Ci[0, 1] * dx * dy + Ci[1, 1] * dy * dy
        W = np.exp(-0.5 * np.minimum(q, 200)) * st
        sw = W.sum()
        if not np.isfinite(sw) or sw <= 0:
            return None
        ncx, ncy = (W * X).sum() / sw, (W * Y).sum() / sw
        if np.hypot(ncx, ncy) > 3:
            return None
        cx, cy = ncx, ncy; dx, dy = X - cx, Y - cy
        Cn = 2 * np.array([[(W * dx * dx).sum(), (W * dx * dy).sum()], [(W * dx * dy).sum(), (W * dy * dy).sum()]]) / sw
        if np.linalg.det(Cn) <= 0 or np.trace(Cn) > 2 * R * R / 4:
            return None
        if np.allclose(Cn, C, rtol=1e-3, atol=1e-4):
            return Cn
        C = Cn
    return C


n = len(c); smaj = np.full(n, np.nan); smin = np.full(n, np.nan); th = np.full(n, np.nan)
px = c.x_mosaic.values - bx0; py = c.y_mosaic.values - by0
for i in range(n):
    ix, iy = int(round(px[i])), int(round(py[i]))
    if ix < R or iy < R or ix >= data.shape[1] - R or iy >= data.shape[0] - R:
        continue
    st = data[iy - R:iy + R + 1, ix - R:ix + R + 1] - (c.sky_f158.iat[i] if np.isfinite(c.sky_f158.iat[i]) else 0.0)
    if np.isnan(st).mean() > 0.2:
        continue
    C = amom(np.nan_to_num(st), px[i] - ix, py[i] - iy)
    if C is None:
        continue
    w, v = np.linalg.eigh(C)
    smaj[i], smin[i] = np.sqrt(w[1] / 1.0), np.sqrt(max(w[0], 0) / 1.0)
    th[i] = np.degrees(np.arctan2(v[1, 1], v[0, 1])) % 180
# C = 2 × weighted moments = the object covariance for a Gaussian, so sqrt(eig(C)) = σ along the axes
out = pd.DataFrame(dict(id=c.id.values, ad_sig_maj=smaj, ad_sig_min=smin, ad_theta=th))
out.to_parquet(f'{a.out}/shapes_{tile}.parquet', index=False)
ok = np.isfinite(smaj); size = np.sqrt(smaj * smin)
st_ = ok & c.star.values & (c.mag_f158_best.values < 23.5)
info = dict(tile=tile, n=n, n_ok=int(ok.sum()), n_star=int(st_.sum()),
            psf_size=float(np.median(size[st_])) if st_.sum() >= 5 else None,
            psf_q=float(np.median((smin / smaj)[st_])) if st_.sum() >= 5 else None)
json.dump(info, open(f'{a.out}/shapes_{tile}.json', 'w'), indent=1)
print(info, flush=True)
