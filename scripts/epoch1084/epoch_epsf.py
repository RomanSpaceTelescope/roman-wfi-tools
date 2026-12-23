"""PID 1084: one stellar ePSF per epoch (plan) and filter, measured on that epoch's own mosaic tiles.

Why: the forced PSF fit of every epoch uses ONE deep ePSF per band (forced_full.py, `epsf_<cell>_<band>.npz`), but the PSF core
changes by up to 9 % between plans (notes/epsf_per_epoch_1084_2026-12-14.md) and the PSF-fit repeatability is 13-17 mmag against
9-10 mmag for apertures (notes/errors1084_catalogs_2026-12-21.md §7). A per-epoch ePSF removes the one-PSF mismatch.

Recipe = scripts/depth1084_stack/compare_cell.py `epsf`, with the star list from the deep v2 catalogue:
  stars  : class_v2 == 'star', flag == 0, band mag 19.5-22.5, no catalogue source within 2" brighter than (star + 3 mag),
           in the first NT tiles of the epoch (most central), concentration f(0.33")/f(1.1") within 0.08 of STPSF
  stamp  : 41x41 px (0.11"), centroid on the flux-weighted peak, cubic shift to the pixel centre, minus the median of the
           1.65-2.2" annulus, normalised to its r <= 10 px (1.1") sum; ePSF = median of the stamps (21x21 kept)
Output : OUT/plan<NN>/epsf/epsf_<cell>_<BAND>.npz (P0, nstar), stpsf_ee.json (symlink), and OUT/epoch_epsf_plan<NN>.csv:
         per (plan, band): nstar, EE(0.33"), EE(0.55"), EE50 radius (px), FWHM(") and the ratios to the deep ePSF.

python -I epoch_epsf.py EPOCH_ROOT DEEP_V2 DEEP_EPSF_DIR OUT [--tiles 12] [--plans 2,3,...]
"""
import sys, os, glob, json, re, argparse, numpy as np, pandas as pd
from scipy import ndimage as ndi
from scipy.spatial import cKDTree
sys.path.insert(0, os.path.dirname(os.path.dirname(os.path.dirname(os.path.abspath(__file__)))))
from roman_phot import mosaic_tiles, load_mosaic_tile
import pyarrow.parquet as pq

ap = argparse.ArgumentParser()
for k in ('epoch_root', 'deep_v2', 'deep_epsf', 'out'):
    ap.add_argument(k)
ap.add_argument('--tiles', type=int, default=12); ap.add_argument('--plans')
a = ap.parse_args()
SC = 0.11; H = 10; H2 = 20; PAD = 64; CELL = {'F087': '261p72x38y70'}
nmad = lambda v: 1.4826 * np.nanmedian(np.abs(v - np.nanmedian(v)))
ee_json = json.load(open(f'{a.deep_epsf}/stpsf_ee.json'))
yy, xx = np.mgrid[-H2:H2 + 1, -H2:H2 + 1]; r2 = np.hypot(xx, yy)
ann = (r2 >= 1.65 / SC) & (r2 <= H2)
rr = r2[H2 - H:H2 + H + 1, H2 - H:H2 + H + 1]


def profile(P):
    """EE(0.33"), EE(0.55"), EE50 radius [px], FWHM ["] of an ePSF normalised to r <= 10 px."""
    r = np.hypot(*np.mgrid[-H:H + 1, -H:H + 1]); o = np.argsort(r.ravel()); cs = np.cumsum(P.ravel()[o]); rs = r.ravel()[o]
    ee = lambda rad: float(P[r <= rad / SC].sum())
    r50 = float(np.interp(0.5 * P[r <= H].sum(), cs, rs))
    fwhm = 2 * np.sqrt((P >= P.max() / 2).sum() / np.pi) * SC
    return ee(0.33), ee(0.55), r50, fwhm


cat = pq.read_table(a.deep_v2, columns=['id', 'x_mosaic', 'y_mosaic', 'class_v2', 'flag', 'mag_f158_best'] +
                    [f'mag_{b}_best' for b in ('f087', 'f106', 'f129', 'f184')]).to_pandas()
tree = cKDTree(cat[['x_mosaic', 'y_mosaic']].values)
rows = []
plans = [int(p) for p in a.plans.split(',')] if a.plans else None
for pd_ in sorted(glob.glob(f'{a.epoch_root}/plan*/')):
    plan = int(re.search(r'plan(\d+)', pd_)[1])
    if plans and plan not in plans:
        continue
    for fd in sorted(glob.glob(pd_ + 'filter_F*_n*/')):
        lab = os.path.basename(fd.rstrip('/'))[len('filter_'):]; band = lab[:4]; bl = band.lower()
        tl = mosaic_tiles(fd.rstrip('/'))
        # most central tiles first (deep-field centre at the middle of the tile list)
        ix = np.array([int(t[2]['MOSX0']) for t in tl]); iy = np.array([int(t[2]['MOSY0']) for t in tl])
        order = np.argsort(np.hypot(ix - np.median(ix), iy - np.median(iy)))[:a.tiles]
        m = cat[(cat.class_v2 == 'star') & (cat.flag == 0) & cat[f'mag_{bl}_best'].between(19.5, 22.5)]
        cmin = ee_json[band]['EE_0.33'] / ee_json[band]['EE_1.1'] - 0.08
        stamps = []
        for it in order:
            x0, y0 = int(tl[it][2]['MOSX0']), int(tl[it][2]['MOSY0'])
            data, err, dq, nexp, hdr = load_mosaic_tile(tl, it, PAD)
            data = np.where(nexp > 0, data, np.nan).astype(float)
            s = m[(m.x_mosaic > x0 + 30) & (m.x_mosaic < x0 + 4096 - 30) & (m.y_mosaic > y0 + 30) & (m.y_mosaic < y0 + 4096 - 30)]
            for x, y, mg in zip(s.x_mosaic.values, s.y_mosaic.values, s[f'mag_{bl}_best'].values):
                nb = [j for j in tree.query_ball_point([x, y], 2.0 / SC) if abs(cat.x_mosaic.values[j] - x) + abs(cat.y_mosaic.values[j] - y) > 1.5]
                if any(cat[f'mag_{bl}_best'].values[j] < mg + 3 for j in nb):
                    continue
                px, py = x - (x0 - PAD), y - (y0 - PAD); ixc, iyc = int(round(px)), int(round(py))
                st = data[iyc - H2:iyc + H2 + 1, ixc - H2:ixc + H2 + 1]
                if st.shape != (2 * H2 + 1,) * 2 or not np.all(np.isfinite(st)):
                    continue
                core = st[H2 - 3:H2 + 4, H2 - 3:H2 + 4] - np.median(st[ann])
                if core.sum() <= 0:
                    continue
                cy, cx = ndi.center_of_mass(np.clip(core, 0, None)); cy += H2 - 3; cx += H2 - 3
                st = ndi.shift(st, (H2 - cy, H2 - cx), order=3, mode='nearest'); st = st - np.median(st[ann])
                f11, f033 = st[r2 <= H].sum(), st[r2 <= 0.33 / SC].sum()
                if f11 <= 0 or f033 / f11 < cmin:
                    continue
                c = st[H2 - H:H2 + H + 1, H2 - H:H2 + H + 1]; stamps.append(c / c[rr <= H].sum())
            print(plan, lab, 'tile', tl[it][0], 'stars so far', len(stamps), flush=True)
        if len(stamps) < 30:
            print('too few stars', plan, lab, len(stamps)); continue
        P = np.median(stamps, 0)
        od = f'{a.out}/plan{plan:02d}/epsf'; os.makedirs(od, exist_ok=True)
        np.savez_compressed(f'{od}/epsf_{CELL.get(band, "261p72x37y67")}_{band}.npz', P0=P, nstar=len(stamps))
        if not os.path.exists(f'{od}/stpsf_ee.json'):
            os.symlink(os.path.abspath(f'{a.deep_epsf}/stpsf_ee.json'), f'{od}/stpsf_ee.json')
        Pd = np.load(f'{a.deep_epsf}/epsf_{CELL.get(band, "261p72x37y67")}_{band}.npz')['P0']
        e, d = profile(P), profile(Pd)
        rows.append(dict(plan=plan, band=band, nstar=len(stamps), ee033=e[0], ee055=e[1], r50=e[2], fwhm=e[3],
                         ee033_ratio_deep=e[0] / d[0], ee055_ratio_deep=e[1] / d[1], r50_ratio_deep=e[2] / d[2]))
        print(rows[-1], flush=True)
        pd.DataFrame(rows).to_csv(f'{a.out}/epoch_epsf_plan{plan:02d}.csv', index=False)
print(pd.DataFrame(rows).round(3).to_string())
