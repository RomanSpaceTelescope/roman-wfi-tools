"""Forced 5-band photometry of PID 1084 on the FULL-coverage satjump mosaics (one shared 0.11" grid for all filters).

Detection = roman-phot --mosaic-dir on F158 (point + extended + bright stars, each owned by one tile, so no duplicates).
At every detection's grid (x, y), in every band:
  * circular apertures r = 3, 5, 10 px (0.33", 0.55", 1.1"), sky = 3σ-clipped median of a 20-30 px annulus with all
    detections and every > 3σ pixel group of that band masked (local annulus: the v2 depth recipe, notes/depth1084_paper_depths_2026-12-17.md);
  * a forced Kron ellipse (k = 2.5, shape and radius measured in F158, the same ellipse in every band) for extended sources;
  * a forced PSF fit (amplitude + constant within r = 5 px, other sources' pixels masked) with the band's STELLAR ePSF
    (stars selected by concentration, notes/depth1084_paper_depths_2026-12-17.md "v2"), shifted to the sub-pixel position.
    The PSF model is shifted, not the data, so the noise is not smoothed.
Per tile and band (written to tile_<T>.json):
  * error calibration: the same measurements at ~400 random clear positions; ratio = NMAD(flux) / median(formal error),
    per method (r3, r5, r10, psf). It absorbs the correlated noise of the bilinear resampling. Errors are formal × ratio.
  * star calibration (stars = F158 concentration c = f3/f10 ≥ c_STPSF − 0.08, SNR(r10) > 30, isolated):
    psf_norm = median(PSF total / r10 total), applied to the PSF fluxes; c_star = median f3/f10 → sys = |2.5 log10(c_star / c_STPSF)|.
Fluxes in µJy (no aperture correction here; merge_full.py makes the magnitudes, so they can be redone without rerunning this).
Usage: python scripts/phot1084full/forced_full.py MOSAIC_ROOT DET_DIR EPSF_DIR EXPTIME_DIR OUTDIR (--tile T | --task N)
Per-epoch mode (stage4 of scripts/paper1084/make_catalog_v2.sh): MOSAIC_ROOT = one epoch's mosaics, --bands = the filter
folders it has, --ref-root = the deep mosaics (tile list), --ref-cat = the deep v2 catalogue: its id, Kron radius, star
selection and F158 r10 flux are used, so an epoch without F158 still gets Kron fluxes and calibration stars."""
import sys, os, json, argparse, numpy as np, pandas as pd
from scipy import ndimage as ndi
sys.path.insert(0, os.path.dirname(os.path.dirname(os.path.dirname(os.path.abspath(__file__)))))
from roman_phot import mosaic_tiles, load_mosaic_tile, _mosaic_pixel_area
from photutils.aperture import CircularAperture, EllipticalAperture, CircularAnnulus, aperture_photometry
from astropy.io import fits

BANDS = ['F158_n213', 'F087_n12', 'F106_n24', 'F129_n48', 'F184_n108']   # F158 first: it defines stars and Kron ellipses
RADII = [3, 5, 10]; ANN = (20.0, 30.0); PAD = 64; RFIT = 5; KRON_K = 2.5
EPSF_CELL = {'F087': '261p72x38y70'}                  # the one F087 cell near the deep area; others 261p72x37y67
ap = argparse.ArgumentParser()
for k in ('mosaic_root', 'det_dir', 'epsf_dir', 'exptime_dir', 'out'):
    ap.add_argument(k)
ap.add_argument('--tile'); ap.add_argument('--task', type=int); ap.add_argument('--nrand', type=int, default=400)
ap.add_argument('--shapes', help='catalogue with adaptive-moment shapes (merge_shapes.py _v2.parquet): resolved non-extended '
                'sources (resolved & ~star & det_class point) get a forced Kron ellipse from their adaptive moments, and their '
                'mask radius in the object mask grows like an extended source')
ap.add_argument('--bands', help='comma list of filter folder labels (e.g. F158_n36,F184_n12); default the 5 deep ones')
ap.add_argument('--ref-root', help='mosaic root whose F158 tiles define the tile list (default MOSAIC_ROOT)')
ap.add_argument('--ref-cat', help='deep catalogue (v2 parquet): take id, kron_r1, star_c, conc_f158, F158 r10 from it')
a = ap.parse_args(); os.makedirs(a.out, exist_ok=True)
if a.bands:
    BANDS = a.bands.split(',')
rng = np.random.default_rng(1084)
nmad = lambda v: 1.4826 * np.nanmedian(np.abs(v - np.nanmedian(v)))

ref = mosaic_tiles(f'{a.ref_root or a.mosaic_root}/filter_F158_n213')
tile = a.tile or ref[a.task - 1][0]
ee = json.load(open(f'{a.epsf_dir}/stpsf_ee.json'))
C_STPSF = ee['F158']['EE_0.33'] / ee['F158']['EE_1.1']

# ------------------------------------------------------------------ detections owned by this tile
pre = f'{a.det_dir}/filter_F158_n213_'
cols = ['tile', 'x_mosaic', 'y_mosaic', 'ra', 'dec', 'bs_flag']
pt = pd.read_csv(pre + 'point_sources.csv', usecols=cols + ['mag_aper'])
ex = pd.read_csv(pre + 'extended_sources.csv', usecols=cols + ['mag_ab', 'semimajor_axis', 'semiminor_axis', 'orientation'])
bs = pd.read_csv(pre + 'bright_stars.csv', usecols=cols + ['mag_aper'])
pt = pt[pt.tile == tile].assign(det_class='point').rename(columns={'mag_aper': 'mag_f158_det'})
ex = ex[ex.tile == tile].assign(det_class='extended').rename(columns={'mag_ab': 'mag_f158_det'})
bs = bs[bs.tile == tile].assign(det_class='bright_star').rename(columns={'mag_aper': 'mag_f158_det'})
det = pd.concat([pt, ex, bs], ignore_index=True)
det['kron_v2'] = False
SH = None
if a.shapes:                                   # adaptive-moment shapes of every detection (scripts/phot1084full/shapes_full.py)
    import pyarrow.dataset as _ds
    SH = _ds.dataset(a.shapes).to_table(columns=['x_mosaic', 'y_mosaic', 'ad_sig_maj', 'ad_sig_min', 'ad_theta', 'resolved', 'star', 'det_class'],
         filter=(_ds.field('x_mosaic') > int(ref[[t[0] for t in ref].index(tile)][2]['MOSX0']) - PAD - 40) &
                (_ds.field('x_mosaic') < int(ref[[t[0] for t in ref].index(tile)][2]['MOSX0']) + 4096 + PAD + 40) &
                (_ds.field('y_mosaic') > int(ref[[t[0] for t in ref].index(tile)][2]['MOSY0']) - PAD - 40) &
                (_ds.field('y_mosaic') < int(ref[[t[0] for t in ref].index(tile)][2]['MOSY0']) + 4096 + PAD + 40)).to_pandas()
    SH['k'] = list(zip(SH.x_mosaic.round(3), SH.y_mosaic.round(3)))
    shk = SH.set_index('k')
    dk = list(zip(det.x_mosaic.round(3), det.y_mosaic.round(3)))
    m = shk.reindex(dk)
    rv = (m.resolved.fillna(False).values.astype(bool) & ~m.star.fillna(False).values.astype(bool)
          & (det.det_class.values == 'point') & np.isfinite(m.ad_sig_maj.values))
    det.loc[rv, 'semimajor_axis'] = m.ad_sig_maj.values[rv]; det.loc[rv, 'semiminor_axis'] = m.ad_sig_min.values[rv]
    det.loc[rv, 'orientation'] = m.ad_theta.values[rv]; det.loc[rv, 'kron_v2'] = True
    print(f'  --shapes: {int(rv.sum())} resolved point-class sources get a Kron ellipse', flush=True)
REF = None
if a.ref_cat:                                  # deep-catalogue quantities that the epoch must not re-measure
    import pyarrow.dataset as _ds
    _h = ref[[t[0] for t in ref].index(tile)][2]; _x0, _y0 = int(_h['MOSX0']), int(_h['MOSY0'])
    REF = _ds.dataset(a.ref_cat).to_table(columns=['id', 'x_mosaic', 'y_mosaic', 'kron_r1', 'star_c', 'conc_f158', 'flux_f158_r10', 'star', 'class_v2'],
          filter=(_ds.field('x_mosaic') >= _x0 - 1) & (_ds.field('x_mosaic') < _x0 + 4097) &
                 (_ds.field('y_mosaic') >= _y0 - 1) & (_ds.field('y_mosaic') < _y0 + 4097)).to_pandas()
    REF.index = list(zip(REF.x_mosaic.round(3), REF.y_mosaic.round(3)))
    mr = REF.reindex(list(zip(det.x_mosaic.round(3), det.y_mosaic.round(3))))
    det['id'] = mr.id.values; det['kron_r1'] = mr.kron_r1.values; det['star_c'] = mr.star_c.fillna(False).values.astype(bool)
    det['conc_f158_deep'] = mr.conc_f158.values; det['flux_f158_r10_deep'] = mr.flux_f158_r10.values
    det['star_deep'] = mr.star.fillna(False).values.astype(bool); det['class_v2'] = mr.class_v2.values
    print(f'  --ref-cat: {int(np.isfinite(mr.id.values).sum())}/{len(det)} matched to the deep catalogue', flush=True)
print(f'tile {tile}: {len(pt)} point + {len(ex)} extended + {len(bs)} bright', flush=True)
if len(det) == 0:
    sys.exit(0)
# all detections in the padded box (neighbouring tiles too), for masks and neighbour flags
h0 = ref[[t[0] for t in ref].index(tile)][2]
bx0, by0 = int(h0['MOSX0']) - PAD, int(h0['MOSY0']) - PAD
NY, NX = int(h0['NAXIS2']) + 2 * PAD, int(h0['NAXIS1']) + 2 * PAD
allp = pd.concat([pd.read_csv(pre + f, usecols=['x_mosaic', 'y_mosaic'] + (['semimajor_axis'] if 'ext' in f else []))
                  .assign(kind=f[:2]) for f in ('point_sources.csv', 'extended_sources.csv', 'bright_stars.csv')], ignore_index=True)
allp = allp[(allp.x_mosaic > bx0 - 40) & (allp.x_mosaic < bx0 + NX + 40) & (allp.y_mosaic > by0 - 40) & (allp.y_mosaic < by0 + NY + 40)]
ax_, ay_ = allp.x_mosaic.values - bx0, allp.y_mosaic.values - by0
rmask = np.where(allp.kind == 'ex', np.clip(2.5 * allp.semimajor_axis.fillna(2).values, 4, 40), np.where(allp.kind == 'br', 15, 4))
if SH is not None:                             # resolved point-class sources mask like extended ones
    mm = shk.reindex(list(zip(allp.x_mosaic.round(3), allp.y_mosaic.round(3))))
    rv2 = (allp.kind.values == 'po') & mm.resolved.fillna(False).values.astype(bool) & ~mm.star.fillna(False).values.astype(bool)
    rmask = np.where(rv2, np.clip(2.5 * np.nan_to_num(mm.ad_sig_maj.values, nan=1.6), 4, 40), rmask)
# object mask, and a label image (which detection a pixel belongs to) so a PSF fit can mask only OTHER sources
lab = np.zeros((NY, NX), np.int32)
order = np.argsort(-rmask)                        # small (point) sources painted last so they keep their own core
for k in order:
    r = rmask[k]; ix, iy = int(round(ax_[k])), int(round(ay_[k])); R = int(np.ceil(r))
    y0, y1, x0, x1 = max(iy - R, 0), min(iy + R + 1, NY), max(ix - R, 0), min(ix + R + 1, NX)
    if y0 >= y1 or x0 >= x1:
        continue
    yy, xx = np.ogrid[y0:y1, x0:x1]
    m = (xx - ax_[k]) ** 2 + (yy - ay_[k]) ** 2 <= r * r
    lab[y0:y1, x0:x1][m] = k + 1
objmask = lab > 0
pos = np.column_stack([det.x_mosaic.values - bx0, det.y_mosaic.values - by0])
# own label of each detection = label at its centre pixel
pix = np.clip(np.round(pos).astype(int), 0, [NX - 1, NY - 1])
own = lab[pix[:, 1], pix[:, 0]]
# neighbour flag: another detection within 10 px (1.1") — apertures r10 are blended
from scipy.spatial import cKDTree
tr = cKDTree(np.column_stack([ax_, ay_]))
det['n_nbr_10px'] = np.array([len(v) - 1 for v in tr.query_ball_point(pos, 10.0)])

# ------------------------------------------------------------------ helpers
yyk, xxk = np.mgrid[-10:11, -10:11]
RR = np.hypot(xxk, yyk)
FIT = RR <= RFIT
CEN = slice(10 - RFIT, 10 + RFIT + 1)


def aper(data, var, bad, xy, sky):
    """r = 3, 5, 10 px apertures, sky subtracted; NaN where > 5 % of the aperture is uncovered."""
    out = {}
    filled = np.nan_to_num(data); sd = np.sqrt(np.nan_to_num(var))
    for r in RADII:
        A = CircularAperture(xy, r)
        t = aperture_photometry(filled, A, error=sd)
        nb = np.asarray(aperture_photometry(bad.astype(float), A)['aperture_sum'])
        f = np.asarray(t['aperture_sum']) - sky * A.area
        f[nb > 0.05 * A.area] = np.nan
        out[r] = (f, np.asarray(t['aperture_sum_err']), nb / A.area)
    return out


def annulus_sky(dm, xy):
    sky = np.full(len(xy), np.nan)
    for i, m in enumerate(CircularAnnulus(xy, *ANN).to_mask(method='center')):
        v = m.get_values(dm); v = v[np.isfinite(v)]
        if v.size > 30:
            med = np.median(v); s = nmad(v)
            for _ in range(4):
                v = v[np.abs(v - med) < 3 * s]
                if v.size < 20:
                    break
                med, s = np.median(v), nmad(v)
            sky[i] = med
    return sky


def lab_cut(iy, ix):
    return lab[iy - RFIT:iy + RFIT + 1, ix - RFIT:ix + RFIT + 1]


def psf_fit(data, err, P, xy, ownlab):
    """Forced fit amp·PSF(shifted) + const within r ≤ 5 px; other sources' pixels and blanks masked.
    P is normalised to its r ≤ 10 px (1.1") sum, so amp = flux within 1.1" of a point source."""
    n = len(xy); amp = np.full(n, np.nan); eamp = np.full(n, np.nan); chi = np.full(n, np.nan); fmask = np.full(n, np.nan)
    cache = {}
    for i, (x, y) in enumerate(xy):
        ix, iy = int(round(x)), int(round(y))
        if ix < 10 or iy < 10 or ix > data.shape[1] - 11 or iy > data.shape[0] - 11:
            continue
        key = (round((x - ix) * 10), round((y - iy) * 10))       # 0.1 px steps
        if key not in cache:
            M = ndi.shift(P, (key[1] / 10, key[0] / 10), order=3, mode='constant')
            cache[key] = M[CEN, CEN]
        M = cache[key]
        d = data[iy - RFIT:iy + RFIT + 1, ix - RFIT:ix + RFIT + 1]
        e = err[iy - RFIT:iy + RFIT + 1, ix - RFIT:ix + RFIT + 1]
        L = lab_cut(iy, ix)
        ok = FIT[CEN, CEN] & np.isfinite(d) & ((L == 0) | (L == ownlab[i]))
        fmask[i] = 1 - ok.sum() / FIT[CEN, CEN].sum()
        if ok.sum() < 30:
            continue
        A = np.stack([M[ok], np.ones(ok.sum())], 1); b = d[ok]
        cov = np.linalg.inv(A.T @ A); c = cov @ A.T @ b
        amp[i] = c[0]
        s2 = np.nanmedian(e[ok]) ** 2
        eamp[i] = np.sqrt(cov[0, 0] * s2)
        r = b - A @ c; chi[i] = np.sum(r ** 2) / s2 / max(ok.sum() - 2, 1)
    return amp, eamp, chi, fmask


# ------------------------------------------------------------------ bands
out = det.copy(); stats = dict(tile=tile, n=len(det), bands={})
for labb in BANDS:
    band = labb[:4]; bl = band.lower()
    tl = mosaic_tiles(f'{a.mosaic_root}/filter_{labb}')
    idx = [i for i, t in enumerate(tl) if t[0] == tile]
    if not idx:
        out[f'nexp_{bl}'] = 0; stats['bands'][band] = dict(covered=False); continue
    data, err, dq, nexp, hdr = load_mosaic_tile(tl, idx[0], PAD)
    assert data.shape == (NY, NX)
    to_ujy = 1e12 * _mosaic_pixel_area(hdr)            # MJy/sr → µJy per pixel
    good = (nexp > 0) & np.isfinite(data)
    data = np.where(good, data, np.nan).astype(float) * to_ujy
    err = np.where(good, err, np.nan).astype(float) * to_ujy
    var = err ** 2; bad = ~good
    if good.sum() < 1000:
        out[f'nexp_{bl}'] = 0; stats['bands'][band] = dict(covered=False); continue
    # mask = detections ∪ (this band's > 3σ pixels after a 1 px smooth, dilated 4 px): undetected light stays out of the sky
    s0 = nmad(data[good & ~objmask][::7])
    sm = ndi.gaussian_filter(np.nan_to_num(data - np.nanmedian(data[good & ~objmask][::7])), 1.0)
    thr = ndi.binary_dilation(sm > 3 * s0 / 2.0, iterations=4)        # σ of a σ=1 px smooth ≈ s0/2 (√(4π))
    mask = objmask | thr | bad
    dm = np.where(mask, np.nan, data)
    P = np.load(f'{a.epsf_dir}/epsf_{EPSF_CELL.get(band, "261p72x37y67")}_{band}.npz')['P0'].astype(float)

    sky = annulus_sky(dm, pos)
    res = aper(data, var, bad, pos, sky)
    amp, eamp, chi, fmask = psf_fit(data, err, P, pos, own)          # the fit has its own constant
    for r in RADII:
        f, e, nb = res[r]
        out[f'flux_{bl}_r{r}'] = f; out[f'flux_{bl}_r{r}_err'] = e
    out[f'uncov_{bl}_r10'] = res[10][2]
    out[f'flux_{bl}_psf'] = amp; out[f'flux_{bl}_psf_err'] = eamp; out[f'psf_chi2_{bl}'] = chi; out[f'psf_mfrac_{bl}'] = fmask
    out[f'sky_{bl}'] = sky
    out[f'nexp_{bl}'] = nexp[pix[:, 1], pix[:, 0]]

    # ---- forced Kron ellipse (F158 defines it)
    isx = ((out.det_class == 'extended') | out.kron_v2).values
    if band == 'F158' and REF is None:
        R1 = np.full(len(out), np.nan)
        for i in np.nonzero(isx)[0]:
            x, y = pos[i]; A_ = max(out.semimajor_axis.iat[i], 1.0); B_ = max(out.semiminor_axis.iat[i], 1.0)
            th = np.deg2rad(out.orientation.iat[i]); Rm = int(min(6 * A_, 60)) + 1
            ix, iy = int(round(x)), int(round(y))
            if ix < Rm or iy < Rm or ix >= NX - Rm or iy >= NY - Rm:
                continue
            st = data[iy - Rm:iy + Rm + 1, ix - Rm:ix + Rm + 1] - sky[i]
            Ls = lab[iy - Rm:iy + Rm + 1, ix - Rm:ix + Rm + 1]
            gy, gx = np.mgrid[-Rm:Rm + 1, -Rm:Rm + 1]; gx = gx - (x - ix); gy = gy - (y - iy)
            u = gx * np.cos(th) + gy * np.sin(th); v = -gx * np.sin(th) + gy * np.cos(th)
            re = np.hypot(u / A_, v / B_)
            ok = (re <= 6) & np.isfinite(st) & ((Ls == 0) | (Ls == own[i]))
            sI = st[ok].sum()
            if sI > 0:
                R1[i] = np.clip((re[ok] * st[ok]).sum() / sI, 1.4, 60 / (KRON_K * A_))
        out['kron_r1'] = R1
    if 'kron_r1' not in out:
        out['kron_r1'] = np.nan
    kx = isx & np.isfinite(out.kron_r1.values)
    fk = np.full(len(out), np.nan); ek = np.full(len(out), np.nan); ak = np.full(len(out), np.nan)
    filled_k = np.nan_to_num(data); sd_k = np.sqrt(np.nan_to_num(var)); bad_k = bad.astype(float)   # once, not per source
    for i in np.nonzero(kx)[0]:
        A_ = KRON_K * out.kron_r1.iat[i] * max(out.semimajor_axis.iat[i], 1.0)
        B_ = KRON_K * out.kron_r1.iat[i] * max(out.semiminor_axis.iat[i], 1.0)
        A_, B_ = max(A_, 3.5), max(B_, 3.5)
        E = EllipticalAperture(pos[i], A_, B_, theta=np.deg2rad(out.orientation.iat[i]))
        t = aperture_photometry(filled_k, E, error=sd_k)
        nb = float(aperture_photometry(bad_k, E)['aperture_sum'][0])
        if nb < 0.05 * E.area and np.isfinite(sky[i]):
            fk[i] = float(t['aperture_sum'][0]) - sky[i] * E.area; ek[i] = float(t['aperture_sum_err'][0]); ak[i] = E.area
    out[f'flux_{bl}_kron'] = fk; out[f'flux_{bl}_kron_err'] = ek
    if band == 'F158':
        out['kron_area_px'] = ak

    # ---- error calibration from random clear positions (same code as the sources)
    core = np.zeros_like(mask); core[PAD:-PAD, PAD:-PAD] = True
    clear = ndi.binary_erosion(~mask, structure=(RR <= 10)) & core
    cand = np.argwhere(clear)
    bst = dict(covered=True, pix_sigma=float(s0), mask_frac=float(mask[core].mean()))
    if len(cand) >= 60:
        pick = cand[rng.choice(len(cand), size=min(a.nrand, len(cand)), replace=False)]
        rxy = np.column_stack([pick[:, 1] + rng.uniform(-0.5, 0.5, len(pick)), pick[:, 0] + rng.uniform(-0.5, 0.5, len(pick))])
        rs = annulus_sky(dm, rxy); rr_ = aper(data, var, bad, rxy, rs)
        ra_, re_, _, _ = psf_fit(data, err, P, rxy, np.zeros(len(rxy), int))
        for key, (f, e) in {**{f'r{r}': rr_[r][:2] for r in RADII}, 'psf': (ra_, re_)}.items():
            g = np.isfinite(f) & np.isfinite(e)
            bst[f'sig_rand_{key}'] = float(nmad(f[g])); bst[f'err_med_{key}'] = float(np.median(e[g]))
            bst[f'ratio_{key}'] = float(nmad(f[g]) / np.median(e[g])); bst[f'bias_{key}'] = float(np.median(f[g]))
        bst['n_rand'] = int(len(rxy)); bst['nexp_rand_med'] = float(np.median(nexp[pick[:, 0], pick[:, 1]]))
    else:
        bst['n_rand'] = int(len(cand))

    # ---- stars (F158 concentration) → PSF normalisation and aperture-correction systematic
    if band == 'F158' and REF is None:
        f3, f10, e10 = out.flux_f158_r3.values, out.flux_f158_r10.values, out.flux_f158_r10_err.values
        with np.errstate(divide='ignore', invalid='ignore'):
            out['conc_f158'] = f3 / f10
        out['star_c'] = (out.conc_f158 >= C_STPSF - 0.08) & (out.conc_f158 <= C_STPSF + 0.08) & (f10 / e10 > 20) & (out.det_class != 'bright_star')
    Cb = ee[band]['EE_0.33'] / ee[band]['EE_1.1']
    # calibration stars: bright only (F158 r10 total < 23.5). Fainter, compact galaxies pass the concentration cut in deep
    # tiles and bias c_star / psf_norm (pilot x07y10: c_star 0.838 with them, 0.854 without → PSF − aperture −0.15 mag)
    with np.errstate(divide='ignore', invalid='ignore'):
        m10 = -2.5 * np.log10((out.flux_f158_r10_deep if REF is not None else out.flux_f158_r10).values / ee['F158']['EE_1.1']) + 23.9
    calib = (out.star_c & (out.n_nbr_10px == 0) & out.bs_flag.isna()).values & (m10 < 23.5)
    with np.errstate(divide='ignore', invalid='ignore'):
        snr10 = out[f'flux_{bl}_r10'].values / out[f'flux_{bl}_r10_err'].values
        q = (out[f'flux_{bl}_psf'].values / ee[band]['EE_1.1']) / (out[f'flux_{bl}_r10'].values / ee[band]['EE_1.1'])
        cb = out[f'flux_{bl}_r3'].values / out[f'flux_{bl}_r10'].values
    s = calib & (snr10 > 30) & np.isfinite(q) & np.isfinite(cb)
    bst['n_star'] = int(s.sum())
    if s.sum() >= 8:
        bst['psf_norm'] = float(np.median(q[s])); bst['c_star'] = float(np.median(cb[s]))
        bst['c_star_nmad'] = float(nmad(cb[s])); bst['sys_apcorr_mag'] = float(abs(2.5 * np.log10(bst['c_star'] / Cb)))
    bst['c_stpsf'] = Cb
    stats['bands'][band] = bst
    print(f'  {band}: cov {np.mean(out[f"nexp_{bl}"] > 0):.2f} σpix {s0:.4g} µJy  ratios ' +
          ' '.join(f'{k}={bst.get("ratio_" + k, np.nan):.2f}' for k in ('r3', 'r5', 'r10', 'psf')) +
          f'  stars {bst["n_star"]} psf_norm {bst.get("psf_norm", np.nan):.3f} c* {bst.get("c_star", np.nan):.3f} (STPSF {Cb:.3f})', flush=True)

# exposure time (s) per band at each source, from the bin8 maps on the same grid
for labb in BANDS:
    bl = labb[:4].lower(); fn = f'{a.exptime_dir}/exptime_filter_{labb}_bin8.fits'
    if os.path.exists(fn):
        tm = fits.getdata(fn, memmap=True)
        iy = np.clip((det.y_mosaic.values // 8).astype(int), 0, tm.shape[0] - 1); ix = np.clip((det.x_mosaic.values // 8).astype(int), 0, tm.shape[1] - 1)
        out[f'texp_{bl}'] = np.asarray(tm[iy, ix], float)
out['tile'] = tile
out.to_parquet(f'{a.out}/forced_{tile}.parquet', index=False)
json.dump(stats, open(f'{a.out}/tile_{tile}.json', 'w'), indent=1)
print('wrote', f'{a.out}/forced_{tile}.parquet', len(out), flush=True)
