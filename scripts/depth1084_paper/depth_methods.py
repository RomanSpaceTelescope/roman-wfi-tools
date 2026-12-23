"""Reproduce the depth method of arXiv:2612.25342 (PFAC-z8 paper) on our 1084 deep mosaics.

Usage: python -I scripts/depth1084_paper/depth_methods.py MOSAICDIR QADIR OUTDIR

For each filter, cut 5.5' x 5.5' around PFAC-z8 (264.067583, +73.340056) from *_bin1.fits (0.11"/px)
and compute the 5 sigma point-source depth five ways:
  A  ours: r=0.33" random apertures, 1.4826*MAD, apcorr r3/r10 (to r=1.1")       [qa_filter.py]
  B  r=0.15" random apertures (paper's photometry aperture), apcorr to r=1.1"
  C  ePSF fit at 400 empty positions, depth from the SCATTER (NMAD) of the fitted fluxes
  D  same fit, depth from the FORMAL error (pixel sigma, pixels assumed independent)
  E  as C but ePSF normalised to unit sum within its stamp (r = 0.55") instead of to r = 1.1"
ePSF: median of normalised, sub-pixel-shifted stamps of isolated unsaturated stars in the cut-out
(Anderson & King-style 1x oversampled; stamp 11x11 px).
Fit: linear least squares of amplitude + constant at fixed centre (empty positions do not have a centroid).
"""
import json, os, sys
import numpy as np
from astropy.io import fits
from astropy.wcs import WCS
from astropy.nddata import Cutout2D
from scipy import ndimage as ndi
from photutils.aperture import CircularAperture, aperture_photometry
from photutils.detection import DAOStarFinder

mosdir, qadir, out = sys.argv[1:4]
os.makedirs(out, exist_ok=True)
RA, DEC = 264.067583, 73.340056
FILTERS = ["F087_n12", "F106_n24", "F129_n48", "F158_n213", "F184_n108"]
PAPER = dict(F087=28.2, F106=27.8, F129=28.4, F158=28.9, F184=28.2)
mad = lambda a: 1.4826 * np.nanmedian(np.abs(a - np.nanmedian(a)))
rng = np.random.default_rng(25342)
H = 5                                       # ePSF half-size: 11x11 px = 1.21"
res = []
for f in FILTERS:
    lab = f"filter_{f}"
    h = fits.open(f"{mosdir}/{lab}/{lab}_bin1.fits", memmap=True)
    w = WCS(h[0].header)
    from astropy.coordinates import SkyCoord
    c = SkyCoord(RA, DEC, unit="deg")
    side = int(330 / 0.11)
    cs = Cutout2D(h[0].data, c, side, wcs=w, mode="partial", fill_value=np.nan)
    cn = Cutout2D(h["NEXP"].data, c, side, wcs=w, mode="partial", fill_value=0)
    S = np.array(cs.data, np.float64); N = np.array(cn.data)
    pix_sr = (0.11 / 206265) ** 2
    nexp0 = float(N[side // 2, side // 2])
    good = np.isfinite(S) & (N > 0)
    # keep only pixels with NEXP close to the centre (depth "at the position")
    good &= np.abs(N - nexp0) <= 0.15 * nexp0
    m0, s0 = np.nanmedian(S[good]), mad(S[good])
    S = S - m0
    src = ndi.binary_dilation(np.nan_to_num(S) > 3 * s0, iterations=4) | ~good
    # ---------- ePSF from isolated stars ----------
    finder = DAOStarFinder(fwhm=1.6, threshold=50 * s0)
    tab = finder(np.where(good, S, 0))
    xs, ys, pk = np.array(tab["xcentroid"]), np.array(tab["ycentroid"]), np.array(tab["peak"])
    d = np.hypot(xs[:, None] - xs[None], ys[:, None] - ys[None]); np.fill_diagonal(d, 1e9)
    iso = (d.min(1) > 15) & (pk < np.nanpercentile(pk, 90)) & (xs > 20) & (ys > 20) & (xs < side - 20) & (ys < side - 20)
    stamps = []
    for x, y in zip(xs[iso], ys[iso]):
        ix, iy = int(round(x)), int(round(y))
        st = S[iy - 10:iy + 11, ix - 10:ix + 11]
        if st.shape != (21, 21) or not np.all(np.isfinite(st)):
            continue
        st = ndi.shift(st, (iy - y, ix - x), order=3, mode="nearest")
        yy, xx = np.mgrid[-10:11, -10:11]
        tot = st[(xx**2 + yy**2) <= 100].sum()          # r = 10 px = 1.1", same as our apcorr
        if tot <= 0:
            continue
        stamps.append(st / tot)
    P21 = np.median(stamps, 0)
    P = P21[10 - H:10 + H + 1, 10 - H:10 + H + 1]        # 11x11, normalised to r=1.1" total
    ee_stamp = P.sum()
    yy, xx = np.mgrid[-H:H + 1, -H:H + 1]; fitmask = (xx**2 + yy**2) <= H**2
    fwhm = 2 * np.sqrt(np.log(2) * (P > 0).sum() / np.pi) if False else None
    # ---------- empty positions ----------
    disk = lambda r: (np.add.outer(np.arange(-int(r) - 1, int(r) + 2)**2, np.arange(-int(r) - 1, int(r) + 2)**2) <= r * r)
    ok = ndi.binary_erosion(~src, structure=disk(H))
    cy, cx = np.nonzero(ok[H + 2:-H - 2, H + 2:-H - 2]); cy += H + 2; cx += H + 2
    sel = rng.choice(len(cy), size=min(400, len(cy)), replace=False)
    cy, cx = cy[sel], cx[sel]
    A = np.stack([P[fitmask], np.ones(fitmask.sum())], 1)
    cov = np.linalg.inv(A.T @ A)
    amp = []
    for y, x in zip(cy, cx):
        v = S[y - H:y + H + 1, x - H:x + H + 1][fitmask]
        amp.append((cov @ A.T @ v)[0])
    amp = np.array(amp)
    pixsig = mad(S[~src])
    sig_C = mad(amp); sig_D = pixsig * np.sqrt(cov[0, 0])
    sig_E = sig_C * ee_stamp                              # same data, flux in "stamp-normalised" units
    # ---------- random apertures ----------
    def ap_sigma(r):
        a = aperture_photometry(S, CircularAperture(np.c_[cx, cy].astype(float) + 0.0, r))["aperture_sum"]
        return mad(np.array(a))
    yy2, xx2 = np.mgrid[-10:11, -10:11]
    def ee(r):  # fraction of r=1.1" flux inside r (px) from the ePSF, sub-pixel exact via photutils
        return float(aperture_photometry(P21, CircularAperture([(10, 10)], r))["aperture_sum"][0])
    apc_qa = json.load(open(f"{qadir}/{lab}_apcorr.json"))["apcorr_r3_over_r10"]
    sig_A = ap_sigma(3.0) / apc_qa
    sig_B = ap_sigma(0.15 / 0.11) / ee(0.15 / 0.11)
    ab = lambda s: -2.5 * np.log10(5 * s * pix_sr * 1e6 / 3631)
    corr = sig_C / sig_D
    row = dict(filter=f.split("_")[0], nexp=nexp0, n_stars=len(stamps), ee_r033=ee(3.0), ee_r015=ee(0.15 / 0.11),
               apcorr_qa=apc_qa, ee_stamp=ee_stamp, noise_ratio_fit_scatter_over_formal=corr,
               A_ours_r033=ab(sig_A), B_r015=ab(sig_B), C_psf_scatter=ab(sig_C), D_psf_formal=ab(sig_D),
               E_psf_scatter_stampnorm=ab(sig_E), D_formal_stampnorm=ab(sig_D * ee_stamp),
               paper=PAPER[f.split("_")[0]])
    print(json.dumps({k: (round(v, 3) if isinstance(v, float) else v) for k, v in row.items()}), flush=True)
    res.append(row)
    np.save(f"{out}/epsf_{row['filter']}.npy", P21)
json.dump(res, open(f"{out}/depth_methods.json", "w"), indent=1)
