"""Block depth QA v2 for one PID 1084 deep mosaic filter: local background, strict mask, stellar ePSF, total flux.

python -I scripts/depth1084_stack/qa_blocks_v2.py FILTERDIR CELL_JSON CELL_NPZ STPSF_EE_JSON OUTDIR

Replaces the depth part of scripts/deep1084/qa_filter.py (v1: one median per 512x512 block, mask 3 sigma + 4 px,
bright-source apcorr that was mostly compact galaxies). Per 512x512 block of the 0.11" bin1 mosaic:
  - skip blocks with < 90 % coverage or mixed NEXP (> 30 % of pixels off the median NEXP), as v1
  - mask: > 3 sigma above the block median, dilated 4 px (0.44"); centres eroded 15 px (1.65") so the fit stamp and
    the background annulus are clear
  - up to 300 random positions: r = 3 px aperture minus annulus median (10-15 px = 1.1-1.65"), and a PSF fit
    (amplitude + constant, r <= 5 px) with the stellar ePSF of our mosaic from compare_cell.py (normalised to r = 1.1")
  - sigma = 1.4826 MAD over positions; total flux: aperture / EE(0.33")_star / EE(1.1")_STPSF, PSF / EE(1.1")_STPSF
Output: <label>_blocks_v2.csv (x0, y0, nexp, n_pos, sig_ap, sig_psf, depth5_ap, depth5_psf).
"""
import csv, json, os, sys, warnings
import numpy as np
from astropy.io import fits
from astropy.wcs import WCS
from scipy import ndimage as ndi
from photutils.aperture import CircularAperture, CircularAnnulus, aperture_photometry, ApertureStats
warnings.simplefilter("ignore")
d, cj, cn, ej, out = sys.argv[1].rstrip("/"), *sys.argv[2:6]
os.makedirs(out, exist_ok=True)
label = os.path.basename(d); F = label.split("_")[1]
C = json.load(open(cj)); ours = C["products"][0]; assert ours["scale"] == 0.11
P = np.load(cn)["P0"]; H = P.shape[0] // 2                      # ours ePSF, 21x21 at 0.11", sum(r<=10 px) = 1
ee033 = ours["ee033"]; ee11 = json.load(open(ej))[F]["EE_1.1"]
yy, xx = np.mgrid[-H:H + 1, -H:H + 1]; fr = np.hypot(xx, yy) <= 5
A = np.stack([P[fr], np.ones(fr.sum())], 1); M = np.linalg.pinv(A)
h = fits.open(f"{d}/{label}_bin1.fits", memmap=True); S, N = h[0].data, h["NEXP"].data
w = WCS(h[0].header); pix_sr = (float(np.sqrt(abs(np.linalg.det(w.pixel_scale_matrix)))) * np.pi / 180) ** 2
ny, nx = S.shape
mad = lambda a: 1.4826 * np.nanmedian(np.abs(np.asarray(a) - np.nanmedian(a)))
ab = lambda s: -2.5 * np.log10(5 * s * pix_sr * 1e6 / 3631)
rng = np.random.default_rng(1084); BL = 512; rows = []
for y0 in range(0, ny - BL + 1, BL):
    strip = np.array(S[y0:y0 + BL], np.float64); nst = np.array(N[y0:y0 + BL], np.float32)
    for x0 in range(0, nx - BL + 1, BL):
        a = strip[:, x0:x0 + BL]; n = nst[:, x0:x0 + BL]
        good = np.isfinite(a) & (n > 0)
        if good.mean() < 0.9: continue
        nmed = float(np.median(n[good]))
        if (n[good] != nmed).mean() > 0.3: continue
        a = a - np.nanmedian(a[good]); s0 = mad(a[good])
        src = ndi.binary_dilation(np.nan_to_num(a) > 3 * s0, iterations=4) | ~good
        ok = ndi.binary_erosion(~src, iterations=15)
        cy, cx = np.nonzero(ok[H + 6:-H - 6, H + 6:-H - 6]); cy += H + 6; cx += H + 6
        if len(cy) < 100: continue
        k = rng.choice(len(cy), size=min(300, len(cy)), replace=False); cy, cx = cy[k], cx[k]
        img = np.nan_to_num(a); xy = np.c_[cx, cy].astype(float)
        ap = np.array(aperture_photometry(img, CircularAperture(xy, 3.0))["aperture_sum"])
        bk = ApertureStats(img, CircularAnnulus(xy, 10.0, 15.0)).median
        ap = ap - bk * np.pi * 9.0
        ps = np.array([(M @ img[y - H:y + H + 1, x - H:x + H + 1][fr])[0] for y, x in zip(cy, cx)])
        sa = mad(ap) / ee033 / ee11; sp = mad(ps) / ee11
        rows.append(dict(x0=x0, y0=y0, nexp=nmed, n_pos=len(cy), sig_ap=sa, sig_psf=sp, depth5_ap=ab(sa), depth5_psf=ab(sp)))
    print(f"row {y0}: {len(rows)} blocks", flush=True)
with open(f"{out}/{label}_blocks_v2.csv", "w", newline="") as f:
    wr = csv.DictWriter(f, fieldnames=list(rows[0])); wr.writeheader(); wr.writerows(rows)
print(label, len(rows), "blocks; ee033", ee033, "ee11", ee11)
