"""Why is the deep-stack PSF broader than STPSF? Single MAST L3 visits vs their stack vs our mosaic, same sources.

python -I scripts/depth1084_stack/psf_broadening.py CELL FILTER OUTDIR

Sources: isolated (no neighbour within 3"), detected in the ivar stack of all L3 visits.
Concentration c = F(0.33") / F(1.1") with a local annulus 1.65-2.2" (sub-pixel apertures, each image's own pixels).
  c_visit[i, s]  in every visit where the source has full coverage and SNR(1.1") > 20
  c_stack[s]     in the stack;  c_ours[s] in our 0.11" mosaic
Stars = sources whose MEDIAN single-visit c is >= 0.78 (STPSF EE(0.33)/EE(1.1) = 0.87 for F158; galaxies are lower)
and that never exceed 60 % of the per-visit peak percentile 99.9 (no saturation proxy).
Registration: centroid of each star in each visit minus its stack centroid; per-visit median offset and per-star rms.
Also: "shift-and-add" stack after removing each visit's median offset → does c come back?
"""
import glob, json, os, sys, warnings
import numpy as np, asdf
from astropy.io import fits
from astropy.wcs import WCS
from scipy import ndimage as ndi
from photutils.aperture import CircularAperture, CircularAnnulus, aperture_photometry, ApertureStats
from photutils.detection import DAOStarFinder
from photutils.centroids import centroid_com
warnings.simplefilter("ignore")
CELL, F, OUT = sys.argv[1:4]; os.makedirs(OUT, exist_ok=True)
R = "s3-nexus/01084"; SC = 0.055
mad = lambda a: 1.4826 * np.nanmedian(np.abs(np.asarray(a) - np.nanmedian(a)))
files = sorted(glob.glob(f"{R}/l3/*_{CELL}_{F.lower()}_coadd.asdf"))
V = []
for f in files:
    with asdf.open(f, memmap=False) as a:
        m = a["roman"]; d = np.array(m["data"], np.float32); w = np.array(m["weight"], np.float32)
        if not V: gw = m["meta"]["wcs"]
        g = (w > 0) & np.isfinite(d); sk = np.nanmedian(d[g]); d = d - sk; d[~g] = np.nan
        V.append((d, w, os.path.basename(f).split("_")[2]))
ny, nx = V[0][0].shape
num = np.zeros((ny, nx)); den = np.zeros((ny, nx))
for d, w, _ in V:
    g = np.isfinite(d); num += np.where(g, d, 0) * w; den += np.where(g, w, 0)
S = np.where(den > 0, num / np.where(den > 0, den, 1), np.nan)
s0 = mad(S[np.isfinite(S)])
t = DAOStarFinder(fwhm=0.17 / SC, threshold=30 * s0)(np.nan_to_num(S))
xs, ys = np.array(t["xcentroid"]), np.array(t["ycentroid"])
dd = np.hypot(xs[:, None] - xs[None], ys[:, None] - ys[None]); np.fill_diagonal(dd, 1e9)
k = (dd.min(1) > 3 / SC) & (xs > 60) & (ys > 60) & (xs < nx - 60) & (ys < ny - 60)
xs, ys = xs[k], ys[k]; print("isolated sources", len(xs), flush=True)


def conc(img, x, y, scale):
    xy = np.c_[x, y]; im = np.nan_to_num(img)
    bk = ApertureStats(im, CircularAnnulus(xy, 1.65 / scale, 2.2 / scale)).median
    f = {}
    for r in (0.33, 1.1):
        a = np.array(aperture_photometry(im, CircularAperture(xy, r / scale))["aperture_sum"])
        f[r] = a - bk * np.pi * (r / scale) ** 2
    cover = np.array(aperture_photometry(np.isfinite(img).astype(float), CircularAperture(xy, 2.2 / scale))["aperture_sum"]) \
        / (np.pi * (2.2 / scale) ** 2)
    return f[0.33] / f[1.1], f[1.1], cover


def recentroid(img, x, y, h=4):
    out = []
    for xx, yy in zip(x, y):
        ix, iy = int(round(xx)), int(round(yy)); s = np.nan_to_num(img[iy - h:iy + h + 1, ix - h:ix + h + 1])
        s = s - np.median(s); s[s < 0] = 0
        cx, cy = centroid_com(s) if s.sum() > 0 else (h, h)
        out.append((ix - h + cx, iy - h + cy))
    return np.array(out)


# per-visit concentration and offsets
xy0 = recentroid(S, xs, ys)
cS, fS, _ = conc(S, xy0[:, 0], xy0[:, 1], SC)
CV = np.full((len(V), len(xs)), np.nan); DX = CV.copy(); DY = CV.copy(); PK = CV.copy()
for i, (d, w, vid) in enumerate(V):
    c, f11, cov = conc(d, xy0[:, 0], xy0[:, 1], SC)
    e = mad(d[np.isfinite(d)]) * np.sqrt(np.pi * (1.1 / SC) ** 2) * 2.2
    ok = (cov > 0.99) & (f11 > 20 * e)
    CV[i, ok] = c[ok]
    xy = recentroid(d, xy0[:, 0], xy0[:, 1])
    DX[i, ok] = (xy[:, 0] - xy0[:, 0])[ok] * SC * 1000; DY[i, ok] = (xy[:, 1] - xy0[:, 1])[ok] * SC * 1000
    PK[i] = [np.nanmax(d[int(round(y)) - 2:int(round(y)) + 3, int(round(x)) - 2:int(round(x)) + 3]) for x, y in xy0]
cvis = np.nanmedian(CV, 0); nvis = np.isfinite(CV).sum(0)
star = (cvis >= 0.78) & (nvis >= 5)
print("stars (median single-visit c >= 0.78, >= 5 visits):", star.sum(), flush=True)
# visit median offsets from stars
offx = np.nanmedian(DX[:, star], 1); offy = np.nanmedian(DY[:, star], 1)
resid = np.hypot(DX[:, star] - offx[:, None], DY[:, star] - offy[:, None])
print("visit offsets [mas]: rms x", np.nanstd(offx).round(1), "y", np.nanstd(offy).round(1),
      " max", np.nanmax(np.hypot(offx, offy)).round(1), "; per-star residual after offset (median)", np.nanmedian(resid).round(1), flush=True)
# shift-and-add stack with the per-visit offsets removed
num[:] = 0; den[:] = 0
for i, (d, w, _) in enumerate(V):
    sh = (-(offy[i] if np.isfinite(offy[i]) else 0) / 1000 / SC, -(offx[i] if np.isfinite(offx[i]) else 0) / 1000 / SC)
    g = np.isfinite(d)
    ds = ndi.shift(np.where(g, d, 0), sh, order=1); ws = ndi.shift(np.where(g, w, 0), sh, order=1)
    num += ds * ws; den += ws
S2 = np.where(den > 0, num / np.where(den > 0, den, 1), np.nan)
cS2, _, _ = conc(S2, *recentroid(S2, xy0[:, 0], xy0[:, 1]).T, SC)
# our mosaic, same stars
lab = os.path.basename(glob.glob(f"{R}/mosaics_deep1deg2_satjump_20261211/filter_{F}_n*[0-9]")[0])
h = fits.open(f"{R}/mosaics_deep1deg2_satjump_20261211/{lab}/{lab}_bin1.fits", memmap=True); wo = WCS(h[0].header)
ra, dec = gw.pixel_to_world_values(xy0[:, 0], xy0[:, 1]); ox, oy = wo.world_to_pixel_values(ra, dec)
x0, y0 = int(ox.min()) - 60, int(oy.min()) - 60; O = np.array(h[0].data[y0:int(oy.max()) + 60, x0:int(ox.max()) + 60], np.float64)
O -= np.nanmedian(O)
oxy = recentroid(O, ox - x0, oy - y0, h=2)
cO, _, _ = conc(O, oxy[:, 0], oxy[:, 1], 0.11)
EE = json.load(open(f"{OUT}/stpsf_ee.json"))[F]; cst = EE["EE_0.33"] / EE["EE_1.1"]
res = dict(cell=CELL, filter=F, n_visits=len(V), n_sources=int(len(xs)), n_stars=int(star.sum()), c_stpsf=cst,
           c_single_visit_median=float(np.nanmedian(cvis[star])), c_stack_median=float(np.nanmedian(cS[star])),
           c_stack_offsets_removed=float(np.nanmedian(cS2[star])), c_ours_median=float(np.nanmedian(cO[star])),
           c_all_sources_stack=float(np.nanmedian(cS)), visit_offset_rms_mas=[float(np.nanstd(offx)), float(np.nanstd(offy))],
           per_star_resid_median_mas=float(np.nanmedian(resid)),
           per_visit=[dict(visit=V[i][2], dx=float(offx[i]), dy=float(offy[i]), c=float(np.nanmedian(CV[i, star]))) for i in range(len(V))])
print(json.dumps({k: v for k, v in res.items() if k != "per_visit"}, indent=1), flush=True)
json.dump(res, open(f"{OUT}/psf_broadening_{CELL}_{F}.json", "w"), indent=1)
np.savez_compressed(f"{OUT}/psf_broadening_{CELL}_{F}.npz", cvis=cvis, cS=cS, cS2=cS2, cO=cO, star=star, fS=fS, CV=CV, DX=DX, DY=DY)
