"""Is our stacking the problem? Depth of one deep 1084 skycell in three products, measured identically.

Usage: python -I scripts/depth1084_stack/compare_cell.py CELL FILTER OUTDIR
  e.g. 261p72x37y67 F158 notes/figures/depth1084_stack

Products (same sky):
  ours   : s3-nexus/01084/mosaics_deep1deg2_satjump_20261211/filter_<F>_*/..._bin1.fits (0.11", bilinear, SCI+NEXP)
  rc     : s3-nexus/01084/rc_full_satjump/<F>/<CELL>/*_coadd.asdf (romancal drizzle of OUR corrected L2, 0.055", pixfrac 0.7)
  l3stack: s3-nexus/01084/l3/*_<CELL>_<f>_coadd.asdf, the MAST per-visit L3, sky-subtracted and combined by us
           with their `weight` arrays (inverse variance), same 0.055" skycell grid
  l3_k   : stacks of the first k visits (k = 1, 2, 4, ...) for depth vs N

Measurement (identical for all): sky positions clear of sources in the deep masks of ours, rc and l3stack
(3 sigma, dilated 0.44"), full coverage; at each, (1) r = 0.33" aperture sum minus a 1.1-1.65" annulus
median, (2) PSF fit (amplitude + constant, r <= 0.55") with each image's own ePSF (median of isolated stars,
normalised to r = 1.1"). sigma = 1.4826 MAD over positions. 5 sigma AB with fluxes in each image's own
calibration, and rescaled to ours via the median flux ratio of matched stars.
"""
import glob, json, os, sys, warnings
import numpy as np, asdf
from astropy.io import fits
from astropy.wcs import WCS
from scipy import ndimage as ndi
from photutils.aperture import CircularAperture, CircularAnnulus, aperture_photometry, ApertureStats
from photutils.detection import DAOStarFinder
warnings.simplefilter("ignore")

CELL, F, OUT = sys.argv[1], sys.argv[2], sys.argv[3]
os.makedirs(OUT, exist_ok=True)
R = "s3-nexus/01084"
mad = lambda a: 1.4826 * np.nanmedian(np.abs(np.asarray(a) - np.nanmedian(a)))
rng = np.random.default_rng(1084)


def popcount(ctx):                       # context (n, ...) int32 bitmasks → number of inputs
    return np.unpackbits(np.ascontiguousarray(ctx).view(np.uint8).reshape(ctx.shape + (4,)), axis=-1).sum((0, -1))


class Img:
    """2-D image in MJy/sr plus world<->pixel and the pixel scale (arcsec)."""
    def __init__(s, name, data, w2p, p2w, scale, nexp=None):
        s.name, s.d, s.w2p, s.p2w, s.scale, s.nexp = name, data.astype(np.float64), w2p, p2w, scale, nexp
        s.pix_sr = (scale / 206265.0) ** 2


# ---------------------------------------------------------------- load
cells = glob.glob(f"{R}/l3/*_{CELL}_{F.lower()}_coadd.asdf")
cells.sort()
first = asdf.open(cells[0], memmap=False)
gw = first["roman"]["meta"]["wcs"]
ny, nx = first["roman"]["data"].shape
w2p_cell = lambda ra, dec: gw.world_to_pixel_values(ra, dec)
p2w_cell = lambda x, y: gw.pixel_to_world_values(x, y)
SC = 0.055
# corners of the cell → ours cut-out
cra, cdec = p2w_cell(np.array([0, nx - 1, 0, nx - 1]), np.array([0, 0, ny - 1, ny - 1]))
lab = os.path.basename(glob.glob(f"{R}/mosaics_deep1deg2_satjump_20261211/filter_{F}_n*[0-9]")[0])
h = fits.open(f"{R}/mosaics_deep1deg2_satjump_20261211/{lab}/{lab}_bin1.fits", memmap=True)
wo = WCS(h[0].header)
ox, oy = wo.world_to_pixel_values(cra, cdec)
x0, x1, y0, y1 = int(ox.min()) - 5, int(ox.max()) + 6, int(oy.min()) - 5, int(oy.max()) + 6
od = np.array(h[0].data[y0:y1, x0:x1], np.float64); on = np.array(h["NEXP"].data[y0:y1, x0:x1], np.float64)
wo_c = wo[y0:y1, x0:x1]
ours = Img("ours (0.11\", bilinear)", od, lambda r, d: wo_c.world_to_pixel_values(r, d),
           lambda x, y: wo_c.pixel_to_world_values(x, y), 0.11, on)

rcl = glob.glob(f"{R}/rc_full_satjump/{F}/{CELL}/*_coadd.asdf")
rc, rcunit, gw_rc = None, None, None
if rcl:
    rcf = rcl[0]
    with asdf.open(rcf, memmap=False) as a:
        m = a["roman"]; rcd = np.array(m["data"], np.float64); rcw = np.array(m["weight"], np.float64)
        rcn = popcount(np.array(m["context"]))
        rcunit = str(getattr(m["data"], "unit", "MJy/sr"))
        gw_rc = m["meta"]["wcs"]
        rcd[rcw <= 0] = np.nan
    rc = Img("romancal drizzle, our L2 (0.055\")", rcd, lambda r, d: gw_rc.world_to_pixel_values(r, d),
             lambda x, y: gw_rc.pixel_to_world_values(x, y), SC, rcn.astype(float))


# MAST L3 visits: subtract a masked sky per visit, combine with weights
vis, info = [], []
num = np.zeros((ny, nx)); den = np.zeros((ny, nx)); nsum = np.zeros((ny, nx))
for f in cells:
    with asdf.open(f, memmap=False) as a:
        m = a["roman"]; d = np.array(m["data"], np.float64); wt = np.array(m["weight"], np.float64)
        n = popcount(np.array(m["context"]))
        good = (wt > 0) & np.isfinite(d)
        sk = np.nanmedian(d[good]); s0 = mad(d[good])
        msk = ndi.binary_dilation(np.nan_to_num(d - sk) > 3 * s0, iterations=8)
        sk = np.nanmedian(d[good & ~msk])
        d = d - sk; d[~good] = np.nan
        info.append(dict(file=os.path.basename(f), texp=float(m["meta"]["coadd_info"]["exposure_time"]),
                         ninput_max=int(n.max()), sky=float(sk),
                         romancal=str(m["meta"]["calibration_software_version"])))
        vis.append((d.astype(np.float32), wt.astype(np.float32), n.astype(np.int16)))
        num += np.nan_to_num(d) * wt * good; den += wt * good; nsum += n
        print("visit", info[-1], flush=True)
l3d = np.where(den > 0, num / np.where(den > 0, den, 1), np.nan)
l3 = Img("MAST L3 visits, ivar stack (0.055\")", l3d, w2p_cell, p2w_cell, SC, nsum)
if rc is not None: assert np.allclose(np.array(gw_rc.world_to_pixel_values(*p2w_cell(100.0, 200.0))), [100, 200], atol=0.01), "rc grid != L3 grid"
IMGS = [ours, rc, l3] if rc is not None else [ours, l3]
for im in IMGS:
    g = np.isfinite(im.d); im.d -= np.nanmedian(im.d[g])

# ---------------------------------------------------------------- masks and positions
def srcmask(im):
    g = np.isfinite(im.d); s0 = mad(im.d[g])
    return ndi.binary_dilation(np.nan_to_num(im.d) > 3 * s0, iterations=int(round(0.44 / im.scale))) | ~g
for im in IMGS:
    im.mask = srcmask(im)
    im.clear = ndi.binary_erosion(~im.mask, iterations=int(round(1.7 / im.scale)))   # whole fit + annulus clear
rx, ry = rng.uniform(200, nx - 200, 40000), rng.uniform(200, ny - 200, 40000)
ra, dec = p2w_cell(rx, ry)
ok = np.ones(rx.size, bool); NAT = {}
for im in IMGS:
    px, py = im.w2p(ra, dec); ix, iy = np.round(px).astype(int), np.round(py).astype(int)
    inb = (ix > 40) & (iy > 40) & (ix < im.d.shape[1] - 40) & (iy < im.d.shape[0] - 40)
    ok &= inb; ix, iy = np.clip(ix, 0, im.d.shape[1] - 1), np.clip(iy, 0, im.d.shape[0] - 1)
    ok &= im.clear[iy, ix]; NAT[im.name] = im.nexp[iy, ix]
# keep a uniform-depth region: our NEXP within 15 % of its median at the candidates
nn = NAT[ours.name]; ok &= np.abs(nn - np.median(nn[ok])) <= 0.15 * np.median(nn[ok])
sel = rng.choice(np.nonzero(ok)[0], size=min(600, ok.sum()), replace=False)
RA, DEC = ra[sel], dec[sel]
print("positions", len(sel), {k: float(np.median(v[sel])) for k, v in NAT.items()}, flush=True)

# ---------------------------------------------------------------- ePSF per image
C_STPSF = {k: v["EE_0.33"] / v["EE_1.1"] for k, v in json.load(open(f"{OUT}/stpsf_ee.json")).items()}


def epsf(im):
    """ePSF from STARS only: isolated sources whose concentration F(0.33")/F(1.1") (local annulus 1.65-2.2")
    is within 0.08 of STPSF's. Compact galaxies are the majority of bright isolated sources at this depth (job 96324)."""
    H = int(round(1.1 / im.scale)); H2 = int(round(2.2 / im.scale)); g = np.isfinite(im.d); s0 = mad(im.d[g])
    t = DAOStarFinder(fwhm=0.17 / im.scale, threshold=40 * s0)(np.nan_to_num(im.d))
    xs, ys, pk = np.array(t["xcentroid"]), np.array(t["ycentroid"]), np.array(t["peak"])
    dd = np.hypot(xs[:, None] - xs[None], ys[:, None] - ys[None]); np.fill_diagonal(dd, 1e9)
    iso = (dd.min(1) > 3.0 / im.scale) & (pk < np.percentile(pk, 90))
    yy, xx = np.mgrid[-H2:H2 + 1, -H2:H2 + 1]; rr2 = np.hypot(xx, yy)
    ann = (rr2 >= 1.65 / im.scale) & (rr2 <= H2); rr = rr2[H2 - H:H2 + H + 1, H2 - H:H2 + H + 1]
    cmin = C_STPSF[F] - 0.08
    st, keep, cs = [], [], []
    for x, y in zip(xs[iso], ys[iso]):
        ix, iy = int(round(x)), int(round(y))
        s = im.d[iy - H2:iy + H2 + 1, ix - H2:ix + H2 + 1]
        if s.shape != (2 * H2 + 1,) * 2 or not np.all(np.isfinite(s)):
            continue
        s = ndi.shift(s, (iy - y, ix - x), order=3, mode="nearest"); s = s - np.median(s[ann])
        f11 = s[rr2 <= 1.1 / im.scale].sum(); f033 = s[rr2 <= 0.33 / im.scale].sum()
        if f11 <= 0:
            continue
        cs.append(f033 / f11)
        if f033 / f11 < cmin:
            continue
        c = s[H2 - H:H2 + H + 1, H2 - H:H2 + H + 1]
        st.append(c / c[rr <= H].sum()); keep.append((x, y))
    im.c_all = float(np.median(cs)); im.c_min = cmin
    im.P = np.median(st, 0); im.H = H; im.rr = rr; im.nstar = len(st)
    im.stars = np.array(im.p2w(*np.array(keep).T)).T
    ee = lambda r: float(aperture_photometry(im.P, CircularAperture([(H, H)], r / im.scale))["aperture_sum"][0])
    im.ee033 = ee(0.33)
    # FWHM from the half-max area
    im.fwhm = 2 * np.sqrt((im.P >= im.P.max() / 2).sum() / np.pi) * im.scale
for im in IMGS:
    epsf(im); print(im.name, "stars", im.nstar, "of", "c_all", round(im.c_all, 3), "EE(0.33)", round(im.ee033, 3), "FWHM", round(im.fwhm, 3), flush=True)

# ---------------------------------------------------------------- measurements
def measure(im, d=None):
    d = im.d if d is None else d
    px, py = im.w2p(RA, DEC); xy = np.c_[px, py]
    a = aperture_photometry(np.nan_to_num(d), CircularAperture(xy, 0.33 / im.scale))["aperture_sum"]
    bk = ApertureStats(np.nan_to_num(d), CircularAnnulus(xy, 1.1 / im.scale, 1.65 / im.scale)).median
    ap = (np.array(a) - bk * np.pi * (0.33 / im.scale) ** 2) / im.ee033
    fr = im.rr <= 0.55 / im.scale; A = np.stack([im.P[fr], np.ones(fr.sum())], 1); M = np.linalg.pinv(A)
    ps = []
    for x, y in xy:
        ix, iy = int(round(x)), int(round(y)); H = im.H
        s = d[iy - H:iy + H + 1, ix - H:ix + H + 1]
        s = ndi.shift(np.nan_to_num(s), (iy - y, ix - x), order=1)   # fit at the exact sky position
        ps.append((M @ s[fr])[0])
    pixsig = mad(d[np.isfinite(d) & ~im.mask])
    return mad(ap), mad(ps), pixsig
ab = lambda s, im: -2.5 * np.log10(5 * s * im.pix_sr * 1e6 / 3631)

# flux ratio to ours from matched stars (r = 0.55" aperture, local annulus) → common calibration
def starflux(im, rd):
    px, py = im.w2p(*rd.T); xy = np.c_[px, py]
    ok = np.isfinite(px) & np.isfinite(py) & (px > 40) & (py > 40) & (px < im.d.shape[1] - 40) & (py < im.d.shape[0] - 40)
    xy = np.where(ok[:, None], xy, 50.0)
    a = np.array(aperture_photometry(np.nan_to_num(im.d), CircularAperture(xy, 0.55 / im.scale))["aperture_sum"])
    bk = ApertureStats(np.nan_to_num(im.d), CircularAnnulus(xy, 1.1 / im.scale, 1.65 / im.scale)).median
    return np.where(ok, (a - bk * np.pi * (0.55 / im.scale) ** 2) * im.pix_sr, np.nan)
rows = []
for im in IMGS:
    sa, sp, pxs = measure(im)
    fa, fb = starflux(im, ours.stars), starflux(ours, ours.stars); good = (fb > np.nanpercentile(fb, 50)); fr = np.nanmedian((fa / fb)[good])
    rows.append(dict(product=im.name, scale=im.scale, nexp_med=float(np.median(im.w2p and NAT[im.name][sel])),
                     n_star=im.nstar, c_all_sources=im.c_all, c_min=im.c_min, fwhm=im.fwhm, ee033=im.ee033, flux_ratio_to_ours=float(fr),
                     sig_ap=sa, sig_psf=sp, pix_sigma=pxs,
                     corr_ratio=sa * im.ee033 / (pxs * np.sqrt(np.pi * (0.33 / im.scale) ** 2)),
                     m5_ap=ab(sa, im), m5_psf=ab(sp, im), m5_ap_ourcal=ab(sa / fr, im), m5_psf_ourcal=ab(sp / fr, im)))
    print(json.dumps({k: (round(v, 4) if isinstance(v, float) else v) for k, v in rows[-1].items()}), flush=True)

# depth vs number of L3 visits stacked (random order, ivar weights), same positions
order = rng.permutation(len(vis)); ks = sorted(set([1, 2, 4, 8, 16, 32, len(vis)]) & set(range(1, len(vis) + 1)))
num = np.zeros((ny, nx)); den = np.zeros((ny, nx)); nsum = np.zeros((ny, nx)); vrows = []
for i, j in enumerate(order, 1):
    d, wt, n = vis[j]; g = np.isfinite(d) & (wt > 0)
    num += np.where(g, d, 0) * wt; den += np.where(g, wt, 0); nsum += n
    if i in ks:
        dk = np.where(den > 0, num / np.where(den > 0, den, 1), np.nan); dk -= np.nanmedian(dk)
        sa, sp, pxs = measure(l3, dk)
        px, py = l3.w2p(RA, DEC)
        vrows.append(dict(k=i, nexp_med=float(np.median(nsum[np.round(py).astype(int), np.round(px).astype(int)])),
                          m5_ap=ab(sa, l3), m5_psf=ab(sp, l3)))
        print("stack", vrows[-1], flush=True)
json.dump(dict(cell=CELL, filter=F, products=rows, l3_vs_k=vrows, visits=info, n_pos=int(len(sel)),
               rc_unit=rcunit), open(f"{OUT}/compare_{CELL}_{F}.json", "w"), indent=1)
np.savez_compressed(f"{OUT}/epsf_{CELL}_{F}.npz", **{f"P{i}": im.P for i, im in enumerate(IMGS)})
