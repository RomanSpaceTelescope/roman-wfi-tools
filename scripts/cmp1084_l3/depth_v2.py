"""Depth of the 9 native (0.055") f158_v2 skycell coadds vs our satjump mosaic, same sky positions.

Usage: python -I scripts/cmp1084_l3/depth_v2.py OUTDIR [--base DIR] [--filter F158] [CELL ...]
  --base: folder of <cell>/*_coadd.asdf (default s3-eschlafly/01084/f158_v2); --filter picks our mosaic + STPSF EE.

Method = scripts/depth1084_stack/compare_cell.py (v2): positions clear of sources in BOTH images
(3 sigma, dilated 0.44", 1.7" clear radius); (1) r=0.33" aperture minus 1.1-1.65" annulus median,
/ ePSF EE(0.33"); (2) PSF fit (amp + const, r<=0.55"). ePSF from STARS (concentration >= STPSF-0.08).
sigma = 1.4826 MAD over positions, per bin of local N (inputs from `context` popcount in theirs,
NEXP in ours). Also: depth predicted from their `err` array (uncorrelated), to show noise correlation.
Their flux calibration rescaled to ours by matched-star r=0.55" fluxes.
"""
import glob, json, os, sys, warnings
import numpy as np, asdf
from astropy.io import fits
from astropy.wcs import WCS
from scipy import ndimage as ndi
from photutils.aperture import CircularAperture, CircularAnnulus, aperture_photometry, ApertureStats
from photutils.detection import DAOStarFinder
warnings.simplefilter("ignore")
import argparse
_p = argparse.ArgumentParser(); _p.add_argument("out"); _p.add_argument("cells", nargs="*")
_p.add_argument("--base", default="s3-eschlafly/01084/f158_v2"); _p.add_argument("--filter", default="F158")
_p.add_argument("--ours", default="s3-nexus/01084/mosaics_full_satjump_20261212", help="folder holding our filter_<F>_n*/ mosaics")
_a = _p.parse_args(); OUT, A, FIL = _a.out, _a.base, _a.filter.upper(); os.makedirs(OUT, exist_ok=True)
CELLS = _a.cells or sorted(os.path.basename(d.rstrip("/")) for d in glob.glob(A + "/*/"))
mad = lambda a: 1.4826 * np.nanmedian(np.abs(np.asarray(a) - np.nanmedian(a)))
C_STPSF = json.load(open("notes/figures/depth1084_stack/stpsf_ee.json"))[FIL]
C_STPSF = C_STPSF["EE_0.33"] / C_STPSF["EE_1.1"]
lab = os.path.basename(glob.glob(f"{_a.ours}/filter_{FIL}_n*[0-9]")[0])
H = fits.open(f"{_a.ours}/{lab}/{lab}_bin1.fits", memmap=True)
WO = WCS(H[0].header)


def rd(af, n, dt="<f4"):
    return np.asarray(af._blocks.blocks[n["source"]].data).view(dt).reshape(n["shape"])


def popcount(ctx):
    out = np.zeros(ctx.shape[1:], np.int16)
    for p in ctx:
        out += np.unpackbits(np.ascontiguousarray(p).view(np.uint8).reshape(p.shape + (4,)), axis=-1).sum(-1).astype(np.int16)
    return out


class Img:
    def __init__(s, name, d, w, scale, n, err=None):
        s.name, s.d, s.w, s.scale, s.n, s.err = name, d, w, scale, n, err
        s.pix_sr = (scale / 206265.0) ** 2
        s.w2p = lambda r, de: w.world_to_pixel_values(r, de)
        s.p2w = lambda x, y: w.pixel_to_world_values(x, y)


def mask_of(im):
    g = np.isfinite(im.d); s0 = mad(im.d[g][::7])
    m = ndi.binary_dilation(np.nan_to_num(im.d) > 3 * s0, iterations=int(round(0.44 / im.scale))) | ~g
    return m, ndi.binary_erosion(~m, iterations=int(round(1.7 / im.scale)))


def epsf(im):
    Hh = int(round(1.1 / im.scale)); H2 = int(round(2.2 / im.scale)); g = np.isfinite(im.d); s0 = mad(im.d[g][::7])
    t = DAOStarFinder(fwhm=0.17 / im.scale, threshold=40 * s0)(np.nan_to_num(im.d))
    xs, ys, pk = np.array(t["xcentroid"]), np.array(t["ycentroid"]), np.array(t["peak"])
    from scipy.spatial import cKDTree
    dnn = cKDTree(np.c_[xs, ys]).query(np.c_[xs, ys], 2)[0][:, 1]
    iso = (dnn > 3.0 / im.scale) & (pk < np.percentile(pk, 90))
    yy, xx = np.mgrid[-H2:H2 + 1, -H2:H2 + 1]; rr2 = np.hypot(xx, yy)
    ann = (rr2 >= 1.65 / im.scale) & (rr2 <= H2); rr = rr2[H2 - Hh:H2 + Hh + 1, H2 - Hh:H2 + Hh + 1]
    st, keep = [], []
    for x, y in zip(xs[iso], ys[iso]):
        ix, iy = int(round(x)), int(round(y))
        s = im.d[iy - H2:iy + H2 + 1, ix - H2:ix + H2 + 1]
        if s.shape != (2 * H2 + 1,) * 2 or not np.all(np.isfinite(s)): continue
        s = ndi.shift(s.astype(float), (iy - y, ix - x), order=3, mode="nearest"); s -= np.median(s[ann])
        f11 = s[rr2 <= 1.1 / im.scale].sum(); f033 = s[rr2 <= 0.33 / im.scale].sum()
        if f11 <= 0 or f033 / f11 < C_STPSF - 0.08: continue
        c = s[H2 - Hh:H2 + Hh + 1, H2 - Hh:H2 + Hh + 1]; st.append(c / c[rr <= Hh].sum()); keep.append((x, y))
    im.P = np.median(st, 0); im.H = Hh; im.rr = rr; im.nstar = len(st)
    im.stars = np.array(im.p2w(*np.array(keep).T)).T
    im.ee033 = float(aperture_photometry(im.P, CircularAperture([(Hh, Hh)], 0.33 / im.scale))["aperture_sum"][0])
    im.fwhm = 2 * np.sqrt((im.P >= im.P.max() / 2).sum() / np.pi) * im.scale


def measure(im, RA, DEC):
    px, py = im.w2p(RA, DEC); xy = np.c_[px, py]; d = np.nan_to_num(im.d)
    r = 0.33 / im.scale
    a = np.array(aperture_photometry(d, CircularAperture(xy, r))["aperture_sum"])
    bk = ApertureStats(d, CircularAnnulus(xy, 1.1 / im.scale, 1.65 / im.scale)).median
    ap = (a - bk * np.pi * r * r) / im.ee033
    fr = im.rr <= 0.55 / im.scale; M = np.linalg.pinv(np.stack([im.P[fr], np.ones(fr.sum())], 1))
    ps = []
    for x, y in xy:
        ix, iy = int(round(x)), int(round(y)); Hh = im.H
        s = ndi.shift(d[iy - Hh:iy + Hh + 1, ix - Hh:ix + Hh + 1].astype(float), (iy - y, ix - x), order=1)
        ps.append((M @ s[fr])[0])
    pe = None
    if im.err is not None:   # uncorrelated prediction: sqrt(sum err^2 in aperture)/EE
        e2 = np.nan_to_num(im.err.astype(float) ** 2)
        pe = np.sqrt(np.array(aperture_photometry(e2, CircularAperture(xy, r))["aperture_sum"])) / im.ee033
    return ap, np.array(ps), pe


def starflux(im, rd_):
    px, py = im.w2p(*rd_.T); ok = (px > 40) & (py > 40) & (px < im.d.shape[1] - 40) & (py < im.d.shape[0] - 40)
    xy = np.where(ok[:, None], np.c_[px, py], 50.0); d = np.nan_to_num(im.d)
    a = np.array(aperture_photometry(d, CircularAperture(xy, 0.55 / im.scale))["aperture_sum"])
    bk = ApertureStats(d, CircularAnnulus(xy, 1.1 / im.scale, 1.65 / im.scale)).median
    return np.where(ok, (a - bk * np.pi * (0.55 / im.scale) ** 2) * im.pix_sr, np.nan)


ab = lambda s, im: -2.5 * np.log10(5 * s * im.pix_sr * 1e6 / 3631)
rng = np.random.default_rng(1084)
for cell in CELLS:
  try:
      fl = glob.glob(f"{A}/{cell}/*_coadd.asdf")
      if not fl: print(cell, "no coadd"); continue
      f = fl[0]
      af = asdf.open(f, lazy_load=True, memmap=True, _force_raw_types=True); r = af["roman"]; wi = r["meta"]["wcsinfo"]
      d = rd(af, r["data"]).astype(np.float32); e = rd(af, r["err"]).astype(np.float32); wt = rd(af, r["weight"])
      n_t = popcount(rd(af, r["context"], "<i4"))
      bad = ~(wt > 0) | ~np.isfinite(d); d[bad] = np.nan; e[bad] = np.nan
      n = d.shape[0]; th = np.deg2rad(wi["orientation"]); sc = wi["pixel_scale"]
      R = np.array([[np.cos(th), -np.sin(th)], [np.sin(th), np.cos(th)]])
      w = WCS(naxis=2); w.wcs.ctype = ["RA---TAN", "DEC--TAN"]; w.wcs.crval = [wi["ra"], wi["dec"]]
      w.wcs.crpix = [(n + 1) / 2, (n + 1) / 2]; w.wcs.cd = sc * np.array([[-1, 0], [0, 1]]) @ R
      th_ = Img("theirs (romancal drizzle 0.055\", pixfrac 0.5)", d - np.nanmedian(d[::7, ::7]), w, sc * 3600, n_t, e)
      cra, cde = w.pixel_to_world_values(np.array([0, n - 1, 0, n - 1]), np.array([0, 0, n - 1, n - 1]))
      ox, oy = WO.world_to_pixel_values(cra, cde)
      x0, x1, y0, y1 = int(ox.min()) - 5, int(ox.max()) + 6, int(oy.min()) - 5, int(oy.max()) + 6
      od = np.array(H[0].data[y0:y1, x0:x1], np.float32); on = np.array(H["NEXP"].data[y0:y1, x0:x1])
      ou = Img("ours (roman-mosaic satjump 0.11\")", od - np.nanmedian(od[::5, ::5]), WO[y0:y1, x0:x1], 0.11, on)
      IM = [th_, ou]
      for im in IM:
          im.mask, im.clear = mask_of(im); epsf(im)
          print(cell, im.name, "stars", im.nstar, "EE033", round(im.ee033, 3), "FWHM", round(im.fwhm, 3), flush=True)
      rx, ry = rng.uniform(100, n - 100, 60000), rng.uniform(100, n - 100, 60000); RA, DEC = w.pixel_to_world_values(rx, ry)
      ok = np.ones(rx.size, bool); NN = {}
      for im in IM:
          px, py = im.w2p(RA, DEC); ix, iy = np.round(px).astype(int), np.round(py).astype(int)
          inb = (ix > 40) & (iy > 40) & (ix < im.d.shape[1] - 40) & (iy < im.d.shape[0] - 40); ok &= inb
          ix, iy = np.clip(ix, 0, im.d.shape[1] - 1), np.clip(iy, 0, im.d.shape[0] - 1)
          ok &= im.clear[iy, ix]; NN[im.name] = im.n[iy, ix].astype(float)
      sel = np.nonzero(ok)[0]; sel = rng.choice(sel, min(4000, sel.size), replace=False)
      RA, DEC = RA[sel], DEC[sel]
      fa, fb = starflux(th_, ou.stars), starflux(ou, ou.stars); g = fb > np.nanpercentile(fb, 50)
      fr = float(np.nanmedian((fa / fb)[g]))
      res = {im.name: measure(im, RA, DEC) for im in IM}
      nt, no = NN[th_.name][sel], NN[ou.name][sel]
      edges = np.unique(np.percentile(no, np.linspace(0, 100, 7)).round())
      bins = []
      for lo, hi in zip(edges[:-1], edges[1:]):
          k = (no >= lo) & (no <= hi)
          if k.sum() < 80: continue
          row = dict(n_ours=float(np.median(no[k])), n_theirs=float(np.median(nt[k])), npos=int(k.sum()))
          for im, tag in ((th_, "t"), (ou, "o")):
              ap, ps, pe = res[im.name]; cal = fr if tag == "t" else 1.0
              row[f"m5ap_{tag}"] = ab(mad(ap[k]) / cal, im); row[f"m5psf_{tag}"] = ab(mad(ps[k]) / cal, im)
              if pe is not None: row[f"m5err_{tag}"] = ab(np.median(pe[k]) / cal, im)
          bins.append(row); print(cell, json.dumps({a: round(b, 3) for a, b in row.items()}), flush=True)
      out = dict(cell=cell, flux_ratio_theirs_over_ours=fr, npos=int(len(sel)), bins=bins,
                 prod={im.name: dict(nstar=im.nstar, ee033=im.ee033, fwhm=im.fwhm, pix_sigma=float(mad(im.d[~im.mask][::3])))
                       for im in IM})
      for im, tag in ((th_, "t"), (ou, "o")):
          ap, ps, pe = res[im.name]; cal = fr if tag == "t" else 1.0
          out[f"m5ap_{tag}"] = ab(mad(ap) / cal, im); out[f"m5psf_{tag}"] = ab(mad(ps) / cal, im)
          out[f"corr_{tag}"] = float(mad(ap) * im.ee033 / (out["prod"][im.name]["pix_sigma"] * np.sqrt(np.pi * (0.33 / im.scale) ** 2)))
          if pe is not None: out["m5err_t"] = ab(np.median(pe) / cal, im)
      print(cell, "SUMMARY", json.dumps({k: v for k, v in out.items() if k not in ("bins", "prod")}), flush=True)
      json.dump(out, open(f"{OUT}/depth_{cell}.json", "w"), indent=1)
      np.savez_compressed(f"{OUT}/raw_{cell}.npz", nt=nt, no=no, **{f"{t}_{i}": v for t, im in (("t", th_), ("o", ou))
                          for i, v in zip(("ap", "psf"), res[im.name][:2])})
      del d, e, wt, n_t, th_, ou, IM, res; af.close()
  except Exception as ex:
    print(cell, "FAILED", repr(ex), flush=True)
