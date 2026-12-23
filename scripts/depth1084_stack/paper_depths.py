"""Paper depth table + figures for PID 1084 from (i) QA blocks, (ii) exposure-time maps, (iii) per-filter skycell checks.

python -I scripts/depth1084_stack/paper_depths.py QA_DIR EXPTIME_DIR CELL_DIR OUT_DIR

Steps per filter
  1. QA block depth (r=0.33" random apertures, divided by the bright-star apcorr r3/r10) is re-based on
     the ePSF enclosed energy measured in the skycell check (ours, ee033 = EE(0.33")/EE(1.1")), then to total
     flux with STPSF EE(1.1")/EE(6"):  m = m_QA - 2.5 log10(apcorr_QA / ee033) + 2.5 log10(EE_1.1)
  2. t per block from the exposure-time map (bin8) → fit m5_ap(t) = m1h + s log10(t / 1 h) on binned medians.
  3. PSF-fit depth = aperture depth + d_psf, d_psf = m5_psf - m5_ap of OUR mosaic in the skycell check.
  4. Depth map = law(exptime map) → area brighter than m, median and 16-84 % over the footprint.
  5. Stack check: ours - MAST L3 (and romancal drizzle where present) in the skycell.
"""
import glob, json, os, sys
import numpy as np, pandas as pd
from astropy.io import fits
import matplotlib; matplotlib.use("Agg"); import matplotlib.pyplot as plt
plt.rcParams.update({"font.family": "serif", "font.size": 11})

qa, ed, cd, out = sys.argv[1:5]; os.makedirs(out, exist_ok=True)
col = dict(F087="#3b4cc0", F106="#2c9fb8", F129="#3aa655", F158="#e0a100", F184="#c0392b")
EE = json.load(open(f"{cd}/stpsf_ee.json"))
CELLS = {json.load(open(p))["filter"]: json.load(open(p)) for p in glob.glob(f"{cd}/compare_*.json")}
BIN8_DEG2 = (8 * 0.11 / 3600) ** 2


def binned(b, nmin=10):
    b = b.sort_values("t_h").reset_index(drop=True); out, cur = [], []
    for _, g in b.groupby(np.round(np.log10(b.t_h) * 40)):
        cur.append(g)
        if sum(len(x) for x in cur) >= nmin: out.append(pd.concat(cur)); cur = []
    if cur and out: out[-1] = pd.concat([out[-1]] + cur)
    return pd.DataFrame([dict(t=x.t_h.median(), med=x.m.median(), lo=x.m.quantile(.16), hi=x.m.quantile(.84), n=len(x)) for x in out])


rows, curves = [], {}
fig, (a1, a2) = plt.subplots(1, 2, figsize=(12.5, 5))
for p in sorted(glob.glob(f"{qa}/*_blocks.csv")):
    lab = os.path.basename(p)[:-11]; f = lab.split("_")[1]
    if f not in CELLS:
        print("no skycell check for", f); continue
    C = CELLS[f]; ours = C["products"][0]
    apc = json.load(open(f"{qa}/{lab}_apcorr.json"))["apcorr_r3_over_r10"]
    shift = -2.5 * np.log10(apc / ours["ee033"]) + 2.5 * np.log10(EE[f]["EE_1.1"])
    b = pd.read_csv(p); T = fits.getdata(f"{ed}/exptime_{lab}_bin8.fits")
    b["t_h"] = [np.nanmean(T[y // 8:y // 8 + 64, x // 8:x // 8 + 64]) / 3600 for x, y in zip(b.x0, b.y0)]
    b = b[np.isfinite(b.t_h) & (b.t_h > 0) & np.isfinite(b.depth5_ab)].copy(); b["m"] = b.depth5_ab + shift
    g = binned(b)
    s, m1 = np.polyfit(np.log10(g.t), g.med, 1, w=np.sqrt(g.n))
    resid = (b.m - (m1 + s * np.log10(b.t_h))); rms = 1.4826 * np.median(np.abs(resid - resid.median()))
    dpsf = ours["m5_psf"] - ours["m5_ap"]
    # depth map from the law
    tm = T[np.isfinite(T) & (T >= 290)] / 3600          # at least one full 294 s exposure
    dm = m1 + s * np.log10(tm)
    curves[f] = np.sort(dm)[::-1]
    chk = {pp["product"].split(" (")[0]: ours["m5_ap"] - pp["m5_ap_ourcal"] for pp in C["products"][1:]}
    rows.append(dict(filter=f, area_deg2=round(tm.size * BIN8_DEG2, 3), t_med_h=round(np.median(tm), 2), t_max_h=round(np.percentile(tm, 99.5), 2),
                     m5_1h_ap=round(m1, 2), slope=round(s, 2), scatter=round(rms, 2), d_psf=round(dpsf, 2),
                     ap_med=round(np.median(dm), 2), ap_16=round(np.percentile(dm, 16), 2), ap_84=round(np.percentile(dm, 84), 2),
                     ap_deep1pc=round(np.percentile(dm, 99), 2), psf_med=round(np.median(dm) + dpsf, 2),
                     psf_deep1pc=round(np.percentile(dm, 99) + dpsf, 2),
                     shift_applied=round(shift, 3), apcorr_qa=round(apc, 3), ee033_epsf=round(ours["ee033"], 3),
                     ee11_stpsf=round(EE[f]["EE_1.1"], 3), ee033_stpsf_rel=round(EE[f]["EE_0.33"] / EE[f]["EE_1.1"], 3),
                     check_cell=C["cell"], **{f"ours_minus_{k.replace(' ', '_')}": round(v, 2) for k, v in chk.items()}))
    c = col[f]
    a1.scatter(b.t_h, b.m, s=3, c=c, alpha=.25, lw=0, rasterized=True)
    a1.fill_between(g.t, g.lo, g.hi, color=c, alpha=.2, lw=0)
    tt = np.geomspace(tm.min(), tm.max(), 50)
    a1.plot(tt, m1 + s * np.log10(tt), "-", c=c, lw=1.8, label=f"{f}: {m1:.2f} + {s:.2f} log t  (PSF +{dpsf:.2f})")
    a1.plot(tt, m1 + s * np.log10(tt) + dpsf, ":", c=c, lw=1.4)
    ii = np.unique(np.geomspace(1, len(curves[f]), 2000).astype(int)) - 1   # thin to 2000 points
    area = (ii + 1) * BIN8_DEG2; cv = curves[f][ii]
    a2.plot(cv, area, "-", c=c, lw=1.8, label=f"{f} aperture")
    a2.plot(cv + dpsf, area, ":", c=c, lw=1.6)
a1.set_xscale("log"); a1.set_xlabel("exposure time [h]"); a1.set_ylabel("5σ point-source depth, total flux [AB]")
a1.legend(fontsize=7.5, loc="lower right", title="solid: r=0.33\" aperture; dotted: PSF fit", title_fontsize=7.5); a1.grid(alpha=.3)
a2.set_xlabel("5σ point-source depth [AB]"); a2.set_ylabel("area deeper than this [deg²]"); a2.set_yscale("log")
a2.set_ylim(1e-3, None); a2.legend(fontsize=8); a2.grid(alpha=.3)
a2.set_title("solid: aperture; dotted: PSF fit", fontsize=9)
fig.tight_layout(); fig.savefig(f"{out}/paper_depth_law_area.png", dpi=150); fig.savefig(f"{out}/paper_depth_law_area.pdf")
df = pd.DataFrame(rows); df.to_csv(f"{out}/paper_depth_table.csv", index=False)
pd.set_option("display.width", 250); print(df.T.to_string())
