"""Paper figure: 5σ point-source depth vs integration time, aperture and PSF fit (v2 block QA).
usage: python -I scripts/paper1084/fig_depth_law.py QA_V2_DIR EXPTIME_DIR CELL_DIR OUT_STEM
QA_V2_DIR: *_blocks_v2.csv (scripts/depth1084_stack/qa_blocks_v2.py); CELL_DIR: paper_depth_table_v2.csv + compare_*.json
+ stpsf_ee.json (notes/depth1084_paper_depths_2026-12-17.md, v2). Skycell checks shown for the aperture only (circles):
the skycell PSF fit interpolates the noise and is biased deep, so it is not plotted."""
import glob, json, os, sys
import numpy as np, pandas as pd
from astropy.io import fits
import matplotlib; matplotlib.use("Agg"); import matplotlib.pyplot as plt
plt.rcParams.update({"font.family": "serif", "mathtext.fontset": "dejavuserif", "font.size": 9})
qa, ed, cd, out = sys.argv[1:5]
COL = {"F087": "#3b4cc0", "F106": "#2a9df4", "F129": "#2ca02c", "F158": "#ff7f0e", "F184": "#c0392b"}
T2 = pd.read_csv(f"{cd}/paper_depth_table_v2.csv").set_index("filter")
EE = json.load(open(f"{cd}/stpsf_ee.json"))
CELLS = {json.load(open(p))["filter"]: json.load(open(p)) for p in glob.glob(f"{cd}/compare_*.json")}


def binned(b, key):
    b = b.sort_values("t_h"); o, cur = [], []
    for _, g in b.groupby(np.round(np.log10(b.t_h) * 40)):
        cur.append(g)
        if sum(len(x) for x in cur) >= 10: o.append(pd.concat(cur)); cur = []
    if cur and o: o[-1] = pd.concat([o[-1]] + cur)
    return pd.DataFrame([dict(t=x.t_h.median(), med=x[key].median(), lo=x[key].quantile(.16), hi=x[key].quantile(.84)) for x in o])


fig, axs = plt.subplots(1, 2, figsize=(7.1, 3.3), sharey=True)
for p in sorted(glob.glob(f"{qa}/*_blocks_v2.csv")):
    lab = os.path.basename(p)[:-14]; F = lab.split("_")[1]; c = COL[F]
    b = pd.read_csv(p); T = fits.getdata(f"{ed}/exptime_{lab}_bin8.fits")
    b["t_h"] = [np.nanmean(T[y // 8:y // 8 + 64, x // 8:x // 8 + 64]) / 3600 for x, y in zip(b.x0, b.y0)]
    b = b[np.isfinite(b.t_h) & (b.t_h > 0)]
    for ax, kk in zip(axs, ("ap", "psf")):
        g = binned(b, f"depth5_{kk}"); m1, s = T2.loc[F, f"m5_1h_{kk}"], T2.loc[F, f"slope_{kk}"]
        ax.fill_between(g.t, g.lo, g.hi, color=c, alpha=.18, lw=0)
        ax.plot(g.t, g.med, "o", c=c, ms=2.2)
        tt = np.geomspace(g.t.min(), g.t.max(), 40)
        ax.plot(tt, m1 + s * np.log10(tt), "-", c=c, lw=1.2, label=f"{F}: ${m1:.2f}+{s:.2f}\\,\\log t$")
        ax.plot(tt, m1 + 1.25 * np.log10(tt), ":", c=c, lw=.7, alpha=.8)
    o = CELLS[F]["products"][0]; tcell = T2.loc[F, "t_cell_h"]
    axs[0].plot([tcell], [o["m5_ap"] + 2.5 * np.log10(EE[F]["EE_1.1"])], "o", mfc="none", mec="k", ms=6, mew=1.0)
axs[0].plot([], [], "o", mfc="none", mec="k", ms=6, label="skycell check")
for ax, ttl in zip(axs, ("(a) 0.33″ aperture", "(b) PSF fit")):
    ax.set_xscale("log"); ax.set_xlabel("integration time $t$ (h)"); ax.grid(alpha=.3, lw=.4, which="both")
    ax.set_title(ttl, fontsize=9); ax.legend(frameon=False, fontsize=6.5, loc="lower right")
axs[0].set_ylabel(r"5$\sigma$ point-source depth, total flux (AB)")
fig.tight_layout()
for e in ("pdf", "png"): fig.savefig(f"{out}.{e}", dpi=200)
print("wrote", out)
