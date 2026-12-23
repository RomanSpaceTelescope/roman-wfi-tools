"""Paper depth table + figure v2 (stellar ePSF, local background), PID 1084 deep mosaics.

python -I scripts/depth1084_stack/paper_depths_v2.py QA_V2_DIR EXPTIME_DIR CELL_DIR OUT_DIR

Per filter: blocks_v2 (aperture and PSF-fit 5 sigma, total flux) + exposure time per block → fit m5(t) = m1h + s log10(t/1 h)
for both; depth map = law(exposure-time map, t >= one 294 s exposure) → area vs depth, median, 16-84 %, deepest 1 %.
Checks written to the table: cell direct depth − law at the cell's exposure time; ours − MAST L3 in the cell.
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
B8 = (8 * 0.11 / 3600) ** 2


def binned(b, key):
    b = b.sort_values("t_h").reset_index(drop=True); o, cur = [], []
    for _, g in b.groupby(np.round(np.log10(b.t_h) * 40)):
        cur.append(g)
        if sum(len(x) for x in cur) >= 10: o.append(pd.concat(cur)); cur = []
    if cur and o: o[-1] = pd.concat([o[-1]] + cur)
    return pd.DataFrame([dict(t=x.t_h.median(), med=x[key].median(), lo=x[key].quantile(.16), hi=x[key].quantile(.84), n=len(x)) for x in o])


rows = []
fig, (a1, a2) = plt.subplots(1, 2, figsize=(12.5, 5))
for p in sorted(glob.glob(f"{qa}/*_blocks_v2.csv")):
    lab = os.path.basename(p)[:-14]; f = lab.split("_")[1]; c = col[f]; C = CELLS[f]; o = C["products"][0]
    b = pd.read_csv(p); T = fits.getdata(f"{ed}/exptime_{lab}_bin8.fits"); Nm = fits.getdata(f"{ed}/nexp_{lab}_bin8.fits")
    b["t_h"] = [np.nanmean(T[y // 8:y // 8 + 64, x // 8:x // 8 + 64]) / 3600 for x, y in zip(b.x0, b.y0)]
    b = b[np.isfinite(b.t_h) & (b.t_h > 0) & np.isfinite(b.depth5_ap) & np.isfinite(b.depth5_psf)]
    tm = T[np.isfinite(T) & (T >= 290)] / 3600
    r = dict(filter=f, area_deg2=round(tm.size * B8, 3), t_med_h=round(np.median(tm), 2), t_max_h=round(np.percentile(tm, 99.5), 2), n_blocks=len(b))
    tcell = np.nanmedian(T[Nm == o["nexp_med"]]) / 3600
    for key, kk, ls in (("depth5_ap", "ap", "-"), ("depth5_psf", "psf", ":")):
        g = binned(b, key); s, m1 = np.polyfit(np.log10(g.t), g.med, 1, w=np.sqrt(g.n))
        res = b[key] - (m1 + s * np.log10(b.t_h)); dm = np.sort(m1 + s * np.log10(tm))[::-1]
        cell = o[f"m5_{kk}"] + 2.5 * np.log10(EE[f]["EE_1.1"])
        r.update({f"m5_1h_{kk}": round(m1, 2), f"slope_{kk}": round(s, 2), f"scatter_{kk}": round(1.4826 * np.median(np.abs(res - res.median())), 2),
                  f"{kk}_med": round(np.median(dm), 2), f"{kk}_16": round(np.percentile(dm, 16), 2), f"{kk}_84": round(np.percentile(dm, 84), 2),
                  f"{kk}_deep1pc": round(np.percentile(dm, 99), 2), f"cell_minus_law_{kk}": round(cell - (m1 + s * np.log10(tcell)), 2)})
        tt = np.geomspace(tm.min(), tm.max(), 50)
        a1.plot(tt, m1 + s * np.log10(tt), ls, c=c, lw=1.8 if kk == "ap" else 1.5,
                label=f"{f} {kk}: {m1:.2f} + {s:.2f} log t" if kk == "ap" else f"{f} psf: {m1:.2f} + {s:.2f} log t")
        if kk == "psf": a1.plot([tcell], [cell], "*", c=c, ms=12, mec="k")
        else: a1.plot([tcell], [cell], "o", c=c, ms=7, mec="k")
        ii = np.unique(np.geomspace(1, len(dm), 2000).astype(int)) - 1
        a2.plot(dm[ii], (ii + 1) * B8, ls, c=c, lw=1.8 if kk == "ap" else 1.5, label=f"{f} {kk}")
    a1.scatter(b.t_h, b.depth5_ap, s=3, c=c, alpha=.2, lw=0, rasterized=True)
    r.update(t_cell_h=round(tcell, 2), check_cell=C["cell"], ee033_star=round(o["ee033"], 3), n_epsf_stars=o["n_star"],
             c_stpsf=round(EE[f]["EE_0.33"] / EE[f]["EE_1.1"], 3),
             **{"ours_minus_" + pp["product"].split(" (")[0].replace(" ", "_").replace(",", "") + "_" + kk:
                round(o[f"m5_{kk}"] - pp[f"m5_{kk}_ourcal"], 2) for pp in C["products"][1:] for kk in ("ap", "psf")})
    rows.append(r)
a1.set_xscale("log"); a1.set_xlabel("exposure time [h]"); a1.set_ylabel("5σ point-source depth, total flux [AB]")
a1.set_title("lines: fit to blocks (solid aperture r=0.33\", dotted PSF fit); ○ ★ skycell checks", fontsize=9)
a1.legend(fontsize=7, loc="lower right", ncol=2); a1.grid(alpha=.3)
a2.set_xlabel("5σ point-source depth [AB]"); a2.set_ylabel("area deeper than this [deg²]"); a2.set_yscale("log"); a2.set_ylim(1e-3, None)
a2.legend(fontsize=7, ncol=2); a2.grid(alpha=.3)
fig.tight_layout(); fig.savefig(f"{out}/paper_depth_v2.png", dpi=150); fig.savefig(f"{out}/paper_depth_v2.pdf")
df = pd.DataFrame(rows); df.to_csv(f"{out}/paper_depth_table_v2.csv", index=False)
pd.set_option("display.width", 250); print(df.T.to_string())
