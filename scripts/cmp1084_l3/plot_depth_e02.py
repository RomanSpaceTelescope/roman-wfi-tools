"""Pool depth_v2.py outputs over many skycells, per filter. Usage: python -I plot_depth_e02.py INDIR OUTDIR F158 F184"""
import glob, json, sys, numpy as np, matplotlib; matplotlib.use("Agg"); import matplotlib.pyplot as plt
plt.rcParams.update({"font.family": "serif"})
IN, OUT, FS = sys.argv[1], sys.argv[2], sys.argv[3:]
fig, ax = plt.subplots(len(FS), 3, figsize=(15, 4.2 * len(FS)), squeeze=False)
for i, F in enumerate(FS):
    J = [json.load(open(f)) for f in sorted(glob.glob(f"{IN}/{F.lower()}/depth_*.json"))]
    B = [b for j in J for b in j["bins"]]; n = np.array([b["n_ours"] for b in B])
    g = lambda k: np.array([b[k] for b in B])
    for c, (k, lab) in enumerate((("ap", "r=0.33″ aperture"), ("psf", "PSF fit"))):
        a = ax[i, c]; a.scatter(n, g(f"m5{k}_o"), s=6, c="C0", alpha=.4, label="ours satjump 0.11″")
        a.scatter(n, g(f"m5{k}_t"), s=6, c="C3", alpha=.4, label="e02 romancal 0.055″")
        for col, t in (("C0", "o"), ("C3", "t")):   # 1.25 log N law fits
            ok = n > 0; p = np.polyfit(np.log10(n[ok]), g(f"m5{k}_{t}")[ok], 1); xx = np.geomspace(n[ok].min(), n.max())
            a.plot(xx, np.polyval(p, np.log10(xx)), c=col, lw=2, label=f"fit slope {p[0]:.2f} mag/dex")
        a.set_xscale("log"); a.set_xlabel("exposures (our NEXP)"); a.set_ylabel("5σ AB"); a.set_title(f"{F}: {lab}"); a.legend(fontsize=8)
    a = ax[i, 2]; a.scatter(n, g("m5ap_t") - g("m5ap_o"), s=6, c="C1", alpha=.5, label="aperture")
    a.scatter(n, g("m5psf_t") - g("m5psf_o"), s=6, c="C4", alpha=.5, label="PSF")
    a.scatter(n, g("m5err_t") - g("m5ap_t"), s=6, c="C2", alpha=.5, label="err prediction − measured (ap)")
    a.axhline(0, c="k", lw=.8); a.set_xscale("log"); a.set_xlabel("exposures"); a.set_ylabel("Δmag (e02 − ours)"); a.legend(fontsize=8)
    a.set_title(f"{F}: e02 − ours ({len(J)} skycells)")
    k = ["m5ap_t", "m5ap_o", "m5psf_t", "m5psf_o", "m5err_t", "corr_t", "corr_o", "flux_ratio_theirs_over_ours"]
    v = {x: np.array([j[x] for j in J]) for x in k}; dap = v["m5ap_t"] - v["m5ap_o"]; dps = v["m5psf_t"] - v["m5psf_o"]
    print(F, len(J), "cells |", " ".join(f"{x}={np.median(v[x]):.3f}" for x in k),
          f"| d_ap med {np.median(dap):+.3f} [{np.percentile(dap,16):+.3f},{np.percentile(dap,84):+.3f}]",
          f"d_psf med {np.median(dps):+.3f} [{np.percentile(dps,16):+.3f},{np.percentile(dps,84):+.3f}]",
          f"err-ap {np.median(v['m5err_t']-v['m5ap_t']):+.3f}", "| bins N:", int(n.min()), int(np.median(n)), int(n.max()))
    for lo, hi in ((0, 30), (30, 60), (60, 100), (100, 1e9)):
        s = (n >= lo) & (n < hi)
        if s.sum(): print(f"  N {lo}-{hi}: {s.sum()} bins, ap t/o {np.median(g('m5ap_t')[s]):.2f}/{np.median(g('m5ap_o')[s]):.2f}, psf t/o {np.median(g('m5psf_t')[s]):.2f}/{np.median(g('m5psf_o')[s]):.2f}")
fig.suptitle("PID 1084 e02 skycells (romancal, pixfrac 0.7) vs our satjump mosaics: 5σ depth at the same empty-sky positions")
fig.tight_layout(); fig.savefig(f"{OUT}/depth_e02_vs_ours.png", dpi=120)
