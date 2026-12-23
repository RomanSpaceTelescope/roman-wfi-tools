"""Depth vs each product's OWN exposure count (e02 = plan-02 subset) + residual from our m5(N) fit.
Usage: python -I plot_depth_e02_ownN.py INDIR OUTDIR F158 F184"""
import glob, json, sys, numpy as np, matplotlib; matplotlib.use("Agg"); import matplotlib.pyplot as plt
plt.rcParams.update({"font.family": "serif"})
IN, OUT, FS = sys.argv[1], sys.argv[2], sys.argv[3:]
fig, ax = plt.subplots(len(FS), 3, figsize=(15, 4.2 * len(FS)), squeeze=False)
for i, F in enumerate(FS):
    J = [json.load(open(f)) for f in sorted(glob.glob(f"{IN}/{F.lower()}/depth_*.json"))]
    B = [b for j in J for b in j["bins"]]; g = lambda k: np.array([b.get(k, np.nan) for b in B], float)
    no, nt = g("n_ours"), g("n_theirs")
    print(F, len(J), "cells,", len(B), "bins")
    for c, k in enumerate(("ap", "psf")):
        a = ax[i, c]; yo, yt = g(f"m5{k}_o"), g(f"m5{k}_t"); okt = np.isfinite(yt) & (nt > 0); oko = np.isfinite(yo) & (no > 0)
        a.scatter(no[oko], yo[oko], s=5, c="C0", alpha=.3, label="ours (all visits) vs our NEXP")
        a.scatter(nt[okt], yt[okt], s=5, c="C3", alpha=.3, label="e02 (plan 02 only) vs its N")
        p = np.polyfit(np.log10(no[oko]), yo[oko], 1); xx = np.geomspace(3, 200)
        a.plot(xx, np.polyval(p, np.log10(xx)), "C0", lw=2, label=f"ours fit {p[0]:.2f} mag/dex (extrapolated <{int(no[oko].min())})")
        a.plot(xx, np.polyval([1.25, np.polyval(p, 2) - 2.5], np.log10(xx)), "k:", lw=1, label="√N from ours at N=100")
        a.set_xscale("log"); a.set_xlabel("exposures in the stack"); a.set_ylabel("5σ AB"); a.legend(fontsize=7)
        a.set_title(f"{F}: {'r=0.33″ aperture' if k=='ap' else 'PSF fit'}")
        r = yt[okt] - np.polyval(p, np.log10(nt[okt]))
        print(f"  {k}: e02 median N {np.median(nt[okt]):.0f}, m5 {np.median(yt[okt]):.2f}; e02 - ours-law(at same N) = {np.median(r):+.3f} (16-84 {np.percentile(r,16):+.2f},{np.percentile(r,84):+.2f}); ours at same positions {np.median(yo[okt]):.2f} (N {np.median(no[okt]):.0f})")
        if k == "ap": ax[i, 2].hist(r, 40, histtype="step", color="C1", lw=2, label="aperture")
        else: ax[i, 2].hist(r, 40, histtype="step", color="C4", lw=2, label="PSF")
    e = g("m5err_t") - g("m5ap_t"); e = e[np.isfinite(e)]
    ax[i, 2].hist(e, 40, histtype="step", color="C2", lw=2, label="err prediction − measured (ap)")
    print(f"  err-array optimism (ap) {np.median(e):+.3f}; noise corr e02 {np.nanmedian([j['corr_t'] for j in J]):.2f} ours {np.nanmedian([j['corr_o'] for j in J]):.2f}; flux ratio {np.nanmedian([j['flux_ratio_theirs_over_ours'] for j in J]):.3f}")
    ax[i, 2].axvline(0, c="k", lw=.8); ax[i, 2].set_xlabel("Δmag: e02 − our m5(N) law at e02's N"); ax[i, 2].legend(fontsize=8)
    ax[i, 2].set_title(f"{F}: per-exposure efficiency ({len(J)} skycells)")
fig.suptitle("PID 1084 e02 skycells (romancal drizzle 0.055″, pixfrac 0.7, plan-02 visits) vs our satjump mosaics, same empty-sky positions")
fig.tight_layout(); fig.savefig(f"{OUT}/depth_e02_ownN.png", dpi=120)
