"""e02 (romancal) vs our epoch mosaic built from the SAME exposures: per-bin depth scatter + Δ histograms.
Usage: python -I plot_depth_matched.py INDIR OUTDIR F158 F184"""
import glob, json, sys, numpy as np, matplotlib; matplotlib.use("Agg"); import matplotlib.pyplot as plt
plt.rcParams.update({"font.family": "serif"})
IN, OUT, FS = sys.argv[1], sys.argv[2], sys.argv[3:]
fig, ax = plt.subplots(len(FS), 3, figsize=(15, 4.3 * len(FS)), squeeze=False)
for i, F in enumerate(FS):
    J = [json.load(open(f)) for f in sorted(glob.glob(f"{IN}/{F.lower()}/depth_*.json"))]
    B = [b for j in J for b in j["bins"]]; g = lambda k: np.array([b.get(k, np.nan) for b in B], float); n = g("n_ours")
    for c, k in enumerate(("ap", "psf")):
        a = ax[i, c]; t, o = g(f"m5{k}_t"), g(f"m5{k}_o"); sc = a.scatter(o, t, c=n, s=8, cmap="viridis")
        lo, hi = np.nanpercentile(np.r_[t, o], [0.5, 99.5]); a.plot([lo, hi], [lo, hi], "k-", lw=.8)
        a.set_xlim(lo, hi); a.set_ylim(lo, hi); plt.colorbar(sc, ax=a, label="exposures")
        d = t - o; a.set_title(f"{F} {'r=0.33″ aperture' if k=='ap' else 'PSF fit'}: e02 − ours = {np.nanmedian(d):+.3f}")
        a.set_xlabel("ours plan02 epoch mosaic 5σ AB"); a.set_ylabel("e02 romancal 5σ AB")
        ax[i, 2].hist(d[np.isfinite(d)], np.linspace(-.5, .3, 60), histtype="step", lw=2, label=f"{k}: median {np.nanmedian(d):+.3f}")
    e = g("m5err_t") - g("m5ap_t"); ax[i, 2].hist(e[np.isfinite(e)], np.linspace(-.5, .7, 60), histtype="step", lw=2, color="C2",
                                                  label=f"e02 err pred − measured: {np.nanmedian(e):+.2f}")
    ax[i, 2].axvline(0, c="k", lw=.8); ax[i, 2].legend(fontsize=8); ax[i, 2].set_xlabel("Δmag"); ax[i, 2].set_title(f"{F}: {len(J)} skycells, {len(B)} N-bins")
    fr = np.nanmedian([j["flux_ratio_theirs_over_ours"] for j in J]); ct = np.nanmedian([j["corr_t"] for j in J]); co = np.nanmedian([j["corr_o"] for j in J])
    print(F, f"cells {len(J)} bins {len(B)} d_ap {np.nanmedian(g('m5ap_t')-g('m5ap_o')):+.3f} [{np.nanpercentile(g('m5ap_t')-g('m5ap_o'),16):+.3f},{np.nanpercentile(g('m5ap_t')-g('m5ap_o'),84):+.3f}]",
          f"d_psf {np.nanmedian(g('m5psf_t')-g('m5psf_o')):+.3f} [{np.nanpercentile(g('m5psf_t')-g('m5psf_o'),16):+.3f},{np.nanpercentile(g('m5psf_t')-g('m5psf_o'),84):+.3f}]",
          f"err {np.nanmedian(e):+.3f} flux {fr:.3f} corr t/o {ct:.2f}/{co:.2f}")
fig.suptitle("PID 1084 plan 02: e02 romancal skycells (0.055″, pixfrac 0.7) vs our satjump epoch mosaic (0.11″), same exposures, same empty-sky positions")
fig.tight_layout(); fig.savefig(f"{OUT}/depth_e02_vs_plan02.png", dpi=120)
