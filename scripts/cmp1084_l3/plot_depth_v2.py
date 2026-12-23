"""Money plot + table for depth_v2.py outputs. Usage: python -I plot_depth_v2.py INDIR OUTDIR"""
import glob, json, sys, numpy as np, matplotlib; matplotlib.use("Agg"); import matplotlib.pyplot as plt
plt.rcParams.update({"font.family": "serif"})
J = [json.load(open(f)) for f in sorted(glob.glob(sys.argv[1] + "/depth_*.json"))]
fig, ax = plt.subplots(1, 3, figsize=(14, 4.3))
for j in J:
    b = j["bins"]; n = [r["n_ours"] for r in b]
    ax[0].plot(n, [r["m5ap_t"] for r in b], "o-", c="C3", alpha=.5); ax[0].plot(n, [r["m5ap_o"] for r in b], "s-", c="C0", alpha=.5)
    ax[1].plot(n, [r["m5psf_t"] for r in b], "o-", c="C3", alpha=.5); ax[1].plot(n, [r["m5psf_o"] for r in b], "s-", c="C0", alpha=.5)
    ax[2].plot(n, [r["m5err_t"] - r["m5ap_t"] for r in b], "o-", c="C2", alpha=.5)
for a, t in zip(ax[:2], ["5σ, r=0.33″ aperture (total flux)", "5σ, PSF fit"]):
    a.set_title(t); a.set_xlabel("exposures (our NEXP)"); a.set_ylabel("AB mag")
    a.plot([], [], "o-", c="C3", label="f158_v2 romancal 0.055″"); a.plot([], [], "s-", c="C0", label="ours satjump 0.11″"); a.legend()
ax[2].set_title("err-array prediction − measured (aperture)"); ax[2].set_xlabel("exposures"); ax[2].set_ylabel("Δmag (>0: err too optimistic)")
fig.suptitle("PID 1084 F158: depth of the 9 oversampled skycells vs our mosaic, same empty-sky positions")
fig.tight_layout(); fig.savefig(sys.argv[2] + "/depth_f158_v2_vs_ours.png", dpi=130)
k = ["m5ap_t", "m5ap_o", "m5psf_t", "m5psf_o", "m5err_t", "corr_t", "corr_o", "flux_ratio_theirs_over_ours"]
print("| cell | " + " | ".join(k) + " |"); print("|" + "---|" * (len(k) + 1))
for j in J: print(f"| {j['cell']} | " + " | ".join(f"{j[x]:.3f}" for x in k) + " |")
print("| **median** | " + " | ".join(f"{np.median([j[x] for j in J]):.3f}" for x in k) + " |")
