"""Money plot for compare_cell.py. python -I plot_cell.py JSON QA_BLOCKS_CSV PNG"""
import json, sys, csv, numpy as np, matplotlib; matplotlib.use("Agg"); import matplotlib.pyplot as plt
plt.rcParams.update({"font.family": "serif", "font.size": 11})
J = json.load(open(sys.argv[1])); P = J["products"]
B = [r for r in csv.DictReader(open(sys.argv[2]))]
bn, bd = np.array([float(r["nexp"]) for r in B]), np.array([float(r["depth5_ab"]) for r in B])
fig, (a, b) = plt.subplots(1, 2, figsize=(12, 4.8), gridspec_kw=dict(width_ratios=[1, 1.4]))
lab = ["ours\n0.11\" bilinear", "romancal drizzle\nour L2, 0.055\"", "MAST L3 visits\nivar stack, 0.055\""]
x = np.arange(3)
a.bar(x - .18, [p["m5_ap_ourcal"] - 27 for p in P], .36, bottom=27, label="r = 0.33\" aperture", color="#4C72B0")
a.bar(x + .18, [p["m5_psf_ourcal"] - 27 for p in P], .36, bottom=27, label="PSF fit", color="#DD8452")
for i, p in enumerate(P):
    a.text(i - .18, p["m5_ap_ourcal"] + .02, f"{p['m5_ap_ourcal']:.2f}", ha="center", fontsize=8)
    a.text(i + .18, p["m5_psf_ourcal"] + .02, f"{p['m5_psf_ourcal']:.2f}", ha="center", fontsize=8)
    a.text(i, 27.05, f"N={p['nexp_med']:.0f}", ha="center", fontsize=8, color="w")
a.set_xticks(x); a.set_xticklabels(lab, fontsize=9); a.set_ylim(27, 28.8)
a.set_ylabel("5σ point-source depth [AB]"); a.legend(fontsize=8, loc="upper right")
a.set_title(f"{J['filter']} skycell {J['cell']}, {J['n_pos']} shared empty positions", fontsize=10)
V = [v for v in J["l3_vs_k"] if v["nexp_med"] > 0]
n = np.array([v["nexp_med"] for v in V])
b.scatter(bn, bd, s=4, c="0.7", label="ours, QA blocks (whole deep mosaic)")
b.plot(n, [v["m5_ap"] for v in V], "o-", c="#4C72B0", label="MAST L3, k visits stacked: aperture")
b.plot(n, [v["m5_psf"] for v in V], "s-", c="#DD8452", label="MAST L3, k visits stacked: PSF")
b.plot([P[0]["nexp_med"]], [P[0]["m5_ap"]], "*", ms=15, c="#4C72B0", mec="k", label="ours here: aperture")
b.plot([P[0]["nexp_med"]], [P[0]["m5_psf"]], "*", ms=15, c="#DD8452", mec="k", label="ours here: PSF")
nn = np.logspace(0.5, 2.4); b.plot(nn, V[-1]["m5_ap"] + 1.25 * np.log10(nn / n[-1]), "k--", lw=1, label="√N from the full L3 stack")
b.set_xscale("log"); b.set_xlabel("exposures at the positions (median)"); b.set_ylabel("5σ depth [AB]")
b.set_ylim(25.5, 28.9); b.legend(fontsize=7.5, loc="lower right"); b.grid(alpha=.3)
fig.tight_layout(); fig.savefig(sys.argv[3], dpi=150)
