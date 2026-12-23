"""Money plot: 5 sigma depth at PFAC-z8 per method vs the paper. python -I plot_methods.py JSON PNG"""
import json, sys, matplotlib; matplotlib.use("Agg"); import matplotlib.pyplot as plt
plt.rcParams.update({"font.family": "serif", "font.size": 11})
R = json.load(open(sys.argv[1])); x = range(len(R))
M = [("A_ours_r033", "A: ours, r=0.33\" apertures", "o"), ("B_r015", "B: r=0.15\" apertures", "s"),
     ("C_psf_scatter", "C: PSF fit, scatter of 400 empty fits (honest)", "D"),
     ("D_psf_formal", "D: PSF fit, formal error (independent pixels)", "v"),
     ("D_formal_stampnorm", "D + PSF normalised to 1.2\" stamp", "^")]
fig, ax = plt.subplots(figsize=(7.5, 4.8))
for k, l, m in M: ax.plot(x, [r[k] for r in R], m + "-", label=l, alpha=.85)
ax.plot(x, [r["paper"] for r in R], "k*", ms=16, label="arXiv:2612.25342 Table 1")
ax.set_xticks(list(x)); ax.set_xticklabels([f"{r['filter']}\nN={r['nexp']:.0f}" for r in R])
ax.set_ylabel("5σ point-source depth at PFAC-z8 [AB]"); ax.invert_yaxis() if False else None
ax.annotate("F106: our mosaic has 0.25 h here,\npaper 1.16 h", (1, 27.0), fontsize=8, ha="center")
ax.legend(fontsize=8, loc="lower right"); ax.grid(alpha=.3)
ax.set_title("PID 1084, same mosaic, five depth definitions")
fig.tight_layout(); fig.savefig(sys.argv[2], dpi=150)
