"""Money plot: per filter and feature, median Vega grating spectrum (tmpl
background, λ from each exposure's own edges) vs CALSPEC Vega × λ^-1 × T(λ),
traces coloured by SCA, and data/model below.  Usage: python money.py OUT FIGDIR [MODE]"""
import os, sys, numpy as np, pandas as pd, matplotlib, json
matplotlib.use('Agg'); import matplotlib.pyplot as plt
sys.path.insert(0, os.path.dirname(os.path.dirname(os.path.dirname(os.path.abspath(__file__)))))
import roman_psf_grating as g
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
from common import FILTERS, NC, NROW, LINES, is_sat
plt.rcParams.update({'font.family': 'serif', 'font.size': 10})
out, figs = sys.argv[1:3]; mode = sys.argv[3] if len(sys.argv) > 3 else 'tmpl'
S = json.load(open(f'{out}/summary_{mode}.json'))
fig = plt.figure(figsize=(5.8 * NC, 10 * NROW))
gs = fig.add_gridspec(4 * NROW, NC, height_ratios=[3, 1, 3, 1] * NROW, hspace=0.36, wspace=0.18)
cm = plt.cm.viridis
for j, f in enumerate(FILTERS):
    R0, C0 = 4 * (j // NC), j % NC
    lo, hi, _ = g.band(f)
    for i, feat in enumerate('AB'):
        sp = pd.read_csv(f'{out}/spectra_{f}_{feat}_{mode}.csv')
        z = np.load(f'{out}/traces_{f}_{feat}_{mode}.npz')
        a0 = fig.add_subplot(gs[R0 + 2 * i, C0]); a1 = fig.add_subplot(gs[R0 + 2 * i + 1, C0], sharex=a0)
        norm = np.nanmax(sp.model)
        for t, s in zip(z['T'], z['sca']):
            a0.plot(z['lam'], t / norm, c=cm((s - 1) / 17), lw=0.3, alpha=0.35)
        a0.plot(sp.lam_um, sp['median'] / norm, 'k', lw=1.5, label=f'median of {len(z["T"])} traces (SCAs × passes × 2 arms)')
        a0.plot(sp.lam_um, sp.model / norm, c='#e03030', lw=1.2, ls='--', label='CALSPEC Vega × λ$^{-1}$ × T$_{SCA}$(λ)')
        a0.set_ylim(-0.1, 1.25); a0.axhline(0, c='k', lw=0.4)
        d = S['filters'][f][feat]
        a0.set_title(f'{f}  feature {feat}  (k ≈ {d["k_red_median"]:.0f} px/µm; data/model ∝ λ$^{{{d["power_beyond_lambda^-2"]:+.2f}}}$)')
        if is_sat(f, feat):
            a0.text(0.03, 0.6, 'streak saturated\n(blue half lost)', transform=a0.transAxes, fontsize=9)
        a0.legend(fontsize=7, loc='upper right'); plt.setp(a0.get_xticklabels(), visible=False)
        r = sp['median'] / sp.model
        a1.plot(sp.lam_um, r, 'k', lw=1); a1.axhline(1, c='#e03030', lw=0.8, ls='--')
        a1.set_ylim(0.7, 1.3); a1.set_ylabel('data/model')
        for nm, ln in LINES.items():
            if lo < ln < hi:
                a0.axvline(ln, c='0.5', lw=0.5, ls=':'); a0.text(ln, -0.07, nm, fontsize=7, ha='center')
        a0.set_xlim(lo - 0.08, hi + 0.08)
        if i == 1: a1.set_xlabel('λ (µm)')
        if C0 == 0: a0.set_ylabel('flux (model peak = 1)')
sm = plt.cm.ScalarMappable(cmap=cm, norm=plt.Normalize(1, 18))
fig.colorbar(sm, ax=fig.axes, fraction=0.015, pad=0.01, label='SCA (Vega on WFI N)')
fig.suptitle(f'PID 1085: Vega spectra from the PSF grating streaks, {S["n_exposures"]} exposures, background "{mode}"; λ from the dispersion refit (edges + lines vs CALSPEC, per-SCA STPSF throughput)', y=0.905)
plt.savefig(f'{figs}/money_vega_grating_{mode}.png', dpi=130, bbox_inches='tight')
