"""PID 1085 Vega: is each SCA's wavelength scale right? A per-exposure fit to Vega's
absorption lines, with θ fixed.

λ scale (as everywhere): λ = (r·s_i − ρ0)/θ with θ, ρ0 from ONE fit per filter and feature
(dispersion_refit.json, 'full') and s_i the local pixel scale of exposure i. Here, per
exposure (2 arms averaged), the continuum-divided spectrum is compared with the
continuum-divided CALSPEC model (blur σ and slope p of the 'lines' fit) in windows
±0.012 µm around each in-band H line; free: a shift δλ (≡ a per-exposure ρ0) and the
line-depth scale. δλ per SCA = mean of the 2 passes, error from their difference.

Then compared with the band-edge residuals of edges_lambda_vs_sca.csv (measured − STPSF,
each feature's median removed):
  edge residual ≈ line shift  -> the SCA's λ zero point is off (dispersion/centre/scale)
  line shift ≈ 0              -> the edge residual is a real filter-edge shift
Usage: python lines_per_sca.py OUT FIGDIR   (STPSF_PATH set)
Writes OUT/lines_per_sca.csv (per exposure), OUT/lines_per_sca_summary.csv (per SCA),
FIGDIR/lines_per_sca.png, FIGDIR/lines_vs_edges.png, FIGDIR/lines_per_sca_fpa.png.
"""
import os, sys, glob, json, warnings
import numpy as np, pandas as pd, matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt
from matplotlib.patches import Rectangle
from scipy.ndimage import binary_dilation
HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, HERE); sys.path.insert(0, os.path.dirname(os.path.dirname(HERE)))
import roman_psf_grating as g
from refit_dispersion import model, continuum_divide, THETA0, SCALE_COL, FEATS
from common import CASES, LINES, FILTERS, FC, NC, NROW
from roman_phot import _WFI_SCA_LAYOUT as LAY
plt.rcParams.update({'font.family': 'serif', 'font.size': 10})
warnings.filterwarnings('ignore')
MODE = 'tmpl'
HALF = 0.012                       # µm window around each line
SHIFTS = np.arange(-0.008, 0.00801, 0.0001)   # ±80 Å trial shifts


def fit_shift(lam, yc, mc, win):
    """δλ (µm) minimising Σ_win [(yc−1) − a(mc(λ−δ)−1)]², a free; parabola refine."""
    chi = []
    for d in SHIFTS:
        m = np.interp(lam - d, lam, mc) - 1.0
        ok = win & np.isfinite(yc) & np.isfinite(m)
        if ok.sum() < 10:
            chi.append(np.nan); continue
        y = yc[ok] - 1.0; mm = m[ok]
        a = np.sum(y * mm) / max(np.sum(mm * mm), 1e-12)
        chi.append(np.sum((y - a * mm) ** 2) / ok.sum())
    chi = np.array(chi)
    if not np.isfinite(chi).any():
        return np.nan, np.nan
    i = int(np.nanargmin(chi))
    if 0 < i < len(SHIFTS) - 1 and np.isfinite(chi[i - 1:i + 2]).all():
        c = np.polyfit(SHIFTS[i - 1:i + 2], chi[i - 1:i + 2], 2)
        d = -c[1] / (2 * c[0]) if c[0] > 0 else SHIFTS[i]
    else:
        d = SHIFTS[i]
    m = np.interp(lam - d, lam, mc) - 1.0
    ok = win & np.isfinite(yc)
    a = np.sum((yc[ok] - 1) * m[ok]) / max(np.sum(m[ok] ** 2), 1e-12)
    return float(d), float(a)


def main():
    out, figs = sys.argv[1:3]
    if not os.environ.get('STPSF_PATH'):
        sys.exit('source ~/env.sh first (STPSF_PATH)')
    DJ = json.load(open(os.path.join(out, 'dispersion_refit.json')))
    PS = pd.read_csv(os.path.join(out, 'platescale.csv'), dtype={'visit': str})
    P = []
    for p in sorted(glob.glob(os.path.join(out, 'parts', '*.npz'))):
        z = np.load(p); m = json.loads(str(z['meta']))
        P.append({'z': {k: z[k] for k in ('r',) + tuple(f'{a}_{x}' for a in ('A1', 'A2', 'B1', 'B2') for x in (MODE, 'satfrac'))},
                  'filt': m['filter'].upper(), 'visit': m['visit'], 'sca': int(m['sca']), 'pass': int(m['visit'][8:10])})
    rows = []
    for filt, feat in CASES:
        lo, hi, _ = g.band(filt)
        th, r0 = DJ[f'{filt}_{feat}']['full']['theta'], DJ[f'{filt}_{feat}']['full']['rho0']
        pL, sL = DJ[f'{filt}_{feat}']['lines']['p'], DJ[f'{filt}_{feat}']['lines']['sigma_um']
        rho = np.arange(THETA0[feat] * (lo - 0.15), THETA0[feat] * (hi + 0.15), 0.02)
        lam = (rho - r0) / th
        dx = np.median(np.diff(lam))
        mc = continuum_divide(model(lam, filt, pL, sL), dx, 0.04)
        inl = [(n, l0) for n, l0 in LINES.items() if lo + 0.02 < l0 < hi - 0.02]
        win = np.zeros_like(lam, bool)
        for _, l0 in inl:
            win |= np.abs(lam - l0) < HALF
        ib = (lam > lo + 0.02) & (lam < hi - 0.02)
        for e in P:
            if e['filt'] != filt:
                continue
            z = e['z']; row = PS[PS.visit == e['visit']]
            s = float(row[SCALE_COL[feat]].iloc[0]) if len(row) else PS[SCALE_COL[feat]].median()
            T = []
            for a in FEATS[feat]:
                prof = z[f'{a}_{MODE}'].copy()
                prof[binary_dilation(z[f'{a}_satfrac'] > 0, iterations=3)] = np.nan
                t = np.interp(rho, z['r'] * s, prof, left=np.nan, right=np.nan)
                T.append(t / np.nanmedian(t[ib]))
            y = np.nanmean(T, 0)
            yc = continuum_divide(y, dx, 0.04)
            d, amp = fit_shift(lam, yc, mc, win)
            rows.append({'filt': filt, 'feature': feat, 'sca': e['sca'], 'pass': e['pass'], 'visit': e['visit'],
                         'shift_A': d * 1e4, 'depth_scale': amp, 'n_lines': len(inl),
                         'lines': ','.join(n for n, _ in inl)})
        print(filt, feat, len(inl), 'lines', flush=True)
    R = pd.DataFrame(rows)
    # depth scale far from 1 = no real line match (noise, or a line lost in a gap)
    R['ok'] = R.depth_scale.between(0.3, 3.0) & R.shift_A.abs().lt(75)
    R.to_csv(os.path.join(out, 'lines_per_sca.csv'), index=False)

    # ---- per SCA: mean of passes, error from the pass difference; relative to the SCA median
    G = []
    for (f, ft), q in R[R.ok].groupby(['filt', 'feature']):
        piv = q.pivot_table(index='sca', columns='pass', values='shift_A')
        mean = piv.mean(1)
        err = (piv.max(1) - piv.min(1)) / 2 if piv.shape[1] > 1 else pd.Series(np.nan, index=piv.index)
        rel = mean - np.nanmedian(mean)
        for sca in mean.index:
            G.append({'filt': f, 'feature': ft, 'sca': sca, 'line_shift_A': rel[sca], 'err_A': err[sca],
                      'n_pass': int(piv.loc[sca].notna().sum())})
    G = pd.DataFrame(G)
    # edge residuals per SCA (measured − STPSF, feature median removed), as in edges_lambda_fpa.py
    T = pd.read_csv(os.path.join(out, 'edges_lambda_vs_sca.csv'))
    E = []
    for (f, ft), q in T.groupby(['filt', 'feature']):
        for side in ('blue', 'red'):
            dd = (q[f'lam_{side}'] - q[f'model_{side}']) * 1e4
            mad = 1.4826 * np.nanmedian(np.abs(dd - np.nanmedian(dd)))
            k = np.abs(dd - np.nanmedian(dd)) < max(5 * mad, 15)
            res = (dd - np.nanmedian(dd))[k].groupby(q.sca[k]).median()
            for sca, v in res.items():
                E.append({'filt': f, 'feature': ft, 'sca': sca, f'edge_{side}_A': v})
    E = pd.DataFrame(E).groupby(['filt', 'feature', 'sca']).first().reset_index()
    S = G.merge(E, on=['filt', 'feature', 'sca'], how='left')
    S['edge_mean_A'] = S[['edge_blue_A', 'edge_red_A']].mean(1)
    S.to_csv(os.path.join(out, 'lines_per_sca_summary.csv'), index=False)

    # ---- figure 1: per filter, line shift and edge residuals vs SCA
    fig, ax = plt.subplots(NROW, NC, figsize=(5.4 * NC, 4.4 * NROW), squeeze=False, sharex=True)
    stats = {}
    for j, f in enumerate(FILTERS):
        a = ax[j // NC, j % NC]
        for ft, mk, c, dx_ in (('A', 'o', '#e8743b', -0.15), ('B', 's', '#3b8fe8', 0.15)):
            q = S[(S.filt == f) & (S.feature == ft)].sort_values('sca')
            if q.empty:
                continue
            a.errorbar(q.sca + dx_, q.line_shift_A, yerr=q.err_A, fmt=mk, c=c, ms=5, capsize=2,
                       label=f'{ft}: line shift (passes ± ½ diff)')
            a.plot(q.sca + dx_, q.edge_mean_A, mk, mfc='none', c=c, ms=7, alpha=0.8, label=f'{ft}: edge residual (mean blue/red)')
            ok = q[['line_shift_A', 'edge_mean_A']].notna().all(1)
            r = np.corrcoef(q.line_shift_A[ok], q.edge_mean_A[ok])[0, 1] if ok.sum() > 4 else np.nan
            stats[f'{f}_{ft}'] = {'line_rms_A': float(np.nanstd(q.line_shift_A)),
                                  'pass_err_med_A': float(np.nanmedian(q.err_A)),
                                  'edge_rms_A': float(np.nanstd(q.edge_mean_A)),
                                  'edge_minus_line_rms_A': float(np.nanstd(q.edge_mean_A - q.line_shift_A)),
                                  'r': float(r), 'lines': R[(R.filt == f) & (R.feature == ft)].lines.iloc[0]}
        a.axhline(0, c='k', lw=0.5); a.grid(alpha=0.3); a.set_xticks(range(1, 19))
        a.set_title(f'{f}: ' + ', '.join(f"{ft} r = {stats[f'{f}_{ft}']['r']:+.2f}" for ft in 'AB' if f'{f}_{ft}' in stats), fontsize=10)
        a.set_ylabel('Δλ vs SCA median (Å)'); a.legend(fontsize=6.5, loc='best')
        if j // NC == NROW - 1:
            a.set_xlabel('SCA')
    fig.suptitle('PID 1085 Vega: per-SCA wavelength shift from the absorption lines (θ fixed) vs the band-edge residual (measured − STPSF)\n'
                 'filled = lines; open = edges; r = correlation over SCAs', fontsize=11)
    plt.tight_layout(); plt.savefig(os.path.join(figs, 'lines_per_sca.png'), dpi=120); plt.close()

    # ---- figure 2: edge residual vs line shift, all filters
    fig, ax = plt.subplots(1, 2, figsize=(14, 6.3))
    for i, ft in enumerate('AB'):
        for f in FILTERS:
            q = S[(S.filt == f) & (S.feature == ft)]
            if q.empty:
                continue
            ax[i].errorbar(q.line_shift_A, q.edge_mean_A, xerr=q.err_A, fmt='o', c=FC[f], ms=4, alpha=0.8, capsize=0, lw=0.6,
                           label=f"{f} (r = {stats[f'{f}_{ft}']['r']:+.2f})")
        q = S[S.feature == ft][['line_shift_A', 'edge_mean_A']].dropna()
        r = np.corrcoef(q.line_shift_A, q.edge_mean_A)[0, 1]
        L = np.nanpercentile(np.abs(np.r_[q.line_shift_A, q.edge_mean_A]), 99) * 1.1
        ax[i].plot([-L, L], [-L, L], 'k--', lw=1, label='edge residual = line shift')
        ax[i].axhline(0, c='0.5', lw=0.5); ax[i].axvline(0, c='0.5', lw=0.5)
        ax[i].set_xlim(-L, L); ax[i].set_ylim(-L, L); ax[i].set_aspect('equal')
        ax[i].set_xlabel('line shift per SCA (Å, θ fixed)'); ax[i].set_ylabel('edge residual per SCA: measured − STPSF (Å)')
        ax[i].set_title(f'feature {ft}: all filters, r = {r:+.2f} ({len(q)} SCA×filter)'); ax[i].legend(fontsize=7, ncol=2); ax[i].grid(alpha=0.3)
        stats[f'all_{ft}'] = {'r': float(r), 'n': int(len(q))}
    fig.suptitle('Do the band-edge residuals come from a per-SCA λ zero-point error? (on the diagonal: yes; on the x = 0 line: real filter shifts; flat: no)', fontsize=10)
    plt.tight_layout(); plt.savefig(os.path.join(figs, 'lines_vs_edges.png'), dpi=120); plt.close()

    # ---- figure 3: focal-plane maps of the line shift (A and B averaged, inverse-variance)
    fig, ax = plt.subplots(NROW, NC, figsize=(5.2 * NC, 3.9 * NROW), squeeze=False)
    cmap = plt.cm.RdBu_r; lim = 20
    for j, f in enumerate(FILTERS):
        a = ax[j // NC, j % NC]
        q = S[S.filt == f].copy()
        w = 1 / np.clip(q.err_A.fillna(q.err_A.median()), 1, None) ** 2
        v = (q.line_shift_A * w).groupby(q.sca).sum() / w.groupby(q.sca).sum()
        for sca, (x, y, _) in LAY.items():
            val = v.get(sca, np.nan); X = -x
            c = cmap(0.5 + val / (2 * lim)) if np.isfinite(val) else '0.85'
            a.add_patch(Rectangle((X - 20.4, y - 20.4), 40.8, 40.8, fc=c, ec='k', lw=0.6))
            a.text(X, y + 11, f'{sca}', ha='center', va='center', fontsize=7, color='0.3')
            if np.isfinite(val):
                a.text(X, y - 3, f'{val:+.0f}', ha='center', va='center', fontsize=9.5, weight='bold',
                       color='white' if abs(val) > 0.6 * lim else 'k')
        a.set_xlim(-140, 140); a.set_ylim(-112, 70); a.set_aspect('equal'); a.axis('off')
        a.set_title(f'{f}: line shift per SCA (Å), rms {np.nanstd(v):.1f}', fontsize=10)
    sm = plt.cm.ScalarMappable(cmap=cmap, norm=plt.Normalize(-lim, lim))
    fig.colorbar(sm, ax=ax, fraction=0.015, pad=0.01, label='Δλ from the lines (Å)')
    fig.suptitle('PID 1085 Vega: per-SCA wavelength shift from the absorption lines, θ fixed per filter (features A, B averaged)', fontsize=11)
    plt.savefig(os.path.join(figs, 'lines_per_sca_fpa.png'), dpi=110, bbox_inches='tight'); plt.close()
    json.dump(stats, open(os.path.join(out, 'lines_per_sca.json'), 'w'), indent=1)
    for k, v in stats.items():
        print(k, {a: (round(b, 2) if isinstance(b, float) else b) for a, b in v.items()})
    print('ok fits', int(R.ok.sum()), 'of', len(R))


if __name__ == '__main__':
    main()
