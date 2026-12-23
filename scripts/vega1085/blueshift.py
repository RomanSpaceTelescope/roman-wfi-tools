"""Sanity check (PID 1085 Vega): do the band edges of ALL filters blueshift the same way
with distance from the WFI field centre, as an interference filter should?

An interference filter seen at angle of incidence α shifts as λ(α) = λ0 √(1 − sin²α/n²)
≈ λ0 (1 − α²/2n²): the FRACTIONAL shift Δλ/λ depends on field position only
(for the same effective index n), the same for every filter and both edges, and
∝ r² from the point where the beam hits the filter at normal incidence.

Data: per SCA, measured band-edge λ (edges_lambda_vs_sca.csv: features A and B,
each shifted onto its median offset from the model, both passes, median), as
Δλ/λ relative to the SCA median. Same for the STPSF per-SCA model edges.
Fit (all filters and edges together): Δλ/λ = c_(filter,edge) + b·[(x−x0)² + (y−y0)²]
(x, y = SCA centre on the focal plane, mm, roman_phot._WFI_SCA_LAYOUT; x0, y0 grid search),
then b alone per filter and edge with (x0, y0) fixed.
Usage: python blueshift.py OUT FIGDIR"""
import os, sys, json, numpy as np, pandas as pd, matplotlib
matplotlib.use('Agg'); import matplotlib.pyplot as plt
from matplotlib.patches import Rectangle
HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, HERE); sys.path.insert(0, os.path.dirname(os.path.dirname(HERE)))
from roman_phot import _WFI_SCA_LAYOUT as LAY
from common import FILTERS, FC
plt.rcParams.update({'font.family': 'serif', 'font.size': 10})
out, figs = sys.argv[1:3]
T = pd.read_csv(os.path.join(out, 'edges_lambda_vs_sca.csv'))

rows = []
for (f, side), _ in [((f, s), 0) for f in FILTERS for s in ('blue', 'red')]:
    t = T[T.filt == f]
    parts = []
    for ft, q in t.groupby('feature'):
        dd = q[f'lam_{side}'] - q[f'model_{side}']
        mad = 1.4826 * np.nanmedian(np.abs(dd - np.nanmedian(dd)))
        q = q[np.abs(dd - np.nanmedian(dd)) < max(5 * mad, 15e-4)].copy()
        q['lam'] = q[f'lam_{side}'] - np.nanmedian(q[f'lam_{side}'] - q[f'model_{side}'])
        parts.append(q)
    q = pd.concat(parts)
    dat = q.groupby('sca').lam.median()
    mod = t.groupby('sca')[f'model_{side}'].median()
    ref = np.nanmedian(mod)
    for sca in mod.index:
        x, y, _ = LAY[sca]
        rows.append({'filt': f, 'edge': side, 'sca': sca, 'x': x, 'y': y, 'lam_ref': ref,
                     'frac_data': (dat.get(sca, np.nan) - ref) / ref, 'frac_stpsf': (mod[sca] - ref) / ref,
                     'n': int((q.sca == sca).sum())})
R = pd.DataFrame(rows)
R['key'] = R.filt + '_' + R.edge
keys = list(dict.fromkeys(R.key))


def fit(col, x0, y0, sel=None):
    d = R if sel is None else R[sel]
    d = d[np.isfinite(d[col])]
    r2 = (d.x - x0) ** 2 + (d.y - y0) ** 2
    K = [k for k in keys if (d.key == k).any()]
    A = np.c_[r2.values / 1e4, (np.asarray(d.key, dtype=object)[:, None] == np.array(K, dtype=object)[None]).astype(float)]
    c, *_ = np.linalg.lstsq(A, d[col].values, rcond=None)
    res = d[col].values - A @ c
    return c[0], dict(zip(K, c[1:])), float(np.std(res)), d.assign(res=res, r2=r2)


best = {}
for col in ('frac_data', 'frac_stpsf'):
    g = [(fit(col, x0, y0)[2], x0, y0) for x0 in np.arange(-60, 61, 2.0) for y0 in np.arange(-100, 41, 2.0)]
    best[col] = min(g)
    print(col, 'best centre (mm)', best[col][1:], 'rms', best[col][0])
x0, y0 = best['frac_stpsf'][1:]          # use the STPSF centre for both (data centre printed above)
b_d, c_d, rms_d, D = fit('frac_data', x0, y0)
b_s, c_s, rms_s, M = fit('frac_stpsf', x0, y0)
per = {}
for k in keys:
    bd, _, rd, _ = fit('frac_data', x0, y0, R.key == k)
    bs, _, rs, _ = fit('frac_stpsf', x0, y0, R.key == k)
    per[k] = {'b_data_ppm_per_100mm2': bd * 1e6, 'b_stpsf': bs * 1e6, 'rms_data_ppm': rd * 1e6, 'rms_stpsf_ppm': rs * 1e6}

# ---- figure
fig = plt.figure(figsize=(19, 11))
G = fig.add_gridspec(2, 3, hspace=0.3, wspace=0.25)
for i, (col, title, Dd, b, cc) in enumerate((('frac_data', 'measured (grating streaks)', D, b_d, c_d),
                                              ('frac_stpsf', 'STPSF per-SCA throughput', M, b_s, c_s))):
    a = fig.add_subplot(G[0, i])
    for k in keys:
        q = Dd[Dd.key == k]
        if q.empty:
            continue
        f, side = k.split('_')
        a.plot(q.r2 / 1e4, (q[col] - cc[k]) * 1e4, 'o' if side == 'blue' else '^', c=FC[f], ms=4.5,
               mfc=FC[f] if side == 'blue' else 'none', alpha=0.85, label=f if side == 'blue' else None)
    xx = np.linspace(0, Dd.r2.max() / 1e4, 50)
    a.plot(xx, b * xx * 1e4, 'k-', lw=2, label=f'common fit: Δλ/λ = {b * 1e6:.0f} ppm × (r/100 mm)²')
    a.set_xlabel('r² from the fitted centre (100 mm)²'); a.set_ylabel('Δλ/λ − offset per filter & edge (10⁻⁴)')
    a.set_title(f'{title}\nall filters, both edges (● blue, △ red); rms {(rms_d if i == 0 else rms_s) * 1e6:.0f} ppm', fontsize=10)
    a.grid(alpha=0.3); a.legend(fontsize=7.5, ncol=2)
# per-filter slope
a = fig.add_subplot(G[0, 2])
xs = np.arange(len(keys))
a.bar(xs - 0.2, [per[k]['b_data_ppm_per_100mm2'] for k in keys], 0.4, color=[FC[k.split('_')[0]] for k in keys], label='measured')
a.bar(xs + 0.2, [per[k]['b_stpsf'] for k in keys], 0.4, color='0.6', label='STPSF')
a.axhline(b_d * 1e6, c='k', lw=1, ls='--'); a.set_xticks(xs); a.set_xticklabels([k.replace('_', ' ') for k in keys], rotation=70, fontsize=8)
a.set_ylabel('b: ppm per (100 mm)²'); a.set_title('slope per filter and edge (centre fixed)', fontsize=10); a.legend(fontsize=8); a.grid(alpha=0.3, axis='y')
# maps: common model, mean measured fractional shift, residual
cmap = plt.cm.RdBu_r
Dm = D.groupby('sca').apply(lambda q: np.nanmean(q.frac_data - q.key.map(c_d))) * 1e4
Mm = M.groupby('sca').apply(lambda q: np.nanmean(q.frac_stpsf - q.key.map(c_s))) * 1e4
for j, (vals, title) in enumerate(((Dm, 'measured: mean over filters & edges (10⁻⁴)'), (Mm, 'STPSF: same (10⁻⁴)'),
                                   (Dm - Mm, 'measured − STPSF (10⁻⁴)'))):
    a = fig.add_subplot(G[1, j]); lim = 55 if j < 2 else 12
    for sca, (x, y, _) in LAY.items():
        v = vals.get(sca, np.nan); X = -x
        a.add_patch(Rectangle((X - 20.4, y - 20.4), 40.8, 40.8, fc=cmap(0.5 + v / (2 * lim)) if np.isfinite(v) else '0.85', ec='k', lw=0.6))
        a.text(X, y + 11, f'{sca}', ha='center', fontsize=7, color='0.3')
        a.text(X, y - 4, f'{v:+.1f}', ha='center', fontsize=10, weight='bold', color='white' if abs(v) > 0.6 * lim else 'k')
    a.plot(-x0, y0, 'k+', ms=16, mew=2)
    a.set_xlim(-140, 140); a.set_ylim(-112, 70); a.set_aspect('equal'); a.axis('off'); a.set_title(title, fontsize=10)
    sm = plt.cm.ScalarMappable(cmap=cmap, norm=plt.Normalize(-lim, lim))
    fig.colorbar(sm, ax=a, fraction=0.04, pad=0.01, label='Δλ/λ (10⁻⁴)')
fig.suptitle('PID 1085 Vega: do all filters blueshift the same way with field position? Fractional band-edge shift per SCA '
             f'(+ = fitted centre of the r² law, ({x0:.0f}, {y0:.0f}) mm on the focal plane)', fontsize=11)
plt.savefig(os.path.join(figs, 'money_blueshift_allfilters.png'), dpi=120, bbox_inches='tight')
R.to_csv(os.path.join(out, 'blueshift_per_sca.csv'), index=False)
json.dump({'centre_mm_stpsf': best['frac_stpsf'][1:], 'centre_mm_data': best['frac_data'][1:],
           'b_common_data_ppm': b_d * 1e6, 'b_common_stpsf_ppm': b_s * 1e6, 'rms_data_ppm': rms_d * 1e6,
           'rms_stpsf_ppm': rms_s * 1e6, 'per_filter': per}, open(os.path.join(out, 'blueshift.json'), 'w'), indent=1, default=float)
print('common b data %.0f ppm, STPSF %.0f ppm per (100 mm)^2; rms %.0f / %.0f ppm' % (b_d * 1e6, b_s * 1e6, rms_d * 1e6, rms_s * 1e6))
for k, v in per.items():
    print(k, {a: round(b, 0) for a, b in v.items()})
