"""Focal-plane maps of the band-edge wavelength shift per SCA (PID 1085 Vega
grating streaks): measured (features A and B combined), STPSF per-SCA
prediction (same step fit on the model), and their difference.
Reads OUT/edges_lambda_vs_sca.csv (edges_lambda_vs_sca.py).
Usage: python edges_lambda_fpa.py OUT FIGDIR"""
import os, sys, numpy as np, pandas as pd, matplotlib
matplotlib.use('Agg'); import matplotlib.pyplot as plt
from matplotlib.patches import Rectangle
sys.path.insert(0, os.path.dirname(os.path.dirname(os.path.dirname(os.path.abspath(__file__)))))
from roman_phot import _WFI_SCA_LAYOUT as LAY
plt.rcParams.update({'font.family': 'serif', 'font.size': 10})
out, figs = sys.argv[1:3]
T = pd.read_csv(os.path.join(out, 'edges_lambda_vs_sca.csv'))
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
from common import FILTERS
EDGES = [(f, s) for f in FILTERS for s in ('blue', 'red')]
cmap = plt.cm.RdBu_r


def per_sca(filt, side):
    t = T[T.filt == filt].copy()
    parts = []
    for feat, q in t.groupby('feature'):
        dd = (q[f'lam_{side}'] - q[f'model_{side}']) * 1e4
        mad = 1.4826 * np.nanmedian(np.abs(dd - np.nanmedian(dd)))
        q = q[np.abs(dd - np.nanmedian(dd)) < max(5 * mad, 15)].copy()
        if len(q) < 4:
            continue
        q['lam'] = q[f'lam_{side}'] - np.nanmedian(q[f'lam_{side}'] - q[f'model_{side}'])  # remove feature offset
        parts.append(q)
    if not parts:
        return None
    q = pd.concat(parts)
    mod = t.groupby('sca')[f'model_{side}'].median()
    ref = np.nanmedian(mod)
    data = (q.groupby('sca').lam.median() - ref) * 1e4
    n = q.groupby('sca').lam.size()
    model = (mod - ref) * 1e4
    return data, model, data - model, ref, n


def draw(ax, vals, lim, title, n=None):
    for sca, (x, y, _) in LAY.items():
        v = vals.get(sca, np.nan) if vals is not None else np.nan
        X = -x   # roman-phot image-mosaic orientation (WFI16 top left)
        c = cmap(0.5 + v / (2 * lim)) if np.isfinite(v) else '0.85'
        ax.add_patch(Rectangle((X - 20.4, y - 20.4), 40.8, 40.8, fc=c, ec='k', lw=0.6))
        ax.text(X, y + 11, f'{sca}', ha='center', va='center', fontsize=7, color='0.3')
        if np.isfinite(v):
            ax.text(X, y - 3, f'{v:+.0f}', ha='center', va='center', fontsize=9.5, weight='bold',
                    color='white' if abs(v) > 0.6 * lim else 'k')
    ax.set_xlim(-140, 140); ax.set_ylim(-112, 70); ax.set_aspect('equal'); ax.axis('off')
    ax.set_title(title, fontsize=9.5)


nr = len(FILTERS)                 # one row per filter: blue (3 maps) | red (3 maps)
fig, axes = plt.subplots(nr, 6, figsize=(30, 3.1 * nr), squeeze=False)
for i, (filt, side) in enumerate(EDGES):
    r = per_sca(filt, side)
    if r is None:
        continue
    data, model, diff, ref, n = r
    lim = max(25, 5 * np.ceil(np.nanmax(np.abs(model.values)) / 5))   # wide enough for the STPSF pattern
    row, c0 = i // 2, 3 * (i % 2)
    draw(axes[row, c0], data, lim, f'{filt} {side} edge (λ ≈ {ref:.4f} µm): measured Δλ (Å)')
    draw(axes[row, c0 + 1], model, lim, f'STPSF per-SCA prediction (Å), p2p {model.max() - model.min():.0f} Å')
    draw(axes[row, c0 + 2], diff, lim, f'measured − STPSF (Å), rms {np.nanstd(diff):.1f} Å')
    sm = plt.cm.ScalarMappable(cmap=cmap, norm=plt.Normalize(-lim, lim))
    cb = fig.colorbar(sm, ax=axes[row, c0:c0 + 3], fraction=0.02, pad=0.01)
    cb.set_label('Å', fontsize=9)
fig.suptitle('PID 1085 Vega: filter band-edge wavelength per SCA from the PSF grating streaks vs STPSF\n'
             '(shift from the median over SCAs; grey = no reliable edge; features A and B combined)', fontsize=12, y=0.92)
plt.savefig(os.path.join(figs, 'money_edge_lambda_fpa.png'), dpi=110, bbox_inches='tight')
print('ok')

# ---- one figure per filter: rows = blue / red edge; columns = measured, STPSF, measured − STPSF
os.makedirs(os.path.join(figs, 'edge_lambda_fpa'), exist_ok=True)
for filt in FILTERS:
    fig, axes = plt.subplots(2, 3, figsize=(16, 7.2), squeeze=False)
    for row, side in enumerate(('blue', 'red')):
        r = per_sca(filt, side)
        if r is None:
            for a in axes[row]: a.axis('off')
            continue
        data, model, diff, ref, n = r
        lim = max(25, 5 * np.ceil(np.nanmax(np.abs(model.values)) / 5))
        draw(axes[row, 0], data, lim, f'{side} edge (λ ≈ {ref:.4f} µm): measured Δλ (Å), {int(n.sum())} edges')
        draw(axes[row, 1], model, lim, f'STPSF per-SCA prediction (Å), p2p {model.max() - model.min():.0f} Å')
        draw(axes[row, 2], diff, lim, f'measured − STPSF (Å), rms {np.nanstd(diff):.1f} Å')
        sm = plt.cm.ScalarMappable(cmap=cmap, norm=plt.Normalize(-lim, lim))
        fig.colorbar(sm, ax=axes[row, :], fraction=0.02, pad=0.01).set_label('Δλ (Å)', fontsize=9)
    fig.suptitle(f'PID 1085 Vega, {filt}: band-edge wavelength per SCA from the grating streaks vs STPSF\n'
                 'shift from the median over SCAs; features A and B combined, each shifted by its median offset; grey = no reliable edge',
                 fontsize=11, y=0.99)
    p = os.path.join(figs, 'edge_lambda_fpa', f'edge_lambda_fpa_{filt}.png')
    plt.savefig(p, dpi=130, bbox_inches='tight'); plt.close(fig); print(p)
