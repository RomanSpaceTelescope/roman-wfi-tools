"""All F158 cutouts of all candidates on one figure: one candidate per pair of rows (image / minus template), epochs by day.
Usage: python -I scripts/sn1084/time_cutouts_f158.py FIGDIR"""
import sys, numpy as np, pandas as pd
import matplotlib; matplotlib.use('Agg'); import matplotlib.pyplot as plt
plt.rcParams.update({'font.family': 'serif', 'font.size': 7})
D = sys.argv[1]; HW = 20; b = 'f158'
lc = pd.read_csv(f'{D}/sn1084_diff_lightcurves.csv'); mt = pd.read_csv(f'{D}/sn1084_matches.csv').set_index('name')
g = lc[(lc.band == b)]
names = [n for n in mt.sort_values('t_first').index if (g.name == n).any()]
ncol = g.groupby('name').size().max()
fig, ax = plt.subplots(2*len(names), ncol, figsize=(1.15*ncol+0.8, 1.2*2*len(names)), squeeze=False)
for i, n in enumerate(names):
    gb = g[g.name == n].sort_values('day'); z = np.load(f'{D}/stamps_{n}.npz')
    img = [z[f'p{r.plan:02d}_{b}_img'] for r in gb.itertuples()]; dif = [z[f'p{r.plan:02d}_{b}_diff'] for r in gb.itertuples()]
    c = img[0].shape[0]//2; s = slice(c-HW, c+HW+1)
    vd = max(np.nanpercentile(np.abs(np.concatenate([d[s, s].ravel() for d in dif])), 99.5), 1e-9)
    vi = np.nanpercentile(np.concatenate([d[s, s].ravel() for d in img]), [1, 99.7])
    for j in range(ncol):
        ax[2*i, j].axis('off'); ax[2*i+1, j].axis('off')
        if j >= len(gb): continue
        r = gb.iloc[j]
        ax[2*i, j].imshow(img[j][s, s], origin='lower', cmap='gray_r', vmin=vi[0], vmax=vi[1], interpolation='nearest')
        ax[2*i+1, j].imshow(dif[j][s, s], origin='lower', cmap='RdBu_r', vmin=-vd, vmax=vd, interpolation='nearest')
        ax[2*i, j].set_title(f'd{r.day:.0f}', fontsize=6.5, pad=1, color='0.5' if r.in_template else 'k')
        ax[2*i+1, j].text(.03, .03, f'{r.snr:+.1f}σ', transform=ax[2*i+1, j].transAxes, fontsize=6,
                          bbox=dict(fc='w', ec='none', pad=.4, alpha=.7))
    m = mt.loc[n]
    ax[2*i, 0].text(-0.1, 0.5, f'{n}\n{m.lc_real_bogus}', rotation=90, va='center', ha='right', transform=ax[2*i, 0].transAxes, fontsize=7)
fig.suptitle('PID 1084 SN candidates, F158: image (top) and minus pre-alert template (bottom), 4.4" boxes, ordered by first alert; grey day = template epoch', fontsize=8)
fig.tight_layout(rect=(0.03, 0, 1, 0.98), h_pad=0.2, w_pad=0.2); fig.savefig(f'{D}/sn1084_f158_all_cutouts.png', dpi=130)
