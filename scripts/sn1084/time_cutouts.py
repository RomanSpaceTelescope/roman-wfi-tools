"""Time-ordered cutouts per SN candidate: for each band, image row + difference row, epochs by day.
Usage: python -I scripts/sn1084/time_cutouts.py FIGDIR   (reads stamps_*.npz, sn1084_diff_lightcurves.csv, sn1084_matches.csv)"""
import sys, numpy as np, pandas as pd
import matplotlib; matplotlib.use('Agg'); import matplotlib.pyplot as plt
plt.rcParams.update({'font.family': 'serif', 'font.size': 8})
D = sys.argv[1]; HW = 20           # half width shown [px] (0.11"/px -> 4.4" box)
lc = pd.read_csv(f'{D}/sn1084_diff_lightcurves.csv'); mt = pd.read_csv(f'{D}/sn1084_matches.csv').set_index('name')
for name, g in lc.groupby('name'):
    z = np.load(f'{D}/stamps_{name}.npz'); m = mt.loc[name]
    bands = [b for b in ['f087','f106','f129','f158','f184'] if (g.band == b).any() and not g[g.band == b].in_template.all()]
    ncol = max((g.band == b).sum() for b in bands)
    fig, ax = plt.subplots(2*len(bands), ncol, figsize=(1.35*ncol, 1.45*2*len(bands)+0.9), squeeze=False)
    for i, b in enumerate(bands):
        gb = g[g.band == b].sort_values('day')
        # common stretch per band from difference stamps (SN peak) and image stamps
        dif = [z[f'p{r.plan:02d}_{b}_diff'] for r in gb.itertuples()]
        img = [z[f'p{r.plan:02d}_{b}_img'] for r in gb.itertuples()]
        c = dif[0].shape[0]//2; s = slice(c-HW, c+HW+1)
        vd = max(np.nanpercentile(np.abs(np.concatenate([d[s,s].ravel() for d in dif])), 99.5), 1e-9)
        vi = np.nanpercentile(np.concatenate([d[s,s].ravel() for d in img]), [1, 99.7])
        for j in range(ncol):
            for k in (0, 1): ax[2*i+k, j].axis('off')
            if j >= len(gb): continue
            r = gb.iloc[j]
            ax[2*i, j].imshow(img[j][s,s], origin='lower', cmap='gray_r', vmin=vi[0], vmax=vi[1], interpolation='nearest')
            ax[2*i+1, j].imshow(dif[j][s,s], origin='lower', cmap='RdBu_r', vmin=-vd, vmax=vd, interpolation='nearest')
            for k in (0, 1):
                ax[2*i+k, j].add_patch(plt.Circle((HW, HW), 7, fill=False, ec='lime', lw=0.6))
            ax[2*i, j].set_title(f'{b.upper()} d{r.day:.0f}' + ('' if r.in_template else ''), fontsize=7,
                                 color='0.5' if r.in_template else 'k')
            ax[2*i+1, j].text(0.03, 0.03, f'{r.snr:+.1f}σ', transform=ax[2*i+1, j].transAxes, fontsize=7,
                              color='k', bbox=dict(fc='w', ec='none', pad=0.5, alpha=.7))
        ax[2*i, 0].text(-0.08, 0.5, 'image', rotation=90, va='center', ha='right', transform=ax[2*i, 0].transAxes, fontsize=7)
        ax[2*i+1, 0].text(-0.08, 0.5, 'minus template', rotation=90, va='center', ha='right', transform=ax[2*i+1, 0].transAxes, fontsize=7)
    cat = f'catalogue source {int(m.id)} ({m.cls}, {m.sep:.2f}")' if m.id >= 0 else f'no catalogue source within 0.35" (nearest {m.cls}, {m.sep:.1f}")'
    fig.suptitle(f'{name}  first alert day {m.t_first:.0f}, {m.lc_real_bogus}; {cat}\n'
                 f'green circle r=0.8" at alert position; grey title = template epoch; box 4.4"; bands with no post-template epoch omitted',
                 fontsize=8, y=0.995)
    fig.tight_layout(rect=(0.02, 0, 1, 0.95)); fig.savefig(f'{D}/{name}_time_cutouts.png', dpi=130); plt.close(fig)
    print(name, bands, ncol)
