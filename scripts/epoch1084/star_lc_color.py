"""PID 1084: photometry of non-saturated stars vs epoch, split by colour.
Stars = deep v2 class_v2 'star', flag 0, deep PSF mag 19-22.5 in the band (brighter ones saturate in single exposures).
Each epoch's flux-scale offset (lc1084_epoch_zp.csv) is NOT removed, so the plot shows the raw epoch behaviour.
Per star, dmag = epoch mag - median over its epochs; then median (and NMAD/sqrt(n)) per epoch and colour tercile (F129-F184 deep).
Usage: python star_lc_color.py EPOCH_ROOT DEEP_V2 FIG_DIR"""
import sys, numpy as np, pandas as pd
import matplotlib; matplotlib.use('Agg'); import matplotlib.pyplot as plt
plt.rcParams.update({'font.family': 'serif', 'font.size': 10})
E, V2, FIG = sys.argv[1:4]
B = ['f087', 'f106', 'f129', 'f158', 'f184']
nmad = lambda v: 1.4826 * np.median(np.abs(v - np.median(v)))
deep = pd.read_parquet(V2, columns=['id', 'class_v2', 'flag'] + [f'mag_{b}_psf' for b in B])
st = deep[(deep.class_v2 == 'star') & (deep.flag == 0)].copy()
st['col'] = st.mag_f129_psf - st.mag_f184_psf
st = st[np.isfinite(st.col)]
q = np.nanpercentile(st.col, [100/3, 200/3]); st['cbin'] = np.digitize(st.col, q)
lc = pd.read_parquet(f'{E}/lc1084_epochs.parquet', columns=['id', 'plan', 'day', 'band', 'mag_psf', 'mag_psf_err', 'flag_band'],
                     filters=[('id', 'in', st.id.tolist())])
lc = lc[(lc.flag_band == 0) & np.isfinite(lc.mag_psf)].merge(st, on='id')
lc['mdeep'] = [r for r in lc.lookup(lc.index, 'mag_' + lc.band + '_psf')] if hasattr(lc, 'lookup') else \
    lc.apply(lambda r: r[f'mag_{r.band}_psf'], axis=1)
lc = lc[(lc.mdeep > 19) & (lc.mdeep < 22.5)]
lc['dm'] = lc.mag_psf - lc.groupby(['id', 'band']).mag_psf.transform('median')
lc = lc[lc.groupby(['id', 'band']).dm.transform('size') >= 3]
lab = [f'blue  F129−F184 < {q[0]:.2f}', f'mid  {q[0]:.2f}–{q[1]:.2f}', f'red  > {q[1]:.2f}']
col = ['#1f5fbf', '#3a9a3a', '#c0392b']
bands = [b for b in B if lc.band.eq(b).any() and lc[lc.band == b].day.nunique() > 1]
fig, axs = plt.subplots(len(bands), 1, figsize=(8, 2.3 * len(bands)), sharex=True)
rows = []
for ax, b in zip(np.atleast_1d(axs), bands):
    s = lc[lc.band == b]
    for k in range(3):
        g = s[s.cbin == k].groupby('day').dm.agg(['median', nmad, 'size'])
        ax.errorbar(g.index + 0.35 * (k - 1), 1000 * g['median'], 1000 * g['<lambda_0>'] / np.sqrt(g['size']),
                    fmt='o-', ms=4, lw=0.8, capsize=2, color=col[k], label=lab[k])
        for d, r in g.iterrows(): rows.append(dict(band=b, day=d, cbin=k, dmag_med=r['median'], nmad=r['<lambda_0>'], n=r['size']))
    ax.axhline(0, color='k', lw=0.5)
    ax.set_ylabel(f'{b.upper()}  Δm [mmag]')
    ax.text(0.01, 0.9, f'{s.id.nunique()} stars, 19 < {b.upper()} < 22.5', transform=ax.transAxes, fontsize=8, va='top')
np.atleast_1d(axs)[0].legend(fontsize=7, ncol=3, loc='lower right')
np.atleast_1d(axs)[0].set_title('PID 1084 non-saturated stars: epoch − star median (PSF, no zp removed)', fontsize=9)
np.atleast_1d(axs)[-1].set_xlabel('day (0 = 2026-10-01)')
fig.tight_layout(); fig.savefig(f'{FIG}/star_lc_vs_epoch_color.png', dpi=150)
pd.DataFrame(rows).to_csv(f'{FIG}/star_lc_vs_epoch_color.csv', index=False)
print(pd.DataFrame(rows).round(4).to_string())
