"""Paper-style money plot of the 1084 ice correction.
Top row: non-saturated stars, epoch - star median (median over stars), before (grey open) / after (colour filled),
F129, F158, F184.  Bottom row: what the correction is made of, per epoch (median source): flat part (strip ice_norm)
and ice part (v5.1-rcs, SED-based), and their sum.
python -I money1084.py LC_ICE DEEP_ICE OUT_PREFIX
"""
import sys, numpy as np, pandas as pd
import matplotlib; matplotlib.use('Agg'); import matplotlib.pyplot as plt
plt.rcParams.update({'font.family': 'serif', 'font.size': 9, 'mathtext.fontset': 'dejavuserif'})
LC, DEEP, OUT = sys.argv[1:4]
BANDS = [('f129', '#2a7f62'), ('f158', '#c0392b'), ('f184', '#6a3d9a')]
deep = pd.read_parquet(DEEP, columns=['id', 'class_v2', 'flag'] + [f'mag_{b}_psf' for b, _ in BANDS])
st = deep[(deep.class_v2 == 'star') & (deep.flag == 0)]
lc = pd.read_parquet(LC, columns=['id', 'plan', 'day', 'band', 'mag_psf', 'mag_psf_ice', 'flag_band', 'dmag_ice', 'P_ice', 'inv_ice_norm'])
allsrc = lc.dropna(subset=['dmag_ice']).groupby(['band', 'plan', 'day']).agg(
    tot=('dmag_ice', 'median'), ice=('P_ice', 'median'), flat=('inv_ice_norm', 'median')).reset_index()
allsrc['ice'] = 2.5 * np.log10(allsrc.ice); allsrc['flat'] = 2.5 * np.log10(allsrc.flat)
s = lc[(lc.flag_band == 0) & lc.mag_psf.notna() & lc.dmag_ice.notna() & lc.band.isin([b for b, _ in BANDS])].merge(st, on='id')
s['mdeep'] = np.select([s.band == b for b, _ in BANDS], [s[f'mag_{b}_psf'] for b, _ in BANDS], np.nan)
s = s[(s.mdeep > 19) & (s.mdeep < 22.5)]
for t, c in (('raw', 'mag_psf'), ('ice', 'mag_psf_ice')):
    s[t] = s[c] - s.groupby(['id', 'band'])[c].transform('median')
s = s[s.groupby(['id', 'band']).raw.transform('size') >= 3]
nm = lambda v: 1.4826 * np.median(np.abs(v - np.median(v)))
fig, axs = plt.subplots(2, 3, figsize=(11, 5.6), sharex=True, gridspec_kw={'height_ratios': [1.25, 1]})
rows = []
for j, (b, col) in enumerate(BANDS):
    a = axs[0, j]; x = s[s.band == b]
    for t, kw in (('raw', dict(mfc='white', mec='0.45', color='0.45', ls='--')), ('ice', dict(mfc=col, mec=col, color=col, ls='-'))):
        g = x.groupby('day')[t].agg(['median', nm, 'size'])
        e = 1000 * g['<lambda_0>'] / np.sqrt(g['size'])
        rms = 1000 * np.sqrt(np.mean(g['median'] ** 2))
        a.errorbar(g.index, 1000 * g['median'], e, marker='o', ms=5, lw=1, capsize=2, **kw,
                   label=('as delivered' if t == 'raw' else 'corrected') + f'  (rms {rms:.1f} mmag)')
        rows += [dict(band=b, version=t, day=d, dmag_mmag=1000 * r['median'], err_mmag=1000 * r['<lambda_0>'] / np.sqrt(r['size']), n=r['size']) for d, r in g.iterrows()]
    a.axhline(0, color='k', lw=0.5); a.grid(alpha=0.25)
    a.set_title(f'{b.upper()}  ({x.id.nunique()} stars, 19 < m < 22.5)'); a.legend(fontsize=7.5, loc='upper left', frameon=False)
    a.annotate('plan 13\n(12-01)', xy=(61, 0), xytext=(52, a.get_ylim()[0] * 0.6 if b == 'f184' else a.get_ylim()[1] * 0.55),
               fontsize=7, ha='center', arrowprops=dict(arrowstyle='-', lw=0.5, color='0.5'))
    if j == 0: a.set_ylabel(r'$\Delta m$ (epoch $-$ star median) [mmag]')
    c = axs[1, j]; g = allsrc[allsrc.band == b].sort_values('day')
    c.plot(g.day, 1000 * g.flat, 's--', color='0.5', ms=4, lw=1, label=r'undo CRDS flat: $+2.5\log\langle 1/\mathrm{ice\_norm}\rangle$')
    c.plot(g.day, 1000 * g.ice, '^:', color=col, ms=4, lw=1, alpha=0.7, label=r'ice (v5.1-rcs): $+2.5\log\langle P\rangle$')
    c.plot(g.day, 1000 * g.tot, 'o-', color=col, ms=5, lw=1.3, label='total correction')
    c.axhline(0, color='k', lw=0.5); c.grid(alpha=0.25); c.set_xlabel('days since 2026-10-01')
    if j == 0: c.set_ylabel('correction added to $m$ [mmag]')
    if j == 0: c.legend(fontsize=7, loc='lower left', frameon=False)
fig.suptitle('PID 1084 epoch mosaics: removing the CRDS ice renormalisation and applying the SED-based v5.1-rcs ice model', fontsize=10)
fig.tight_layout(); fig.savefig(OUT + '.png', dpi=200); fig.savefig(OUT + '.pdf')
pd.DataFrame(rows).to_csv(OUT + '_epochs.csv', index=False); allsrc.to_csv(OUT + '_parts.csv', index=False)
print(pd.DataFrame(rows).pivot_table(index=['band', 'day'], columns='version', values='dmag_mmag').round(1).to_string())
