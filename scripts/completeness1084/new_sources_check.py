"""Are the sources added by the deeper detection (2σ / SNR 3) real? Positive-only artefacts (spike/halo fragments) are not
seen by the negative-image test. Two checks, at the same F158 magnitude:
  1. other-band confirmation: fraction with forced PSF SNR > 2 in at least one of F106 / F129 / F184 (where all three are
     covered). Real faint galaxies are seen in neighbouring bands; noise and F158-only artefacts are not (2σ in any of 3
     bands by chance: 1 − 0.977³ ≈ 7 %).
  2. clustering round bright stars: surface density of new sources vs distance to the nearest bright star (det_class
     bright_star, F158 < 19), relative to old sources of the same magnitude.
Usage: python new_sources_check.py NEW_CAT OLD_CAT FIGDIR"""
import sys, numpy as np, pandas as pd, matplotlib
matplotlib.use('Agg'); import matplotlib.pyplot as plt
from scipy.spatial import cKDTree
plt.rcParams.update({'font.family': 'serif', 'mathtext.fontset': 'dejavuserif'})
NEW, OLD, FIG = sys.argv[1:4]
cols = ['x_mosaic', 'y_mosaic', 'det_class', 'mag_f158_best', 'texp_f158', 'flag'] + [f'snr_{b}_psf' for b in ('f106', 'f129', 'f184', 'f158')] + \
       [f'nexp_{b}' for b in ('f106', 'f129', 'f184')]
c = pd.read_parquet(NEW, columns=cols); o = pd.read_parquet(OLD, columns=['x_mosaic', 'y_mosaic'])
d, _ = cKDTree(o.values).query(c[['x_mosaic', 'y_mosaic']].values); c['new'] = d > 2
cov = (c.nexp_f106 > 0) & (c.nexp_f129 > 0) & (c.nexp_f184 > 0)
c['conf'] = (c[['snr_f106_psf', 'snr_f129_psf', 'snr_f184_psf']] > 2).any(axis=1)
bs = c[(c.det_class == 'bright_star') & (c.mag_f158_best < 19)][['x_mosaic', 'y_mosaic']].values
c['dbs'] = cKDTree(bs).query(c[['x_mosaic', 'y_mosaic']].values)[0] * 0.11
c['tb'] = pd.cut(c.texp_f158 / 3600, [0, 0.5, 2, 8, 40], labels=['< 0.5 h', '0.5–2 h', '2–8 h', '> 8 h'])
mb = np.arange(22, 30.01, 0.5); mc = mb[:-1] + 0.25
fig, ax = plt.subplots(1, 3, figsize=(16, 4.6))
rows = []
for tb, col in zip(c.tb.cat.categories, ['C0', 'C2', 'C3', 'C1']):
    for nw, ls in ((False, '-'), (True, '--')):
        s = c[cov & (c.tb == tb) & (c.new == nw) & (c.flag & 5 == 0)]
        g = s.groupby(pd.cut(s.mag_f158_best, mb), observed=False).conf.agg(['mean', 'size'])
        ok = g['size'].values > 30
        ax[0].plot(mc[ok], g['mean'].values[ok], ls, c=col, label=f'{tb}, {"new" if nw else "old"}')
        for m, (fr, n) in zip(mc, g.values):
            rows.append(dict(depth=tb, new=nw, mag=m, conf_frac=fr, n=n))
ax[0].axhline(0.07, c='k', lw=.6, ls=':'); ax[0].text(22.2, 0.08, 'chance (pure noise)', fontsize=8)
ax[0].set(xlabel='F158 mag_f158_best', ylabel='fraction with SNR > 2 in F106, F129 or F184', ylim=(0, 1.02),
          title='(a) other-band confirmation, old vs new sources'); ax[0].legend(fontsize=7, frameon=False, ncol=2); ax[0].grid(alpha=.3, lw=.4)
# (b) counts: what was added, per depth
for tb, col in zip(c.tb.cat.categories, ['C0', 'C2', 'C3', 'C1']):
    for nw, ls in ((False, '-'), (True, '--')):
        n, _ = np.histogram(c.mag_f158_best[(c.tb == tb) & (c.new == nw)], mb)
        ax[1].step(mb[:-1], np.maximum(n, .5), where='post', ls=ls, c=col, label=f'{tb}, {"new" if nw else "old"}')
ax[1].set(yscale='log', xlabel='F158 mag_f158_best', ylabel='N per 0.5 mag', title='(b) sources added by the deeper detection')
ax[1].legend(fontsize=7, frameon=False, ncol=2); ax[1].grid(alpha=.3, lw=.4)
# (c) density vs distance from bright stars, new / old (same magnitude range)
rb = np.array([0, 5, 10, 20, 40, 80, 200]); rcen = 0.5 * (rb[1:] + rb[:-1])
for lo, hi, col in ((25, 27, 'C0'), (27, 30, 'C3')):
    s = c[(c.mag_f158_best >= lo) & (c.mag_f158_best < hi)]
    hn, _ = np.histogram(s.dbs[s.new], rb); ho, _ = np.histogram(s.dbs[~s.new], rb)
    ratio = (hn / max(hn.sum(), 1)) / np.maximum(ho / max(ho.sum(), 1), 1e-9)
    ax[2].plot(rcen, ratio, 'o-', c=col, label=f'F158 {lo}–{hi}')
ax[2].axhline(1, c='k', lw=.6); ax[2].set(xscale='log', xlabel='distance to nearest bright star (F158 < 19), arcsec',
          ylabel='new / old fraction in this ring', title='(c) do new sources pile up round bright stars?')
ax[2].legend(fontsize=8, frameon=False); ax[2].grid(alpha=.3, lw=.4, which='both')
fig.tight_layout(); fig.savefig(f'{FIG}/new_sources_check.png', dpi=150); plt.close(fig)
pd.DataFrame(rows).to_csv(f'{FIG}/new_sources_check.csv', index=False)
print(f'new {c.new.sum()} of {len(c)}; new with conf (all-3-covered): {c.conf[c.new & cov].mean():.3f}, old {c.conf[~c.new & cov].mean():.3f}')
for lo, hi in ((26, 27), (27, 28), (28, 29)):
    s = c[cov & (c.mag_f158_best >= lo) & (c.mag_f158_best < hi)]
    print(f'F158 {lo}-{hi}: conf new {s.conf[s.new].mean():.3f} (n={s.new.sum()}), old {s.conf[~s.new].mean():.3f} (n={(~s.new).sum()})')
print('new within 5" of a bright star:', f'{(c.dbs[c.new] < 5).mean():.3f}', 'old:', f'{(c.dbs[~c.new] < 5).mean():.3f}')
