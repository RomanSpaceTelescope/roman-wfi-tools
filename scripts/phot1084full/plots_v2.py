"""Figures for the 1084 catalogue v2 story (roman-phot classes -> measured shapes -> class_v2 and Kron totals).
Usage: python plots_v2.py V2_CATALOG.parquet V1_CATALOG.parquet FIGDIR
  v2_classes.png : (a) F158 concentration vs magnitude per roman-phot class, (b) adaptive-moment size vs magnitude with
                   the PSF, (c) Kron − old 1.1" total for point-class galaxies (light the old catalogue missed),
                   (d) counts per class_v2 vs magnitude.
  v2_streaks.png : axis ratio vs size, streak flag."""
import sys, json, numpy as np, pandas as pd, matplotlib
matplotlib.use('Agg'); import matplotlib.pyplot as plt
plt.rcParams.update({'font.family': 'serif', 'mathtext.fontset': 'dejavuserif'})
V2, V1, FIG = sys.argv[1:4]
cols = ['id', 'det_class', 'class_v2', 'kron_v2', 'star', 'conc_f158', 'ad_size', 'ad_q', 'ad_sig_maj', 'psf_size_tile', 'resolved', 'streak',
        'new_vs_default', 'mag_f158_best', 'mag_f158_auto', 'flag', 'conf_other', 'snr_f158_psf', 'texp_f158']
c = pd.read_parquet(V2, columns=cols)
o = pd.read_parquet(V1, columns=['id', 'mag_f158_best']).rename(columns={'mag_f158_best': 'mag_v1'})
c = c.merge(o, on='id', how='left')
ok = (c.flag & 5 == 0) & np.isfinite(c.mag_f158_best)
fig, ax = plt.subplots(2, 2, figsize=(12.5, 10))
CL = {'point': '#4c72b0', 'extended': '#dd8452'}
mb = np.arange(20, 29.01, 0.25); mc = mb[:-1] + .125
for k, col in CL.items():
    s = c[ok & (c.det_class == k) & ~c.star]
    g = s.groupby(pd.cut(s.mag_f158_best, mb), observed=False).conc_f158.quantile([.16, .5, .84]).unstack()
    ax[0, 0].plot(mc, g[0.5], c=col, label=f'roman-phot "{k}" (non-star)'); ax[0, 0].fill_between(mc, g[0.16], g[0.84], color=col, alpha=.2, lw=0)
    s2 = s[np.isfinite(s.ad_size)]
    g2 = s2.groupby(pd.cut(s2.mag_f158_best, mb), observed=False).ad_size.quantile([.16, .5, .84]).unstack()
    ax[0, 1].plot(mc, g2[0.5] * 0.11, c=col, label=f'"{k}" (non-star)'); ax[0, 1].fill_between(mc, g2[0.16] * .11, g2[0.84] * .11, color=col, alpha=.2, lw=0)
st = c[ok & c.star]
ax[0, 0].plot(st.mag_f158_best, st.conc_f158, ',', c='k', alpha=.3); ax[0, 0].plot([], [], 'k.', label='star flag')
ax[0, 0].axhline(0.871, c='k', ls='--', lw=.8); ax[0, 0].text(20.2, 0.88, 'STPSF point source', fontsize=8)
ax[0, 0].set(xlabel='F158 mag_f158_best', ylabel='concentration f(0.33″)/f(1.1″)', ylim=(0, 1.2), xlim=(20, 29),
             title='(a) most roman-phot "point" sources are less concentrated than stars'); ax[0, 0].legend(fontsize=8, frameon=False)
ps = np.nanmedian(c.psf_size_tile) * .11
ax[0, 1].axhline(ps, c='k', ls='--', lw=.8, label=f'PSF (stars), σ = {ps:.3f}″'); ax[0, 1].axhline(1.3 * ps, c='k', ls=':', lw=.8, label='resolved above (1.3 × PSF)')
ax[0, 1].set(xlabel='F158 mag_f158_best', ylabel='adaptive-moment size √(σ_maj σ_min) (″)', yscale='log', xlim=(20, 29),
             title='(b) measured sizes: point class is resolved to F158 ≈ 27'); ax[0, 1].legend(fontsize=8, frameon=False)
# (c) light missed by the old point-source total
s = c[ok & c.kron_v2 & np.isfinite(c.mag_v1)]
d = s.mag_f158_best - s.mag_v1
g = s.assign(d=d).groupby(pd.cut(s.mag_v1, mb), observed=False).d.quantile([.16, .5, .84]).unstack()
ax[1, 0].plot(mc, g[0.5], 'C3'); ax[1, 0].fill_between(mc, g[0.16], g[0.84], color='C3', alpha=.2, lw=0); ax[1, 0].axhline(0, c='k', lw=.6)
ax[1, 0].set(xlabel='F158 old mag_f158_best (1.1″ point-source total)', ylabel='new (Kron) − old (mag)', xlim=(20, 29), ylim=(-1.2, 0.6),
             title=f'(c) {len(s):,} reclassified galaxies: Kron total vs old 1.1″ total'); ax[1, 0].grid(alpha=.3, lw=.4)
# (d) class_v2 counts
for k, col in (('galaxy', 'C1'), ('compact', 'C0'), ('star', 'k')):
    n, _ = np.histogram(c.mag_f158_best[ok & (c.class_v2 == k)], mb); ax[1, 1].step(mb[:-1], np.maximum(n, .5), where='post', c=col, label=f'{k} ({int((c.class_v2 == k).sum()):,})')
n, _ = np.histogram(c.mag_f158_best[ok & (c.det_class == 'extended')], mb); ax[1, 1].step(mb[:-1], np.maximum(n, .5), where='post', c='C1', ls=':', label='old: roman-phot extended')
ax[1, 1].set(yscale='log', xlabel='F158 mag_f158_best (v2)', ylabel='N per 0.25 mag', xlim=(18, 30), title='(d) class_v2: star / galaxy / compact')
ax[1, 1].legend(fontsize=8, frameon=False); ax[1, 1].grid(alpha=.3, lw=.4)
for a in ax.flat: a.grid(alpha=.3, lw=.4)
fig.tight_layout(); fig.savefig(f'{FIG}/v2_classes.png', dpi=150); fig.savefig(f'{FIG}/v2_classes.pdf'); plt.close(fig)
# streaks
fig, ax = plt.subplots(1, 2, figsize=(11, 4.3))
s = c[np.isfinite(c.ad_q) & (c.mag_f158_best < 29)].sample(300000, random_state=1)
ax[0].hexbin(s.ad_sig_maj / s.psf_size_tile, s.ad_q, gridsize=120, bins='log', cmap='Greys', extent=(0.5, 12, 0, 1), mincnt=1)
ax[0].axhline(0.2, c='C3', lw=.8); ax[0].axvline(2, c='C3', lw=.8); ax[0].text(6, 0.08, 'streak', color='C3')
ax[0].set(xlabel='σ_maj / PSF σ', ylabel='axis ratio σ_min/σ_maj', title='(a) adaptive-moment shape of every detection')
sk = c[c.streak]; nn = c[~c.streak & c.resolved]
for lab, q, col in (('streak', sk, 'C3'), ('other resolved', nn, 'C0')):
    ax[1].bar(lab, 100 * q.new_vs_default.mean(), color=col, alpha=.7)
    ax[1].text(lab, 100 * q.new_vs_default.mean() + 1, f'{100 * q.new_vs_default.mean():.0f} % new\n{100 * q.conf_other.mean():.0f} % other-band conf.', ha='center', fontsize=9)
ax[1].set(ylabel='% only in the 2σ detection', ylim=(0, 115), title=f'(b) {len(sk):,} streaks are almost all new detections')
fig.tight_layout(); fig.savefig(f'{FIG}/v2_streaks.png', dpi=150); plt.close(fig)
summ = dict(n=len(c), class_v2=c.class_v2.value_counts().to_dict(), kron_v2=int(c.kron_v2.sum()),
            dmag_kron_minus_old_median={f'{lo}-{lo+2}': float(np.nanmedian((s_ := c[ok & c.kron_v2 & (c.mag_v1 >= lo) & (c.mag_v1 < lo + 2)]).mag_f158_best - s_.mag_v1)) for lo in (20, 22, 24, 26)},
            streak=int(c.streak.sum()), streak_new=float(c.new_vs_default[c.streak].mean()), streak_conf=float(c.conf_other[c.streak].mean()),
            resolved_conf=float(c.conf_other[~c.streak & c.resolved].mean()))
print(json.dumps(summ, indent=1)); json.dump(summ, open(f'{FIG}/v2_summary.json', 'w'), indent=1)
