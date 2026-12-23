"""PID 1084: add statistical-only magnitude errors to the ice-corrected light curves, then test repeatability.

mag_{psf,ap3}_err in the epoch catalogues = statistical (+) sys_<b>, where sys_<b> holds a 0.02 mag EE(1.1") term that is
the same at every epoch (merge_full.py). For light curves the right error is the statistical one:
  mag_{psf,ap3}_err_stat = sqrt(err^2 - sys_<b>^2)        (sys_<b> from each plan's epoch_forced.parquet)
Writes the columns into LC_ICE (in place, via a temp file) plus sys_epoch, and the money plot
FIG_epoch_repeatability_stat.png / .csv: star rms across epochs (ice-corrected) vs median total and statistical error.

python -I add_stat_err.py EPOCH_ROOT LC_ICE DEEP_V2 FIG_PREFIX
"""
import sys, glob, os, numpy as np, pandas as pd
import matplotlib; matplotlib.use('Agg'); import matplotlib.pyplot as plt
plt.rcParams.update({'font.family': 'serif', 'font.size': 9})
E, LC, V2, FIG = sys.argv[1:5]
B = ['f087', 'f106', 'f129', 'f158', 'f184']

parts = []
for f in sorted(glob.glob(f'{E}/plan*/forced/epoch_forced.parquet')):
    plan = int(f.split('/plan')[1][:2])
    import pyarrow.parquet as pq
    names = pq.read_schema(f).names
    c = pd.read_parquet(f, columns=['id'] + [f'sys_{b}' for b in B if f'sys_{b}' in names])
    c = c[c.id.notna()]
    for b in B:
        if f'sys_{b}' in c:
            parts.append(pd.DataFrame(dict(id=c.id.astype(np.int64).values, plan=plan, band=b, sys_epoch=c[f'sys_{b}'].values)))
sy = pd.concat(parts, ignore_index=True).drop_duplicates(['id', 'plan', 'band'])

lc = pd.read_parquet(LC)
lc = lc.drop(columns=[c for c in ('sys_epoch', 'mag_psf_err_stat', 'mag_ap3_err_stat') if c in lc])
n0 = len(lc)
lc = lc.merge(sy, on=['id', 'plan', 'band'], how='left'); assert len(lc) == n0
for k in ('psf', 'ap3'):
    lc[f'mag_{k}_err_stat'] = np.sqrt(np.clip(lc[f'mag_{k}_err'] ** 2 - lc.sys_epoch ** 2, 0, None))
print('rows', n0, 'with sys', round(float(lc.sys_epoch.notna().mean()), 4))
print('median sys per band [mmag]:', (1000 * lc.groupby('band').sys_epoch.median()).round(1).to_dict())
tmp = LC + '.tmp'; lc.to_parquet(tmp, index=False); os.replace(tmp, LC)

# ---- money plot: ice-corrected stars, rms across epochs vs errors
deep = pd.read_parquet(V2, columns=['id', 'class_v2', 'flag'])
st = set(deep.id[(deep.class_v2 == 'star') & (deep.flag == 0)])
s = lc[lc.id.isin(st) & (lc.flag_band == 0) & lc.mag_psf_ice.notna()]
col = dict(f087='#6a3d9a', f106='#1f78b4', f129='#33a02c', f158='#e6ab02', f184='#e31a1c')
bands = [b for b in ('f129', 'f158', 'f184') if (s.band == b).any()]
fig, axs = plt.subplots(1, len(bands), figsize=(3.3 * len(bands), 3.6), sharey=True)
rows = []
for ax, b in zip(np.atleast_1d(axs), bands):
    g = s[s.band == b].groupby('id').agg(mean=('mag_psf_ice', 'mean'), rms=('mag_psf_ice', 'std'),
                                        err=('mag_psf_err', 'median'), stat=('mag_psf_err_stat', 'median'), n=('plan', 'size'))
    g = g[g.n >= 4]
    ax.scatter(g['mean'], 1000 * g.rms, s=1, alpha=0.25, color=col[b], rasterized=True)
    bins = np.arange(17, 26, 0.5); k = np.digitize(g['mean'], bins)
    for j in range(1, len(bins)):
        h = g[k == j]
        if len(h) >= 10:
            rows.append(dict(band=b, mag=bins[j - 1] + 0.25, n=len(h), rms=h.rms.median(), err_total=h.err.median(),
                             err_stat=h.stat.median(), ratio_stat=(h.rms / h.stat).median()))
    t = pd.DataFrame([r for r in rows if r['band'] == b])
    if len(t):
        ax.plot(t.mag, 1000 * t.rms, 'k-', label='median rms (ice-corrected)')
        ax.plot(t.mag, 1000 * t.err_total, 'k--', label='median error, catalogue (with 0.02 sys)')
        ax.plot(t.mag, 1000 * t.err_stat, 'k:', label='median error, statistical only')
    ax.set(yscale='log', xlabel=f'{b.upper()} (mean of epochs)', title=f'{b.upper()}: {len(g)} stars, ≥ 4 epochs')
np.atleast_1d(axs)[0].set_ylabel('rms across epochs [mmag]'); np.atleast_1d(axs)[0].legend(fontsize=7)
fig.tight_layout(); fig.savefig(FIG + '_epoch_repeatability_stat.png', dpi=150)
t = pd.DataFrame(rows); t.to_csv(FIG + '_epoch_repeatability_stat.csv', index=False)
print(t.round(4).to_string())
