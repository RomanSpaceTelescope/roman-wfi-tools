"""PID 1084 stage 4c: per-epoch forced photometry -> one light-curve table + money plots.

Input : EPOCH_ROOT/planNN/forced/epoch_forced.parquet (merge_full.py of forced_full.py --ref-cat), the deep v2 catalogue.
Output: EPOCH_ROOT/lc1084_epochs.parquet  long table: id, plan, day, band, mag/err for psf, ap3, auto, r5, snr_psf, nexp, flag
        EPOCH_ROOT/lc1084_epoch_zp.csv    per (plan, band): median epoch − deep PSF mag of clean stars 18.5–22, NMAD, n
        FIG/epoch_zp_vs_day.png           money plot 1: flux scale of every filter epoch relative to the deep coadd
        FIG/epoch_repeatability.png       money plot 2: star rms across epochs vs magnitude, against the median error
Usage: python scripts/epoch1084/epoch_lc.py EPOCH_ROOT DEEP_V2_PARQUET FIG_DIR"""
import sys, glob, os, numpy as np, pandas as pd
import matplotlib; matplotlib.use('Agg'); import matplotlib.pyplot as plt
plt.rcParams.update({'font.family': 'serif', 'font.size': 10})
E, V2, FIG = sys.argv[1:4]; os.makedirs(FIG, exist_ok=True)
DAY = {2: 0, 3: 2, 4: 4, 5: 6, 6: 9, 8: 13, 9: 28, 10: 36, 12: 37, 13: 61}      # day 0 = 2026-10-01 (tab:epochs)
B = ['f087', 'f106', 'f129', 'f158', 'f184']
nmad = lambda v: 1.4826 * np.nanmedian(np.abs(v - np.nanmedian(v)))

deep = pd.read_parquet(V2, columns=['id', 'class_v2', 'flag'] + [f'mag_{b}_psf' for b in B])
rows = []
for f in sorted(glob.glob(f'{E}/plan*/forced/epoch_forced.parquet')):
    plan = int(f.split('/plan')[1][:2])
    c = pd.read_parquet(f); c = c[c.id.notna()]
    for b in B:
        if f'mag_{b}_psf' not in c:
            continue
        cv = c[f'nexp_{b}'].fillna(0) > 0
        d = c[cv]
        rows.append(pd.DataFrame(dict(id=d.id.astype(np.int64).values, plan=plan, day=DAY.get(plan, np.nan), band=b,
            **{f'mag_{k}': d[f'mag_{b}_{k}'].values for k in ('psf', 'ap3', 'auto', 'r5')},
            **{f'mag_{k}_err': d[f'mag_{b}_{k}_err'].values for k in ('psf', 'ap3', 'auto', 'r5')},
            **{f'mag_{k}_err_stat': (d[f'mag_{b}_{k}_err_stat'].values if f'mag_{b}_{k}_err_stat' in d else
                np.sqrt(np.clip(d[f'mag_{b}_{k}_err'].values ** 2 - d[f'sys_{b}'].values ** 2, 0, None))) for k in ('psf', 'ap3')},
            snr_psf=d[f'snr_{b}_psf'].values, nexp=d[f'nexp_{b}'].values, flag_band=d[f'flag_{b}'].values, flag=d.flag.values)))
    print(f, len(c), flush=True)
lc = pd.concat(rows, ignore_index=True)
lc.to_parquet(f'{E}/lc1084_epochs.parquet', index=False)
print('light curves:', len(lc), 'points,', lc.id.nunique(), 'sources', flush=True)

# ---- money plot 1: flux scale per filter epoch
st = deep[(deep.class_v2 == 'star') & (deep.flag == 0)].set_index('id')
zp = []
for (p, b), g in lc[lc.flag == 0].groupby(['plan', 'band']):
    m = st[f'mag_{b}_psf'].reindex(g.id.values).values
    ok = np.isfinite(m) & np.isfinite(g.mag_psf.values) & (m > 18.5) & (m < 22) & (g.flag_band.values == 0)
    dm = g.mag_psf.values[ok] - m[ok]
    zp.append(dict(plan=p, day=DAY.get(p), band=b, n=int(ok.sum()), dmag_med=np.median(dm) if ok.sum() else np.nan,
                   dmag_nmad=nmad(dm) if ok.sum() else np.nan))
zp = pd.DataFrame(zp); zp.to_csv(f'{E}/lc1084_epoch_zp.csv', index=False); print(zp.to_string())
col = dict(f087='#6a3d9a', f106='#1f78b4', f129='#33a02c', f158='#e6ab02', f184='#e31a1c')
fig, ax = plt.subplots(figsize=(7, 4))
for i, b in enumerate(B):
    z = zp[zp.band == b]
    if len(z):
        ax.errorbar(z.day + 0.4 * (i - 2), 1000 * z.dmag_med, 1000 * z.dmag_nmad / np.sqrt(z.n.clip(lower=1)), fmt='o', color=col[b], label=b.upper(), capsize=2)
ax.axhline(0, color='k', lw=0.6)
ax.set(xlabel='day (0 = 2026-10-01)', ylabel='epoch − deep, stars 18.5–22 [mmag]', title='PID 1084: flux scale of every filter epoch')
ax.legend(ncol=5, fontsize=8); fig.tight_layout(); fig.savefig(f'{FIG}/epoch_zp_vs_day.png', dpi=150)

# ---- money plot 2: repeatability of stars across epochs (after removing each epoch's offset)
lc2 = lc.merge(zp[['plan', 'band', 'dmag_med']], on=['plan', 'band'], how='left')
lc2['m'] = lc2.mag_psf - lc2.dmag_med.fillna(0)
s = lc2[lc2.id.isin(st.index) & (lc2.flag_band == 0)]
fig, axs = plt.subplots(1, 2, figsize=(9, 3.8), sharey=True)
for ax, b in zip(axs, ['f158', 'f184']):
    g = s[s.band == b].groupby('id').agg(mean=('m', 'mean'), rms=('m', 'std'), err=('mag_psf_err_stat', 'median'), n=('m', 'size'))
    g = g[g.n >= 4]
    ax.scatter(g['mean'], 1000 * g.rms, s=1, alpha=0.3, color=col[b], rasterized=True)
    bins = np.arange(17, 26, 0.5); k = np.digitize(g['mean'], bins)
    mr = [np.nanmedian(g.rms[k == j]) for j in range(1, len(bins))]; me = [np.nanmedian(g.err[k == j]) for j in range(1, len(bins))]
    ax.plot(bins[:-1] + 0.25, 1000 * np.array(mr), 'k-', label='median rms'); ax.plot(bins[:-1] + 0.25, 1000 * np.array(me), 'k--', label='median error')
    ax.set(yscale='log', xlabel=f'{b.upper()} (mean of epochs)', title=f'{b.upper()}: {len(g)} stars, ≥ 4 epochs')
axs[0].set_ylabel('rms across epochs [mmag]'); axs[0].legend(fontsize=8)
fig.tight_layout(); fig.savefig(f'{FIG}/epoch_repeatability.png', dpi=150)
print('figures in', FIG)
