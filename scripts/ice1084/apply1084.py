"""Apply the per-source flat-strip x v5.1-rcs ice factor <F> (factors1084.py) to the 1084 catalogues, then plot.

  epoch light curves: mag_*_ice = mag_* + 2.5 log10 <F>(plan, band, id)
  deep v2 catalogue:  flux_<b>_* / <F>_deep(b, id); mag_<b>_*_ice = mag_<b>_* + 2.5 log10 <F>
Money plot: non-saturated stars (deep class_v2 star, flag 0, 19 < m < 22.5), epoch - star median, before / after,
per band, F158 also by F129-F184 colour tercile.

python -I apply1084.py FACTORS_DIR EPOCH_ROOT DEEP_V2 OUT_DIR FIG_PREFIX
"""
import sys, os, glob, re
import numpy as np, pandas as pd
import matplotlib; matplotlib.use('Agg'); import matplotlib.pyplot as plt
plt.rcParams.update({'font.family': 'serif', 'font.size': 9})
B = ['f087', 'f106', 'f129', 'f158', 'f184']
nmad = lambda v: 1.4826 * np.median(np.abs(v - np.median(v)))


def factors(FD, pattern):
    out = {}
    for d in sorted(glob.glob(f'{FD}/{pattern}')):
        f = pd.read_parquet(f'{d}/factors.parquet', columns=['id', 'dmag', 'P', 'inv_ice_norm', 'n_inputs'])
        out[os.path.basename(d)] = f
    return out


def main(FD, E, V2, OUT, FIG):
    os.makedirs(OUT, exist_ok=True); os.makedirs(os.path.dirname(FIG), exist_ok=True)
    if os.path.exists(f'{OUT}/full1084_forced_5band_v2_ice.parquet'):      # plots only
        lc = pd.read_parquet(f'{OUT}/lc1084_epochs_ice.parquet'); deep = pd.read_parquet(f'{OUT}/full1084_forced_5band_v2_ice.parquet')
        return plots(lc, deep, FIG)
    # ---- epoch light curves
    ep = factors(FD, 'mosaics_epochs_*')
    parts = []
    for k, f in ep.items():
        m = re.search(r'plan(\d\d)_filter_(F\d+)_', k); f = f.copy()
        f['plan'] = int(m[1]); f['band'] = m[2].lower(); parts.append(f)
    fe = pd.concat(parts, ignore_index=True).rename(columns={'dmag': 'dmag_ice', 'P': 'P_ice',
                                                             'inv_ice_norm': 'inv_ice_norm', 'n_inputs': 'n_inputs_ice'})
    lc = pd.read_parquet(f'{E}/lc1084_epochs.parquet')
    lc['plan_i'] = lc.plan.astype(int)
    lc = lc.merge(fe.rename(columns={'plan': 'plan_i'}), on=['id', 'plan_i', 'band'], how='left').drop(columns='plan_i')
    for c in ('mag_psf', 'mag_ap3', 'mag_auto', 'mag_r5'):
        lc[c + '_ice'] = lc[c] + lc.dmag_ice
    lc.to_parquet(f'{OUT}/lc1084_epochs_ice.parquet', index=False)
    print('epoch rows', len(lc), 'with a factor', round(float(lc.dmag_ice.notna().mean()), 4))
    print(lc.groupby(['band', 'plan']).dmag_ice.median().unstack(0).round(4).to_string())
    # ---- deep catalogue
    dp = factors(FD, 'mosaics_full_*')
    deep = pd.read_parquet(V2)
    for k, f in dp.items():
        b = re.search(r'filter_(F\d+)_', k)[1].lower()
        deep = deep.merge(f.rename(columns={'dmag': f'dmag_ice_{b}', 'P': f'P_ice_{b}', 'inv_ice_norm': f'inv_ice_norm_{b}',
                                            'n_inputs': f'n_inputs_ice_{b}'}), on='id', how='left')
        F = 10 ** (0.4 * deep[f'dmag_ice_{b}'])
        for c in [c for c in deep.columns if c.startswith(f'flux_{b}_') and not c.endswith(('_ice',))]:
            deep[c + '_ice'] = deep[c] / F
        for c in [c for c in deep.columns if re.fullmatch(f'mag_{b}_(psf|ap3|auto|r5|best)', c)]:
            deep[c + '_ice'] = deep[c] + deep[f'dmag_ice_{b}']
    deep.to_parquet(f'{OUT}/full1084_forced_5band_v2_ice.parquet', index=False)
    print('deep dmag per band (median, p5, p95):')
    for b in B:
        c = f'dmag_ice_{b}'
        if c in deep: print(b, np.round(deep[c].quantile([.5, .05, .95]).to_numpy(), 4), 'coverage', round(float(deep[c].notna().mean()), 3))
    return plots(lc, deep, FIG)


def plots(lc, deep, FIG):
    # ---- money plot: stars vs epoch, before / after
    st = deep[(deep.class_v2 == 'star') & (deep.flag == 0)][['id'] + [f'mag_{b}_psf' for b in B]].copy()
    st['col'] = st.mag_f129_psf - st.mag_f184_psf
    q = np.nanpercentile(st.col, [100 / 3, 200 / 3]); st['cbin'] = np.where(np.isfinite(st.col), np.digitize(st.col, q), -1)
    s = lc[(lc.flag_band == 0) & lc.mag_psf.notna() & lc.dmag_ice.notna()].merge(st, on='id')
    s['mdeep'] = s.apply(lambda r: r[f'mag_{r.band}_psf'], axis=1) if len(s) < 2e6 else np.nan
    s = s[(s.mdeep > 19) & (s.mdeep < 22.5)]
    for tag, c in (('raw', 'mag_psf'), ('ice', 'mag_psf_ice')):
        s['dm_' + tag] = s[c] - s.groupby(['id', 'band'])[c].transform('median')
    s = s[s.groupby(['id', 'band']).dm_raw.transform('size') >= 3]
    bands = [b for b in B if s.band.eq(b).any() and s[s.band == b].day.nunique() > 1]
    fig, axs = plt.subplots(len(bands), 2, figsize=(12, 2.4 * len(bands)), sharex=True, sharey='row', squeeze=False)
    rows = []
    for i, b in enumerate(bands):
        x = s[s.band == b]
        for j, tag in enumerate(('raw', 'ice')):
            a = axs[i, j]
            g = x.groupby('day')['dm_' + tag].agg(['median', nmad, 'size'])
            a.errorbar(g.index, 1000 * g['median'], 1000 * g['<lambda_0>'] / np.sqrt(g['size']), fmt='o-', color='k', ms=4, lw=0.8,
                       capsize=2, label='all stars')
            if b == 'f158':
                for k, cc in zip(range(3), ('#1f5fbf', '#3a9a3a', '#c0392b')):
                    gg = x[x.cbin == k].groupby('day')['dm_' + tag].median()
                    a.plot(gg.index + 0.3 * (k - 1), 1000 * gg, 's--', ms=3, lw=0.7, color=cc,
                           label=['blue', 'mid', 'red'][k] + ' F129−F184 tercile')
            a.axhline(0, color='k', lw=0.5); a.grid(alpha=0.3)
            rms = float(np.sqrt(np.mean(g['median'] ** 2))) * 1000
            a.text(0.01, 0.92, f'{b.upper()}  {x.id.nunique()} stars, rms over epochs {rms:.1f} mmag', transform=a.transAxes, fontsize=8, va='top')
            rows.append(dict(band=b, version=tag, rms_mmag=rms, max_mmag=float(np.abs(g['median']).max()) * 1000, n_epochs=len(g)))
            if j == 0: a.set_ylabel('Δm epoch − star median [mmag]')
            if i == 0: a.set_title(['as measured (CRDS flats with ice_norm)', 'ice_norm stripped, ÷ v5.1-rcs SED-based ice factor'][j])
            if b == 'f158' and j == 0: a.legend(fontsize=7, loc='lower left')
    for a in axs[-1]: a.set_xlabel('day (0 = 2026-10-01)')
    fig.suptitle('PID 1084 non-saturated stars (19 < m < 22.5) in the 24 epoch mosaics, before / after the ice correction')
    fig.tight_layout(); fig.savefig(FIG + '_star_lc.png', dpi=150)
    r = pd.DataFrame(rows); r.to_csv(FIG + '_star_lc_rms.csv', index=False)
    print(r.pivot(index='band', columns='version', values='rms_mmag').round(1).to_string())
    # ---- correction size per epoch (all sources), and what it is made of
    fig, axs = plt.subplots(1, 3, figsize=(13, 3.6))
    t = lc.dropna(subset=['dmag_ice']).groupby(['band', 'day']).agg(d=('dmag_ice', 'median'), P=('P_ice', 'median'),
                                                                    I=('inv_ice_norm', 'median')).reset_index()
    for b, g in t.groupby('band'):
        axs[0].plot(g.day, 1000 * g.d, 'o-', ms=4, label=b.upper())
        axs[1].plot(g.day, 1000 * 2.5 * np.log10(g.P), 'o-', ms=4)
        axs[2].plot(g.day, 1000 * 2.5 * np.log10(g.I), 'o-', ms=4)
    for a, ti in zip(axs, ('total correction  2.5 log10 <F>', 'ice part  2.5 log10 <P_v5.1>', 'flat part  2.5 log10 <1/ice_norm>')):
        a.set_title(ti); a.set_xlabel('day (0 = 2026-10-01)'); a.grid(alpha=0.3); a.axhline(0, color='k', lw=0.5)
    axs[0].set_ylabel('added to the magnitude [mmag] (median source)'); axs[0].legend(fontsize=7)
    fig.tight_layout(); fig.savefig(FIG + '_correction.png', dpi=150)


if __name__ == '__main__':
    main(*sys.argv[1:6])
