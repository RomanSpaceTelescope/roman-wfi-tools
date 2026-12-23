"""Roman/CALSPEC per filter x SCA: roman_0077 (Nov, uncorrected) vs roman_0104 (Dec).

python -I scripts/absflux0104/compare.py OLD_DET NEW_DET OUTDIR [--col dmag_model_dumo] [--col-new C] [--labels 'A,B']

dmag = measured - synthetic (CALSPEC model x per-SCA throughput). ratio = 10^(-0.4 dmag)
(> 1: Roman reads bright). Per standard x filter x SCA median, then median over standards.
Writes compare_sca.csv, compare_filter.csv, money_ratio_sca.png, money_ratio_hist.png.
"""
import argparse, os
import numpy as np, pandas as pd
import matplotlib; matplotlib.use('Agg')
import matplotlib.pyplot as plt

plt.rcParams.update({'font.family': 'serif', 'mathtext.fontset': 'dejavuserif'})
FILTERS = ['F062', 'F087', 'F106', 'F129', 'F146', 'F158', 'F184', 'F213']
WDS = ['WD1657+343', 'WD1057+719', 'WDFS0458-56', 'WDFS1557+55']


def per_sca(det, col):
    d = det[(det.program == 1009) & det[col].notna() & det.sca.notna()].copy()
    d['sca'] = d.sca.astype(int)
    s = d.groupby(['standard', 'filter', 'sca'])[col].median().reset_index()
    s['ratio'] = 10 ** (-0.4 * s[col])
    return s


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument('old'); ap.add_argument('new'); ap.add_argument('out')
    ap.add_argument('--col', default='dmag_model_dumo')
    ap.add_argument('--col-new', help='column of NEW (default: --col)')
    ap.add_argument('--labels', default='roman_0077 (no zp table),roman_0104')
    a = ap.parse_args(); os.makedirs(a.out, exist_ok=True)
    L0, L1 = a.labels.split(',')
    so, sn = per_sca(pd.read_csv(a.old), a.col), per_sca(pd.read_csv(a.new), a.col_new or a.col)
    m = so.merge(sn, on=['standard', 'filter', 'sca'], suffixes=('_0077', '_0104'))
    m.to_csv(os.path.join(a.out, 'compare_star_sca.csv'), index=False)
    rows = []
    for f in FILTERS:
        for tag, s in (('0077', so), ('0104', sn)):
            g = s[s['filter'] == f]
            for who, gg in (('all', g), ('WD', g[g.standard.isin(WDS)])):
                sca = gg.groupby('sca').ratio.median()
                if len(sca) == 0:
                    continue
                q = np.percentile(sca, [25, 75])
                rows.append(dict(filter=f, calib=tag, stars=who, n_sca=len(sca), median=np.median(sca),
                                 rms_robust=0.7413 * (q[1] - q[0]) / np.median(sca),
                                 rms=np.std(sca) / np.median(sca)))
    T = pd.DataFrame(rows); T.to_csv(os.path.join(a.out, 'compare_filter.csv'), index=False)
    print(T.to_string(index=False, float_format='%.4f'))

    # money plot: per-SCA ratio (median over standards), old vs new, one panel per filter
    fig, axs = plt.subplots(2, 4, figsize=(15, 6.5), sharex=True, sharey=True)
    for ax, f in zip(axs.flat, FILTERS):
        for tag, s, c, mk in ((L0, so, '0.55', 's'), (L1, sn, 'C3', 'o')):
            g = s[s['filter'] == f]
            for st, gg in g.groupby('standard'):
                ax.plot(gg.sca + (0.15 if tag == L1 else -0.15), gg.ratio, mk, ms=2.5, color=c, alpha=0.35)
            med = g.groupby('sca').ratio.median()
            ax.plot(med.index, med.values, mk + '-', color=c, ms=5, lw=1,
                    label=f'{tag}: {np.median(med):.3f}')
        ax.axhline(1, color='k', lw=0.8)
        ax.set_title(f); ax.legend(fontsize=7, loc='upper left')
        ax.set_xticks(range(1, 19, 2))
    for ax in axs[1]: ax.set_xlabel('SCA')
    for ax in axs[:, 0]: ax.set_ylabel('Roman / CALSPEC')
    axs[0, 0].set_ylim(0.85, 1.3)
    fig.suptitle('PID 1009 CALSPEC standards: flux ratio per SCA (small: each standard, line: median)')
    fig.tight_layout(); fig.savefig(os.path.join(a.out, 'money_ratio_sca.png'), dpi=150)

    fig, ax = plt.subplots(1, 2, figsize=(11, 4))
    for i, f in enumerate(FILTERS):
        for j, (s, tag) in enumerate(((so, '0077'), (sn, '0104'))):
            med = s[s['filter'] == f].groupby('sca').ratio.median()
            ax[j].plot(np.full(len(med), i) + np.random.uniform(-.15, .15, len(med)), med, '.', color=f'C{i}')
            ax[j].errorbar(i, np.median(med), fmt='k_', ms=18)
    for j, tag in enumerate((L0, L1)):
        ax[j].axhline(1, color='k', lw=.8); ax[j].set_title(tag)
        ax[j].set_xticks(range(8)); ax[j].set_xticklabels(FILTERS); ax[j].set_ylim(0.85, 1.3)
    ax[0].set_ylabel('Roman / CALSPEC (per SCA)')
    fig.tight_layout(); fig.savefig(os.path.join(a.out, 'money_ratio_filters.png'), dpi=150)


if __name__ == '__main__':
    main()
