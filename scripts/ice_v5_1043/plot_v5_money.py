"""Money plot: 1043 field-median flux change vs EP3 P1 per filter, all on one CRDS flat (flat fix):
no ice correction (R0f) vs v3, v4, v5 (free / constrained), v5.1-rcs (constrained), SED-based.
A perfect ice model gives 0 at every epoch.  Second figure: rms over epochs per filter and run,
split before / after 2026-11-18 (end of the v5 RCS fit).

python -I plot_v5_money.py TRENDS_DIR OUT_PREFIX
"""
import sys, os
import numpy as np, pandas as pd
import matplotlib; matplotlib.use('Agg'); import matplotlib.pyplot as plt
plt.rcParams.update({'font.family': 'serif', 'font.size': 9})
FILT = ['f062', 'f087', 'f106', 'f129', 'f146', 'f158', 'f184', 'f213']
T0 = 61311.2362                 # EP3 P1
T_V5 = 61362.896                # 2026-11-18 21:29 UTC, last RCS epoch of v4/v5
RUNS = [('R0f_factor', 'flat fix only (no ice corr.)', '0.4', 'o-'),
        ('R1_v3boszqe_noS0_flatfix', 'v3', 'C1', '^-'),
        ('R1_v4boszqe_noS0_flatfix', 'v4', 'C2', 'v-'),
        ('R1_v5_free_flatfix', 'v5 free (RCS only)', 'C4', 'd--'),
        ('R1_v5_constrained_flatfix', 'v5 constrained', 'C0', 's-'),
        ('R1_v5.1-rcs_constrained_flatfix', 'v5.1-rcs constrained', 'C3', 'o-')]


def load(d):
    t = pd.read_csv(f'{d}/01043_aper_dumo_trend.csv').query('sca == 0 and cell_x == -1').copy()
    t['day'] = t.mjd - T0
    return t


def main(T, out):
    runs = [(load(f'{T}/{k}_aper_dumo_cog10_auto'), lab, c, st) for k, lab, c, st in RUNS
            if os.path.exists(f'{T}/{k}_aper_dumo_cog10_auto/01043_aper_dumo_trend.csv')]
    fig, axs = plt.subplots(2, 4, figsize=(14, 6.5), sharex=True)
    rows = []
    for i, f in enumerate(FILT):
        a = axs.flat[i]
        for t, lab, c, st in runs:
            x = t[t['filter'] == f].sort_values('mjd')
            for seg, s in x.groupby('segment'):
                a.plot(s.day, s.pct, st, ms=3, lw=1, color=c, label=lab if (seg == x.segment.min() and i == 0) else None)
            for name, sel in (('to 11-18', x.mjd <= T_V5 + 0.5), ('after 11-18', x.mjd > T_V5 + 0.5)):
                rows.append(dict(filter=f.upper(), run=lab, window=name, n=int(sel.sum()),
                                 rms_pct=float(np.sqrt(np.mean(x.pct[sel] ** 2))) if sel.any() else np.nan,
                                 max_pct=float(np.abs(x.pct[sel]).max()) if sel.any() else np.nan))
        a.axhline(0, color='k', lw=0.5); a.axvline(T_V5 - T0, color='k', lw=0.6, ls=':')
        a.set_title(f.upper()); a.grid(alpha=0.3)
        if i % 4 == 0: a.set_ylabel('field flux change vs EP3 P1 (%)')
        if i >= 4: a.set_xlabel('days since EP3 P1 (2026-09-28)')
    axs.flat[0].legend(fontsize=7, loc='best')
    fig.suptitle('PID 1043, roman_0104 put on one CRDS flat, then SED-based ice correction '
                 '(dotted: end of v5 RCS fit, 11-18)')
    fig.tight_layout(); fig.savefig(out + '_trends.png', dpi=150)
    r = pd.DataFrame(rows); r.to_csv(out + '_rms.csv', index=False)
    fig, axs = plt.subplots(1, 2, figsize=(13, 4), sharey=True)
    for a, w in zip(axs, ('to 11-18', 'after 11-18')):
        p = r[r.window == w].pivot(index='filter', columns='run', values='rms_pct')
        p = p[[lab for _, lab, *_ in RUNS if lab in p.columns]]
        p.plot.bar(ax=a, color=[c for _, lab, c, _ in RUNS if lab in p.columns], width=0.8, legend=(w == 'to 11-18'))
        a.set_title(f'rms over epochs, {w}'); a.set_ylabel('rms field change (%)'); a.grid(alpha=0.3, axis='y')
    axs[0].legend(fontsize=7)
    fig.tight_layout(); fig.savefig(out + '_rms.png', dpi=150)
    print(r.pivot_table(index=['window', 'filter'], columns='run', values='rms_pct').round(2).to_string())


if __name__ == '__main__':
    main(*sys.argv[1:3])
