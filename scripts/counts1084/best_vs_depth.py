"""Per depth zone: how mag_f158_best relates to the fixed 0.55" aperture, per catalogue and detection class;
and what the bright (r5 18-20) sources are. Usage: python best_vs_depth.py EXPTIME_DIR FIGDIR NAME=CAT [NAME=CAT ...]"""
import sys, numpy as np, pandas as pd, matplotlib
matplotlib.use('Agg'); import matplotlib.pyplot as plt
from astropy.io import fits
plt.rcParams.update({'font.family': 'serif', 'mathtext.fontset': 'dejavuserif'})
EXD, FIG = sys.argv[1:3]; cats = dict(a.split('=', 1) for a in sys.argv[3:])
T = np.nan_to_num(fits.getdata(f'{EXD}/exptime_filter_F158_n213_bin8.fits').astype(float)) / 3600.
BINS = [0, 0.25, 0.5, 2, 8, 40]; LAB = ['0–0.25 h', '0.25–0.5 h', '0.5–2 h', '2–8 h', '8–40 h']
fig, ax = plt.subplots(1, 3, figsize=(16, 4.6))
for (name, p), ls in zip(cats.items(), ['-', '--', ':']):
    c = pd.read_parquet(p, columns=['x_mosaic', 'y_mosaic', 'mag_f158_best', 'mag_f158_r5', 'mag_f158_auto', 'det_class', 'flag'])
    t = T[np.clip((c.y_mosaic // 8).astype(int), 0, T.shape[0] - 1), np.clip((c.x_mosaic // 8).astype(int), 0, T.shape[1] - 1)]
    c['z'] = pd.cut(t, BINS, labels=LAB, right=False)
    s = c[c.mag_f158_r5.between(22.5, 24.5)]
    g = s.groupby('z', observed=True).apply(lambda q: pd.Series(dict(
        n=len(q), f_ext=(q.det_class == 'extended').mean(),
        best_r5=np.nanmedian(q.mag_f158_best - q.mag_f158_r5),
        best_r5_ext=np.nanmedian((q.mag_f158_best - q.mag_f158_r5)[q.det_class == 'extended']),
        best_r5_pt=np.nanmedian((q.mag_f158_best - q.mag_f158_r5)[q.det_class == 'point']),
        frac_best_lt_r5m1=np.mean((q.mag_f158_best - q.mag_f158_r5) < -1))), include_groups=False)
    print(f'== {name}: sources with 22.5 < r5 < 24.5\n', g.round(3).to_string())
    b = c[c.mag_f158_r5.between(18, 20)]
    print(f'{name}: r5 18-20 by zone and det_class\n', pd.crosstab(b.z, b.det_class).to_string())
    x = np.arange(5)
    ax[0].plot(x, g.best_r5_ext, 'o' + ls, c='C1', label=f'{name} extended'); ax[0].plot(x, g.best_r5_pt, 's' + ls, c='C0', label=f'{name} point')
    ax[1].plot(x, g.f_ext, 'o' + ls, c='k', label=name)
    ax[2].plot(x, g.frac_best_lt_r5m1, 'o' + ls, c='C3', label=name)
for a, t, y in zip(ax, ['(a) median mag_best − mag_r5 (22.5 < r5 < 24.5)', '(b) fraction roman-phot "extended"', '(c) fraction with mag_best < mag_r5 − 1'],
                   ['Δm (mag)', 'fraction', 'fraction']):
    a.set_xticks(range(5), LAB, fontsize=8); a.set(title=t, ylabel=y); a.grid(alpha=.3, lw=.4); a.legend(fontsize=7, frameon=False)
fig.tight_layout(); fig.savefig(f'{FIG}/best_vs_depth.png', dpi=150)
