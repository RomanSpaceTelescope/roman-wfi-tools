"""Paper figure: what the PID 1084 F158 catalogue reaches (single "money" figure, two-column width).
(a, b) 20" RGB cutouts (F184/F158/F106, one flux scale) in the > 10 h area with every detection drawn by class_v2
       (galaxy: ellipse of its own shape, 3σ; compact: circle; star: +), colour = F158 total magnitude.
(c)    F158 detection completeness of injected point sources (lines) and galaxies (dashed) per depth zone, logistic fits.
(d)    galaxy number counts per depth zone, corrected for completeness where C > 0.5 (raw: thin steps).
Usage: python fig_catalog_money.py MOSAIC_ROOT V2_CATALOG RECOVERED.csv COMPL_TABLE.csv EXPTIME_DIR OUTPNG [--centres x,y;x,y]"""
import sys, argparse, numpy as np, pandas as pd, matplotlib
matplotlib.use('Agg'); import matplotlib.pyplot as plt
from matplotlib.patches import Ellipse, Circle
from astropy.io import fits
from astropy.visualization import make_lupton_rgb
from scipy.optimize import curve_fit
plt.rcParams.update({'font.family': 'serif', 'mathtext.fontset': 'dejavuserif', 'font.size': 8, 'axes.linewidth': .6,
                     'xtick.direction': 'in', 'ytick.direction': 'in', 'xtick.top': True, 'ytick.right': True})
ap = argparse.ArgumentParser(); [ap.add_argument(k) for k in ('mosaic', 'cat', 'rec', 'tab', 'exd', 'out')]
ap.add_argument('--centres', default='29622,51902;26876,51302'); ap.add_argument('--size', type=float, default=20.0)
a = ap.parse_args(); TS = 4096; H = int(round(a.size / 0.11 / 2))
LAB = {'F106': 'F106_n24', 'F158': 'F158_n213', 'F184': 'F184_n108'}
cols = ['x_mosaic', 'y_mosaic', 'class_v2', 'det_class', 'kron_v2', 'mag_f158_best', 'semimajor_axis', 'semiminor_axis', 'orientation',
        'ad_sig_maj', 'ad_sig_min', 'ad_theta', 'flag', 'texp_f158', 'streak']
c = pd.read_parquet(a.cat, columns=cols)
BIN = [(-99, 24, '#c7f9cc'), (24, 26, '#ffd23f'), (26, 27, '#ff8c42'), (27, 28, '#ff4f9a'), (28, 99, '#4cc9f0')]
BL = ['< 24', '24–26', '26–27', '27–28', '> 28']
mcol = lambda m: next(cc for lo, hi, cc in BIN if lo <= m < hi)


def cut(band, x, y):
    tx, ty = (x // TS) * TS, (y // TS) * TS; t = f'x{x // TS:02d}y{y // TS:02d}'
    with fits.open(f'{a.mosaic}/filter_{LAB[band]}/tiles/filter_{LAB[band]}_{t}.fits', memmap=True) as h:
        big = h[0].section[y - ty - 400:y - ty + 400, x - tx - 400:x - tx + 400].astype(float)
    v = big[np.isfinite(big)]
    for _ in range(4):
        m, sd = np.median(v), 1.4826 * np.median(np.abs(v - np.median(v))); v = v[np.abs(v - m) < 3 * sd]
    return np.nan_to_num(big[400 - H:400 + H, 400 - H:400 + H] - m), sd


fig = plt.figure(figsize=(7.1, 6.4))
gs = fig.add_gridspec(2, 2, height_ratios=[1, 0.95], hspace=0.22, wspace=0.26, left=0.08, right=0.98, top=0.97, bottom=0.08)
for k, cs in enumerate(a.centres.split(';')):
    x, y = map(int, cs.split(',')); ax = fig.add_subplot(gs[0, k])
    (r, _), (g, sg), (b, _) = (cut(bd, x, y) for bd in ('F184', 'F158', 'F106'))
    ax.imshow(make_lupton_rgb(r / sg, g / sg, b / sg, minimum=-1.5, stretch=25, Q=8), origin='lower', interpolation='nearest')
    s = c[(np.abs(c.x_mosaic - x) < H + 40) & (np.abs(c.y_mosaic - y) < H + 40) & np.isfinite(c.mag_f158_best)]
    sin = s[(np.abs(s.x_mosaic - x) < H) & (np.abs(s.y_mosaic - y) < H)]
    for _, e in s.iterrows():
        px, py = e.x_mosaic - x + H, e.y_mosaic - y + H; col = mcol(e.mag_f158_best)
        if e.streak:
            continue                                  # spike / trail fragments (flag `streak`) are not drawn
        if e.class_v2 in ('star', 'bright_star'):
            ax.plot(px, py, '+', ms=6, mew=.9, c=col)
        elif e.class_v2 == 'galaxy':
            A_, B_, th = (e.semimajor_axis, e.semiminor_axis, e.orientation) if e.det_class == 'extended' else (e.ad_sig_maj, e.ad_sig_min, e.ad_theta)
            ax.add_patch(Ellipse((px, py), 6 * max(A_, .8), 6 * max(B_, .8), angle=th, fill=False, ec=col, lw=.6, clip_on=True))
        else:
            ax.add_patch(Circle((px, py), 3.5, fill=False, ec=col, lw=.6))
    ax.set_xlim(-.5, 2 * H - .5); ax.set_ylim(-.5, 2 * H - .5); ax.set_xticks([]); ax.set_yticks([])
    ax.plot([8, 8 + 2 / 0.11], [8, 8], 'w-', lw=1.5); ax.text(8, 13, '2″', color='w', fontsize=7)
    t = sin.texp_f158.median() / 3600; n = sin.class_v2.value_counts()
    ax.text(0.02, 0.98, f'({"ab"[k]}) F158 {t:.0f} h', transform=ax.transAxes, va='top', color='w', fontsize=8, fontweight='bold')
    ax.text(0.98, 0.98, f'{n.get("galaxy", 0)} galaxies, {n.get("compact", 0)} compact', transform=ax.transAxes, va='top', ha='right', color='w', fontsize=7)
hs = [plt.Line2D([], [], c=cc, lw=1.5, label=l) for (_, _, cc), l in zip(BIN, BL)]
fig.legend(handles=hs, loc='center', bbox_to_anchor=(0.53, 0.505), ncol=5, frameon=False, fontsize=7, handlelength=1.5,
           title='F158 total magnitude (AB): ellipse = galaxy (own shape), circle = compact, + = star', title_fontsize=7)
# (c) completeness
f = pd.read_csv(a.rec); T = fits.getdata(f'{a.exd}/exptime_filter_F158_n213_bin8.fits') / 3600.
BINS = [(0, 0.25), (0.25, 0.5), (0.5, 2), (2, 8), (8, 40)]; DC = ['#1b4f9c', '#3a9e5c', '#c9a227', '#d1495b', '#7b2d8b']
logi = lambda m, c0, m50, w: c0 / (1 + np.exp((m - m50) / w)); mb = np.arange(21, 30.01, 0.25); mc = mb[:-1] + .125
ax = fig.add_subplot(gs[1, 0]); P = {}
for bb, col in zip(BINS, DC):
    for kind, ls, mk in (('point', '-', 'o'), ('galaxy', '--', None)):
        s = f[(f.kind == kind) & (f.t_h >= bb[0]) & (f.t_h < bb[1])]
        n, _ = np.histogram(s.mag_in, mb); kk, _ = np.histogram(s.mag_in[s.found], mb); cc = kk / np.maximum(n, 1)
        p, _ = curve_fit(logi, mc[n > 5], cc[n > 5], p0=[.9, 27, .3], bounds=([.5, 22, .05], [1, 31, 2])); P[(kind, bb)] = p
        mm = np.linspace(22, 30, 300); ax.plot(mm, logi(mm, *p), ls, c=col, lw=1 if kind == 'point' else .8,
                                               label=f'{bb[0]:g}–{bb[1]:g} h ({s.t_h.median():.2g} h)' if kind == 'point' else None)
        if mk: ax.plot(mc[n > 5], cc[n > 5], mk, ms=1.6, c=col)
ax.plot([], [], 'k-', lw=1, label='point sources'); ax.plot([], [], 'k--', lw=.8, label='galaxies')
ax.set(xlabel='injected F158 total magnitude (AB)', ylabel='fraction recovered', xlim=(22, 30), ylim=(0, 1.02))
ax.text(0.03, 0.05, '(c)', transform=ax.transAxes, fontweight='bold'); ax.legend(fontsize=6, frameon=False, loc='lower left', bbox_to_anchor=(0.08, 0.0))
# (d) corrected galaxy counts
ax = fig.add_subplot(gs[1, 1]); pa = (8 * 0.11 / 3600) ** 2
cc_ = c[(c.class_v2.isin(['galaxy', 'compact'])) & (c.flag & 5 == 0) & np.isfinite(c.mag_f158_best)]
th = T[np.clip((cc_.y_mosaic.values // 8).astype(int), 0, T.shape[0] - 1), np.clip((cc_.x_mosaic.values // 8).astype(int), 0, T.shape[1] - 1)]
mb2 = np.arange(18, 30.01, 0.5); mc2 = mb2[:-1] + .25
for bb, col in zip(BINS, DC):
    area = np.sum((T >= bb[0]) & (T < bb[1]) & (T > 0)) * pa
    n, _ = np.histogram(cc_.mag_f158_best[(th >= bb[0]) & (th < bb[1])], mb2); y = n / area
    ax.step(mb2[:-1], np.where(n > 0, y, np.nan), where='post', c=col, lw=.5, alpha=.6)
    cm = logi(mc2, *P[('galaxy', bb)]); g = cm > 0.5
    ax.plot(mc2[g], y[g] / cm[g], 'o-', ms=2, lw=.9, c=col, label=f'{bb[0]:g}–{bb[1]:g} h, {area:.2f} deg²')
ax.set(yscale='log', xlabel='F158 total magnitude (AB)', ylabel=r'galaxies deg$^{-2}$ (0.5 mag)$^{-1}$', xlim=(18, 29.5), ylim=(2e2, 4e5))
ax.text(0.03, 0.93, '(d)', transform=ax.transAxes, fontweight='bold'); ax.legend(fontsize=6, frameon=False, loc='lower right')
fig.savefig(a.out, dpi=300); fig.savefig(a.out.replace('.png', '.pdf')); print('wrote', a.out)
