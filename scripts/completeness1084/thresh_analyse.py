"""Detection-threshold scan for the 1084 F158 catalogue: for each roman-phot setting (OUT/run1/thr/<tag>, OUT/neg/thr/<tag>)
  * completeness: fakes recovered within 2 px, per depth bin; m50 from a logistic fit;
  * false detections: detections > 150 px inside the negated tiles (every one is noise / artefact), per depth bin;
  * purity(m) = 1 − N_false(m) / N_real(m) in the same tiles (N_real = positive detections not matched to a fake).
Usage: python thresh_analyse.py OUT EXPTIME_DIR DEPTH_TABLE_V2.csv FIGDIR"""
import sys, glob, os, numpy as np, pandas as pd, matplotlib
matplotlib.use('Agg'); import matplotlib.pyplot as plt
from astropy.io import fits
from scipy.spatial import cKDTree
from scipy.optimize import curve_fit
plt.rcParams.update({'font.family': 'serif', 'mathtext.fontset': 'dejavuserif'})
OUT, EXD, DT, FIG = sys.argv[1:5]
T = fits.getdata(f'{EXD}/exptime_filter_F158_n213_bin8.fits') / 3600.
th = lambda x, y: T[np.clip((np.asarray(y) // 8).astype(int), 0, T.shape[0] - 1), np.clip((np.asarray(x) // 8).astype(int), 0, T.shape[1] - 1)]
BINS = [(0, 0.25), (0.25, 0.5), (0.5, 2), (2, 8), (8, 40)]; COLS = ['#4c72b0', '#55a868', '#c44e52', '#8172b2', '#dd8452']
law = pd.read_csv(DT).set_index('filter').loc['F158']; m5 = lambda t: law.m5_1h_psf + law.slope_psf * np.log10(t)
tr = pd.read_csv(f'{OUT}/run1/truth.csv'); tr['t_h'] = th(tr.x_mosaic, tr.y_mosaic)
tiles = sorted(tr.tile.unique()); E = 150; TS = 4096
def interior(d):
    tx = d.tile.str.slice(1, 3).astype(int) * TS; ty = d.tile.str.slice(4, 6).astype(int) * TS
    return d.tile.isin(tiles) & (d.x_mosaic > tx + E) & (d.x_mosaic < tx + TS - E) & (d.y_mosaic > ty + E) & (d.y_mosaic < ty + TS - E)
def load(d):
    dd = glob.glob(f'{d}/*/mosaic_phot/filter_F158_n213')
    if not dd: return None
    ps = [pd.read_csv(f'{dd[0]}/filter_F158_n213_{k}.csv', usecols=lambda c: c in ('x_mosaic', 'y_mosaic', 'mag_ab', 'tile'), low_memory=False)
          for k in ('point_sources', 'extended_sources', 'bright_stars') if os.path.exists(f'{dd[0]}/filter_F158_n213_{k}.csv')]
    return pd.concat(ps, ignore_index=True)
# interior area per depth bin (deg²) of the 26 tiles
tmask = np.zeros(T.shape, bool)
for t in tiles:
    x0, y0 = int(t[1:3]) * TS // 8, int(t[4:6]) * TS // 8; tmask[y0 + E // 8:y0 + (TS - E) // 8, x0 + E // 8:x0 + (TS - E) // 8] = True
pa = (8 * 0.11 / 3600) ** 2
area = {b: np.sum(tmask & (T >= b[0]) & (T < b[1])) * pa for b in BINS}
logi = lambda m, c0, m50, w: c0 / (1 + np.exp((m - m50) / w))
mb = np.arange(21, 30.01, 0.25); mc = mb[:-1] + .125
res = []; curves = {}
for tdir in sorted(glob.glob(f'{OUT}/run1/thr/*/')):
    tag = os.path.basename(tdir.rstrip('/')); P = load(tdir); N = load(f'{OUT}/neg/thr/{tag}')
    if P is None or N is None: print('missing', tag); continue
    dist, j = cKDTree(P[['x_mosaic', 'y_mosaic']].values).query(tr[['x_mosaic', 'y_mosaic']].values)
    found = dist < 2; fake_idx = set(j[found])
    real = P[interior(P) & ~P.index.isin(fake_idx)].copy(); real['t_h'] = th(real.x_mosaic, real.y_mosaic)
    neg = N[interior(N)].copy(); neg['t_h'] = th(neg.x_mosaic, neg.y_mosaic)
    for b in BINS:
        s = (tr.t_h >= b[0]) & (tr.t_h < b[1]); n, _ = np.histogram(tr.mag_in[s], mb); k, _ = np.histogram(tr.mag_in[s & found], mb)
        c = k / np.maximum(n, 1)
        try: p, _ = curve_fit(logi, mc[n > 5], c[n > 5], p0=[.95, 26, .3], bounds=([.5, 22, .05], [1, 31, 2]))
        except Exception: p = [np.nan] * 3
        nr = real[(real.t_h >= b[0]) & (real.t_h < b[1])]; nn = neg[(neg.t_h >= b[0]) & (neg.t_h < b[1])]
        hr, _ = np.histogram(nr.mag_ab, mb); hn, _ = np.histogram(nn.mag_ab, mb)
        curves[(tag, b)] = (c, p, hr, hn)
        tmed = tr.t_h[s].median()
        res.append(dict(tag=tag, t_lo=b[0], t_hi=b[1], t_med_h=tmed, area_deg2=area[b], m50=p[1], c_max=p[0], m5_psf_law=m5(tmed),
                        m50_minus_m5=p[1] - m5(tmed), n_real=len(nr), n_false=len(nn), false_frac=len(nn) / max(len(nr), 1),
                        false_per_deg2=len(nn) / max(area[b], 1e-9)))
r = pd.DataFrame(res); r.to_csv(f'{FIG}/threshold_scan.csv', index=False); print(r.round(3).to_string())
tags = sorted(r.tag.unique(), key=lambda t: (-float(t.split('_')[0][2:]), -float(t.split('snr')[1])))
fig, ax = plt.subplots(2, 2, figsize=(12, 9.5))
for b, col in zip(BINS, COLS):
    s = r[(r.t_lo == b[0])].set_index('tag').loc[[t for t in tags if t in r.tag.values]]
    ax[0, 0].plot(range(len(s)), s.m50_minus_m5, 'o-', c=col, label=f'{b[0]:g}–{b[1]:g} h')
    ax[0, 1].plot(range(len(s)), 100 * s.false_frac, 'o-', c=col, label=f'{b[0]:g}–{b[1]:g} h')
for a in ax[0]: a.set_xticks(range(len(tags)), [t.replace('_', '\n') for t in tags], fontsize=8); a.grid(alpha=.3, lw=.4); a.legend(fontsize=7, frameon=False)
ax[0, 0].set(ylabel='$m_{50}$ − 5σ PSF depth (mag)', title='(a) completeness limit vs detection setting'); ax[0, 0].axhline(0, c='k', lw=.6)
ax[0, 1].set(ylabel='false detections / real detections (%)', yscale='log', title='(b) negative-image false detections (all mags)')
# (c)/(d): deepest bin, curves per setting
bd = BINS[-1]; cm = plt.cm.viridis(np.linspace(0, .9, len(tags)))
for t, col in zip(tags, cm):
    if (t, bd) not in curves: continue
    c, p, hr, hn = curves[(t, bd)]
    ax[1, 0].plot(mc, c, '-', c=col, label=t)
    with np.errstate(invalid='ignore', divide='ignore'): pur = 1 - hn / hr
    ax[1, 1].plot(mc[hr > 20], pur[hr > 20], '-', c=col, label=t)
ax[1, 0].set(xlabel='injected F158 (AB)', ylabel='fraction recovered', title=f'(c) completeness, {bd[0]:g}–{bd[1]:g} h tiles', xlim=(24, 30))
ax[1, 1].set(xlabel='F158 mag_ab (roman-phot)', ylabel='purity = 1 − N_neg / N_real', title=f'(d) purity, {bd[0]:g}–{bd[1]:g} h tiles', xlim=(24, 30.5), ylim=(0, 1.02))
for a in ax[1]: a.grid(alpha=.3, lw=.4); a.legend(fontsize=7, frameon=False)
fig.tight_layout(); fig.savefig(f'{FIG}/threshold_scan.png', dpi=140); plt.close(fig)
