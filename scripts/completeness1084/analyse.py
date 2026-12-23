"""Match injected fakes to roman-phot detections and measure F158 completeness vs magnitude and depth.
Usage: python analyse.py OUT CATALOG.parquet EXPTIME_DIR DEPTH_TABLE_V2.csv FIGDIR
Writes OUT/recovered.csv (one row per fake), OUT/completeness_table.csv (m50/m90 per depth bin and kind), figures."""
import sys, glob, os, numpy as np, pandas as pd, matplotlib
matplotlib.use('Agg'); import matplotlib.pyplot as plt
from astropy.io import fits
from scipy.spatial import cKDTree
from scipy.optimize import curve_fit
plt.rcParams.update({'font.family': 'serif', 'mathtext.fontset': 'dejavuserif'})
OUT, CAT, EXD, DT, FIG = sys.argv[1:6]; os.makedirs(FIG, exist_ok=True)
T = fits.getdata(f'{EXD}/exptime_filter_F158_n213_bin8.fits')
th = lambda x, y: T[np.clip((np.asarray(y) // 8).astype(int), 0, T.shape[0] - 1),
                    np.clip((np.asarray(x) // 8).astype(int), 0, T.shape[1] - 1)] / 3600.
BINS = [(0, 0.25), (0.25, 0.5), (0.5, 2), (2, 8), (8, 40)]
COLS = ['#4c72b0', '#55a868', '#c44e52', '#8172b2', '#dd8452']
blab = lambda b: f'{b[0]:g}–{b[1]:g} h'
RM = 2.0                                                    # match radius, px (0.22")

rows = []
for run in sorted(glob.glob(f'{OUT}/run*/truth.csv')):
    tr = pd.read_csv(run); rd = os.path.dirname(run)
    dd = glob.glob(f'{rd}/out/*/mosaic_phot/filter_F158_n213')
    if not dd:
        print('no output for', rd); continue
    parts = []
    for k in ('point_sources', 'extended_sources', 'bright_stars'):
        f = f'{dd[0]}/filter_F158_n213_{k}.csv'
        if os.path.exists(f):
            d = pd.read_csv(f, usecols=lambda c: c in ('x_mosaic', 'y_mosaic', 'mag_ab', 'mag_psf', 'class'))
            d['cls'] = k.split('_')[0]; parts.append(d)
    d = pd.concat(parts, ignore_index=True)
    dist, j = cKDTree(d[['x_mosaic', 'y_mosaic']].values).query(tr[['x_mosaic', 'y_mosaic']].values)
    ok = dist < RM
    tr['found'] = ok; tr['dist'] = dist
    tr['mag_out'] = np.where(ok, d.mag_ab.values[np.minimum(j, len(d) - 1)], np.nan)
    tr['cls_out'] = np.where(ok, d.cls.values[np.minimum(j, len(d) - 1)], '')
    tr['run'] = os.path.basename(rd); rows.append(tr)
    print(rd, len(tr), 'fakes,', ok.sum(), 'found', flush=True)
f = pd.concat(rows, ignore_index=True)
f['t_h'] = th(f.x_mosaic, f.y_mosaic)
# forced-catalogue magnitude (same code as the paper catalogue: scripts/phot1084full), where run_forced_inj.sh was run
f['mag_cat'] = np.nan
for run in f.run.unique():
    pq = f'{OUT}/{run}/forced/full1084_forced_5band.parquet'
    if not os.path.exists(pq):
        continue
    q = pd.read_parquet(pq, columns=['x_mosaic', 'y_mosaic', 'mag_f158_best'])
    s_ = f.run == run; dq, jq = cKDTree(q[['x_mosaic', 'y_mosaic']].values).query(f.loc[s_, ['x_mosaic', 'y_mosaic']].values)
    f.loc[s_, 'mag_cat'] = np.where((dq < RM) & f.loc[s_, 'found'].values, q.mag_f158_best.values[jq], np.nan)
# local background under each fake: 9x9-binned-px median of the ORIGINAL tile, minus the tile sky, in units of the tile's pixel rms
MOS = sys.argv[6] if len(sys.argv) > 6 else None
if MOS:
    f['bkg_sig'] = np.nan
    for t, g in f.groupby('tile'):
        B = fits.getdata(f'{MOS}/filter_F158_n213/tiles/filter_F158_n213_{t}.fits').astype(float)
        sky = np.nanmedian(B[::16, ::16]); rms = 1.4826 * np.nanmedian(np.abs(B[::16, ::16] - sky))
        from scipy import ndimage as _nd
        Bm = _nd.median_filter(np.nan_to_num(B[::4, ::4], nan=sky), size=9)
        f.loc[g.index, 'bkg_sig'] = (Bm[(g.y // 4).astype(int), (g.x // 4).astype(int)] - sky) / rms
f.to_csv(f'{OUT}/recovered.csv', index=False)

law = pd.read_csv(DT).set_index('filter').loc['F158']
m5 = lambda t, k: law[f'm5_1h_{k}'] + law[f'slope_{k}'] * np.log10(t)
logi = lambda m, c0, m50, w: c0 / (1 + np.exp((m - m50) / w))
mb = np.arange(21, 30.01, 0.25); mc = mb[:-1] + 0.125


def curve(s):
    n, _ = np.histogram(s.mag_in, mb); k, _ = np.histogram(s.mag_in[s.found], mb)
    with np.errstate(invalid='ignore', divide='ignore'):
        c = k / n
    e = np.sqrt(np.maximum(c * (1 - c), 1 / np.maximum(n, 1)) / np.maximum(n, 1))
    return c, e, n


def fit(c, e, n):
    g = n > 5
    try:
        p, _ = curve_fit(logi, mc[g], c[g], p0=[0.97, 26, 0.3], sigma=np.maximum(e[g], .02),
                         bounds=([0.5, 22, 0.05], [1.0, 31, 2]))
    except Exception:
        return [np.nan] * 3
    return p


tab = []; C = {}
fig, ax = plt.subplots(1, 2, figsize=(11, 4.3), sharey=True)
for a, kind in zip(ax, ('point', 'galaxy')):
    for b, col in zip(BINS, COLS):
        s = f[(f.kind == kind) & (f.t_h >= b[0]) & (f.t_h < b[1])]
        if len(s) < 100:
            continue
        c, e, n = curve(s); p = fit(c, e, n); C[(kind, b)] = (c, p)
        m50 = p[1]; m90 = p[1] + p[2] * np.log(p[0] / 0.9 - 1) if p[0] > 0.9 else np.nan        # C = 0.9 (absolute)
        m90r = p[1] + p[2] * np.log(1 / 0.9 - 1)                           # C = 0.9 × plateau
        tmed = s.t_h.median()
        tab.append(dict(kind=kind, t_lo=b[0], t_hi=b[1], t_med_h=tmed, n_fake=len(s), c_max=p[0], m50=m50, m90=m90, m90_rel=m90r, width=p[2],
                        m5_psf_law=m5(tmed, 'psf'), m5_ap_law=m5(tmed, 'ap')))
        a.errorbar(mc, c, e, fmt='o', ms=3, c=col, lw=.8, label=f'{blab(b)} (median {tmed:.2f} h): $m_{{50}}$={m50:.2f}')
        mm = np.linspace(21, 30, 300); a.plot(mm, logi(mm, *p), '-', c=col, lw=1)
    a.axhline(0.5, c='k', lw=.5, ls=':'); a.axhline(0.9, c='k', lw=.5, ls=':')
    a.set(xlabel='injected total F158 magnitude (AB)', title=f'({"ab"[kind == "galaxy"]}) {"points" if kind == "point" else "galaxies"}', xlim=(21, 30))
    a.legend(fontsize=7, loc='lower left', frameon=False); a.grid(alpha=.3, lw=.4)
ax[0].set_ylabel('fraction recovered (within 0.22″)')
fig.tight_layout(); fig.savefig(f'{FIG}/completeness_curves.png', dpi=150); fig.savefig(f'{FIG}/completeness_curves.pdf'); plt.close(fig)
tab = pd.DataFrame(tab); tab.to_csv(f'{OUT}/completeness_table.csv', index=False); tab.to_csv(f'{FIG}/completeness_table.csv', index=False)
print(tab.round(3).to_string())

# m50 / m90 vs depth, with the 5σ depth law
fig, a = plt.subplots(figsize=(6, 4.3)); tt = np.geomspace(0.07, 20, 50)
a.plot(tt, m5(tt, 'psf'), 'k-', lw=1, label='5σ PSF-fit depth law (v2)'); a.plot(tt, m5(tt, 'ap'), 'k--', lw=1, label='5σ 0.33″ aperture law')
for kind, mk in (('point', 'o'), ('galaxy', 's')):
    s = tab[tab.kind == kind]
    a.plot(s.t_med_h, s.m50, mk, c='C3', mfc='C3' if kind == 'point' else 'none', label=f'{"points" if kind == "point" else "galaxies"} $m_{{50}}$')
    a.plot(s.t_med_h, s.m90_rel, mk, c='C0', mfc='C0' if kind == 'point' else 'none', label=f'{"points" if kind == "point" else "galaxies"} $m_{{90}}$ (90 % of plateau)')
a.set(xscale='log', xlabel='F158 integration time (h)', ylabel='F158 (AB)', title='F158 detection completeness vs depth')
a.legend(fontsize=7, frameon=False); a.grid(alpha=.3, lw=.4, which='both')
fig.tight_layout(); fig.savefig(f'{FIG}/completeness_vs_depth.png', dpi=150); fig.savefig(f'{FIG}/completeness_vs_depth.pdf'); plt.close(fig)

# flux bias of recovered fakes
fig, ax = plt.subplots(1, 2, figsize=(11, 4), sharey=True)
for a, kind in zip(ax, ('point', 'galaxy')):
    for b, col in zip(BINS, COLS):
        s = f[(f.kind == kind) & f.found & (f.t_h >= b[0]) & (f.t_h < b[1])]
        if len(s) < 100:
            continue
        mo = s.mag_cat if s.mag_cat.notna().mean() > 0.5 else s.mag_out
        s = s.assign(dm=mo - s.mag_in)
        g = s.groupby(pd.cut(s.mag_in, mb), observed=True).apply(lambda q: pd.Series(dict(
            m=q.mag_in.mean(), med=np.nanmedian(q.dm), lo=np.nanpercentile(q.dm, 16),
            hi=np.nanpercentile(q.dm, 84), n=q.dm.notna().sum())), include_groups=False)
        g = g[g.n >= 10]
        a.plot(g.m, g.med, '-', c=col, label=blab(b)); a.fill_between(g.m, g.lo, g.hi, color=col, alpha=.12, lw=0)
    a.axhline(0, c='k', lw=.5); a.set(xlabel='injected F158 (AB)', title=f'({"ab"[kind == "galaxy"]}) {"points" if kind == "point" else "galaxies"}: catalogue mag_f158_best − injected', ylim=(-1, 1.5))
    a.legend(fontsize=7, frameon=False); a.grid(alpha=.3, lw=.4)
ax[0].set_ylabel('Δm (median, 16–84 %)')
fig.tight_layout(); fig.savefig(f'{FIG}/flux_bias.png', dpi=150); plt.close(fig)

if 'bkg_sig' in f:
    bb = [-1e9, 0.5, 1, 2, 5, 20, 1e9]; lab = ['< 0.5', '0.5–1', '1–2', '2–5', '5–20', '> 20']
    q = f[f.mag_in < 24].copy(); q['bb'] = pd.cut(q.bkg_sig, bb, labels=lab)
    fig, a = plt.subplots(1, 2, figsize=(11, 4))
    for kind, mk in (('point', 'o'), ('galaxy', 's')):
        g = q[q.kind == kind].groupby('bb', observed=True).found.agg(['mean', 'size'])
        a[0].errorbar(range(len(g)), g['mean'], np.sqrt(g['mean'] * (1 - g['mean']) / g['size']), fmt=mk + '-', label='points' if kind == 'point' else 'galaxies')
    a[0].set_xticks(range(len(lab)), lab); a[0].set(xlabel='local background above the sky (pixel σ)', ylabel='fraction recovered, F158 < 24',
        title='(a) bright fakes are lost on bright-star halos, spikes, big galaxies'); a[0].legend(frameon=False); a[0].grid(alpha=.3, lw=.4)
    fr = q.groupby(pd.cut(q.t_h, [b[0] for b in BINS] + [BINS[-1][1]]), observed=True).apply(
        lambda z: pd.Series(dict(t=z.t_h.median(), f_bright=(z.bkg_sig > 1).mean(), c_all=z.found.mean(), c_clean=z.found[z.bkg_sig <= 0.5].mean())), include_groups=False)
    a[1].plot(fr.t, fr.c_all, 'ko-', label='all positions'); a[1].plot(fr.t, fr.c_clean, 'C2s-', label='clean sky (< 0.5σ)')
    a[1].plot(fr.t, 1 - fr.f_bright, 'C3^--', label='1 − fraction of area > 1σ above sky')
    a[1].set(xscale='log', xlabel='F158 integration time (h)', ylabel='fraction', ylim=(0.6, 1.02), title='(b) plateau (F158 < 24) vs depth')
    a[1].legend(frameon=False, fontsize=8); a[1].grid(alpha=.3, lw=.4, which='both')
    fig.tight_layout(); fig.savefig(f'{FIG}/plateau_background.png', dpi=150); plt.close(fig)
    fr.to_csv(f'{FIG}/plateau_vs_depth.csv'); print(fr.round(3).to_string())
f.to_csv(f'{OUT}/recovered.csv', index=False)

# money plot: F158 counts per depth zone, raw and completeness-corrected (galaxy curve; faint counts are galaxies)
c = pd.read_parquet(CAT, columns=['x_mosaic', 'y_mosaic', 'mag_f158_best', 'flag'])
c = c[np.isfinite(c.mag_f158_best) & (c.flag & 5 == 0)]
c['t_h'] = th(c.x_mosaic, c.y_mosaic)
pixa = (8 * 0.11 / 3600) ** 2; Th = T / 3600.
fig, ax = plt.subplots(1, 2, figsize=(11, 4.5), sharey=True)
for b, col in zip(BINS, COLS):
    area = np.sum((Th >= b[0]) & (Th < b[1]) & (T > 0)) * pixa
    s = c[(c.t_h >= b[0]) & (c.t_h < b[1])]
    n, _ = np.histogram(s.mag_f158_best, mb); y = n / area * 2          # per deg² per 0.5 mag
    ax[0].step(mb[:-1], y, where='post', c=col, label=f'{blab(b)}, {area:.2f} deg²')
    if ('galaxy', b) in C:
        p = C[('galaxy', b)][1]; cm = logi(mc, *p); g = cm > 0.5
        ax[1].plot(mc[g], y[g] / cm[g], 'o-', ms=2.5, lw=1, c=col, label=blab(b))
        ax[1].plot(mc[~g & (mc < 30)], (y / np.maximum(cm, 1e-3))[~g & (mc < 30)], ':', c=col, lw=.6)
for a, t in zip(ax, ('(a) raw, split by F158 depth', '(b) ÷ galaxy completeness (solid: C > 0.5)')):
    a.set(yscale='log', xlabel='F158 total magnitude (AB; mag_f158_best)', title=t, xlim=(18, 30), ylim=(1e2, 3e5))
    a.legend(fontsize=7, frameon=False, loc='upper left'); a.grid(alpha=.3, lw=.4)
ax[0].set_ylabel('N per deg² per 0.5 mag')
fig.tight_layout(); fig.savefig(f'{FIG}/counts_depth_split.png', dpi=150); fig.savefig(f'{FIG}/counts_depth_split.pdf'); plt.close(fig)
print('figures in', FIG)
