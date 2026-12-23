"""PID 1084: where does the ~15-20 mmag per-star epoch floor come from?  Plus the deep-catalogue ice shift per band.

Residual of a star in an epoch: r = mag_ice - median over that star's epochs (deep class_v2 star, flag 0, >= 4 epochs,
mean 20.5-23 mag, flag_band 0). Tests:
  A  method: NMAD of r for psf, ap3 (r=0.33" total), r5 (0.55"), auto  -> PSF-shape change shrinks with aperture size
  B  plan:   NMAD of r per (band, plan)                                 -> one bad plan, or all of them
  C  nexp:   NMAD of r vs exposures in the epoch                         -> per-exposure/SCA terms average as 1/sqrt(nexp)
  D  space:  correlation of r between star pairs of the same epoch vs separation -> a coherent map (flats, SCA zp)
             gives corr > 0 at small separation; sqrt(cov) = its amplitude
  E  deep ice shift: median and percentiles of dmag_ice_<b> over all sources and over stars
Outputs: OUT_*.csv and OUT_floor_diag.png, OUT_resid_maps_f158.png
python -I floor_diag.py LC_ICE DEEP_ICE OUT_PREFIX
"""
import sys, numpy as np, pandas as pd
from scipy.spatial import cKDTree
import matplotlib; matplotlib.use('Agg'); import matplotlib.pyplot as plt
plt.rcParams.update({'font.family': 'serif', 'font.size': 9})
LC, DEEP, OUT = sys.argv[1:4]
B5 = ['f087', 'f106', 'f129', 'f158', 'f184']; B3 = ['f129', 'f158', 'f184']
col = dict(f087='#6a3d9a', f106='#1f78b4', f129='#33a02c', f158='#e6ab02', f184='#e31a1c')
nmad = lambda v: 1.4826 * np.nanmedian(np.abs(v - np.nanmedian(v)))

# ---- E: ice shift of the deep catalogue
deep = pd.read_parquet(DEEP, columns=['id', 'ra', 'dec', 'class_v2', 'flag'] + [f'dmag_ice_{b}' for b in B5])
E = []
for b in B5:
    for tag, d in (('all', deep), ('stars', deep[(deep.class_v2 == 'star') & (deep.flag == 0)])):
        v = d[f'dmag_ice_{b}'].dropna().values
        E.append(dict(band=b, sample=tag, n=len(v), median_mmag=1000 * np.median(v), mean_mmag=1000 * v.mean(),
                      p5_mmag=1000 * np.percentile(v, 5), p95_mmag=1000 * np.percentile(v, 95)))
E = pd.DataFrame(E); E.to_csv(OUT + '_deep_shift.csv', index=False); print(E.round(1).to_string(), flush=True)

# ---- residuals
st = deep[(deep.class_v2 == 'star') & (deep.flag == 0)][['id', 'ra', 'dec']]
lc = pd.read_parquet(LC, columns=['id', 'plan', 'band', 'nexp', 'flag_band', 'mag_psf_ice', 'mag_ap3_ice', 'mag_r5_ice',
                                  'mag_auto_ice', 'mag_psf_err_stat'])
s = lc[lc.band.isin(B3) & (lc.flag_band == 0) & lc.mag_psf_ice.notna()].merge(st, on='id')
g = s.groupby(['id', 'band'])
s['n'] = g.mag_psf_ice.transform('size'); s['mmean'] = g.mag_psf_ice.transform('mean')
s = s[(s.n >= 4) & (s.mmean > 20.5) & (s.mmean < 23)].copy()
for k in ('psf', 'ap3', 'r5', 'auto'):
    s[f'r_{k}'] = s[f'mag_{k}_ice'] - s.groupby(['id', 'band'])[f'mag_{k}_ice'].transform('median')
print('residual rows', len(s), 'stars', s.id.nunique(), flush=True)

A = pd.DataFrame([dict(band=b, method=k, nmad_mmag=1000 * nmad(s[s.band == b][f'r_{k}']),
                       stat_mmag=1000 * s[s.band == b].mag_psf_err_stat.median()) for b in B3 for k in ('psf', 'ap3', 'r5', 'auto')])
A.to_csv(OUT + '_method.csv', index=False); print(A.round(1).to_string())
Bp = s.groupby(['band', 'plan']).agg(n=('r_psf', 'size'), nmad=('r_psf', nmad), med=('r_psf', 'median'), nexp=('nexp', 'median')).reset_index()
Bp[['nmad', 'med']] *= 1000; Bp.to_csv(OUT + '_plan.csv', index=False); print(Bp.round(1).to_string())
s['nexp_bin'] = pd.cut(s.nexp, [0, 1, 2, 3, 4, 6, 8, 12, 20, 1000])
C = s.groupby(['band', 'nexp_bin'], observed=True).agg(n=('r_psf', 'size'), nmad=('r_psf', nmad), nexp=('nexp', 'median')).reset_index()
C['nmad'] *= 1000; C = C[C.n >= 50]; C.to_csv(OUT + '_nexp.csv', index=False); print(C.round(1).to_string())

# ---- D: pair correlation within an epoch
edges = np.array([0, 5, 15, 30, 60, 120, 300, 600, 1800]); D = []
for b in B3:
    acc = {i: [0.0, 0.0, 0] for i in range(len(edges) - 1)}         # sum r_i r_j, sum r^2 (both), n
    for p, x in s[s.band == b].groupby('plan'):
        r = np.clip(x.r_psf.values, -0.15, 0.15); r = r - np.median(r)
        dec0 = np.deg2rad(x.dec.median())
        xy = np.c_[x.ra.values * np.cos(dec0), x.dec.values] * 3600
        t = cKDTree(xy); pr = t.query_pairs(edges[-1], output_type='ndarray')
        if not len(pr): continue
        sep = np.hypot(*(xy[pr[:, 0]] - xy[pr[:, 1]]).T); k = np.digitize(sep, edges) - 1
        for i in range(len(edges) - 1):
            m = k == i; a, c = r[pr[m, 0]], r[pr[m, 1]]
            acc[i][0] += (a * c).sum(); acc[i][1] += 0.5 * (a * a + c * c).sum(); acc[i][2] += m.sum()
    for i, (sc, ss, n) in acc.items():
        if n > 100:
            D.append(dict(band=b, sep_lo=edges[i], sep_hi=edges[i + 1], npairs=n, corr=sc / ss,
                          coh_mmag=1000 * np.sqrt(max(sc / n, 0))))
D = pd.DataFrame(D); D.to_csv(OUT + '_paircorr.csv', index=False); print(D.round(3).to_string(), flush=True)

# ---- figure
fig, ax = plt.subplots(1, 4, figsize=(14, 3.4))
for i, b in enumerate(B3):
    a = A[A.band == b]; ax[0].bar(np.arange(4) + 0.27 * (i - 1), a.nmad_mmag, 0.27, color=col[b], label=b.upper())
    ax[0].hlines(a.stat_mmag.iloc[0], -0.4, 3.4, color=col[b], ls=':')
    p = Bp[Bp.band == b]; ax[1].plot(p.plan, p.nmad, 'o-', color=col[b])
    c = C[C.band == b]; ax[2].plot(c.nexp, c.nmad, 'o-', color=col[b])
    d = D[D.band == b]; ax[3].plot(np.sqrt(d.sep_lo.clip(lower=1) * d.sep_hi), d['corr'], 'o-', color=col[b])
ax[0].set(xticks=range(4), xticklabels=['PSF', 'ap 0.33"', 'ap 0.55"', 'Kron'], ylabel='NMAD of epoch residual [mmag]',
          title='A: by method (dotted: stat. error)'); ax[0].legend(fontsize=7)
ax[1].set(xlabel='plan', ylabel='NMAD [mmag]', title='B: by plan')
nx = np.array([1, 30]); ax[2].plot(nx, 20 / np.sqrt(nx), 'k:', lw=0.8, label=r'$\propto 1/\sqrt{N}$'); ax[2].legend(fontsize=7)
ax[2].set(xscale='log', xlabel='exposures in the epoch at the star', ylabel='NMAD [mmag]', title='C: by depth of the epoch')
ax[3].axhline(0, color='k', lw=0.6)
ax[3].set(xscale='log', xlabel='pair separation [arcsec]', ylabel='correlation of residuals', title='D: same epoch, star pairs')
fig.tight_layout(); fig.savefig(OUT + '_floor_diag.png', dpi=150)

x = s[s.band == 'f158']; plans = sorted(x.plan.unique())
nc = 5; nr = int(np.ceil(len(plans) / nc))
fig, axs = plt.subplots(nr, nc, figsize=(3 * nc, 2.9 * nr), squeeze=False)
for a, p in zip(axs.flat, plans):
    y = x[x.plan == p]; im = a.scatter(y.ra, y.dec, c=1000 * (y.r_psf - y.r_psf.median()), s=3, cmap='RdBu_r', vmin=-40, vmax=40, rasterized=True)
    a.set_title(f'F158 plan {p:02d}', fontsize=8); a.invert_xaxis(); a.tick_params(labelsize=6)
for a in axs.flat[len(plans):]: a.axis('off')
fig.colorbar(im, ax=axs, label='residual [mmag]', shrink=0.6); fig.savefig(OUT + '_resid_maps_f158.png', dpi=130)
print('done')
