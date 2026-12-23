"""Compare the full-field forced catalogue with the deep-box one (forced_deep1deg2_20261212, other grid, same L2):
match on the sky (< 0.1"), Δ r=0.55" aperture mag per band vs magnitude, and the old vs new total point-source mags.
Usage: python scripts/phot1084full/check_vs_deep.py NEW.parquet OLD.parquet FIG.png"""
import sys, json, numpy as np, pandas as pd
from scipy.spatial import cKDTree
import matplotlib; matplotlib.use('Agg'); import matplotlib.pyplot as plt
plt.rcParams.update({'font.family': 'serif', 'font.size': 10})
NEW, OLD, FIG = sys.argv[1:4]
B = ['f087', 'f106', 'f129', 'f158', 'f184']
n = pd.read_parquet(NEW, columns=['ra', 'dec', 'star', 'flag'] + [f'mag_{b}_r5' for b in B] + [f'mag_{b}_psf' for b in B] + [f'mag_{b}_ap3' for b in B])
o = pd.read_parquet(OLD, columns=['ra', 'dec', 'bs_flag'] + [f'mag_{b}_r5' for b in B] + [f'mag_{b}_tot' for b in B])
d0 = np.deg2rad(n.dec.median())
xy = lambda t: np.c_[t.ra * np.cos(d0), t.dec] * 3600
dist, j = cKDTree(xy(o)).query(xy(n), distance_upper_bound=0.1)
m = np.isfinite(dist); N = n[m].reset_index(drop=True); O = o.iloc[j[m]].reset_index(drop=True)
print('matched', m.sum(), 'of', len(n), 'new /', len(o), 'old', flush=True)
fig, ax = plt.subplots(1, 2, figsize=(13, 5)); res = {}
bins = np.arange(18, 28.01, 0.5)
for b, cl in zip(B, ['#6a3d9a', '#1f78b4', '#33a02c', '#ff7f00', '#e31a1c']):
    d = N[f'mag_{b}_r5'] - O[f'mag_{b}_r5']; mm = N[f'mag_{b}_r5']
    med = [np.nanmedian(d[(mm > lo) & (mm < lo + 0.5)]) for lo in bins[:-1]]
    ax[0].plot(bins[:-1] + 0.25, med, '-o', ms=3, c=cl, label=b.upper())
    s = N.star & (N.flag == 0)
    dp = (N[f'mag_{b}_psf'] - O[f'mag_{b}_tot'])[s]; da = (N[f'mag_{b}_ap3'] - O[f'mag_{b}_tot'])[s]; ms = N[f'mag_{b}_psf'][s]
    medp = [np.nanmedian(dp[(ms > lo) & (ms < lo + 0.5)]) for lo in bins[:-1]]
    ax[1].plot(bins[:-1] + 0.25, medp, '-o', ms=3, c=cl, label=b.upper())
    g = (mm > 20) & (mm < 24)
    res[b] = dict(r5_median_20_24=float(np.nanmedian(d[g])), r5_nmad_20_24=float(1.4826 * np.nanmedian(np.abs(d[g] - np.nanmedian(d[g])))),
                  star_psf_new_minus_old_tot=float(np.nanmedian(dp[(ms > 20) & (ms < 23.5)])),
                  star_ap3_new_minus_old_tot=float(np.nanmedian(da[(ms > 20) & (ms < 23.5)])))
ax[0].axhline(0, c='k', lw=0.6); ax[0].set(ylim=(-0.15, 0.15), xlabel='r = 0.55″ mag (new)', ylabel='new − old (mag)',
                                           title='(a) same aperture, two mosaics/grids: all matched sources'); ax[0].legend(ncol=5, fontsize=8)
ax[1].axhline(0, c='k', lw=0.6); ax[1].set(ylim=(-0.3, 0.3), xlabel='PSF mag (new)', ylabel='new PSF total − old r3×STPSF total',
                                           title='(b) stars: new total (stellar ePSF) vs deep-box total'); ax[1].legend(ncol=5, fontsize=8)
fig.tight_layout(); fig.savefig(FIG, dpi=140)
print(json.dumps(res, indent=1))
