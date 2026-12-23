"""PID 1084: does a per-epoch ePSF cut the epoch-to-epoch scatter of the PSF-fit magnitudes?

Compares, for the SAME stars, epochs and ice factors (dmag_ice from lc1084_epochs_ice.parquet):
  psf_old : forced PSF fit with the one deep ePSF (lc1084_epochs_ice.parquet, mag_psf_ice)
  psf_new : forced PSF fit with that epoch's own ePSF (planNN/forced_epepsf/epoch_forced.parquet) + dmag_ice
  ap3     : the r = 0.33" aperture total (mag_ap3_ice), the reference that was already at 9-10 mmag
Sample  : deep class_v2 star, flag 0, band flag 0, mean mag 20.5-23, >= 4 epochs, tiles of the pilot (forced_epepsf exists).
Residual: r = mag - median over the star's epochs.  NMAD per band, per plan, per magnitude; the pilot tiles only.
Outputs : OUT_compare.csv (band, method, nmad), OUT_by_plan.csv, OUT_epsf_compare.png

python -I epoch_epsf_compare.py EPOCH_ROOT LC_ICE DEEP_V2 OUT_PREFIX
"""
import sys, glob, re, numpy as np, pandas as pd
import matplotlib; matplotlib.use('Agg'); import matplotlib.pyplot as plt
plt.rcParams.update({'font.family': 'serif', 'font.size': 9})
E, LC, V2, OUT = sys.argv[1:5]
B = ['f087', 'f106', 'f129', 'f158', 'f184']; B3 = ['f129', 'f158', 'f184']
col = dict(f129='#33a02c', f158='#e6ab02', f184='#e31a1c')
nmad = lambda v: 1.4826 * np.nanmedian(np.abs(v - np.nanmedian(v)))

parts = []
for f in sorted(glob.glob(f'{E}/plan*/forced_epepsf/epoch_forced.parquet')):
    plan = int(re.search(r'plan(\d+)', f)[1]); c = pd.read_parquet(f); c = c[c.id.notna()]
    for b in B:
        if f'mag_{b}_psf' in c:
            parts.append(pd.DataFrame(dict(id=c.id.astype(np.int64).values, plan=plan, band=b,
                                           mag_psf_new=c[f'mag_{b}_psf'].values, mag_ap3_new=c[f'mag_{b}_ap3'].values)))
new = pd.concat(parts, ignore_index=True)
print('new rows', len(new), 'plans', sorted(new.plan.unique()), flush=True)
deep = pd.read_parquet(V2, columns=['id', 'class_v2', 'flag'])
st = set(deep.id[(deep.class_v2 == 'star') & (deep.flag == 0)])
lc = pd.read_parquet(LC, columns=['id', 'plan', 'band', 'flag_band', 'dmag_ice', 'mag_psf_ice', 'mag_ap3_ice', 'mag_psf_err_stat'])
lc = lc[lc.id.isin(st) & (lc.flag_band == 0) & lc.dmag_ice.notna()]
s = lc.merge(new, on=['id', 'plan', 'band'], how='inner')
s['mag_psf_new_ice'] = s.mag_psf_new + s.dmag_ice; s['mag_ap3_new_ice'] = s.mag_ap3_new + s.dmag_ice
s = s[s.band.isin(B3) & np.isfinite(s.mag_psf_new_ice) & np.isfinite(s.mag_psf_ice) & np.isfinite(s.mag_ap3_ice)]
g = s.groupby(['id', 'band']); s['n'] = g.plan.transform('size'); s['mm'] = g.mag_psf_ice.transform('mean')
s = s[(s.n >= 4) & (s.mm > 20.5) & (s.mm < 23)].copy()
M = {'psf_old': 'mag_psf_ice', 'psf_new': 'mag_psf_new_ice', 'ap3_old': 'mag_ap3_ice', 'ap3_new': 'mag_ap3_new_ice'}
for k, c in M.items():
    s['r_' + k] = s[c] - s.groupby(['id', 'band'])[c].transform('median')
print('stars', s.id.nunique(), 'rows', len(s), flush=True)
R = pd.DataFrame([dict(band=b, method=k, n=int((s.band == b).sum()), nmad_mmag=1000 * nmad(s[s.band == b]['r_' + k]),
                       stat_mmag=1000 * s[s.band == b].mag_psf_err_stat.median()) for b in B3 for k in M])
R.to_csv(OUT + '_compare.csv', index=False); print(R.round(1).to_string())
P = s.groupby(['band', 'plan']).apply(lambda x: pd.Series({k: 1000 * nmad(x['r_' + k]) for k in M} | {'n': len(x)}), include_groups=False).reset_index()
P.to_csv(OUT + '_by_plan.csv', index=False); print(P.round(1).to_string())
# plan-median offset of the new fit relative to the old one (the new ePSF changes the flux scale of the epoch)
print('median(new - old) per band, plan [mmag]:')
print((1000 * (s.mag_psf_new_ice - s.mag_psf_ice)).groupby([s.band, s.plan]).median().unstack(0).round(1).to_string())

fig, ax = plt.subplots(1, 3, figsize=(11, 3.5), sharey=True)
for a, b in zip(ax, B3):
    p = P[P.band == b]
    for k, ls, c in (('psf_old', 'o--', 'k'), ('psf_new', 'o-', col[b]), ('ap3_old', 's:', '0.5')):
        a.plot(p.plan, p[k], ls, color=c, label={'psf_old': 'PSF fit, one deep ePSF', 'psf_new': 'PSF fit, epoch ePSF', 'ap3_old': 'aperture r=0.33"'}[k])
    a.set(xlabel='plan', title=b.upper()); a.set_ylim(0, None)
ax[0].set_ylabel('NMAD of epoch residuals [mmag]'); ax[0].legend(fontsize=7)
fig.tight_layout(); fig.savefig(OUT + '_epsf_compare.png', dpi=150)
