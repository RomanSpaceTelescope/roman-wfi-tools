"""Figures for the 1084 full-field forced catalogue (serif).
  full_calib.png  : (a) stars: mag_psf − mag_ap3 vs F158, shallow vs deep tiles (the old psf_flux_scale problem)
                    (b) random-aperture / formal error ratio per tile vs median NEXP, per band
                    (c) stellar concentration c_star per tile vs NEXP, with STPSF lines
                    (d) per-tile 5σ PSF limit vs exposure time, against the v2 depth law
  full_money.png  : (a) source density on the sky (F158-detected) (b) counts per band per deg²
                    (c) star CMD F106 − F158 vs F158 (d) colour–colour stars vs galaxies
Usage: python scripts/phot1084full/plots_full.py CATALOG.parquet TILES_CSV LAW_CSV EXPTIME_DIR FIG_DIR"""
import sys, numpy as np, pandas as pd
from astropy.io import fits
import matplotlib; matplotlib.use('Agg'); import matplotlib.pyplot as plt
plt.rcParams.update({'font.family': 'serif', 'font.size': 10})
CAT, TIL, LAW, EXD, FIG = sys.argv[1:6]
B = ['f087', 'f106', 'f129', 'f158', 'f184']; COL = dict(zip(B, ['#6a3d9a', '#1f78b4', '#33a02c', '#ff7f00', '#e31a1c']))
LAB = dict(zip(B, ['F087_n12', 'F106_n24', 'F129_n48', 'F158_n213', 'F184_n108']))
c = pd.read_parquet(CAT); tt = pd.read_csv(TIL); law = pd.read_csv(LAW).set_index('filter')

# ---------------------------------------------------------------- calibration
fig, ax = plt.subplots(2, 2, figsize=(12, 9.5))
s = c.star & (c.flag == 0) & (c.snr_f158_psf > 20)
deep = c.texp_f158 > 10 * 3600
for sel, lab, cl in ((s & ~deep, 'F158 t < 10 h', 'C0'), (s & deep, 'F158 t > 10 h', 'C3')):
    d = (c.mag_f158_psf - c.mag_f158_ap3)[sel]; m = c.mag_f158_psf[sel]
    ax[0, 0].scatter(m, d, s=1, alpha=0.15, c=cl, rasterized=True)
    bins = np.arange(17, 25.6, 0.5); mid = bins[:-1] + 0.25
    med = [np.median(d[(m > lo) & (m < lo + 0.5)]) if ((m > lo) & (m < lo + 0.5)).sum() > 20 else np.nan for lo in bins[:-1]]
    ax[0, 0].plot(mid, med, '-o', c=cl, ms=3, label=f'{lab} (N={sel.sum()}), median')
ax[0, 0].axhline(0, c='k', lw=0.6); ax[0, 0].set(ylim=(-0.4, 0.4), xlabel='F158 PSF mag (total)', ylabel='PSF − r=0.33″ total (mag)',
                                                   title='(a) stars: PSF vs aperture, deep and shallow'); ax[0, 0].legend(fontsize=8)
for b in B:
    q = tt[(tt.band == b) & (tt.n_rand >= 60)]
    if len(q):
        ax[0, 1].scatter(q.nexp_rand_med, q.ratio_psf, s=10, c=COL[b], label=f'{b.upper()} PSF')
        ax[0, 1].scatter(q.nexp_rand_med, q.ratio_r3, s=10, c=COL[b], marker='x', alpha=0.6)
ax[0, 1].set(xscale='log', xlabel='median NEXP at the random positions', ylabel='random-position NMAD / formal error',
             title='(b) correlated-noise factor per tile (● PSF, × r=0.33″)'); ax[0, 1].legend(fontsize=8, ncol=2)
for b in B:
    q = tt[(tt.band == b) & (tt.n_star >= 8)]
    if len(q):
        ax[1, 0].scatter(q.nexp_rand_med, q.c_star, s=10, c=COL[b], label=b.upper())
        ax[1, 0].axhline(q.c_stpsf.iloc[0], c=COL[b], lw=0.8, ls='--')
ax[1, 0].set(xscale='log', xlabel='median NEXP', ylabel='stars: f(0.33″) / f(1.1″)', title='(c) stellar concentration per tile (dashed: STPSF)')
ax[1, 0].legend(fontsize=8, ncol=3)
for b in B:
    q = c[(c[f'nexp_{b}'] > 0)].groupby('tile').agg(t=(f'texp_{b}', 'median'), m=(f'lim5_{b}_psf', 'median')).dropna()
    q = q[q.t > 0]
    ax[1, 1].scatter(q.t / 3600, q.m, s=10, c=COL[b], label=b.upper())
    L = law.loc[b.upper()]; th = np.logspace(-1.5, 1.3, 50)
    ax[1, 1].plot(th, L.m5_1h_psf + L.slope_psf * np.log10(th), c=COL[b], lw=1)
ax[1, 1].set(xscale='log', xlabel='exposure time at the tile (h, median over sources)', ylabel='5σ PSF limit (AB, random positions)',
             title='(d) per-tile depth vs the v2 depth law (lines)'); ax[1, 1].legend(fontsize=8, ncol=3)
fig.tight_layout(); fig.savefig(f'{FIG}/full_calib.png', dpi=140); plt.close(fig)

# ---------------------------------------------------------------- money plot
fig, ax = plt.subplots(2, 2, figsize=(12, 10.5))
h = ax[0, 0].hexbin(c.ra, c.dec, gridsize=250, bins='log', cmap='magma', mincnt=1)
ax[0, 0].invert_xaxis(); ax[0, 0].set(xlabel='RA (deg)', ylabel='Dec (deg)', title=f'(a) {len(c):,} F158-detected sources')
plt.colorbar(h, ax=ax[0, 0], label='sources per cell')
mb = np.arange(16, 30.01, 0.25)
for b in B:
    tm = fits.getdata(f'{EXD}/exptime_filter_{LAB[b]}_bin8.fits'); t1 = fits.getdata(f'{EXD}/exptime_filter_F158_n213_bin8.fits')
    area = np.sum((tm > 0) & (t1 > 0)) * (8 * 0.11 / 3600) ** 2
    m = c[f'mag_{b}_best'][(c[f'nexp_{b}'] > 0) & (c[f'snr_{b}_psf'] > 5) & (c.flag & 5 == 0)]
    n, _ = np.histogram(m, mb)
    ax[0, 1].step(mb[:-1], n / area / 0.25 * 0.5, where='post', c=COL[b], label=f'{b.upper()} ({area:.2f} deg²)')
ax[0, 1].set(yscale='log', xlabel='total magnitude (AB; PSF for stars, Kron / 1.1″ total otherwise), SNR > 5',
             ylabel='N per deg² per 0.5 mag', title='(b) F158-selected counts, forced in each band (not completeness-corrected)')
ax[0, 1].legend(fontsize=8)
s = c.star & (c.flag == 0) & (c.snr_f106_psf > 10) & (c.snr_f158_psf > 10)
ax[1, 0].hexbin(c.mag_f106_psf[s] - c.mag_f158_psf[s], c.mag_f158_psf[s], gridsize=110, bins='log', cmap='Greys', extent=(-0.6, 1.4, 16, 26), mincnt=1)
ax[1, 0].invert_yaxis(); ax[1, 0].set(xlabel='F106 − F158 (PSF)', ylabel='F158 (PSF, total)', title=f'(c) stars by concentration (N={s.sum():,})')
ax[1, 0].axhline(24, c='C3', ls=':', lw=1); ax[1, 0].text(1.35, 24.3, 'star flag unreliable below', ha='right', color='C3', fontsize=8)
col = lambda b1, b2: c[f'mag_{b1}_r5'] - c[f'mag_{b2}_r5']
base = (c.flag == 0) & (c.snr_f087_r5 > 10) & (c.snr_f184_r5 > 10) & (c.snr_f106_r5 > 10) & (c.snr_f129_r5 > 10)
for sel, cl, lab in ((base & ~c.star, 'C0', 'galaxies'), (base & c.star, 'C3', 'stars')):
    ax[1, 1].scatter(col('f129', 'f184')[sel], col('f087', 'f106')[sel], s=0.5, alpha=0.2, c=cl, label=f'{lab} (N={sel.sum():,})', rasterized=True)
ax[1, 1].set(xlabel='F129 − F184 (r = 0.55″)', ylabel='F087 − F106 (r = 0.55″)', xlim=(-0.8, 1.3), ylim=(-0.8, 1.5),
             title='(d) colour–colour, SNR > 10 in all of F087–F184'); ax[1, 1].legend(markerscale=10, fontsize=8)
fig.tight_layout(); fig.savefig(f'{FIG}/full_money.png', dpi=140); plt.close(fig)
print('wrote', FIG)
