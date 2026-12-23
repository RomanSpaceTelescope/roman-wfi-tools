"""CALSPEC model spectra of the 1009 standards (AB mag) with the Roman photometry overlaid.

python -I scripts/absflux0104/plot_spectra.py DET_DICE CALSPEC_DIR OUT.png
Roman points: corrected mag = syn_model + dmag_model_dumo_dice (ice_norm stripped + v5.1-rcs to 10-29), median over
detections per filter; error bar = scatter over SCAs (robust). Open squares: synthetic mag (CALSPEC × per-SCA throughput).
Lower panel per star: Roman − CALSPEC in mmag, per SCA (small) and median (large).
"""
import sys, glob, os, re
import numpy as np, pandas as pd
from astropy.io import fits
import matplotlib; matplotlib.use('Agg'); import matplotlib.pyplot as plt
plt.rcParams.update({'font.family': 'serif', 'mathtext.fontset': 'dejavuserif'})
PIV = dict(F062=0.640, F087=0.869, F106=1.060, F129=1.293, F146=1.464, F158=1.577, F184=1.842, F213=2.125)  # µm
COL = dict(zip(PIV, plt.cm.turbo(np.linspace(0.05, 0.95, 8))))
det, cdir, out = sys.argv[1:4]
d = pd.read_csv(det); d['mag_c'] = d.syn_model + d.dmag_model_dumo_dice; d['dm'] = d.dmag_model_dumo_dice
norm = lambda s: re.sub(r'[^a-z0-9]', '', s.lower())
spec = {norm(os.path.basename(f).split('_mod_')[0]): f for f in glob.glob(f'{cdir}/*_mod_*.fits')}
stars = sorted(d.standard.unique())
fig = plt.figure(figsize=(4.2 * 4, 8.6)); gs = fig.add_gridspec(5, 4, height_ratios=[3, 1.3, 0.55, 3, 1.3], hspace=0.06, wspace=0.28)
for k, st in enumerate(stars):
    r, c = 3 * (k // 4), k % 4
    a, b = fig.add_subplot(gs[r, c]), fig.add_subplot(gs[r + 1, c])
    w = fits.getdata(spec[norm(st)], 1); lam = w['WAVELENGTH'] / 1e4; fl = w['FLUX']
    ok = (lam > 0.5) & (lam < 2.4); lam, fl = lam[ok], fl[ok]
    grid = np.arange(0.5, 2.4, 0.002); flb = np.array([fl[(lam >= x) & (lam < x + 0.002)].mean() if ((lam >= x) & (lam < x + 0.002)).any() else np.nan for x in grid])
    fnu = flb * ((grid + 0.001) * 1e4) ** 2 / 2.998e18          # F_lam [erg/s/cm2/Å] -> F_nu
    a.plot(grid + 0.001, -2.5 * np.log10(fnu) - 48.6, color='0.3', lw=0.8, label='CALSPEC model')
    g = d[d.standard == st]
    for f, gf in g.groupby('filter'):
        sca = gf.groupby('sca')[['mag_c', 'syn_model', 'dm']].median()
        q = np.percentile(sca.dm, [25, 75]) if len(sca) > 1 else [0, 0]
        a.errorbar(PIV[f], sca.mag_c.median(), yerr=0.7413 * (q[1] - q[0]), fmt='o', color=COL[f], ms=6, mec='k', mew=0.5, zorder=3)
        a.plot(PIV[f], sca.syn_model.median(), 's', mfc='none', mec='k', ms=9, zorder=2)
        b.plot(np.full(len(sca), PIV[f]) + np.random.default_rng(0).uniform(-0.02, 0.02, len(sca)), 1e3 * sca.dm, '.', color=COL[f], ms=3, alpha=0.6)
        b.plot(PIV[f], 1e3 * sca.dm.median(), 'o', color=COL[f], mec='k', mew=0.5, ms=6)
    m0 = g.groupby('filter').mag_c.median(); a.set_ylim(m0.max() + 0.6, m0.min() - 0.6); a.set_title(f'{st}  ({len(g)} det.)', fontsize=10); a.set_xticklabels([]); a.set_xlim(0.5, 2.35); b.set_xlim(0.5, 2.35)
    b.axhline(0, color='k', lw=0.7); b.set_ylim(-60, 60)
    if c == 0: a.set_ylabel('AB mag'); b.set_ylabel('Roman − CALSPEC\n[mmag]', fontsize=8)
    if r == 3 or k + 4 >= len(stars): b.set_xlabel('wavelength [µm]')
    if k == 0:
        a.plot([], [], 'o', color='0.6', mec='k', label='Roman (median over SCAs)'); a.plot([], [], 's', mfc='none', mec='k', label='synthetic'); a.legend(fontsize=7, loc='lower left')
for k in range(len(stars), 8):
    r, c = 3 * (k // 4), k % 4; fig.add_subplot(gs[r, c]).axis('off'); fig.add_subplot(gs[r + 1, c]).axis('off')
fig.suptitle('PID 1009 CALSPEC standards vs Roman (romancal 1.2.0 / roman_0104, CRDS ice_norm stripped, v5.1-rcs delta-ice to 10-29)', fontsize=11, y=0.995)
fig.savefig(out, dpi=130, bbox_inches='tight'); print(out, stars)
