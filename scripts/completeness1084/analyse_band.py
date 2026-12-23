"""Per-band forced-photometry completeness of the 1084 F158-selected catalogue (after run_band_inj.sh).
C_X(m_X) = fraction of F158-detected fakes (F158 injected < 26.5, so detection is on its plateau) with forced S/N > 5 (PSF fit for points, 0.55" aperture for galaxies)
in band X, per zone of band-X integration time, points and galaxies. Also catalogue mag_<b>_best − injected.
Usage: python analyse_band.py OUT EXPTIME_DIR DEPTH_TABLE_V2.csv FIGDIR"""
import sys, glob, os, numpy as np, pandas as pd, matplotlib
matplotlib.use('Agg'); import matplotlib.pyplot as plt
from scipy.spatial import cKDTree
from scipy.optimize import curve_fit
plt.rcParams.update({'font.family': 'serif', 'mathtext.fontset': 'dejavuserif'})
OUT, EXD, DT, FIG = sys.argv[1:5]; os.makedirs(FIG, exist_ok=True)
BANDS = ['F087', 'F106', 'F129', 'F184']
BINS = [(0, 0.25), (0.25, 0.5), (0.5, 2), (2, 8), (8, 40)]
COLS = ['#4c72b0', '#55a868', '#c44e52', '#8172b2', '#dd8452']
law = pd.read_csv(DT).set_index('filter')
logi = lambda m, c0, m50, w: c0 / (1 + np.exp((m - m50) / w))
mb = np.arange(21, 30.01, 0.25); mc = mb[:-1] + 0.125
rows = []
for run in sorted(glob.glob(f'{OUT}/run*')):
    cat = pd.read_parquet(f'{run}/forced/full1084_forced_5band.parquet')
    tree = cKDTree(cat[['x_mosaic', 'y_mosaic']].values)
    for B in BANDS:
        f = f'{run}/truth_{B}.csv'
        if not os.path.exists(f):
            continue
        t = pd.read_csv(f); b = B.lower()
        d, j = tree.query(t[['x_mosaic', 'y_mosaic']].values)
        ok = d < 2
        t['found158'] = ok
        for k, c in (('snr_psf', f'snr_{b}_psf'), ('snr_r5', f'snr_{b}_r5'), ('mag_out', f'mag_{b}_best'), ('texp', f'texp_{b}'), ('mag158', 'mag_f158_best')):
            t[k] = np.where(ok, cat[c].values[np.minimum(j, len(cat) - 1)], np.nan)
        t['run'] = os.path.basename(run); rows.append(t)
f = pd.concat(rows, ignore_index=True)
f['t_h'] = f.texp / 3600.
f['snr'] = np.where(f.kind == 'point', f.snr_psf, f.snr_r5)        # points: PSF fit; galaxies: 0.55" aperture (PSF S/N undercounts them)
f.to_csv(f'{OUT}/recovered_bands.csv', index=False)
s0 = f[f.found158 & (f.mag_in_f158 < 26.5) & (f.t_h > 0)]
print(len(f), 'band fakes;', len(s0), 'usable (F158-detected, F158 < 26.5, covered)')
tab = []
fig, ax = plt.subplots(2, 4, figsize=(17, 7.5), sharex=True, sharey=True)
for jb, B in enumerate(BANDS):
    L = law.loc[B]
    for ik, kind in enumerate(('point', 'galaxy')):
        a = ax[ik, jb]
        for bn, col in zip(BINS, COLS):
            s = s0[(s0.band == B) & (s0.kind == kind) & (s0.t_h >= bn[0]) & (s0.t_h < bn[1])]
            if len(s) < 250:
                continue
            n, _ = np.histogram(s.mag_in, mb); k, _ = np.histogram(s.mag_in[s.snr > 5], mb)
            with np.errstate(invalid='ignore', divide='ignore'):
                c = k / n
            e = np.sqrt(np.maximum(c * (1 - c), 1 / np.maximum(n, 1)) / np.maximum(n, 1)); g = n > 4
            try:
                p, _ = curve_fit(logi, mc[g], c[g], p0=[0.97, 26, 0.3], sigma=np.maximum(e[g], .03), bounds=([0.5, 22, 0.05], [1, 31, 2]))
            except Exception:
                p = [np.nan] * 3
            tm = s.t_h.median(); m5 = L.m5_1h_psf + L.slope_psf * np.log10(tm)
            bias = np.nanmedian((s.mag_out - s.mag_in)[(s.mag_in < 24) & (s.snr > 5)])
            tab.append(dict(band=B, kind=kind, t_lo=bn[0], t_hi=bn[1], t_med_h=tm, n=len(s), c_max=p[0], m50=p[1], width=p[2],
                            m5_psf_law=m5, m50_minus_m5=p[1] - m5, bias_lt24=bias))
            a.errorbar(mc[g], c[g], e[g], fmt='o', ms=2.5, c=col, lw=.6)
            mm = np.linspace(21, 30, 200); a.plot(mm, logi(mm, *p), '-', c=col, lw=1,
                                                   label=f'{bn[0]:g}–{bn[1]:g} h ({tm:.2f} h): $m_{{50}}$ = {p[1]:.2f}')
            a.axvline(m5, c=col, lw=.6, ls=':')
        a.axhline(.5, c='k', lw=.4, ls=':'); a.grid(alpha=.3, lw=.4)
        a.set_title(f'({"abcdefgh"[4 * ik + jb]}) {B}, {"points" if kind == "point" else "galaxies"}', fontsize=10)
        a.legend(fontsize=6, frameon=False, loc='lower left')
        if ik == 1:
            a.set_xlabel(f'injected total {B} magnitude (AB)')
for a in ax[:, 0]:
    a.set_ylabel('fraction with S/N > 5')
fig.suptitle('Forced-photometry completeness of F158-detected sources (S/N: PSF fit for points, 0.55″ aperture for galaxies; dotted: 5σ PSF depth law)', fontsize=11)
fig.tight_layout(); fig.savefig(f'{FIG}/completeness_bands.png', dpi=150); fig.savefig(f'{FIG}/completeness_bands.pdf'); plt.close(fig)
tab = pd.DataFrame(tab); tab.to_csv(f'{FIG}/completeness_bands_table.csv', index=False)
pd.set_option('display.width', 200); print(tab.round(2).to_string())
