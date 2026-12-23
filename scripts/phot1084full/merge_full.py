"""Merge forced_full.py tiles into the 1084 full-field 5-band catalogue: calibrated errors, total magnitudes, star flag, flags.

Calibration (per tile and band, from tile_<T>.json; band median where a tile has too few stars / clear positions):
  errors      : formal × ratio (random-aperture NMAD / formal; r3, r5, r10, psf; Kron uses the r10 ratio), never < 1
  PSF flux    : / psf_norm (median PSF/r10 of the tile's stars) → the stellar ePSF and the r = 1.1" aperture agree on stars
  totals      : r3 tot = f3 / (c_star · EE_STPSF(1.1")), psf tot = f_psf / EE_STPSF(1.1"), r10 tot = f10 / EE_STPSF(1.1")
                (c_star = the tile's measured stellar f3/f10; STPSF only for the 1.1" → total wing, which the 12" STPSF gives)
  mag_<b>_*_err_stat: statistical only (use for epoch light curves; sys_<b> is the same at every epoch)
  sys_<b>     : sqrt((c_star_nmad/√n)² + 0.02²) mag on every total; 0.02 = the stellar EE(1.1") difference ours vs STPSF (job 96324)
class_v2 (when forced_full.py ran with --shapes): star / galaxy (extended, or resolved point class with its own forced Kron) / compact / bright_star.
Magnitudes (AB, from µJy): mag_<b>_psf, mag_<b>_ap3 (point-source totals), mag_<b>_auto (Kron for extended and kron_v2, r10 total otherwise),
  mag_<b>_r5 (0.55" aperture, no correction: colours of galaxies); mag_<b>_best = psf for stars, auto otherwise.
star = F158 concentration within ±0.08 of STPSF, SNR(r10) > 20, and F129 − F184 (r5) < 0.25 where both have SNR > 10.
  and F158 (r3 total) < 24.5. Reliable to F158 ≈ 24 (compact galaxies take over fainter: notes/phot1084_deep_2026-12-11.md §7d).
flag (bits): 1 near a bright star (bs_flag), 2 another detection within 1.1", 4 is a bright star (saturated in singles),
  8 F158 r10 aperture partly uncovered. flag_<b>: 1 r10 partly uncovered in that band, 2 > 30 % of the PSF fit masked.
Usage: python scripts/phot1084full/merge_full.py FORCED_DIR STPSF_EE_JSON"""
import sys, glob, json, numpy as np, pandas as pd
D, EEJ = sys.argv[1:3]
# --kron-corr M: Kron totals made brighter by M mag (light outside the Kron ellipse: galaxy wings + PSF wings). 0.115 =
# median Kron − true of injected galaxies (70 % n=1, 30 % n=4; NMAD 0.03; n=1 0.11, n=4 0.17; same at every depth),
# notes/catalog1084_v2_shapes_2026-12-18.md. Default 0 = the 2026-12-17 behaviour.
KCORR = float(sys.argv[sys.argv.index('--kron-corr') + 1]) if '--kron-corr' in sys.argv else 0.0
KF = 10 ** (0.4 * KCORR)
B = ['f087', 'f106', 'f129', 'f158', 'f184']
files = sorted(glob.glob(f'{D}/forced_x*.parquet'))
c = pd.concat([pd.read_parquet(p) for p in files], ignore_index=True)
T = {json.load(open(p))['tile']: json.load(open(p)) for p in glob.glob(f'{D}/tile_x*.json')}
ee = json.load(open(EEJ))
print(len(files), 'tiles', len(c), 'sources', flush=True)

rows = []
for t, s in T.items():
    for band, b in s['bands'].items():
        rows.append(dict(tile=t, band=band.lower(), **{k: v for k, v in b.items() if not isinstance(v, (dict, list))}))
tt = pd.DataFrame(rows)
tt.to_csv(f'{D}/full_tiles_calibration.csv', index=False)
tt = tt.set_index(['tile', 'band'])

B = [b for b in B if f'flux_{b}_r3' in c]        # an epoch has only some bands
if 'id' not in c:                                # epochs (forced_full.py --ref-cat) keep the deep catalogue's id
    c.insert(0, 'id', np.arange(1, len(c) + 1))
AB = lambda f: -2.5 * np.log10(f) + 23.9
with np.errstate(divide='ignore', invalid='ignore'):
    for b in B:
        F = b.upper(); E11 = ee[F]['EE_1.1']
        cov = c[f'nexp_{b}'].fillna(0) > 0 if f'nexp_{b}' in c else pd.Series(False, index=c.index)
        if f'flux_{b}_r3' not in c:
            continue
        sub = tt.xs(b, level='band') if b in tt.index.get_level_values('band') else pd.DataFrame()
        okst = sub.n_star >= 8 if 'n_star' in sub else pd.Series(dtype=bool)
        med = lambda col, good=None: float(np.nanmedian(sub[col][good] if good is not None else sub[col])) if col in sub else np.nan
        def per(col, good=None, lo=None):
            v = c.tile.map(sub[col].where(good) if good is not None else sub[col]) if col in sub else pd.Series(np.nan, index=c.index)
            v = v.fillna(med(col, good))
            return v.clip(lower=lo) if lo is not None else v
        okr = sub.n_rand >= 60 if 'n_rand' in sub else None
        for k in ('r3', 'r5', 'r10', 'psf'):
            c[f'err_ratio_{b}_{k}'] = per(f'ratio_{k}', okr, lo=1.0)
        c[f'err_ratio_{b}_kron'] = c[f'err_ratio_{b}_r10']
        for k in ('r3', 'r5', 'r10', 'psf', 'kron'):
            c[f'flux_{b}_{k}_err'] = c[f'flux_{b}_{k}_err'] * c[f'err_ratio_{b}_{k}']
        pn = per('psf_norm', okst); cs = per('c_star', okst)
        csn = per('c_star_nmad', okst) / np.sqrt(c.tile.map(sub.n_star).fillna(8).clip(lower=8))
        c[f'psf_norm_{b}'] = pn; c[f'c_star_{b}'] = cs
        c[f'flux_{b}_psf'] /= pn; c[f'flux_{b}_psf_err'] /= pn
        c[f'sys_{b}'] = np.hypot(1.0857 * csn / cs, 0.02)
        tot = {'psf': (c[f'flux_{b}_psf'] / E11, c[f'flux_{b}_psf_err'] / E11),
               'ap3': (c[f'flux_{b}_r3'] / (cs * E11), c[f'flux_{b}_r3_err'] / (cs * E11))}
        r10t = (c[f'flux_{b}_r10'] / E11, c[f'flux_{b}_r10_err'] / E11)
        ext = (c.det_class == 'extended') | (c.kron_v2.fillna(False).astype(bool) if 'kron_v2' in c else False)
        tot['auto'] = (np.where(ext & c[f'flux_{b}_kron'].notna(), c[f'flux_{b}_kron'] * KF, r10t[0]),
                       np.where(ext & c[f'flux_{b}_kron'].notna(), c[f'flux_{b}_kron_err'] * KF, r10t[1]))
        for k, (f, e) in tot.items():
            f = np.where(cov, f, np.nan); e = np.where(cov, e, np.nan)
            c[f'fluxtot_{b}_{k}'] = f; c[f'fluxtot_{b}_{k}_err'] = e
            c[f'mag_{b}_{k}'] = AB(f)
            c[f'mag_{b}_{k}_err'] = np.hypot(1.0857 * e / f, c[f'sys_{b}'] if k != 'auto' else 0.0)
            c[f'mag_{b}_{k}_err_stat'] = 1.0857 * e / f          # statistical only (light curves: no sys_<b>)
        c[f'mag_{b}_r5'] = AB(np.where(cov, c[f'flux_{b}_r5'], np.nan)); c[f'mag_{b}_r5_err'] = 1.0857 * c[f'flux_{b}_r5_err'] / c[f'flux_{b}_r5']
        c[f'snr_{b}_r5'] = c[f'flux_{b}_r5'] / c[f'flux_{b}_r5_err']; c[f'snr_{b}_psf'] = c[f'flux_{b}_psf'] / c[f'flux_{b}_psf_err']
        # local 5σ limits (per tile, from the random positions)
        for k, den in (('psf', E11 * pn), ('r3', cs * E11)):
            c[f'lim5_{b}_{k}'] = AB(5 * per(f'sig_rand_{k}', okr) / den)
        fl = np.zeros(len(c), np.int16)
        fl |= (c[f'uncov_{b}_r10'].fillna(0) > 0).values.astype(np.int16) * 1
        fl |= (c[f'psf_mfrac_{b}'].fillna(0) > 0.3).values.astype(np.int16) * 2
        c[f'flag_{b}'] = fl

    if 'star_deep' in c:                         # epoch: the deep catalogue's star flag
        c['star'] = c.star_deep.fillna(False).astype(bool)
    else:
        col = c.mag_f129_r5 - c.mag_f184_r5
        colok = (c.snr_f129_r5 > 10) & (c.snr_f184_r5 > 10)
        # fainter than F158 = 24.5 the concentration cut is dominated by compact galaxies (pilot: PSF − r3 total +0.2 in deep tiles)
        c['star'] = c.star_c.fillna(False) & ~(colok & (col >= 0.25)) & (c.mag_f158_ap3 < 24.5)
    for b in B:
        if f'mag_{b}_psf' in c:
            c[f'mag_{b}_best'] = np.where(c.star, c[f'mag_{b}_psf'], c[f'mag_{b}_auto'])
            c[f'mag_{b}_best_err'] = np.where(c.star, c[f'mag_{b}_psf_err'], c[f'mag_{b}_auto_err'])
    # class_v2: star (flag) / galaxy (extended, or point class resolved by adaptive moments: forced Kron) / compact / bright_star
    if 'class_v2' in c:
        c['class_v2_deep'] = c.pop('class_v2')
    kv = c.kron_v2.fillna(False).astype(bool) if 'kron_v2' in c else pd.Series(False, index=c.index)
    c['class_v2'] = np.select([c.det_class == 'bright_star', c.star, (c.det_class == 'extended') | kv],
                              ['bright_star', 'star', 'galaxy'], 'compact')
    g = np.zeros(len(c), np.int16)
    g |= c.bs_flag.notna().values.astype(np.int16) * 1
    g |= (c.n_nbr_10px > 0).values.astype(np.int16) * 2
    g |= (c.det_class == 'bright_star').values.astype(np.int16) * 4
    if 'uncov_f158_r10' in c:
        g |= (c.uncov_f158_r10.fillna(0) > 0).values.astype(np.int16) * 8
    c['flag'] = g
    c['n_bands_cov'] = sum((c[f'nexp_{b}'].fillna(0) > 0).astype(int) for b in B)
    c['n_bands_det'] = sum((c[f'snr_{b}_psf'] > 3).astype(int) for b in B)

out = f'{D}/' + (sys.argv[sys.argv.index('--name') + 1] if '--name' in sys.argv else 'full1084_forced_5band.parquet')
c.to_parquet(out, index=False)
st = dict(n=len(c), n_tiles=len(files), kron_corr_mag=KCORR, by_class=c.det_class.value_counts().to_dict(), n_star=int(c.star.sum()),
          clean=int((c.flag == 0).sum()), bands=B, all_covered=int((c.n_bands_cov == len(B)).sum()), all_det3sig=int((c.n_bands_det == len(B)).sum()))
for b in B:
    cv = c[f'nexp_{b}'].fillna(0) > 0
    st[b] = dict(covered=int(cv.sum()), det5_psf=int((cv & (c[f'snr_{b}_psf'] > 5)).sum()),
                 err_ratio_psf_med=float(c[f'err_ratio_{b}_psf'][cv].median()), err_ratio_r3_med=float(c[f'err_ratio_{b}_r3'][cv].median()),
                 psf_norm_med=float(c[f'psf_norm_{b}'][cv].median()), c_star_med=float(c[f'c_star_{b}'][cv].median()),
                 lim5_psf_med=float(c[f'lim5_{b}_psf'][cv].median()))
print(json.dumps(st, indent=1, default=int))
json.dump(st, open(out.replace('.parquet', '_summary.json'), 'w'), indent=1, default=int)
print('wrote', out)
