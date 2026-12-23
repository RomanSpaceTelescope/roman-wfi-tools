"""PID 1084: epoch forced photometry, data+dumo minus data (same positions, ePSF, apertures; only the pixels change).

Inputs : A = data run    (mosaics_epochs_satjump_20261218),  D = data+dumo run (mosaics_epochs_dumo_20261219),
         V2 = deep v2 catalogue (class_v2, deep F158 PSF mag).
Outputs (FIG):
  dumo_dmag_vs_mag.png      Δmag (dumo − data) vs data mag, every band, PSF and ap3, stars and galaxies, running median + 16–84 %
  dumo_dmag_per_epoch.png   median Δmag per filter epoch (stars / galaxies) and the epoch flux scale of both runs
  dumo_repeatability.png    star rms across epochs: data vs dumo, and its ratio vs mag
  dumo_cutouts.png          data, data+dumo and difference for the sources with the biggest |Δ| plus typical stars/galaxies
  dumo_summary.csv          the numbers behind the plots
Usage: python scripts/epoch1084/compare_dumo.py A D V2 FIG"""
import sys, os, glob, numpy as np, pandas as pd
import matplotlib; matplotlib.use('Agg'); import matplotlib.pyplot as plt
from astropy.io import fits
from astropy.wcs import WCS
plt.rcParams.update({'font.family': 'serif', 'font.size': 9})
A, D, V2, FIG = sys.argv[1:5]; os.makedirs(FIG, exist_ok=True)
B = ['f087', 'f106', 'f129', 'f158', 'f184']
COL = dict(f087='#6a3d9a', f106='#1f78b4', f129='#33a02c', f158='#e6a700', f184='#e31a1c')
nmad = lambda v: 1.4826 * np.nanmedian(np.abs(v - np.nanmedian(v)))
cols = ['id', 'plan', 'day', 'band', 'mag_psf', 'mag_ap3', 'mag_psf_err', 'mag_ap3_err', 'flag_band', 'flag']
a = pd.read_parquet(f'{A}/lc1084_epochs.parquet', columns=cols)
d = pd.read_parquet(f'{D}/lc1084_epochs.parquet', columns=cols[:6] + ['flag_band'])
m = a.merge(d, on=['id', 'plan', 'band'], suffixes=('', '_d'))
del a, d
deep = pd.read_parquet(V2, columns=['id', 'class_v2', 'mag_f158_psf'])
m = m.merge(deep, on='id', how='left')
m = m[(m.flag == 0) & (m.flag_band == 0) & (m.flag_band_d == 0)]
for k in ('psf', 'ap3'):
    m[f'dm_{k}'] = m[f'mag_{k}_d'] - m[f'mag_{k}']
m['star'] = m.class_v2 == 'star'
print('matched clean points:', len(m), flush=True)
rows = []

# ---- 1: Δmag vs mag
bins = np.arange(16, 28.01, 0.5); bc = 0.5 * (bins[1:] + bins[:-1])
fig, ax = plt.subplots(2, 5, figsize=(15, 6), sharex=True, sharey=True)
for j, b in enumerate(B):
    g = m[m.band == b]
    for i, k in enumerate(('psf', 'ap3')):
        x = ax[i, j]; mg, dm = g[f'mag_{k}'].values, 1e3 * g[f'dm_{k}'].values
        ok = np.isfinite(mg) & np.isfinite(dm)
        x.hexbin(mg[ok], np.clip(dm[ok], -95, 95), gridsize=(60, 40), extent=(16, 28, -100, 100), bins='log', cmap='Greys', mincnt=1)
        for sel, c, lab in ((g.star.values, COL[b], 'stars'), (~g.star.values, 'k', 'galaxies')):
            s = ok & sel; idx = np.digitize(mg[s], bins) - 1
            med = [np.nanmedian(dm[s][idx == q]) if (idx == q).sum() > 20 else np.nan for q in range(len(bc))]
            lo = [np.nanpercentile(dm[s][idx == q], 16) if (idx == q).sum() > 20 else np.nan for q in range(len(bc))]
            hi = [np.nanpercentile(dm[s][idx == q], 84) if (idx == q).sum() > 20 else np.nan for q in range(len(bc))]
            x.plot(bc, med, '-', color=c, lw=1.8, label=f'{lab} median')
            x.fill_between(bc, lo, hi, color=c, alpha=0.15)
            for q in range(len(bc)):
                rows.append(dict(plot='dmag_vs_mag', band=b, method=k, sample=lab, mag=bc[q], med_mmag=med[q], p16=lo[q], p84=hi[q]))
        x.axhline(0, color='0.4', lw=0.6)
        if i == 0: x.set_title(f'{b.upper()}: {ok.sum():,} points')
        if j == 0: x.set_ylabel(f'{k.upper()}: dumo − data [mmag]')
        if i == 1: x.set_xlabel('data mag (epoch)')
ax[0, 0].legend(fontsize=7, loc='lower left'); ax[0, 0].set_ylim(-100, 100)
fig.suptitle('PID 1084 epoch forced photometry: data + dumo minus data (same positions, ePSF, apertures)')
fig.tight_layout(); fig.savefig(f'{FIG}/dumo_dmag_vs_mag.png', dpi=130); plt.close(fig)

# ---- 2: per epoch
fig, ax = plt.subplots(1, 2, figsize=(12, 4.2))
for b in B:
    for (p, day), g in m[m.band == b].groupby(['plan', 'day']):
        for sel, mk, lab in ((g.star & (g.mag_psf < 22), 'o', 'stars < 22'), (~g.star & (g.mag_psf.between(22, 25)), 's', 'galaxies 22–25')):
            v = 1e3 * g.dm_psf[sel]
            if len(v) < 20: continue
            ax[0].errorbar(day + (0.3 if mk == 's' else 0), np.median(v), 1.253 * nmad(v) / np.sqrt(len(v)), fmt=mk, color=COL[b],
                           mfc=COL[b] if mk == 'o' else 'none', ms=5)
            rows.append(dict(plot='per_epoch', band=b, plan=p, day=day, sample=lab, med_mmag=np.median(v), nmad=nmad(v), n=len(v)))
ax[0].axhline(0, color='0.4', lw=0.6); ax[0].set_xlabel('day (0 = 2026-10-01)'); ax[0].set_ylabel('median PSF dumo − data [mmag]')
ax[0].set_title('per filter epoch (filled: stars < 22, open: galaxies 22–25)')
za, zd = pd.read_csv(f'{A}/lc1084_epoch_zp.csv'), pd.read_csv(f'{D}/lc1084_epoch_zp.csv')
for b in B:
    s, t = za[za.band == b], zd[zd.band == b]
    ax[1].plot(s.day, 1e3 * s.dmag_med, 'o', color=COL[b], mfc='none', ms=7, label=f'{b.upper()} data')
    ax[1].plot(t.day, 1e3 * t.dmag_med, '.', color=COL[b], ms=7, label=f'{b.upper()} dumo')
ax[1].axhline(0, color='0.4', lw=0.6); ax[1].set_xlabel('day'); ax[1].set_ylabel('epoch − deep, stars 18.5–22 [mmag]')
ax[1].set_title('epoch flux scale: data (open) vs dumo (dots)'); ax[1].legend(fontsize=6, ncol=2)
fig.tight_layout(); fig.savefig(f'{FIG}/dumo_dmag_per_epoch.png', dpi=130); plt.close(fig)

# ---- 3: repeatability of stars (≥ 4 epochs) in both runs
fig, ax = plt.subplots(1, 2, figsize=(12, 4.2))
for b in ('f158', 'f184'):
    g = m[(m.band == b) & m.star]
    agg = g.groupby('id').agg(n=('mag_psf', 'size'), mag=('mag_psf', 'mean'), ra=('mag_psf', 'std'), rd=('mag_psf_d', 'std'))
    agg = agg[agg.n >= 4]
    idx = np.digitize(agg.mag, bins) - 1
    ma = [np.median(agg.ra[idx == q]) * 1e3 if (idx == q).sum() > 10 else np.nan for q in range(len(bc))]
    md = [np.median(agg.rd[idx == q]) * 1e3 if (idx == q).sum() > 10 else np.nan for q in range(len(bc))]
    ax[0].plot(bc, ma, '--', color=COL[b], label=f'{b.upper()} data'); ax[0].plot(bc, md, '-', color=COL[b], label=f'{b.upper()} dumo')
    ax[1].plot(bc, np.array(md) / np.array(ma), '-o', color=COL[b], ms=3, label=f'{b.upper()} ({len(agg)} stars)')
    for q in range(len(bc)):
        rows.append(dict(plot='repeat', band=b, mag=bc[q], rms_data=ma[q], rms_dumo=md[q]))
ax[0].set_yscale('log'); ax[0].set_xlabel('PSF mag'); ax[0].set_ylabel('median star rms across epochs [mmag]'); ax[0].legend()
ax[1].axhline(1, color='0.4', lw=0.6); ax[1].set_xlabel('PSF mag'); ax[1].set_ylabel('rms dumo / rms data'); ax[1].legend()
ax[1].set_ylim(0.6, 1.4); fig.suptitle('Star repeatability, stars with ≥ 4 epochs'); fig.tight_layout()
fig.savefig(f'{FIG}/dumo_repeatability.png', dpi=130); plt.close(fig)
pd.DataFrame(rows).to_csv(f'{FIG}/dumo_summary.csv', index=False)

# ---- 4: cutouts, F158 of the deepest single epoch (plan 10), from both runs' tiles
P, b = 10, 'f158'
fa = pd.read_parquet(glob.glob(f'{A}/plan{P:02d}/forced/epoch_forced.parquet')[0], columns=['id', 'ra', 'dec', 'tile'])
g = m[(m.band == b) & (m.plan == P)].merge(fa, on='id')
big = g[(g.mag_psf < 23)].assign(ad=lambda t: t.dm_psf.abs()).nlargest(4, 'ad')
rng = np.random.default_rng(1)
st = g[g.star & g.mag_psf.between(19, 21)].sample(2, random_state=1)
ga = g[~g.star & g.mag_psf.between(22, 24)].sample(2, random_state=2)
pick = pd.concat([big.assign(why='largest |Δ|'), st.assign(why='typical star'), ga.assign(why='typical galaxy')])
tdir = lambda R: glob.glob(f'{R}/plan{P:02d}/filter_F158_n*/tiles')[0]
H = 25
fig, ax = plt.subplots(3, len(pick), figsize=(2.1 * len(pick), 6.8))
for j, (_, r) in enumerate(pick.iterrows()):
    ims = []
    for R in (A, D):
        f = glob.glob(f'{tdir(R)}/*_{r.tile}.fits')[0]
        with fits.open(f, memmap=True) as h:
            w = WCS(h[0].header); x, y = w.all_world2pix(r.ra, r.dec, 0); x, y = int(round(float(x))), int(round(float(y)))
            ims.append(np.array(h[0].data[max(y - H, 0):y + H + 1, max(x - H, 0):x + H + 1], dtype=float))
    lo, hi = np.nanpercentile(ims[0], [5, 99.7])
    dif = ims[1] - ims[0]; s = np.nanpercentile(np.abs(dif), 99) or 1
    for i, (im, kw) in enumerate(((ims[0], dict(vmin=lo, vmax=hi, cmap='gray_r')), (ims[1], dict(vmin=lo, vmax=hi, cmap='gray_r')),
                                   (dif, dict(vmin=-s, vmax=s, cmap='RdBu_r')))):
        ax[i, j].imshow(im if i == 2 else np.arcsinh((im - lo) / (0.1 * (hi - lo))) * (hi - lo) / np.arcsinh(10) + lo, origin='lower', **kw)
        ax[i, j].set_xticks([]); ax[i, j].set_yticks([])
    ax[0, j].set_title(f'{r.why}\nid {r.id}, {r.mag_psf:.2f}\nΔ = {1e3 * r.dm_psf:+.0f} mmag', fontsize=7)
    ax[2, j].text(0.03, 0.03, f'±{s:.2g}', transform=ax[2, j].transAxes, fontsize=6)
for i, t in enumerate(('data', 'data + dumo', 'dumo − data')):
    ax[i, 0].set_ylabel(t)
fig.suptitle(f'PID 1084 plan {P} F158, 51×51 px cutouts (same stretch per column in rows 1–2)')
fig.tight_layout(); fig.savefig(f'{FIG}/dumo_cutouts.png', dpi=150); plt.close(fig)
print(pick[['id', 'why', 'mag_psf', 'dm_psf', 'dm_ap3', 'tile']].to_string())
print('done')
