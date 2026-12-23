"""Is the low density of bright stars in the deep 1084 centre real sky (pointing / Galactic latitude) or our catalogue?
Gaia DR3 (2.5 deg round the field) is placed on the mosaic grid and counted per F158 depth zone, and compared with
(i) a fit of Gaia density vs Galactic latitude over the whole 2.5 deg disc, and (ii) our catalogue's stars + saturated stars.
Usage: python gaia_star_deficit.py GAIA_STRIP_DIR GRID.json EXPTIME_DIR V2_CAT FIGDIR"""
import sys, os, glob, json, numpy as np, pandas as pd, matplotlib
matplotlib.use('Agg'); import matplotlib.pyplot as plt
from astropy.io import fits
from astropy.table import Table, vstack
from astropy.wcs import WCS
from astropy.coordinates import SkyCoord
import astropy.units as u
plt.rcParams.update({'font.family': 'serif', 'mathtext.fontset': 'dejavuserif'})
GD, GRID, EXD, V2, FIG = sys.argv[1:6]; os.makedirs(FIG, exist_ok=True)
g = vstack([Table.read(f) for f in sorted(glob.glob(f'{GD}/*.fits'))]).to_pandas()
print(len(g), 'Gaia sources')
# stars only: parallax or no-parallax point sources; Gaia at G < 20.7 at b = 30 deg is ~97 % stars, keep all but flag
d = json.load(open(GRID)); w = WCS(d['wcs'])
x, y = w.world_to_pixel(SkyCoord(g.ra.values * u.deg, g.dec.values * u.deg))
T = np.nan_to_num(fits.getdata(f'{EXD}/exptime_filter_F158_n213_bin8.fits').astype(float)) / 3600.
ix, iy = np.floor(x / 8).astype(int), np.floor(y / 8).astype(int)
inside = (ix >= 0) & (iy >= 0) & (ix < T.shape[1]) & (iy < T.shape[0])
g['t_h'] = -1.0; g.loc[inside, 't_h'] = T[iy[inside], ix[inside]]
BINS = [(0, 0.25), (0.25, 0.5), (0.5, 2), (2, 8), (8, 40)]; LAB = [f'{a:g}–{b:g} h' for a, b in BINS]
pixa = (8 * 0.11 / 3600) ** 2
# Galactic latitude of every bin8 pixel in each zone (subsampled) -> zone mean b
yy, xx = np.nonzero(T > 0); sub = slice(None, None, 97)
pb = SkyCoord(w.pixel_to_world(xx[sub] * 8 + 4, yy[sub] * 8 + 4)).galactic.b.deg
pt = T[yy[sub], xx[sub]]
# density vs b in the outer disc (outside the F158 footprint): linear fit of log density
MAGS = [(12, 18), (18, 20), (20, 20.7)]
out = g[g.t_h <= 0]
cdisc = SkyCoord(265.768 * u.deg, 73.153 * u.deg)
sep = SkyCoord(g.ra.values * u.deg, g.dec.values * u.deg).separation(cdisc).deg
g['sep'] = sep
rows = []; fits_b = {}
for lo, hi in MAGS:
    s = g[(g.phot_g_mean_mag >= lo) & (g.phot_g_mean_mag < hi) & (g.sep < 2.45)]
    # bin the disc in b strips, area of each strip from a uniform random sample of the disc
    rng = np.random.default_rng(1); n_r = 400000
    rr = 2.45 * np.sqrt(rng.random(n_r)); th = rng.random(n_r) * 2 * np.pi
    rc = cdisc.directional_offset_by(th * u.rad, rr * u.deg)
    rb = rc.galactic.b.deg; rx, ry = w.world_to_pixel(rc); rix, riy = np.floor(rx / 8).astype(int), np.floor(ry / 8).astype(int)
    rin = (rix >= 0) & (riy >= 0) & (rix < T.shape[1]) & (riy < T.shape[0]); rt = np.zeros(n_r); rt[rin] = T[riy[rin], rix[rin]]
    area_disc = np.pi * 2.45 ** 2
    be = np.linspace(rb.min(), rb.max(), 11); bc = 0.5 * (be[1:] + be[:-1])
    sb = SkyCoord(s.ra.values * u.deg, s.dec.values * u.deg).galactic.b.deg
    no = s.t_h.values <= 0                                    # outside the footprint only, for the fit
    n_s, _ = np.histogram(sb[no], be); n_a, _ = np.histogram(rb[rt <= 0], be)
    dens = n_s / (n_a / n_r * area_disc)
    ok = n_a > 1000; p = np.polyfit(bc[ok], np.log(dens[ok]), 1, w=np.sqrt(n_s[ok]))
    fits_b[(lo, hi)] = (bc, dens, p)
    for i, (a, b_) in enumerate(BINS):
        zs = (s.t_h >= a) & (s.t_h < b_) & (s.t_h > 0)
        area = ((T >= a) & (T < b_) & (T > 0)).sum() * pixa
        bz = pb[(pt >= a) & (pt < b_)]
        pred = np.mean(np.exp(np.polyval(p, bz)))
        rows.append(dict(G=f'{lo}-{hi}', zone=LAB[i], N=int(zs.sum()), area=area, dens=zs.sum() / area,
                         pred_from_b=pred, ratio=zs.sum() / area / pred, b_mean=bz.mean(),
                         err=np.sqrt(max(zs.sum(), 1)) / area / pred))
tab = pd.DataFrame(rows); pd.set_option('display.width', 200); print(tab.round(3).to_string())
tab.to_csv(f'{FIG}/gaia_zone_density.csv', index=False)
# our catalogue: stars + saturated stars per zone, and matched to Gaia
c = pd.read_parquet(V2, columns=['x_mosaic', 'y_mosaic', 'class_v2', 'mag_f158_best', 'mag_f158_r5', 'texp_f158'])
c['t_h'] = T[np.clip((c.y_mosaic // 8).astype(int), 0, T.shape[0] - 1), np.clip((c.x_mosaic // 8).astype(int), 0, T.shape[1] - 1)]
ours = []
for i, (a, b_) in enumerate(BINS):
    area = ((T >= a) & (T < b_) & (T > 0)).sum() * pixa; z = c[(c.t_h >= a) & (c.t_h < b_)]
    ours.append(dict(zone=LAB[i], sat_star=(z.class_v2 == 'bright_star').sum() / area, star=(z.class_v2 == 'star').sum() / area,
                     gaia_lt20=((g.t_h >= a) & (g.t_h < b_) & (g.t_h > 0) & (g.phot_g_mean_mag < 20)).sum() / area))
ours = pd.DataFrame(ours); print(ours.round(1).to_string()); ours.to_csv(f'{FIG}/ours_vs_gaia_zone.csv', index=False)

fig, ax = plt.subplots(1, 3, figsize=(16, 4.6))
s = g[(g.phot_g_mean_mag < 20) & (g.sep < 2.45)]
ax[0].scatter(s.ra, s.dec, s=.2, c='0.6', rasterized=True)
fx, fy = np.nonzero(T[::8, ::8].T > 8)
ff = w.pixel_to_world(fx * 64 + 32, fy * 64 + 32); ax[0].scatter(ff.ra.deg, ff.dec.deg, s=.3, c='C3', alpha=.3, label='F158 > 8 h')
fx, fy = np.nonzero((T[::8, ::8].T > 0) & (T[::8, ::8].T < 0.5))
ff = w.pixel_to_world(fx * 64 + 32, fy * 64 + 32); ax[0].scatter(ff.ra.deg, ff.dec.deg, s=.3, c='C0', alpha=.2, label='F158 < 0.5 h')
ax[0].set(xlabel='RA (deg)', ylabel='Dec (deg)', title='(a) Gaia DR3 G < 20 (grey) and the depth zones'); ax[0].invert_xaxis()
ax[0].legend(markerscale=20, fontsize=8, frameon=False)
for (lo, hi), mk in zip(MAGS, 'osD'):
    bc, dens, p = fits_b[(lo, hi)]
    ax[1].plot(bc, dens, mk, label=f'G {lo}–{hi}'); ax[1].plot(bc, np.exp(np.polyval(p, bc)), 'k-', lw=.6)
ax[1].set(yscale='log', xlabel='Galactic latitude b (deg)', ylabel='Gaia stars per deg²', title='(b) density vs b, outside the footprint, with fits')
ax[1].legend(fontsize=8, frameon=False); ax[1].grid(alpha=.3, lw=.4)
for (lo, hi), mk in zip(MAGS, 'osD'):
    q = tab[tab.G == f'{lo}-{hi}']
    ax[2].errorbar(range(5), q.ratio, q.err, fmt=mk + '-', capsize=2, label=f'Gaia G {lo}–{hi}')
ax[2].plot(range(5), ours.sat_star / ours.sat_star.iloc[0] * tab[tab.G == '12-18'].ratio.iloc[0], 'k^--', label='our saturated stars (scaled)')
ax[2].axhline(1, c='k', lw=.5); ax[2].set_xticks(range(5), LAB, fontsize=8)
ax[2].set(ylabel='observed / predicted from b', title='(c) star density per zone vs the latitude prediction')
ax[2].legend(fontsize=7, frameon=False); ax[2].grid(alpha=.3, lw=.4)
fig.tight_layout(); fig.savefig(f'{FIG}/gaia_star_deficit.png', dpi=150); fig.savefig(f'{FIG}/gaia_star_deficit.pdf'); plt.close(fig)

# Gaia stars in our catalogue: matched fraction, class, and mag_f158_r5 - G per zone (G 16-19.5)
from scipy.spatial import cKDTree
gi = g[(g.t_h > 0) & (g.phot_g_mean_mag > 16) & (g.phot_g_mean_mag < 19.5)].copy()
gx, gy = w.world_to_pixel(SkyCoord(gi.ra.values * u.deg, gi.dec.values * u.deg))
dd, jj = cKDTree(c[['x_mosaic', 'y_mosaic']].values).query(np.c_[gx, gy])
gi['m'] = dd < 3; gi['cls'] = np.where(gi.m, c.class_v2.values[jj], 'none'); gi['r5'] = np.where(gi.m, c.mag_f158_r5.values[jj], np.nan)
gi['best'] = np.where(gi.m, c.mag_f158_best.values[jj], np.nan)
gi['zone'] = pd.cut(gi.t_h, [0, 0.25, 0.5, 2, 8, 40], labels=LAB, right=False)
xm = gi.groupby('zone', observed=True).apply(lambda q: pd.Series(dict(n=len(q), matched=q.m.mean(),
    f_sat=(q.cls == 'bright_star').mean(), f_star=(q.cls == 'star').mean(), f_gal=(q.cls == 'galaxy').mean(),
    r5_minus_G=np.nanmedian(q.r5 - q.phot_g_mean_mag), r5_minus_G_nmad=1.4826 * np.nanmedian(np.abs(q.r5 - q.phot_g_mean_mag - np.nanmedian(q.r5 - q.phot_g_mean_mag))),
    frac_r5_nan=np.mean(~np.isfinite(q.r5[q.m])))), include_groups=False)
print(xm.round(3).to_string()); xm.to_csv(f'{FIG}/gaia_xmatch_zone.csv')
