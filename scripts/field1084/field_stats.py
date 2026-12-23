"""Section 2.2 numbers: E(B-V) (SFD98, SF11 recalibration) and Gaia DR3 inside the
1084 F158 footprint and deep field (F158 m5>=27.5). Usage: python field_stats.py OUTDIR"""
import sys, glob, json, numpy as np
from astropy.table import Table, vstack, unique
from astropy.coordinates import SkyCoord
import astropy.units as u
from matplotlib.path import Path
import matplotlib; matplotlib.use('Agg'); import matplotlib.pyplot as plt
plt.rcParams['font.family'] = 'serif'
out = sys.argv[1]; R = '/mnt/smdc-rom-com-ops/rrn-ops/mrizzo'
from dustmaps.config import config; config['data_dir'] = f'{R}/external/dustmaps'
import dustmaps.sfd
try:
    from dustmaps.sfd import SFDQuery; sfd = SFDQuery()
except Exception:
    dustmaps.sfd.fetch(); from dustmaps.sfd import SFDQuery; sfd = SFDQuery()

def polys(f):
    d = np.load(f); n = int(d['n'])
    return [np.c_[d[f'ra{i}'], d[f'dec{i}']] for i in range(n)]
F = polys('DeepField1084/figures/f158_outline.npz')
D = polys('DeepField1084/figures/deepfield_outline.npz')
ra0, de0 = 264.1138, 73.1177   # deep centroid; gnomonic plane for inside tests
def proj(ra, de):
    c = SkyCoord(ra*u.deg, de*u.deg).transform_to(SkyCoord(ra0*u.deg, de0*u.deg).skyoffset_frame())
    return np.c_[c.lon.deg, c.lat.deg]
def inside(ps, ra, de):       # even-odd over all rings (outer + holes / islands)
    xy = proj(ra, de); m = np.zeros(len(ra), bool)
    for p in ps: m ^= Path(proj(p[:, 0], p[:, 1])).contains_points(xy)
    return m
# grid for E(B-V)
g = np.mgrid[260:272:0.01, 71.4:75.0:0.005].reshape(2, -1)
ra, de = g[0], g[1]
inF, inD = inside(F, ra, de), inside(D, ra, de)
ebv = sfd(SkyCoord(ra*u.deg, de*u.deg))
res = {}
for k, m in [('F158', inF), ('deep', inD)]:
    e = ebv[m]; res[k] = dict(sfd_median=float(np.median(e)), sfd_min=float(e.min()), sfd_max=float(e.max()),
        sf11_median=float(0.86*np.median(e)), sf11_p5=float(0.86*np.percentile(e, 5)), sf11_p95=float(0.86*np.percentile(e, 95)),
        area_deg2=float(m.sum()*0.01*0.005*np.cos(np.deg2rad(de[m])).mean()))
# Gaia
t = unique(vstack([Table.read(f) for f in sorted(glob.glob(f'{R}/01084/external/gaia_strips/*.fits'))]), 'source_id')
tra, tde = np.asarray(t['ra'], float), np.asarray(t['dec'], float)
gF, gD = inside(F, tra, tde), inside(D, tra, tde)
for k, m in [('F158', gF), ('deep', gD)]:
    s = t[m]; G = np.asarray(s['phot_g_mean_mag']); plx = np.ma.filled(s['parallax_over_error'], 0)
    ib = np.argmin(G)
    res[k].update(gaia_n=int(m.sum()), gaia_per_deg2=float(m.sum()/res[k]['area_deg2']),
        gaia_n_G_lt_18=int((G < 18).sum()), gaia_n_plx5=int((plx > 5).sum()),
        brightest_G=float(G[ib]), brightest_id=int(s['source_id'][ib]), brightest_radec=[float(s['ra'][ib]), float(s['dec'][ib])],
        n_G_lt_10=int((G < 10).sum()), n_G_lt_12=int((G < 12).sum()))
    res[k]['bright5'] = [[int(s['source_id'][i]), float(s['ra'][i]), float(s['dec'][i]), float(G[i])] for i in np.argsort(G)[:5]]
c = SkyCoord(ra0*u.deg, de0*u.deg); res['deep']['centroid_gal'] = [c.galactic.l.deg, c.galactic.b.deg]
res['deep']['centroid_ecl_lat'] = c.barycentrictrueecliptic.lat.deg
json.dump(res, open(f'{out}/field_stats.json', 'w'), indent=1); print(json.dumps(res, indent=1))
# money plot
fig, ax = plt.subplots(1, 2, figsize=(12, 5))
sel = (ra > 259) ; im = ax[0].scatter(ra, de, c=0.86*ebv, s=1, cmap='magma', marker='s', rasterized=True)
plt.colorbar(im, ax=ax[0], label=r'$E(B-V)$ (SF11)')
for a in ax:
    for p in F: a.plot(p[:, 0], p[:, 1], 'c-', lw=1)
    for p in D: a.plot(p[:, 0], p[:, 1], 'w-' if a is ax[0] else 'k-', lw=1)
    a.invert_xaxis(); a.set_xlabel('RA [deg]'); a.set_ylabel('Dec [deg]')
ax[0].set_title('SFD98 x 0.86; cyan F158 footprint, white deep field')
G = np.asarray(t['phot_g_mean_mag'])
ax[1].scatter(tra, tde, s=np.clip(21-G, 0.3, 30)**1.3/3, c='0.4', lw=0, rasterized=True)
ax[1].set_title(f"Gaia DR3 (G<20.7): {res['F158']['gaia_n']} in F158, {res['deep']['gaia_n']} in deep")
ax[1].set_xlim(ax[0].get_xlim()); ax[1].set_ylim(71.4, 75.0)
fig.tight_layout(); fig.savefig(f'{out}/field_ebv_gaia.png', dpi=150)
