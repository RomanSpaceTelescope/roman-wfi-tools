"""Why do deep F158 zones have ~1.3x more sources at F158 = 22-25 than shallow ones? (PID 1084)
Usage: python deep_excess.py V2_CAT DEFAULT_CAT EXPTIME_DIR FIGDIR
Tests: magnitude type (Kron vs fixed aperture), flags/classes, area definition (edges), deblending (FoF groups),
default vs 2-sigma detection, Kron-minus-aperture vs depth, spatial (cosmic variance) map."""
import sys, os, json, numpy as np, pandas as pd, matplotlib
matplotlib.use('Agg'); import matplotlib.pyplot as plt
from astropy.io import fits
from scipy import ndimage as nd
from scipy.sparse.csgraph import connected_components
from scipy.sparse import coo_matrix
from scipy.spatial import cKDTree
plt.rcParams.update({'font.family': 'serif', 'mathtext.fontset': 'dejavuserif'})
V2, DEF, EXD, FIG = sys.argv[1:5]; os.makedirs(FIG, exist_ok=True)
T = fits.getdata(f'{EXD}/exptime_filter_F158_n213_bin8.fits').astype(float) / 3600.
T = np.nan_to_num(T)
BINS = [(0, 0.25), (0.25, 0.5), (0.5, 2), (2, 8), (8, 40)]
LAB = [f'{a:g}–{b:g} h' for a, b in BINS]
COLS = ['#4c72b0', '#55a868', '#c44e52', '#8172b2', '#dd8452']
pixa = (8 * 0.11 / 3600) ** 2
cov = T > 0
# interior = bin8 pixel whose 31x31 neighbourhood (27") is all covered AND in the same depth zone
zone = np.full(T.shape, -1)
for i, (a, b) in enumerate(BINS):
    zone[(T >= a) & (T < b) & cov] = i
inter = np.zeros_like(cov)
for i in range(len(BINS)):
    inter |= nd.binary_erosion(zone == i, np.ones((31, 31)))
inter_any = nd.binary_erosion(cov, np.ones((31, 31)))
print('area per zone (all / covered-interior / same-zone interior), deg²:')
AREA = {}
for i in range(len(BINS)):
    AREA[i] = dict(all=(zone == i).sum() * pixa, cint=((zone == i) & inter_any).sum() * pixa, zint=((zone == i) & inter).sum() * pixa)
    print(LAB[i], {k: round(v, 3) for k, v in AREA[i].items()})


def load(p, cols):
    c = pd.read_parquet(p, columns=cols)
    iy = np.clip((c.y_mosaic // 8).astype(int), 0, T.shape[0] - 1); ix = np.clip((c.x_mosaic // 8).astype(int), 0, T.shape[1] - 1)
    c['zone'] = zone[iy, ix]; c['cint'] = inter_any[iy, ix]; c['zint'] = inter[iy, ix]; c['ix'] = ix; c['iy'] = iy
    return c


base = ['x_mosaic', 'y_mosaic', 'mag_f158_best', 'mag_f158_r5', 'mag_f158_auto', 'mag_f158_det', 'mag_f158_ap3', 'flag', 'det_class']
v = load(V2, base + ['class_v2', 'streak', 'n_nbr_10px', 'new_vs_default', 'conf_other', 'ad_size', 'flux_f158_kron', 'nexp_f158'])
d = load(DEF, base)
print(len(v), 'v2 sources;', len(d), 'default sources')
R = {}


def dens(c, mcol, sel=None, area='all', lo=22, hi=25):
    s = c if sel is None else c[sel]
    s = s[(s[mcol] >= lo) & (s[mcol] < hi)]
    if area != 'all':
        s = s[s[area]]
    out = []
    for i in range(len(BINS)):
        out.append((s.zone == i).sum() / AREA[i][area])
    return np.array(out)


def ratio(x):                   # deep (2-8, 8-40) mean over shallow (0-0.25, 0.25-0.5) mean
    return (x[3] + x[4]) / (x[0] + x[1])


tests = {
    'v2 mag_best, flag&5==0 (as counts plot)': dens(v, 'mag_f158_best', (v.flag & 5) == 0),
    'v2 mag_best, all sources': dens(v, 'mag_f158_best'),
    'v2 mag_r5 (0.55" ap, no corr), all': dens(v, 'mag_f158_r5'),
    'v2 mag_det (roman-phot), all': dens(v, 'mag_f158_det'),
    'v2 mag_best, galaxies only': dens(v, 'mag_f158_best', v.class_v2 == 'galaxy'),
    'v2 mag_best, stars only': dens(v, 'mag_f158_best', v.class_v2 == 'star'),
    'v2 mag_best, no streak, flag==0': dens(v, 'mag_f158_best', (v.flag == 0) & ~v.streak.fillna(False).astype(bool)),
    'v2 mag_best, covered interior': dens(v, 'mag_f158_best', None, 'cint'),
    'v2 mag_best, same-zone interior': dens(v, 'mag_f158_best', None, 'zint'),
    'default (5σ) mag_best, all': dens(d, 'mag_f158_best'),
    'default (5σ) mag_r5, all': dens(d, 'mag_f158_r5'),
    'default (5σ) mag_r5, same-zone interior': dens(d, 'mag_f158_r5', None, 'zint'),
    'v2 mag_r5, 20-22': dens(v, 'mag_f158_r5', None, 'all', 20, 22),
    'v2 mag_r5, 18-20': dens(v, 'mag_f158_r5', None, 'all', 18, 20),
}
# deblending: friends-of-friends groups, link 1" (9 px); group magnitude = total flux of members (r5 aperture)
for name, c in (('v2', v), ('default', d)):
    xy = c[['x_mosaic', 'y_mosaic']].values
    pr = cKDTree(xy).query_pairs(9.0, output_type='ndarray')
    G = coo_matrix((np.ones(len(pr)), (pr[:, 0], pr[:, 1])), shape=(len(c), len(c)))
    _, lab = connected_components(G, directed=False)
    f = 10 ** (-0.4 * (c.mag_f158_r5.values - 23.9)); f = np.nan_to_num(f)
    g = pd.DataFrame(dict(lab=lab, f=f, zone=c.zone.values, n=1)).groupby('lab').agg(f=('f', 'sum'), zone=('zone', 'first'), n=('n', 'sum'))
    g['mag'] = 23.9 - 2.5 * np.log10(np.maximum(g.f, 1e-9)); g['all'] = True
    tests[f'{name} FoF 1" groups, summed r5 flux'] = dens(g, 'mag')
    c['grp_n'] = g.n.values[lab]
    print(name, 'mean members per group, 22-25 (by zone):',
          [round(c[(c.zone == i) & c.mag_f158_r5.between(22, 25)].grp_n.mean(), 3) for i in range(5)])
tab = pd.DataFrame({k: list(x) + [ratio(x)] for k, x in tests.items()}, index=LAB + ['deep/shallow']).T
pd.set_option('display.width', 250); print(tab.round(2).to_string())
tab.to_csv(f'{FIG}/excess_tests.csv')

# Kron (corrected) - fixed aperture vs depth, galaxies, at fixed r5 magnitude
kk = []
for i in range(5):
    s = v[(v.zone == i) & (v.class_v2 == 'galaxy') & v.mag_f158_r5.between(22.5, 24.5) & np.isfinite(v.mag_f158_auto)]
    kk.append(dict(zone=LAB[i], n=len(s), auto_minus_r5=np.median(s.mag_f158_auto - s.mag_f158_r5),
                   frac_kron=np.mean(np.isfinite(s.flux_f158_kron)), nnbr=s.n_nbr_10px.mean(), new=s.new_vs_default.mean()))
kk = pd.DataFrame(kk); print(kk.round(3).to_string()); kk.to_csv(f'{FIG}/kron_vs_depth.csv', index=False)

# spatial: density of 22-25 (r5) sources on 0.05 deg cells, with zones; and per-zone cell scatter
s = v[v.mag_f158_r5.between(22, 25) & v.cint]
cell = 64                       # bin8 px -> 64*8*0.11" = 56" cells
H, _, _ = np.histogram2d(s.iy, s.ix, bins=[np.arange(0, T.shape[0] + cell, cell), np.arange(0, T.shape[1] + cell, cell)])
A = nd.sum_labels(inter_any.astype(float), (np.arange(T.shape[0])[:, None] // cell) * 10000 + np.arange(T.shape[1])[None, :] // cell,
                  index=(np.arange(H.shape[0])[:, None] * 10000 + np.arange(H.shape[1])[None, :]).ravel()).reshape(H.shape) * pixa
Tc = nd.median(T, (np.arange(T.shape[0])[:, None] // cell) * 10000 + np.arange(T.shape[1])[None, :] // cell,
               index=(np.arange(H.shape[0])[:, None] * 10000 + np.arange(H.shape[1])[None, :]).ravel()).reshape(H.shape)
full = A > 0.8 * (cell * 8 * 0.11 / 3600) ** 2
D = np.where(full, H / np.maximum(A, 1e-9), np.nan)
cz = pd.DataFrame(dict(D=D[full], T=Tc[full]))
cz['zone'] = pd.cut(cz['T'], [b[0] for b in BINS] + [40], labels=LAB, right=False)
st = cz.groupby('zone', observed=True).D.agg(['median', 'std', 'size']); st['poisson_frac'] = 1 / np.sqrt(st['median'] * (cell * 8 * 0.11 / 3600) ** 2)
st['std_frac'] = st['std'] / st['median']; print(st.round(3).to_string()); st.to_csv(f'{FIG}/cell_scatter.csv')

fig, ax = plt.subplots(1, 3, figsize=(16, 5))
im = ax[0].imshow(D, origin='lower', cmap='viridis', vmin=np.nanpercentile(D, 2), vmax=np.nanpercentile(D, 98))
ax[0].contour(Tc, levels=[0.25, 0.5, 2, 8], colors='w', linewidths=.6)
plt.colorbar(im, ax=ax[0], label='N(22 < F158$_{0.55″}$ < 25) per deg²')
ax[0].set(title='(a) density of 22–25 sources, 56″ cells; white: depth zones', xticks=[], yticks=[])
ax[1].scatter(cz['T'], cz.D, s=3, c='k', alpha=.3)
med = cz.groupby('zone', observed=True)[['T', 'D']].median(); ax[1].plot(med['T'], med.D, 'ro-')
ax[1].set(xscale='log', xlabel='F158 integration time (h)', ylabel='N per deg²', title='(b) cell density vs depth')
ax[1].grid(alpha=.3, lw=.4, which='both')
show = ['v2 mag_best, all sources', 'v2 mag_r5 (0.55" ap, no corr), all', 'v2 mag_best, same-zone interior',
        'default (5σ) mag_r5, all', 'v2 FoF 1" groups, summed r5 flux', 'v2 mag_r5, 20-22', 'v2 mag_best, stars only']
for k, mk in zip(show, 'osD^v<>'):
    x = np.array(tests[k]); ax[2].plot(range(5), x / x[0], mk + '-', label=k, ms=4)
ax[2].axhline(1, c='k', lw=.5); ax[2].set_xticks(range(5), LAB, fontsize=8)
ax[2].set(ylabel='density / density in 0–0.25 h', title='(c) 22–25 mag density relative to the shallowest zone')
ax[2].legend(fontsize=6.5, frameon=False); ax[2].grid(alpha=.3, lw=.4)
fig.tight_layout(); fig.savefig(f'{FIG}/deep_excess.png', dpi=150); plt.close(fig)
json.dump({k: {kk_: round(vv, 4) for kk_, vv in d_.items()} for k, d_ in AREA.items()}, open(f'{FIG}/areas.json', 'w'), indent=1)
print('done', FIG)
