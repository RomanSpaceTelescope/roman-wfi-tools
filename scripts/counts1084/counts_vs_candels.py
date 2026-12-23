"""1084 F158 galaxy counts (completeness-corrected, per depth zone) vs CANDELS HST/WFC3 F160W counts (GOODS-S, UDS).
Ours: v2 catalogue, class galaxy + compact, no streaks, mag_f158_best; each zone divided by the SHAPE of its injected-galaxy
compleseness C(m)/C_plateau (the plateau = area under bright light, not restored, as in CANDELS), used where C > 0.5; zones
combined with inverse-variance weights. CANDELS: Guo+2013 (GOODS-S, 173 arcmin²) and Galametz+2013 (UDS, 201.7 arcmin²)
F160W total fluxes (µJy), photometry flag 0, stars (CLASS_STAR > 0.9 and F160W < 24) removed, used to F160W 26 (GOODS-S)
and 25.5 (UDS), where those catalogues are > 90 % complete.
Usage: python counts_vs_candels.py V2_CAT COMPL_TABLE EXPTIME_DIR CANDELS_DIR FIGDIR"""
import sys, os, numpy as np, pandas as pd, matplotlib
matplotlib.use('Agg'); import matplotlib.pyplot as plt
from astropy.io import fits
from astropy.table import Table
plt.rcParams.update({'font.family': 'serif', 'mathtext.fontset': 'dejavuserif'})
V2, CT, EXD, CD, FIG = sys.argv[1:6]; os.makedirs(FIG, exist_ok=True)
T = np.nan_to_num(fits.getdata(f'{EXD}/exptime_filter_F158_n213_bin8.fits').astype(float)) / 3600.
pixa = (8 * 0.11 / 3600) ** 2
c = pd.read_parquet(V2, columns=['x_mosaic', 'y_mosaic', 'class_v2', 'mag_f158_best', 'streak'])
c = c[c.class_v2.isin(['galaxy', 'compact']) & ~c.streak.fillna(False).astype(bool) & np.isfinite(c.mag_f158_best)]
c['t_h'] = T[np.clip((c.y_mosaic // 8).astype(int), 0, T.shape[0] - 1), np.clip((c.x_mosaic // 8).astype(int), 0, T.shape[1] - 1)]
ct = pd.read_csv(CT); ct = ct[ct.kind == 'galaxy']
logi = lambda m, c0, m50, w: c0 / (1 + np.exp((m - m50) / w))
mb = np.arange(17, 30.01, 0.5); mc = mb[:-1] + 0.25
Z = []
for r in ct.itertuples():
    area = ((T >= r.t_lo) & (T < r.t_hi) & (T > 0)).sum() * pixa
    n, _ = np.histogram(c.mag_f158_best[(c.t_h >= r.t_lo) & (c.t_h < r.t_hi) & (c.t_h > 0)], mb)
    C = logi(mc, r.c_max, r.m50, r.width)
    Z.append(dict(lab=f'{r.t_lo:g}–{r.t_hi:g} h', area=area, n=n, C=C, d=n / area / 0.5 / (C / r.c_max), e=np.sqrt(np.maximum(n, 1)) / area / 0.5 / (C / r.c_max)))   # shape only: area under bright light not restored (as CANDELS)
ok = np.array([z['C'] > 0.5 for z in Z])
D = np.array([z['d'] for z in Z]); E = np.array([z['e'] for z in Z])
wgt = np.where(ok, 1 / E ** 2, 0)
comb = (D * wgt).sum(0) / np.maximum(wgt.sum(0), 1e-30); comb_e = 1 / np.sqrt(np.maximum(wgt.sum(0), 1e-30))
comb[wgt.sum(0) == 0] = np.nan
# zone-to-zone scatter as a systematic: std of zones with C > 0.5
zs = np.array([np.nanstd(np.where(ok[:, k], D[:, k], np.nan)) if ok[:, k].sum() > 1 else np.nan for k in range(len(mc))])
our = pd.DataFrame(dict(m=mc, N_per_deg2_per_mag=comb, err_stat=comb_e, zone_std=zs, n_zones=ok.sum(0)))

ref = {}
for fld, fcol, flag, area, mlim in (('goodss', 'WFC3_F160W_FLUX', 'FLAGS', 173.0, 26.0), ('uds', 'Flux_F160W_hst', 'Flag', 201.7, 25.5)):
    t = Table.read(f'{CD}/hlsp_candels_hst_wfc3_{fld}-tot-multiband_f160w_v1_cat.fits').to_pandas()
    m = 23.9 - 2.5 * np.log10(t[fcol].clip(lower=1e-6))
    star = (t.CLASS_STAR > 0.9) & (m < 24)
    s = m[(t[flag] == 0) & ~star & (t[fcol] > 0)]
    n, _ = np.histogram(s, mb); a = area / 3600.
    ref[fld] = pd.DataFrame(dict(m=mc, d=n / a / 0.5, e=np.sqrt(np.maximum(n, 1)) / a / 0.5, use=mc + 0.25 <= mlim))
    print(fld, len(t), 'sources,', int(star.sum()), 'stars removed; median flux (µJy) of 22-23 mag:', np.median(t[fcol][(m > 22) & (m < 23)]))
tab = our.copy()
for k, r in ref.items():
    tab[f'{k}'] = np.where(r.use, r.d, np.nan); tab[f'{k}_err'] = np.where(r.use, r.e, np.nan)
tab['ours_over_candels'] = tab.N_per_deg2_per_mag / np.nanmean(tab[['goodss', 'uds']].values, 1)
pd.set_option('display.width', 200); print(tab[(tab.m > 18) & (tab.m < 29)].round(3).to_string())
tab.to_csv(f'{FIG}/counts_vs_candels.csv', index=False)
for z in Z:
    print(z['lab'], f"{z['area']:.3f} deg²")

fig, ax = plt.subplots(2, 1, figsize=(6.5, 7), sharex=True, gridspec_kw=dict(height_ratios=[3, 1.3]))
a = ax[0]
for z, col in zip(Z, ['#4c72b0', '#55a868', '#c44e52', '#8172b2', '#dd8452']):
    g = z['C'] > 0.5
    a.plot(mc[g], z['d'][g], '-', c=col, lw=.8, alpha=.8, label=f"{z['lab']} ({z['area']:.2f} deg²)")
g = np.isfinite(comb)
a.errorbar(mc[g], comb[g], np.hypot(comb_e[g], np.nan_to_num(zs[g])), fmt='ko', ms=4, label='PID 1084 F158, combined')
for (k, r), mk, lab in zip(ref.items(), ('s', 'D'), ('CANDELS GOODS-S F160W', 'CANDELS UDS F160W')):
    u = r.use
    a.errorbar(r.m[u], r.d[u], r.e[u], fmt=mk, mfc='none', c='C1' if k == 'goodss' else 'C2', ms=5, label=lab)
a.set(yscale='log', ylabel=r'galaxies deg$^{-2}$ mag$^{-1}$', xlim=(17.5, 29.5), ylim=(30, 1e6))
a.legend(fontsize=7, frameon=False, loc='upper left'); a.grid(alpha=.3, lw=.4)
b = ax[1]
for k, mk in (('goodss', 's'), ('uds', 'D')):
    b.plot(tab.m, tab.N_per_deg2_per_mag / tab[k], mk, mfc='none', c='C1' if k == 'goodss' else 'C2', label=f'1084 / {k}')
b.axhline(1, c='k', lw=.5); b.set(ylim=(0.5, 1.6), xlabel='F158 or F160W total magnitude (AB)', ylabel='ratio')
b.legend(fontsize=7, frameon=False); b.grid(alpha=.3, lw=.4)
fig.tight_layout(); fig.savefig(f'{FIG}/counts_vs_candels.png', dpi=150); fig.savefig(f'{FIG}/counts_vs_candels.pdf'); plt.close(fig)

# ---- variants, to find where a difference to CANDELS comes from (ratio to the mean of GOODS-S and UDS, 21-25 mag)
DEF = sys.argv[6] if len(sys.argv) > 6 else None
cand = np.nanmean(tab[['goodss', 'uds']].values, 1)
def variant(cat, mcol, corr):
    out = []
    for z, r in zip(Z, ct.itertuples()):
        s = cat[(cat.t_h >= r.t_lo) & (cat.t_h < r.t_hi) & (cat.t_h > 0)]
        n, _ = np.histogram(s[mcol], mb); C = logi(mc, r.c_max, r.m50, r.width)
        div = {'none': np.ones_like(C), 'full': C, 'shape': C / r.c_max}[corr]
        out.append(np.where(C > 0.5, n / z['area'] / 0.5 / div, np.nan))
    out = np.array(out); return np.nanmedian(out, 0)
from scipy.spatial import cKDTree
from scipy.sparse import coo_matrix
from scipy.sparse.csgraph import connected_components
xy = c[['x_mosaic', 'y_mosaic']].values; pr = cKDTree(xy).query_pairs(9.0, output_type='ndarray')
_, lab = connected_components(coo_matrix((np.ones(len(pr)), (pr[:, 0], pr[:, 1])), shape=(len(c), len(c))), directed=False)
fl = 10 ** (-0.4 * (c.mag_f158_best.values - 23.9))
g = pd.DataFrame(dict(lab=lab, f=fl, t_h=c.t_h.values)).groupby('lab').agg(f=('f', 'sum'), t_h=('t_h', 'first'))
g['mag'] = 23.9 - 2.5 * np.log10(g.f)
V = {'v2, ÷ full C (plotted)': variant(c, 'mag_f158_best', 'full'),
     'v2, ÷ C/plateau (area loss not corrected, like CANDELS)': variant(c, 'mag_f158_best', 'shape'),
     'v2, raw': variant(c, 'mag_f158_best', 'none'),
     'v2 FoF 1" groups, ÷ C/plateau': variant(g, 'mag', 'shape'),
     'v2, mag + 0.115 (no Kron corr), ÷ C/plateau': variant(c.assign(mm=c.mag_f158_best + 0.115), 'mm', 'shape')}
if DEF:
    d = pd.read_parquet(DEF, columns=['x_mosaic', 'y_mosaic', 'det_class', 'mag_f158_best', 'star'])
    d = d[(d.det_class != 'bright_star') & ~d.star.fillna(False).astype(bool) & np.isfinite(d.mag_f158_best)]
    d['t_h'] = T[np.clip((d.y_mosaic // 8).astype(int), 0, T.shape[0] - 1), np.clip((d.x_mosaic // 8).astype(int), 0, T.shape[1] - 1)]
    V['5σ default catalogue, raw (bright end only)'] = variant(d, 'mag_f158_best', 'none')
vt = pd.DataFrame({k: v / cand for k, v in V.items()}, index=mc).loc[20.75:25.25]
print(vt.round(3).to_string()); vt.to_csv(f'{FIG}/counts_vs_candels_variants.csv')
print('median 21-24:', vt.loc[21:24].median().round(3).to_dict())
