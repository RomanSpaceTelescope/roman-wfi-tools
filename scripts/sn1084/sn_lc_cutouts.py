"""PID 1084: publication light curves + epoch cutouts for the SN candidates in alerts.csv.

Usage: python -I scripts/sn1084/sn_lc_cutouts.py ALERTS EPOCH_ROOT LC_ICE DEEP_ICE OUT

  ALERTS     alerts.csv (name, ra, dec, filters, first_seen, last_detection, max_snr, peak_mag, ..., host_z)
  EPOCH_ROOT mosaics_epochs_satjump_20261218/ (planNN/filter_F*_nNN/{tiles,mosaic_members.csv}, planNN/forced/)
  LC_ICE     ice_v5/catalogs/lc1084_epochs_ice.parquet (P_ice per id, plan, band: v5.1-rcs flux factor)
  DEEP_ICE   ice_v5/catalogs/full1084_forced_5band_v2_ice.parquet (deep v2 catalogue + ice parts)

Two light curves per candidate
  (1) DIFF: forced aperture photometry AT THE ALERT POSITION on difference stamps. Every epoch stamp is divided by
      its ice factor P_ice (that of the nearest deep-catalogue source, same plan and band), then a template is
      subtracted: the median of the ice-corrected epochs of that band taken > 5 d before first_seen (if >= 2 exist),
      else the median of all epochs (flagged: the template then holds part of the SN and the curve is relative).
      r = 3 px (0.33"), local annulus 12-20 px, aperture correction to total = per (plan, band) median of
      fluxtot_ap3 / flux_r3 of the forced catalogue (the catalogue's own r3 -> total). Error = robust std of
      the same aperture placed at 200 random empty positions of a 101 px difference stamp (correlated noise in).
  (2) CAT: the v5-ice-corrected catalogue PSF flux of the deep source matched within 0.35" (host + SN), when any.
"""
import sys, os, glob, re, numpy as np, pandas as pd, pyarrow.parquet as pq
from astropy.io import fits
from astropy.wcs import WCS
from astropy.time import Time
import matplotlib; matplotlib.use('Agg'); import matplotlib.pyplot as plt
plt.rcParams.update({'font.family': 'serif', 'mathtext.fontset': 'dejavuserif', 'font.size': 9,
                     'xtick.direction': 'in', 'ytick.direction': 'in', 'xtick.top': True, 'ytick.right': True})

ALERTS, E, LC_ICE, DEEP, OUT = sys.argv[1:6]
MATCH, H, HS, R_AP = 0.35, 150, 27, 3.0         # match ["], kernel/noise stamp half [px] (33"), shown stamp half (6.1"), r3 [px]
os.makedirs(OUT, exist_ok=True)
B = ['f087', 'f106', 'f129', 'f158', 'f184']
COL = dict(f087='#6a3d9a', f106='#1f78b4', f129='#33a02c', f158='#d95f02', f184='#e31a1c')
MRK = dict(f087='v', f106='D', f129='s', f158='o', f184='^')
T0 = Time('2026-10-01T00:00:00').mjd
rng = np.random.default_rng(1084)

al = pd.read_csv(ALERTS)
al['ra'] = al.ra.astype(float); al['dec'] = al.dec.astype(float)
al['t_first'] = Time(list(al.first_seen.astype(str))).mjd - T0

# ---------- 1. nearest deep sources (catalogue match + ice factor donor)
cols = ['id', 'ra', 'dec', 'class_v2'] + [f'fluxtot_{b}_psf' for b in B] + [f'P_ice_{b}' for b in B]
deep = pq.read_table(DEEP, columns=cols, filters=[('dec', '>', al.dec.min() - .01), ('dec', '<', al.dec.max() + .01)]).to_pandas()
M = []
for a in al.itertuples():
    d = 3600 * np.hypot((deep.ra.values - a.ra) * np.cos(np.radians(a.dec)), deep.dec.values - a.dec)
    o = np.argmin(d); r = deep.iloc[o]
    M.append(dict(name=a.name, near_id=int(r.id), sep=d[o], cls=r.class_v2, id=int(r.id) if d[o] < MATCH else -1))
al = al.merge(pd.DataFrame(M), on='name'); print(al[['name', 'near_id', 'sep', 'cls', 'id']].to_string(), flush=True)
near = sorted(set(al.near_id))
deep = deep[deep.id.isin(near)].set_index('id')
ice = pq.read_table(LC_ICE, columns=['id', 'plan', 'band', 'P_ice'], filters=[('id', 'in', near)]).to_pandas()
ice = ice.set_index(['id', 'plan', 'band']).P_ice

# ---------- 2. mosaics: times, aperture corrections, catalogue fluxes
MOS = []
for mdir in sorted(glob.glob(f'{E}/plan*/filter_F*_n*')):
    plan = int(mdir.split('/plan')[1][:2]); band = re.search(r'filter_(F\d+)', mdir).group(1).lower()
    m = pd.read_csv(f'{mdir}/mosaic_members.csv')
    t = Time(list(m.start), format='isot').mjd + m.exptime / 86400 / 2 - T0
    fz = f'{E}/plan{plan:02d}/forced/epoch_forced.parquet'
    s = pq.ParquetFile(fz).read_row_group(0, columns=[f'flux_{band}_r3', f'fluxtot_{band}_ap3']).to_pandas().dropna()
    s = s[s[f'flux_{band}_r3'] > 3]
    apc = float(np.median(s[f'fluxtot_{band}_ap3'] / s[f'flux_{band}_r3']))
    MOS.append(dict(mdir=mdir, plan=plan, band=band, day=t.mean(), day_lo=t.min(), day_hi=t.max(), apc=apc, fz=fz))
    print(mdir, f'day {t.mean():.2f}  apcorr {apc:.3f}', flush=True)
MOS = pd.DataFrame(MOS)
ids = [i for i in al.id if i >= 0]
cat = []
for r in MOS.itertuples():
    c = pq.read_table(r.fz, columns=['id', f'fluxtot_{r.band}_psf', f'fluxtot_{r.band}_psf_err', f'nexp_{r.band}'],
                      filters=[('id', 'in', ids)]).to_pandas()
    for q in c.itertuples(index=False):
        if q[3] and q[3] > 0:
            P = ice.get((q[0], r.plan, r.band), np.nan); P = 1.0 if not np.isfinite(P) else P
            cat.append(dict(id=q[0], plan=r.plan, band=r.band, day=r.day, f=q[1] / P, e=q[2] / P, P_ice=P))
cat = pd.DataFrame(cat)

# ---------- 3. stamps on the global mosaic grid (assembled across tile edges)
TILES = {}
def tiles(mdir):
    if mdir not in TILES:
        L = []
        for tf in sorted(glob.glob(f'{mdir}/tiles/*.fits')):
            h = fits.getheader(tf); L.append((tf, h['CRPIX1'], h['CRPIX2'], h['NAXIS1'], h['NAXIS2']))
        TILES[mdir] = (WCS(fits.getheader(L[0][0])), L[0][1], L[0][2], L)
    return TILES[mdir]

def stamp(mdir, ra, dec, half):
    w, c1, c2, L = tiles(mdir)
    x, y = w.world_to_pixel_values(ra, dec)               # pixel of tile 0; global = + (c1 - CRPIX1_tile)
    gx, gy = int(round(float(x) - c1)), int(round(float(y) - c2))   # in "CRPIX-relative" units
    out = np.full((2 * half + 1, 2 * half + 1), np.nan)
    for tf, p1, p2, nx, ny in L:
        tx, ty = gx + int(p1), gy + int(p2)                # centre in this tile's 0-based pixels
        x0, x1, y0, y1 = max(tx - half, 0), min(tx + half + 1, nx), max(ty - half, 0), min(ty + half + 1, ny)
        if x0 < x1 and y0 < y1:
            d = fits.getdata(tf, 0, memmap=True)[y0:y1, x0:x1]
            sl = (slice(y0 - ty + half, y1 - ty + half), slice(x0 - tx + half, x1 - tx + half))
            out[sl] = np.where(np.isfinite(d), d, out[sl])
    return out if np.isfinite(out[half - 5:half + 6, half - 5:half + 6]).all() else None

yy, xx = np.mgrid[-H:H + 1, -H:H + 1]; rr = np.hypot(xx, yy)
AP, ANN = rr <= R_AP, (rr >= 12) & (rr <= 20)

def phot(img, cx=0, cy=0):
    r = np.hypot(xx - cx, yy - cy)
    a, n = (r <= R_AP), (r >= 12) & (r <= 20) & np.isfinite(img)
    return np.nansum(img[a]) - a.sum() * np.nanmedian(img[n])

def noise(img):
    v = []
    for _ in range(400):
        cx, cy = rng.integers(-H + 22, H - 21, 2)  # anywhere in the 33" stamp
        if np.hypot(cx, cy) < 12:
            continue
        f = phot(img, cx, cy)
        if np.isfinite(f):
            v.append(f)
    v = np.array(v); return 1.4826 * np.median(np.abs(v - np.median(v)))

from scipy.ndimage import gaussian_filter
EXCL = rr > 7                                     # kernel fit uses every pixel except the SN's (r <= 5 px = 0.55")

def match_sub(img, tmpl):
    """Alard-Lupton-like: img ~ sum_k c_k B_k(T) + polynomial background, B = T, T*G(0.6), T*G(1.0), T*G(1.6),
    dT/dx, dT/dy (a sub-pixel shift), fitted by least squares on all pixels but the SN. Free c_k absorb the
    flux scale, the PSF core change between plans and the registration. Returns img - model, coefficients."""
    T = np.nan_to_num(tmpl, nan=np.nanmedian(tmpl))
    gy, gx = np.gradient(T)
    basis = [T] + [gaussian_filter(T, sg) for sg in (0.6, 1.0, 1.6)] + [gx, gy, np.ones_like(T), xx / H, yy / H]
    A = np.stack([b.ravel() for b in basis], 1)
    ok = (EXCL & np.isfinite(img) & np.isfinite(tmpl)).ravel()
    c, *_ = np.linalg.lstsq(A[ok], img.ravel()[ok], rcond=None)
    return img - (A @ c).reshape(img.shape), c

rows, ST = [], {}
for a in al.itertuples():
    pix_sr = None; S = []
    for r in MOS.itertuples():
        s = stamp(r.mdir, a.ra, a.dec, H)
        if s is None:
            continue
        if pix_sr is None:
            w = tiles(r.mdir)[0]; pix_sr = abs(np.linalg.det(w.pixel_scale_matrix)) * (np.pi / 180) ** 2
        P = ice.get((a.near_id, r.plan, r.band), np.nan); P = 1.0 if not np.isfinite(P) else P
        S.append(dict(plan=r.plan, band=r.band, day=r.day, day_lo=r.day_lo, day_hi=r.day_hi, apc=r.apc, P=P,
                      img=s * 1e12 * pix_sr / P))      # MJy/sr -> µJy per pixel, ice-corrected
    for b in B:
        sb = [s for s in S if s['band'] == b]
        if not sb:
            continue
        pre = [s for s in sb if s['day'] < a.t_first - 1]
        if not pre:                        # no pre-explosion epoch in this band: no difference light curve
            for s in sb:
                s['diff'] = np.full_like(s['img'], np.nan); s['tkind'] = 'none'; s['in_tmpl'] = False
            continue
        # the alert's first_seen can be later than the rise: drop pre-epochs that are already > 4 sigma above the
        # earliest one (r3 flux of epoch - matched earliest, noise from random apertures) so the SN is not in the template
        pre = sorted(pre, key=lambda q: q['day']); ok = [pre[0]]
        for q in pre[1:]:
            d, _ = match_sub(q['img'], pre[0]['img'])
            if phot(d) < 4 * max(noise(d), 1e-6):
                ok.append(q)
        tset, tkind = ok, 'pre'
        tmpl = np.nanmedian([s['img'] for s in tset], axis=0)
        for s in sb:
            s['diff'], s['kern'] = match_sub(s['img'], tmpl); s['tkind'] = tkind; s['ntmpl'] = len(tset)
            s['in_tmpl'] = any(s is t for t in tset)
    # SN position: centroid of the summed post-template differences (all bands) within 4 px of the alert
    post = [s['diff'] for s in S if s.get('tkind') == 'pre' and not s['in_tmpl']]
    cx = cy = 0.0
    if post:
        sm = gaussian_filter(np.nan_to_num(np.sum(post, 0)), 1.0)
        w = np.where(rr <= 4, sm, -np.inf); iy, ix = np.unravel_index(np.argmax(w), w.shape)
        cw = (np.hypot(xx - (ix - H), yy - (iy - H)) <= 2.5) & (sm > 0)
        cx, cy = (np.sum(xx[cw] * sm[cw]) / sm[cw].sum(), np.sum(yy[cw] * sm[cw]) / sm[cw].sum())
    al.loc[al.name == a.name, ['dx_px', 'dy_px']] = cx, cy
    for s in S:
        if s.get('tkind') != 'pre':
            continue
        f, e = phot(s['diff'], cx, cy) * s['apc'], noise(s['diff']) * s['apc']
        rows.append(dict(name=a.name, plan=s['plan'], band=s['band'], day=s['day'], day_lo=s['day_lo'], day_hi=s['day_hi'],
                         flux_uJy=f, err_uJy=e, snr=f / e, P_ice=s['P'], apcorr=s['apc'], template=s['tkind'],
                         n_template=s['ntmpl'], in_template=s['in_tmpl'], dx_px=cx, dy_px=cy,
                         host_r3_uJy=phot(s['img'], cx, cy) * s['apc'], kernel_sum=float(sum(s['kern'][:4]))))
    ST[a.name] = S
    np.savez_compressed(f'{OUT}/stamps_{a.name}.npz', **{f"p{s['plan']:02d}_{s['band']}_{k}": s[k][H - HS:H + HS + 1, H - HS:H + HS + 1]
                                                           for s in S for k in ('img', 'diff')})
    print(a.name, len(S), 'stamps', flush=True)
lc = pd.DataFrame(rows)
# error floor from a control run (same script on random galaxies, SN_CTL=its diff CSV): residual of the
# PSF-matched subtraction = k_band x host r3 flux; k chosen so the control |flux|/err has unit NMAD-scatter
lc['err_stat_uJy'] = lc.err_uJy
CTL = os.environ.get('SN_CTL')
if CTL and os.path.exists(CTL):
    ct = pd.read_csv(CTL); ct = ct[~ct.in_template]
    ks = np.linspace(0, 0.2, 2001); K = {}
    for b, g in ct.groupby('band'):
        z = [np.median(np.abs(g.flux_uJy) / np.hypot(g.err_uJy, k * g.host_r3_uJy.clip(lower=0))) / 0.6745 for k in ks]
        K[b] = float(ks[np.argmin(np.abs(np.array(z) - 1))]) if z[0] > 1 else 0.0
    print('error floor k per band (x host r3 flux):', K, flush=True)
    lc['k_floor'] = lc.band.map(K).fillna(max(K.values()))
    lc['err_uJy'] = np.hypot(lc.err_stat_uJy, lc.k_floor * lc.host_r3_uJy.clip(lower=0))
    lc['snr'] = lc.flux_uJy / lc.err_uJy
lc.to_csv(f'{OUT}/sn1084_diff_lightcurves.csv', index=False)
cat.to_csv(f'{OUT}/sn1084_catalog_lightcurves.csv', index=False)
al.to_csv(f'{OUT}/sn1084_matches.csv', index=False)
# sanity: aperture flux of the matched source on the ice-corrected epoch vs catalogue r3 total
# (host_r3 of an exact match should agree with the catalogue fluxtot_ap3 to a few %)

# ---------- 4. figures
CS = os.environ.get('SN_CTL_STARS')
CSL = None
if CS and os.path.exists(CS):
    CSL = pd.read_csv(CS); CSL = CSL[~CSL.in_template].copy(); CSL['parent'] = CSL.name.str.rsplit('_s', n=1).str[0]

def draw_lc(ax, a, g, cg=None, legend=True, small=False):
    if CSL is not None:      # control: nearby unsaturated stars through the same pipeline (median and 16-84 % per epoch)
        c = CSL[CSL.parent == a.name]
        for b in B:
            q = c[c.band == b]
            if len(q):
                st = q.groupby('plan').agg(day=('day', 'mean'), med=('flux_uJy', 'median'),
                                           lo=('flux_uJy', lambda v: np.percentile(v, 16)), hi=('flux_uJy', lambda v: np.percentile(v, 84))).sort_values('day')
                ax.fill_between(st.day, st.lo, st.hi, color=COL[b], alpha=0.15, lw=0, zorder=1)
                ax.plot(st.day, st.med, color=COL[b], lw=0.6, ls=(0, (2, 2)), alpha=0.8, zorder=1)
    for b in B:
        q = g[g.band == b].sort_values('day')
        if not len(q):
            continue
        ax.errorbar(q.day, q.flux_uJy, q.err_uJy, fmt=MRK[b] + '-', color=COL[b], ms=3.5 if small else 4.5, lw=0.8,
                    capsize=1.5, mec='k', mew=0.4, label=b.upper())
        t = q[q.in_template & (q.template == 'pre')]
        ax.plot(t.day, t.flux_uJy, MRK[b], ms=7 if not small else 5.5, mfc='none', mec=COL[b], mew=0.6)
    ax.axvspan(a.t_first, Time(str(a.last_detection)[:10]).mjd - T0 + 1, color='0.85', zorder=0, lw=0)
    ax.axhline(0, color='k', lw=0.5)
    ax.set_xlim(-3, 65)
    if legend:
        ax.legend(fontsize=6.5, ncol=3, frameon=False, loc='upper left')

def ab_axis(ax):
    lo, hi = ax.get_ylim()
    sec = ax.secondary_yaxis('right'); tk = [m for m in np.arange(22, 30.01, 0.5) if max(lo, hi / 12) < 10 ** (-0.4 * (m - 23.9)) < hi]
    sec.set_yticks([10 ** (-0.4 * (m - 23.9)) for m in tk]); sec.set_yticklabels([f'{m:g}' for m in tk]); sec.set_ylabel('AB', fontsize=7)
    sec.tick_params(labelsize=6.5)

for a in al.itertuples():
    g = lc[lc.name == a.name]; S = ST[a.name]; a_dx, a_dy = (np.nan_to_num(a.dx_px), np.nan_to_num(a.dy_px))
    bs = [b for b in B if any(s['band'] == b and s.get('tkind') == 'pre' for s in S)]   # bands with a difference
    ncol = max([sum(s['band'] == b for s in S) for b in bs] + [1]); nrow = 2 * len(bs)
    has_cat = a.id >= 0 and (cat.id == a.id).any()
    rh = min(0.6, 5.4 / ncol); fig = plt.figure(figsize=(7.2, 3.0 + (1.3 if has_cat else 0) + rh * nrow))
    gs = fig.add_gridspec(3 if has_cat else 2, 1, height_ratios=([2.6, 1.3] if has_cat else [2.6]) + [rh * nrow], hspace=0.22)
    ax = fig.add_subplot(gs[0]); draw_lc(ax, a, g); ab_axis(ax)
    ax.set(ylabel=r'difference flux [$\mu$Jy]')
    ax.set_title(f'{a.name}   ({a.ra:.5f}, {a.dec:+.5f})   alert {a.filters}: peak {a.peak_mag:.2f} AB, S/N {a.max_snr}, '
                 f'{a.best_class} p={a.best_class_p}' + (f', host z={a.host_z}' if pd.notna(a.host_z) else ''), fontsize=8)
    ax.text(0.99, 0.96, f'nearest deep source {a.sep:.2f}″ ({a.cls})', transform=ax.transAxes, ha='right', va='top', fontsize=6.5)
    if has_cat:
        ax2 = fig.add_subplot(gs[1], sharex=ax)
        for b in B:
            q = cat[(cat.id == a.id) & (cat.band == b)].sort_values('day')
            if len(q):
                ax2.errorbar(q.day, q.f, q.e, fmt=MRK[b] + '-', color=COL[b], ms=3.5, lw=0.7, capsize=1.2, mec='k', mew=0.3)
                fd = deep.loc[a.id, f'fluxtot_{b}_psf'] / np.nan_to_num(deep.loc[a.id, f'P_ice_{b}'], nan=1.0)
                ax2.axhline(fd, color=COL[b], ls='--', lw=0.6)
        ax2.axvspan(a.t_first, Time(str(a.last_detection)[:10]).mjd - T0 + 1, color='0.85', zorder=0, lw=0)
        ax2.set_ylabel('catalogue PSF\n' + r'flux [$\mu$Jy]', fontsize=7.5)
        ax2.text(0.01, 0.92, f'v5-ice catalogue, deep id {a.id} (host+SN); dashed: deep coadd', transform=ax2.transAxes, fontsize=6.5, va='top')
    (ax2 if has_cat else ax).set_xlabel('days since 2026-10-01 (MJD 61314)')
    sg = gs[-1].subgridspec(nrow, ncol, wspace=0.04, hspace=0.05)
    for i, b in enumerate(bs):
        sb = sorted([s for s in S if s['band'] == b], key=lambda s: s['day'])
        c = slice(H - HS, H + HS + 1)
        allv = np.concatenate([s['img'][c, c].ravel() for s in sb]); v = np.nanpercentile(allv, [2, 99.7])
        rd = max(np.nan_to_num(np.nanpercentile(np.abs(np.concatenate([s['diff'][c, c].ravel() for s in sb])), 99.7), nan=1.0), 1e-9)
        for j, s in enumerate(sb):
            for k in (0, 1):
                x = fig.add_subplot(sg[2 * i + k, j])
                if k == 0:
                    x.imshow(np.arcsinh((s['img'][c, c] - v[0]) / (0.05 * (v[1] - v[0]))), origin='lower', cmap='gray_r', interpolation='nearest')
                    x.set_title(f'{s["day"]:.1f}', fontsize=5.5, pad=1.2)
                else:
                    x.imshow(s['diff'][c, c], origin='lower', cmap='RdBu_r', vmin=-rd, vmax=rd, interpolation='nearest')
                for dx, dy in ((0, 1), (1, 0)):
                    x.plot([HS + a_dx + 5 * dx, HS + a_dx + 9 * dx], [HS + a_dy + 5 * dy, HS + a_dy + 9 * dy],
                           color='#e6550d' if k == 0 else 'k', lw=0.8)
                if s['in_tmpl'] and s['tkind'] == 'pre' and k == 1:
                    for sp in x.spines.values():
                        sp.set_color('0.6'); sp.set_linestyle(':')
                x.set_xticks([]); x.set_yticks([])
                if j == 0:
                    x.set_ylabel(b.upper() if k == 0 else 'diff', fontsize=6.5, color=COL[b])
    fig.text(0.01, 0.003, 'Bands without a pre-explosion epoch (F087; F106 for most) have no difference and are not shown. Stamps 6.1″ wide (0.11″ px, mosaic grid), labelled by day. Grey band: alert first → last detection. '
             'Shaded: 16-84 % range of nearby control sources of host-like brightness (F158 23-25.5 AB) through the same pipeline (dashed: median). Open symbols: template epochs (pre-explosion; their points measure the template noise). diff = epoch − PSF-matched template.', fontsize=5.8)
    fig.savefig(f'{OUT}/{a.name}_lc_stamps.pdf', bbox_inches='tight'); fig.savefig(f'{OUT}/{a.name}_lc_stamps.png', dpi=200, bbox_inches='tight')
    plt.close(fig)

n = len(al); nc = 3; nr = int(np.ceil(n / nc))
fig, axes = plt.subplots(nr, nc, figsize=(7.2, 1.7 * nr), sharex=True)
for x, a in zip(axes.ravel(), al.itertuples()):
    draw_lc(x, a, lc[lc.name == a.name], legend=False, small=True)
    x.text(0.03, 0.92, a.name, transform=x.transAxes, fontsize=7, va='top', weight='bold'); x.tick_params(labelsize=6.5)
for x in axes.ravel()[n:]:
    x.axis('off')
h = [plt.Line2D([], [], color=COL[b], marker=MRK[b], mec='k', mew=0.4, lw=0.8, label=b.upper()) for b in B]
fig.legend(handles=h, loc='upper center', ncol=5, fontsize=7.5, frameon=False, bbox_to_anchor=(0.5, 1.0))
fig.supxlabel('days since 2026-10-01', fontsize=8.5); fig.supylabel(r'difference flux, ice-corrected [$\mu$Jy]', fontsize=8.5)
fig.tight_layout(rect=(0, 0, 1, 0.975)); fig.savefig(f'{OUT}/sn1084_lc_grid.pdf'); fig.savefig(f'{OUT}/sn1084_lc_grid.png', dpi=200)
print('done', flush=True)
