"""Per-input residual offsets + tilts from a finished mosaic (step 2 of the 1089
background work, notes/bkg1089_ep9p1_largescale_2026-12-17.md).

On the bin-8 mosaic, binned to 32 native px (nanmedian, stars drop out), Helix masked:
    m(p) = P(X, Y) + sum_{i covers p} w_i (d_i + a_i u_i + b_i v_i) / sum w_i
P = degree-3 polynomial over the mosaic (the true smooth sky), d/a/b = residual offset
and tilt of input i (u, v in [-1, 1] across its own footprint). Gauge: mean d, a, b = 0.
Robust: 4 rounds of 3-sigma clipping.

usage: hand_offsets.py MOSAIC_ROOT OUTDIR [--mask-deg 0.2] [--deg 3]
writes OUTDIR/hand_offsets_<F>.csv, hand_resid_<F>.npz, figures in OUTDIR."""
import sys, os, argparse
import numpy as np, pandas as pd
from astropy.io import fits
from astropy.wcs import WCS
from matplotlib.path import Path
from scipy.sparse import coo_matrix, vstack, csr_matrix
from scipy.sparse.linalg import lsqr
import matplotlib; matplotlib.use('Agg')
import matplotlib.pyplot as plt
plt.rcParams['font.family'] = 'serif'

ap = argparse.ArgumentParser()
ap.add_argument('root'); ap.add_argument('out')
ap.add_argument('--mask-deg', type=float, default=0.20)
ap.add_argument('--deg', type=int, default=3)
ap.add_argument('--prior', type=float, default=0.01, help='ridge prior sigma on d, a, b (MJy/sr)')
ap.add_argument('--filters', default='F062,F087,F106,F158,F184')
A = ap.parse_args()
os.makedirs(A.out, exist_ok=True)
HELIX = (337.4108, -20.8372)
B = 32                                   # native px per fit pixel


def load(f):
    d = f'{A.root}/filter_{f}_n04'
    h = fits.open(f'{d}/filter_{f}_n04_bin8.fits')
    s = h[0].data.astype(np.float32)
    ny, nx = (s.shape[0] // 4) * 4, (s.shape[1] // 4) * 4
    b = np.nanmedian(s[:ny, :nx].reshape(ny // 4, 4, nx // 4, 4), axis=(1, 3))
    w8 = WCS(h[0].header)
    x8, y8 = w8.world_to_pixel_values(*HELIX)
    pscale = abs(w8.pixel_scale_matrix[1, 1]) * 4          # deg per fit px
    inp = pd.read_csv(f'{d}/mosaic_inputs.csv')
    fp = pd.read_csv(f'{d}/mosaic_footprint.csv')
    return b, (x8 / 4, y8 / 4), pscale, inp, fp


def fit(f):
    b, (hx, hy), ps, inp, fp = load(f)
    ny, nx = b.shape
    Y, X = np.mgrid[0:ny, 0:nx]
    cen = np.c_[((X + .5) * B).ravel(), ((Y + .5) * B).ravel()]   # native px
    inp = inp[inp.used].reset_index(drop=True)
    ref = inp[inp.exposure == inp.exposure.min()].set_index('in_sca')
    n = len(inp)
    memb, U, V = [], [], []
    for k, r in inp.iterrows():
        poly = fp[fp.sca == r.in_sca].sort_values('point')[['x', 'y']].values.copy()
        poly += [r.x0 - ref.loc[r.in_sca, 'x0'], r.y0 - ref.loc[r.in_sca, 'y0']]
        inside = Path(poly).contains_points(cen).reshape(ny, nx)
        x0, x1 = poly[:, 0].min(), poly[:, 0].max()
        y0, y1 = poly[:, 1].min(), poly[:, 1].max()
        memb.append(inside)
        U.append(2 * (cen[:, 0].reshape(ny, nx) - x0) / (x1 - x0) - 1)
        V.append(2 * (cen[:, 1].reshape(ny, nx) - y0) / (y1 - y0) - 1)
    memb = np.array(memb)                                  # (n, ny, nx)
    w = inp.weight.values[:, None, None] * memb
    wsum = w.sum(0)
    r_deg = np.hypot(X - hx, Y - hy) * ps
    good = np.isfinite(b) & (wsum > 0) & (r_deg > A.mask_deg)
    py, px = np.nonzero(good)
    m = len(py)
    # polynomial over the mosaic
    xs, ys = 2 * px / nx - 1, 2 * py / ny - 1
    terms = [(a, t - a) for t in range(A.deg + 1) for a in range(t, -1, -1)]
    Pm = np.stack([xs ** a * ys ** c for a, c in terms], 1)
    K = len(terms)
    rows, cols, vals = [np.repeat(np.arange(m), K)], [np.tile(np.arange(K), m)], [Pm.ravel()]
    for i in range(n):
        sel = np.nonzero(memb[i][py, px])[0]
        if not len(sel):
            continue
        f_ = (w[i][py[sel], px[sel]] / wsum[py[sel], px[sel]])
        u, v = U[i][py[sel], px[sel]], V[i][py[sel], px[sel]]
        for c, val in ((0, f_), (1, f_ * u), (2, f_ * v)):
            rows.append(sel); cols.append(np.full(len(sel), K + 3 * i + c)); vals.append(val)
    Am = coo_matrix((np.concatenate(vals), (np.concatenate(rows), np.concatenate(cols))),
                    shape=(m, K + 3 * n)).tocsr()
    G = np.zeros((3, K + 3 * n))
    for c in range(3):
        G[c, K + c::3] = 1.0 / n
    d = b[py, px].astype(np.float64)
    use = np.ones(m, bool)
    for _ in range(4):
        s_ = np.nonzero(use)[0]
        # ridge: data noise ~0.002 / prior sigma -> inputs the (masked) data do not
        # constrain stay at 0 instead of drifting (first run: SCA 6 exp 3 = -0.8)
        R = csr_matrix((np.full(3 * n, 0.002 / A.prior), (np.arange(3 * n), K + np.arange(3 * n))),
                       shape=(3 * n, K + 3 * n))
        Aa = vstack([Am[s_], csr_matrix(G * 1e3 * len(s_) ** .5), R])
        x = lsqr(Aa, np.r_[d[s_], 0, 0, 0, np.zeros(3 * n)], atol=1e-12, btol=1e-12, iter_lim=5000)[0]
        r = d - Am @ x
        sig = 1.4826 * np.median(np.abs(r[use] - np.median(r[use])))
        use = np.abs(r - np.median(r[use])) < 3 * sig
    pc, ic = x[:K], x[K:].reshape(n, 3)
    # maps on the full grid
    Pfull = sum(c * (2 * X / nx - 1) ** a * (2 * Y / ny - 1) ** e for c, (a, e) in zip(pc, terms))
    Ifull = np.zeros_like(b)
    for i in range(n):
        Ifull += w[i] * (ic[i, 0] + ic[i, 1] * U[i] + ic[i, 2] * V[i])
    with np.errstate(invalid='ignore', divide='ignore'):
        Ifull = np.where(wsum > 0, Ifull / wsum, np.nan)
    before = b - Pfull
    after = before - Ifull
    rr = lambda z: 1.4826 * np.nanmedian(np.abs(z[good] - np.nanmedian(z[good])))
    out = inp[['visit_id', 'exposure', 'in_sca', 'weight']].copy()
    out['d_off'], out['a_tilt_u'], out['b_tilt_v'] = ic[:, 0], ic[:, 1], ic[:, 2]
    out['filter'] = f
    out.to_csv(f'{A.out}/hand2_offsets_{f}.csv', index=False)
    np.savez_compressed(f'{A.out}/hand2_resid_{f}.npz', data=b, P=Pfull, inputs=Ifull,
                        good=good, nexp=memb.sum(0))
    stats = dict(filter=f, n_pix=int(m), n_used=int(use.sum()), mad_before=rr(before),
                 mad_after=rr(after), mad_noise=sig,
                 p2_98_before=float(np.subtract(*np.nanpercentile(before[good], [98, 2]))),
                 p2_98_after=float(np.subtract(*np.nanpercentile(after[good], [98, 2]))),
                 d_rms=float(ic[:, 0].std()), tilt_rms=float(ic[:, 1:].std()))
    print(stats, flush=True)
    return out, stats, before, after, Ifull, good


F = A.filters.split(',')
allc, allst, maps = [], [], {}
for f in F:
    o, st, be, af, I, g = fit(f)
    allc.append(o); allst.append(st); maps[f] = (be, af, I, g)
C = pd.concat(allc); C.to_csv(f'{A.out}/hand2_offsets_all.csv', index=False)
pd.DataFrame(allst).to_csv(f'{A.out}/hand2_offsets_stats.csv', index=False)

# Fig 1: before / input model / after, per filter
fig, ax = plt.subplots(len(F), 3, figsize=(15, 3.2 * len(F)))
for k, f in enumerate(F):
    be, af, I, g = maps[f]
    v = np.nanpercentile(np.abs(be[g]), 95)
    for j, (z, t) in enumerate(((be, 'data − smooth sky'), (I, 'fitted per-input offsets+tilts'),
                                (af, 'after'))):
        zz = np.where(np.isfinite(z), z, np.nan)
        im = ax[k, j].imshow(zz, origin='lower', cmap='RdBu_r', vmin=-v, vmax=v)
        ax[k, j].set_xticks([]); ax[k, j].set_yticks([])
        ax[k, j].set_title(f'{f}: {t}')
    plt.colorbar(im, ax=ax[k, :], fraction=.015, label='MJy/sr')
fig.suptitle(f'1089 EP9 P1 sca2b: residual per input (ridge prior {A.prior} MJy/sr; Helix masked in the fit, not in the maps)')
fig.savefig(f'{A.out}/hand2_resid_maps.png', dpi=90, bbox_inches='tight')

# Fig 2: d_off per SCA x exposure per filter, and SCA-mean across filters
fig, ax = plt.subplots(1, len(F) + 1, figsize=(3.2 * (len(F) + 1), 4.2))
for k, f in enumerate(F):
    t = C[C['filter'] == f].pivot_table(index='in_sca', columns='exposure', values='d_off')
    v = np.nanmax(np.abs(C.d_off))
    im = ax[k].imshow(t.values, cmap='RdBu_r', vmin=-v, vmax=v, aspect='auto')
    ax[k].set_yticks(range(18)); ax[k].set_yticklabels(t.index); ax[k].set_xticks(range(4))
    ax[k].set_xticklabels(t.columns); ax[k].set_xlabel('exposure'); ax[k].set_title(f)
ax[0].set_ylabel('SCA'); plt.colorbar(im, ax=ax[len(F) - 1], label='d_off (MJy/sr)')
mm = C.groupby(['filter', 'in_sca']).d_off.mean().unstack(0)[F]
for f in F:
    ax[-1].plot(mm.index, mm[f], 'o-', label=f)
ax[-1].axhline(0, c='k', lw=.5); ax[-1].set_xlabel('SCA'); ax[-1].set_ylabel('mean d_off over exposures')
ax[-1].legend(fontsize=8); ax[-1].set_title('per-SCA mean')
fig.tight_layout(); fig.savefig(f'{A.out}/hand2_offsets_table.png', dpi=100)
print(mm.corr().round(2))
# consistency: fraction of d_off variance explained by SCA
for f in F:
    c = C[C['filter'] == f]
    fs = 1 - (c.d_off - c.groupby('in_sca').d_off.transform('mean')).var() / c.d_off.var()
    print(f, 'variance explained by SCA:', round(fs, 2))
