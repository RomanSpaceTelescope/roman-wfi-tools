"""Multi-colour cutouts of the 1084 deep area with ALL F158 detections drawn on (ellipses = extended class or point class resolved by adaptive moments, circles = PSF-sized, + = stars) (new catalogue, 2σ / SNR 3).
RGB = F184 / F158 / F106 (Lupton asinh, sky-subtracted, all three bands on ONE flux scale (MJy/sr, in units of the F158 noise),
so colours are physical (a flat-fν source is white)). Ellipses = 3 × the detection's second-moment axes, coloured by mag_f158_best. Dashed = found only by the
new detection setting (no old 5σ/SNR 5 detection within 2 px).
Cutout centres: positions with F158 texp > 8 h, > 650 px from a tile edge, no star brighter than F158 = 18 within 250 px, chosen to have
extended sources over the widest magnitude range (one per tile, the 6 best tiles).
Usage: python cutouts_rgb.py MOSAIC_ROOT NEW_CAT OLD_CAT FIGDIR [--size 300]"""
import sys, argparse, numpy as np, pandas as pd, matplotlib
matplotlib.use('Agg'); import matplotlib.pyplot as plt
from matplotlib.patches import Ellipse
from astropy.io import fits
from astropy.visualization import make_lupton_rgb
from scipy.spatial import cKDTree
plt.rcParams.update({'font.family': 'serif', 'mathtext.fontset': 'dejavuserif'})
ap = argparse.ArgumentParser(); [ap.add_argument(k) for k in ('mosaic_root', 'new', 'old', 'fig')]
ap.add_argument('--size', type=int, default=300); ap.add_argument('--n', type=int, default=6)
a = ap.parse_args(); H = a.size // 2; TS = 4096
LAB = {'F106': 'F106_n24', 'F158': 'F158_n213', 'F184': 'F184_n108'}
cols = ['x_mosaic', 'y_mosaic', 'tile', 'det_class', 'mag_f158_best', 'semimajor_axis', 'semiminor_axis', 'orientation',
        'texp_f158', 'nexp_f106', 'nexp_f184', 'flag', 'star']
c = pd.read_parquet(a.new, columns=cols); o = pd.read_parquet(a.old, columns=['x_mosaic', 'y_mosaic'])
d, _ = cKDTree(o.values).query(c[['x_mosaic', 'y_mosaic']].values); c['new'] = d > 2
print(f'{len(c)} detections, {c.new.sum()} new ({c.new.mean():.1%}); extended {np.sum(c.det_class == "extended")}', flush=True)
bs = c[(c.det_class == 'bright_star') & (c.mag_f158_best < 18)][['x_mosaic', 'y_mosaic']].values; bt = cKDTree(bs)
ext = c[(c.det_class == 'extended') & np.isfinite(c.mag_f158_best)]
# candidate centres on a 150 px lattice inside deep tiles covered in all three bands
cand = []
deep = c[(c.texp_f158 > 8 * 3600) & (c.nexp_f106 > 0) & (c.nexp_f184 > 0)]
et = cKDTree(ext[['x_mosaic', 'y_mosaic']].values)
for t in deep.tile.value_counts().index[:20]:
    tx, ty = int(t[1:3]) * TS, int(t[4:6]) * TS
    for x in range(tx + 650, tx + TS - 650, 150):
        for y in range(ty + 650, ty + TS - 650, 150):
            if bt.query([x, y])[0] < 250: continue
            idx = et.query_ball_point([x, y], H * 0.9)
            if len(idx) < 10: continue
            m = ext.mag_f158_best.values[idx]
            score = len(np.unique(np.clip(np.floor(m), 21, 29))) + 0.01 * len(idx) + 0.5 * (ext.new.values[idx].sum() > 3)
            cand.append((score, t, x, y))
cand.sort(reverse=True); pick = []; used = set()
for s, t, x, y in cand:
    if t in used: continue
    pick.append((t, x, y)); used.add(t)
    if len(pick) == a.n: break


def cut(band, t, x, y):
    tx, ty = int(t[1:3]) * TS, int(t[4:6]) * TS
    with fits.open(f'{a.mosaic_root}/filter_{LAB[band]}/tiles/filter_{LAB[band]}_{t}.fits', memmap=True) as h:
        big = h[0].section[y - ty - 600:y - ty + 600, x - tx - 600:x - tx + 600].astype(float)
    v = big[np.isfinite(big)]
    for _ in range(4):
        m, sd = np.median(v), 1.4826 * np.median(np.abs(v - np.median(v))); v = v[np.abs(v - m) < 3 * sd]
    s = big[600 - H:600 + H, 600 - H:600 + H]
    return np.nan_to_num(s - m), sd


def adaptive_moments(img, x, y, r=15, niter=30):
    """Adaptive (elliptical-Gaussian-weighted) second moments of a source at (x, y) in a sky-subtracted image (0-based pixels).
    The weight's covariance is iterated to 2 × the weighted moments (it matches the object for a Gaussian). Returns the
    object covariance C (px²) or None. sqrt of the eigenvalues = σ along the major and minor axes (PSF included)."""
    ix, iy = int(round(x)), int(round(y))
    if ix < r or iy < r or ix >= img.shape[1] - r or iy >= img.shape[0] - r: return None
    st = img[iy - r:iy + r + 1, ix - r:ix + r + 1]; Y, X = np.mgrid[-r:r + 1, -r:r + 1].astype(float)
    cx, cy = x - ix, y - iy; C = np.diag([2.0, 2.0])
    for _ in range(niter):
        Ci = np.linalg.inv(C); dx, dy = X - cx, Y - cy
        W = np.exp(-0.5 * (Ci[0, 0] * dx * dx + 2 * Ci[0, 1] * dx * dy + Ci[1, 1] * dy * dy)) * st
        sw = W.sum()
        if not np.isfinite(sw) or sw <= 0: return None
        ncx, ncy = (W * X).sum() / sw, (W * Y).sum() / sw
        if np.hypot(ncx - (x - ix), ncy - (y - iy)) > 3: return None
        cx, cy = ncx, ncy; dx, dy = X - cx, Y - cy
        M = np.array([[(W * dx * dx).sum(), (W * dx * dy).sum()], [(W * dx * dy).sum(), (W * dy * dy).sum()]]) / sw
        Cn = 2 * M
        if np.linalg.det(Cn) <= 0 or np.trace(Cn) > 400: return None
        if np.allclose(Cn, C, rtol=1e-3): C = Cn; break
        C = Cn
    return C


PSF_SIG = 0.75; RES = 1.3         # resolved = adaptive-moment size sqrt(σ_maj σ_min) > 1.3 × that of the stars in view
BIN = [(-99, 24, '#b0ffb0', '< 24'), (24, 26, '#ffd23f', '24–26'), (26, 27, '#ff8c42', '26–27'), (27, 28, '#ff3c8e', '27–28'),
       (28, 99, '#3cc8ff', '> 28')]
nr = (len(pick) + 2) // 3
fig, axs = plt.subplots(nr, 3, figsize=(16, 5.9 * nr))
for k, (ax, (t, x, y)) in enumerate(zip(axs.flat, pick)):
    (r, _), (g, sg), (b, _) = (cut(bd, t, x, y) for bd in ('F184', 'F158', 'F106'))
    # PSF size from adaptive moments of the stars in view (fallback: F158 stellar ePSF σ ≈ 0.75 px)
    stv = c[(np.abs(c.x_mosaic - x) < H - 16) & (np.abs(c.y_mosaic - y) < H - 16) & c.star]
    ps = [np.sqrt(np.sqrt(np.linalg.det(C))) for C in (adaptive_moments(g, e.x_mosaic - x + H - 1, e.y_mosaic - y + H - 1) for _, e in stv.iterrows()) if C is not None]
    spsf = np.median(ps) if len(ps) else PSF_SIG
    img = make_lupton_rgb(r / sg, g / sg, b / sg, minimum=-1.5, stretch=25, Q=8)
    ax.imshow(img, origin='lower', interpolation='nearest')
    s = ext[(np.abs(ext.x_mosaic - x) < H - 3) & (np.abs(ext.y_mosaic - y) < H - 3)]
    allc = c[(np.abs(c.x_mosaic - x) < H - 3) & (np.abs(c.y_mosaic - y) < H - 3) & (c.det_class != 'extended') & np.isfinite(c.mag_f158_best)]
    nres = [0, 0]
    for _, e in allc.iterrows():                      # point class (mostly compact faint galaxies) and stars
        col = next(cc for lo, hi, cc, _ in BIN if lo <= e.mag_f158_best < hi); px, py = e.x_mosaic - x + H - 1, e.y_mosaic - y + H - 1
        if e.star or e.det_class == 'bright_star':
            ax.plot(px, py, '+', ms=9, mew=1.2, c=col)
        else:
            C = adaptive_moments(g, px, py)
            if C is not None and np.sqrt(np.sqrt(np.linalg.det(C))) > RES * spsf:      # resolved: ellipse of its own shape
                w, v = np.linalg.eigh(C); ang = np.degrees(np.arctan2(v[1, 1], v[0, 1]))
                ax.add_patch(Ellipse((px, py), 6 * np.sqrt(w[1]), 6 * np.sqrt(w[0]), angle=ang, fill=False, ec=col, lw=0.8,
                                     ls='--' if e.new else '-')); nres[0] += 1
            else:                                                                      # PSF-sized: circle
                ax.add_patch(plt.Circle((px, py), 4.5, fill=False, ec=col, lw=0.8, ls=':' if e.new else '-')); nres[1] += 1
    for _, e in s.iterrows():
        col = next(cc for lo, hi, cc, _ in BIN if lo <= e.mag_f158_best < hi)
        ax.add_patch(Ellipse((e.x_mosaic - x + H - 1, e.y_mosaic - y + H - 1), 6 * max(e.semimajor_axis, .8), 6 * max(e.semiminor_axis, .8),
                             angle=e.orientation, fill=False, ec=col, lw=0.9, ls='--' if e.new else '-'))
    lab = [s[(s.mag_f158_best >= lo) & (s.mag_f158_best < hi)].sample(1, random_state=k) for lo, hi, _, _ in BIN
           if ((s.mag_f158_best >= lo) & (s.mag_f158_best < hi)).any()]                  # one labelled source per magnitude bin
    for _, e in pd.concat(lab).iterrows():
        ax.text(e.x_mosaic - x + H + 4 * max(e.semimajor_axis, 1), e.y_mosaic - y + H, f'{e.mag_f158_best:.1f}', color='w', fontsize=8, fontweight='bold')
    tm = deep[(deep.tile == t)].texp_f158.median() / 3600
    ax.set_title(f'({"abcdefghi"[k]}) {t}, F158 ≈ {tm:.0f} h: {len(s) + len(allc)} detections, {int(s.new.sum() + allc.new.sum())} new\n'
                 f'{len(s)} extended + {nres[0]} point-class resolved (ellipses), {nres[1]} PSF-sized (circles)', fontsize=8.5)
    ax.plot([10, 10 + 5 / 0.11], [12, 12], 'w-', lw=2); ax.text(10, 18, '5″', color='w', fontsize=9)
    ax.set_xlim(-0.5, 2 * H - 0.5); ax.set_ylim(-0.5, 2 * H - 0.5)     # ellipses past the edge must not widen the axes
    ax.set_xticks([]); ax.set_yticks([])
for ax in axs.flat[len(pick):]: ax.axis('off')
hs = [plt.Line2D([], [], c=cc, lw=1.5, label=l) for _, _, cc, l in BIN] + \
     [plt.Line2D([], [], c='0.8', ls='', marker='o', mfc='none', ms=7, label='point class, PSF-sized (circle)'),
      plt.Line2D([], [], c='0.8', lw=1.2, label='extended, or point class wider than PSF (ellipse, own shape)'), plt.Line2D([], [], c='0.8', ls='', marker='+', ms=9, label='star'),
      plt.Line2D([], [], c='0.6', lw=1.2, ls='-', label='old 5σ detection too'), plt.Line2D([], [], c='0.6', lw=1.2, ls='--', label='new (2σ / SNR 3) only')]
fig.legend(handles=hs, loc='lower center', ncol=5, frameon=True, facecolor='0.15', labelcolor='w', fontsize=10, title='all F158 detections, colour = mag_f158_best (AB)')
fig.suptitle(f'PID 1084 deep area, RGB = F184 / F158 / F106, {a.size * 0.11:.0f}″ cutouts', fontsize=13)
fig.tight_layout(rect=(0, 0.08, 1, 0.97), h_pad=4.5, w_pad=2); fig.savefig(f'{a.fig}/cutouts_rgb_deep_all.png', dpi=150); fig.savefig(f'{a.fig}/cutouts_rgb_deep_all.pdf')
pd.DataFrame(pick, columns=['tile', 'x_mosaic', 'y_mosaic']).to_csv(f'{a.fig}/cutouts_rgb_deep_centres.csv', index=False)
print('picked', pick)
