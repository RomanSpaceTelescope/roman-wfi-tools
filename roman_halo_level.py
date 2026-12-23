"""roman-mosaic --halo-level: no detector-shaped blocks round very bright stars.

A very bright star has a round halo that is the same in every input image,
whether the star is on that detector or not. When the star lands well inside
a detector, that one image also holds a second glow: lobes, arcs and dark
rays, 2-6x the halo and different in every dither (1089, 91k saturated px:
the two WFI17 images; WFI07 and WFI16, which hold the star at their edge,
have none). The glow ends where the detector ends, so the mosaic shows
blocks. It has no simple shape: no sky offset, gain, radial profile or border
blend takes it off (notes/skymask_stars_1089_2026-12-22.md).

Here the inputs with a glow are found and

1. left out of the --sky overlap fit (`find_glow`, before the fit), so they
   do not shift the other inputs' sky levels;
2. taken out of the mosaic (`apply`);
3. put back only where no other input covers the sky, with their smooth light
   level replaced by the common halo: the ring medians H(r) of the mosaic
   without them, times its smooth departure from round (nebula), which is
   interpolated across the gap. Stars, spikes and small-scale detail stay as
   observed; dips below the smooth level (the glow's dark rays) are raised to
   it.

Every decision is a row of HALO_CSV. Edit its `action` column and give it
back with --halo-level-from to overrule them."""
import csv
import math
import os

import numpy as np

HALO_CSV = 'mosaic_halo_inputs.csv'
ACTIONS = ('keep', 'level', 'drop')
MIN_SAT = 5000              # --halo-level default: saturated px of a star to look at
MIN_SCORE = 0.3             # median (input - halo)/(halo - sky) above which an input has a glow
_ZONE_PX_PER_ROOT = 14.0    # halo zone radius per sqrt(n_sat), SCA px
_SCA_PIX_ARCSEC = 0.11
_BLOCK = 16                 # px per side of the blocks the smooth level is measured on
_MIN_COVER = 0.5            # a pixel is covered if the others give this x one input's weight


# ---------------------------------------------------------------------------
# Small numerics
# ---------------------------------------------------------------------------

def _nanmedfilt(a, size):
    """Running nan-median over size x size (or (sy, sx)); NaN where all NaN."""
    sy, sx = (size, size) if np.isscalar(size) else size
    p = np.pad(a.astype(np.float32), ((sy // 2,) * 2, (sx // 2,) * 2),
               constant_values=np.nan)
    v = np.lib.stride_tricks.sliding_window_view(p, (sy, sx))
    out = np.empty(a.shape, np.float32)
    with np.errstate(all='ignore'):
        import warnings
        with warnings.catch_warnings():
            warnings.simplefilter('ignore', RuntimeWarning)
            for i in range(0, a.shape[0], 64):
                w = v[i:i + 64]
                out[i:i + 64] = np.nanmedian(
                    w.reshape(w.shape[0], w.shape[1], -1), axis=-1)
    return out


def _mad(v):
    v = v[np.isfinite(v)]
    return 1.4826 * float(np.median(np.abs(v - np.median(v)))) if v.size else 0.0


def _fill_nearest(a):
    from scipy import ndimage as ndi
    bad = ~np.isfinite(a)
    if not bad.any() or bad.all():
        return np.nan_to_num(a)
    i = ndi.distance_transform_edt(bad, return_distances=False,
                                   return_indices=True)
    return a[tuple(i)]


def _block_median(v, y0, x0, b=_BLOCK):
    """Median of v (NaN = no data) in the b x b blocks of the grid's own
    lattice; blocks less than half full are NaN. -> (map, by0, bx0)"""
    import warnings
    oy, ox = y0 % b, x0 % b
    h, w = v.shape
    ny, nx = -(-(oy + h) // b), -(-(ox + w) // b)
    p = np.full((ny * b, nx * b), np.nan, np.float32)
    p[oy:oy + h, ox:ox + w] = v
    p = p.reshape(ny, b, nx, b).transpose(0, 2, 1, 3).reshape(ny, nx, -1)
    n = np.isfinite(p).sum(axis=-1)
    with warnings.catch_warnings():
        warnings.simplefilter('ignore', RuntimeWarning)
        m = np.nanmedian(p, axis=-1)
    m[n < b * b // 2] = np.nan
    return m, y0 // b, x0 // b


def _on_pixels(m, by0, bx0, ys, xs, b=_BLOCK):
    """Block map -> bilinear values on the pixels (ys, xs) (slices)."""
    from scipy import ndimage as ndi
    gy = (np.arange(ys.start, ys.stop) + 0.5) / b - 0.5 - by0
    gx = (np.arange(xs.start, xs.stop) + 0.5) / b - 0.5 - bx0
    g = np.meshgrid(gy, gx, indexing='ij')
    return ndi.map_coordinates(m.astype(np.float32), g, order=1,
                               mode='nearest').astype(np.float32)


class _Profile:
    """H(r): ring medians in log-spaced rings, never rising outward."""

    def __init__(self, r, v, n=60, min_n=6):
        ok = np.isfinite(v)
        r, v = r[ok], v[ok]
        rc, h = [], []
        if r.size:
            e = np.r_[0.0, np.geomspace(24.0, max(float(r.max()), 48.0), n)]
            for a, b in zip(e[:-1], e[1:]):
                q = v[(r >= a) & (r < b)]
                if q.size >= min_n:
                    rc.append(math.sqrt(max(a, 8.0) * b))
                    h.append(float(np.median(q)))
        self.r = np.array(rc)
        self.h = np.minimum.accumulate(np.array(h)) if h else np.array([])

    def __bool__(self):
        return len(self.r) >= 5 and bool(np.all(self.h > 0))

    def __call__(self, r):
        return np.exp(np.interp(np.log(np.maximum(r, 1.0)), np.log(self.r),
                                np.log(self.h))).astype(np.float32)


# ---------------------------------------------------------------------------
# Which inputs hold a glow
# ---------------------------------------------------------------------------

def _stars(items, grid, min_sat):
    """The stars with >= min_sat saturated px in any input, brightest first:
    dicts(x, y, ra, dec, n_sat, held={item index: n_sat there})."""
    det = []
    for k, it in enumerate(items):
        st = it.get('stars')
        if st is None or not len(st):
            continue
        x, y = grid.to_pixel(st[:, 0], st[:, 1])
        for a, b, s in zip(x, y, st):
            det.append((float(s[2]), float(a), float(b), k, float(s[0]), float(s[1])))
    det.sort(reverse=True)
    out = []
    for n, x, y, k, ra, dec in det:
        for s in out:
            if math.hypot(x - s['x'], y - s['y']) < max(40.0, math.sqrt(s['n_sat'])):
                s['held'][k] = max(n, s['held'].get(k, 0.0))
                break
        else:
            if n < min_sat:
                continue
            out.append(dict(x=x, y=y, ra=ra, dec=dec, n_sat=n, held={k: n}))
    return out


def _item_blocks(it, s, b, rmax):
    """(r, value) of one input's measured blocks within rmax of the star."""
    v = it['val']
    yy, xx = np.indices(v.shape)
    r = np.hypot((xx + it['bx'] + 0.5) * b - s['x'],
                 (yy + it['by'] + 0.5) * b - s['y'])
    ok = np.isfinite(v) & (r < rmax)
    return r[ok], v[ok]


def _score(r, v, prof, sky):
    """median (value - H)/(H - sky) where the halo is > 25 % above the sky
    and H was measured; NaN if too few such blocks."""
    if not prof or not r.size:
        return np.nan
    h = prof(r)
    use = (h - sky > 0.25 * abs(sky)) & (r >= prof.r[0])
    if use.sum() < 50:
        return np.nan
    return float(np.median((v[use] - h[use]) / (h[use] - sky)))


def find_glow(store, grid, bin_px, min_sat=MIN_SAT, min_score=MIN_SCORE,
              table=None):
    """Compare every input that holds a bright star with the halo the other
    inputs show, on the store's block values (before the sky fit). Sets
    it['halo'] = {'action', 'star'} on the inputs to level or drop and
    returns the rows for HALO_CSV. `table`: `read_table` rows; their actions
    win over the measured ones, and inputs they name need not hold the star."""
    items = store.items
    gscale = 3600.0 * float(np.sqrt(abs(np.linalg.det(
        grid.wcs.pixel_scale_matrix))))
    rows = []
    for i, s in enumerate(_stars(items, grid, min_sat), 1):
        rmax = _ZONE_PX_PER_ROOT * math.sqrt(s['n_sat']) * _SCA_PIX_ARCSEC / gscale
        blk = {}
        for k, it in enumerate(items):
            r, v = _item_blocks(it, s, bin_px, rmax)
            if r.size >= 50:
                blk[k] = (r, v)

        def profile(ks):
            if not ks:
                return None, np.nan
            r = np.concatenate([blk[k][0] for k in ks])
            v = np.concatenate([blk[k][1] for k in ks])
            p = _Profile(r, v)
            return p, (float(np.median(p.h[-5:])) if p else np.nan)
        clean = [k for k in blk if k not in s['held']]
        # inputs with the star at their edge first: they are usually clean,
        # and carry the halo inward for the others
        for k in sorted((k for k in blk if k in s['held']),
                        key=lambda k: s['held'][k]):
            prof, sky = profile(clean)
            sc = _score(*blk[k], prof, sky)
            if np.isfinite(sc) and sc <= min_score:
                clean.append(k)
            row = items[k]['row']
            rows.append(dict(
                star=i, ra=round(s['ra'], 7), dec=round(s['dec'], 7),
                star_n_sat=int(s['n_sat']), visit_id=row['visit_id'],
                exposure=row['exposure'], in_sca=row['in_sca'],
                n_sat=int(s['held'][k]),
                excess=round(sc, 3) if np.isfinite(sc) else '',
                action='level' if np.isfinite(sc) and sc > min_score else 'keep',
                source='auto' if np.isfinite(sc) else 'auto: not measurable'))
    if table:
        for t in table:
            near = [r for r in rows if _key(r) == _key(t)
                    and abs(float(r['dec']) - t['dec']) < 0.003
                    and abs(float(r['ra']) - t['ra']) * math.cos(
                        math.radians(t['dec'])) < 0.003]
            if near:
                if near[0]['action'] != t['action']:
                    near[0].update(action=t['action'], source='table')
            else:
                rows.append(dict(
                    star='', ra=t['ra'], dec=t['dec'], star_n_sat='',
                    visit_id=t['visit_id'], exposure=t['exposure'],
                    in_sca=t['in_sca'], n_sat='', excess='',
                    action=t['action'], source='table'))
    by_key = {_key(it['row']): it for it in items}
    for r in rows:                      # brightest star first
        it = by_key.get(_key(r))
        if it is None:
            r['source'] += ' (input not in this mosaic)'
            continue
        if r['action'] == 'keep':
            continue
        old = it.get('halo')
        if old is None or (r['action'] == 'drop' and old['action'] != 'drop'):
            x, y = grid.to_pixel(r['ra'], r['dec'])
            it['halo'] = dict(action=r['action'], x=float(x), y=float(y), csv=r)
    return rows


def _key(r):
    return (str(r['visit_id']).strip().zfill(19), int(r['exposure']),
            int(str(r['in_sca']).upper().replace('WFI', '')))


def read_table(path):
    """HALO_CSV rows (or a folder holding one) for --halo-level-from."""
    if os.path.isdir(path):
        path = os.path.join(path, HALO_CSV)
    out = []
    with open(path, newline='') as f:
        for n, r in enumerate(csv.DictReader(f), 2):
            try:
                a = r['action'].strip().lower()
                if a not in ACTIONS:
                    raise ValueError(f"action {a!r} (use {', '.join(ACTIONS)})")
                out.append(dict(ra=float(r['ra']), dec=float(r['dec']),
                                visit_id=r['visit_id'].strip(),
                                exposure=int(r['exposure']),
                                in_sca=r['in_sca'].strip(), action=a))
                _key(out[-1])
            except (KeyError, AttributeError, TypeError, ValueError) as e:
                raise ValueError(f'{path} line {n}: {e}') from None
    return out


# ---------------------------------------------------------------------------
# Take them out, put them back where nothing else covers the sky
# ---------------------------------------------------------------------------

def _smooth_level(m):
    """Smooth surface through a block map: blocks lifted by spikes and bright
    stars left out, 5x5 median, light Gaussian."""
    from scipy import ndimage as ndi
    d = m - _nanmedfilt(m, 9)
    s = _mad(d)
    m = np.where(d > 4 * s, np.nan, m) if s > 0 else m
    m = _nanmedfilt(m, 5)
    ok = np.isfinite(m)
    if not ok.any():
        return np.zeros(m.shape, np.float32)
    w = np.maximum(ndi.gaussian_filter(ok.astype(np.float32), 1.0), 1e-3)
    e = ndi.gaussian_filter(np.where(ok, m, 0).astype(np.float32), 1.0) / w
    return _fill_nearest(np.where(ok, e, np.nan)).astype(np.float32)


def _dark_rays(v, ok, r, th, across=3.0, along=60.0):
    """The dark part (<= 0) of the residual's structure along the radius:
    medians in cells `across` px wide and `along` px long, against the
    cells beside them."""
    from scipy import ndimage as ndi
    out = np.zeros(v.shape, np.float32)
    if ok.sum() < 1000:
        return out
    rf, vf = r[ok], v[ok]
    t = (th[ok] - np.median(th[ok]) + np.pi) % (2 * np.pi)
    dt = across / float(np.median(rf))
    jr, jt = (rf / along).astype(np.int64), (t / dt).astype(np.int64)
    r0, t0 = jr.min(), jt.min()
    nr, nt = int(jr.max() - r0 + 1), int(jt.max() - t0 + 1)
    key = (jr - r0) * nt + jt - t0
    o = np.lexsort((vf, key))
    k = key[o]
    st = np.flatnonzero(np.r_[True, k[1:] != k[:-1]])
    n = np.diff(np.r_[st, k.size])
    c = np.full(nr * nt, np.nan, np.float32)
    g = n >= 12
    c[k[st][g]] = vf[o][(st + n // 2)[g]]
    c = c.reshape(nr, nt)
    c = _nanmedfilt(c - _nanmedfilt(c, (1, 41)), (5, 1))
    c = np.minimum(np.nan_to_num(c), 0)
    out[ok] = ndi.map_coordinates(
        c, [rf / along - 0.5 - r0, t / dt - 0.5 - t0], order=1, mode='nearest')
    return out


class _Halo:
    """The common halo round one star, from the mosaic without the inputs
    that hold a glow: H(r) x (1 + smooth departure), on the box (ys, xs)."""

    def __init__(self, acc, x, y, ys, xs, iters=1500):
        from scipy import ndimage as ndi
        self.x, self.y = x, y
        sw = np.asarray(acc.sum_w[ys, xs])
        n = np.asarray(acc.nexp[ys, xs])
        with np.errstate(divide='ignore', invalid='ignore'):
            v = np.where((sw > 0) & (n > 0),
                         np.asarray(acc.sum_wd[ys, xs]) / sw, np.nan)
        m, self.by, self.bx = _block_median(v.astype(np.float32),
                                            ys.start, xs.start)
        yy, xx = np.indices(m.shape)
        r = np.hypot((xx + self.bx + 0.5) * _BLOCK - x,
                     (yy + self.by + 0.5) * _BLOCK - y)
        self.prof = _Profile(r.ravel(), m.ravel())
        if not self.prof:
            return
        # A fraction of the halo, not MJy/sr: near the core a small relative
        # misfit is a huge absolute one and would leak into the gap.
        f = np.clip(_nanmedfilt(m / self.prof(r) - 1, 7), -0.5, 0.5)
        gap = ~np.isfinite(m)
        f = _fill_nearest(f)
        if gap.any():
            for _ in range(iters):      # Laplace across the gap
                f[gap] = ndi.uniform_filter(f, 3, mode='nearest')[gap]
        self.frac = f

    def on(self, ys, xs, r, own=None):
        """The halo on the pixels (ys, xs). Inside the innermost measured
        ring: the input's `own` profile scaled to meet it there."""
        h = self.prof(r)
        r0 = float(self.prof.r[0])
        if own and r0 > 24 and (r < r0).any():
            h = np.where(r < r0, own(r) * (self.prof.h[0] / own(np.array(r0))), h)
        return h * (1 + _on_pixels(self.frac, self.by, self.bx, ys, xs))


def level_input(val, cover, halo, ys, xs):
    """One input's values (NaN = no data) on the grid pixels (ys, xs), with
    its smooth level replaced by `halo` (`_Halo`). `cover`: the pixels that
    will be used (for the noise estimate). Returns the new values."""
    from scipy import ndimage as ndi
    ok = np.isfinite(val)
    gy, gx = np.meshgrid(np.arange(ys.start, ys.stop, dtype=np.float32),
                         np.arange(xs.start, xs.stop, dtype=np.float32),
                         indexing='ij')
    gy -= halo.y
    gx -= halo.x
    r = np.hypot(gx, gy)
    m, by, bx = _block_median(val, ys.start, xs.start)
    yy, xx = np.indices(m.shape)
    own = _Profile(np.hypot((xx + bx + 0.5) * _BLOCK - halo.x,
                            (yy + by + 0.5) * _BLOCK - halo.y).ravel(), m.ravel())
    target = halo.on(ys, xs, r, own)
    v = val - target

    def level(v):
        m, by, bx = _block_median(v, ys.start, xs.start)
        return v - _on_pixels(_smooth_level(m), by, bx, ys, xs)
    v = level(v)
    v -= _dark_rays(v, ok, r, np.arctan2(gy, gx))
    # dips of any other shape: nothing real is darker than the smooth level
    # on a few px, so raise them to it (less 1.5 sigma of the 5x5 median)
    med = ndi.median_filter(np.where(ok, v, 0).astype(np.float32), 5)
    sg = _mad(med[cover & ok]) if (cover & ok).any() else 0.0
    v -= ndi.gaussian_filter(np.minimum(med + 1.5 * sg, 0), 0.7)
    return level(v) + target


def apply(store, acc, margin_px=640):
    """Take the inputs `find_glow` marked out of the sums, then put the
    'level' ones back, levelled, where nothing else covers the sky. Run
    after `sky_overlap`, from the saved (A, B, C) windows. Returns a summary."""
    todo = [it for it in store.items if it.get('halo')]
    gap_px = 0
    for it in todo:
        ys, xs = it['ys'], it['xs']
        A, B, C = np.load(it['path'], mmap_mode='r')[:3]
        W, g, o = np.float32(it['w']), np.float32(it['g']), np.float32(it['o'])
        n = acc.nexp[ys, xs] - (B > 0).astype(np.int16)
        acc.nexp[ys, xs] = n
        none = n <= 0                   # exact zeros, not rounding leftovers
        for arr, d in ((acc.sum_wd, W * (g * A - o * B)), (acc.sum_w, W * B),
                       (acc.sum_w2v, W * W * B * C)):
            arr[ys, xs] = np.where(none, 0, arr[ys, xs] - d)
        it['halo']['csv']['px_removed'] = int((B > 0).sum())
        it['row']['halo_level'] = it['halo']['action']
    # measure every halo before anything is put back
    ready = []
    for it in todo:
        if it['halo']['action'] != 'level':
            continue
        ys, xs = it['ys'], it['xs']
        hx, hy = it['halo']['x'], it['halo']['y']
        by = slice(max(0, int(min(ys.start, hy)) - margin_px),
                   min(acc.grid.ny, int(max(ys.stop, hy)) + margin_px))
        bx = slice(max(0, int(min(xs.start, hx)) - margin_px),
                   min(acc.grid.nx, int(max(xs.stop, hx)) + margin_px))
        halo = _Halo(acc, hx, hy, by, bx)
        need = np.asarray(acc.sum_w[ys, xs]) < _MIN_COVER * np.float32(it['w'])
        ready.append((it, halo, need))
    for it, halo, need in ready:
        ys, xs = it['ys'], it['xs']
        A, B, C = np.load(it['path'], mmap_mode='r')[:3]
        need = need & (B > 0)
        row = it['halo']['csv']
        if not need.any():
            row['px_levelled'] = 0
            continue
        W, g, o = np.float32(it['w']), np.float32(it['g']), np.float32(it['o'])
        with np.errstate(divide='ignore', invalid='ignore'):
            val = np.where(B > 0.3, (g * A - o * B) / B, np.nan).astype(np.float32)
        if halo.prof:
            val = level_input(val, need, halo, ys, xs)
        else:
            row['source'] += ' (no other input shows the halo: left as it was)'
        use = need & np.isfinite(val)
        acc.sum_wd[ys, xs] += np.where(use, W * B * val, 0)
        acc.sum_w[ys, xs] += np.where(use, W * B, 0)
        acc.sum_w2v[ys, xs] += np.where(use, W * W * B * C, 0)
        acc.nexp[ys, xs] += use.astype(np.int16)
        row['px_levelled'] = int(use.sum())
        gap_px += int(use.sum())
    acc.flush()
    return dict(n_level=sum(it['halo']['action'] == 'level' for it in todo),
                n_drop=sum(it['halo']['action'] == 'drop' for it in todo),
                mpix_levelled=gap_px / 1e6)
