#!/usr/bin/env python
"""Starless copies of mosaics, for `roman-remove-stars` (issue #257).

Setting the colours of a composite is easier on the nebula alone. This tool
takes finished roman-mosaic folders and writes a second folder of the same
layout (tiles, binned FITS, PNG, HiPS) without the stars: faint stars are cut
out and filled from their surroundings, bright ones lose their halo and their
spikes too, and a star whose core cannot be recovered leaves a blank disk.

How it works, on one mosaic (one filter), all in pixels of the mosaic:

1. Noise and star profile. The pixel noise, and the shape T(r) of a star's
   light (ring medians, 1 at 5 px) from isolated bright stars of the mosaic
   itself; it falls as about r^-3 and is carried on with that slope.
2. Bright stars, brightest first. A saturated star has garbage in its core,
   so it is found by the size of its glow (an isophote, opened to drop the
   spikes), not by its peak. Around each one, on a polar grid:
     halo    the median of every ring, forced to fall outward, subtracted.
             Where it drops below the pixel noise it goes on as T(r), so the
             ring medians do not eat faint nebulosity.
     spikes  what stands out of the ring along a radius: masked.
     core    the disk where the halo is too uneven to subtract: masked.
3. Faint stars: peaks above NSIGMA in a difference of Gaussians. Each gets a
   disk out to where T(r) says its light drops under a fraction of the noise.
   Peaks much broader than a star (large galaxies, knots) are kept. Done twice,
   before and after the bright stars, whose glow hides fainter ones.
4. Filling: every masked pixel takes the average of the good pixels around
   it, from the finest scale that has enough of them (push-pull pyramid),
   plus noise like the neighbours'. Cores larger than --blank-radius are left
   without data (NaN).

Close to a star that lights up its surroundings, slow changes of the nebula
cannot be told from the star's own uneven halo and come out flattened.

The result is for looking, not for measuring: a filled pixel is a guess. The
tiles carry a STARMASK extension (0 as observed, 1 filled, 2 blank).
"""

from __future__ import annotations

import argparse
import csv
import glob
import math
import os
import shutil
import tempfile
import time
from dataclasses import dataclass

import numpy as np
from astropy.io import fits
from scipy import ndimage as nd

import roman_cmdlog

FILLED, BLANK = 1, 2
B = 4                       # binning of the map bright stars are found on
COARSE = 8                  # binning of the whole-mosaic map behind the fill


def _log(msg):
    from roman_mast import _log as log
    log(f"remove-stars: {msg}")


@dataclass
class Config:
    nsigma: float = 5.0         # detection of faint stars (DoG noise)
    leave: float = 0.5          # star light left at the edge of a mask, in pixel noise
    bright: float = 12.0        # light at 5 px, in pixel noise: above it a star's
                                # halo and spikes are fitted, below it gets a disk
    spike: float = 0.5          # spikes above this many pixel noises are masked
    uneven: float = 1.5         # core: ring scatter above this many pixel noises
    blank_radius: float = 100.0  # px; cores larger than this stay blank (0: fill all)
    noise: bool = True          # add noise to the filled pixels
    r_max: float = 6000.0       # px; no halo or spike is followed further
    seed: int = 1


# ---------------------------------------------------------------------------
# Star profile
# ---------------------------------------------------------------------------

_EDGES = np.r_[0, .5, 1.5, 2.5, 3.5, 4.5, 5.5, 7, 9, 12, 16, 22, 30, 42, 60, 85, 120]


class Profile:
    """T(r): ring median of a star's light, 1 at r = 5 px. A power law past
    the last measured ring."""

    def __init__(self, r, t):
        t = np.minimum.accumulate(np.maximum(t, 1e-12))
        self.r, self.t = np.asarray(r, float), t
        k = max(len(t) - 5, 5)
        self.slope = float(np.clip(np.polyfit(np.log(self.r[k:]),
                                              np.log(t[k:]), 1)[0], -4.0, -2.5))

    def __call__(self, r):
        r = np.asarray(r, float)
        out = np.exp(np.interp(np.log(np.maximum(r, 0.3)),
                               np.log(np.maximum(self.r, 0.3)), np.log(self.t)))
        far = r > self.r[-1]
        return np.where(far, self.t[-1] * (np.maximum(r, 1) / self.r[-1])
                        ** self.slope, out)

    def radius(self, ratio):
        """r where T(r) = `ratio`."""
        ratio = np.asarray(ratio, float)
        lr = np.interp(-np.log(np.maximum(ratio, 1e-30)), -np.log(self.t)
                       + np.arange(self.t.size) * 1e-9, np.log(np.maximum(self.r, 0.3)))
        far = ratio < self.t[-1]
        return np.where(far, self.r[-1] * (np.maximum(ratio, 1e-30) / self.t[-1])
                        ** (1 / self.slope), np.exp(lr))


def _mad(v):
    v = v[np.isfinite(v)]
    return 1.4826 * float(np.median(np.abs(v - np.median(v)))) if v.size else 0.0


def dog(img, ok):
    """Difference of Gaussians (1 and 3 px) with no-data left out."""
    a = np.where(ok, img, 0.0).astype(np.float32)
    w = ok.astype(np.float32)
    out = []
    for s in (1.0, 3.0):
        n = nd.gaussian_filter(w, s)
        out.append(nd.gaussian_filter(a, s) / np.maximum(n, 1e-3))
    return np.where(ok, out[0] - out[1], 0.0)


def background(img, ok, box=64):
    """Smooth background: 30th percentile of box x box px, median filtered."""
    ny, nx = (max(s // box, 1) for s in img.shape)
    v = np.where(ok, img, np.nan)
    m = np.full((ny, nx), np.nan)
    ys, xs = (np.linspace(0, s, n + 1).astype(int) for s, n in zip(img.shape, (ny, nx)))
    for j in range(ny):
        for i in range(nx):
            q = v[ys[j]:ys[j + 1]:2, xs[i]:xs[i + 1]:2]
            q = q[np.isfinite(q)]
            if q.size > 20:
                m[j, i] = np.percentile(q, 30)
    m = fill(m.astype(np.float32), np.isfinite(m)) if np.isfinite(m).any() else np.zeros_like(m)
    m = nd.median_filter(m, 3, mode='nearest')
    cy, cx = (ys[1:] + ys[:-1]) / 2 - .5, (xs[1:] + xs[:-1]) / 2 - .5
    fy = np.interp(np.arange(img.shape[0]), cy, np.arange(ny))
    fx = np.interp(np.arange(img.shape[1]), cx, np.arange(nx))
    tmp = nd.map_coordinates(m, np.meshgrid(fy, np.arange(nx), indexing='ij'), order=1, mode='nearest')
    i0 = np.clip(np.floor(fx).astype(int), 0, max(nx - 2, 0))
    f = (fx - i0).astype(np.float32)
    return (tmp[:, i0] * (1 - f) + tmp[:, np.minimum(i0 + 1, nx - 1)] * f).astype(np.float32)


def _local_sigma(g, ok, floor, box=128):
    """DoG noise per box (MAD), smooth, at least `floor`: higher where fewer
    exposures or a bright halo make the image noisier."""
    ny, nx = (max(round(q / box), 1) for q in g.shape)
    ys, xs = (np.linspace(0, q, n + 1).astype(int) for q, n in zip(g.shape, (ny, nx)))
    m = np.full((ny, nx), floor, np.float32)
    for a in range(ny):
        for b in range(nx):
            c = np.s_[ys[a]:ys[a + 1]:2, xs[b]:xs[b + 1]:2]
            v = g[c][ok[c]]
            if v.size > 100:
                m[a, b] = max(_mad(v), floor)
    return nd.median_filter(m, 3, mode='nearest'), ys, xs


def find_peaks(img, ok, nsigma, sigma=None):
    """(y, x, DoG image, DoG noise) of the local maxima above `nsigma`."""
    g = dog(img, ok)
    s = sigma or _mad(g[::3, ::3][ok[::3, ::3]])
    m, ys, xs = _local_sigma(g, ok, s)
    pk = (g == nd.maximum_filter(g, 5)) & (g > nsigma * s)
    y, x = np.nonzero(pk)
    loc = m[np.searchsorted(ys, y, 'right') - 1, np.searchsorted(xs, x, 'right') - 1]
    k = g[y, x] > nsigma * loc
    return y[k], x[k], g, s


_ANG = np.arange(16) * np.pi / 8


def shapes(img, y, x, bg, noise):
    """What kind of peak: (height above `bg`, ridge, galaxy, light 8 px out).
    ridge: how much of the height is left 4 px away on both sides along the
    best direction (a spike ~1, a star ~0). galaxy: broader than a star. All
    from the emptier half of the directions, so neighbours don't count:
    3 px out a star is down to 0.1, unless its core is saturated (then it is
    very bright, and falls steeply from 8 to 14 px, as a galaxy does not)."""
    h = np.maximum(img[y, x] - bg, 1e-9)

    def ring(r):
        yy = np.clip(np.rint(y[:, None] + r * np.sin(_ANG)).astype(int), 0, img.shape[0] - 1)
        xx = np.clip(np.rint(x[:, None] + r * np.cos(_ANG)).astype(int), 0, img.shape[1] - 1)
        v = img[yy, xx] - bg[:, None]
        return np.where(np.isfinite(v), v, 0)
    a = ring(4.0) / h[:, None]
    ridge = np.minimum(a[:, :8], a[:, 8:]).max(1)
    ridge[np.sort(a, axis=1)[:, 5] > 0.6 * ridge] = 0   # wide all round: no spike
    r3, r8, r14 = (np.sort(ring(r), axis=1)[:, 5] for r in (3.0, 8.0, 14.0))
    slow = (r8 > 4 * noise) & (r14 > 0.35 * r8)
    galaxy = (((r3 > .25 * h) & (h > 8 * noise) & ((h < 1000 * noise) | slow))
              | ((r8 > .025 * h) & slow))
    a = ring(40.0) / h[:, None]         # a bundle of spikes is wide, but goes on
    galaxy &= np.minimum(a[:, :8], a[:, 8:]).max(1) < .15
    return h, ridge, galaxy, r8


def disks(shape, y, x, r):
    """Mask of the disks of radius r[k] round (y[k], x[k])."""
    m = np.zeros(shape, bool)
    rr = np.ceil(r).astype(int)
    for k in np.unique(rr):
        s = rr == k
        oy, ox = np.nonzero(np.hypot(*np.mgrid[-k:k + 1, -k:k + 1]) <= k + .3)
        for c in np.array_split(np.flatnonzero(s), max(1, s.sum() * oy.size // 20_000_000)):
            yy = (y[c][:, None] + oy - k).ravel()
            xx = (x[c][:, None] + ox - k).ravel()
            u = (yy >= 0) & (xx >= 0) & (yy < shape[0]) & (xx < shape[1])
            m[yy[u], xx[u]] = True
    return m


def measure(windows, cfg):
    """(pixel noise, DoG noise, Profile) from a few windows of the mosaic."""
    pix, sg, rings = [], [], []
    R = 120
    yy, xx = np.mgrid[-R:R + 1, -R:R + 1]
    r = np.hypot(yy, xx)
    lab = np.digitize(r, _EDGES)
    cells = [np.flatnonzero(lab == k) for k in range(1, len(_EDGES))]
    for img in windows:
        ok = np.isfinite(img)
        dx = (img[:, 1:] - img[:, :-1])[::3, ::3]
        pix.append(_mad(dx) / math.sqrt(2))
        y, x, _, s = find_peaks(img, ok, 20)
        sg.append(s)
        h = img[y, x] - background(img, ok)[y, x]
        keep = (y > R) & (x > R) & (y < img.shape[0] - R) & (x < img.shape[1] - R)
        y, x, h = y[keep], x[keep], h[keep]
        o = np.argsort(-h)
        # isolated: no star half as bright within 40 px
        n = 0
        for i in o[:400]:
            near = (np.hypot(y - y[i], x - x[i]) < 40) & (h > 0.3 * h[i])
            if near.sum() > 1 or h[i] < 300 * pix[-1]:
                continue
            w = img[y[i] - R:y[i] + R + 1, x[i] - R:x[i] + R + 1].ravel()
            q = np.array([np.nanmedian(w[c]) if np.isfinite(w[c]).any() else np.nan
                          for c in cells])
            q = q - q[-1]
            if np.isfinite(q).all() and q[5] > 20 * pix[-1] and q[0] > 20 * q[5]:
                rings.append(q / q[5])
                n += 1
            if n >= 60:
                break
    rc = np.array([r.ravel()[c].mean() for c in cells])
    if len(rings) >= 5:
        t = np.median(rings, axis=0)
        k = int(np.argmax(np.r_[t[:-1] < 3e-4, True]))      # still well measured
        k = max(k, 9)
    else:                       # a small or empty field: WFI's usual shape
        _log(f"only {len(rings)} bright isolated star(s): using the standard star profile")
        t = np.array([197, 92, 21, 5.3, 1.9, 1, .66, .37, .19, .069, .019, .0059,
                      .0027, .0008, .00026, 5e-5])
        k = 13
    return float(np.median(pix)), float(np.median(sg)), Profile(rc[:k], t[:k])


# ---------------------------------------------------------------------------
# Bright stars
# ---------------------------------------------------------------------------

_RATIO = 1.012                              # ring spacing of the polar grid
SURE = 4.0                                  # a spike's clearest part, in ring scatters


@dataclass
class Star:
    x: float
    y: float
    amp: float                  # light at 5 px
    r_iso: float = 0.0
    r_core: float = 0.0
    r_out: float = 0.0
    r_spike: float = 0.0
    rings: np.ndarray = None    # ring radii
    halo: np.ndarray = None     # light at them
    spikes: np.ndarray = None   # (ring, angle) bool
    rays: np.ndarray = None     # (ring, angle) uneven light added to the halo
    r_halo: float = 0.0

    def on(self, y0, y1, x0, x1):
        """(slices, halo, masked, core) on the part of the window it covers,
        or None."""
        R = self.r_out
        a0, a1 = max(y0, int(self.y - R)), min(y1, int(self.y + R) + 2)
        b0, b1 = max(x0, int(self.x - R)), min(x1, int(self.x + R) + 2)
        if a1 <= a0 or b1 <= b0:
            return None
        dy = np.arange(a0, a1, dtype=np.float32)[:, None] - np.float32(self.y)
        dx = np.arange(b0, b1, dtype=np.float32)[None, :] - np.float32(self.x)
        r = np.sqrt(dy * dy + dx * dx)
        k = np.log(np.maximum(r, self.rings[0]) / self.rings[0]) / math.log(_RATIO)
        halo = np.interp(k, np.arange(self.halo.size), self.halo).astype(np.float32)
        core = r < self.r_core
        nth = self.spikes.shape[1]
        j = np.minimum((k + 0.5).astype(np.int32), self.spikes.shape[0] - 1)
        t = (np.arctan2(np.broadcast_to(dy, r.shape), np.broadcast_to(dx, r.shape))
             * (nth / (2 * np.pi)) + 0.5).astype(np.int32) % nth
        mask = core | (self.spikes[j, t] & (r <= R))
        if self.rays is not None:
            halo += self.rays[j, t]
        halo[r > R] = 0
        return (slice(a0 - y0, a1 - y0), slice(b0 - x0, b1 - x0)), halo, mask, core


def bright_candidates(bmap, prof, level, min_amp):
    """Stars whose glow is above `level` (above the background) over a disk:
    maxima of the distance to its edge on the B-binned map, so touching
    glows are told apart. The opening drops spikes."""
    ok = np.isfinite(bmap)
    bg = background(bmap, ok, 128)
    m = nd.binary_closing(np.where(ok, bmap - bg, np.inf) > level, np.ones((3, 3)))
    m &= nd.binary_dilation(ok, iterations=2)
    disk = np.hypot(*np.mgrid[-2:3, -2:3]) <= 2.3
    m = nd.binary_opening(m, disk)
    dt = nd.distance_transform_edt(m)
    dt = nd.gaussian_filter(dt, 1.0)
    y, x = np.nonzero((dt == nd.maximum_filter(dt, 9)) & (dt > 2.0))
    ri = dt[y, x]
    out = []
    for i in np.argsort(-ri):
        if any(math.hypot(x[i] - a, y[i] - b) < 0.9 * c for a, b, c in out):
            continue
        out.append((x[i], y[i], ri[i]))
    stars = []
    for x, y, ri in out:
        r = float(ri) * B + 1
        s = Star((x + .5) * B - .5, (y + .5) * B - .5, level / float(prof(r)), r)
        if s.amp >= min_amp:
            stars.append(s)
    return stars


def is_star(img, s, prof, noise):
    """False for a galaxy among the bright candidates: a star that glows this
    far out has a peak at least a tenth of the profile's, or is saturated, or
    has a hole there (see `hollow_stars`)."""
    r = int(max(s.r_iso / 2, 3))
    y, x = int(round(s.y)), int(round(s.x))
    w = img[max(y - r, 0):y + r + 1, max(x - r, 0):x + r + 1]
    v = w[np.isfinite(w)]
    if v.size < 0.9 * w.size or s.r_iso > 60:
        return True
    top = np.percentile(v, 99.5) - np.nanmedian(img[max(y - 200, 0):y + 200:9,
                                                    max(x - 200, 0):x + 200:9])
    return top > min(0.1 * s.amp * float(prof(0.)), 1000 * noise) or bool(
        hollow_stars(img, [s], 15 * noise))


def hollow_stars(img, cands, level):
    """Those of `cands` with a hole for a centre: guide stars, whose window
    on the detector has no usable pixels. There is no peak to find them by."""
    out = []
    a = np.arange(24) * np.pi / 12
    for s in cands:
        def ring(r):
            y, x = np.rint(s.y + r * np.sin(a)).astype(int), np.rint(s.x + r * np.cos(a)).astype(int)
            u = (y >= 0) & (x >= 0) & (y < img.shape[0]) & (x < img.shape[1])
            return np.where(u, img[y.clip(0, img.shape[0] - 1), x.clip(0, img.shape[1] - 1)], np.nan)
        around = np.array([ring(r) for r in np.arange(4, max(s.r_iso, 6) + 1)])
        seen = np.isfinite(around)
        q = np.array([np.percentile(v[k], 25) if k.sum() > 16 else -np.inf
                      for v, k in zip(around, seen)])
        k = int(np.argmax(q))
        mid = np.concatenate([ring(r) for r in (0, 1, 2)])
        mid = np.median(mid[np.isfinite(mid)]) if np.isfinite(mid).sum() > 30 else -np.inf
        if q[k] > level and mid < 0.5 * np.median(around[k][seen[k]]):
            out.append(s)
    return out


def _bin(a, b):
    """(mean of the finite pixels, their share) in b x b blocks."""
    ny, nx = a.shape[0] // b, a.shape[1] // b
    q = a[:ny * b, :nx * b].reshape(ny, b, nx, b)
    w = np.isfinite(q)
    n = w.sum((1, 3))
    s = np.where(w, q, 0).sum((1, 3), dtype=np.float64)
    return np.where(n > 0, s / np.maximum(n, 1), np.nan).astype(np.float32), n / (b * b)


def _smooth3(a):
    """3 x 3 mean of the finite pixels."""
    w = np.isfinite(a).astype(np.float32)
    n = nd.uniform_filter(w, 3)
    v = nd.uniform_filter(np.where(w > 0, a, 0).astype(np.float32), 3)
    return np.where(n > 0.3, v / np.maximum(n, 1e-6), np.nan)


def _centre(img, s, r1, r2, n=5):
    """Shift the star's centre until the light between r1 and r2 is round."""
    y0, x0 = max(int(s.y - r2 - 4), 0), max(int(s.x - r2 - 4), 0)
    w = img[y0:int(s.y + r2 + 5), x0:int(s.x + r2 + 5)]
    st = max(1, int(r2 / 60))
    yy, xx = np.mgrid[0:w.shape[0]:st, 0:w.shape[1]:st]
    v = w[::st, ::st]
    cx, cy = s.x - x0, s.y - y0
    for _ in range(n):
        dx, dy = xx - cx, yy - cy
        r = np.hypot(dx, dy)
        u = (r > r1) & (r < r2) & np.isfinite(v)
        if u.sum() < 60:
            return
        e = np.linspace(r1, r2, 9)
        k = np.digitize(r[u], e) - 1
        p = np.array([np.median(v[u][k == j]) if (k == j).any() else np.nan for j in range(8)])
        if not np.isfinite(p).all():
            return
        rc = (e[1:] + e[:-1]) / 2
        g = np.gradient(p, rc)
        res = v[u] - np.interp(r[u], rc, p)
        gr = np.interp(r[u], rc, g)
        A = np.stack([-gr * dx[u] / r[u], -gr * dy[u] / r[u]], 1)
        good = np.abs(res) < 3 * _mad(res) + 1e-9
        sol = np.linalg.lstsq(A[good], res[good], rcond=None)[0]
        sol = np.clip(sol, -0.2 * r1, 0.2 * r1)
        cx, cy = cx + sol[0], cy + sol[1]
        if np.hypot(*sol) < 0.05:
            break
    if np.hypot(cx + x0 - s.x, cy + y0 - s.y) < 0.6 * r1 + 2:
        s.x, s.y = float(cx + x0), float(cy + y0)


def _spike_centre(img, s):
    """Shift the centre to where the spikes meet: the point for which the
    light left after the ring medians lines up best along radii. The halo of
    a very bright star is not round enough to give it."""
    r1, r2 = 1.3 * s.r_iso, 7 * s.r_iso
    b = max(1, int(s.r_iso / 25))
    y0, x0 = max(int(s.y - r2), 0), max(int(s.x - r2), 0)
    a, _ = _bin(img[y0:int(s.y + r2) + 1, x0:int(s.x + r2) + 1], b)
    r = np.geomspace(r1, r2, 48)[:, None]
    th = np.arange(1080) * 2 * np.pi / 1080

    def score(cx, cy):
        iy = np.rint((cy - y0 + r * np.sin(th) + .5) / b - .5).astype(int)
        ix = np.rint((cx - x0 + r * np.cos(th) + .5) / b - .5).astype(int)
        u = (iy >= 0) & (ix >= 0) & (iy < a.shape[0]) & (ix < a.shape[1])
        v = np.where(u, a[np.clip(iy, 0, a.shape[0] - 1), np.clip(ix, 0, a.shape[1] - 1)], np.nan)
        good = np.isfinite(v)
        n = good.sum(1)
        if (n > 100).sum() < 12:
            return -np.inf
        e = np.full(v.shape, np.nan)
        for k in np.flatnonzero(n > 100):
            q = v[k][good[k]]
            m = np.median(q)
            e[k] = np.clip((v[k] - m) / (_mad(q) + 1e-9), -5, 10)
        w = np.isfinite(e)
        m = np.where(w, e, 0).sum(0) / np.maximum(w.sum(0), 1)
        return float(np.mean(np.where(w.sum(0) > 8, m, 0) ** 2))
    best, cx, cy = score(s.x, s.y), s.x, s.y
    step, far = 0.08 * s.r_iso, 0.25 * s.r_iso
    while step > 0.4:
        moved = False
        for dx, dy in ((1, 0), (-1, 0), (0, 1), (0, -1), (1, 1), (1, -1), (-1, 1), (-1, -1)):
            tx, ty = cx + dx * step, cy + dy * step
            if math.hypot(tx - s.x, ty - s.y) > far:
                continue
            v = score(tx, ty)
            if v > best:
                best, bx, by, moved = v, tx, ty, True
        if moved:
            cx, cy = bx, by
        else:
            step /= 2
    s.x, s.y = float(cx), float(cy)


def reach(amp, prof, noise, cfg):
    """(radius of the halo, radius to look for spikes) in px."""
    r = float(np.clip(prof.radius(0.3 * noise / max(amp, 1e-9)), 25, cfg.r_max))
    return r, min(3.5 * r, cfg.r_max)


def fit_bright(img, s, prof, noise, cfg):
    """Halo, spikes and core of star `s` (coordinates of `img`: NaN where
    other stars are masked and brighter ones already taken out)."""
    if s.r_iso > 0:
        _centre(img, s, max(0.6 * s.r_iso, 4), max(1.5 * s.r_iso, 12))
        if s.r_iso > 25:
            _spike_centre(img, s)
    s.r_halo, s.r_out = reach(s.amp, prof, noise, cfg)
    n = int(math.log(s.r_out / 3.0) / math.log(_RATIO)) + 2
    s.rings = 3.0 * _RATIO ** np.arange(n)
    nth = int(np.clip(2 * np.pi * s.r_out / 3, 180, 3600))
    th = np.arange(nth) * 2 * np.pi / nth
    pol = np.full((n, nth), np.nan, np.float32)
    c0, d0 = max(int(s.y) - 260, 0), max(int(s.x) - 260, 0)
    crop = img[c0:int(s.y) + 262, d0:int(s.x) + 262]
    for lo, hi, b in ((0, 10, 0), (10, 250, 1), (250, 1e9, 4)):
        sel = (s.rings >= lo) & (s.rings < hi)
        if not sel.any():
            continue
        if b == 4:
            a, oy, ox = _bin(img, 4)[0], 0, 0
        else:
            a, oy, ox = (_smooth3(crop) if b else crop), c0, d0
        b = max(b, 1)
        y = ((s.y - oy + s.rings[sel, None] * np.sin(th)) + .5) / b - .5
        x = ((s.x - ox + s.rings[sel, None] * np.cos(th)) + .5) / b - .5
        iy, ix = np.rint(y).astype(int), np.rint(x).astype(int)
        inside = (iy >= 0) & (ix >= 0) & (iy < a.shape[0]) & (ix < a.shape[1])
        v = np.full(iy.shape, np.nan, np.float32)
        v[inside] = a[iy[inside], ix[inside]]
        pol[sel] = v
    seen = np.isfinite(pol).mean(1)
    import warnings
    with warnings.catch_warnings():
        warnings.simplefilter('ignore', RuntimeWarning)
        p = np.nanmedian(pol, 1)
    good = np.isfinite(p) & (seen > 0.08)
    if good.sum() < 10:
        s.halo = np.zeros(n)
        s.rays = None
        s.spikes = np.zeros((n, nth), bool)
        s.r_core = min(s.r_out, 30.0)
        return s
    p = np.interp(np.arange(n), np.flatnonzero(good), p[good])
    p = nd.median_filter(p, 7, mode='nearest')
    tail = (s.rings > 0.8 * s.r_halo) & (s.rings < 1.2 * s.r_halo)
    base = float(np.median(p[tail]))
    # What stands out of the ring, averaged over +-13 % of r along each radius
    e = pol - p[:, None].astype(np.float32)
    w = np.isfinite(e).astype(np.float32)
    num = nd.uniform_filter1d(np.where(w > 0, e, 0), 23, axis=0, mode='nearest')
    den = nd.uniform_filter1d(w, 23, axis=0, mode='nearest')
    sm = np.where(den > 0.12, num / np.maximum(den, 1e-6), 0.0)
    # only what is narrow in angle belongs to the star: wider than ~10 deg is sky
    wide = max(3, nth // 36)
    sub = max(1, wide // 24)
    slow = np.repeat(nd.median_filter(sm[:, ::sub], (1, wide // sub | 1),
                                      mode='wrap'), sub, axis=1)[:, :nth]
    sm = sm - slow
    scat = nd.median_filter(1.4826 * np.median(np.abs(sm), axis=1), 9, mode='nearest')
    # Halo: falls outward; below the noise, the star profile carries it on
    h = np.minimum.accumulate(np.maximum(p - base, 0))
    t = prof(s.rings)
    k = int(np.argmax(np.r_[h < 1.0 * noise, True]))
    k = min(max(k, 1), n - 1)
    a_here = h[max(k - 1, 0)] / t[max(k - 1, 0)]
    h[k:] = np.minimum(a_here * t[k:], h[max(k - 1, 0)])
    h[s.rings > s.r_halo] = 0
    s.halo = h
    # Core: inside, the light left after the halo is uneven or steep
    raw = nd.median_filter(1.4826 * np.median(np.abs(sm + slow), axis=1), 9, mode='nearest')
    bad = (raw > cfg.uneven * 2 * noise) | (h > 100 * noise)
    c = np.flatnonzero(bad & (s.rings < 0.5 * s.r_halo))
    if c.size:                  # up to the first gap of 12 % in radius
        c = c[:int(np.argmax(np.r_[np.diff(c) > 10, True])) + 1]
    s.r_core = float(s.rings[c[-1]] if c.size else 3.0) + 1.5
    # nothing is known inside the first ring with data
    s.r_core = max(s.r_core, float(s.rings[np.flatnonzero(good)[0]]))
    j = min(int(np.searchsorted(s.rings, s.r_core)), n - 1)
    # Spikes. Runs along r may jump sideways where the exposures change
    lim = cfg.spike * noise
    weak = sm > np.maximum(lim, 2.5 * scat)[:, None]
    lab, nl = nd.label(weak, np.ones((3, 3)))
    if nl:                      # a weak streak counts if part of it is clear
        ids = np.unique(lab[sm > np.maximum(lim, SURE * scat)[:, None]])
        weak = np.isin(lab, ids[ids > 0])
    s.spikes = weak
    link = nd.binary_dilation(s.spikes, np.ones((13, 1), bool))
    link = nd.binary_dilation(link, np.ones((1, 3), bool))
    lab, nl = nd.label(link, np.ones((3, 3)))
    if nl:
        ids = np.unique(lab[max(j - 5, 0):min(j + 40, n)])
        # ... or are cut off from the star there, but are long and radial
        far = [i + 1 for i, c in enumerate(nd.find_objects(lab))
               if c[0].stop - c[0].start >= 12 + 35]
        ids = np.union1d(ids, far)
        keep = np.isin(lab, ids[ids > 0])
        s.spikes = nd.binary_dilation(s.spikes & keep, np.ones((7, 1), bool))
        side = np.zeros((1, 5), bool)
        # a margin of about 3 px on both sides
        g = max(1, min(2, round(3 / (2 * np.pi * s.r_out / nth))))
        side[0, 2 - g:3 + g] = True
        s.spikes |= nd.binary_dilation(s.spikes, side)
        s.spikes[:, 0] |= s.spikes[:, -1]               # over the 0/360 seam
    r = np.flatnonzero(s.spikes.any(1))
    s.r_spike = float(s.rings[r[-1]]) if r.size else 0.0
    # Rays: the uneven light round the core, both signs, shrunk by its noise
    amp2 = sm ** 2
    ray = sm * amp2 / (amp2 + (0.5 * noise) ** 2)
    fade = np.clip((h / noise - 1.0) / 3.0, 0, 1)       # only inside the halo
    s.rays = (np.clip(ray, -h[:, None], 5 * noise + h[:, None])
              * fade[:, None]).astype(np.float32)
    # The halo is not round either: up to a third of it may vary slowly
    # with angle. Further out than that allows, slow changes are nebula.
    s.rays += (np.clip(slow, -0.35 * h[:, None], 0.35 * h[:, None])
               * fade[:, None]).astype(np.float32)
    return s


# ---------------------------------------------------------------------------
# Filling
# ---------------------------------------------------------------------------

def _up(a, shape):
    """Bilinear x2 of `a`, cropped to `shape` (pixel centres aligned)."""
    y = np.clip((np.arange(shape[0]) - .5) / 2, 0, a.shape[0] - 1)
    x = np.clip((np.arange(shape[1]) - .5) / 2, 0, a.shape[1] - 1)
    y0, x0 = np.floor(y).astype(int), np.floor(x).astype(int)
    y1, x1 = np.minimum(y0 + 1, a.shape[0] - 1), np.minimum(x0 + 1, a.shape[1] - 1)
    fy, fx = (y - y0).astype(np.float32)[:, None], (x - x0).astype(np.float32)
    top = a[y0] * (1 - fy) + a[y1] * fy
    return top[:, x0] * (1 - fx) + top[:, x1] * fx


def fill(img, good, top=None, top_level=None, enough=24.0):
    """`img` with the pixels that are not `good` replaced by the average of
    the good ones around them: at each level of a pyramid (2x coarser each)
    a cell counts by how many good pixels it holds, `enough` of them settle
    it, and the rest comes from the next coarser level. `top` at level
    `top_level` (2^level binned map without holes) ends the pyramid."""
    v = [np.where(good, img, 0).astype(np.float32)]
    n = [good.astype(np.float32)]
    while max(v[-1].shape) > 1 and (top_level is None or len(v) <= top_level):
        a, w = v[-1], n[-1]
        py, px = a.shape[0] % 2, a.shape[1] % 2
        if py or px:
            a, w = np.pad(a, ((0, py), (0, px))), np.pad(w, ((0, py), (0, px)))
        s = [q.reshape(q.shape[0] // 2, 2, q.shape[1] // 2, 2).sum((1, 3))
             for q in (a, w)]
        v.append(s[0])
        n.append(s[1])
    k = len(v) - 1
    if top is not None:
        cur = top[:v[k].shape[0], :v[k].shape[1]].astype(np.float32)
    else:
        tot = n[k].sum()
        cur = np.full(v[k].shape, v[k].sum() / tot if tot else 0.0, np.float32)
    for k in range(len(v) - 1, 0, -1):
        if cur.shape != v[k].shape:
            cur = _up(cur, v[k].shape)
        c = np.minimum(n[k] / enough, 1.0)
        cur = c * v[k] / np.maximum(n[k], 1e-6) + (1 - c) * cur
    up = _up(cur, img.shape) if len(v) > 1 else cur
    return np.where(good, img, up).astype(np.float32)


# ---------------------------------------------------------------------------
# One mosaic
# ---------------------------------------------------------------------------

# state bits of a pixel
DATA, FAINT, SPIKE, CORE, HOLE, GLOW, KEPT = 1, 2, 4, 8, 16, 32, 64
BLOCK = 2048


def _blocks(shape, margin, size=BLOCK):
    """(outer slices, inner slices, inner within outer) over the grid. Both
    start on multiples of COARSE."""
    for y in range(0, shape[0], size):
        for x in range(0, shape[1], size):
            i = (slice(y, min(y + size, shape[0])), slice(x, min(x + size, shape[1])))
            o = tuple(slice(max(q.start - margin, 0), min(q.stop + margin, n))
                      for q, n in zip(i, shape))
            yield o, i, tuple(slice(q.start - p.start, q.stop - p.start)
                              for q, p in zip(i, o))


def _windows(img, state, n=4, size=BLOCK):
    """The `n` best covered windows, to measure noise and profile on."""
    c = []
    for _, i, _ in _blocks(img.shape, 0, size):
        c.append((-np.count_nonzero(state[i][::8, ::8]), i))
    c.sort(key=lambda q: q[0])
    top = [i for share, i in c if share < 0.6 * c[0][0]] or [c[0][1]]
    return [np.array(img[i]) for i in top[::max(1, len(top) // n)][:n]]


class Remover:
    """Takes the stars out of one 2-D image, in place. `img` (float32, NaN =
    no data) may be a memmap; `state` is a uint8 array like it, all zero."""

    def __init__(self, img, state, cfg):
        self.img, self.state, self.cfg = img, state, cfg
        for _, i, _ in _blocks(img.shape, 0):
            state[i] = np.isfinite(img[i])
        self.noise, self.sg, self.prof = measure(_windows(img, state), cfg)
        if not self.noise > 0:
            raise ValueError("no pixel noise to measure: empty or constant image")
        self.stars = []
        self.n_faint = 0

    def run(self):
        t0 = time.time()
        _log(f"pixel noise {self.noise:.4g}, star light falls as r^{self.prof.slope:.2f}")
        m = self._map(B)
        self.stars = bright_candidates(m, self.prof, 50 * self.noise,
                                       self.cfg.bright * self.noise)
        self.stars = [s for s in self.stars if is_star(self.img, s, self.prof, self.noise)]
        low = 15 * self.noise
        for s in hollow_stars(self.img, bright_candidates(m, self.prof, low, 0), low):
            if all(math.hypot(s.x - t.x, s.y - t.y) > t.r_iso for t in self.stars):
                self.stars.append(s)
        self._faint(first=True)
        self.stars.sort(key=lambda s: -s.amp)
        self._xy = np.array([(s.x, s.y) for s in self.stars]).reshape(-1, 2)
        for i, s in enumerate(self.stars):
            self._bright(i, s)
        _log(f"{len(self.stars)} bright stars: halo, spikes and core [{time.time() - t0:.0f} s]")
        self._faint(first=False)
        self._leftovers()
        self._fill()
        _log(f"{self.n_faint} faint stars; {self.share(FAINT | SPIKE | CORE):.0%} of the "
             f"pixels filled or blank [{time.time() - t0:.0f} s]")
        return self

    def share(self, bits):
        n = d = 0
        for _, i, _ in _blocks(self.img.shape, 0):
            q = self.state[i]
            d += np.count_nonzero(q & DATA)
            n += np.count_nonzero((q & DATA > 0) & (q & bits > 0))
        return n / max(d, 1)

    def _map(self, b):
        """The whole image in b x b means."""
        ny, nx = self.img.shape[0] // b, self.img.shape[1] // b
        out = np.full((ny, nx), np.nan, np.float32)
        for _, i, _ in _blocks(self.img.shape, 0):
            c = (slice(i[0].start // b, i[0].stop // b), slice(i[1].start // b, i[1].stop // b))
            if c[0].stop > c[0].start and c[1].stop > c[1].start:
                out[c] = _bin(self.img[i], b)[0]
        return out

    def _faint(self, first):
        cfg = self.cfg
        xy = np.array([(s.y, s.x, s.r_iso) for s in self.stars if s.r_iso > 8]).reshape(-1, 3)
        t5, t8, more = float(self.prof(0.)), float(self.prof(8.)), []
        for o, i, c in _blocks(self.img.shape, 64):
            st = self.state[o]
            ok = (st & DATA > 0) & (st & (SPIKE | CORE) == 0)
            if not ok.any():
                continue
            img = np.where(ok, self.img[o], np.nan)
            y, x, _, _ = find_peaks(img, ok, cfg.nsigma, self.sg)
            if not y.size:
                continue
            h, ridge, galaxy, r8 = shapes(img, y, x, background(img, ok)[y, x], self.noise)
            keep = (ridge < .5) & ~galaxy
            g = galaxy & (ridge < .5)
            for sy, sx, r in xy:        # in a bright star's glow all is uneven
                if (o[0].start - 4 * r < sy < o[0].stop + 4 * r
                        and o[1].start - 4 * r < sx < o[1].stop + 4 * r):
                    g &= np.hypot(y + o[0].start - sy, x + o[1].start - sx) >= max(4 * r, 12)
            if first:               # the bright ones get their own fit
                # (a saturated one is brighter than its peak says)
                amp = np.where(h > 300 * self.noise, np.maximum(h / t5, r8 / t8), h / t5)
                new = keep & (amp > cfg.bright * self.noise)
                for sy, sx, r in xy:
                    if (o[0].start - r < sy < o[0].stop + r
                            and o[1].start - r < sx < o[1].stop + r):
                        q = np.hypot(y + o[0].start - sy, x + o[1].start - sx)
                        keep &= q >= max(1.1 * r, 6)
                        new &= q >= max(1.6 * r, 12)
                new &= ((y >= c[0].start) & (y < c[0].stop)
                        & (x >= c[1].start) & (x < c[1].stop))
                for k in np.flatnonzero(new):
                    more.append(Star(float(x[k] + o[1].start), float(y[k] + o[0].start),
                                     float(amp[k]), float(self.prof.radius(
                                         50 * self.noise / amp[k]))))
                # no disk where a fit will do better (also over the block edge)
                keep &= amp <= cfg.bright * self.noise
            # galaxies must not pass for a bright star's spike (first pass) or
            # for what is left of one (second)
            rg = np.clip(3 * self.prof.radius(self.noise / np.maximum(h[g] / t5, 1e-9)), 8, 60)
            m = disks(ok.shape, y[g], x[g], rg)[c]
            self.state[i] = (self.state[i] & ~np.uint8(KEPT)) | m.astype(np.uint8) * KEPT
            y, x, h = y[keep], x[keep], h[keep]
            r = np.clip(self.prof.radius(cfg.leave * self.noise
                                         / np.maximum(h / t5, 1e-9)), 2.5, 60)
            m = disks(ok.shape, y, x, r)
            self.state[i] |= m[c].astype(np.uint8) * FAINT
            self.n_faint += int(((y >= c[0].start) & (y < c[0].stop)
                                 & (x >= c[1].start) & (x < c[1].stop)).sum())
        more.sort(key=lambda q: -q.amp)
        for q in more:                  # one star, one entry
            if all(math.hypot(q.x - t.x, q.y - t.y) > max(0.9 * t.r_iso, 6)
                   for t in self.stars):
                self.stars.append(q)

    def _bright(self, i, s):
        img, state, cfg = self.img, self.state, self.cfg
        R = int(reach(s.amp, self.prof, self.noise, cfg)[1]) + 8
        a0, a1 = max(int(s.y) - R, 0), min(int(s.y) + R, img.shape[0])
        b0, b1 = max(int(s.x) - R, 0), min(int(s.x) + R, img.shape[1])
        w = np.array(img[a0:a1, b0:b1])
        st = state[a0:a1, b0:b1]
        own = np.zeros(w.shape, bool)       # its own glow outshines others' spikes
        g = 1.5 * s.r_iso
        c = np.s_[max(int(s.y - g) - a0, 0):int(s.y + g) + 2 - a0,
                  max(int(s.x - g) - b0, 0):int(s.x + g) + 2 - b0]
        yy, xx = np.ogrid[c[0].start:c[0].start + own[c].shape[0],
                          c[1].start:c[1].start + own[c].shape[1]]
        own[c] = np.hypot(yy + a0 - s.y, xx + b0 - s.x) < g
        w[(st & (FAINT | CORE | KEPT) > 0) | ((st & SPIKE > 0) & ~own)] = np.nan
        near = np.abs(self._xy[i + 1:] - (s.x, s.y)).max(1) < R
        for k in np.flatnonzero(near):      # fainter ones: where they dominate
            q = self.stars[i + 1 + k]
            r = 2.5 * q.r_iso
            c0, c1 = max(int(q.y - r) - a0, 0), max(int(q.y + r) + 2 - a0, 0)
            e0, e1 = max(int(q.x - r) - b0, 0), max(int(q.x + r) + 2 - b0, 0)
            v = w[c0:c1, e0:e1]
            if v.size:
                yy, xx = np.ogrid[c0:c0 + v.shape[0], e0:e0 + v.shape[1]]
                dq = np.hypot(yy + a0 - q.y, xx + b0 - q.x)
                ds = np.hypot(yy + a0 - s.y, xx + b0 - s.x)
                v[(dq < r) & (dq / q.r_iso < ds / s.r_iso)] = np.nan
        s.x, s.y = s.x - b0, s.y - a0
        fit_bright(w, s, self.prof, self.noise, cfg)
        s.x, s.y = s.x + b0, s.y + a0
        del w
        for y in range(a0, a1, BLOCK):
            for x in range(b0, b1, BLOCK):
                z = s.on(y, min(y + BLOCK, a1), x, min(x + BLOCK, b1))
                if z is None:
                    continue
                sl, halo, mask, core = z
                sl = tuple(slice(q.start + d, q.stop + d) for q, d in zip(sl, (y, x)))
                img[sl] -= halo
                if s.r_core <= (cfg.blank_radius or np.inf):
                    # a guide window or saturated hole inside a star goes too
                    state[sl] |= core.astype(np.uint8) * DATA
                state[sl] |= (mask.astype(np.uint8) * SPIKE | core.astype(np.uint8) * CORE
                              | (halo > self.noise).astype(np.uint8) * GLOW)
                if cfg.blank_radius and s.r_core > cfg.blank_radius:
                    state[sl] |= core.astype(np.uint8) * HOLE
        s.spikes = s.rays = None            # large, and no longer needed

    def _leftovers(self):
        """Mask what still stands out, up or down, where a bright star was."""
        for o, i, c in _blocks(self.img.shape, 64):
            st = self.state[o]
            if not (st & (GLOW | SPIKE | CORE)).any():
                continue
            good = st & (DATA | FAINT | SPIKE | CORE) == DATA
            v = np.where(good, self.img[o], np.nan)
            d = np.where(good, v - background(v, good), 0)
            m = nd.gaussian_filter(d, 2) / np.maximum(
                nd.gaussian_filter(good.astype(np.float32), 2), .05)
            zone = nd.binary_dilation(st & (GLOW | SPIKE | CORE) > 0, iterations=3)
            lim = np.where(st & KEPT > 0, np.inf, 1.2 * self.noise)
            bad = nd.binary_dilation(zone & ((m > lim) | (m < -1.2 * self.noise)),
                                     iterations=2)
            self.state[i] |= bad[c].astype(np.uint8) * SPIKE

    def _fill(self):
        """Fill in place, block by block; a map of the whole image is behind
        the blocks, so there are no seams."""
        img, state, cfg = self.img, self.state, self.cfg
        b = COARSE
        ny, nx = -(-img.shape[0] // b), -(-img.shape[1] // b)
        tot, num = np.zeros((ny, nx), np.float32), np.zeros((ny, nx), np.float32)
        good_of = lambda q: q & (DATA | FAINT | SPIKE | CORE) == DATA
        for _, i, _ in _blocks(img.shape, 0):
            g = good_of(state[i])
            v = np.where(g, img[i], 0)
            py, px = -v.shape[0] % b, -v.shape[1] % b
            c = np.s_[i[0].start // b:-(-i[0].stop // b), i[1].start // b:-(-i[1].stop // b)]
            for acc, q in ((tot, v), (num, g.astype(np.float32))):
                q = np.pad(q, ((0, py), (0, px)))
                acc[c] = q.reshape(q.shape[0] // b, b, q.shape[1] // b, b).sum((1, 3))
        top = fill(tot / np.maximum(num, 1), num > 12)
        out = []            # neighbours still need the pixels as they are
        for o, i, c in _blocks(img.shape, 64):
            st = state[o]
            good = good_of(st)
            need = (st & DATA > 0) & ~good
            if not need[c].any():
                continue
            t = top[o[0].start // b:-(-o[0].stop // b), o[1].start // b:-(-o[1].stop // b)]
            v = np.where(good, img[o], 0)
            f = fill(v, good, top=t, top_level=int(math.log2(b)))
            if cfg.noise:
                f = np.where(good, f, f + self._noise_like(v, good, f, i))
            f[st & HOLE > 0] = np.nan
            out.append((i, need[c], f[c][need[c]]))
        for i, m, v in out:
            q = np.array(img[i])
            q[m] = v
            img[i] = q

    def _noise_like(self, v, good, f, i):
        """Noise like that of the good pixels: their scatter in 128 px boxes
        and their correlation from pixel to pixel."""
        d = np.where(good, v - nd.gaussian_filter(f, 3), 0)
        # the smoothed image holds a little of the pixel's own noise
        s, ys, xs = _local_sigma(d, good, 0.0)
        s = np.where(s > 0, s, self.noise).astype(np.float32)
        full = nd.zoom(s, [n / k for n, k in zip(v.shape, s.shape)], order=1,
                       mode='nearest', grid_mode=True)[:v.shape[0], :v.shape[1]]
        both = good[:, 1:] & good[:, :-1]
        dx = _mad((v[:, 1:] - v[:, :-1])[both][::7]) if both.any() else 0.0
        rho = 1 - 0.5 * (dx / max(_mad(d[good][::7]), 1e-12)) ** 2 if good.any() else 0
        rng = np.random.default_rng([self.cfg.seed, i[0].start, i[1].start])
        n = rng.standard_normal(v.shape, np.float32)
        if rho > 0.05:
            n = nd.gaussian_filter(n, 1 / math.sqrt(-4 * math.log(min(rho, .9))), mode='wrap')
            n /= n.std()
        return n * full

    def mask(self, sl):
        """STARMASK of a region: 0 as observed (or no data), 1 filled, 2 blank."""
        q = self.state[sl]
        m = np.where(q & (FAINT | SPIKE | CORE) > 0, FILLED, 0)
        m[q & HOLE > 0] = BLANK
        m[q & DATA == 0] = 0
        return m.astype(np.uint8)

    def rows(self, wcs=None):
        """One dict per bright star."""
        out = []
        for s in self.stars:
            r = dict(x=round(s.x, 2), y=round(s.y, 2))
            if wcs is not None:
                ra, dec = wcs.all_pix2world(s.x, s.y, 0)
                r.update(ra=round(float(ra), 7), dec=round(float(dec), 7))
            hole = bool(self.cfg.blank_radius and s.r_core > self.cfg.blank_radius)
            r.update(core_px=round(s.r_core, 1), halo_px=round(s.r_halo, 1),
                     spikes_px=round(s.r_spike, 1), core='blank' if hole else 'filled')
            out.append(r)
        return out


# ---------------------------------------------------------------------------
# Folders and files
# ---------------------------------------------------------------------------

def _cards(cfg):
    return [('STARSOUT', True, 'Stars removed by roman-remove-stars'),
            ('STARNSIG', cfg.nsigma, 'Detection limit of the faint stars [sigma]'),
            ('STARBLNK', cfg.blank_radius, 'Star cores wider than this left blank [px]'),
            ('STARNOIS', cfg.noise, 'Noise added to the filled pixels')]


def default_out(path):
    """<parent>_nostars/<folder>: the same folder names under a new parent,
    so a colour-settings file finds either set."""
    path = os.path.abspath(path)
    return os.path.join(os.path.dirname(path) + '_nostars', os.path.basename(path))


def remove_from_mosaic(path, out_dir=None, cfg=None, *, hips=True, png=True,
                       overwrite=False):
    """Starless copy of the roman-mosaic folder `path` in `out_dir` (default
    `default_out(path)`). Returns the new folder."""
    from roman_mosaic import MosaicProducts, render_tiles
    cfg = cfg or Config()
    mp = MosaicProducts(path)
    if not mp.has_pixels:
        raise ValueError(f"{path}: no full-resolution tiles (made with --tile-size 0?)")
    if mp.header.get('STARSOUT'):
        raise ValueError(f"{path}: its stars are already removed")
    out = os.path.abspath(out_dir or default_out(mp.root))
    if out == mp.root:
        raise ValueError("the output folder is the input folder")
    if os.path.isdir(out) and os.listdir(out):
        if not overwrite:
            raise FileExistsError(f"{out} exists (--overwrite to replace it)")
        if not os.path.exists(os.path.join(out, 'removed_stars.csv')):
            raise FileExistsError(f"{out} was not made by roman-remove-stars: not replaced")
    t0 = time.time()
    _log(f"{mp.label}: {mp.grid.nx}x{mp.grid.ny} px, {len(mp.tiles)} tile(s) -> {out}")
    tmp = tempfile.mkdtemp(prefix='roman_nostars_')
    try:
        shape = (mp.grid.ny, mp.grid.nx)
        img = np.memmap(os.path.join(tmp, 'img'), np.float32, 'w+', shape=shape)
        state = np.memmap(os.path.join(tmp, 'state'), np.uint8, 'w+', shape=shape)
        for _, i, _ in _blocks(shape, 0, 4096):
            img[i] = mp.load(1, (i[1].start, i[1].stop, i[0].start, i[0].stop), quiet=True)[0]
        rem = Remover(img, state, cfg).run()
        if os.path.isdir(out):
            shutil.rmtree(out)
        os.makedirs(os.path.join(out, 'tiles'))
        for f, x0, y0, nx, ny in mp.tiles:
            sl = np.s_[y0:y0 + ny, x0:x0 + nx]
            _write_tile(f, os.path.join(out, 'tiles', os.path.basename(f)),
                        np.array(img[sl]), rem.mask(sl), cfg)
        _write_stars(os.path.join(out, 'removed_stars.csv'), rem.rows(mp.grid.wcs))
        del rem, img, state
    finally:
        shutil.rmtree(tmp, ignore_errors=True)
    for f in (glob.glob(os.path.join(mp.root, '*.csv'))
              + glob.glob(os.path.join(mp.root, '*_nexp_bin*.png'))):
        shutil.copy2(f, out)
    for b in sorted(mp.binned) or [None]:
        if b is None and not png:
            break
        png_path = render_tiles(out, bin_=b or 'auto', fits_out=b is not None,
                                tool='roman-remove-stars')
        if not png:
            os.remove(png_path)
        new = os.path.join(out, f'{mp.label}_bin{b}.fits')
        if b is not None and os.path.exists(new):
            with fits.open(mp.binned[b]) as h:      # its NEXP map
                for q in h[1:]:
                    fits.append(new, q.data, q.header)
    if hips:
        from roman_hips import export_mosaic
        export_mosaic(out)
    _log(f"{mp.label}: done in {(time.time() - t0) / 60:.1f} min")
    return out


def _write_tile(src, dst, sci, mask, cfg):
    """The tile `src` with new SCI pixels and a STARMASK extension. The other
    extensions are copied byte for byte, compressed ones too."""
    from roman_fits import _write_hdulist
    from roman_mosaic import _sci_hdu
    with fits.open(src) as h, fits.open(src, disable_image_compression=True) as raw:
        old = _sci_hdu(h)
        k = next(j for j, q in enumerate(h) if q is old)
        hdr = old.header.copy()
        for c in _cards(cfg):
            hdr[c[0]] = c[1:]
        packed = isinstance(old, fits.CompImageHDU)
        opts = dict(compression_type='RICE_1', tile_shape=(256, 256))
        if packed:
            new = fits.CompImageHDU(sci, hdr, name=old.name, **opts)
            m = fits.CompImageHDU(mask, name='STARMASK', **opts)
        else:
            new = (fits.PrimaryHDU if k == 0 else fits.ImageHDU)(sci, hdr)
            m = fits.ImageHDU(mask, name='STARMASK')
        m.header['COMMENT'] = '0 as observed, 1 star removed and filled, 2 left blank'
        _write_hdulist(fits.HDUList([new if j == k else q for j, q in enumerate(raw)] + [m]), dst)


def _write_stars(path, rows):
    keys = ['x', 'y', 'ra', 'dec', 'core_px', 'halo_px', 'spikes_px', 'core']
    with open(path, 'w', newline='') as f:
        w = csv.DictWriter(f, fieldnames=keys, restval='')
        w.writeheader()
        w.writerows(rows)


def remove_from_fits(path, out=None, cfg=None, *, overwrite=False):
    """The same for one 2-D FITS image: <name>_nostars.fits."""
    from astropy.wcs import WCS
    from roman_fits import _write_hdulist
    cfg = cfg or Config()
    base = os.path.basename(path)
    for e in ('.gz', '.fz', '.fits', '.fit'):
        base = base.removesuffix(e)
    out = out or os.path.join(os.path.dirname(os.path.abspath(path)), base + '_nostars.fits')
    if os.path.exists(out) and not overwrite:
        raise FileExistsError(f"{out} exists (--overwrite to replace it)")
    with fits.open(path) as h:
        q = next((q for q in h if q.is_image and q.data is not None and q.data.ndim == 2), None)
        if q is None:
            raise ValueError(f"{path}: no 2-D image")
        img, hdr = np.array(q.data, np.float32), q.header.copy()
    rem = Remover(img, np.zeros(img.shape, np.uint8), cfg).run()
    w = WCS(hdr)
    for c in _cards(cfg):
        hdr[c[0]] = c[1:]
    for k in ('XTENSION', 'PCOUNT', 'GCOUNT', 'EXTNAME'):
        hdr.remove(k, ignore_missing=True)
    _write_hdulist(fits.HDUList([
        fits.PrimaryHDU(img, hdr),
        fits.ImageHDU(rem.mask(np.s_[:, :]), name='STARMASK')]), out)
    _write_stars(out.removesuffix('.fits') + '_removed_stars.csv',
                 rem.rows(w if w.has_celestial else None))
    _log(f"wrote {out}")
    return out


def _find(path):
    """The mosaic folders of PATH: itself, or its subfolders."""
    if glob.glob(os.path.join(path, 'tiles', '*.fits*')):
        return [os.path.abspath(path)]
    return sorted({os.path.dirname(os.path.dirname(os.path.abspath(f)))
                   for f in glob.glob(os.path.join(path, '*', 'tiles', '*.fits*'))})


@roman_cmdlog.logged('roman-remove-stars')
def main(argv=None):
    d = Config()
    p = argparse.ArgumentParser(
        prog='roman-remove-stars',
        description="Copies of mosaics without the stars (halos and spikes too), "
                    "to set the colours of a composite on. For looking, not for measuring.")
    p.add_argument('paths', nargs='+', metavar='PATH',
                   help="roman-mosaic folder(s), a folder of them, or 2-D FITS image(s).")
    p.add_argument('--out-dir', metavar='DIR',
                   help="Parent of the new folders (default: the input's parent + '_nostars'; "
                        "a FITS image: next to it).")
    p.add_argument('--nsigma', type=float, default=d.nsigma, metavar='N',
                   help="Remove faint stars down to N sigma (default %(default)g).")
    p.add_argument('--blank-radius', type=float, default=d.blank_radius, metavar='PX',
                   help="A star whose unusable core is wider than this radius leaves a blank "
                        "disk; smaller cores are filled (default %(default)g; 0 = fill all).")
    p.add_argument('--no-noise', action='store_true',
                   help="Leave the filled pixels smooth (default: noise like their neighbours').")
    p.add_argument('--no-hips', action='store_true', help="Do not write the HiPS.")
    p.add_argument('--no-png', action='store_true', help="Do not write the PNG.")
    p.add_argument('--overwrite', action='store_true',
                   help="Replace an earlier result of this tool.")
    a = p.parse_args(argv)
    if not a.nsigma > 0 or a.blank_radius < 0:
        p.error("--nsigma must be above 0 and --blank-radius not negative")
    cfg = Config(nsigma=a.nsigma, blank_radius=a.blank_radius, noise=not a.no_noise)
    todo = []
    for q in a.paths:
        q = os.path.expanduser(q)
        if os.path.isfile(q):
            todo.append(q)
            continue
        found = _find(q)
        if not found:
            p.error(f"{q}: no roman-mosaic tiles found")
        todo += found
    failed = 0
    for q in todo:
        try:
            name = os.path.basename(q)
            if os.path.isfile(q):
                out = None
                if a.out_dir:
                    os.makedirs(a.out_dir, exist_ok=True)
                    out = os.path.join(a.out_dir, name.split('.fits')[0] + '_nostars.fits')
                remove_from_fits(q, out, cfg, overwrite=a.overwrite)
            else:
                remove_from_mosaic(q, a.out_dir and os.path.join(a.out_dir, name), cfg,
                                   hips=not a.no_hips, png=not a.no_png,
                                   overwrite=a.overwrite)
        except (ValueError, OSError) as e:
            _log(f"{q}: {e}")
            failed += 1
    return 1 if failed else 0


if __name__ == '__main__':
    raise SystemExit(main())
