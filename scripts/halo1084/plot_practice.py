"""Money plot for the 1084 halo practice: raw crop vs halo-subtracted crop.

    python scripts/halo1084/plot_practice.py PRACTICE_DIR OUT.png

PRACTICE_DIR holds star{A,B}_{F158,F184}/mosaic_{raw,halo}/**/*_bin1.fits.
Row per crop: raw | halo | raw - halo (same asinh stretch), and per-ring statistics
around the Gaia position: median (halo level) and the spread between 16 azimuth
sectors (a straight step = sectors disagree at the same radius).
"""
import glob, os, sys
import numpy as np
import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt
from astropy.io import fits
from astropy.wcs import WCS

plt.rcParams.update({'font.family': 'serif', 'font.size': 9})
STARS = {'A': (264.961734, 72.964733, 'G = 8.19'), 'B': (266.220285, 73.162879, 'G = 8.82')}


def load(d):
    f = sorted(glob.glob(os.path.join(d, '**', '*_bin1.fits'), recursive=True))[0]
    with fits.open(f) as h:
        hd = [x for x in h if x.data is not None and x.data.ndim == 2][0]
        return np.array(hd.data, np.float32), WCS(hd.header)


def rings(img, x0, y0, rmax, nsec=16, dr=20):
    yy, xx = np.indices(img.shape)
    r = np.hypot(xx - x0, yy - y0); th = np.arctan2(yy - y0, xx - x0)
    sec = ((th + np.pi) / (2 * np.pi) * nsec).astype(int) % nsec
    ok = np.isfinite(img) & (img != 0)
    edges = np.arange(40, rmax, dr); med, spr = [], []
    for a, b in zip(edges[:-1], edges[1:]):
        m = ok & (r >= a) & (r < b)
        s = [np.median(img[m & (sec == k)]) for k in range(nsec) if (m & (sec == k)).sum() > 30]
        med.append(np.median(img[m]) if m.sum() else np.nan)
        spr.append(np.std(s) if len(s) > 4 else np.nan)
    return 0.5 * (edges[:-1] + edges[1:]), np.array(med), np.array(spr)


def main(pdir, out):
    crops = sorted(glob.glob(os.path.join(pdir, 'star*_F*')))
    crops = [c for c in crops if glob.glob(c + '/mosaic_halo/**/*_bin1.fits', recursive=True)]
    fig, axs = plt.subplots(len(crops), 4, figsize=(15, 3.7 * len(crops)), squeeze=False)
    for row, c in zip(axs, crops):
        tag = os.path.basename(c); s = tag[4]
        raw, w = load(c + '/mosaic_raw'); hal, _ = load(c + '/mosaic_halo')
        ny = min(raw.shape[0], hal.shape[0]); nx = min(raw.shape[1], hal.shape[1])
        raw, hal = raw[:ny, :nx], hal[:ny, :nx]
        x0, y0 = w.all_world2pix(STARS[s][0], STARS[s][1], 0)
        sky = np.nanmedian(hal[np.isfinite(hal) & (hal != 0)])
        sig = 1.4826 * np.nanmedian(np.abs(hal[np.isfinite(hal) & (hal != 0)] - sky))
        st = lambda a: np.arcsinh((a - sky) / (3 * sig))
        kw = dict(origin='lower', cmap='gray', vmin=-1, vmax=6)
        row[0].imshow(st(raw), **kw); row[0].set_title(f'{tag} raw ({STARS[s][2]})')
        row[1].imshow(st(hal), **kw); row[1].set_title('halo removed per L2')
        d = raw - hal
        row[2].imshow(np.arcsinh(d / (3 * sig)), origin='lower', cmap='magma', vmin=0, vmax=6)
        row[2].set_title('raw − halo (model removed)')
        for a in row[:3]:
            a.plot(x0, y0, '+', c='c', ms=8); a.set_xticks([]); a.set_yticks([])
        rmax = 0.5 * min(nx, ny)
        for img, lab, col in [(raw, 'raw', 'C3'), (hal, 'halo removed', 'C0')]:
            rr, med, spr = rings(img, x0, y0, rmax)
            row[3].plot(rr * 0.11 / 60, (med - sky) / sig, '-', c=col, label=f'{lab}: ring median')
            row[3].plot(rr * 0.11 / 60, spr / sig, '--', c=col, label=f'{lab}: sector spread')
        row[3].set_yscale('symlog', linthresh=1); row[3].axhline(0, c='k', lw=0.5)
        row[3].set_xlabel('radius (arcmin)'); row[3].set_ylabel('above sky (σ of sky)')
        row[3].legend(fontsize=7)
    fig.tight_layout(); fig.savefig(out, dpi=110); print(out)


if __name__ == '__main__':
    main(*sys.argv[1:])
