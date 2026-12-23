"""Colour cutouts of the 1084 satjump mosaics with the Pixel Clarity colour scaling.

Colour = the Pixel Clarity colour-settings JSON, applied by roman_pixclarity.ColorScheme.render
(lo/hi -> stretch curve -> mix -> 8-bit -> 'look' saturation), the same code roman-zoom uses.
Each filter is cut from its full-resolution `*_bin1.fits` around the box, resampled onto a
north-up / east-left TAN grid at the native pixel size (bilinear), then drawn with RA/Dec axes,
N/E compass and a 1' bar (the layout of Pixel Clarity's exported patchN_figure.png).

  python scripts/fig1084/cutout_color_figure.py --box 1 --out OUT_STEM      # patch 1
  python scripts/fig1084/cutout_color_figure.py --box 2 --out OUT_STEM      # patch 2
  --box RA0h RA1h DEC0 DEC1 for any other region; --color-json to use another look.
JSON default: color_png/patch_color.json (extracted from patch1_figure.png's metadata).
"""
import argparse, glob, os, numpy as np
import matplotlib; matplotlib.use('Agg')
import matplotlib.pyplot as plt, matplotlib.patheffects as pe
from astropy.io import fits
from astropy.wcs import WCS, utils as wutils
from reproject import reproject_interp
from roman_pixclarity import ColorScheme

S = 's3-nexus/01084/mosaics_full_satjump_20261212'
BOXES = {1: (17.680444, 17.664519, 73.080916, 73.148747),     # Pixel Clarity patch1/2_figure.png, tick-read
         2: (17.570630, 17.555584, 72.936806, 73.001356)}

ap = argparse.ArgumentParser()
ap.add_argument('--box', nargs='+', default=['1'], help='1, 2 or RA0h RA1h DEC0 DEC1')
ap.add_argument('--color-json', default=f'{S}/color_png/patch_color.json')
ap.add_argument('--mosaics', default=S)
ap.add_argument('--out', required=True, help='output stem (.png and .pdf are written)')
ap.add_argument('--bar', type=float, default=1.0, help='scale bar, arcmin')
ap.add_argument('--width', type=float, default=10.0, help='figure width, inches')
ap.add_argument('--dpi', type=int, default=300)
ap.add_argument('--usm', type=float, nargs=2, default=None, metavar=('SIGMA_PX', 'AMOUNT'))
a = ap.parse_args()
r0, r1, d0, d1 = BOXES[int(a.box[0])] if len(a.box) == 1 else map(float, a.box)
r0, r1 = sorted((15 * r0, 15 * r1))

cs = ColorScheme.load(a.color_json)
print(cs.describe())
# target grid: north-up, east-left, native pixel size, centred on the box
ra_c, de_c = (r0 + r1) / 2, (d0 + d1) / 2
lab0 = [p for p in glob.glob(f'{a.mosaics}/filter_*/filter_*_bin1.fits')][0]
ps = np.sqrt(abs(np.linalg.det(WCS(fits.getheader(lab0)).pixel_scale_matrix)))     # deg/px
nx = int(np.ceil((r1 - r0) * np.cos(np.radians(de_c)) / ps)) + 1
ny = int(np.ceil((d1 - d0) / ps)) + 1
tw = WCS(naxis=2); tw.wcs.ctype = ['RA---TAN', 'DEC--TAN']; tw.wcs.crval = [ra_c, de_c]
tw.wcs.crpix = [(nx + 1) / 2, (ny + 1) / 2]; tw.wcs.cdelt = [-ps, ps]

pix = []
for ch in cs.channels:
    f = ch.raw['filter']
    path = glob.glob(f'{a.mosaics}/filter_{f}_n*/filter_{f}_n*_bin1.fits')[0]
    with fits.open(path, memmap=True) as h:
        w = WCS(h[0].header)
        # bounding box of the target grid in this mosaic's pixels (+ margin), then reproject only that
        X, Y = w.wcs_world2pix(*tw.wcs_pix2world([0, nx - 1, 0, nx - 1], [0, 0, ny - 1, ny - 1], 0), 0)
        m = 20
        x0, x1 = int(max(X.min() - m, 0)), int(min(X.max() + m, h[0].data.shape[1]))
        y0, y1 = int(max(Y.min() - m, 0)), int(min(Y.max() + m, h[0].data.shape[0]))
        cut = np.asarray(h[0].data[y0:y1, x0:x1], np.float32)
        wc = w.slice((slice(y0, y1), slice(x0, x1)))
    out, _ = reproject_interp((cut, wc), tw, shape_out=(ny, nx), order='bilinear')
    print(f, path.split('/')[-1], cut.shape, np.nanpercentile(out, [5, 50, 95]).round(3), flush=True)
    pix.append([out.astype(np.float32)])
rgb, ok = cs.render(pix, usm=tuple(a.usm) if a.usm else None)

plt.rcParams.update({'font.family': 'serif', 'mathtext.fontset': 'dejavuserif'})
fig = plt.figure(figsize=(a.width, a.width * 0.87 * ny / nx + 1.0), facecolor='white')
ax = fig.add_axes([0.11, 0.09, 0.87, 0.89], projection=tw)
ax.imshow(rgb, origin='lower', interpolation='nearest')
for c, lab in zip(ax.coords, ['Right Ascension (ICRS)', 'Declination (ICRS)']):
    c.set_axislabel(lab); c.set_ticks_position('bl'); c.set_ticklabel(size=9)
    c.display_minor_ticks(True)
    c.set_ticks(color='w', size=6); c.set_minor_frequency(5)
ax.coords[0].set_major_formatter('hh:mm:ss'); ax.coords[1].set_major_formatter('dd:mm:ss')
# compass
L = 0.07 * nx; xa, ya = 0.08 * nx + L, ny - 0.08 * nx - L
ra, de = tw.wcs_pix2world(xa, ya, 0)
for dra, dde, t in [(0, 1, 'N'), (1 / np.cos(np.radians(de)), 0, 'E')]:
    xx, yy = tw.wcs_world2pix(ra + dra / 60, de + dde / 60, 0)
    v = np.array([xx - xa, yy - ya]); v = L * v / np.hypot(*v)
    ax.annotate('', (xa + v[0], ya + v[1]), (xa, ya), arrowprops=dict(arrowstyle='-|>', color='w', lw=1.5))
    ax.text(xa + 1.25 * v[0], ya + 1.25 * v[1], t, color='w', ha='center', va='center', fontsize=12,
            path_effects=[pe.withStroke(linewidth=2, foreground='k')])
Lb = a.bar / 60 / ps
ax.plot([0.03 * nx, 0.03 * nx + Lb], [0.04 * ny] * 2, 'w-', lw=2.5)
ax.text(0.03 * nx + Lb / 2, 0.055 * ny, f"{a.bar:g}′", color='w', ha='center', fontsize=12,
        path_effects=[pe.withStroke(linewidth=2, foreground='k')])
fig.savefig(a.out + '.png', dpi=a.dpi, facecolor='white'); fig.savefig(a.out + '.pdf', dpi=a.dpi, facecolor='white')
print('wrote', a.out + '.png/.pdf', f'{nx}x{ny} px')
