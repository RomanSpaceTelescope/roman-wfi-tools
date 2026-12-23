"""Compare two pilot mosaics (overlap vs overlap-gain): bin the difference and the ratio."""
import sys, numpy as np, matplotlib; matplotlib.use('Agg')
import matplotlib.pyplot as plt
from astropy.io import fits
plt.rcParams['font.family'] = 'serif'
R = '/mnt/smdc-rom-com-ops/rrn-ops/mrizzo/01089/mosaics/'
B = 32
def binned(p):
    d = fits.getdata(p, 0, memmap=True); n = (d.shape[0]//B)*B, (d.shape[1]//B)*B
    out = np.full((n[0]//B, n[1]//B), np.nan, 'f4')
    for i in range(0, n[0]//B, 32):
        blk = np.asarray(d[i*B:min((i+32)*B, n[0]), :n[1]], 'f4')
        blk = blk.reshape(-1, B, n[1]//B, B)
        out[i:i+blk.shape[0]] = np.nanmedian(blk.transpose(0,2,1,3).reshape(blk.shape[0], n[1]//B, -1), axis=2)
    return out
fig, ax = plt.subplots(2, 4, figsize=(18, 9))
for k, f in enumerate(['F062', 'F106', 'F184', 'F213']):
    a = binned(f'{R}ep9_pass2_pilot/filter_{f}_n84/filter_{f}_n84_bin1.fits')
    b = binned(f'{R}ep9_pass2_pilot_gain/filter_{f}_n84/filter_{f}_n84_bin1.fits')
    d = b - a; ok = np.isfinite(d)
    sky = np.nanmedian(a)
    print(f, 'sky(overlap)=%.4f  diff median %.5f  rms %.5f  p2-98 [%.5f, %.5f] MJy/sr' %
          (sky, np.nanmedian(d), np.nanstd(d[ok]), *np.nanpercentile(d, [2, 98])))
    lim = np.nanpercentile(np.abs(d), 98)
    im = ax[0, k].imshow(d, origin='lower', cmap='RdBu_r', vmin=-lim, vmax=lim)
    ax[0, k].set_title(f'{f}: gain − plain overlap (MJy/sr, bin {B})'); plt.colorbar(im, ax=ax[0, k], fraction=.046)
    m = ok & (a > sky + 20*np.nanstd(a[ok & (a < sky+1)]))
    ax[1, k].hist(d[ok].ravel(), bins=200, range=(-lim*1.5, lim*1.5), color='k'); ax[1, k].set_xlabel('difference (MJy/sr)')
    ax[1, k].set_title('all binned px; sky %.3f' % sky)
fig.tight_layout(); fig.savefig('/home/mrizzo/roman-mast-tools/notes/figures/mosaic1089/pilot_overlap_vs_gain.png', dpi=110)
