"""Block-average a roman-mosaic bin-1 FITS (SCI + NEXP) by B, ignoring NaNs.
usage: bin_mosaic.py MOSAIC_DIR [B=8]  ->  <dir>/<label>_bin<B>.fits (+ NEXP ext)"""
import sys, os, glob
sys.path.insert(0, "/home/mrizzo/roman-mast-tools")
import numpy as np
from astropy.io import fits
from astropy.wcs import WCS
import roman_mosaic as rm

d = sys.argv[1].rstrip('/'); B = int(sys.argv[2]) if len(sys.argv) > 2 else 8
lab = os.path.basename(d)
src = os.path.join(d, f'{lab}_bin1.fits')
out = os.path.join(d, f'{lab}_bin{B}.fits')
with fits.open(src, memmap=True) as h:
    ny, nx = h[0].data.shape
    my, mx = ny // B, nx // B
    sci = np.full((my, mx), np.nan, np.float32); nex = np.zeros((my, mx), np.float32)
    for j in range(0, my, 64):          # 64 binned rows at a time
        j1 = min(j + 64, my)
        a = np.asarray(h[0].data[j*B:j1*B, :mx*B], np.float32).reshape(j1-j, B, mx, B)
        n = np.asarray(h[1].data[j*B:j1*B, :mx*B], np.float32).reshape(j1-j, B, mx, B)
        with np.errstate(all='ignore'):
            sci[j:j1] = np.nanmean(a, axis=(1, 3))
            nex[j:j1] = np.nanmean(n, axis=(1, 3))
    hd = h[0].header
    w = rm._binned_wcs(WCS(hd), B)
    hh = w.to_header(); hh['BUNIT'] = hd.get('BUNIT', 'MJy/sr'); hh['FILTER'] = hd.get('FILTER', '')
    hh['NCOMBINE'] = hd.get('NCOMBINE', 0); hh['BINFACT'] = B
fits.HDUList([fits.PrimaryHDU(sci, hh), fits.ImageHDU(nex, hh, name='NEXP')]).writeto(out, overwrite=True)
print(out, sci.shape)
