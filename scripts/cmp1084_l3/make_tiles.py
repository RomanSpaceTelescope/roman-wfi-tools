"""Turn the 9 f158_v2 skycell coadds into roman-mosaic-style tiles (2x2 binned -> 0.11"/px)
so roman-phot --mosaic-dir treats them like ours. Weight 0 -> NaN / NEXP 0."""
import glob, numpy as np, asdf, warnings, os, sys
warnings.filterwarnings('ignore')
from astropy.io import fits
from astropy.wcs import WCS
A='s3-eschlafly/01084/f158_v2'; OUT=sys.argv[1]; os.makedirs(OUT+'/tiles',exist_ok=True)
def rd(af,n): return np.asarray(af._blocks.blocks[n['source']].data).view('<f4').reshape(n['shape']).astype('f4')
B=2
for i,d in enumerate(sorted(glob.glob(A+'/*/'))):
    nm=d.rstrip('/').split('/')[-1]
    af=asdf.open(glob.glob(d+'*.asdf')[0],lazy_load=True,memmap=True,_force_raw_types=True); f=af['roman']
    wi=f['meta']['wcsinfo']; dat=rd(af,f['data']); err=rd(af,f['err']); wgt=rd(af,f['weight'])
    n=dat.shape[0]//B; bad=~(wgt>0)|~np.isfinite(dat)|~np.isfinite(err)
    dat=np.where(bad,np.nan,dat); err=np.where(bad,np.nan,err)
    s=dat.reshape(n,B,n,B).mean(axis=(1,3)); e=err.reshape(n,B,n,B).mean(axis=(1,3))
    ne=(~bad).reshape(n,B,n,B).all(axis=(1,3)).astype('i2')
    th=np.deg2rad(wi['orientation']); sc=wi['pixel_scale']*B
    R=np.array([[np.cos(th),-np.sin(th)],[np.sin(th),np.cos(th)]])
    w=WCS(naxis=2); w.wcs.ctype=['RA---TAN','DEC--TAN']; w.wcs.crval=[wi['ra'],wi['dec']]
    w.wcs.crpix=[(n+1)/2,(n+1)/2]; w.wcs.cd=sc*np.array([[-1,0],[0,1]])@R
    h=w.to_header(); 
    for k,v in dict(MOSX0=i*10**5,MOSY0=0,MOSNX=9*10**5,MOSNY=n,FILTER='F158',PROGRAM=1084,NCOMBINE=192,MOSLABEL='mast_skycell_f158_v2',BUNIT='MJy/sr').items(): h[k]=v
    hd=fits.HDUList([fits.PrimaryHDU(s,h),fits.ImageHDU(e,h,name='ERR'),fits.ImageHDU(ne,h,name='NEXP')])
    hd.writeto(f'{OUT}/tiles/mast_F158_x{i:02d}y00.fits',overwrite=True)
    print(nm,'->',i,np.nanmedian(s),flush=True)
