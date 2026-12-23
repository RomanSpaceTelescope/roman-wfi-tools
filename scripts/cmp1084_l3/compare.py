"""Compare MAST-style skycell coadds (eschlafly f158_v2) with our roman-mosaic F158 (bin8).
Skycell 5000x5000 @0.055" is binned 8x8 -> 625x625, our bin8 mosaic reprojected onto it."""
import sys, glob, numpy as np, asdf, warnings
warnings.filterwarnings('ignore')
from astropy.io import fits
from astropy.wcs import WCS
from reproject import reproject_interp
import matplotlib; matplotlib.use('Agg'); import matplotlib.pyplot as plt
plt.rcParams['font.family']='serif'
A='s3-eschlafly/01084/f158_v2'; B='s3-nexus/01084/mosaics_full_satjump_20261212/filter_F158_n213/filter_F158_n213_bin8.fits'
OUT='notes/figures/cmp1084_l3'
hb=fits.open(B)[0]; wb=WCS(hb.header); ours=hb.data.astype('f4')
BIN=8
def skywcs(wi, n):
    # TAN centred on skycell centre; validated against s_region corners
    th=np.deg2rad(wi['orientation']); s=wi['pixel_scale']*BIN
    w=WCS(naxis=2); w.wcs.ctype=['RA---TAN','DEC--TAN']
    w.wcs.crval=[wi['ra'],wi['dec']]; w.wcs.crpix=[(n+1)/2,(n+1)/2]
    R=np.array([[np.cos(th),-np.sin(th)],[np.sin(th),np.cos(th)]])
    w.wcs.cd=s*np.array([[-1,0],[0,1]])@R
    return w
def rd(af,n):
    return np.asarray(af._blocks.blocks[n['source']].data).view('<f4').reshape(n['shape']).astype('f4')
rows=[]; fig,ax=plt.subplots(3,9,figsize=(27,9))
for i,d in enumerate(sorted(glob.glob(A+'/*/'))):
    nm=d.rstrip('/').split('/')[-1]
    af=asdf.open(glob.glob(d+'*.asdf')[0],lazy_load=True,memmap=True,_force_raw_types=True); f=af['roman']
    wi=f['meta']['wcsinfo']; dat=rd(af,f['data']); wgt=rd(af,f['weight'])
    n=dat.shape[0]//BIN; dat=np.where(wgt>0,dat,np.nan)[:n*BIN,:n*BIN]
    sb=np.nanmean(dat.reshape(n,BIN,n,BIN),axis=(1,3))
    w=skywcs(wi,n)
    # sanity: corner check
    c=w.pixel_to_world_values([0.5,n+.5],[0.5,n+.5]); 
    rp,_=reproject_interp((ours,wb),w,shape_out=(n,n))
    ok=np.isfinite(sb)&np.isfinite(rp)&(sb!=0)
    dd=(sb-rp)[ok]; med=np.nanmedian(dd); mad=1.4826*np.nanmedian(abs(dd-med))
    # bright-source flux ratio
    b=ok&(rp>np.nanpercentile(rp[ok],99.5)); rat=np.nanmedian(sb[b]/rp[b]) if b.any() else np.nan
    rows.append((nm,ok.sum(),np.nanmedian(sb[ok]),np.nanmedian(rp[ok]),med,mad,rat))
    print(nm,'corner',np.round(c[0],3),np.round(c[1],3),'| n',ok.sum(),'med theirs %.4g ours %.4g diff %.4g mad %.4g bright ratio %.4f'%rows[-1][2:],flush=True)
    lo,hi=np.nanpercentile(rp[ok],[5,99]); 
    for k,(im,t) in enumerate([(sb,'MAST-style'),(rp,'ours'),(sb-rp,'diff')]):
        a=ax[k,i]; 
        if k<2: a.imshow(np.arcsinh(im/lo*0+im) if False else im,origin='lower',vmin=lo,vmax=hi,cmap='gray')
        else: a.imshow(im,origin='lower',vmin=-3*mad,vmax=3*mad,cmap='RdBu')
        a.set_title(f'{nm} {t}',fontsize=8); a.axis('off')
fig.tight_layout(); fig.savefig(OUT+'/skycell_grid_bin8.png',dpi=70)
np.savetxt(OUT+'/summary.txt',np.array(rows,dtype=object),fmt='%s')
