"""Forced aperture photometry (r=3,5,10 px @0.11", annulus 20-30 px, sigma-clipped median sky) at the positions of the
1084 deep F158 catalogue (pre-ice, v2), on (a) the 9 MAST-style skycell tiles (2x2 binned, make_tiles.py)
and (b) our F158_n213 mosaic tiles, with identical code. Fluxes in uJy."""
import sys, glob, numpy as np, pandas as pd, warnings
warnings.filterwarnings('ignore')
from astropy.io import fits
from astropy.wcs import WCS
from astropy.stats import sigma_clipped_stats
from photutils.aperture import CircularAperture, CircularAnnulus, ApertureStats
T=sys.argv[1]; OURS='/mnt/smdc-rom-com-ops/rrn-ops/mrizzo/01084/mosaics_full_satjump_20261212/filter_F158_n213/tiles'
CAT='/mnt/smdc-rom-com-ops/rrn-ops/mrizzo/01084/mosaic_phot/full_ds2snr3_20261218/forced_v2/full1084_forced_5band_v2.parquet'
cols=['id','ra','dec','x_mosaic','y_mosaic','det_class','class_v2','star','mag_f158_det','conc_f158','n_nbr_10px','flux_f158_r3','flux_f158_r5','flux_f158_r10','resolved']
cat=pd.read_parquet(CAT,columns=cols)
cat=cat[(cat.mag_f158_det<27.5)].reset_index(drop=True)
R=[3,5,10]; EDGE=34
def pixarea_sr(h):
    from astropy.wcs.utils import proj_plane_pixel_area
    return float(proj_plane_pixel_area(WCS(h)))*(np.pi/180)**2
def measure(path, ra, dec, label):
    with fits.open(path) as hd: img=hd[0].data.astype('f4'); h=hd[0].header
    w=WCS(h); x,y=w.all_world2pix(ra,dec,0); ny,nx=img.shape
    ok=(x>EDGE)&(x<nx-EDGE)&(y>EDGE)&(y<ny-EDGE)
    idx=np.where(ok)[0]; out=np.full((len(ra),4),np.nan); 
    if not len(idx): return out
    pos=np.c_[x[idx],y[idx]]; ujy=pixarea_sr(h)*1e12   # MJy/sr * sr -> MJy*1e12 = uJy
    ann=ApertureStats(img,CircularAnnulus(pos,20,30),sigma_clip=__import__('astropy.stats',fromlist=['x']).SigmaClip(3,maxiters=5))
    sky=ann.median
    for j,r in enumerate(R):
        ap=ApertureStats(img,CircularAperture(pos,r)); out[idx,j]=(ap.sum-sky*ap.sum_aper_area.value)*ujy
    out[idx,3]=sky; return out
rows=[]
# ours: group by tile
otiles=[(p,fits.getheader(p,0)) for p in sorted(glob.glob(OURS+'/*_x??y??.fits'))]
for k,p in enumerate(sorted(glob.glob(T+'/tiles/*.fits'))):
    h=fits.getheader(p,0); w=WCS(h); ny,nx=h['NAXIS2'],h['NAXIS1']
    x,y=w.all_world2pix(cat.ra.values,cat.dec.values,0)
    m=(x>EDGE)&(x<nx-EDGE)&(y>EDGE)&(y<ny-EDGE); c=cat[m].copy(); print(p.split('/')[-1],len(c),flush=True)
    t=measure(p,c.ra.values,c.dec.values,'mast')
    for j,r in enumerate(R): c[f'mast_r{r}']=t[:,j]
    c['mast_sky']=t[:,3]; c['skycell']=k
    for j,r in enumerate(R): c[f'ours_r{r}']=np.nan
    c['ours_sky']=np.nan
    for op,oh in otiles:
        ow=WCS(oh); xo,yo=ow.all_world2pix(c.ra.values,c.dec.values,0)
        inn=(xo>EDGE)&(xo<oh['NAXIS1']-EDGE)&(yo>EDGE)&(yo<oh['NAXIS2']-EDGE)&np.isnan(c.ours_r3.values)
        if not inn.any(): continue
        tt=measure(op,c.ra.values[inn],c.dec.values[inn],'ours')
        for j,r in enumerate(R): c.loc[c.index[inn],f'ours_r{r}']=tt[:,j]
        c.loc[c.index[inn],'ours_sky']=tt[:,3]
    rows.append(c)
d=pd.concat(rows); d.to_parquet(T+'/forced_compare.parquet'); print(len(d),'rows')
