"""Cross-match roman-phot point sources on MAST-style skycell tiles vs on our F158_n213 mosaic tiles."""
import pandas as pd, numpy as np
from astropy.coordinates import SkyCoord; import astropy.units as u
import matplotlib; matplotlib.use('Agg'); import matplotlib.pyplot as plt
plt.rcParams['font.family']='serif'
R='/mnt/smdc-rom-com-ops/rrn-ops/mrizzo/01084/mosaic_phot/'
a=pd.read_csv(R+'mast_skycell_f158_v2/mast_skycell_f158_v2_point_sources.csv')
b=pd.read_csv(R+'filter_F158_n213/'+[f for f in __import__('os').listdir(R+'filter_F158_n213') if f.endswith('_point_sources.csv')][0])
print(len(a),len(b)); print([c for c in a.columns if 'mag' in c or 'flux' in c][:20])
ca=SkyCoord(a.ra.values*u.deg,a.dec.values*u.deg); cb=SkyCoord(b.ra.values*u.deg,b.dec.values*u.deg)
i,sep,_=ca.match_to_catalog_sky(cb); m=sep<0.3*u.arcsec
print('matched %d/%d (sep<0.3")  median sep %.1f mas'%(m.sum(),len(a),np.median(sep[m].arcsec)*1e3))
res={}
fig,ax=plt.subplots(1,3,figsize=(15,4.5))
for k,col in enumerate(['mag_ab','mag_ap','mag_psf']):
    if col not in a.columns or col not in b.columns: continue
    ma=a[col].values[m]; mb=b[col].values[i[m]]; g=np.isfinite(ma)&np.isfinite(mb)
    dm=ma-mb
    for lo,hi in [(18,22),(22,24),(24,26),(26,28)]:
        s=g&(mb>=lo)&(mb<hi); 
        if s.sum()>10: print(col,lo,hi,'N',s.sum(),'median(theirs-ours) %.3f  NMAD %.3f'%(np.median(dm[s]),1.4826*np.median(abs(dm[s]-np.median(dm[s])))))
    ax[k].plot(mb[g],dm[g],',',alpha=.3); ax[k].set_ylim(-.6,.6); ax[k].axhline(0,c='k',lw=.7); ax[k].set_title(col); ax[k].set_xlabel('ours'); ax[k].set_ylabel('theirs − ours (mag)')
fig.tight_layout(); fig.savefig('notes/figures/cmp1084_l3/roman_phot_xmatch.png',dpi=90)
