"""Summarise forced_compare.parquet: median(mast/ours) per mag bin, star/resolved; self-check vs catalogue r3/5/10; figure."""
import sys, numpy as np, pandas as pd, matplotlib; matplotlib.use('Agg'); import matplotlib.pyplot as plt
plt.rcParams['font.family']='serif'
d=pd.read_parquet(sys.argv[1]+'/forced_compare.parquet'); out=sys.argv[2]
print(len(d),'rows;',d.ours_r3.notna().sum(),'with ours')
d=d[d.ours_r5.notna()&d.mast_r5.notna()].copy()
d['id']=d['id']; print('rows both',len(d),'unique ids',d.id.nunique())
bins=[18,22,23,24,25,26,27,27.5]
d['mb']=pd.cut(d.mag_f158_det,bins)
def nm(x): return 1.4826*np.nanmedian(np.abs(x-np.nanmedian(x)))
res=[]
for r in (3,5,10):
    for sel,name in ((d.star==True,'star'),(d.star!=True,'non-star'),(d.index>=0,'all')):
        s=d[sel & (d[f'ours_r{r}']>0) & (d[f'mast_r{r}']>0)]
        g=s.groupby('mb',observed=True)
        for b,x in g:
            q=x[f'mast_r{r}']/x[f'ours_r{r}']
            res.append((r,name,str(b),len(x),np.median(q),nm(q),-2.5*np.log10(np.median(q))))
R=pd.DataFrame(res,columns=['r_px','sample','mag_bin','N','median_ratio','NMAD','dmag(mast-ours)'])
pd.set_option('display.width',200); print(R.round(3).to_string())
# self-consistency: ours_r vs catalogue flux (uJy? check units via ratio)
for r in (3,5,10):
    q=(d[f'ours_r{r}']/d[f'flux_f158_r{r}']); q=q[np.isfinite(q)&(d[f'flux_f158_r{r}']>0)]
    print(f'ours_r{r}/cat flux_r{r}: median {np.median(q):.3f} NMAD {nm(q):.3f} (N={len(q)})')
print('sky mast-ours (MJy/sr) median',np.nanmedian(d.mast_sky-d.ours_sky))
fig,ax=plt.subplots(1,2,figsize=(10,4))
for r,c in ((3,'C0'),(5,'C1'),(10,'C2')):
    s=R[(R.r_px==r)&(R['sample']=='all')]; xc=[float(b.strip('()]').split(',')[0])+0.5*(float(b.strip('()]').split(',')[1])-float(b.strip('()]').split(',')[0])) for b in s.mag_bin]
    ax[0].errorbar(xc,s.median_ratio,yerr=s.NMAD/np.sqrt(s.N),fmt='o-',color=c,label=f'r={r} px')
ax[0].axhline(1,color='k',lw=.5); ax[0].axhline(.87,color='gray',ls=':',label='bin-8 slope 0.87'); ax[0].set_xlabel('F158 (det) AB'); ax[0].set_ylabel('median flux  theirs / ours'); ax[0].legend()
s=d[(d.mag_f158_det<24)&(d.ours_r5>0)&(d.mast_r5>0)]
ax[1].loglog(s.ours_r5,s.mast_r5,',',alpha=.5); l=[s.ours_r5.min(),s.ours_r5.max()]; ax[1].plot(l,l,'k-',lw=.6)
ax[1].set_xlabel('ours r=5 px flux (µJy)'); ax[1].set_ylabel('theirs r=5 px flux (µJy)'); ax[1].set_title('F158 < 24')
plt.tight_layout(); plt.savefig(out+'/forced_ratio.png',dpi=140)
