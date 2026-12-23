"""Per skycell: diff plane (sky offset+gradient) and source flux slope (theirs vs ours) at bin8."""
import runpy,sys,numpy as np
import matplotlib; matplotlib.use('Agg'); import matplotlib.pyplot as plt
plt.rcParams['font.family']='serif'
src=open('scripts/cmp1084_l3/compare.py').read().split("rows=[]; fig")[0]
exec(src)
import glob
res=[]; fig,ax=plt.subplots(3,3,figsize=(12,12),sharex=True,sharey=True)
for i,d in enumerate(sorted(glob.glob(A+'/*/'))):
    nm=d.rstrip('/').split('/')[-1]
    af=asdf.open(glob.glob(d+'*.asdf')[0],lazy_load=True,memmap=True,_force_raw_types=True); f=af['roman']
    wi=f['meta']['wcsinfo']; dat=rd(af,f['data']); wgt=rd(af,f['weight'])
    n=dat.shape[0]//BIN; dat=np.where(wgt>0,dat,np.nan)[:n*BIN,:n*BIN]
    sb=np.nanmean(dat.reshape(n,BIN,n,BIN),axis=(1,3)); w=skywcs(wi,n)
    rp,_=reproject_interp((ours,wb),w,shape_out=(n,n))
    ok=np.isfinite(sb)&np.isfinite(rp); yy,xx=np.mgrid[:n,:n]
    dif=sb-rp; q=ok&(abs(rp-np.nanmedian(rp[ok]))<0.003)  # sky-dominated pixels
    M=np.c_[np.ones(q.sum()),(xx[q]-n/2)/n,(yy[q]-n/2)/n]
    c=np.linalg.lstsq(M,dif[q],rcond=None)[0]
    plane=c[0]+c[1]*(xx-n/2)/n+c[2]*(yy-n/2)/n
    a=(sb-plane)[ok]; b=rp[ok]; sky=np.nanmedian(b)
    m=(b-sky>0.01)&(b-sky<0.5)   # sources, below saturation
    s=np.polyfit(b[m]-sky,a[m]-(sky+c[0]*0),1)[0] if m.sum()>50 else np.nan
    s=np.sum((a[m]-np.median(a[~m]))*(b[m]-sky))/np.sum((b[m]-sky)**2)
    res.append((nm,c[0],c[1],c[2],s,m.sum()))
    print(nm,'offset %.5f  dx %.5f dy %.5f (MJy/sr, sky~0.119)  src slope %.3f  N=%d'%res[-1][1:],flush=True)
    t=ax.flat[i]; t.plot(b[m]-sky,a[m]-np.median(a[~m]),',',alpha=.3); x=np.array([0,.5]); t.plot(x,x,'k-',lw=.8); t.plot(x,s*x,'r-',lw=.8)
    t.set_title(f'{nm} slope {s:.3f}',fontsize=9)
for t in ax[-1]: t.set_xlabel('ours − sky (MJy/sr)')
for t in ax[:,0]: t.set_ylabel('MAST-style − sky')
fig.tight_layout(); fig.savefig(OUT+'/flux_scatter_bin8.png',dpi=90)
