import numpy as np, glob
from astropy.io import fits
P=2.72450213;T0=2000.92785
for s in [18,58,85,86]:
    f=glob.glob(f'/tmp/refute_timing/data/s{s}/*.fits')[0]
    d=fits.open(f)[1].data
    t=d['TIME'];F=d['FLUX'];q=d['QUALITY']
    g=np.isfinite(t)&(q==0)&np.all(np.isfinite(F.reshape(len(t),-1)),axis=1)
    t=t[g];F=F[g]
    med=np.median(F,0)
    bg=np.median(F[:,(med<np.percentile(med,40))],axis=1)
    Fb=F-bg[:,None,None]
    ph=((t-T0)/P+0.25)%1-0.25
    inn=np.abs(ph)<0.012; out=(np.abs(ph)>0.06)&(np.abs(ph-0.5)>0.06)
    dep=np.median(Fb[out],0)-np.median(Fb[inn],0)
    noise=np.std(np.diff(Fb[out],axis=0),0)/np.sqrt(2)
    snr=dep/noise
    pk=np.unravel_index(np.argmax(snr),snr.shape)
    res={'t':t}
    for name,mask in [('snr2',snr>2),('snr4',snr>4),('box3',(np.abs(np.arange(15)[:,None]-pk[0])<=1)&(np.abs(np.arange(15)[None,:]-pk[1])<=1))]:
        fl=Fb[:,mask].sum(1); res[name]=fl/np.median(fl)
        print(s,name,mask.sum(),'peak',pk)
    np.savez(f'/tmp/refute_timing/data/lc_s{s}.npz',**res)
