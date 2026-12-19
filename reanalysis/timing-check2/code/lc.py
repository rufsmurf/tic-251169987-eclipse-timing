import sys, glob, numpy as np
from astropy.io import fits
out={}
for s in [18,58,85,86]:
    f=glob.glob(f'/tmp/refute_timing/data/s{s}/*.fits')[0]
    h=fits.open(f)
    d=h[1].data
    t=d['TIME']; F=d['FLUX']; q=d['QUALITY']
    good=np.isfinite(t)&(q==0)&np.all(np.isfinite(F.reshape(len(t),-1)),axis=1)
    t=t[good]; F=F[good]
    med=np.nanmedian(F,axis=0)
    ny,nx=med.shape
    yy,xx=np.mgrid[:ny,:nx]
    cy,cx=np.unravel_index(np.argmax(med[5:10,5:10]),(5,5)); cy+=5; cx+=5
    r=np.hypot(yy-cy,xx-cx)
    bgmask=(r>5)&(med<np.percentile(med,50))
    bg=np.median(F[:,bgmask],axis=1)
    res={'t':t}
    for rad in [1.5,2.5,3.5]:
        ap=r<=rad
        fl=np.sum(F[:,ap]-bg[:,None],axis=1)
        res[f'r{rad}']=fl/np.median(fl)
    print(s,len(t),'center',cy,cx,'med center',med[cy,cx],'bg',np.median(bg),'hdr',h[1].header.get('TIMEDEL'),h[0].header.get('RA_OBJ'), 'exptime', h[1].header.get('EXPOSURE'))
    np.savez(f'/tmp/refute_timing/data/lc_s{s}.npz',**res)
