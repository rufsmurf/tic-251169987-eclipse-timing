import numpy as np, matplotlib; matplotlib.use('Agg'); import matplotlib.pyplot as plt, glob
from astropy.io import fits
P=2.72450328; T0=2000.92785
fig,ax=plt.subplots(4,2,figsize=(14,12))
for i,s in enumerate([18,58,85,86]):
    d=np.load(f'/tmp/refute_timing/data/lc_s{s}.npz')
    t=d['t']
    for k in ['r1.5','r2.5','r3.5']:
        ax[i,0].plot(t,d[k],'.',ms=1,label=k)
        ph=((t-T0)/P+0.25)%1-0.25
        ax[i,1].plot(ph,d[k],'.',ms=1)
    ax[i,0].set_title(f'S{s}'); ax[i,0].legend()
plt.savefig('/tmp/refute_timing/look.png',dpi=70)
f=glob.glob('/tmp/refute_timing/data/s58/*.fits')[0]
med=np.nanmedian(fits.open(f)[1].data['FLUX'][::50],axis=0)
np.set_printoptions(linewidth=200,precision=0,suppress=True)
print(med[3:13,1:12])
