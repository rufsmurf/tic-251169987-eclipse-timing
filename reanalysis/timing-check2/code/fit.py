import numpy as np, sys, json
from scipy.optimize import least_squares
P=2.72450213; T0=2000.92785
ap=sys.argv[1]; FIXMODE=int(sys.argv[3]) if len(sys.argv)>3 else 1; bgord=int(sys.argv[2]) if len(sys.argv)>2 else 1
HW=0.32  # half window, d
rng=np.random.default_rng(1)
def shape(x,A,d,G):
    # Mikulasek phenomenological eclipse profile
    return 1-A*(1-(1-np.exp(1-np.cosh(x/d)))**G)
def model(p,t,tc_free,expo,nsub):
    tc,A,d,G=p[:4]; c=p[4:]
    if nsub>1:
        off=(np.arange(nsub)+0.5)/nsub-0.5
        tt=t[:,None]+off[None,:]*expo
        s=shape(tt-tc,A,d,G).mean(1)
    else: s=shape(t-tc,A,d,G)
    x=(t-tc_free)
    base=np.polyval(c,x)
    return s*base
def fitone(t,f,tc0,A,d,G,expo,nsub,fixshape=True):
    def res(p):
        pp=np.r_[p[0],A,d,G,p[1:]] if fixshape else p
        return model(pp,t,tc0,expo,nsub)-f
    best=None
    for dt in np.linspace(-0.04,0.04,9):
        p0=np.r_[tc0+dt,np.zeros(bgord),1.0]
        if not fixshape: p0=np.r_[tc0+dt,A,d,G,np.zeros(bgord),1.0]
        r=least_squares(res,p0,x_scale='jac')
        if best is None or r.cost<best.cost: best=r
    return best,res
def events(t,f,kind,offs):
    n0=int(np.floor((t.min()-T0)/P))-1; n1=int(np.ceil((t.max()-T0)/P))+1
    out=[]
    for n in range(n0,n1+1):
        tc=T0+n*P+(offs if kind=='secondary' else 0)
        m=np.abs(t-tc)<HW
        if m.sum()<20: continue
        # coverage: need points in core and both sides
        core=np.abs(t-tc)<0.06; L=(t-tc<-0.15)&(t-tc>-HW); R=(t-tc>0.15)&(t-tc<HW)
        if core.sum()<0.5*0.12/np.median(np.diff(t)) or L.sum()<3 or R.sum()<3: continue
        out.append((n,tc,m))
    return out
res_all={}
FIX={}
for s in [58,18,85,86]:
    D=np.load(f'/tmp/refute_timing/data/lc_s{s}.npz'); t=D['t']; f=D[ap]
    # clip gross outliers
    expo=0.0208333 if s==18 else 0.0023148; nsub=11 if s==18 else 1
    for kind in ['primary','secondary']:
        # initial: secondary phase offset scan
        offs=0.5*P
        if kind=='secondary':
            pass
        A,d,G=(0.06,0.04,1.0) if kind=='primary' else (0.025,0.055,1.0)
        evs=events(t,f,kind,offs)
        tcs={}
        for it in range(3):
            # per-event fit with current shape
            for n,tc,m in evs:
                r,_=fitone(t[m],f[m],tcs.get(n,tc),A,d,G,expo,nsub)
                tcs[n]=r.x[0]
            # refit shape on stacked, baseline-normalized data
            xs=[];ys=[]
            for n,tc,m in evs:
                r,_=fitone(t[m],f[m],tcs[n],A,d,G,expo,nsub)
                base=np.polyval(r.x[1:],t[m]-tcs[n])
                xs.append(t[m]-tcs[n]); ys.append(f[m]/base)
            X=np.concatenate(xs);Y=np.concatenate(ys)
            def rs(p): 
                if nsub>1:
                    off=(np.arange(nsub)+0.5)/nsub-0.5
                    return shape(X[:,None]+off*expo-p[0],*p[1:]).mean(1)-Y
                return shape(X-p[0],*p[1:])-Y
            if kind in FIX:
                d,G=FIX[kind]
                q=least_squares(lambda p: rs([p[0],p[1],d,G]),[0,A],bounds=([-0.02,0.001],[0.02,0.5])).x
                A=q[1]
            else:
                q=least_squares(rs,[0,A,d,G],bounds=([-0.02,0.001,0.005,0.2],[0.02,0.5,0.3,5])).x
                A,d,G=q[1:]
            for n in tcs: tcs[n]+=q[0]
        # final per-event with errors
        for n,tc,m in evs:
            r,rf=fitone(t[m],f[m],tcs[n],A,d,G,expo,nsub)
            resid=r.fun; N=len(resid); k=len(r.x)
            J=r.jac; cov=np.linalg.inv(J.T@J)*np.sum(resid**2)/(N-k)
            sig_formal=np.sqrt(cov[0,0])
            # residual-shift (prayer bead)
            mod=f[m]+(-resid)  # model values
            shifts=[]
            for sh in np.linspace(0,N,30,endpoint=False).astype(int)[1:]:
                ff=mod+np.roll(resid,sh)
                r2,_=fitone(t[m],ff,r.x[0],A,d,G,expo,nsub)
                shifts.append(r2.x[0])
            sig_pb=np.std(shifts)
            # bootstrap of residuals
            bs=[]
            for b in range(30):
                ff=mod+rng.choice(resid,N)
                r2,_=fitone(t[m],ff,r.x[0],A,d,G,expo,nsub); bs.append(r2.x[0])
            res_all[f'{s}_{kind}_{n}']=dict(s=s,kind=kind,n=n,t=r.x[0],sf=sig_formal,spb=sig_pb,sbs=np.std(bs),npts=N,rms=np.std(resid))
        if s==58 and FIXMODE: FIX[kind]=(d,G)
        print(s,kind,'shape A=%.4f d=%.4f G=%.2f'%(A,d,G),len(evs),'events',file=sys.stderr)
json.dump(res_all,open(f'/tmp/refute_timing/data/times_{ap}_b{bgord}_f{FIXMODE}.json','w'),indent=0)
