import numpy as np, json, sys, csv
fn=sys.argv[1]
R=json.load(open(fn))
pre={}
for r in csv.DictReader(open('/mnt/project-files/aliens/apsidal-triple/input/tess-minima.csv')):
    pre[(int(r['sector']),r['eclipse'],int(r['cycle']))]=float(r['btjd_tdb'])
P=2.72450213;T0=2000.92785
mine={}
for k,v in R.items():
    e=max(v['sf'],v['spb'],v['sbs'])
    mine[(v['s'],v['kind'],v['n'])]=(v['t'],e,v['sf'],v['spb'],v['sbs'])
# cycle convention: my n -> tc=T0+nP ; preprint cycle? check
def wfit(x,y,e):
    W=1/e**2; A=np.vstack([np.ones_like(x),x]).T
    C=np.linalg.inv(A.T@(A*W[:,None])); b=C@(A.T@(W*y)); r=y-A@b
    chi2=np.sum(r**2*W); dof=len(x)-2
    return b,np.sqrt(np.diag(C)),r,chi2,dof
print(fn)
# match preprint cycle numbering
cyc_shift=None
for key in pre:
    s,k,c=key
    for d in range(-2,3):
        if (s,k,c+d) in mine and abs(mine[(s,k,c+d)][0]-pre[key])<0.1: cyc_shift=d
print('cycle shift mine-preprint',cyc_shift)
print('event-by-event diffs (mine - preprint, min) and my err (min):')
for s in [18,58,85,86]:
  for k in ['primary','secondary']:
    rows=[]
    for (ss,kk,c),tp in sorted(pre.items()):
        if ss!=s or kk!=k: continue
        m=mine.get((s,k,c+cyc_shift))
        rows.append('%d:%s'%(c, 'NA' if m is None else '%+.1f±%.1f'%((m[0]-tp)*1440,m[1]*1440)))
    extra=[c-cyc_shift for (ss,kk,c) in mine if ss==s and kk==k and (s,k,c-cyc_shift) not in pre]
    print(s,k[:3],' '.join(rows),' | mine-only cycles:',extra)
print('\nper-sector linear-ephemeris rms (min): mine (median err) | preprint ; chi2/dof mine')
for s in [18,58,85,86]:
  for k in ['primary','secondary']:
    ks=sorted(c for (ss,kk,c) in mine if ss==s and kk==k)
    x=np.array(ks,float); y=np.array([mine[(s,k,c)][0] for c in ks]); e=np.array([mine[(s,k,c)][1] for c in ks])
    b,be,r,chi2,dof=wfit(x,(y-T0-P*x)*1440,e*1440)
    kp=sorted(c for (ss,kk,c) in pre if ss==s and kk==k)
    xp=np.array(kp,float); yp=np.array([pre[(s,k,c)] for c in kp])
    bp,_,rp,_,_=wfit(xp,(yp-T0-P*(xp+cyc_shift))*1440,np.ones_like(xp))
    print(s,k[:3],'mine rms %.1f (med err %.1f, chi2/dof %.1f/%d) | pre rms %.1f'%(np.std(r,ddof=2),np.median(e)*1440,chi2,dof,np.std(rp,ddof=2)))
print('\ntriplet offsets sec(n)-(pri(n)+pri(n+1))/2, min; slope min/day')
tot={}
for lab,src,isme in [('mine',mine,1),('pre',None,0)]:
  for s in [18,58,85,86]:
    if isme:
        get=lambda k,c: mine.get((s,k,c),(None,None))[:2]
    else:
        get=lambda k,c: ((pre[(s,k,c-cyc_shift)],1/1440) if (s,k,c-cyc_shift) in pre else (None,None))
    cs=sorted(set(c for (ss,kk,c) in mine if ss==s)|set(c+cyc_shift for (ss,kk,c) in pre if ss==s))
    o=[];oe=[];tt=[]
    for c in cs:
        ts,es=get('secondary',c); t1,e1=get('primary',c); t2,e2=get('primary',c+1)
        if None in (ts,t1,t2): continue
        o.append((ts-(t1+t2)/2)*1440); oe.append(np.sqrt(es**2+(e1**2+e2**2)/4)*1440); tt.append(ts)
    o=np.array(o);oe=np.array(oe);tt=np.array(tt)
    if len(o)<2: print(lab,s,'n<2',o); continue
    if len(o)>=3:
        b,be,r,chi2,dof=wfit(tt-tt.mean(),o,oe)
        sl='slope %+.2f±%.2f (chi2/dof %.1f/%d)'%(b[1],be[1],chi2,dof)
        if not isme: sl='slope %+.2f (unweighted)'%b[1]
    else: sl=''
    W=1/oe**2; mu=np.sum(W*o)/W.sum(); mue=1/np.sqrt(W.sum())
    # also scale by scatter
    sc=max(1,np.sqrt(np.sum(W*(o-mu)**2)/(len(o)-1))) if len(o)>1 else 1
    tot[(lab,s)]=mu
    print(lab,s,'n=%d mean %+.1f±%.1f (scatter-scaled ±%.1f)'%(len(o),mu,mue,mue*sc) if isme else 'n=%d mean %+.1f'%(len(o),o.mean()), sl, ' offs:',' '.join('%+.0f'%v for v in o), (' errs:'+' '.join('%.0f'%v for v in oe)) if isme else '')
# secondary-only offsets also vs fit using a sector-common primary ephemeris (uses all primaries)
print('\nsecondary minus sector primary-ephemeris midpoint (uses all primaries):')
for s in [18,58,85,86]:
    kp=sorted(c for (ss,kk,c) in mine if ss==s and kk=='primary'); x=np.array(kp,float)
    y=np.array([mine[(s,'primary',c)][0] for c in kp]); e=np.array([mine[(s,'primary',c)][1] for c in kp])
    b,be,_,_,_=wfit(x-x.mean(),y,e)
    ks=sorted(c for (ss,kk,c) in mine if ss==s and kk=='secondary'); xs=np.array(ks,float)
    ys=np.array([mine[(s,'secondary',c)][0] for c in ks]); es=np.array([mine[(s,'secondary',c)][1] for c in ks])
    o=(ys-(b[0]+b[1]*(xs+0.5-x.mean())))*1440
    bb,bbe,r,chi2,dof=wfit(ys-ys.mean(),o,es*1440)
    print(s,'mean %+.1f  slope %+.2f±%.2f min/d chi2/dof %.1f/%d'%(np.average(o,weights=1/es**2),bb[1],bbe[1],chi2,dof))
