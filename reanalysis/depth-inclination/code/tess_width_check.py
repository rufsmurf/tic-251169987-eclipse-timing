"""Robustness: refit the R=3 pix aperture-sum deficit per sector with FREE Gaussian width and
free common time shift (per-event line baselines). Usage: python3 -I tess_width_check.py TESSDIR TESS_MINIMA_CSV"""
import sys, glob, numpy as np, pandas as pd
from astropy.io import fits; from astropy.wcs import WCS
from scipy.optimize import least_squares
sys.argv += []
exec(open(__file__.replace('tess_width_check.py', 'tess_common.py')).read()) if False else None
tdir, tmin = sys.argv[1:3]
RA, DEC = 43.230621, 56.483749; P = 2.72450328; T0 = 2000.92785186; FT = 15000 * 10 ** (-0.4 * (13.9484 - 10))
from scipy.special import erf
def gint(t, tc, s, texp):
    a = (t - tc - texp/2)/(np.sqrt(2)*s); b = (t - tc + texp/2)/(np.sqrt(2)*s)
    return np.sqrt(np.pi/2)*s*(erf(b)-erf(a))/texp
tm = pd.read_csv(tmin)
for fn in sorted(glob.glob(f'{tdir}/s*/*.fits')):
    hd = fits.open(fn); sec = int(hd[0].header['SECTOR']); d = hd[1].data; w = WCS(hd[2].header)
    t = d['TIME']; F = d['FLUX'].astype(float); ok = (d['QUALITY'] == 0) & np.isfinite(t) & np.all(np.isfinite(F.reshape(len(t), -1)), 1)
    t, F = t[ok], F[ok]; nt, ny, nx = F.shape
    F = F - np.percentile(F.reshape(nt, -1), 15, axis=1)[:, None, None]
    xt, yt = w.all_world2pix([[RA, DEC]], 0)[0]; yy, xx = np.mgrid[0:ny, 0:nx]
    ap = F[:, np.hypot(xx-xt, yy-yt) <= 3.0].sum(1); texp = np.median(np.diff(t))
    for kind, ph in [('primary', 0.0), ('secondary', 0.5)]:
        q = tm[(tm.sector == sec) & (tm.eclipse == kind)].btjd_tdb.values
        out = []
        for c in q:
            m = np.abs(t - c) < 0.3
            if m.sum() < 10: continue
            out.append((t[m], ap[m], c))
        def res(p):
            A, s, dt = p[:3]; r = []
            for i, (tt, yy_, c) in enumerate(out):
                a0, a1 = p[3+2*i:5+2*i]
                r.append(yy_ - (a0 + a1*(tt-c) - A*gint(tt, c+dt, s, texp)))
            return np.concatenate(r)
        p0 = [90 if kind=='primary' else 38, 0.045, 0] + sum([[np.median(o[1]), 0] for o in out], [])
        r = least_squares(res, p0, loss='soft_l1', f_scale=20)
        J = r.jac; rr = res(r.x); cov = np.linalg.inv(J.T@J)*np.sum(rr**2)/(len(rr)-len(r.x)); e = np.sqrt(np.diag(cov))
        print(f'S{sec} {kind:9s} nev={len(out):2d} dF={r.x[0]:6.1f}+-{e[0]:4.1f} e/s depth/F_Tmag={r.x[0]/FT:.4f}+-{e[0]/FT:.4f} sigma={r.x[1]*24:.3f}+-{e[1]*24:.3f} h  area(dF*sigma)={r.x[0]*r.x[1]*24:.1f}')
