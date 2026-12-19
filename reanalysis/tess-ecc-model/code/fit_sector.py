"""Per-sector physical EB fit (ebmodel.py) to detrended eclipse windows.
Usage: python3 -I fit_sector.py <windir> <sector> <outdir> [nsteps] [L3mode]
L3mode: 'zero' (third light fixed 0, default) or 'free'.
Free: T0, rsum=(R1+R2)/a, k=R2/R1, inc, ecosw, esinw, J (+L3). P fixed 2.72450213 d, u1=u2=0.45.
Least squares start, then emcee. Per-point sigma = out-of-eclipse RMS, rescaled so reduced chi2=1 at best fit.
"""
import sys, os, json, numpy as np
from scipy.optimize import least_squares
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
from ebmodel import lightcurve
import emcee

windir, sec, outdir = sys.argv[1], int(sys.argv[2]), sys.argv[3]
nsteps = int(sys.argv[4]) if len(sys.argv) > 4 else 3000
L3mode = sys.argv[5] if len(sys.argv) > 5 else 'zero'
os.makedirs(outdir, exist_ok=True)
P = 2.72450213; U = 0.45
d = np.loadtxt(os.path.join(windir, f'win_s{sec}.csv'), delimiter=',', skiprows=1)
t, f, kind = d[:, 0], d[:, 1], d[:, 2]
texp, nsub = (0.0208333, 9) if sec == 18 else (0.0023148, 1)
T0g = {18: 1793.86476, 58: 2883.66572, 85: 3611.10894, 86: 3641.08098}[sec]
ph2g = {18: 0.51322, 58: 0.50156, 85: 0.49436, 86: 0.49194}[sec]

names = ['T0', 'rsum', 'k', 'inc', 'ecosw', 'esinw', 'J'] + (['L3'] if L3mode == 'free' else [])
def model(p):
    T0, rsum, k, inc, ec, es, J = p[:7]
    L3 = p[7] if L3mode == 'free' else 0.0
    r1 = rsum / (1 + k); r2 = rsum * k / (1 + k)
    return lightcurve(t, T0, P, r1, r2, inc, ec, es, J, L3, U, U, texp=texp, nsub=nsub)

lo = np.array([T0g - 0.05, 0.05, 0.3, 70, -0.2, -0.6, 0.05] + ([0.0] if L3mode == 'free' else []))
hi = np.array([T0g + 0.05, 0.6, 3.0, 90, 0.2, 0.6, 3.0] + ([0.95] if L3mode == 'free' else []))
oot = np.ones_like(t, bool)
sig0 = np.std(f[np.abs(((t - T0g) / P + 0.25) % 0.5 - 0.25) > 0.06 * 0 + 0.045]) if True else 0.01

best = None
ecg = (ph2g - 0.5) * np.pi / 2
for es0 in [0.0, 0.1, 0.2, -0.1]:
    for inc0 in [80, 84, 88]:
        p0 = np.array([T0g, 0.25, 0.8, inc0, ecg, es0, 0.5] + ([0.2] if L3mode == 'free' else []))
        try:
            r = least_squares(lambda p: (f - model(p)), p0, bounds=(lo, hi), x_scale='jac')
        except Exception as ex:
            continue
        if best is None or r.cost < best.cost:
            best = r
res = f - model(best.x)
sig = np.std(res) * np.ones_like(f)
chi2r = np.sum((res / sig) ** 2) / (len(f) - len(best.x))
print('sector', sec, 'LSQ', dict(zip(names, np.round(best.x, 5))), 'rms', np.std(res))

def lnp(p):
    if np.any(p < lo) or np.any(p > hi):
        return -np.inf
    if np.hypot(p[4], p[5]) > 0.6:
        return -np.inf
    return -0.5 * np.sum(((f - model(p)) / sig) ** 2)

ndim = len(best.x); nw = 4 * ndim
pos = best.x + 1e-4 * np.random.default_rng(sec).standard_normal((nw, ndim)) * np.maximum(np.abs(best.x), 1e-2)
pos = np.clip(pos, lo + 1e-6, hi - 1e-6)
sampler = emcee.EnsembleSampler(nw, ndim, lnp)
sampler.run_mcmc(pos, nsteps, progress=False)
ch = sampler.get_chain(discard=nsteps // 2, flat=True)
e = np.hypot(ch[:, 4], ch[:, 5]); w = np.degrees(np.arctan2(ch[:, 5], ch[:, 4])) % 360
k = ch[:, 2]
r1 = ch[:, 1] / (1 + k); r2 = ch[:, 1] * k / (1 + k)
derived = {'e': e, 'w_deg': w, 'r1': r1, 'r2': r2}
# depths of model eclipses from the best sample
ib = np.argmax(sampler.get_log_prob(discard=nsteps // 2, flat=True))
pb = ch[ib]
tt = np.linspace(pb[0] - 0.3, pb[0] + P - 0.3, 20000)
T0, rsum, kk, inc, ec, es, J = pb[:7]; L3 = pb[7] if L3mode == 'free' else 0
mm = lightcurve(tt, T0, P, rsum / (1 + kk), rsum * kk / (1 + kk), inc, ec, es, J, L3, U, U)
ph = ((tt - T0) / P) % 1
d1 = 1 - mm[(ph < 0.25) | (ph > 0.75)].min(); d2 = 1 - mm[(ph > 0.25) & (ph < 0.75)].min()
out = {'sector': sec, 'L3mode': L3mode, 'npts': int(len(f)), 'rms': float(np.std(res)),
       'acc_frac': float(np.mean(sampler.acceptance_fraction)), 'best': dict(zip(names, map(float, pb))),
       'model_depth_prim': float(d1), 'model_depth_sec': float(d2), 'depth_ratio_sec_over_prim': float(d2 / d1)}
for i, n in enumerate(names):
    q = np.percentile(ch[:, i], [16, 50, 84]); out[n] = [float(q[1]), float(q[1] - q[0]), float(q[2] - q[1])]
for n, v in derived.items():
    q = np.percentile(v, [16, 50, 84]); out[n] = [float(q[1]), float(q[1] - q[0]), float(q[2] - q[1])]
try:
    out['autocorr'] = [float(x) for x in sampler.get_autocorr_time(quiet=True)]
except Exception:
    pass
json.dump(out, open(os.path.join(outdir, f'fit_s{sec}_{L3mode}.json'), 'w'), indent=1)
np.save(os.path.join('/tmp/tessecc', f'chain_s{sec}_{L3mode}.npy'), ch)
np.savetxt(os.path.join(outdir, f'resid_s{sec}_{L3mode}.csv'), np.c_[t, f, model(pb), kind], delimiter=',',
           fmt='%.6f', header='btjd,flux,model,kind', comments='')
print(json.dumps({k_: out[k_] for k_ in ['ecosw', 'esinw', 'e', 'w_deg', 'inc', 'k', 'rsum', 'J', 'depth_ratio_sec_over_prim', 'acc_frac']}))
