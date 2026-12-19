"""Joint fit of all four sectors with shared stellar geometry.
Usage: python3 -I fit_joint.py <windir> <outdir> <incmode: shared|free> [nsteps]
Shared: rsum, k, J. Per sector: T0, ecosw, esinw, L3 (dilution differs per sector) and, if incmode=free, inc.
P fixed 2.72450213 d, u=0.45. Per-sector sigma = per-sector best-fit RMS from fit_sector (recomputed here
from an initial least-squares fit).
"""
import sys, os, json, numpy as np
from scipy.optimize import least_squares
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
from ebmodel import lightcurve
import emcee

windir, outdir, incmode = sys.argv[1], sys.argv[2], sys.argv[3]
nsteps = int(sys.argv[4]) if len(sys.argv) > 4 else 2000
P = 2.72450213; U = 0.45
SECS = [18, 58, 85, 86]
T0g = {18: 1793.86476, 58: 2883.66572, 85: 3611.10894, 86: 3641.08098}
ph2g = {18: 0.51322, 58: 0.50156, 85: 0.49436, 86: 0.49194}
D = {}
for s in SECS:
    d = np.loadtxt(os.path.join(windir, f'win_s{s}.csv'), delimiter=',', skiprows=1)
    D[s] = (d[:, 0], d[:, 1], (0.0208333, 9) if s == 18 else (0.0023148, 1))

names = ['rsum', 'k', 'J'] + (['inc'] if incmode == 'shared' else [])
for s in SECS:
    names += [f'T0_{s}', f'ecosw_{s}', f'esinw_{s}', f'L3_{s}'] + ([f'inc_{s}'] if incmode == 'free' else [])
idx = {n: i for i, n in enumerate(names)}

def unpack(p, s):
    inc = p[idx['inc']] if incmode == 'shared' else p[idx[f'inc_{s}']]
    return p[idx[f'T0_{s}']], p[idx['rsum']], p[idx['k']], inc, p[idx[f'ecosw_{s}']], p[idx[f'esinw_{s}']], p[idx['J']], p[idx[f'L3_{s}']]

def model_s(p, s):
    t, f, (texp, nsub) = D[s]
    T0, rsum, k, inc, ec, es, J, L3 = unpack(p, s)
    return lightcurve(t, T0, P, rsum / (1 + k), rsum * k / (1 + k), inc, ec, es, J, L3, U, U, texp=texp, nsub=nsub)

lo, hi, p0 = [], [], []
for n in names:
    b = n.split('_')[0]; s = int(n.split('_')[1]) if '_' in n else None
    if b == 'rsum': lo += [0.05]; hi += [0.6]; p0 += [0.285]
    if b == 'k': lo += [0.2]; hi += [3.0]; p0 += [0.33]
    if b == 'J': lo += [0.05]; hi += [3.0]; p0 += [0.8]
    if b == 'inc': lo += [70]; hi += [90]; p0 += [80]
    if b == 'T0': lo += [T0g[s] - 0.05]; hi += [T0g[s] + 0.05]; p0 += [T0g[s]]
    if b == 'ecosw': lo += [-0.2]; hi += [0.2]; p0 += [(ph2g[s] - 0.5) * np.pi / 2]
    if b == 'esinw': lo += [-0.6]; hi += [0.6]; p0 += [0.16]
    if b == 'L3': lo += [-0.5]; hi += [0.95]; p0 += [0.1]
lo, hi, p0 = map(np.array, (lo, hi, p0))

def resid(p, sig=None):
    return np.concatenate([(D[s][1] - model_s(p, s)) / (1 if sig is None else sig[s]) for s in SECS])

r = least_squares(resid, p0, bounds=(lo, hi), x_scale='jac')
sig = {s: np.std(D[s][1] - model_s(r.x, s)) for s in SECS}
r = least_squares(lambda p: resid(p, sig), r.x, bounds=(lo, hi), x_scale='jac')
chi2 = 2 * r.cost; ntot = sum(len(D[s][1]) for s in SECS)
bic = chi2 + len(p0) * np.log(ntot)
print(incmode, 'chi2', chi2, 'N', ntot, 'npar', len(p0), 'BIC', bic)
print(dict(zip(names, np.round(r.x, 5))))

if nsteps == 0:
    json.dump({'incmode': incmode, 'chi2_lsq': float(chi2), 'N': int(ntot), 'BIC': float(bic),
               'sigma_per_sector': {str(s): float(sig[s]) for s in SECS}, 'lsq': dict(zip(names, map(float, r.x)))},
              open(os.path.join(outdir, f'joint_{incmode}_lsq.json'), 'w'), indent=1)
    sys.exit(0)

def lnp(p):
    if np.any(p < lo) or np.any(p > hi):
        return -np.inf
    return -0.5 * np.sum(resid(p, sig) ** 2)

ndim = len(p0); nw = 2 * ndim + 2
rng = np.random.default_rng(1)
pos = np.clip(r.x + 1e-4 * rng.standard_normal((nw, ndim)) * np.maximum(np.abs(r.x), 1e-2), lo + 1e-6, hi - 1e-6)
sm = emcee.EnsembleSampler(nw, ndim, lnp)
sm.run_mcmc(pos, nsteps, progress=False)
ch = sm.get_chain(discard=nsteps // 2, flat=True)
out = {'incmode': incmode, 'chi2_lsq': float(chi2), 'N': int(ntot), 'npar': int(ndim), 'BIC': float(bic),
       'sigma_per_sector': {str(s): float(sig[s]) for s in SECS}, 'lsq': dict(zip(names, map(float, r.x))),
       'acc_frac': float(np.mean(sm.acceptance_fraction))}
for i, n in enumerate(names):
    q = np.percentile(ch[:, i], [16, 50, 84]); out[n] = [float(q[1]), float(q[1] - q[0]), float(q[2] - q[1])]
for s in SECS:
    ec, es = ch[:, idx[f'ecosw_{s}']], ch[:, idx[f'esinw_{s}']]
    for n, v in [('e', np.hypot(ec, es)), ('w_deg', np.degrees(np.arctan2(es, ec)) % 360)]:
        q = np.percentile(v, [16, 50, 84]); out[f'{n}_{s}'] = [float(q[1]), float(q[1] - q[0]), float(q[2] - q[1])]
try:
    out['autocorr_max'] = float(np.max(sm.get_autocorr_time(quiet=True)))
except Exception:
    pass
json.dump(out, open(os.path.join(outdir, f'joint_{incmode}.json'), 'w'), indent=1)
np.save(f'/tmp/tessecc/chain_joint_{incmode}.npy', ch)
print(json.dumps(out)[:3000])
