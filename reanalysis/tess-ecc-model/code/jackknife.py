"""Jackknife (leave-one-eclipse-window-out) errors on per-sector ecosw, esinw, L3 with the stellar geometry
(rsum, k, J, inc) frozen at the joint 'shared' posterior median. Captures red noise / per-event systematics
that the white-noise MCMC errors miss.
Usage: python3 -I jackknife.py <windir> <joint_shared.json>
"""
import sys, os, json, numpy as np
from scipy.optimize import least_squares
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
from ebmodel import lightcurve
J = json.load(open(sys.argv[2]))
rsum, k, Js, inc = J['rsum'][0], J['k'][0], J['J'][0], J['inc'][0]
P = 2.72450213; U = 0.45
for s in [18, 58, 85, 86]:
    d = np.loadtxt(f'{sys.argv[1]}/win_s{s}.csv', delimiter=',', skiprows=1)
    texp, nsub = (0.0208333, 9) if s == 18 else (0.0023148, 1)
    p0 = np.array([J[f'T0_{s}'][0], J[f'ecosw_{s}'][0], J[f'esinw_{s}'][0], J[f'L3_{s}'][0]])
    def fit(m):
        t, f = d[m, 0], d[m, 1]
        r = least_squares(lambda p: f - lightcurve(t, p[0], P, rsum / (1 + k), rsum * k / (1 + k), inc, p[1], p[2], Js, p[3],
                                                     U, U, texp=texp, nsub=nsub), p0, x_scale=[1e-3, 1e-3, 1e-2, 1e-2])
        return r.x
    full = fit(np.ones(len(d), bool))
    wins = np.unique(d[:, 3])
    jk = np.array([fit(d[:, 3] != w) for w in wins])
    n = len(wins)
    err = np.sqrt((n - 1) / n * np.sum((jk - jk.mean(0)) ** 2, 0))
    print(f'S{s} nwin={n} ecosw={full[1]:.5f}+-{err[1]:.5f} esinw={full[2]:.4f}+-{err[2]:.4f} L3={full[3]:.3f}+-{err[3]:.3f}'
          f'  secondary offset from P/2 implied (min) ~ {full[1]*P*(1+1/np.sin(np.radians(inc))**2)/np.pi*1440:.1f}')
