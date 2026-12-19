"""Apsidal-motion rate from the joint-fit chain, plus a rough GR + tidal expectation.
Usage: python3 -I apsidal.py <chain.npy> <joint.json> <windir>
Per posterior sample: w_s = atan2(esinw_s, ecosw_s) for each sector; fit w(t) = w0 + wdot (t - tref)
(unweighted least squares over the 4 sector epochs; the per-sample scatter carries the errors).
Sector epoch = mean time of that sector's eclipse windows.
Theory (Sterne 1939 classical term with Hut 1981 pseudo-synchronous rotation, GR per Gimenez 1985 form),
Monte Carlo over ASSUMED ranges: M1 2.2-3.0 Msun, q=M2/M1 0.6-0.95, log10 k2 in [-2.7,-2.1] for both stars,
rotation pseudo-synchronous or synchronous. r1, r2, e drawn from the chain. Not a stellar-model calculation.
"""
import sys, json, numpy as np
ch = np.load(sys.argv[1]); J = json.load(open(sys.argv[2]))
names = list(J['lsq'].keys()); idx = {n: i for i, n in enumerate(names)}
SECS = [18, 58, 85, 86]
tep = np.array([np.loadtxt(f'{sys.argv[3]}/win_s{s}.csv', delimiter=',', skiprows=1)[:, 0].mean() for s in SECS])
tref = tep.mean()
W = np.stack([np.unwrap(np.arctan2(ch[:, idx[f'esinw_{s}']], ch[:, idx[f'ecosw_{s}']])) for s in SECS], 1)
A = np.c_[np.ones(4), (tep - tref) / 365.25]
coef = np.linalg.lstsq(A, W.T, rcond=None)[0]            # 2 x nsamp
wdot = np.degrees(coef[1])                                # deg / yr
U = 360 / wdot
q = lambda v: np.percentile(v, [16, 50, 84])
print('sector epochs BTJD', np.round(tep, 2))
for s, w in zip(SECS, W.T):
    print(f'w_{s} deg', np.round(q(np.degrees(w)), 3))
print('wdot deg/yr 16/50/84:', np.round(q(wdot), 3))
print('U yr 16/50/84:', np.round(q(U), 1))
# linearity check: residual of w about the line, median sample
res = W - (A @ coef).T
print('median |residual| per sector (deg):', np.round(np.degrees(np.median(np.abs(res), 0)), 3))

# --- theory
rng = np.random.default_rng(2)
n = len(ch)
k = ch[:, idx['k']]; rsum = ch[:, idx['rsum']]
r1 = rsum / (1 + k); r2 = rsum * k / (1 + k)
e = np.mean([np.hypot(ch[:, idx[f'esinw_{s}']], ch[:, idx[f'ecosw_{s}']]) for s in SECS], 0)
M1 = rng.uniform(2.2, 3.0, n); qq = rng.uniform(0.6, 0.95, n); M2 = M1 * qq
k21 = 10 ** rng.uniform(-2.7, -2.1, n); k22 = 10 ** rng.uniform(-2.7, -2.1, n)
P = 2.72450213; Pyr = P / 365.25
a_AU = ((M1 + M2) * Pyr ** 2) ** (1 / 3); a_km = a_AU * 1.495978707e8
e2 = e ** 2
f = (1 + 1.5 * e2 + e2 ** 2 / 8) / (1 - e2) ** 5
g = 1 / (1 - e2) ** 2
ps = (1 + 7.5 * e2 + 45 / 8 * e2 ** 2 + 5 / 16 * e2 ** 3) / ((1 + 3 * e2 + 3 / 8 * e2 ** 2) * (1 - e2) ** 1.5)
out = {}
for rot, Om in [('pseudo-sync', ps), ('sync', np.ones(n))]:
    cl = 2 * np.pi * (k21 * r1 ** 5 * (15 * f * M2 / M1 + Om ** 2 * (1 + M2 / M1) * g)
                      + k22 * r2 ** 5 * (15 * f * M1 / M2 + Om ** 2 * (1 + M1 / M2) * g))   # rad / orbit
    gr = 6 * np.pi * 1.47662 * (M1 + M2) / (a_km * (1 - e2))                              # rad / orbit
    orb_per_yr = 365.25 / P
    tot = np.degrees((cl + gr) * orb_per_yr)
    print(f'[{rot}] GR deg/yr', np.round(q(np.degrees(gr * orb_per_yr)), 3), ' classical deg/yr', np.round(q(np.degrees(cl * orb_per_yr)), 3),
          ' total', np.round(q(tot), 3), ' U_theory yr', np.round(q(360 / tot), 0))
    print(f'[{rot}] ratio observed/theory 16/50/84:', np.round(q(wdot / tot), 2), ' 2.5/97.5:', np.round(np.percentile(wdot / tot, [2.5, 97.5]), 2))
print('implied R1, R2 (Rsun) for these masses:', np.round(q(r1 * a_AU * 215.032), 2), np.round(q(r2 * a_AU * 215.032), 2))
