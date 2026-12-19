"""Jackknife of ZTF depth trends + combined figure. Usage: python3 -I summary_plot.py OUTDIR"""
import sys, json, numpy as np, pandas as pd
from scipy import stats
import matplotlib; matplotlib.use('Agg'); import matplotlib.pyplot as plt
out = sys.argv[1]
R = pd.read_csv(f'{out}/ztf_season_depths.csv')
T = pd.read_csv(f'{out}/tess_depths_all_radii.csv')
def wlin(x, y, e):
    w = 1/e**2; A = np.vstack([np.ones_like(x), x]).T; C = np.linalg.inv(A.T @ (A*w[:, None])); c = C @ (A.T @ (w*y))
    chi = np.sum(w*(y - A@c)**2); dof = len(y)-2; sc = np.sqrt(max(chi/dof, 1))
    return c[1], np.sqrt(C[1, 1])*sc
res = {}
for b in 'gr':
    for k, nk in [('A1', 'n_in_prim'), ('A2', 'n_in_sec')]:
        q = R[(R.band == b) & (R[nk] >= 3)].reset_index(drop=True)
        x = (q.mjd_mid.values - 59500)/365.25; y = q[f'{k}_mag'].values; e = np.maximum(q[f'e{k}_cov'], q[f'e{k}_boot']).values
        s, es = wlin(x, y, e)
        w = 1/e**2; m = np.sum(w*y)/np.sum(w); chi = np.sum(w*(y-m)**2)
        jk = [wlin(np.delete(x, i), np.delete(y, i), np.delete(e, i))[0] for i in range(len(x))]
        res[f'{b}_{k}'] = dict(slope=s, eslope=es, sig=s/es, chi2_const=chi, dof=len(y)-1, p_const=1-stats.chi2.cdf(chi, len(y)-1),
                              jackknife_min=min(jk), jackknife_max=max(jk), seasons=list(q.season))
# combined g+r primary slope (mag/yr) and relative (flux) rate
for k in ['A1', 'A2']:
    a, b = res[f'g_{k}'], res[f'r_{k}']
    w1, w2 = 1/a['eslope']**2, 1/b['eslope']**2
    s = (a['slope']*w1 + b['slope']*w2)/(w1+w2); es = 1/np.sqrt(w1+w2)
    A = R[R.band == 'r'][f'{k}_mag'].median(); dl = 0.4*np.log(10)*10**(-0.4*A)/(1-10**(-0.4*A))
    res[f'combined_{k}'] = dict(slope_mag_per_yr=s, eslope=es, sig=s/es, dlnDepth_per_yr_percent=100*s*dl, e_percent=100*es*dl)
json.dump(res, open(f'{out}/ztf_trend_jackknife.json', 'w'), indent=1, default=float)
for k, v in res.items(): print(k, {kk: (round(vv, 5) if isinstance(vv, float) else vv) for kk, vv in v.items()})

fig, ax = plt.subplots(2, 1, figsize=(8, 7), sharex=True)
mjd2yr = lambda m: 2000 + (m - 51544.5)/365.25
sec_mjd = {18: 58804.5, 58: 59897.5, 85: 60624.0, 86: 60651.0}
paper = {18: (10.18, 4.37), 58: (14.77, 5.89), 85: (13.98, 5.28), 86: (18.88, 7.04)}
for j, (k, kind, nk) in enumerate([('A1', 'primary', 'n_in_prim'), ('A2', 'secondary', 'n_in_sec')]):
    a = ax[j]
    for b, col, off in [('g', '#2a7ab9', -0.08), ('r', '#c0392b', 0.08)]:
        q = R[(R.band == b) & (R[nk] >= 3)]
        A = q[f'{k}_mag'].values; e = np.maximum(q[f'e{k}_cov'], q[f'e{k}_boot']).values
        D = 1 - 10**(-0.4*A); eD = 0.4*np.log(10)*10**(-0.4*A)*e
        a.errorbar(mjd2yr(q.mjd_mid)+off, 100*D, 100*eD, fmt='o', color=col, label=f'ZTF {b} (season fit)', ms=4, capsize=2)
    t = T[(T.kind == kind) & (T.R_pix == 3.0)]
    a.errorbar([mjd2yr(sec_mjd[s]) for s in t.sector], 100*t.depth_vs_Tmag, 100*t.e_depth_vs_Tmag, fmt='s', color='k', label='TESS deficit / F(Tmag), R=3 pix', ms=5, capsize=2)
    a.plot([mjd2yr(sec_mjd[s]) for s in paper], [paper[s][j] for s in paper], 'x', color='gray', ms=8, label='paper Table 4 (diluted aperture)')
    a.set_ylabel(f'{kind} depth (% flux)'); a.grid(alpha=0.3)
ax[0].legend(fontsize=8, loc='lower left'); ax[1].set_xlabel('year')
ax[0].set_title('TIC 251169987: eclipse depth vs time')
plt.tight_layout(); plt.savefig(f'{out}/depth_vs_time.png', dpi=130)
