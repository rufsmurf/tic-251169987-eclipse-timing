"""Per-season ZTF eclipse depths for TIC 251169987.

Usage: python3 -I ztf_depths.py RAWDIR OUTDIR
RAWDIR holds ztf_g.csv, ztf_r.csv (IRSA nph_light_curves, CIRCLE 0.0004 deg around
RA 43.230621 Dec +56.483749). Model per band and season, in magnitudes:
  m = zp[field] + A1*G(dphi1; s1) + A2*G(dphi2; s2) + c1*cos(2 pi phi) + c2*cos(4 pi phi)
G is a unit Gaussian in time (days) wrapped in phase; primary centre fixed to the TESS
linear ephemeris, secondary centre free per season; widths s1, s2 fixed to the
all-season fit of the same band. A1, A2 are depths in mag (positive = fainter).
"""
import sys, json
import numpy as np, pandas as pd
from scipy.optimize import least_squares

P = 2.72450328            # d, linear fit to TESS primary minima (tess-minima.csv)
T0 = 2457000 + 2000.92785186  # BJD_TDB; ZTF hjd used directly (HJD-BJD diff < 2 min, << width)

raw, out = sys.argv[1], sys.argv[2]


def season_of(mjd):
    # observing season label = calendar year in which the season starts (cut at 1 May)
    return np.floor((mjd - 58239.0) / 365.25).astype(int) + 2018


def gauss_phase(t, tc, s):
    dt = (t - tc + 0.5 * P) % P - 0.5 * P
    return np.exp(-0.5 * (dt / s) ** 2)


def model(p, t, fidx, nf, widths=None):
    zp = p[:nf]
    A1, A2, dt2, c1, c2 = p[nf:nf + 5]
    if widths is None:
        s1, s2 = p[nf + 5:nf + 7]
    else:
        s1, s2 = widths
    ph = ((t - T0) / P) % 1.0
    m = zp[fidx] + A1 * gauss_phase(t, T0, s1) + A2 * gauss_phase(t, T0 + 0.5 * P + dt2, s2)
    m += c1 * np.cos(2 * np.pi * ph) + c2 * np.cos(4 * np.pi * ph)
    return m


def fit(d, widths=None, dt2_0=0.0):
    fields = sorted(d.field.unique())
    fidx = np.searchsorted(fields, d.field.values)
    nf = len(fields)
    t, y, e = d.hjd.values, d.mag.values, d.magerr.values
    e = np.sqrt(e ** 2 + 0.008 ** 2)   # floor for ZTF systematics
    p0 = [np.median(y[fidx == i]) for i in range(nf)] + [0.12, 0.05, dt2_0, 0.0, 0.0]
    lo = [-np.inf] * nf + [-0.5, -0.5, -0.25, -0.1, -0.1]
    hi = [np.inf] * nf + [1.5, 1.5, 0.25, 0.1, 0.1]
    if widths is None:
        p0 += [0.045, 0.055]; lo += [0.01, 0.01]; hi += [0.15, 0.15]
    f = lambda p: (y - model(p, t, fidx, nf, widths)) / e
    r = least_squares(f, p0, bounds=(lo, hi), loss='soft_l1', f_scale=3.0)
    J = r.jac
    res = f(r.x)
    dof = max(len(y) - len(r.x), 1)
    rchi2 = np.sum(np.minimum(res ** 2, 9.0)) / dof   # clipped chi2 for scaling
    try:
        cov = np.linalg.inv(J.T @ J) * max(rchi2, 1.0)
        err = np.sqrt(np.diag(cov))
    except np.linalg.LinAlgError:
        err = np.full(len(r.x), np.nan)
    # number of points inside +-1.5 sigma of each eclipse
    s1, s2 = (widths if widths is not None else r.x[nf + 5:nf + 7])
    n1 = int(np.sum(gauss_phase(t, T0, s1) > np.exp(-0.5 * 1.5 ** 2)))
    n2 = int(np.sum(gauss_phase(t, T0 + 0.5 * P + r.x[nf + 2], s2) > np.exp(-0.5 * 1.5 ** 2)))
    return r.x, err, nf, rchi2, n1, n2, len(y)


def boot(d, widths, dt2_0, nb=300, seed=1):
    rng = np.random.default_rng(seed)
    A = []
    for _ in range(nb):
        dd = d.iloc[rng.integers(0, len(d), len(d))]
        x, *_ , = fit(dd, widths, dt2_0)[:1]
        nf = dd.field.nunique()
        A.append(x[nf:nf + 3])
    return np.std(np.array(A), axis=0)


rows = []
glob = {}
for b in 'gr':
    d = pd.read_csv(f'{raw}/ztf_{b}.csv')
    d = d[(d.catflags == 0) & (d.magerr < 0.05)].copy()
    d['season'] = season_of(d.mjd.values)
    x, err, nf, rc, n1, n2, n = fit(d)
    glob[b] = dict(A1=x[nf], A2=x[nf + 1], dt2=x[nf + 2], s1=x[nf + 5], s2=x[nf + 6],
                   eA1=err[nf], eA2=err[nf + 1], es1=err[nf + 5], es2=err[nf + 6], rchi2=rc, n=n)
    widths = (x[nf + 5], x[nf + 6])
    print(b, 'global', {k: round(v, 4) for k, v in glob[b].items()})
    for s, ds in d.groupby('season'):
        if len(ds) < 30:
            continue
        xs, es, nfs, rcs, n1, n2, n = fit(ds, widths, glob[b]['dt2'])
        eb = boot(ds, widths, glob[b]['dt2'], nb=200, seed=s)
        rows.append(dict(band=b, season=s, mjd_mid=float(np.median(ds.mjd)), n=n, n_in_prim=n1, n_in_sec=n2,
                         A1_mag=xs[nfs], eA1_cov=es[nfs], eA1_boot=eb[0],
                         A2_mag=xs[nfs + 1], eA2_cov=es[nfs + 1], eA2_boot=eb[1],
                         dt2_min=xs[nfs + 2] * 1440, edt2_min_cov=es[nfs + 2] * 1440, edt2_min_boot=eb[2] * 1440,
                         rchi2=rcs))
        print(rows[-1])

R = pd.DataFrame(rows)
R.to_csv(f'{out}/ztf_season_depths.csv', index=False)
json.dump(glob, open(f'{out}/ztf_global_fit.json', 'w'), indent=1)

# trend tests: weighted linear fit of depth vs time, using max(cov, boot) errors
tr = {}
for b in 'gr':
    for k in ['A1', 'A2']:
        q = R[(R.band == b) & (R[f'n_in_{"prim" if k == "A1" else "sec"}'] >= 3)]
        y = q[f'{k}_mag'].values
        e = np.maximum(q[f'e{k}_cov'].values, q[f'e{k}_boot'].values)
        tyr = (q.mjd_mid.values - 59500) / 365.25
        w = 1 / e ** 2
        A = np.vstack([np.ones_like(tyr), tyr]).T
        cov = np.linalg.inv(A.T @ (A * w[:, None]))
        c = cov @ (A.T @ (w * y))
        chi2 = np.sum(w * (y - A @ c) ** 2)
        mean = np.sum(w * y) / np.sum(w)
        chi2c = np.sum(w * (y - mean) ** 2)
        dof = len(y) - 2
        sc = np.sqrt(max(chi2 / dof, 1.0)) if dof > 0 else 1.0
        tr[f'{b}_{k}'] = dict(nseasons=len(y), wmean_mag=mean, slope_mag_per_yr=c[1], eslope=np.sqrt(cov[1, 1]) * sc,
                              signif_sigma=c[1] / (np.sqrt(cov[1, 1]) * sc), chi2_const=chi2c, dof_const=len(y) - 1,
                              chi2_lin=chi2, dof_lin=dof)
        print(b, k, tr[f'{b}_{k}'])
json.dump(tr, open(f'{out}/ztf_trend.json', 'w'), indent=1)
