"""Fit every TESS eclipse of TIC 251169987 with a symmetric template; estimate timing errors.
Usage: python3 -I fit_times.py <lc_dir> <out_csv> [aperture=diff] [template=gg] [qmode=default] [half=0.30]
 template gg  : 1 - D*exp(-0.5*|x/w|^p)  (generalised Gaussian, symmetric)
 template trap: smoothed trapezoid (total half-width a, flat half-width b, tanh edges)
 qmode default: drop cadences with quality bits 4,8,32,128 (desat/coarse/manual exclude/earth point)
 qmode strict : keep only QUALITY==0 (also drops 2048 stray-light and 16384 flags)
Shape parameters are fitted once per sector and eclipse type from all events (stack aligned on
preliminary centres), then frozen; per event we fit t0, depth and a quadratic baseline.
Errors: formal (scaled by reduced chi2), prayer-bead (cyclic residual shifts) and moving-block bootstrap.
"""
import sys, numpy as np
from scipy.optimize import least_squares

P = 2.72450213
T0P = 1793.861701
lcdir, outcsv = sys.argv[1], sys.argv[2]
APER = sys.argv[3] if len(sys.argv) > 3 else 'diff'
TMPL = sys.argv[4] if len(sys.argv) > 4 else 'gg'
QMODE = sys.argv[5] if len(sys.argv) > 5 else 'default'
HALF = float(sys.argv[6]) if len(sys.argv) > 6 else 0.30
SECGUESS = {18: 0.5 * P + 48 / 1440, 58: 0.5 * P + 5 / 1440, 85: 0.5 * P - 23 / 1440, 86: 0.5 * P - 31 / 1440}
EXPT = {18: 30 / 1440, 58: 200 / 86400, 85: 200 / 86400, 86: 200 / 86400}
rng = np.random.default_rng(42)


def shape(x, sp):
    if TMPL == 'gg':
        w, p = sp
        return np.exp(-0.5 * np.abs(x / w) ** p)
    a, b = sp           # trapezoid: full depth for |x|<b, linear to 0 at |x|=a (smoothed by supersampling)
    a = max(a, b + 1e-4)
    return np.clip((a - np.abs(x)) / (a - b), 0, 1)


def model(par, t, tm, sp, nsub, texp):
    t0, D, c0, c1, c2 = par
    if nsub > 1:
        off = (np.arange(nsub) + 0.5) / nsub - 0.5
        tt = t[:, None] + off[None, :] * texp
        s = shape(tt - t0, sp).mean(axis=1)
    else:
        s = shape(t - t0, sp)
    x = t - tm
    return (c0 + c1 * x + c2 * x * x) * (1 - D * s)


def fit_one(t, f, tm, sp, nsub, texp, t0g):
    p0 = [t0g, 0.1, np.median(f), 0, 0]
    lo = [t0g - 0.12, 0.0, -np.inf, -np.inf, -np.inf]; hi = [t0g + 0.12, 0.9, np.inf, np.inf, np.inf]
    r = least_squares(lambda p: model(p, t, tm, sp, nsub, texp) - f, p0, bounds=(lo, hi), x_scale='jac')
    return r


def grid_t0(t, f, tm, sp, nsub, texp, tpred):
    best = None
    for tg in np.arange(tpred - 0.12, tpred + 0.1201, 0.005):
        r = fit_one(t, f, tm, sp, nsub, texp, tg)
        if best is None or r.cost < best.cost:
            best = r
    return best


rows = []
for s in (18, 58, 85, 86):
    z = np.load(f"{lcdir}/lc_s{s}.npz")
    t, q, fl = z['t'], z['q'], z[f'f_{APER}']
    bad = (q & (4 | 8 | 32 | 128)) != 0 if QMODE == 'default' else q != 0
    t, fl, bk, cx, cy = t[~bad], fl[~bad], z['bloc'][~bad], z['cx'][~bad], z['cy'][~bad]
    fl = fl / np.nanmedian(fl)
    dumps = z['t'][(z['q'] & 32) != 0]
    nsub = 11 if s == 18 else 1
    texp = EXPT[s]
    n0, n1 = int(np.floor((t.min() - T0P) / P)) - 1, int(np.ceil((t.max() - T0P) / P)) + 1
    events = []
    for n in range(n0, n1 + 1):
        for kind, ph in (('primary', 0.0), ('secondary', SECGUESS[s])):
            tp = T0P + n * P + ph
            m = np.abs(t - tp) < HALF
            if m.sum() < 10:
                continue
            events.append((n, kind, tp, m))
    for kind in ('primary', 'secondary'):
        ev = [e for e in events if e[1] == kind]
        sp = (0.045, 2.0) if TMPL == 'gg' else (0.11, 0.02)
        # two iterations: fit events with current shape -> refit shape on the stacked, re-centred data
        for it in range(3):
            stack_x, stack_y = [], []
            prelim = []
            for n, k, tp, m in ev:
                r = grid_t0(t[m], fl[m], tp, sp, nsub, texp, tp)
                prelim.append(r.x)
                base = r.x[2] + r.x[3] * (t[m] - tp) + r.x[4] * (t[m] - tp) ** 2
                stack_x.append(t[m] - r.x[0]); stack_y.append(fl[m] / base)
            X = np.concatenate(stack_x); Y = np.concatenate(stack_y)
            Dm = np.median([p[1] for p in prelim])

            def sres(v):
                spp = tuple(v[:2])
                if nsub > 1:
                    off = (np.arange(nsub) + 0.5) / nsub - 0.5
                    ss = shape(X[:, None] + off[None, :] * texp, spp).mean(axis=1)
                else:
                    ss = shape(X, spp)
                return 1 - v[2] * ss - Y
            lo = [0.01, 0.8, 0] if TMPL == 'gg' else [0.03, 0.0, 0]
            hi = [0.2, 6.0, 1] if TMPL == 'gg' else [0.3, 0.2, 1]
            rs = least_squares(sres, [sp[0], sp[1], Dm], bounds=(lo, hi), loss='soft_l1', f_scale=0.01)
            sp = tuple(rs.x[:2])
        print(f"S{s} {kind}: template {TMPL} shape={np.round(sp,4)} depth={rs.x[2]:.4f}")
        for (n, k, tp, m) in ev:
            tt, ff = t[m], fl[m]
            r = grid_t0(tt, ff, tp, sp, nsub, texp, tp)
            t0 = r.x[0]
            # coverage checks: points inside eclipse core and on both flanks
            core = np.sum(np.abs(tt - t0) < 0.04); lft = np.sum(tt - t0 < -0.15); rgt = np.sum(tt - t0 > 0.15)
            need = 3 if s == 18 else 20
            ok = core >= need and lft >= need and rgt >= need and r.x[1] > 0.02 and abs(t0 - tp) < 0.115
            res = r.fun
            sig = 1.4826 * np.median(np.abs(res - np.median(res)))
            J = r.jac
            try:
                cov = np.linalg.inv(J.T @ J) * np.sum(res ** 2) / (len(res) - 5)
                efor = np.sqrt(cov[0, 0])
            except np.linalg.LinAlgError:
                efor = np.nan
            mod = ff - res
            # prayer bead: cyclic shifts of residuals
            pb = []
            shifts = np.linspace(0, len(res), 41, endpoint=False).astype(int)[1:]
            for sh in shifts:
                rr = fit_one(tt, mod + np.roll(res, sh), tp, sp, nsub, texp, t0)
                pb.append(rr.x[0])
            # moving-block bootstrap (block ~ 1 h)
            L = max(2, int(round((1 / 24) / np.median(np.diff(tt)))))
            bs = []
            for _ in range(60):
                idx = np.concatenate([np.arange(i, i + L) for i in rng.integers(0, len(res) - L, len(res) // L + 1)])[:len(res)]
                rr = fit_one(tt, mod + res[idx], tp, sp, nsub, texp, t0)
                bs.append(rr.x[0])
            epb, ebs = np.std(pb), np.std(bs)
            nd = dumps[np.argmin(np.abs(dumps - t0))] if len(dumps) else np.nan
            # systematics indicators inside the window
            bsl = np.polyfit(tt - t0, bk[m], 1)[0]
            cxs = np.polyfit(tt - t0, cx[m], 1)[0]; cys = np.polyfit(tt - t0, cy[m], 1)[0]
            rows.append(dict(sector=s, n=n, eclipse=k, t0=t0, err_formal=efor, err_pb=epb, err_bs=ebs,
                             err=max(efor, epb, ebs), depth=r.x[1], rms=sig, npts=len(tt), ok=int(ok),
                             dt_dump=t0 - nd, bkg_med=np.median(bk[m]), bkg_slope=bsl,
                             cx_slope=cxs, cy_slope=cys))
            print(f"  {k[:3]} n={n:4d} t0={t0:.5f} err={max(efor,epb,ebs)*1440:5.1f} min (f {efor*1440:.1f} pb {epb*1440:.1f} bs {ebs*1440:.1f}) "
                  f"D={r.x[1]:.3f} ok={int(ok)} dump {1440*(t0-nd):+.0f} min")

import csv
with open(outcsv, 'w', newline='') as fh:
    w = csv.DictWriter(fh, fieldnames=list(rows[0].keys()))
    w.writeheader()
    for r in rows:
        w.writerow({k: (f"{v:.6f}" if isinstance(v, float) else v) for k, v in r.items()})
