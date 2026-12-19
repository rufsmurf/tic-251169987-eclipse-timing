"""Contamination-robust TESS eclipse depths for TIC 251169987 from 15x15 TESScut cubes.

Usage: python3 -I tess_depths.py TESSDIR GAIA_CSV TESS_MINIMA_CSV OUTDIR

Idea: the eclipse flux DEFICIT (e-/s) summed over a large enough aperture does not depend on
how much light neighbours add; only the denominator (target flux) does. We therefore
 (1) fit, per pixel, a Gaussian eclipse deficit (exposure-integrated, fixed widths) plus a
     local line per event -> deficit image A(x,y) in e-/s;
 (2) sum A within radius R of the target for several R (curve of growth) -> dF;
 (3) divide by the SAME target flux for every sector: F_T from TIC Tmag=13.948
     (15000 e-/s at T=10, TESS Instrument Handbook), and, independently, by a per-sector
     PSF-fit flux of the target in the out-of-eclipse mean image (Gaussian PRF, Gaia positions).
 (4) also report the naive diluted depth dF(R)/F_aperture(R), which mimics an aperture analysis.
"""
import sys, os, glob, json
import numpy as np, pandas as pd
from astropy.io import fits
from astropy.wcs import WCS
from scipy.special import erf
from scipy.optimize import least_squares

tdir, gaia_csv, tmin_csv, out = sys.argv[1:5]
RA, DEC = 43.230621, 56.483749
P = 2.72450328; T0 = 2000.92785186         # BTJD, linear fit to TESS primaries
S1, S2 = 0.0395, 0.0545                    # d, Gaussian sigmas (paper Table 4 medians ~0.97 h, 1.30 h)
TMAG = 13.9484
FT_TMAG = 15000 * 10 ** (-0.4 * (TMAG - 10))
WIN = 0.30

tm = pd.read_csv(tmin_csv)
gaia = pd.read_csv(gaia_csv)
gaia['rp'] = gaia.phot_rp_mean_mag.fillna(gaia.phot_g_mean_mag - 0.8)


def gint(t, tc, s, texp):
    """Gaussian of unit peak averaged over an exposure of length texp centred on t."""
    a = (t - tc - texp / 2) / (np.sqrt(2) * s); b = (t - tc + texp / 2) / (np.sqrt(2) * s)
    return np.sqrt(np.pi / 2) * s * (erf(b) - erf(a)) / texp


def event_centres(sector, kind, tmin, tmax):
    q = tm[(tm.sector == sector) & (tm.eclipse == kind)]
    # off = median observed - linear ephemeris for this sector & kind; fill unfitted events with it
    ph = 0.0 if kind == 'primary' else 0.5
    E = np.round((q.btjd_tdb.values - T0) / P - ph)
    off = np.median(q.btjd_tdb.values - (T0 + (E + ph) * P))
    Eall = np.arange(np.ceil((tmin - T0) / P - ph - 0.2), np.floor((tmax - T0) / P - ph + 0.2) + 1)
    tc = T0 + (Eall + ph) * P + off
    obs = dict(zip(E.astype(int), q.btjd_tdb.values))
    return np.array([obs.get(int(e), c) for e, c in zip(Eall, tc)])


def fit_events(t, F, centres, s, texp):
    """F: (nt, npix). Joint linear LSQ: per-event offset+slope, one common Gaussian amplitude.
    Returns amplitude per pixel (positive = deficit), its error, and per-event amplitudes of the
    pixel-sum supplied as last column."""
    cols, rows = [], []
    sel = np.zeros(len(t), bool)
    for c in centres:
        sel |= np.abs(t - c) < WIN
    tt = t[sel]
    X = []
    used = []
    for c in centres:
        m = np.abs(tt - c) < WIN
        # need both flanks and the core
        if (np.sum(m & (tt < c - 0.12)) < 3) or (np.sum(m & (tt > c + 0.12)) < 3) or (np.sum(m & (np.abs(tt - c) < 0.04)) < 2):
            continue
        used.append(c)
    keep = np.zeros(len(tt), bool)
    for c in used:
        keep |= np.abs(tt - c) < WIN
    tt = tt[keep]; FF = F[sel][keep]
    nE = len(used)
    X = np.zeros((len(tt), 2 * nE + 1))
    for i, c in enumerate(used):
        m = np.abs(tt - c) < WIN
        X[m, 2 * i] = 1; X[m, 2 * i + 1] = tt[m] - c
    X[:, -1] = -sum(gint(tt, c, s, texp) * (np.abs(tt - c) < WIN) for c in used)
    coef, *_ = np.linalg.lstsq(X, FF, rcond=None)
    res = FF - X @ coef
    sig = np.std(res, axis=0) * np.sqrt(len(tt) / max(len(tt) - X.shape[1], 1))
    cov = np.linalg.inv(X.T @ X)
    eA = sig * np.sqrt(cov[-1, -1])
    # per-event amplitudes (for scatter-based error) on the last column (aperture sum)
    per = []
    for i, c in enumerate(used):
        m = np.abs(tt - c) < WIN
        Xi = np.vstack([np.ones(m.sum()), tt[m] - c, -gint(tt[m], c, s, texp)]).T
        ci, *_ = np.linalg.lstsq(Xi, FF[m, -1], rcond=None)
        per.append(ci[-1])
    return coef[-1], eA, np.array(per), nE


def psf_fit(img, wcs, ny, nx):
    """Gaussian-PRF fit of out-of-eclipse mean image; sources: Gaia RP<17 inside cutout+1 pix."""
    x, y = wcs.all_world2pix(gaia.ra.values, gaia.dec.values, 0)
    m = (gaia.rp < 17.0) & (x > -1.5) & (x < nx + 0.5) & (y > -1.5) & (y < ny + 0.5)
    xs, ys = x[m], y[m]
    it = int(np.argmin(gaia.sep.values[m]))
    yy, xx = np.mgrid[0:ny, 0:nx]
    ns = len(xs)

    def mod(p):
        dx, dy, sg, bg = p[:4]
        fl = p[4:]
        im = np.full(img.shape, bg)
        for k in range(ns):
            im = im + fl[k] / (2 * np.pi * sg ** 2) * np.exp(-((xx - xs[k] - dx) ** 2 + (yy - ys[k] - dy) ** 2) / (2 * sg ** 2))
        return im
    f0 = np.maximum(15000 * 10 ** (-0.4 * (gaia.rp.values[m] - 0.4 - 10)), 1)
    p0 = np.r_[0, 0, 0.8, np.percentile(img, 10), f0]
    lo = np.r_[-1, -1, 0.4, -np.inf, np.zeros(ns)]; hi = np.r_[1, 1, 2.0, np.inf, np.full(ns, np.inf)]
    r = least_squares(lambda p: ((mod(p) - img) / np.sqrt(np.abs(img) + 20)).ravel(), p0, bounds=(lo, hi))
    resid = img - mod(r.x)
    return dict(F_target=float(r.x[4 + it]), sigma_pix=float(r.x[2]), dx=float(r.x[0]), dy=float(r.x[1]),
                bg=float(r.x[3]), nsrc=int(ns), rms_resid=float(np.std(resid)), xt=float(xs[it] + r.x[0]), yt=float(ys[it] + r.x[1]))


rows = []
images = {}
for fn in sorted(glob.glob(f'{tdir}/s*/*.fits')):
    hd = fits.open(fn)
    sector = int(hd[0].header['SECTOR'])
    d = hd[1].data
    wcs = WCS(hd[2].header)
    t = d['TIME']; F = d['FLUX'].astype(float); q = d['QUALITY']
    ok = (q == 0) & np.isfinite(t) & np.all(np.isfinite(F.reshape(len(t), -1)), axis=1)
    t, F = t[ok], F[ok]
    nt, ny, nx = F.shape
    # own background: per frame 15th percentile of the cutout (crowded field; dF does not depend on it)
    bkg = np.percentile(F.reshape(nt, -1), 15, axis=1)
    F = F - bkg[:, None, None]
    texp = float(np.median(np.diff(t)))
    xt, yt = wcs.all_world2pix([[RA, DEC]], 0)[0]
    yy, xx = np.mgrid[0:ny, 0:nx]
    rr = np.hypot(xx - xt, yy - yt)
    Radii = [1.0, 1.5, 2.0, 2.5, 3.0, 3.5, 4.5]
    # out-of-eclipse mask (away from both eclipse families by > 0.25 d)
    pc = event_centres(sector, 'primary', t.min(), t.max()); sc = event_centres(sector, 'secondary', t.min(), t.max())
    ooe = np.all(np.abs(t[:, None] - np.r_[pc, sc][None, :]) > 0.25, axis=1)
    meanimg = np.median(F[ooe], axis=0)
    ps = psf_fit(meanimg, wcs, ny, nx)
    for kind, cen, s in [('primary', pc, S1), ('secondary', sc, S2)]:
        Fp = F.reshape(nt, -1)
        # add aperture sums as extra columns
        aps = np.stack([Fp[:, (rr.ravel() <= R)].sum(1) for R in Radii], axis=1)
        A, eA, per, nE = fit_events(t, np.hstack([Fp, aps]), cen, s, texp)
        npx = ny * nx
        Aimg = A[:npx].reshape(ny, nx)
        images[(sector, kind)] = Aimg
        # centroid of the deficit image (5x5 around target)
        cy, cx = int(round(yt)), int(round(xt))
        sub = Aimg[cy - 2:cy + 3, cx - 2:cx + 3]
        yg, xg = np.mgrid[cy - 2:cy + 3, cx - 2:cx + 3]
        w = np.clip(sub, 0, None)
        cenx, ceny = (w * xg).sum() / w.sum(), (w * yg).sum() / w.sum()
        for j, R in enumerate(Radii):
            dF = A[npx + j]; e_formal = eA[npx + j]
            # per-event amplitudes of this aperture sum -> scatter error
            _, _, perR, _ = fit_events(t, aps[:, [j]], cen, s, texp)
            e_scatter = np.std(perR, ddof=1) / np.sqrt(len(perR)) if len(perR) > 1 else np.nan
            Fap = np.median(aps[ooe, j])
            rows.append(dict(sector=sector, kind=kind, R_pix=R, n_events=nE, dF_eps=dF,
                             e_dF=max(e_formal, e_scatter), F_ap=Fap, depth_diluted=dF / Fap,
                             depth_vs_Tmag=dF / FT_TMAG, depth_vs_psf=dF / ps['F_target'],
                             e_depth_vs_Tmag=max(e_formal, e_scatter) / FT_TMAG,
                             F_target_psf=ps['F_target'], psf_sigma=ps['sigma_pix'],
                             deficit_centroid_minus_target_pix=float(np.hypot(cenx - xt, ceny - yt)),
                             texp_d=texp))
    print(sector, ps, flush=True)

R = pd.DataFrame(rows)
R.to_csv(f'{out}/tess_depths_all_radii.csv', index=False)
np.savez_compressed(f'{out}/tess_deficit_images.npz', **{f's{k[0]}_{k[1]}': v for k, v in images.items()})
pd.set_option('display.width', 250)
print(R[['sector', 'kind', 'R_pix', 'n_events', 'dF_eps', 'e_dF', 'F_ap', 'depth_diluted', 'depth_vs_Tmag', 'depth_vs_psf', 'deficit_centroid_minus_target_pix']].round(4).to_string())
