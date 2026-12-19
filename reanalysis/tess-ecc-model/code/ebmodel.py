"""Minimal detached eclipsing-binary model: two spherical, linearly limb-darkened stars on an
eccentric Keplerian orbit, plus third light. No ellipsoidal/reflection terms (not needed for a
detached system fitted only near the eclipses after detrending).

Convention: primary eclipse (star 1 eclipsed by star 2) occurs at true anomaly nu = pi/2 - w.
With this convention, e cos w > 0 puts the secondary eclipse later than phase 0.5, and
e sin w > 0 makes the SECONDARY eclipse (near apastron) LONGER than the primary.
"""
import numpy as np

def kepler(M, e):
    E = M + e * np.sin(M)
    for _ in range(8):
        E = E - (E - e * np.sin(E) - M) / (1 - e * np.cos(E))
    return E

def true_anom(M, e):
    E = kepler(M, e)
    return 2 * np.arctan2(np.sqrt(1 + e) * np.sin(E / 2), np.sqrt(1 - e) * np.cos(E / 2))

def mean_anom_of_true(nu, e):
    E = 2 * np.arctan2(np.sqrt(1 - e) * np.sin(nu / 2), np.sqrt(1 + e) * np.cos(nu / 2))
    return E - e * np.sin(E)

_NR = 100
_rr = (np.arange(_NR) + 0.5) / _NR          # annulus centres, units of occulted radius
_dr = 1.0 / _NR

def blocked_fraction(d, Ro, Rc, u):
    """Fraction of a linearly limb-darkened star (radius Ro) hidden by an opaque disk (radius Rc)
    at projected centre separation d. Annulus integration."""
    d = np.atleast_1d(d)
    out = np.zeros_like(d)
    m = d < (Ro + Rc)
    if not np.any(m):
        return out
    dd = d[m][:, None]
    r = _rr[None, :] * Ro
    with np.errstate(invalid='ignore', divide='ignore'):
        c = (r ** 2 + dd ** 2 - Rc ** 2) / (2 * r * np.maximum(dd, 1e-12))
    frac = np.arccos(np.clip(c, -1, 1)) / np.pi       # fraction of annulus circumference inside occulter
    frac = np.where(dd + r <= Rc, 1.0, frac)
    frac = np.where(r >= dd + Rc, 0.0, frac)
    mu = np.sqrt(1 - _rr ** 2)
    I = 1 - u * (1 - mu)
    w = I * 2 * np.pi * _rr * _dr
    out[m] = (frac * w[None, :]).sum(1) / w.sum()
    return out

def lightcurve(t, T0, P, r1, r2, inc_deg, ecosw, esinw, J, L3, u1=0.5, u2=0.5, texp=None, nsub=1):
    """Normalised flux. r1, r2 = R/a. J = central surface-brightness ratio star2/star1 (TESS band).
    L3 = third-light fraction of total out-of-eclipse flux."""
    t = np.asarray(t, float)
    if texp is not None and nsub > 1:
        off = (np.arange(nsub) + 0.5) / nsub - 0.5
        tt = (t[:, None] + off[None, :] * texp).ravel()
        return lightcurve(tt, T0, P, r1, r2, inc_deg, ecosw, esinw, J, L3, u1, u2).reshape(len(t), nsub).mean(1)
    e = np.hypot(ecosw, esinw)
    w = np.arctan2(esinw, ecosw)
    inc = np.radians(inc_deg)
    nu0 = np.pi / 2 - w
    M0 = mean_anom_of_true(nu0, e)
    M = 2 * np.pi * (t - T0) / P + M0
    nu = true_anom(M, e)
    rsep = (1 - e ** 2) / (1 + e * np.cos(nu))
    s = np.sin(nu + w)
    d = rsep * np.sqrt(1 - (np.sin(inc) * s) ** 2)
    front2 = s > 0                       # star 2 nearer observer -> star 1 eclipsed
    L1 = r1 ** 2 * (1 - u1 / 3)
    L2 = r2 ** 2 * J * (1 - u2 / 3)
    f = np.ones_like(t) * (L1 + L2)
    near = d < (r1 + r2)
    m1 = near & front2; m2 = near & ~front2
    if m1.any():
        f[m1] -= L1 * blocked_fraction(d[m1], r1, r2, u1)
    if m2.any():
        f[m2] -= L2 * blocked_fraction(d[m2], r2, r1, u2)
    f = f / (L1 + L2)
    return f * (1 - L3) + L3
