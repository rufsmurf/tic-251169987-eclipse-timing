"""ROUGH sensitivity of primary-eclipse depth to inclination for TIC 251169987.
Circular-orbit, spherical stars, linear limb darkening u=0.5 (both), numeric overlap.
For each radius ratio k=R2/R1 find (r1=R1/a, b=cos i / r1) that reproduce the TESS primary
deficit depth D1=0.249 and Gaussian-fit sigma 0.955 h (P=2.7245 d); surface-brightness ratio J
is set so the occultation depth D2=0.0995. Then report dD1/di (fractional per degree).
Usage: python3 -I incl_sensitivity.py"""
import numpy as np
from scipy.optimize import least_squares, curve_fit
P = 2.72450328 * 24  # h
u = 0.5
ng = 161
g = np.linspace(-1, 1, ng); X, Y = np.meshgrid(g, g); R2 = X**2 + Y**2; ins = R2 <= 1
mu = np.sqrt(np.clip(1 - R2, 0, 1)); I = np.where(ins, 1 - u * (1 - mu), 0); Itot = I.sum()

def blocked(d, k):  # fraction of star-1 LD flux covered by disk radius k (units R1) at centre distance d
    return I[(X - d)**2 + Y**2 <= k**2].sum() / Itot

def lc(r1, k, b, J, t):
    # projected separation in units of R1 (circular): z = sqrt(sin^2(phi) + cos^2 i cos^2(phi)) / r1
    ph = 2 * np.pi * t / P; cosi = b * r1
    z = np.sqrt(np.sin(ph)**2 + cosi**2 * np.cos(ph)**2) / r1
    L1 = 1.0; L2 = k**2 * J  # LD-integrated ratio approx (same u)
    f1 = np.array([blocked(zz, k) if zz < 1 + k else 0 for zz in z])
    return 1 - f1 * L1 / (L1 + L2)

def gsig(r1, k, b, J):
    t = np.linspace(-5.76, 5.76, 97); f = lc(r1, k, b, J, t)   # +-0.24 d window as in the paper
    try:
        p, _ = curve_fit(lambda t, A, s, c: c - A * np.exp(-0.5 * (t / s)**2), t, f, p0=[1 - f.min(), 1, 1], maxfev=5000)
    except RuntimeError:
        return 1 - f.min(), np.nan
    return 1 - f.min(), abs(p[1])

def J_for(k, b):
    f2 = I[(X - b / k)**2 + Y**2 <= (1 / k)**2].sum() / Itot
    # D2 = f2 k^2 J/(1+k^2 J) = 0.0995 ->  k^2 J (f2 - 0.0995) = 0.0995
    return 0.0995 / (k**2 * (f2 - 0.0995)) if f2 > 0.0995 else np.nan

for k in [0.5, 0.7, 0.9, 1.0]:
    best = None
    for b in np.linspace(0.3, 1 + k - 0.1, 25):
        J = J_for(k, b)
        if not np.isfinite(J) or J > 3: continue
        f1 = blocked(b, k); D1 = f1 / (1 + k**2 * J)
        if abs(D1 - 0.249) > 0.012: continue
        # width depends on r1: choose r1 matching sigma by 1-D search
        for r1 in np.linspace(0.05, 0.4, 36):
            _, s = gsig(r1, k, b, J)
            if np.isfinite(s) and (best is None or abs(s - 0.955) < best[0]): best = (abs(s - 0.955), r1, b, J, D1)
    if best is None or best[0] > 0.03:
        print(f'k={k}: no matching solution'); continue
    _, r1, b, J, D0 = best
    i = np.degrees(np.arccos(b * r1)); di = 0.2
    bp = np.cos(np.radians(i + di)) / r1
    Dp = blocked(bp, k) / (1 + k**2 * J)
    print(f'k={k}: r1=R1/a={r1:.3f} b={b:.3f} i={i:.2f} deg J={J:.2f} D1={D0:.3f}  dlnD1/di = {(Dp/D0-1)/di*100:+.1f} % per deg')
