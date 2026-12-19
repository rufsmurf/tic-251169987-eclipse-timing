"""Figures: (1) phase-folded eclipses per sector with the joint 'shared' model; (2) omega vs time.
Usage: python3 -I figures.py <windir> <joint_shared.json> <outdir>
"""
import sys, os, json, numpy as np
import matplotlib; matplotlib.use('Agg'); import matplotlib.pyplot as plt
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
from ebmodel import lightcurve
windir, jf, outdir = sys.argv[1:4]
J = json.load(open(jf)); P = 2.72450213; U = 0.45
BLUE, INK, GREY = '#257de0', '#191919', '#9c9c9c'
rsum, k, Js, inc = J['rsum'][0], J['k'][0], J['J'][0], J['inc'][0]
fig, ax = plt.subplots(4, 2, figsize=(10, 11), sharey='row')
for i, s in enumerate([18, 58, 85, 86]):
    d = np.loadtxt(f'{windir}/win_s{s}.csv', delimiter=',', skiprows=1)
    T0, ec, es, L3 = J[f'T0_{s}'][0], J[f'ecosw_{s}'][0], J[f'esinw_{s}'][0], J[f'L3_{s}'][0]
    ph = ((d[:, 0] - T0) / P + 0.25) % 1 - 0.25
    tm = np.linspace(T0 - 0.3 * P, T0 + 0.7 * P, 6000)
    texp, nsub = (0.0208333, 9) if s == 18 else (None, 1)
    mm = lightcurve(tm, T0, P, rsum / (1 + k), rsum * k / (1 + k), inc, ec, es, Js, L3, U, U, texp=texp, nsub=nsub)
    pm = ((tm - T0) / P + 0.25) % 1 - 0.25
    o = np.argsort(pm)
    for c, (a, b) in enumerate([(-0.08, 0.08), (0.42, 0.58)]):
        A = ax[i, c]
        A.plot(ph, d[:, 1], '.', ms=1.5, color=GREY, rasterized=True)
        A.plot(pm[o], mm[o], '-', lw=2, color=BLUE)
        A.axvline(0.5 if c else 0, color=INK, lw=0.6, ls=':')
        A.set_xlim(a, b)
        A.set_title(f'Sector {s} – {"primary" if c == 0 else "secondary"}' +
                    (f'   e cos ω = {ec:+.4f}, L3 = {L3:.2f}' if c else ''), fontsize=9, color=INK)
        A.spines[['top', 'right']].set_visible(False)
    ax[i, 0].set_ylabel('normalised flux')
ax[3, 0].set_xlabel('orbital phase'); ax[3, 1].set_xlabel('orbital phase')
fig.suptitle('TIC 251169987, TESS FFI (r=1.6 px aperture): joint eccentric EB model (blue), shared radii/J/i', fontsize=10)
plt.tight_layout(); plt.savefig(f'{outdir}/fig_eclipses.png', dpi=110)

# omega vs time
yrs = {18: 2019.87, 58: 2022.86, 85: 2024.85, 86: 2024.93}
W = [J[f'w_deg_{s}'] for s in [18, 58, 85, 86]]
x = np.array([yrs[s] for s in [18, 58, 85, 86]]); y = np.array([w[0] for w in W])
jk = np.degrees(np.array([0.00106, 0.00047, 0.00054, 0.00099]) / 0.243)  # jackknife ecosw errors -> omega
c = np.polyfit(x, y, 1, w=1 / jk)
f2, A = plt.subplots(figsize=(6, 4))
A.errorbar(x, y, yerr=jk, fmt='o', ms=8, color=BLUE, ecolor=INK, capsize=3)
xx = np.linspace(2019.5, 2025.3, 10); A.plot(xx, np.polyval(c, xx), '-', lw=2, color=GREY)
for s, xi, yi in zip([18, 58, 85, 86], x, y):
    A.annotate(f'S{s}', (xi, yi), textcoords='offset points', xytext=(-22, 6), fontsize=8, color=INK)
A.set_xlabel('year'); A.set_ylabel('argument of periastron ω (deg)')
A.set_title(f'ω̇ ≈ {c[0]:.2f}°/yr  →  U ≈ {360 / c[0]:.0f} yr (joint fit, jackknife errors)', fontsize=9)
A.spines[['top', 'right']].set_visible(False)
plt.tight_layout(); plt.savefig(f'{outdir}/fig_omega.png', dpi=110)
