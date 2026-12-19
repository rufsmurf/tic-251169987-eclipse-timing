"""Estimate per-sector contamination of the r=1.6 px aperture from Gaia DR3 neighbours.
Usage: python3 -I contam.py <gaia_csv> <datadir>
TESS mag from Gaia (Stassun et al. 2019 relation; T = G - 0.43 if no colour; RP-0.0 fallback
when only RP exists, as for the 3.2" neighbour). PSF approximated as a circular Gaussian, sigma
given per run (0.7 and 1.0 px). Positions propagated to the sector epoch with Gaia proper motions.
Reports fraction of aperture flux that is not from the target (contaminating ratio C = F_others/F_total).
"""
import sys, glob, os, numpy as np
from astropy.io import fits
from astropy.wcs import WCS
from scipy.special import erf

g = np.genfromtxt(sys.argv[1], delimiter=',', names=True)
G, BP, RP = g['phot_g_mean_mag'], g['phot_bp_mean_mag'], g['phot_rp_mean_mag']
c = BP - RP
T = G - 0.00522555 * c ** 3 + 0.0891337 * c ** 2 - 0.633923 * c + 0.0324473
T = np.where(np.isfinite(T), T, G - 0.43)
T = np.where(np.isfinite(T), T, RP)        # only RP available
ok = np.isfinite(T)
print('target T est %.2f; 3.2" nbr T est %.2f; 22" nbr T est %.2f' % (T[0], T[1], T[6]))

def pixfrac(dx, dy, s):
    # fraction of a Gaussian centred at (dx,dy) (pixel units relative to a pixel centre) inside that pixel
    fx = 0.5 * (erf((0.5 - dx) / (np.sqrt(2) * s)) - erf((-0.5 - dx) / (np.sqrt(2) * s)))
    fy = 0.5 * (erf((0.5 - dy) / (np.sqrt(2) * s)) - erf((-0.5 - dy) / (np.sqrt(2) * s)))
    return fx * fy

for f in sorted(glob.glob(os.path.join(sys.argv[2], 's*', '*.fits'))):
    sec = int(os.path.basename(f).split('-')[1][1:])
    h = fits.open(f)
    w = WCS(h[2].header)
    tmid = np.nanmedian(h[1].data['TIME'])
    yr = 2014.0 + (tmid + 2457000 - 2456658.5) / 365.25  # approx calendar year
    dt = yr - 2016.0
    ra = g['ra'] + np.nan_to_num(g['pmra']) * dt / 3.6e6 / np.cos(np.radians(g['dec']))
    de = g['dec'] + np.nan_to_num(g['pmdec']) * dt / 3.6e6
    x, y = w.all_world2pix(np.c_[ra, de], 0).T
    ny, nx = h[1].data['FLUX'].shape[1:]
    yy, xx = np.mgrid[0:ny, 0:nx]
    ap = np.hypot(xx - x[0], yy - y[0]) <= 1.6
    flux = 10 ** (-0.4 * (T - 10))
    for s in (0.7, 1.0):
        inap = np.zeros(len(T))
        for i in np.where(ok)[0]:
            inap[i] = flux[i] * pixfrac(xx[ap] - x[i], yy[ap] - y[i], s).sum()
        C = inap[1:].sum() / inap.sum()
        top = np.argsort(inap[1:])[::-1][:3] + 1
        print(f'S{sec} year {yr:.2f} psf_sigma {s}: contamination C = {C:.3f}; target captured {inap[0]/flux[0]:.2f}; '
              'top contaminants: ' + ', '.join(f'{g["sep"][i]:.1f}" T={T[i]:.2f} share={inap[i]/inap.sum():.3f}' for i in top))
