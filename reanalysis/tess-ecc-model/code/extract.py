"""Extract simple-aperture light curves with local background from TESScut cutouts.
Usage: python3 -I extract.py <datadir> <outdir>
For each sector: target pixel from WCS; aperture = pixels within radius r_ap (px) of the target
whose median flux exceeds a threshold; background = per-cadence median of pixels > 4.5 px from target
that are not bright (below 60th percentile of the median image). Writes lc_s<sector>.csv and a png.
"""
import sys, glob, os, numpy as np
from astropy.io import fits
from astropy.wcs import WCS

RA, DEC = 43.230621, 56.483749
datadir, outdir = sys.argv[1], sys.argv[2]
os.makedirs(outdir, exist_ok=True)

for f in sorted(glob.glob(os.path.join(datadir, 's*', '*.fits'))):
    sec = int(os.path.basename(f).split('-')[1][1:])
    h = fits.open(f)
    d = h[1].data
    w = WCS(h[2].header)
    x0, y0 = w.all_world2pix([[RA, DEC]], 0)[0]
    t = d['TIME']; fl = d['FLUX']; q = d['QUALITY']
    good = np.isfinite(t) & (q == 0) & np.all(np.isfinite(fl.reshape(len(t), -1)), axis=1)
    t = t[good]; fl = fl[good]
    med = np.nanmedian(fl, axis=0)
    ny, nx = med.shape
    yy, xx = np.mgrid[0:ny, 0:nx]
    r = np.hypot(xx - x0, yy - y0)
    bkmask = (r > 4.5) & (med < np.percentile(med, 60))
    bkg = np.median(fl[:, bkmask], axis=1)
    fs = fl - bkg[:, None, None]
    meds = med - np.median(med[bkmask])
    out = {}
    for name, rap in [('ap1', 1.0), ('ap15', 1.6), ('ap2', 2.3)]:
        ap = r <= rap
        lc = fs[:, ap].sum(axis=1)
        out[name] = lc / np.nanmedian(lc)
        out[name + '_npix'] = ap.sum()
    np.savetxt(os.path.join(outdir, f'lc_s{sec}.csv'),
               np.c_[t, out['ap1'], out['ap15'], out['ap2'], bkg],
               delimiter=',', header='btjd,flux_r1.0,flux_r1.6,flux_r2.3,bkg_per_pix', comments='', fmt='%.7f')
    np.save(os.path.join(outdir, f'medimg_s{sec}.npy'), meds)
    print(sec, 'cam/ccd', h[0].header['CAMERA'], h[0].header['CCD'], 'N', len(t),
          'target px (%.2f,%.2f)' % (x0, y0), 'npix', out['ap1_npix'], out['ap15_npix'], out['ap2_npix'],
          'cadence %.1f s' % (np.median(np.diff(t)) * 86400), 'median bkg/pix %.1f' % np.median(bkg),
          'target-pixel e/s %.1f' % meds[int(round(y0)), int(round(x0))])
