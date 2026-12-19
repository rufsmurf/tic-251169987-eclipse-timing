"""Independent TESScut light-curve extraction for TIC 251169987 (tess-replication task).
Usage: python3 -I extract.py <cutout_dir> <out_dir>
Reads tess-sXXXX*_15x15_astrocut.fits in <cutout_dir>/d<sector>/ and writes lc_s<sector>.npz.
Aperture is chosen from a primary-eclipse difference image (pixels where the eclipse signal lives),
not from the paper's Gaussian weights. Several apertures are saved for systematics tests.
"""
import sys, glob, numpy as np
from astropy.io import fits
from astropy.wcs import WCS

RA, DEC = 43.230621, 56.483749
P = 2.72450213
T0P = 1793.861701          # one primary time, only used to locate eclipses for the difference image

cdir, odir = sys.argv[1], sys.argv[2]
for s in (18, 58, 85, 86):
    f = glob.glob(f"{cdir}/d{s}/*astrocut.fits")[0]
    h = fits.open(f)
    d = h[1].data
    t = d['TIME'].astype(float); q = d['QUALITY'].astype(int)
    F = d['FLUX'].astype(float); B = d['FLUX_BKG'].astype(float)
    pc1 = d['POS_CORR1'].astype(float); pc2 = d['POS_CORR2'].astype(float)
    good = np.isfinite(t) & np.all(np.isfinite(F.reshape(len(t), -1)), axis=1)
    t, q, F, B, pc1, pc2 = t[good], q[good], F[good], B[good], pc1[good], pc2[good]
    w = WCS(h[2].header)
    xc, yc = [float(v) for v in w.all_world2pix(RA, DEC, 0)]
    ny, nx = F.shape[1:]
    yy, xx = np.mgrid[:ny, :nx]
    r = np.hypot(xx - xc, yy - yc)
    # extra local background: median of faint pixels far from target (TESScut FLUX already has SPOC-like bkg removed)
    med = np.nanmedian(F, axis=0)
    far = (r >= 5) & (med < np.nanpercentile(med[r >= 5], 40))
    bloc = np.nanmedian(F[:, far], axis=1)
    Fs = F - bloc[:, None, None]
    # difference image: in primary eclipse (|phase|<0.02 d) minus nearby out-of-eclipse (0.2-0.4 d)
    ph = (t - T0P + 0.5 * P) % P - 0.5 * P
    use = (q & (128 | 32 | 4 | 8)) == 0
    ine = use & (np.abs(ph) < 0.025); oot = use & (np.abs(ph) > 0.2) & (np.abs(ph) < 0.4)
    diff = np.nanmedian(Fs[oot], axis=0) - np.nanmedian(Fs[ine], axis=0)
    # candidate apertures
    ap = {}
    ap['diff'] = (diff > 0.35 * diff[r < 3.5].max()) & (r < 3.5)         # pixels carrying the eclipse
    ap['c3x3'] = (np.abs(xx - round(xc)) <= 1) & (np.abs(yy - round(yc)) <= 1)
    ap['c1'] = (xx == round(xc)) & (yy == round(yc))
    ap['diffw'] = None                                             # difference-image weighted
    wgt = np.clip(diff, 0, None) * (r < 3.5); wgt /= wgt.sum()
    lcs = {}
    for k, m in ap.items():
        lcs[k] = (Fs * wgt).sum(axis=(1, 2)) if k == 'diffw' else Fs[:, m].sum(axis=1)
    # flux-weighted centroid in 5x5 box around target
    box = (np.abs(xx - xc) <= 2.5) & (np.abs(yy - yc) <= 2.5)
    Fb = np.where(box, Fs, 0)
    cx = (Fb * xx).sum(axis=(1, 2)) / Fb.sum(axis=(1, 2)); cy = (Fb * yy).sum(axis=(1, 2)) / Fb.sum(axis=(1, 2))
    imax = np.unravel_index(np.argmax(diff * (r < 4)), diff.shape)
    print(f"S{s}: target pix (x,y)=({xc:.2f},{yc:.2f}); diff-image peak at (x,y)=({imax[1]},{imax[0]}), "
          f"dist {np.hypot(imax[1]-xc, imax[0]-yc):.2f} px; diff-aperture npix={ap['diff'].sum()}; "
          f"ncad={len(t)}; median cadence {np.median(np.diff(t))*1440:.1f} min")
    np.savez(f"{odir}/lc_s{s}.npz", t=t, q=q, bkg=B[:, ap['c3x3']].sum(axis=1) if False else np.nanmedian(B, axis=(1, 2)),
             bloc=bloc, cx=cx, cy=cy, pc1=pc1, pc2=pc2, diff=diff, xc=xc, yc=yc,
             **{f"f_{k}": v for k, v in lcs.items()}, ap_diff=ap['diff'])
