"""Repeat the v1.1 aperture comparison for the 61 accepted events.
Use python3 check_aperture.py DIRECTORY. This program only reads local files.
Install numpy, scipy and astropy. Place the following unmodified MAST archives
in DIRECTORY. Each should contain the corresponding single 9 x 9 FITS cutout.
251169987_18.zip
https://mast.stsci.edu/tesscut/api/v0.1/astrocut?ra=43.230621&dec=56.483749&y=9&x=9&units=px&sector=18
251169987_58.zip
https://mast.stsci.edu/tesscut/api/v0.1/astrocut?ra=43.230621&dec=56.483749&y=9&x=9&units=px&sector=58
251169987_85.zip
https://mast.stsci.edu/tesscut/api/v0.1/astrocut?ra=43.230621&dec=56.483749&y=9&x=9&units=px&sector=85
251169987_86.zip
https://mast.stsci.edu/tesscut/api/v0.1/astrocut?ra=43.230621&dec=56.483749&y=9&x=9&units=px&sector=86
"""
import io
from pathlib import Path
import sys
import zipfile

import numpy as np
from astropy.io import fits
from astropy.wcs import WCS
from scipy.special import erf
from scipy.optimize import least_squares
from check_timing import read_times, offsets

# Frozen HJD predictor used for window placement, distinct from Table 2.
def prediction(k, j):
    u = 0.9257560873303782 + (k + j * 0.5124295284064097) * 2.7245022028242722
    return 2000.0 + u / (1.0 + 0.03286165171703937 * j / 1000.0) + 0.0008

def fit(t,y,model='gaussian',win=.24):
 sel=abs(t)<win
 x=t[sel];f=y[sel]
 if len(x)<11 or min(x)>-.17 or max(x)<.17:return
 Y=f/np.median(f);cad=np.median(np.diff(x))
 def fun(q):
  c,w,a,b,s=q
  d=x-c
  A=d+cad/2;B=d-cad/2
  if model=='gaussian':
   h=(erf(A/(w*2**.5))-erf(B/(w*2**.5)))*w*np.sqrt(np.pi/2)/cad
  else:
   h=w*(np.tanh(A/w)-np.tanh(B/w))/cad
  return Y-b-s*x+a*h
 ans=least_squares(fun,[0,.047,.09,1,0],bounds=([-.105,.01,.001,.65,-1],[.105,.12,.65,1.35,1]),loss='soft_l1',f_scale=.008)
 c,w,a,b,s=ans.x
 rms=np.median(abs(ans.fun))
 # Require data on both flanks, central coverage, no solution stuck at a boundary
 ok=(sum(abs(x-c)<.06)>=4 and sum(x<c-.09)>=2 and sum(x>c+.09)>=2 and abs(c)<.10 and .012<w<.115 and .012<a<.64 and rms<.05 and a>3*rms)
 return c,w,a,rms,len(x),ok

def run(directory):
    times = read_times(Path(__file__).with_name("tess-minima.csv"))
    if len(times) != 61:
        raise ValueError("Expected 61 timings in Table A1")
    Y, X = np.indices((9, 9))
    sky_mask = np.hypot(X - 4, Y - 4) >= 3.5
    output = {"original": {}, "target": {}}
    print("sector,centre,primary_pct,secondary_pct")
    for s in (18, 58, 85, 86):
        with zipfile.ZipFile(directory / f"251169987_{s}.zip") as z:
            files = [n for n in z.namelist() if n.lower().endswith(".fits")]
            if len(files) != 1:
                raise ValueError("Expected one FITS file")
            with fits.open(io.BytesIO(z.read(files[0]))) as f:
                if int(f[0].header["SECTOR"]) != s:
                    raise ValueError("Sector mismatch")
                x0, y0 = WCS(f[2].header).all_world2pix([[43.230621, 56.483749]], 0)[0]
                data = f[1].data
                t, a = data["TIME"].astype(float), data["FLUX"].astype(float)
                ok = (data["QUALITY"] == 0) & np.isfinite(t) & np.isfinite(a).all(axis=(1, 2))
                a, t = a[ok], t[ok]
        sky = np.median(a[:, sky_mask], axis=1)
        for name, x, y in (("original", 4, 4), ("target", x0, y0)):
            w = np.exp(-0.5 * (np.hypot(X - x, Y - y) / 0.9)**2)
            flux = (a * (w / w.sum())).sum(axis=(1, 2)) - sky
            depths = [[], []]
            for key, published in times.items():
                sector, k, eclipse = key
                if s != sector:
                    continue
                j = int(eclipse == "secondary")
                predicted = prediction(k, j)
                q = fit(t - predicted, flux)
                if q is None or not q[-1]:
                    raise ValueError(f"Event no longer passes cuts: {key}")
                observed = predicted + q[0]
                if name == "original" and abs(observed - published) > 0.00000051:
                    raise ValueError(f"Check fit against Table A1: {key}")
                output[name][key] = observed
                depths[j].append(100 * q[2])
            print(f"{s},{name},{np.median(depths[0]):.2f},{np.median(depths[1]):.2f}")
    for name, events in output.items():
        by_sector = offsets(events)
        if sum(map(len, by_sector.values())) != 22:
            raise ValueError("Expected 22 complete triplets")
        advance = np.median(by_sector[18]) - np.median(by_sector[86])
        print(f"{name} advance (min) = {advance:.1f}")

if __name__ == "__main__":
    if len(sys.argv) != 2:
        raise SystemExit("Usage: python3 check_aperture.py DIRECTORY")
    run(Path(sys.argv[1]))
