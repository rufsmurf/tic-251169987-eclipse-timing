"""Cut eclipse windows and detrend each window with a line fitted to its out-of-eclipse flanks.
Usage: python3 -I prep.py <lcdir> <minima_csv> <outdir> [column]
column: 1 = r1.0 px aperture, 2 = r1.6 px (default), 3 = r2.3 px.
Cadences with local background > 2.5x the sector median background are dropped (scattered light).
Writes win_s<sector>.csv: btjd, flux, kind(0 prim/1 sec), window id.
"""
import sys, os, numpy as np
lcdir, mincsv, outdir = sys.argv[1], sys.argv[2], sys.argv[3]
col = int(sys.argv[4]) if len(sys.argv) > 4 else 2
os.makedirs(outdir, exist_ok=True)
P = 2.72450213
HALF, INNER = 0.30, 0.16   # window half-width; flank starts at |dt| > INNER

mins = np.genfromtxt(mincsv, delimiter=',', names=True, dtype=None, encoding=None)
for sec in [18, 58, 85, 86]:
    d = np.loadtxt(os.path.join(lcdir, f'lc_s{sec}.csv'), delimiter=',', skiprows=1)
    t, f, bk = d[:, 0], d[:, col], d[:, 4]
    ok = bk < 2.5 * np.median(bk)
    t, f = t[ok], f[ok]
    # reference epochs: sector 86 has its own primaries in the csv
    sm = mins[mins['sector'] == sec]
    pr = sm['btjd_tdb'][sm['eclipse'] == 'primary']; sc = sm['btjd_tdb'][sm['eclipse'] == 'secondary']
    T0 = np.median(pr - P * np.round((pr - pr[0]) / P)) if len(pr) else None
    ph2 = np.median(((sc - T0) / P) % 1)
    rows = []
    n0 = np.floor((t.min() - T0) / P) - 1; n1 = np.ceil((t.max() - T0) / P) + 1
    wid = 0
    for n in np.arange(n0, n1 + 1):
        for kind, tc in [(0, T0 + n * P), (1, T0 + (n + ph2) * P)]:
            m = np.abs(t - tc) < HALF
            fl = m & (np.abs(t - tc) > INNER)
            inn = m & (np.abs(t - tc) < 0.10)
            # need both flanks and in-eclipse coverage
            if (np.sum(fl & (t < tc)) < 5 * (1 if sec != 18 else 0.4) or np.sum(fl & (t > tc)) < 5 * (1 if sec != 18 else 0.4)
                    or np.sum(inn) < (20 if sec != 18 else 5)):
                continue
            c = np.polyfit(t[fl] - tc, f[fl], 1)
            fn = f[m] / np.polyval(c, t[m] - tc)
            for a, b in zip(t[m], fn):
                rows.append((a, b, kind, wid))
            wid += 1
    rows = np.array(rows)
    np.savetxt(os.path.join(outdir, f'win_s{sec}.csv'), rows, delimiter=',', fmt=['%.7f', '%.6f', '%d', '%d'],
               header='btjd,flux,kind,win', comments='')
    print(sec, 'T0=%.5f' % T0, 'sec phase %.5f' % ph2, 'windows prim/sec', len(set(rows[rows[:, 2] == 0, 3])),
          len(set(rows[rows[:, 2] == 1, 3])), 'npts', len(rows))
