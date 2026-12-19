"""Compare own eclipse times with the paper (input/tess-minima.csv); compute pair/triplet offsets,
per-sector weighted means, and within-sector linear trends.
Usage: python3 -I analyze.py <times.csv> <paper_minima.csv> [verbose]
"""
import sys, csv, numpy as np

P = 2.72450213
mine = [r for r in csv.DictReader(open(sys.argv[1]))]
paper = [r for r in csv.DictReader(open(sys.argv[2]))]
verbose = len(sys.argv) > 3
for r in mine:
    for k in ('t0', 'err', 'depth'):
        r[k] = float(r[k])
    r['sector'] = int(r['sector']); r['n'] = int(r['n']); r['ok'] = int(r['ok'])
# acceptance: coverage ok, err < 8 min, depth within 0.6-1.5x sector/type median
for s in (18, 58, 85, 86):
    for e in ('primary', 'secondary'):
        g = [r for r in mine if r['sector'] == s and r['eclipse'] == e and r['ok']]
        md = np.median([r['depth'] for r in g])
        for r in g:
            if not (0.6 * md < r['depth'] < 1.5 * md and r['err'] * 1440 < 8):
                r['ok'] = 0
acc = [r for r in mine if r['ok']]
# match with paper (nearest within 0.05 d, same type)
dts = []
for p in paper:
    tp = float(p['btjd_tdb'])
    c = [r for r in acc if r['eclipse'] == p['eclipse'] and abs(r['t0'] - tp) < 0.05]
    if c:
        dts.append((int(p['sector']), p['eclipse'], tp, (c[0]['t0'] - tp) * 1440, c[0]['err'] * 1440))
print(f"accepted {len(acc)} events (prim {sum(r['eclipse']=='primary' for r in acc)}, sec {sum(r['eclipse']=='secondary' for r in acc)}); "
      f"matched to paper: {len(dts)} of {len(paper)}")
for e in ('primary', 'secondary'):
    d = np.array([x[3] for x in dts if x[1] == e]); er = np.array([x[4] for x in dts if x[1] == e])
    print(f"  mine-paper {e}: median {np.median(d):+.2f} min, rms {np.std(d):.2f}, median|d|/err {np.median(np.abs(d-np.median(d))/er):.2f}")
if verbose:
    for x in dts:
        print(f"    S{x[0]} {x[1][:3]} {x[2]:.4f} mine-paper {x[3]:+6.2f} +- {x[4]:.2f} min")


def wmean(v, e):
    w = 1 / e ** 2; m = np.sum(w * v) / np.sum(w); em = 1 / np.sqrt(np.sum(w))
    chi2 = np.sum(((v - m) / e) ** 2)
    return m, em, chi2, len(v) - 1


def trend(t, v, e):
    A = np.vstack([np.ones_like(t), t - t.mean()]).T / e[:, None]
    c, *_ = np.linalg.lstsq(A, v / e, rcond=None)
    cov = np.linalg.inv(A.T @ A)
    return c[1], np.sqrt(cov[1, 1])


print("\nsector | pairs: N, wmean+-err (min), chi2/dof, slope (min/day) | triplets: N, wmean+-err, chi2/dof, slope | first->last pair")
out = {}
for s in (18, 58, 85, 86):
    pri = {r['n']: r for r in acc if r['sector'] == s and r['eclipse'] == 'primary'}
    sec = {r['n']: r for r in acc if r['sector'] == s and r['eclipse'] == 'secondary'}
    # pairs: secondary(n) - primary(n) - P/2 (secondary follows primary n); for S86 also allow sec n before
    pt, pv, pe, tt, tv, te = [], [], [], [], [], []
    for n, sr in sec.items():
        if n in pri:
            pt.append(sr['t0']); pv.append((sr['t0'] - pri[n]['t0'] - P / 2) * 1440)
            pe.append(np.hypot(sr['err'], pri[n]['err']) * 1440)
        if n in pri and n + 1 in pri:
            tt.append(sr['t0']); tv.append((sr['t0'] - 0.5 * (pri[n]['t0'] + pri[n + 1]['t0'])) * 1440)
            te.append(np.sqrt(sr['err'] ** 2 + 0.25 * pri[n]['err'] ** 2 + 0.25 * pri[n + 1]['err'] ** 2) * 1440)
    pt, pv, pe, tt, tv, te = map(np.array, (pt, pv, pe, tt, tv, te))
    o = np.argsort(pt); pt, pv, pe = pt[o], pv[o], pe[o]
    m1, e1, c1, d1 = wmean(pv, pe); s1, se1 = trend(pt, pv, pe)
    m2, e2, c2, d2 = wmean(tv, te) if len(tv) > 1 else (np.nan,) * 4
    s2, se2 = trend(tt, tv, te) if len(tv) > 2 else (np.nan, np.nan)
    print(f"S{s} | {len(pv)}, {m1:+.1f}+-{e1:.1f}, {c1:.1f}/{d1}, {s1:+.2f}+-{se1:.2f} | {len(tv)}, {m2:+.1f}+-{e2:.1f}, {c2:.1f}/{d2}, "
          f"{s2:+.2f}+-{se2:.2f} | {pv[0]:+.1f} -> {pv[-1]:+.1f}; median pair {np.median(pv):+.1f}, median triplet {np.median(tv) if len(tv) else np.nan:+.1f}")
    if verbose:
        for a, b, c in zip(pt, pv, pe):
            print(f"     pair sec@{a:.3f}: {b:+6.1f} +- {c:.1f}")
    out[s] = (m1, e1, m2, e2)
print(f"S18-S86 change: pairs {out[86][0]-out[18][0]:+.1f}+-{np.hypot(out[86][1],out[18][1]):.1f} min; "
      f"triplets {out[86][2]-out[18][2]:+.1f}+-{np.hypot(out[86][3],out[18][3]):.1f} min")
