"""Plot pair offsets (sec(n)-pri(n)-P/2) per sector: this work vs paper. Usage: plot_pairs.py mine.csv paper.csv out.png"""
import sys, csv, numpy as np, matplotlib; matplotlib.use('Agg'); import matplotlib.pyplot as plt
P = 2.72450213
m = [r for r in csv.DictReader(open(sys.argv[1]))]; p = list(csv.DictReader(open(sys.argv[2])))
fig, ax = plt.subplots(1, 4, figsize=(13, 3.6), sharey=False)
for a, s in zip(ax, (18, 58, 85, 86)):
    pri = {r['n']: r for r in m if int(r['sector']) == s and r['eclipse'] == 'primary' and r['ok'] == '1' and float(r['err']) < 8/1440}
    for r in m:
        if int(r['sector']) == s and r['eclipse'] == 'secondary' and r['ok'] == '1' and float(r['err']) < 8/1440 and r['n'] in pri:
            t = float(r['t0']); v = (t - float(pri[r['n']]['t0']) - P/2) * 1440; e = np.hypot(float(r['err']), float(pri[r['n']]['err'])) * 1440
            a.errorbar(t, v, e, fmt='o', color='#1f5fa8', ms=5, capsize=2)
    d = {(int(q['cycle']), q['eclipse']): float(q['btjd_tdb']) for q in p if int(q['sector']) == s}
    for (c, e), t in d.items():
        if e == 'secondary' and (c, 'primary') in d:
            a.plot(t, (t - d[(c, 'primary')] - P/2) * 1440, 'x', color='#c0392b', ms=7, mew=2)
    a.set_title(f'Sector {s}'); a.set_xlabel('BTJD'); a.grid(alpha=.3)
ax[0].set_ylabel('secondary - primary - P/2 (min)')
ax[0].plot([], [], 'o', color='#1f5fa8', label='this work (±1σ)'); ax[0].plot([], [], 'x', color='#c0392b', label='paper Table A1'); ax[0].legend(fontsize=8)
plt.tight_layout(); plt.savefig(sys.argv[3], dpi=110)
