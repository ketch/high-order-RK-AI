"""Summarize eobj.jl / search.py logs: starts, ok (res < 1e-10), ok with node gap > 1e-6, best residual,
max|A,b| at the best start, |c2| at the best start; residual quantiles. Usage: python3 summarize.py logs..."""
import sys, re
import numpy as np
for fn in sys.argv[1:]:
    rows = []
    for line in open(fn):
        if not line.startswith('start') or ' res ' not in line:
            continue
        w = line.split()
        d = {w[i]: w[i + 1] for i in range(0, len(w) - 1, 2) if not w[i][0].isdigit()}
        rows.append(d)
    if not rows:
        print(fn, 'no starts'); continue
    res = np.array([float(d['res']) for d in rows])
    ok = res < 1e-10
    gap = np.array([float(d['gap']) for d in rows])
    mab = np.array([float(d['maxAb']) for d in rows])
    c2 = np.array([float(d['c2']) for d in rows])
    k = int(np.argmin(res))
    q = np.quantile(res, [0.1, 0.5])
    print('%-28s starts %4d ok %4d ok&gap>1e-6 %4d | best res %.2e (maxAb %.2e, c2 %.3e, gap %.1e) | q10 %.1e med %.1e'
          % (fn.split('/')[-1], len(rows), ok.sum(), (ok & (gap > 1e-6)).sum(), res[k], mab[k], c2[k], gap[k], q[0], q[1]))
    if ok.any():
        print('    ok: |c2| min %.2e max %.2e; maxAb min %.2e; gap min %.1e max %.1e'
              % (np.abs(c2[ok]).min(), np.abs(c2[ok]).max(), mab[ok].min(), gap[ok].min(), gap[ok].max()))
