import glob, sys
import numpy as np
from scipy.stats import fisher_exact
def wilson(k, n, z=1.96):
    p = k / n; d = 1 + z*z/n; c = (p + z*z/(2*n)) / d; h = z*np.sqrt(p*(1-p)/n + z*z/(4*n*n)) / d
    return c - h, c + h
rows = {}
for fn in sorted(glob.glob("out/*.txt")):
    L = [l.split() for l in open(fn) if l.strip() and not l.startswith("#")]
    L = [l for l in L if len(l) >= 9 and l[4] in "01"]
    if not L: continue
    key = fn[4:-4]
    rows[key] = L
for key, L in rows.items():
    n = len(L); k = sum(int(l[4]) for l in L); t = sum(float(l[8]) for l in L)
    lo, hi = wilson(k, n)
    print(f"{key:22s} n={n:4d} succ={k:3d} rate={100*k/n:5.1f}% [{100*lo:4.1f},{100*hi:4.1f}] wall={t:7.1f}s s/start={t/n:5.2f} s/success={'%.1f' % (t/k) if k else '-'}")
