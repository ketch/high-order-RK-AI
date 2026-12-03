"""Summarize search logs (search_sp.py and spine_ns.jl output lines) with Wilson 95% intervals.
Line format: tag p s k success maxres maxcoef c_s c_2 iters time [status]
Clean success: maxres < 1e-11 and maxcoef < 1e3 and c_2 > 1e-4 (excludes near-degenerate points).
usage: python summarize.py log1 log2 ...
"""
import sys, math
from collections import defaultdict

def wilson(k, n, z=1.96):
    if n == 0:
        return (0.0, 1.0)
    ph = k / n; d = 1 + z * z / n
    c = (ph + z * z / (2 * n)) / d; h = z * math.sqrt(ph * (1 - ph) / n + z * z / (4 * n * n)) / d
    return max(0.0, c - h), min(1.0, c + h)

stats = defaultdict(lambda: [0, 0, 0, set(), []])
for f in sys.argv[1:]:
    for line in open(f):
        t = line.split()
        if len(t) < 11 or not t[1].isdigit():
            continue
        try:
            mr, mc, c2 = float(t[5]), float(t[6]), float(t[8])
        except ValueError:
            continue
        key = t[0]; st = stats[key]
        if t[3] in st[3]:
            continue  # duplicate start
        st[3].add(t[3]); st[0] += 1
        if mr < 1e-10: st[1] += 1
        if mr < 1e-11 and mc < 1e3 and abs(c2) > 1e-4: st[2] += 1
        st[4].append(mr)
print(f"{'tag':40s} {'starts':>6s} {'<1e-10':>6s} {'clean':>6s}  clean rate [95% CI]   median final maxres  frac<1e-7  frac<1e-8  best")
for key in sorted(stats):
    n, k1, k2, _, mrs = stats[key]
    lo, hi = wilson(k2, n); mrs.sort()
    f7 = sum(m < 1e-7 for m in mrs) / n; f8 = sum(m < 1e-8 for m in mrs) / n
    print(f"{key:40s} {n:6d} {k1:6d} {k2:6d}  {100*k2/n:5.2f}% [{100*lo:.2f}, {100*hi:.2f}]   {mrs[len(mrs)//2]:.1e}   {f7:7.3f}  {f8:7.3f}  {mrs[0]:.1e}")
