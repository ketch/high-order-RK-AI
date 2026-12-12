"""Implied relative coefficient error per tree (checker A). usage: python3 implied_eps.py BASE PERT EPS
For each random tree t of the two dumps (same trees): Delta(t) = |d_pert(t) - d_base(t)| is the change of the defect
under a random relative perturbation of size EPS of all entries, and eps(t) = EPS |d_base(t)| / Delta(t) is the
relative coefficient error that would produce the observed defect, to first order. Prints per order the median and
maximum of eps(t) over the trees with Delta(t) resolved (Delta > 1e-5 |d_pert|, since the dumps carry 7 digits)."""
import sys, math, statistics as st
from collections import defaultdict
B = [l.split() for l in open(sys.argv[1])]; P = [l.split() for l in open(sys.argv[2])]; EPS = float(sys.argv[3])
assert len(B) == len(P) and all(x[2] == y[2] for x, y in zip(B, P))
r = defaultdict(list); unres = defaultdict(int)
for x, y in zip(B, P):
    n = int(x[0]); d = float(x[1]); dp = float(y[1]); D = abs(dp - d)
    if D <= 1e-5 * abs(dp) or D == 0: unres[n] += 1; continue
    r[n].append(EPS * abs(d) / D)
print('order  trees  median eps(t)  max eps(t)  unresolved')
for n in sorted(set(r) | set(unres)):
    v = r[n]
    print('%5d  %5d  %12.2e  %10.2e  %5d' % (n, len(v), st.median(v) if v else float('nan'), max(v) if v else float('nan'), unres[n]))
