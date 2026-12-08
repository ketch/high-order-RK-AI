"""Exact upper bound for gamma of the example: minimize P_2 over the vertices of [0,delta]^18 (floating point, all 2^18),
then evaluate P_2 exactly at the minimizing vertex. Run: python3 gamma_upper.py"""
import numpy as np
from gamma_paper import *
P = polys(EXA, EXB)[2]; V = sorted({v for m in P for v in m}); ix = {v: i for i, v in enumerate(V)}; n = len(V)
def vmin(d):
    f = np.zeros(1 << n)
    for m, c in P.items(): f[sum(1 << ix[v] for v in m)] += float(c)*d**len(m)
    f = f.reshape((2,)*n)
    for k in range(n):                       # subset sums: value at every vertex
        g = np.moveaxis(f, k, 0); g[1] += g[0]
    f = f.reshape(-1); j = int(f.argmin()); return f[j], [V[i] for i in range(n) if j >> i & 1]
for D in (F(1602, 10000), F(1850, 10000), F(1860, 10000), F(19, 100)):
    v, S = vmin(float(D)); S = set(S); ex = sum(c*D**len(m) for m, c in P.items() if m <= S)
    print(float(D), n, 'min P_2 = %.4e' % v, 'exact value there %.4e' % float(ex), sorted(S) if ex < 0 else ''); assert abs(float(ex)-v) < 1e-12
