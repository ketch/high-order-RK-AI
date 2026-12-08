"""Explicit lower bound of NOTES.md, Section 5: for odd v >= 37 with p+2-17v/8 >= 1,
 s_+(p) >= floor(p+3-17v/8) * (v(v-36)/144) * (1/2) log2(v/(8 pi)).  Also a numerical check of the zero estimates used."""
import numpy as np, math
from scipy.special import roots_jacobi, roots_legendre
for N in list(range(1, 60))+[100, 200]:
    z = roots_jacobi(N, 1, 0)[0].max(); assert (1-z)/2 <= math.pi**2/(N+1.5)**2
    n = N+1; th = np.arccos(roots_legendre(n)[0][::-1]); k = np.arange(1, n+1)
    assert np.all(th < k*np.pi/(n+.5)) and np.all(th > (k-.5)*np.pi/(n+.5))
def lower(p):
    best = 0
    for v in range(37, int(8*(p+2)/17)+1, 2):
        R = math.floor(p+3-17*v/8)
        if R >= 1: best = max(best, R*v*(v-36)/144*0.5*math.log2(v/(8*math.pi)))
    return math.floor(best)
for p in (100, 200, 300, 400, 500, 1000, 2000, 10000): print(p, 'Theorem 5:', lower(p), ' 2p-4:', 2*p-4, ' 0.236p^1.5:', round(.236*p**1.5), ' ratio to p^3 log2 p: %.1e' % (lower(p)/p**3/math.log2(p)))
