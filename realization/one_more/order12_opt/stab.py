"""Linear stability: R(z) = 1 + sum_k z^k b A^(k-1) 1.  Real interval [-x,0]: largest x with |R| <= 1 (+1e-9) on the whole interval; imaginary interval [0, iy] likewise.
Also the largest amplification of rounding errors in one step, max_i sum_j |a_ij|.   usage: stab.py FILE..."""
import sys
from mpmath import mp, mpf, mpc
mp.dps = 50
for f in sys.argv[1:]:
    L = [l.split() for l in open(f) if l.strip() and l[0] != '#']; s = max(int(w[1]) for w in L); A = [[mpf(0)]*s for _ in range(s)]; b = [mpf(0)]*s
    for w in L:
        if w[0] == 'a': A[int(w[1])-1][int(w[2])-1] = mpf(w[3])
        if w[0] == 'b': b[int(w[1])-1] = mpf(w[2])
    v = [mpf(1)]*s; p = [mpf(1)]
    for k in range(s): p.append(sum(x*y for x, y in zip(b, v))); v = [sum(A[i][j]*v[j] for j in range(i)) for i in range(s)]
    R = lambda z: mp.polyval(p[::-1], z)
    def reach(d, tol):
        x = mpf(0); h = mpf('0.01')
        while x < 40 and abs(R(d*(x+h))) <= 1+tol: x += h
        return float(x)
    print('%-24s s = %d  real interval %.2f (per stage %.3f)  imaginary interval: |R| <= 1+1e-9: %.2f, |R| <= 1+1e-4: %.2f  max_i sum_j |a_ij| %.3g' % (f.split('/')[-1], s, reach(mpf(-1), mpf(10)**-9), reach(mpf(-1), mpf(10)**-9)/s, reach(mpc(0, 1), mpf(10)**-9), reach(mpc(0, 1), mpf(10)**-4), max(sum(abs(x) for x in r) for r in A)))
