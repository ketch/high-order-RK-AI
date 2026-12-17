"""Generic branch (v9 from E1): refine the real middle solutions listed in ../order12_opt/middle_solutions.txt (and
the two stored methods) to D digits and test with LLL whether v6 (= c6/c4) satisfies an integer polynomial of degree
<= NMAX with small coefficients (minpoly_test.py logic).  python3 generic_lll.py MIDFILE D NMAX"""
import sys, itertools
import mpmath as mp
from fractions import Fraction as Fr
import exact_halves as H
from point1 import middle_residuals
import flint
MID, D, NMAX = sys.argv[1], int(sys.argv[2]), int(sys.argv[3])
mp.mp.dps = D+40
H.set_field(lambda x: mp.mpf(x.numerator)/x.denominator if isinstance(x, Fr) else mp.mpf(x))
E1 = lambda v6, v8, v9: 6*v6**3*v8*v9 - 6*v6**3*v8 - 6*v6**3*v9 + 6*v6**3 - 15*v6**2*v8*v9 + 15*v6**2*v8 + 15*v6**2*v9 - 14*v6**2 + 10*v6*v8*v9 - 11*v6*v8 - 11*v6*v9 + 10*v6 + v8*v9
def dd(x, y): return mp.mpf(x)+mp.mpf(y)
pts = []
for line in open(MID):
    w = line.split()
    if len(w) < 10: continue
    vals = [dd(w[2*i], w[2*i+1]) for i in range(5)]
    a, x6 = vals[0], vals[1]
    best = None
    for x8, x9, x10 in itertools.permutations(vals[2:]):
        e = abs(E1(x6/a, x8/a, x9/a))
        if best is None or e < best[0]: best = (e, x8, x9, x10)
    pts.append((a, x6, best[1], best[2], best[3], best[0]))
def Fm(x): r = middle_residuals(*x); return [r[1], r[2], r[3], r[4], r[5]]
seen = []
for a, x6, x8, x9, x10, e1 in pts:
    v6, v8, v10 = x6/a, x8/a, x10/a
    if abs(v8-mp.mpf(1)/2) < 1e-10: print('a = %s: branch v8 = 1/2, skipped' % mp.nstr(a, 8)); continue
    if any(abs(a-s) < 1e-8 for s in seen): continue
    seen.append(a)
    # d from lam2, lam3
    A_, X6, X8, X9, X10 = a, x6, x8, x9, x10
    try:
        F = H.left_functionals(A_, X6, X8, X9, X10, mp.mpf(0)); JF = H.J(F['f5'])
        lam = [H.pair([0]*k+[1], JF) for k in range(6)]; d = 2*lam[3]/(3*lam[2])
        P = [v6, v8, a, v10, d]
        for it in range(60):
            f0 = Fm(P); Jm = mp.matrix(5, 5); h = mp.mpf(10)**(-mp.mp.dps//2)
            for j in range(5):
                Y = list(P); Y[j] += h; fj = Fm(Y)
                for i in range(5): Jm[i, j] = (fj[i]-f0[i])/h
            dx = mp.lu_solve(Jm, mp.matrix(f0)); P = [P[i]-dx[i] for i in range(5)]
            if max(abs(v) for v in dx) < mp.mpf(10)**(-D-5): break
        res = max(abs(v) for v in middle_residuals(*P))
    except (ZeroDivisionError, AssertionError) as ex:
        print('a = %s: failed (%s)' % (mp.nstr(a, 8), ex)); continue
    x = P[0]; found = None
    for n in range(1, NMAX+1):
        use = D-30; C = mp.mpf(10)**use
        rows = []
        for i in range(n+1):
            r = [0]*(n+2); r[i] = 1; r[n+1] = int(mp.nint(C*x**i)); rows.append(r)
        Mx = flint.fmpz_mat(rows).lll(); v = [int(Mx[0, j]) for j in range(n+2)]; co = v[:n+1]
        if max(abs(c) for c in co) < mp.mpf(10)**(use/(n+1)-20) and any(co):
            found = (n, co); break
    print('a = %s, v6 = %s, d = %s, residual %s: v6 relation of degree <= %d: %s' % (mp.nstr(P[2], 10), mp.nstr(P[0], 10), mp.nstr(P[4], 8), mp.nstr(res, 3), NMAX, found if found else 'none'), flush=True)
