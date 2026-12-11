"""Validate the tree conditions of rknb.py against the series (Taylor) computation, which uses no trees.

For a fixed test problem the coefficient of h^q of y1' - y'(h) is, by the B-series argument, a LINEAR function
(no constant term) of the residuals r_u = d.Phi(u) - gamma_d(u), rho(u) = q; that of y1 - y(h) is linear in
the b-residuals with rho(u) = q-1.  We fit this linear map by least squares on many random methods.  An exact fit
(relative residual at working precision) confirms that the tree list at that order is complete AND that the
gammas are right (a wrong gamma would show up as a constant term, a missing tree as an unexplained regressor).
"""
import sys, random
import mpmath as mp
from fractions import Fraction as Fr
import rknb

mp.mp.dps = 60
counts = [len(rknb.trees_of_order(n)) for n in range(1, 13)]
print("number of trees of order 1..12:", counts)
print("caterpillars of order 1..12:   ", [sum(rknb.is_caterpillar(u) for u in rknb.trees_of_order(n))
                                          for n in range(1, 13)])

qmax = int(sys.argv[1]) if len(sys.argv) > 1 else 7
s = 8
rnd = random.Random(1)
def rmethod():
    R = lambda: Fr(rnd.randint(-30, 30), 20)
    A = [[R() if j < i else Fr(0) for j in range(s)] for i in range(s)]
    return A, [R() for _ in range(s)], [R() for _ in range(s)], [R() for _ in range(s)]

for pseed in (11, 12):
    prob = rknb.Problem(3, 5, pseed)
    for q in range(1, qmax + 1):
        trees_d = rknb.trees_of_order(q)
        trees_b = rknb.trees_of_order(q - 1) if q >= 2 else []
        M = max(len(trees_d), len(trees_b)) + 15
        Xd, Xb, Ed, Eb = [], [], [], []
        for it in range(M):
            A, c, d, b = rmethod()
            memo = {}
            Xd.append([sum(di * pi for di, pi in zip(d, rknb.Phi(u, A, c, memo))) - rknb.gam_d(u) for u in trees_d])
            Xb.append([sum(bi * pi for bi, pi in zip(b, rknb.Phi(u, A, c, memo))) - rknb.gam_b(u) for u in trees_b])
            Am = [[mp.mpf(x.numerator) / x.denominator for x in row] for row in A]
            cv = lambda v: [mp.mpf(x.numerator) / x.denominator for x in v]
            ey, ev = rknb.taylor_errors(prob, Am, cv(c), cv(d), cv(b), q + 1, vec=True)
            Ed.append(ev[q]); Eb.append(ey[q])
        worst = mp.mpf(0)
        for X, E, nm in ((Xd, Ed, 'd'), (Xb, Eb, 'b')):
            if not X or not X[0]:
                continue
            Xm = mp.matrix([[mp.mpf(x.numerator) / x.denominator for x in row] for row in X])
            for r in range(prob.m):
                e = mp.matrix([E[i][r] for i in range(len(E))])
                sol, res = mp.qr_solve(Xm, e)
                rel = res / mp.norm(e)
                worst = max(worst, rel)
        print(f"problem {pseed} order q={q}: #trees d {len(trees_d)}, b {len(trees_b)}; "
              f"worst relative fit residual {mp.nstr(worst, 3)}", flush=True)
