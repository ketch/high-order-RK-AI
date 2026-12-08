"""Rational 7-stage order-5 methods with a_ij > 0 for all i > j (b = 0 at stages 2, 4, 6), from numerical solutions of the reduced
system whose nodes and row 4 are rounded; the rest is completed exactly with order5.complete at inner points.
Run: python3 order5_positive.py [seconds] [seed]"""
import sys, time, order5
from fractions import Fraction as F
import numpy as np
from trees import exact_order
from search_layers import Solver
orig = order5.interval
def interval(x0, v, idx):
    r = orig(x0, v, idx)
    if r is None or r[0] == r[1]: return None
    w = r[1] - r[0]; t = order5.simplest(r[0] + w/4, r[1] - w/4); return (t, t)
order5.interval = interval
def qweights(N):
    b = []
    for k in range(4):
        P = [F(1)]
        for j in range(4):
            if j != k: P = [(a - N[j]*c)/(N[k]-N[j]) for a, c in zip([F(0)] + P, P + [F(0)])]
        b.append(sum(q/(i+1) for i, q in enumerate(P)))
    return b
if __name__ == "__main__":
    sec = float(sys.argv[1]) if len(sys.argv) > 1 else 40; rng = np.random.default_rng(int(sys.argv[2]) if len(sys.argv) > 2 else 1)
    S = Solver(7, 5, (1, 0, 1, 0, 1, 0)); t0 = time.time(); n = num = found = 0; best = None
    while time.time() - t0 < sec:
        r, x = S.run(rng); n += 1
        if r > 1e-11: continue
        A, b = S.R.AB(x); m = min(A[i, j] for i in range(7) for j in range(i))
        if m < 2e-3: continue
        num += 1; c = A.sum(1)
        for D in (20, 30, 50, 100):
            f = lambda v: F(round(float(v)*D), D)
            c2, c3, c4, c5, c6, a42, a43 = map(f, (c[1], c[2], c[3], c[4], c[5], A[3, 1], A[3, 2]))
            den = 15 - 20*(c3+c5) + 30*c3*c5
            if den == 0 or min(c2, c3, c4, c5, c6, a42, a43) <= 0: continue
            c7 = (12 - 15*(c3+c5) + 20*c3*c5)/den
            if c7 <= 0 or len({F(0), c3, c5, c7}) < 4: continue
            w = qweights([F(0), c3, c5, c7])
            if min(w) < 0: continue
            for Aq, bq in order5.complete([w[0], F(0), w[1], F(0), w[2], F(0), w[3]], c2, c3, c4, c5, c6, c7, a42, a43):
                mm = min(Aq[i][j] for i in range(7) for j in range(i))
                if mm <= 0: continue
                found += 1; key = max(len(str(v)) for r in Aq for v in r)
                if best is None or key < best[0]: best = (key, Aq, bq); print(n, num, 'D', D, 'length', key, 'min a', float(mm), [str(sum(r)) for r in Aq], flush=True)
    print('starts', n, 'numerical methods with all a_ij > 0.002:', num, 'exact methods', found)
    k, A, b = best
    for r in A: print([str(v) for v in r])
    print([str(v) for v in b]); o = exact_order(A, b, 6); print(o); assert o[0] == 5 and min(b) >= 0
    order5.write(A, b, "methods/s7_p5_positive_rational.txt", ["7-stage explicit Runge-Kutta method of order 5, b >= 0 and a_ij > 0 for all i > j, rational (order5_positive.py)",
        "all 17 order conditions verified exactly; order 6 fails", "lines: 'a i j value', 'b i value'; entries not listed are zero"])
