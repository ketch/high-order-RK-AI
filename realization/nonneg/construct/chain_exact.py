"""Exact rational chain methods (NOTES, Section 2): every stage of order t is a nonnegative quadrature formula of degree t-1 on
[0, c_i] with earlier stages of order >= t-1. Nodes: increasing rationals, each chosen as large as possible (bisection on a
decimal grid) so that a formula exists; the weights are the vertex found by linear programming, recomputed exactly.
Stages that are not used are removed. Run: python3 chain_exact.py [orders]"""
import numpy as np
from fractions import Fraction as F
from scipy.optimize import linprog
from numpy.polynomial import legendre as Lg
from trees import exact_order
from order5 import write
def vander_solve(t, n):
    """exact weights w with sum w t^k = 1/(k+1), k <= n, for n+1 distinct nodes t"""
    w = []
    for k in range(n + 1):
        P = [F(1)]
        for j in range(n + 1):
            if j != k: P = [(a - t[j]*c)/(t[k] - t[j]) for a, c in zip([F(0)] + P, P + [F(0)])]
        w.append(sum(q/(i+1) for i, q in enumerate(P)))
    return w
def formula(nodes, y, n):
    """exact nonnegative weights for int_0^y, degree n; None if not found"""
    if len(nodes) < n + 1: return None
    t = [x/y for x in nodes]; V = Lg.legvander(2*np.array([float(v) for v in t]) - 1, n).T; e = np.zeros(n + 1); e[0] = 1
    r = linprog(np.arange(len(t))*1e-3, A_eq=V, b_eq=e, method='highs-ds')
    if r.status != 0: return None
    sup = sorted(np.argsort(-r.x)[:n + 1]); w = vander_solve([t[i] for i in sup], n)
    if min(w) < 0: return None
    out = [F(0)]*len(t)
    for i, v in zip(sup, w): out[i] = v*y
    return out
def build(p, dig, shrink):
    x = [F(0), F(1)]; q = [99, 1]; rows = [[], [F(1)]]
    while True:
        best = None
        for t in range(q[-1] + 1, 0, -1):       # raise the order if some next node allows it, else keep it
            idx = [i for i in range(len(x)) if q[i] >= t - 1]
            if t == 1: best = (x[-1]*F(17, 10), [0], None, 1); break
            lo, hi, good = F(1), F(3), None
            # largest ratio y/x_last on a decimal grid for which a formula exists
            for k in range(60, 0, -1):
                y = x[-1]*(1 + F(k, 50)*shrink); y = F(round(float(y)*10**dig), 10**dig)
                if y <= x[-1]: continue
                w = formula([x[i] for i in idx], y, t - 1)
                if w: good = (y, idx, w, t); break
            if good: best = good; break
        y, idx, w, t = best; row = [F(0)]*len(x)
        if t == 1: row[0] = y
        else:
            for i, v in zip(idx, w): row[i] = v
        x.append(y); q.append(t); rows.append(row)
        if t == p: break
        assert len(x) < 200
    s = len(x) - 1; b = [v/y for v in rows[s]]; A = [[v/y for v in r] + [F(0)]*(s - len(r)) for r in rows[:s]]
    while True:       # remove unused stages
        u = [j for j in range(1, len(b)) if b[j] == 0 and all(r[j] == 0 for r in A)]
        if not u: break
        j = u[0]; A = [r[:j] + r[j+1:] for i, r in enumerate(A) if i != j]; b = b[:j] + b[j+1:]; q = q[:j] + q[j+1:]
    return A, b, q[:len(b)]
if __name__ == "__main__":
    import sys
    for p in ([int(v) for v in sys.argv[1:]] or (3, 4, 5, 6)):
        best = None
        for dig in ((1, 2) if p < 7 else (2,)):
            for shrink in (F(1), F(4, 5), F(1, 2)):
                try: A, b, q = build(p, dig, shrink)
                except AssertionError: continue
                if best is None or len(b) < len(best[1]): best = (A, b, q)
        A, b, q = best; s = len(b); o = exact_order(A, b, p + 1); assert o[0] == p and min(min(r) for r in A + [b]) >= 0
        print('p', p, 'stages', s, 'stage orders', q[1:], 'nodes', [round(float(sum(r)), 4) for r in A], 'exact order', o)
        if p >= 5: write(A, b, f"methods/s{s}_p{p}_chain_rational.txt", [f"{s}-stage explicit Runge-Kutta method of order {p}, all coefficients nonnegative, rational",
            "chain construction (chain_exact.py): stage i has order q_i, q = " + ' '.join(map(str, q[1:])) + " for stages 2..s", "all order conditions verified exactly", "lines: 'a i j value', 'b i value'; entries not listed are zero"])
