"""Count the order conditions for scalar y' = m(t) y via elementary differentials.

Autonomous form f(z) = (1, m(z0) zy). F(t)^y is a polynomial in m, m', m'', ... (commuting) times y; the local error
at order q is sum_{|t|=q} alpha(t) gamma(t) (b^T Phi(t) - 1/gamma(t)) F(t), so the number of independent conditions
at order q is the dimension of span{F(t) : |t| = q} as polynomials in the derivatives of m.
Uses the formula (f^(m)(w_1..w_m))^y = m^(m) zy prod w_i^0 + sum_i m^(m-1) w_i^y prod_{l != i} w_l^0.
Run: python3 check_scalar_F.py | tee check_scalar_F.log
"""
import itertools
from functools import lru_cache
import sympy as sp

@lru_cache(None)
def trees(n):
    if n == 1:
        return [()]
    out = set()
    def parts(rem, mx):
        if rem == 0:
            yield (); return
        for k in range(min(rem, mx), 0, -1):
            for rest in parts(rem - k, k):
                yield (k,) + rest
    for part in parts(n - 1, n - 1):
        for combo in itertools.product(*[trees(k) for k in part]):
            out.add(tuple(sorted(combo)))
    return sorted(out)

ms = sp.symbols("m0:12")      # m^(j) at t0, commuting
y = sp.Symbol("y")

@lru_cache(None)
def F(t):
    if t == ():
        return (sp.Integer(1), ms[0] * y)
    w = [F(c) for c in t]
    k = len(w)
    p0 = sp.Mul(*[wi[0] for wi in w])
    val = ms[k] * y * p0
    for i in range(k):
        val += ms[k - 1] * w[i][1] * sp.Mul(*[w[l][0] for l in range(k) if l != i])
    return (sp.Integer(0), sp.expand(val))

tot_c = tot_s = 0
for q in range(1, 11):
    polys = [F(t)[1] for t in trees(q)]
    nonzero = [p for p in polys if p != 0]
    monos = sorted({mono for p in nonzero for mono in sp.Poly(p, *ms, y).monoms()})
    mat = sp.Matrix([[sp.Poly(p, *ms, y).coeff_monomial(mo) for mo in monos] for p in nonzero])
    rk = mat.rank()
    tot_c += len(nonzero); tot_s += rk
    print(f"order {q}: nonzero F(t) {len(nonzero)} (= caterpillars), span dimension {rk}; through order {q}: {tot_c} vs {tot_s}")
