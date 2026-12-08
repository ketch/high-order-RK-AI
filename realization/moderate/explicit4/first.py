"""First part with isolated marks: refinement of (x1, x2, s, h1, h2) for K = 7 (seed of order 8) and K = 8 (seed of order 10).
Conditions (../explicit/NOTES.md, Sections 4 and 8), q spans U(K-2) of the seed:
  T = I_x2 - h1 I_x1 - h2 E_x1 vanishes on J^2 q, (t-s)Jq, (t-s)^2 q, (t-s)q, and J^2 (t-s)q vanishes at x1."""
from second import *
QSEED = {7: 8, 8: 10}

def first_res(v, q):
    x1, x2, s, h1, h2 = v; n = len(q) + 4; T = lin((1, I_(x2, n)), (-h1, I_(x1, n)), (-h2, E_(x1, n))); g = tx(q, s)
    return [app(T, J(J(q))), app(T, tx(J(q), s)), app(T, tx(g, s)), app(T, g), app(E_(x1, n), J(J(g)))]

def refine_first(K, x1, x2, s, verbose=True):
    q = seedU(QSEED[K], K - 2); assert len(q) == 1; q = q[0]; x1, x2, s = mpf(x1), mpf(x2), mpf(s); n = len(q) + 4; g = tx(q, s)
    F = [J(J(q)), tx(J(q), s), tx(g, s), g]; I1, E1_, I2 = I_(x1, n), E_(x1, n), I_(x2, n)
    h = lsq([[app(I1, f), app(E1_, f)] for f in F], [app(I2, f) for f in F])
    v = newton(lambda w: first_res(w, q), [x1, x2, s] + h, verbose=verbose)
    return v, q
