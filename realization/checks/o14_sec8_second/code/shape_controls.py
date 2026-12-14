"""Positive controls for shapes_m1_f2.py [N]: at a root beta of each new factor of the four m = 1 F2
rows, a configuration satisfying the equations BEFORE elimination exists (60-digit numerics), so the
eliminations keep the factors they should keep, and the equations are wired as intended.

  I-alpha (cubic): two roots t1, t2 of C = (t fbar - 2 J fbar)/t^3 with 4(t1+t2)^2 = 15 t1 t2.
  I-beta (deg 15): xi with M'(xi) = 0, X a root of Q, and Y(X, xi) = 0.
  II-alpha (deg 12): (xi, zeta) with E = theta = minor2345 = minor2346 = 0.
  II-beta, fbar(xi) = 0 (deg 42): distinct roots xi, zeta, X of fbar/t with Y = 0.
"""
import json, itertools
import sympy as sp, mpmath as mp
import shapes_m1_f2 as S
from flintutil import b, x, z, X

mp.mp.dps = 60
fac = json.load(open('../logs/factors_m1_f2_all.json'))
def factor_of(label, deg):
    for s, e in fac[label]:
        P = sp.Poly(sp.sympify(s.replace('^', '**')), b)
        if P.degree() == deg:
            return P
    raise KeyError
def roots(P):
    cs = [mp.mpf(int(c)) for c in sp.Poly(P).all_coeffs()]
    return list(mp.polyroots(cs, maxsteps=2000, extraprec=600))
t = S.t

_lam = {}
def num(e, sub):
    keys = tuple(sorted(sub.keys(), key=str))
    k = (e, keys)
    if k not in _lam:
        _lam[k] = sp.lambdify(keys, e, 'mpmath')
    return _lam[k](*[sub[kk] for kk in keys])

def poly_roots(expr, var, sub):
    P = sp.Poly(sp.expand(expr), var)
    cs = [num(c, sub) if c.free_symbols else mp.mpf(sp.Rational(c).p) / sp.Rational(c).q for c in P.all_coeffs()]
    return list(mp.polyroots(cs, maxsteps=2000, extraprec=600))

# I-alpha
C = sp.expand(sp.cancel((t * S.FB - 2 * S.JFB) / t ** 3))
for bv in roots(factor_of('F2 I-alpha', 3)):
    ts = poly_roots(C, t, {b: bv})
    best = min(abs(4 * (u + v) ** 2 - 15 * u * v) / max(1, abs(u * v)) for u, v in itertools.permutations(ts, 2))
    print('I-alpha  beta=%s  min |4(t1+t2)^2-15 t1 t2| = %s' % (mp.nstr(bv, 8), mp.nstr(best, 3)))

# II-beta, fbar(xi) = 0
U, V, W = x, z, X
rr = sp.expand(sp.cancel(S.FB / t))
q = t * (t - U) * (t - U / 2) * (t - V)
J2q = S.J(S.J(q))
phi1 = lambda p: S.ev(p, W)
phi2 = lambda p: sp.expand((U - W) * U ** 5 * S.ev(p, V) - V ** 3 * (6 * V ** 2 - 15 * V * U + 10 * U ** 2) * (V - W) * S.ev(p, U))
Y = sp.expand(phi1(S.JFB) * phi2(J2q) - phi1(J2q) * phi2(S.JFB))
P42 = factor_of('F2 II-beta, fbar(xi) = 0', 42)
for bv in roots(P42)[:3]:
    rs = poly_roots(rr, t, {b: bv})
    best = min(abs(num(Y, {b: bv, U: a1, V: a2, W: a3})) / max(1, abs(a1), abs(a2), abs(a3)) ** 12
               for a1, a2, a3 in itertools.permutations(rs, 3))
    print('II-beta0 beta=%s  min |Y| over ordered roots = %s' % (mp.nstr(bv, 8), mp.nstr(best, 3)))
print('(compare: at beta = 3, not a root, min |Y| = %s)' % mp.nstr(min(
    abs(num(Y, {b: mp.mpf(3), U: a1, V: a2, W: a3})) / max(1, abs(a1), abs(a2), abs(a3)) ** 12 for a1, a2, a3 in itertools.permutations(poly_roots(rr, t, {b: mp.mpf(3)}), 3)), 3))

# I-beta: xi with M'(xi) = 0, X a root of Q(X), Y = 0
L_ = sp.expand(S.ev(S.JFB, x) * t * S.FB - x * S.ev(S.FB, x) * S.JFB)
M_ = sp.expand(sp.cancel(L_ / t ** 2))
dM = sp.expand(sp.diff(M_, t).subs(t, x))
Qp, _ = sp.div(sp.Poly(M_, t), sp.Poly((t - x) ** 2, t))
Qx = sp.expand(Qp.as_expr().subs(t, X))
dfx = sp.expand(sp.diff(S.FB, t).subs(t, x))
N7 = {i: i * x ** (i - 1) - (dfx if i == 1 else 0) for i in range(1, 6)}
s1 = {i: X ** (i - 1) for i in range(1, 7)}
s2 = {1: sp.Integer(0)}
for i in range(1, 6):
    s2[i + 1] = sp.expand(X * s2[i] + N7[i])
def apply(sq, p):
    P = sp.Poly(sp.expand(p), t)
    return sp.expand(sum(c * sq[mono[0]] for mono, c in P.terms()))
J2qI = S.J(S.J(t ** 2 * (t - x) ** 2))
YI = sp.expand(apply(s1, S.FB) * apply(s2, J2qI) - apply(s1, J2qI) * apply(s2, S.FB))
for bv in roots(factor_of('F2 I-beta', 15))[:3]:
    best = None
    for xv in poly_roots(dM, x, {b: bv}):
        if abs(xv) < 1e-30:
            continue
        for Xv in poly_roots(Qx, X, {b: bv, x: xv}):
            val = abs(num(YI, {b: bv, x: xv, X: Xv})) / max(1, abs(xv), abs(Xv)) ** 12
            best = val if best is None else min(best, val)
    print('I-beta   beta=%s  min |Y| over (xi, X) = %s' % (mp.nstr(bv, 8), mp.nstr(best, 3)))

# II-alpha: (xi, zeta) with E = theta = 0 and both minors zero
from flintutil import to_fl, fl_to_sp
E = S.E_poly(S.FB)
dF = sp.diff(S.FB, t)
th = sp.expand(z * S.ev(dF, z) * x ** 4 - z ** 3 * (6 * z ** 2 - 15 * z * x + 10 * x ** 2) * S.ev(dF, x))
h = S.J(t * (t - x) * (t - x / 2) * (t - z))
cols = [h, sp.expand(t * h), sp.expand(t * S.FB), S.JFB]
Mat = sp.Matrix([[sp.Poly(c, t).coeff_monomial(t ** d) for c in cols] for d in range(1, 7)])
m1 = sp.expand(Mat.extract([1, 2, 3, 4], [0, 1, 2, 3]).det())
m2 = sp.expand(Mat.extract([1, 2, 3, 5], [0, 1, 2, 3]).det())
Ares = fl_to_sp(to_fl(E).resultant(to_fl(th), 'z'))
for bv in roots(factor_of('F2 II-alpha gcd', 12))[:3]:
    best = None
    for xv in poly_roots(Ares, x, {b: bv}):
        if abs(xv) < 1e-20:
            continue
        for zv in poly_roots(E, z, {b: bv, x: xv}):
            if abs(zv) < 1e-20 or abs(zv - xv) < 1e-20:
                continue
            sc = max(1, abs(xv), abs(zv))
            val = max(abs(num(th, {b: bv, x: xv, z: zv})) / sc ** 9, abs(num(m1, {b: bv, x: xv, z: zv})) / sc ** 12,
                      abs(num(m2, {b: bv, x: xv, z: zv})) / sc ** 12)
            best = val if best is None else min(best, val)
    print('II-alpha beta=%s  min max(|theta|, |minors|) over (xi, zeta) with E = 0 = %s' % (mp.nstr(bv, 8), mp.nstr(best, 3)))
