"""Evaluate the polynomial I at a point S modulo p even where Res(D,E) J4 vanishes, by deformation along a line
S + lam*d: interpolate Res(F,B)(lam), Res(D,E)(lam), J4(lam) modulo p (degree bounds 201, 24, 4), divide
exactly, and evaluate the quotient at lam = 0.  Used on the common-quartic one-end points of i_controls.py
(where Res(D,E) = 0 mod p), where Q is the cut applied but I must vanish as well by necessity.
usage: python3 i_eval_mod.py P K X Z   (point found by `i_controls.py quartic P K`)
"""
import sys
from fractions import Fraction
import sympy as sp
from sympy.polys.matrices import DomainMatrix
from lib import resultants_at

p, k0, x0, z0 = map(int, sys.argv[1:5])
Fm = sp.GF(p)
# rebuild the end: f = (t - z) t (t-1)(t-k)(t-x), S = normal of Q(f) modulo p
t = sp.Symbol('t')
f = sp.Poly(sp.expand((t - z0) * t * (t - 1) * (t - k0) * (t - x0)), t)
fl = [int(f.coeff_monomial(t ** i)) % p for i in range(1, 6)]
J = lambda v: [0] + [v[i] * pow(i + 2, -1, p) % p for i in range(len(v))]
tm = lambda v: [0] + list(v)
padn = lambda v, n: list(v) + [0] * (n - len(v))
Jf = J(fl)
Qf = [fl, tm(fl), tm(tm(fl)), Jf, tm(Jf), J(Jf)]
Mt = sp.Matrix([padn(cl, 7) for cl in Qf])
ns = DomainMatrix.from_list_sympy(6, 7, Mt.tolist()).convert_to(Fm).nullspace().to_Matrix()
assert ns.rows == 1
S = [int(z) % p for z in ns.row(0)]
d = [3, 7, 41, 19, 31, 22, 58]          # any direction; the result is checked against a second one
Fp = lambda v: v.numerator * pow(v.denominator, -1, p) % p


def interp_mod(xs, ys):
    """Lagrange interpolation modulo p; coefficient list (index = power)"""
    n = len(xs)
    res = [0] * n
    for i in range(n):
        num = [1]
        den = 1
        for j in range(n):
            if j != i:
                num = [((num[k - 1] if k > 0 else 0) - xs[j] * (num[k] if k < len(num) else 0)) % p
                       for k in range(len(num) + 1)]
                den = den * (xs[i] - xs[j]) % p
        co = ys[i] * pow(den, -1, p) % p
        for k in range(n):
            res[k] = (res[k] + co * num[k]) % p
    return res


def value_at_zero(dvec):
    xs = list(range(1, 206))
    vals = [resultants_at([Fraction(s + x * dd) for s, dd in zip(S, dvec)]) for x in xs]
    R = sp.Poly(list(reversed(interp_mod(xs[:202], [Fp(v[0]) for v in vals[:202]]))), sp.Symbol('l'), modulus=p)
    Rde = sp.Poly(list(reversed(interp_mod(xs[:25], [Fp(v[1]) for v in vals[:25]]))), sp.Symbol('l'), modulus=p)
    j4 = sp.Poly(list(reversed(interp_mod(xs[:5], [Fp(v[2]) for v in vals[:5]]))), sp.Symbol('l'), modulus=p)
    for x, v in zip(xs[202:], vals[202:]):
        assert R.eval(x) % p == Fp(v[0]) % p
    q, r = R.div(Rde ** 3 * j4 ** 15)
    assert r.is_zero, 'not divisible modulo p'
    return int(q.eval(0)) % p, int(Rde.eval(0)) % p, int(j4.eval(0)) % p, q.degree()


v1 = value_at_zero(d)
v2 = value_at_zero([5, 2, 13, 29, 11, 17, 23])
print('[M] p=%d k=%d x=%d z=%d (common-quartic end): Res(D,E)(S) = %d, J4(S) = %d; I(S) by deformation along two '
      'directions: %d, %d (quotient degrees %d, %d)' % (p, k0, x0, z0, v1[1], v1[2], v1[0], v2[0], v1[3], v2[3]))
Sb = list(S)
Sb[0] = (Sb[0] + 1) % p
S = Sb
v3 = value_at_zero(d)
print('    negative (S_1 + 1): I = %d' % v3[0])
