"""Symbolic check [X] of the scaled-coordinate formulas of the round-7 README (sections 'The scale-zero divisor' and
'Computing the order in scaled coordinates'), from the definitions B(p,q) = int_0^1 p(t) q(1-t) dt (= paired.pair),
J = integration from 0, K' with K = [0,1,-27,225,-825,1485,-1287,429], D_z f = (t-z) f' + z f'(0) K'."""
import sympy as sp
t, c, T, D, s, beta = sp.symbols('t c T D s beta')
fc = sp.symbols('f1:7')
Kp = sp.diff(sum(co * t**i for i, co in enumerate([0, 1, -27, 225, -825, 1485, -1287, 429])), t)
B = lambda p, q: sp.integrate(sp.expand(p * q.subs(t, 1 - t)), (t, 0, 1))
Jop = lambda p: sp.integrate(p, (t, 0, t))
Dz = lambda f, z: sp.expand((t - z) * sp.diff(f, t) + z * sp.diff(f, t).subs(t, 0) * Kp)
f = sum(fc[i] * t**(i + 1) for i in range(6))
# check B agrees with the paired.pair formula on monomials
from math import factorial
assert all(B(t**i, t**j) == sp.Rational(factorial(i) * factorial(j), factorial(i + j + 1)) for i in range(8) for j in range(8))
z = 1 - c * T; y = 1 - c * D
u = sp.expand(Dz(f, z) + s * f)
m = lambda a, j: sp.expand(B(Jop(a), t**j))
nf = [sp.expand(m(f, j) / c**j) for j in range(7)]       # n_j (n_0 = theta)
ru = [sp.expand(m(u, j) / c**j) for j in range(7)]
f1 = fc[0]; Jf1 = Jop(f).subs(t, 1)
ok = sp.simplify(ru[0] - (c * T * Jf1 + (s - 2) * nf[0] + (1 - c * T) * f1 / 56)) == 0
print('r_0 formula', ok)
for j in range(1, 7):
    assert sp.simplify(ru[j] - (j * T * nf[j - 1] + (s - 2 - j) * nf[j])) == 0
print('r_j = j T n_{j-1} + (s-2-j) n_j for j = 1..6: True')
# the scalar identity D_y u + u - beta f = 0, in moments
res = sp.expand(Dz(u, y) + u - beta * f)
for j in range(1, 7):
    lhs = sp.expand(m(res, j) / c**j)
    rhs = j * D * ru[j - 1] - (j + 1) * ru[j] - beta * nf[j]
    q = sp.simplify(lhs / rhs) if rhs != 0 else None
    print('row', j, 'moment of scalar identity / README row =', q)
# four row formulas for g = (t/c)^j against a = f, u with v = n, r
for a, v in ((f, nf), (u, ru)):
    a1 = sp.diff(a, t).subs(t, 0)
    for j in range(1, 7):
        g = (t / c)**j
        assert sp.simplify(B(g, Jop(a)) - v[j]) == 0
        assert sp.simplify(c * B(g, a) - j * v[j - 1]) == 0
        Hga = B(sp.diff(g, t), a) - sp.diff(g, t).subs(t, 0) * a1 / 56
        want = c * (Jop(a).subs(t, 1) - a1 / 56) if j == 1 else j * (j - 1) * v[j - 2]
        assert sp.simplify(c**2 * Hga - want) == 0
        assert sp.simplify(c * B(t * sp.diff(g, t), a) - j**2 * v[j - 1]) == 0
print('four row formulas (B(g,Ja), cB(g,a), c^2 H, c T) hold for a = f, u: True')
# theta weights: theta = sum f_i/((i+1)(i+2)); in moments n_1..n_6: (54,-675,3300,-7425,7722,-3003)
Mm = sp.Matrix([[sp.Rational(factorial(i) * factorial(j), factorial(i + j + 2)) for i in range(1, 7)] for j in range(1, 7)])
w = sp.Matrix([[sp.Rational(1, (i + 1) * (i + 2)) for i in range(1, 7)]]) * Mm.inv()
print('theta weights in n_1..n_6:', list(w))
