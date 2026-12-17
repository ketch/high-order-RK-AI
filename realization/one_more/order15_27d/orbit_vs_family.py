"""Does a point of the self-pair orbit (P16, selfpair.py) lie, at some scale s, on the family of unit-scale v0 of the ends
4:2 5:b 5:c 6:c 6:0 7:d (b != 2), interpolated in planecurve.py:  plane v2 = 3v4+8v5, v3 = -3v4-6v5, and the cubic Gamma?
With v_j(actual) = u_j(unit) s^-j:  e1 = 3 v4 s^2 + 8 v5 s^3 - v2,  e2 = 3 v4 s + 6 v5 s^2 + v3,  e3 = Gamma(v1 s, v4 s^4, v5 s^5)/s^?.
Exact over Q: v_i = -n_i(x)/(c_i P'(x)), v4 = x, v5 = 1 on P16(x) = 0.  Res_s(e1, e2) = R(x); gcd(R, P16); Res_x(P16, R)."""
import sympy as sp, msparam
from fractions import Fraction as Fr
vars_, lin, elim, den, nums = msparam.read('tmp/self5_P.out')
x, s = sp.symbols('x s')
P = sp.Poly([int(c) for c in reversed(elim)], x); D = sp.Poly([int(c) for c in reversed(den)], x)
N = [sp.Poly([int(c) for c in reversed(n)], x) for n, c in nums]; C = [int(c) for n, c in nums]
# projective coordinates multiplied by P'(x): V = (-N1/C1, -N2/C2, -N3/C3, x P', P')
V = [-N[i].as_expr() / C[i] for i in range(3)] + [x * D.as_expr(), D.as_expr()]
g = [sp.Rational(1), sp.Rational(35, 36), sp.Rational(59, 192), sp.Rational(1, 32), sp.Rational(11, 36), sp.Rational(5, 24), sp.Rational(1, 32)]
v1, v2, v3, v4, v5 = V
e1 = sp.expand(3 * v4 * s**2 + 8 * v5 * s**3 - v2)
e2 = sp.expand(3 * v4 * s + 6 * v5 * s**2 + v3)
u1, u4, u5 = v1 * s, v4 * s**4, v5 * s**5
Gam = g[0]*u5**3 + g[1]*u4*u5**2 + g[2]*u4**2*u5 + g[3]*u4**3 + g[4]*u1*u5**2 + g[5]*u1*u4*u5 + g[6]*u1*u4**2
e3 = sp.expand(Gam / s**9)             # lowest power of s in Gamma(u) is s^9 (u1 u4^2)
def red(e): return sp.Poly(e, s, x)
R12 = sp.Poly(sp.resultant(e1, e2, s), x).rem(P)
print('Res_s(e1,e2) mod P16: degree', R12.degree(), ' zero:', R12.is_zero)
gg = sp.gcd(sp.Poly(sp.resultant(e1, e2, s), x), P); print('gcd(Res_s(e1,e2), P16) degree:', gg.degree())
R13 = sp.Poly(sp.resultant(e1, e3, s), x)
print('gcd(Res_s(e1,e3), P16) degree:', sp.gcd(R13, P).degree())
r = sp.resultant(P, sp.Poly(sp.resultant(e1, e2, s), x))
print('Res_x(P16, Res_s(e1,e2)) =', sp.factorint(r, limit=10**7) if r != 0 else 0)
# control: the point of the mod-31 tableau (v0 = 2t+18t^2+4t^3+2t^4+t^5) at the scale 26 of [O]
p = 31; vv = [2, 18, 4, 2, 1]; sc = 26
u = [vv[j] * pow(sc, j + 1, p) % p for j in range(5)]          # unit-scale coefficients u_j = v_j s^j
print('control mod 31: plane', (u[1] - 3 * u[3] - 8 * u[4]) % p, (u[2] + 3 * u[3] + 6 * u[4]) % p,
      'cubic', (lambda a, d_, e_: (e_**3 + sp.Rational(35, 36) * d_ * e_**2 + sp.Rational(59, 192) * d_**2 * e_ + sp.Rational(1, 32) * d_**3 + sp.Rational(11, 36) * a * e_**2 + sp.Rational(5, 24) * a * d_ * e_ + sp.Rational(1, 32) * a * d_**2))(u[0], u[3], u[4]))
