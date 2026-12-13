"""Step 13 (positive control at the cubic, exact): genuine solutions of the complete direct system with b a root
of 17b^3 - 199b^2 + 96b + 3312.

L = Q[b,k] / (cubic(b), P_2(b,k)) is a number field of degree 15 (the cubic is irreducible and Res_b(cubic, P_2)
is irreducible of degree 15, s7_values.log).  In L put
   gamma0 = the common root of r_2(b, .), r_3(b, .) over Q(b) (computed below as a polynomial in b),
   c = gamma0 k,  u = u_R(b,k),  g = u/u_1,  X = A/D,  Y = Bp/D,  lam = (n_2 - X n_1)/(u_1 N7(1)).
The script checks in L (exact reduction modulo P_2 in k, leading coefficient 240240, then modulo the cubic):
the denominators u_1, D, N7(1) and k, c, Y, Y - c are nonzero, and the numerators of the five stage-nine
equations, of E12 and of E13 are zero.  The six middle rows hold for g = u/u_1 on P_2 = 0 (CHECK.md Sec. 4).
So every one of the 15 embeddings of L gives a solution over C.  Usage: python3 s13_cubic_genuine.py"""
import pickle
import sympy as S
from v2lib import Nmat, N7, E13, b, k, c, Y

d = pickle.load(open('rho.pkl', 'rb'))
h = pickle.load(open('homog_1345.pkl', 'rb'))
gm = S.Symbol('gamma')
cub = S.Poly(17 * b**3 - 199 * b**2 + 96 * b + 3312, b)
P2 = S.Poly(S.sympify(d['P2']), k, b)
assert P2.degree(k) == 5 and P2.coeff_monomial(k**5) == 240240


def red(e):
    """reduce a polynomial in (b, k) modulo P_2 (in k) and then modulo the cubic (in b); returns sympy expr"""
    p = S.Poly(S.expand(e), k, b, domain=S.QQ)
    _, r = S.div(p, P2)                 # P_2 has constant leading coefficient in k: plain division over Q
    out = 0
    for (ek, eb), cf in r.terms():
        out += cf * k**ek * S.Poly(b**eb, b).rem(cub).as_expr()
    return S.expand(out)


ch = d['charts'][(1, 3, 4, 5)]
u = [S.sympify(x) for x in ch['u']]
r2 = S.Poly(S.sympify(h['r2'], locals={'gamma': gm}), gm)
r3 = S.Poly(S.sympify(h['r3'], locals={'gamma': gm}), gm)
# gcd over Q(b)/(cubic) by the Euclidean algorithm with coefficients reduced modulo the cubic


def modc(e):
    num, den = S.fraction(S.together(e))
    num = S.Poly(num, b).rem(cub)
    den = S.Poly(den, b).rem(cub)
    inv = S.invert(den.as_expr(), cub.as_expr(), b)           # den is invertible modulo the irreducible cubic
    return S.Poly(S.expand(num.as_expr() * inv), b).rem(cub).as_expr()


def polymod(P):
    return S.Poly([modc(x) for x in P.all_coeffs()], gm)


A_, B_ = polymod(r2), polymod(r3)
while B_.degree() > 0 or (B_.degree() == 0 and B_.as_expr() != 0):
    if B_.is_zero:
        break
    lcB = B_.LC()
    q_r = A_
    while not q_r.is_zero and q_r.degree() >= B_.degree():
        fac = modc(q_r.LC() / lcB)
        q_r = polymod(q_r - S.Poly(fac * gm**(q_r.degree() - B_.degree()), gm) * B_)
    A_, B_ = B_, q_r
    if B_.is_zero or B_.degree() < 0:
        break
gcdg = A_
print('degree of gcd_gamma(r_2, r_3) over Q(beta):', gcdg.degree())
assert gcdg.degree() == 1
c1, c0 = gcdg.all_coeffs()
gam0 = modc(-c0 / c1)
print('gamma0 =', gam0)
assert modc(r2.as_expr().subs(gm, gam0)) == 0 and modc(r3.as_expr().subs(gm, gam0)) == 0

Nm = Nmat()
n = [S.expand(sum(Nm[j, i] * u[i] for i in range(5))) for j in range(6)]
cc = S.expand(gam0 * k)
D = S.expand(6 * n[4] - 15 * cc * n[3] + 10 * cc**2 * n[2])
A = S.expand(6 * n[5] - 15 * cc * n[4] + 10 * cc**2 * n[3])
Bp = S.expand(4 * n[5] - 9 * cc * n[4] + 5 * cc**2 * n[3])
for name, e in (('k', k), ('u_1', u[0]), ('D', D), ('c', cc), ('Y numerator Bp', Bp), ('(Y - c) numerator Bp - c D', Bp - cc * D)):
    print('   %s nonzero in L: %s' % (name, red(e) != 0))
    assert red(e) != 0
Yv = Bp / D
Xv = A / D
N71 = S.together(N7(1, cc, Yv))
print('   N7(1) numerator nonzero in L:', red(S.fraction(N71)[0]) != 0)
assert red(S.fraction(N71)[0]) != 0
lamv = (n[1] - Xv * n[0]) / (u[0] * N71)
allok = True
for j in range(1, 6):
    num, den = S.fraction(S.together(n[j] - Xv * n[j - 1] - lamv * u[0] * N7(j, cc, Yv)))
    z = red(num) == 0
    allok &= z
    print('   eq_%d numerator zero in L: %s' % (j, z))
num, den = S.fraction(S.together(4 * n[5] - (9 * cc + 6 * Yv) * n[4] + (5 * cc**2 + 15 * cc * Yv) * n[3]
                                  - 10 * cc**2 * Yv * n[2]))
z = red(num) == 0; allok &= z
print('   E12 numerator zero in L:', z)
num, den = S.fraction(S.together(E13().subs({c: cc, Y: Yv})))
z = red(num) == 0; allok &= z
print('   E13 numerator zero in L:', z, '; its denominator nonzero:', red(den) != 0)
print('[X] genuine solutions of the complete system at the cubic (15 conjugate points):', allok)
