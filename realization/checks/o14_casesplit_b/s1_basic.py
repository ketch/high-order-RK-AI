"""Exact checks of the elementary facts used in README Sections 1-3 and 9 (own code, sympy over Q).

Run: python3 s1_basic.py   (about 10 s)
"""
import sympy as sp
from math import factorial
from lib import t, B, J, Bmono, kernel_K, K_README, coeffs

ok = True
def check(name, cond):
    global ok
    print(('PASS ' if cond else 'FAIL ') + name)
    ok = ok and bool(cond)

# 1. pairing formula from the integral definition
check('B(t^i,t^j) = int_0^1 t^i (1-t)^j dt = i!j!/(i+j+1)!, 0<=i,j<=8',
      all(sp.integrate(t**i * (1 - t)**j, (t, 0, 1)) == Bmono(i, j) for i in range(9) for j in range(9)))

# 2. K
K, rk = kernel_K()
check('six pairing constraints on V_7 have rank 6', rk == 6)
check('kernel element normalized K\'(0)=1 equals README K', sp.expand(K - K_README) == 0)
check('K(1) = 1', K.subs(t, 1) == 1)
check('B(K,t^j) = 0 for j = 1..6 (K kills V_6)',
      all(B(K, t**j) == 0 for j in range(1, 7)))
check('B(K,t^0) = kappa = 1/56', B(K, 1) == sp.Rational(1, 56))
check('B(K,t^7) != 0 (K not orthogonal to V_7)', B(K, t**7) != 0)

# 3. shifted Legendre P_7: polynomials of degree <= 7 orthogonal (plain weight) to P_6 form a line, nonzero at 1 and 0
w = sp.symbols('w0:8')
om = sum(w[i] * t**i for i in range(8))
M = sp.Matrix([[sp.diff(sp.integrate(om * t**j, (t, 0, 1)), wi) for wi in w] for j in range(7)])
ns = M.nullspace()
check('Ann(P_6) in P_7 is a line', len(ns) == 1)
P7 = sum(ns[0][i] * t**i for i in range(8))
check('that line is the shifted Legendre P_7 (prop. to legendre(7,2t-1))', sp.simplify(P7 / sp.expand(sp.legendre(7, 2*t - 1))).is_number)
check('P_7(1) != 0 and P_7(0) != 0', P7.subs(t, 1) != 0 and P7.subs(t, 0) != 0)

# 4. J^2 = tJ - Jt on monomials
check('J^2 f = t Jf - J(t f) for f = t^i, i<=8', all(sp.expand(J(J(t**i)) - (t * J(t**i) - J(t * t**i))) == 0 for i in range(9)))

# 5. formula (1): B(J^2 t^i, t^j) = i! j!/(i+j+3)!
check('B(J^2 t^i, t^j) = i!j!/(i+j+3)!, 1<=i<=5, 0<=j<=7',
      all(B(J(J(t**i)), t**j) == sp.Rational(factorial(i) * factorial(j), factorial(i + j + 3)) for i in range(1, 6) for j in range(8)))
check('J^2 f, f in V_5\\0, never proportional to K (zero t-coefficient)', coeffs(K)[1] != 0)

# 6. invertibility facts used in Sections 6, 9, bb
M6 = sp.Matrix(6, 6, lambda i, j: sp.Rational(factorial(i + 1) * factorial(j + 1), factorial(i + j + 4)))  # B(J t^(i+1), t^(j+1))
check('six-moment matrix i!j!/(i+j+2)! (1<=i,j<=6) invertible', M6.det() != 0)
check('it equals B(J t^i, t^j)', all(B(J(t**(i + 1)), t**(j + 1)) == M6[i, j] for i in range(6) for j in range(6)))
P6 = sp.Matrix(6, 6, lambda i, j: Bmono(i + 1, j + 1))
check('pairing V_6 x V_6 invertible', P6.det() != 0)
row = list(P6.inv()[0, :])
Kc = coeffs(K)
check('first row of inverse 6x6 pairing = (-336,7560,-50400,138600,-166320,72072) = -56(7-j)K_j',
      row == [-336, 7560, -50400, 138600, -166320, 72072] and all(row[j - 1] == -56 * (7 - j) * Kc[j] for j in range(1, 7)))
G3 = sp.Matrix(6, 6, lambda i, j: sp.Rational(1, i + j + 4))  # int t^3 t^i t^j, 0<=i,j<=5
check('Gram matrix of P_5 for weight t^3 nonsingular', G3.det() != 0)
Gw = sp.Matrix(6, 6, lambda i, j: sp.integrate(t * (1 - t) * t**i * t**j, (t, 0, 1)))
check('Gram matrix of P_5 for weight t(1-t) nonsingular', Gw.det() != 0)

# 7. Section 9 integration-by-parts identities for g in V_6 (symbolic coefficients)
gs = sp.symbols('g1:7')
g = sum(gs[i] * t**(i + 1) for i in range(6))
dK = sp.diff(K, t)
check("B(K',g) = kappa g'(0) for g in V_6", sp.expand(B(dK, g) - sp.Rational(1, 56) * gs[0]) == 0)
check("B(t K',g) = kappa g'(0) for g in V_6", sp.expand(B(t * dK, g) - sp.Rational(1, 56) * gs[0]) == 0)
fs = sp.symbols('f1:7')
f = sum(fs[i] * t**(i + 1) for i in range(6))
check("B(f',g) = B(f,g') for f,g in V_6", sp.expand(B(sp.diff(f, t), g) - B(f, sp.diff(g, t))) == 0)
z = sp.symbols('z')
Dz = (t - z) * sp.diff(f, t) + z * fs[0] * dK
check('J D_z f = (t-z) f - J f + z f\'(0) K', sp.expand(J(Dz) - ((t - z) * f - J(f) + z * fs[0] * K)) == 0)
# Cauchy determinant for H in node bases
l1, l2, m1, m2 = sp.symbols('l1 l2 m1 m2')
H = sp.Matrix([[1 / (1 - l1 - m1), 1 / (1 - l1 - m2)], [1 / (1 - l2 - m1), 1 / (1 - l2 - m2)]])
num = sp.factor(sp.together(H.det()))
check('det[1/(1-lam_i-mu_j)] has numerator +-(l1-l2)(m1-m2): ' + str(num),
      sp.simplify(sp.numer(sp.together(H.det())) ** 2 - ((l1 - l2) * (m1 - m2)) ** 2) == 0)

# 8. Section 3 opening functionals and state identities
k = sp.symbols('k')
q2 = t * (t - 1) * (t - sp.Rational(1, 2)) * (t - k)
a2 = k**3 * (6 * k**2 - 15 * k + 10)
check('II: a = k^3(6k^2-15k+10) equals Jq(k)/Jq(1) for q = t(t-1)(t-1/2)(t-k), i.e. F kills Jq',
      sp.simplify(J(q2).subs(t, k) - a2 * J(q2).subs(t, 1)) == 0)
q1 = t**2 * (t - 1)**2
J2q = sp.expand(J(J(q1)))
check('I-beta: 60 J^2 q = 2t^6 - 6t^5 + 5t^4', sp.expand(60 * J2q - (2 * t**6 - 6 * t**5 + 5 * t**4)) == 0)
# I-beta: v_{j+1} = x v_j + j H (j=2..5), L: 2v6-6v5+5v4 = 0
x, Hs, v2 = sp.symbols('x H v2')
v = {2: v2}
for j in range(2, 6):
    v[j + 1] = sp.expand(x * v[j] + j * Hs)
L = sp.expand(2 * v[6] - 6 * v[5] + 5 * v[4])
LP, LD = sp.Poly(L, v2, Hs).coeff_monomial(v2), sp.Poly(L, v2, Hs).coeff_monomial(Hs)
check('I-beta: gcd(L(P),L(D)) = 1 over Q', sp.gcd(LP, LD) == 1)
vv = [sp.expand(sp.diff(v[j], v2) * LD - sp.diff(v[j], Hs) * LP) for j in range(2, 7)]
# II-alpha
vII = [j * (k**(j - 1) - a2) for j in range(2, 7)]
a_, b_, c_, d_, e_ = sp.symbols('a b c d e')
cub = [a_*0 + c_**3, b_*c_*d_, b_**2*e_, a_*d_**2, a_*c_*e_]
qua = [c_**2*d_**2, c_**3*e_, b_*d_**3, b_*c_*d_*e_, b_**2*e_**2, a_*d_**2*e_]
tab = {'Ib': ([-20, 44, -26, -27, 29], [-87, 125, 116, -188, 32, 2]),
       'IIa': ([-675, 1440, -800, -864, 900], [-4725, 7200, 6480, -11160, 2000, 216])}
lam, cc = sp.symbols('lam cc')
for name, vals in (('Ib', vv), ('IIa', vII)):
    sub = {s: lam * cc**(i + 2) * vals[i] for i, s in enumerate((a_, b_, c_, d_, e_))}
    for which, mons in ((0, cub), (1, qua)):
        rel = sum(cf * m for cf, m in zip(tab[name][which], mons))
        check(f'{name}: table identity of degree {3 + which} vanishes at physical scale (lam c^j v_j)',
              sp.expand(rel.subs(sub)) == 0)
    # negative control: perturb v_6
    sub2 = dict(sub); sub2[e_] = sub[e_] + 1
    check(f'{name}: negative control (v_6+1) breaks the cubic', sp.expand(sum(cf * m for cf, m in zip(tab[name][0], cub)).subs(sub2)) != 0)

print('ALL PASS' if ok else 'SOME FAILED')
