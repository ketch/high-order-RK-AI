"""Independent derivation (check B, round 5) of the I-alpha source equations.

Definitions used (README Sections 1, 3, 9; bb/README.md "Moments of the scalar identity"):
  B(f,g) = int_0^1 f(t) g(1-t) dt,  B(t^i,t^j) = i! j!/(i+j+1)!
  K = t - 27t^2 + 225t^3 - 825t^4 + 1485t^5 - 1287t^6 + 429t^7
  D_z v = (t-z) v' + z v'(0) K'
  m_j(f) = B(Jf, t^j), j = 0..6   (J = integral from 0)
  local scalar identity:  E := (D_y + 1)(D_z f + s f) - beta f = 0  in V_6
We check: properties of K, kappa; that m_j(E) for j>=2 equals the stated three-term
recurrence in physical form; we derive our own row j=1 and the m_0 weights.
"""
import sympy as sp

t = sp.symbols('t')
y, z, s, beta, c, D, T = sp.symbols('y z s beta c D T')
K = t - 27*t**2 + 225*t**3 - 825*t**4 + 1485*t**5 - 1287*t**6 + 429*t**7


def B(f, g):
    return sp.integrate(sp.expand(f * g.subs(t, 1 - t)), (t, 0, 1))


def J(f):
    return sp.integrate(f, (t, 0, t))


def Dop(lam, v):
    return sp.expand((t - lam) * sp.diff(v, t) + lam * sp.diff(v, t).subs(t, 0) * sp.diff(K, t))


# properties of K
print('K(1)=', K.subs(t, 1), " K'(0)=", sp.diff(K, t).subs(t, 0))
print('B(K,t^j), j=1..6:', [B(K, t**j) for j in range(1, 7)])
print('kappa=B(K,1)=', B(K, sp.Integer(1)))
print('B(t^i,t^j) formula ok:', all(B(t**i, t**j) == sp.factorial(i) * sp.factorial(j) / sp.factorial(i + j + 1)
                                    for i in range(0, 8) for j in range(0, 8)))

fs = sp.symbols('f1:7')
f = sum(fs[i - 1] * t**i for i in range(1, 7))


def m(j, g):
    return sp.expand(B(J(g), t**j))


u = sp.expand(Dop(z, f) + s * f)
E = sp.expand(Dop(y, u) + u - beta * f)
print('E(0)=', sp.simplify(E.subs(t, 0)), ' deg E =', sp.degree(E, t))
mf = [m(j, f) for j in range(0, 7)]
mE = [m(j, E) for j in range(0, 7)]
# claimed physical recurrence for j >= 2
ok = True
for j in range(2, 7):
    claim = (j * (j - 1) * (1 - y) * (1 - z) * mf[j - 2]
             + j * ((1 - y) * s - (j + 1) * ((1 - y) + (1 - z))) * mf[j - 1]
             + ((j + 1) * (j + 2 - s) - beta) * mf[j])
    d = sp.expand(mE[j] - claim)
    print('row', j, 'recurrence difference:', d)
    ok = ok and d == 0
print('recurrence rows 2..6 hold:', ok)
# moment matrix and m_0 weights
M = sp.Matrix(6, 6, lambda j, i: sp.factorial(i + 1) * sp.factorial(j + 1) / sp.factorial(i + j + 4))
# rows j=1..6, columns f_1..f_6: m_j(t^i) = i! j!/(i+j+2)!
M = sp.Matrix(6, 6, lambda a, b: sp.factorial(b + 1) * sp.factorial(a + 1) / sp.factorial(a + b + 4))
chk = all(sp.expand(mf[a + 1]).coeff(fs[b]) == M[a, b] for a in range(6) for b in range(6))
print('moment matrix entries ok:', chk, ' det =', M.det())
Minv = M.inv()
w0 = sp.Matrix([[sp.expand(mf[0]).coeff(fs[b]) for b in range(6)]]) * Minv
print('m_0 as combination of m_1..m_6:', list(w0))
# row 1 in physical form: express m_1(E) in terms of m_0(f), m_1(f), f_1 and Jf(1)
Jf1 = sum(fs[i - 1] / (i + 1) for i in range(1, 7))
a1, a2, a3, a4 = sp.symbols('a1:5')
expr = sp.expand(mE[1] - (a1 * mf[0] + a2 * mf[1] + a3 * fs[0] + a4 * Jf1))
sol = sp.solve([expr.coeff(fs[b]) for b in range(6)], [a1, a2, a3, a4], dict=True)
print('row 1: m_1(E) = a1 m0 + a2 m1 + a3 f1 + a4 Jf(1) with', sol)
# compare with stated normalized row 1 (times c):
# D[cT Jf(1) + (s-2) theta + (1-cT) kappa f1] - 2 T theta - [2(s-3)+beta] n1 = 0,
# physical: (1-y) = cD, (1-z) = cT, theta = m0, n1 = m1/c
kap = sp.Rational(1, 56)
stated = ((1 - y) * ((1 - z) * Jf1 + (s - 2) * mf[0] + z * kap * fs[0]) - 2 * (1 - z) * mf[0]
          - (2 * (s - 3) + beta) * mf[1])
print('row 1 vs stated (physical, times c):', sp.simplify(sp.expand(mE[1] - stated)))
print('stated row 1 reproduces m_1(E) up to factor?', sp.simplify(sp.expand(mE[1] / stated)) if stated != 0 else None)
