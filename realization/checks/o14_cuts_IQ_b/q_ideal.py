"""Necessity of the common-quartic cut Q = det M (round3.md), by an explicit cofactor identity over Q.

Physical input (common-quartic end, left orientation; interior/end_checks/README.md, last section):
  f = sum_{i=1}^5 f_i t^i, F4(x) = f(t)/t = a0 + ... + a4 x^4 (a_i = f_{i+1}); the extra root G of f is finite and
  q* = f/(t-G) = t Q3(t), Q3(x) = (F4(x) - F4(G))/(x - G), lies in V = U_5(9).  The stage-eleven functional S
  kills U_7(11), which contains J^2 V (so J^2 q* and J^2 f).  With mu(x^i) = m_i = S(J^2 t^(i+1)):
     (N1) F4(G) = 0,   (N2) L(G) := mu(Q3) = S(J^2 q*) = 0,   (N3) mu(F4) = S(J^2 f) = 0.
Claim checked [X]: det M = A L(G) + B F4(G) + C mu(F4) with explicit polynomials A, B, C in Q[a, m, G];
hence Q = 0 at every physical common-quartic end, without any division (no a4 != 0 needed).
Also: L agrees with the formula in end_checks/README.md; m_i = S_{i+3}/((i+2)(i+3)); ChatGPT's identity
Res_{4,3}(F4, L) = a4^5 det M modulo mu(F4) (round3.md) recomputed; positive and negative controls.
"""
import random
import time
import sympy as sp
from lib import t, Ssym, G, Jt, Sfun

a = sp.symbols('a0:5')
m = sp.symbols('m0:5')
x = sp.Symbol('x')
T0 = time.time()

F4 = sum(a[i] * x ** i for i in range(5))
F4G = F4.subs(x, G)
Q3, r = sp.div(sp.expand(F4 - F4G), x - G, x)
assert r == 0


def mu(p):
    P = sp.Poly(sp.expand(p), x)
    return sp.expand(sum(co * m[e[0]] for e, co in zip(P.monoms(), P.coeffs())))


L = mu(Q3)
muF = mu(F4)

# --- consistency with the README formulas and the physical derivation
f = {i: a[i - 1] for i in range(1, 6)}
L_readme = sum(m[j - 1] * sum(f[i] * G ** (i - j - 1) for i in range(j + 1, 6)) for j in range(1, 5))
print('[X] L(G) = mu((F4(x)-F4(G))/(x-G)) equals the README formula:', sp.expand(L - L_readme) == 0)
mS = [Sfun(Jt(Jt(t ** (i + 1))), Ssym) for i in range(5)]
print('[X] m_i = S(J^2 t^(i+1)) = S_{i+3}/((i+2)(i+3)):',
      all(sp.expand(mS[i] - Ssym[i + 2] / ((i + 2) * (i + 3))) == 0 for i in range(5)))
subm = dict(zip(m, mS))
fpoly = sp.expand(t * F4.subs(x, t))
qstar = sp.expand(t * Q3.subs(x, t))
print('[X] f = (t-G) q* + F4(G) t:', sp.expand(fpoly - (t - G) * qstar - F4G * t) == 0)
print('[X] S(J^2 q*) = L(G) and S(J^2 f) = mu(F4) with m_i = S(J^2 t^(i+1)):',
      sp.expand(Sfun(Jt(Jt(qstar)), Ssym) - L.subs(subm)) == 0,
      sp.expand(Sfun(Jt(Jt(fpoly)), Ssym) - muF.subs(subm)) == 0)

# --- the matrix of round3.md
a4 = a[4]
b = -sum(a[i] * m[i + 1] for i in range(4))
d = -a4 * sum(a[i] * m[i + 2] for i in range(3)) - a[3] * b
M = sp.Matrix([[m[0], m[1], m[2], a4 * m[3]],
               [m[1], m[2], m[3], a4 * m[4]],
               [m[2], m[3], m[4], b],
               [a4 * m[3], a4 * m[4], b, d]])
detM = sp.expand(M.det(method='berkowitz'))

# --- kernel vector: coefficients of Q3 in the basis 1, x, x^2, a4 x^3 (x^3 coefficient of Q3 is a4)
cQ = [sp.expand(Q3.coeff(x, k)) for k in range(4)]
assert sp.expand(cQ[3] - a4) == 0
v = sp.Matrix([cQ[0], cQ[1], cQ[2], 1])
Mv = (M * v).applyfunc(sp.expand)
# basis e_r and s_r = (e_r(x) - e_r(G))/(x - G); expected Mv_r = e_r(G) L - F4(G) mu(s_r) + kappa_r mu(F4)
basis = [sp.Integer(1), x, x ** 2, a4 * x ** 3]
coef = []
for r_ in range(4):
    er = basis[r_]
    sr, rem = sp.div(sp.expand(er - er.subs(x, G)), x - G, x)
    assert rem == 0
    base = sp.expand(er.subs(x, G) * L - F4G * mu(sr))
    diff = sp.expand(Mv[r_] - base)
    # diff must be a polynomial multiple of mu(F4); find the multiplier by division in m0 (coefficient a0)
    kap, rr = sp.div(diff, muF, *m)
    ok = sp.expand(diff - kap * muF) == 0
    coef.append((er.subs(x, G), -mu(sr), kap))
    print('[X] row %d of M v = e_r(G) L - F4(G) mu(s_r) + kappa_r mu(F4) with polynomial kappa_r = %s: %s'
          % (r_, sp.factor(kap), ok))
    assert ok
adjM = M.adjugate(method='berkowitz')
A = sp.expand(sum(adjM[3, s] * coef[s][0] for s in range(4)))
Bc = sp.expand(sum(adjM[3, s] * coef[s][1] for s in range(4)))
C = sp.expand(sum(adjM[3, s] * coef[s][2] for s in range(4)))
ok = sp.expand(detM - (A * L + Bc * F4G + C * muF)) == 0
print('[X] CERTIFICATE det M = A*L(G) + B*F4(G) + C*mu(F4) in Q[a0..a4, m0..m4, G]:', ok,
      '; numbers of terms of A, B, C:', len(sp.Add.make_args(A)), len(sp.Add.make_args(Bc)), len(sp.Add.make_args(C)))
assert ok
print('    (Cramer: adj(M) (M v) = det(M) v and the last entry of v is 1)')

# --- ChatGPT's identity Res_{4,3}(F4, L) = a4^5 det M on the chart, via the homogeneity substitution
def sylv(fc, gc):           # coefficient lists, highest power first, prescribed degrees
    mdeg, ndeg = len(fc) - 1, len(gc) - 1
    N = mdeg + ndeg
    rows = []
    for i in range(ndeg):
        rows.append([0] * i + list(fc) + [0] * (N - mdeg - 1 - i))
    for i in range(mdeg):
        rows.append([0] * i + list(gc) + [0] * (N - ndeg - 1 - i))
    return sp.Matrix(rows)


Lpoly = [sp.expand(L).coeff(G, k) for k in range(3, -1, -1)]
Fpoly = [a[k] for k in range(4, -1, -1)]
sub = {m[i]: a4 * m[i] for i in range(4)}
sub[m[4]] = -sum(a[i] * m[i] for i in range(4))
R43 = sylv(Fpoly, [z.subs(sub, simultaneous=True) for z in Lpoly]).det(method='berkowitz')
ok2 = sp.expand(R43 - a4 ** 5 * detM.subs(sub, simultaneous=True)) == 0
print('[X] Res_{4,3}(F4, L) = a4^5 det M after m_i -> a4 m_i (i<4), a4 m4 -> -sum_{i<4} a_i m_i:', ok2)

# --- controls
rnd = random.Random(20261213)
def rr_():
    return sp.Rational(rnd.randint(-30, 30), rnd.randint(1, 9))
for trial in range(3):
    G0 = rr_()
    cub = [rr_() for _ in range(3)] + [sp.Rational(rnd.randint(1, 9))]
    F4v = sp.Poly(sp.expand((x - G0) * sum(cub[k] * x ** k for k in range(4))), x)
    av = [F4v.coeff_monomial(x ** k) for k in range(5)]
    sa = dict(zip(a, av)); sa[G] = G0
    eqs = [L.subs(sa), muF.subs(sa)]
    free = {m[0]: rr_(), m[1]: rr_(), m[2]: rr_()}
    sol = sp.solve([e.subs(free) for e in eqs], [m[3], m[4]], dict=True)[0]
    mv = {**free, **sol}
    val = detM.subs(sa).subs(mv)
    # negative: keep mu(F4) = 0 but violate L(G) = 0
    sol2 = sp.solve([muF.subs(sa).subs(free), m[3] - mv[m[3]] - 1], [m[3], m[4]], dict=True)[0]
    val2 = detM.subs(sa).subs({**free, **sol2})
    val3 = detM.subs(sa).subs({**free, m[3]: mv[m[3]], m[4]: mv[m[4]] + 1})
    print('control %d: G = %s; planted point (F4(G) = L(G) = mu(F4) = 0): det M = %s [X];'
          ' L(G) != 0: det M = %s; mu(F4) != 0: det M = %s' % (trial, G0, val, val2 != 0, val3 != 0))
print('time %.1f s' % (time.time() - T0))
