"""Checker A, B-B inputs, item 1: symbolic checks of the hand steps re-derived in CHECK.md (laptop, SymPy, seconds).

Pairing B(f,g) = int_0^1 f(t) g(1-t) dt (so B(t^i,t^k) = i!k!/(i+k+1)!), V_6 = span(t..t^6), J = integral from 0,
K in span(t..t^7) with B(K,t^j) = 0 (j = 1..6) and K'(0) = 1, kappa = B(K,1).
"""
import random
import sympy as sp

t, s_ = sp.symbols('t s')
random.seed(20261213)


def B(f, g):
    return sp.integrate(sp.expand(f * g.subs(t, 1 - t)), (t, 0, 1))


# K from its definition
ks = sp.symbols('k1:8')
K = sum(ks[i] * t ** (i + 1) for i in range(7))
eqs = [B(K, t ** j) for j in range(1, 7)] + [sp.diff(K, t).subs(t, 0) - 1]
K = sp.expand(K.subs(sp.solve(eqs, ks)))
kappa = B(K, sp.Integer(1))
print('K =', K, ' kappa =', kappa, ' K(1) =', K.subs(t, 1))
print("K' coefficients:", sp.Poly(sp.diff(K, t), t).all_coeffs()[::-1])


def rnd():
    return sum(sp.Rational(random.randint(-9, 9), random.randint(1, 5)) * t ** i for i in range(1, 7))


def d(f):
    return sp.diff(f, t)


def D(lam, f):  # D_lam f = (t - lam) f' + lam f'(0) K'
    return sp.expand((t - lam) * d(f) + lam * d(f).subs(t, 0) * d(K))


lam, mu = sp.symbols('lam mu')
ok = True
for trial in range(3):
    f, g = rnd(), rnd()
    E, F = B(d(f), g), B(t * d(f), g)
    h = kappa * d(f).subs(t, 0) * d(g).subs(t, 0)
    # (I) B(K', g) = kappa g'(0) on V_6
    ok &= sp.simplify(B(d(K), g) - kappa * d(g).subs(t, 0)) == 0
    # (II) B(f, t g') = B(f', g) - B(t f', g) - B(f, g)
    ok &= sp.simplify(B(f, t * d(g)) - (E - F - B(f, g))) == 0
    # B(D_lam f, g) = F - lam E + lam h ; B(f, D_mu g) = B(f, t g') - mu E + mu h
    ok &= sp.expand(B(D(lam, f), g) - (F - lam * E + lam * h)) == 0
    ok &= sp.expand(B(f, D(mu, g)) - (B(f, t * d(g)) - mu * E + mu * h)) == 0
    # J D_z f = (t - z) f - J f + z f'(0) K ; B(p', J h) = B(p, h) for p(0) = 0
    z = sp.Symbol('z')
    Jf = sp.integrate(f, (t, 0, t))
    ok &= sp.expand(sp.integrate(D(z, f), (t, 0, t)) - ((t - z) * f - Jf + z * d(f).subs(t, 0) * K)) == 0
    ok &= sp.simplify(B(d(f), sp.integrate(g, (t, 0, t))) - B(f, g)) == 0
print('[X] integration-by-parts identities (I), (II), B(D_lam f,g), B(f,D_mu g), J D_z f, B(p\',Jh)=B(p,h):', ok)

# four-entry formula: from B(f,g) = 0, B(D_lam f,g) = 0, B(f,D_mu g) = 0 (E,F,h,B(f,tg') eliminated)
E, F, h = sp.symbols('E F h')
H = E - h
sol = sp.solve([F - lam * E + lam * h, (E - F) - mu * E + mu * h], [E, F], dict=True)[0]
print('[X] four-entry formula (1-lam-mu)(E-h) + h = 0:', sp.simplify(((1 - lam - mu) * H + h).subs(sol)) == 0)
# Cauchy determinant
l1, l2, m1, m2 = sp.symbols('l1 l2 m1 m2')
M = sp.Matrix([[1 / (1 - l1 - m1), 1 / (1 - l1 - m2)], [1 / (1 - l2 - m1), 1 / (1 - l2 - m2)]])
num = sp.factor(sp.together(M.det()))
print('[X] det[1/(1-l_i-m_j)] =', num)

# ---- bb/README opening arguments ----
a, Dn, T, s, be, j = sp.symbols('a D T s beta j')


def row(jj, n):  # local recurrence row jj (bb/README, "Moments of the scalar identity")
    return jj * (jj - 1) * Dn * T * n[jj - 2] + jj * (Dn * s - (jj + 1) * (Dn + T)) * n[jj - 1] + ((jj + 1) * (jj + 2 - s) - be) * n[jj]


# I-beta high moments (Section 3): v_{j+1} = a v_j + j H, 2v6 - 6v5 + 5v4 = 0
P = [None, None, sp.Integer(1)]
W = [None, None, sp.Integer(0)]
for jj in range(2, 6):
    P.append(a * P[-1])
    W.append(a * W[-1] + jj)
Lf = lambda v: 2 * v[6] - 6 * v[5] + 5 * v[4]
nIb = {jj: sp.expand(P[jj] * Lf(W) - W[jj] * Lf(P)) for jj in range(2, 7)}
nIIa = {jj: sp.expand(jj * (a ** (jj - 1) - a ** 3 * (6 * a ** 2 - 15 * a + 10))) for jj in range(2, 7)}
print('I-beta high moments:', [sp.factor(nIb[k]) for k in range(2, 7)])
q = 2 * a ** 2 - 6 * a + 5
print('[X] I-beta modulo 2a^2-6a+5: n_{j+1} - a n_j = 0 (j = 2..5):',
      all(sp.rem(sp.expand(nIb[k + 1] - a * nIb[k]), q, a) == 0 for k in range(2, 6)))
print('[X] I-beta at a = 1: n_j proportional to j(j-1):',
      all(sp.simplify(nIb[k].subs(a, 1) * 2 - nIb[2].subs(a, 1) * k * (k - 1)) == 0 for k in range(2, 7)))
print('[X] I-beta at a = 0: high tuple', [nIb[k].subs(a, 0) for k in range(2, 7)])
qq = 6 * a ** 2 - 15 * a + 10
print('[X] II-alpha modulo 6a^2-15a+10: n_j = j a^(j-1):',
      all(sp.rem(sp.expand(nIIa[k] - k * a ** (k - 1)), qq, a) == 0 for k in range(2, 7)))
# pure direction n_j = X^(j-2) n_2 (j >= 2): rows 4,5,6 divided by X^(j-4) are a quadratic in j with leading coeff
X = sp.Symbol('X')
geo = {k: X ** (k - 2) for k in range(2, 7)}
Qj = sp.expand(j * (j - 1) * Dn * T + j * (Dn * s - (j + 1) * (Dn + T)) * X + ((j + 1) * (j + 2 - s) - be) * X ** 2)
ok = all(sp.expand(row(k, geo) - X ** (k - 4) * Qj.subs(j, k)) == 0 for k in (4, 5, 6))
print('[X] pure direction, rows 4,5,6 = X^(j-4) Q(j); Q(j) has j^2 coefficient', sp.factor(sp.Poly(Qj, j).coeff_monomial(j ** 2)), ':', ok)
print('    at X = 0 row 4 =', sp.factor(row(4, {2: 1, 3: 0, 4: 0, 5: 0, 6: 0})))
# I-beta / I-alpha shape n_j = j(j-1) (a = 1 in I-beta): rows / (j(j-1)) quadratic with leading (1-D)(1-T)
sh = {k: k * (k - 1) for k in range(2, 7)}
Qa = sp.expand(Dn * T * (j - 2) * (j - 3) - (Dn + T) * (j + 1) * (j - 2) + Dn * s * (j - 2) - (j + 1) * s - be + (j + 1) * (j + 2))
ok = all(sp.expand(row(k, sh) - k * (k - 1) * Qa.subs(j, k)) == 0 for k in (4, 5, 6))
print('[X] shape j(j-1): rows 4,5,6 = j(j-1) Q(j), j^2 coefficient', sp.factor(sp.Poly(Qa, j).coeff_monomial(j ** 2)), ':', ok)
# II-alpha on 6a^2-15a+10: n_j = j a^(j-1); rows 4,5,6 / (j a^(j-3)) quadratic in j; identity => row 3 gives n_1 = 1
ge = {k: k * a ** (k - 1) for k in range(1, 7)}
Qb = sp.expand(row(j, {}) if False else 0)
Qb = sp.expand((j - 1) * (j - 2) * Dn * T + (j - 1) * (Dn * s - (j + 1) * (Dn + T)) * a + ((j + 1) * (j + 2 - s) - be) * a ** 2)
ok = all(sp.expand(row(k, ge) - k * a ** (k - 3) * Qb.subs(j, k)) == 0 for k in (3, 4, 5, 6))
print('[X] II-alpha shape j a^(j-1): rows 3..6 = j a^(j-3) Q(j) with the same Q (so Q = 0 at 4,5,6 forces row 3 with n_1 = 1):', ok)
