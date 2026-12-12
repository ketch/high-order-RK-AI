"""Check A (I-alpha pairs, order 14 / 24 stages): exact symbolic facts used by place_a.py.

Written from the definitions in cgpt/order14-24/README.md Sections 1, 3, 9 and bb/README.md
("Moments of the scalar identity", "I-alpha"); no ChatGPT or author code is used.

1. K: K(1) = K'(0) = 1, B(K, t^j) = 0 (j = 1..6), kappa = B(K,1) = 1/56, B(K', g) = kappa g'(0) on V_6.
2. Moment map m_j(f) = B(Jf, t^j) on V_6: matrix i!j!/(i+j+2)!, its determinant.
3. The source identity (D_y + 1)(D_z f + s f) - beta f with y = 1 - cD, z = 1 - cT, f = Mom^{-1}(c^j n_j),
   I-alpha normalization n_j = j(j-1) (j = 3..6), n_2 = 2(1+d), n_1 free: in moment rows r_j / c^j,
   rows 3..6 are free of c, rows 5,6 free of d and n_1, row 4 free of n_1.  Formal c-degrees of the
   monomial residual coefficients (used for integrality of the scale in the lifting argument).
4. Opening relations of README Section 3: derivation of the normalized moments from the definitions,
   and necessity of the tests used in place_a.py (I-alpha Hankel minors, II-alpha Hankel determinant,
   README I-beta and II-alpha identities of degrees 3 and 4, the direct I-beta system).
Output: printed log; exit status 0 only if every assertion holds.
"""
import sympy as sp
from math import factorial as fa

t = sp.Symbol('t')
c, D, T, s, beta, d, n1 = sp.symbols('c D T s beta d n1')

Kc = [0, 1, -27, 225, -825, 1485, -1287, 429]
K = sum(sp.Integer(k) * t**i for i, k in enumerate(Kc))


def B(f, g):
    """B(f,g) = int_0^1 f(t) g(1-t) dt."""
    return sp.integrate(sp.expand(f * g.subs(t, 1 - t)), (t, 0, 1))


def J(f):
    return sp.integrate(f, (t, 0, t))


def Dop(z, f):
    fp = sp.diff(f, t)
    return sp.expand((t - z) * fp + z * fp.subs(t, 0) * sp.diff(K, t))


# 1. K facts
assert K.subs(t, 1) == 1 and sp.diff(K, t).subs(t, 0) == 1
assert all(B(K, t**j) == 0 for j in range(1, 7))
kappa = B(K, sp.Integer(1))
assert kappa == sp.Rational(1, 56)
gs = sp.symbols('g1:7')
g = sum(gs[i] * t**(i + 1) for i in range(6))
assert sp.expand(B(sp.diff(K, t), g) - kappa * sp.diff(g, t).subs(t, 0)) == 0
# B symmetric
assert B(t**2, t**3) == B(t**3, t**2) == sp.Rational(fa(2) * fa(3), fa(6))
print('[X] K(1)=K\'(0)=1, B(K,t^j)=0 j=1..6, kappa=1/56, B(K\',g)=kappa g\'(0) on V_6, B symmetric')

# 2. moment matrix
M = sp.Matrix(6, 6, lambda j, i: B(J(t**(i + 1)), t**(j + 1)))
assert all(M[j, i] == sp.Rational(fa(i + 1) * fa(j + 1), fa(i + j + 4)) for i in range(6) for j in range(6))
detM = M.det()
print('[X] moment matrix m_j(t^i) = i!j!/(i+j+2)!, det =', detM)

# 3. source identity in moment rows
nvec = [n1, 2 * (1 + d), 6, 12, 20, 30]
mvec = sp.Matrix([c**(j + 1) * nvec[j] for j in range(6)])
fco = M.LUsolve(mvec)
f = sum(fco[i] * t**(i + 1) for i in range(6))
y = 1 - c * D
z = 1 - c * T
u = Dop(z, f) + s * f
R = sp.expand(Dop(y, u) + u - beta * f)
Rp = sp.Poly(R, t)
assert Rp.degree() <= 6 and sp.simplify(R.subs(t, 0)) == 0
rows = [sp.factor(sp.cancel(B(J(R), t**j) / c**j)) for j in range(1, 7)]
for j in (3, 4, 5, 6):
    assert sp.diff(rows[j - 1], c) == 0, j
for j in (5, 6):
    assert sp.diff(rows[j - 1], d) == 0 and sp.diff(rows[j - 1], n1) == 0
assert sp.diff(rows[3], n1) == 0
print('[X] moment rows r_j/c^j: rows 3..6 free of c; rows 5,6 free of d,n1; row 4 free of n1')
# compare with the bb/README recurrence (side check only)
theta = sp.Symbol('theta')
nfull = {0: theta, 1: n1, 2: 2 * (1 + d), 3: 6, 4: 12, 5: 20, 6: 30}
for j in range(3, 7):
    rec = (j * (j - 1) * D * T * nfull[j - 2] + j * (D * s - (j + 1) * (D + T)) * nfull[j - 1]
           + ((j + 1) * (j + 2 - s) - beta) * nfull[j])
    ratio = sp.cancel(rows[j - 1] / rec)
    assert ratio.free_symbols == set(), (j, ratio)
    print('    row', j, '= (', ratio, ') x bb/README recurrence row', j)
# formal c-degrees of the monomial residual coefficients
cdeg = []
for k in range(1, 7):
    coef = sp.expand(Rp.coeff_monomial(t**k))
    pc = sp.Poly(coef, c)
    cdeg.append(pc.degree())
print('[X] formal c-degree of the residual coefficient of t^k, k=1..6:', cdeg)
# leading coefficient of the t^6 residual coefficient (used for integrality)
lead6 = sp.factor(sp.Poly(sp.expand(Rp.coeff_monomial(t**6)), c).LC())
print('    leading c-coefficient of the t^6 coefficient:', lead6)
lead1 = sp.factor(sp.Poly(sp.expand(Rp.coeff_monomial(t**1)), c).LC())
print('    leading c-coefficient of the t^1 coefficient:', lead1)

# 4. opening relations from README Section 3 definitions
lam, dd, x, k, cp, mu = sp.symbols('lam dd x k cp mu')
h = sp.symbols('h1:6')
hpol = sum(h[i] * t**(i + 1) for i in range(5))
v = sp.symbols('v1:7')
N = lambda poly: sum(sp.Poly(sp.expand(poly), t).coeff_monomial(t**j) * v[j - 1] for j in range(1, 7))
FI = lambda q: sp.diff(q, t).subs(t, 1) + dd * sp.diff(q, t).subs(t, 0)
aII = k**3 * (6 * k**2 - 15 * k + 10)
FII = lambda q: q.subs(t, k) - aII * q.subs(t, 1)


def solve_alpha(F):
    eqs = [N(J(t**i)) - lam * F(t**i) for i in range(1, 6)]
    sol = sp.solve(eqs, v[1:6], dict=True)[0]
    return [sp.factor(sol[v[j - 1]]) for j in range(2, 7)]


Ia = solve_alpha(FI)
assert Ia == [2 * lam * (1 + dd)] + [lam * j * (j - 1) for j in range(3, 7)] or \
    all(sp.simplify(Ia[j - 2] - (2 * lam * (1 + dd) if j == 2 else lam * j * (j - 1))) == 0 for j in range(2, 7))
IIa = solve_alpha(FII)
assert all(sp.expand(IIa[j - 2] - lam * j * (k**(j - 1) - aII)) == 0 for j in range(2, 7))
print('[X] alpha openings: I-alpha v_2=2lam(1+d), v_j=lam j(j-1) (j=3..6); II-alpha v_j=lam j(k^{j-1}-a)')
# I-beta: N((t-x)h) = lam F_I(h) for h in V_5, and N(J^2 q) = 0, q = t^2(t-1)^2
beqs = [N((t - x) * t**i) - lam * FI(t**i) for i in range(1, 6)]
for i in range(2, 6):
    assert sp.expand(beqs[i - 1] - (v[i] - x * v[i - 1] - lam * i)) == 0
q = t**2 * (t - 1)**2
assert sp.expand(60 * N(J(J(q))) - (2 * v[5] - 6 * v[4] + 5 * v[3])) == 0
print('[X] I-beta: v_{j+1} = x v_j + j lam (j=2..5), 60 N(J^2 q) = 2v_6 - 6v_5 + 5v_4')

# physical families m_j = mu cp^j v_j (j = 2..6)
v2 = sp.Symbol('v2')
vb = {2: v2}
for j in range(2, 6):
    vb[j + 1] = sp.expand(x * vb[j] + j * lam)
Lb = sp.expand(2 * vb[6] - 6 * vb[5] + 5 * vb[4])
# solutions: (v2, lam) proportional to (LD, -LP) where Lb = LP v2 + LD lam
LP = sp.Poly(Lb, v2, lam).coeff_monomial(v2)
LD = sp.Poly(Lb, v2, lam).coeff_monomial(lam)
assert sp.gcd(sp.Poly(LP, x), sp.Poly(LD, x)).degree() == 0
vbeta = {j: sp.expand(vb[j].subs({v2: LD, lam: -LP})) for j in range(2, 7)}
assert sp.expand(2 * vbeta[6] - 6 * vbeta[5] + 5 * vbeta[4]) == 0
fam = {
    'Ialpha': {j: mu * cp**j * Ia[j - 2] for j in range(2, 7)},
    'IIalpha': {j: mu * cp**j * IIa[j - 2] for j in range(2, 7)},
    'Ibeta': {j: mu * cp**j * vbeta[j] for j in range(2, 7)},
}
m = sp.symbols('m2:7')
mm = dict(zip(range(2, 7), m))


def ia_minors(mm):
    e = {j: mm[j] / (j * (j - 1)) for j in range(3, 7)}
    return [e[3] * e[5] - e[4]**2, e[4] * e[6] - e[5]**2, e[3] * e[6] - e[4] * e[5]]


def iia_hankel(mm):
    hh = {j: mm[j] / j for j in range(2, 7)}
    return sp.Matrix(3, 3, lambda i, j: hh[2 + i + j]).det()


tab_mon3 = lambda a, b, c_, d_, e: [c_**3, b * c_ * d_, b**2 * e, a * d_**2, a * c_ * e]
tab_mon4 = lambda a, b, c_, d_, e: [c_**2 * d_**2, c_**3 * e, b * d_**3, b * c_ * d_ * e, b**2 * e**2, a * d_**2 * e]
tab = {'Ibeta': ([-20, 44, -26, -27, 29], [-87, 125, 116, -188, 32, 2]),
       'IIalpha': ([-675, 1440, -800, -864, 900], [-4725, 7200, 6480, -11160, 2000, 216])}


def readme_ids(state, mm):
    args = [mm[j] for j in range(2, 7)]
    c3, c4 = tab[state]
    return [sum(a * b for a, b in zip(c3, tab_mon3(*args))), sum(a * b for a, b in zip(c4, tab_mon4(*args)))]


assert all(sp.expand(z) == 0 for z in ia_minors({j: fam['Ialpha'][j] for j in range(2, 7)}))
assert sp.expand(iia_hankel({j: fam['IIalpha'][j] for j in range(2, 7)})) == 0
for st in ('Ibeta', 'IIalpha'):
    for z in readme_ids(st, {j: fam[st][j] for j in range(2, 7)}):
        assert sp.expand(z) == 0, st
# direct I-beta system: m_{j+1} - X m_j - j H cp^{j+1} = 0 (j=2..5), 2m6 - 6cp m5 + 5cp^2 m4 = 0,
# with X = cp x, H = mu lam; check it vanishes on the physical I-beta family (any v2, lam: before
# imposing L, the recurrence rows; L separately)
Xs, Hs = sp.symbols('X H')
fb = {j: mu * cp**j * vb[j] for j in range(2, 7)}
for j in range(2, 6):
    assert sp.expand((fb[j + 1] - Xs * fb[j] - j * Hs * cp**(j + 1)).subs({Xs: cp * x, Hs: mu * lam})) == 0
assert sp.expand(2 * fam['Ibeta'][6] - 6 * cp * fam['Ibeta'][5] + 5 * cp**2 * fam['Ibeta'][4]) == 0
print('[X] necessity on the physical families m_j = mu c\'^j v_j: I-alpha 3 Hankel minors of m_j/(j(j-1));')
print('    II-alpha 3x3 Hankel det of m_j/j; README degree-3,4 identities for I-beta and II-alpha;')
print('    direct I-beta system (recurrence rows in (X,H) and the J^2 q row) all vanish identically')
# a planted generic II-alpha / I-beta point does NOT satisfy the I-alpha minors etc. is checked mod p
print('ALL DERIVATIONS OK')
