"""Checker B, order 14 / 24 stages, A2 one-end charts: definitions rebuilt from the README text.

Nothing here is imported from cgpt/. The opening construction (chart_data, cofactor) is copied from
realization/checks/o14_branch2_b/task1_openings.py (an earlier independent check that built the openings
from the definitions in cgpt/order14-24/interior/README.md, "The opening equations common to the branches").

Conventions. Polynomials in the normalized local time t are coefficient lists, index 0 <-> t^1.
K = t - 27 t^2 + 225 t^3 - 825 t^4 + 1485 t^5 - 1287 t^6 + 429 t^7 (README Section 1).
B(t^i, t'^j) = i! j! / (i+j+1)!  (t' = reflected time).
A2 one-end system (interior/README.md, Branch 3; parent README Section 10.3), unknowns (a, b, lambda, c, w):
  f = h + lambda q (normalized), c = physical opening scale, w = physical common node;
  flag F2: 5x5 minors of [h, q, t h, t q, J f] (rows t^1..t^6);  F4: 3x3 minors of [h, q, t f'] (rows t^1..t^5);
  tail:    det [Q(f), J^2 q], Q(f) = [f, t f, t^2 f, J f, t J f, J^2 f] (rows t^1..t^7);
  scale:   Phi(c) = sum_j K_j M_j c^(j-1), M_j = signed maximal minors of Q(f) (delete row j, sign (-1)^(j-1));
  node:    the 21 5x5 minors of [(ct-w) f, t (ct-w) f, (ct-w) J f, J^2 f, K(ct)/c];
           equivalently E_0+E_1 W+E_2 W^2 = 0 and E_3+E_4 W = 0, W = w/c, where
           K(ct)/c = (E_0+E_1 t+E_2 t^2) f + (E_3+E_4 t) J f + E_5 J^2 f;
  division: u in V_6 (reflected) with B(x^j, u) = psi_j = M_j c^(j-1), j = 1..6; the partner exists only if
           (x' - (1-w)) divides u, i.e. D = u(1-w) = 0.
Open conditions: chart guards and cofactor content, q != 0, f_1 f_5 c != 0, rank six (some M_j != 0),
w (1-w) != 0, the four central columns independent (some 4x4 minor != 0).
"""
from itertools import combinations
from math import factorial
import sympy as sp

KCOEF = [1, -27, 225, -825, 1485, -1287, 429]
t, a, b = sp.symbols('t a b')


def Bmono(i, j):
    return sp.Rational(factorial(i) * factorial(j), factorial(i + j + 1))


def J(p, var=t):
    return sp.integrate(p, (var, 0, var))


def tolist(p, var=t, lo=1, hi=7):
    P = sp.Poly(sp.expand(p), var)
    d = dict((m[0], c) for m, c in zip(P.monoms(), P.coeffs()))
    for e in d:
        if e < lo or e > hi:
            raise ValueError("degree %d outside %d..%d" % (e, lo, hi))
    return [d.get(e, 0) for e in range(lo, hi + 1)]


def poly(cs, var=t):
    return sum(ci * var**(i + 1) for i, ci in enumerate(cs))


# ---------------------------------------------------------------- openings (copied from o14_branch2_b)
def moments(pl, seq):
    P = sp.Poly(sp.expand(pl), t)
    s = 0
    for (e,), c in zip(P.monoms(), P.coeffs()):
        assert e >= 1
        s += c * seq[e]
    return sp.expand(s)


def chart_data(state, exc=None):
    """three state rows (3 x 5) and the distinguished quintic h, in the chart variables a, b"""
    if state in ('Ia', 'IIa'):
        if state == 'Ia':
            d = a
            F = {j: j + (d if j == 1 else 0) for j in range(1, 7)}
            q4 = t**2 * (t - 1)**2
        else:
            k = a
            q4 = t * (t - 1) * (t - sp.Rational(1, 2)) * (t - k)
            F = {j: k**j - k**3 * (6 * k**2 - 15 * k + 10) for j in range(1, 7)}
        N = {1: b}
        for j in range(1, 6):
            N[j + 1] = (j + 1) * F[j]
        rows = [[F[j] for j in range(1, 6)], [j * F[j] for j in range(1, 6)], [N[j] for j in range(1, 6)]]
        return rows, sp.expand(J(q4))
    if state == 'Ib':
        x, d = a, b
        F = {j: j + (d if j == 1 else 0) for j in range(1, 7)}
        q4 = t**2 * (t - 1)**2
    else:
        if exc is None:
            k, x = a, b
        else:
            k, x = exc['k'], exc['x']
        F = {j: k**j - k**3 * (6 * k**2 - 15 * k + 10) for j in range(1, 7)}
        q4 = t * (t - 1) * (t - sp.Rational(1, 2)) * (t - k)
    A = {1: sp.Integer(1)}
    P = {1: sp.Integer(0)}
    for j in range(1, 7):
        A[j + 1] = sp.expand(x * A[j])
        P[j + 1] = sp.expand(x * P[j] + F[j])
    J2q = J(J(q4))
    e = moments(J2q, A)
    p = moments(J2q, P)
    if exc is None:
        u, v = p, -e
    elif exc['uv'] == 'affine':
        u, v = b, 1
    else:
        u, v = 1, b
    N = {j: sp.expand(u * A[j] + v * P[j]) for j in range(1, 8)}
    rows = [[F[j] for j in range(1, 6)], [N[j] for j in range(1, 6)],
            [sp.expand(N[j + 1] / (j + 1)) for j in range(1, 6)]]
    return rows, sp.expand((t - x) * q4)


def cofactor(rows):
    M = sp.Matrix(rows)[:, 0:4]
    raw = []
    for j in range(4):
        sub = M[:, [c for c in range(4) if c != j]]
        raw.append(sp.expand((-1) ** j * sub.det()))
    g = 0
    for r in raw:
        g = sp.gcd(g, r)
    q = [sp.cancel(r / g) for r in raw] + [sp.Integer(0)]
    return q, sp.factor(g), raw


EXC = {
    4: dict(k=a, x=2, uv='affine', cond=2 * a - 3), 5: dict(k=a, x=2, uv='reciprocal', cond=2 * a - 3),
    6: dict(k=a, x=5 - 3 * a, uv='affine', cond=9 * a**2 - 23 * a + 15),
    7: dict(k=a, x=5 - 3 * a, uv='reciprocal', cond=9 * a**2 - 23 * a + 15),
    8: dict(k=a, x=0, uv='affine', cond=6 * a - 5), 9: dict(k=a, x=0, uv='reciprocal', cond=6 * a - 5),
}
STATE = {0: 'Ia', 1: 'Ib', 2: 'IIa', 3: 'IIb', 4: 'IIb', 5: 'IIb', 6: 'IIb', 7: 'IIb', 8: 'IIb', 9: 'IIb'}


def chart(i):
    """(rows, h as list t^1..t^5, q as list t^1..t^5, cofactor content) for chart i"""
    rows, h = chart_data(STATE[i], EXC.get(i))
    q, g, raw = cofactor(rows)
    return rows, tolist(h, t, 1, 5), [sp.expand(x) for x in q], g


# ---------------------------------------------------------------- one-end generators at given values
def mat(cols, nrows):
    return sp.Matrix([tolist(x, t, 1, nrows) for x in cols]).T


def minors(A, k):
    return [A[list(rs), :].det(method='bareiss') for rs in combinations(range(A.rows), k)]


def Qcols(f):
    Jf = J(f)
    return [f, t * f, t**2 * f, Jf, t * Jf, J(Jf)]


def signed_normal(cols, nrows=7):
    A = mat(cols, nrows)
    out = []
    for j in range(nrows):
        sub = A[[r for r in range(nrows) if r != j], :]
        out.append(sp.expand((-1) ** j * sub.det(method='bareiss')))
    return out


GRAM = sp.Matrix(6, 6, lambda i, j: Bmono(i + 1, j + 1))
GINV = GRAM.inv()


def one_end(flag, hl, ql, lam, c, w):
    """all generators of the A2 one-end system at numeric (exact) values; returns dict group -> list"""
    h, q = poly(hl), poly(ql)
    f = sp.expand(h + lam * q)
    g = {}
    if flag == 'F2':
        g['zero:opening'] = minors(mat([h, q, t * h, t * q, J(f)], 6), 5)
    else:
        g['zero:opening'] = minors(mat([h, q, t * sp.diff(f, t)], 5), 3)
    Qc = Qcols(f)
    g['zero:second_integral'] = [mat(Qc + [J(J(q))], 7).det(method='bareiss')]
    M = signed_normal(Qc)
    g['zero:scale'] = [sum(KCOEF[j] * M[j] * c**j for j in range(7))]
    Kc = sum(KCOEF[j] * c**j * t**(j + 1) for j in range(7))
    L = c * t - w
    four = [L * f, t * L * f, L * J(f), J(J(f))]
    g['zero:node_identity'] = minors(mat(four + [Kc], 7), 5)
    g['nonzero:independent_four'] = minors(mat(four, 7), 4)
    g['nonzero:rank_six'] = M
    g['nonzero:scale'] = [c]
    g['nonzero:linear_term'] = [f.coeff(t, 1)]
    g['nonzero:quintic_term'] = [f.coeff(t, 5)]
    g['nonzero:quartic_line'] = list(ql)
    g['nonzero:nonzero_node'] = [w]
    g['nonzero:node_differs_from_one'] = [1 - w]
    g['output:physical_quintic'] = [sp.expand(c**(5 - i) * f.coeff(t, i)) for i in range(1, 6)]
    # division (not exported by ChatGPT's single-end circuit)
    psi = [M[j] * c**j for j in range(6)]
    u = list(GINV * sp.Matrix(psi))
    g['division'] = [sp.expand(sum(u[k] * (1 - w)**(k + 1) for k in range(6)))]
    return g


def node_E(f, c, pivot_drop=6):
    """Cramer coefficients E_0..E_5 (times the pivot) of K(ct)/c in Q(f), deleting coefficient row pivot_drop"""
    Qc = Qcols(f)
    A = mat(Qc, 7)
    rows = [r for r in range(7) if r != pivot_drop]
    A6 = A[rows, :]
    kv = sp.Matrix([KCOEF[j] * c**j for j in rows])
    piv = A6.det(method='bareiss')
    E = []
    for i in range(6):
        B6 = A6.copy()
        B6[:, i] = kv
        E.append(sp.expand(B6.det(method='bareiss')))
    return piv, E
