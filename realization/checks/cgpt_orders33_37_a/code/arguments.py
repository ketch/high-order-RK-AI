"""Check A of cgpt/order33..37: independent exact checks of the polynomial arguments in the READMEs.

Own code (fractions, sympy only for real-root counting, mpmath for a numerical cross-check).
Nothing from cgpt/ is imported.  Run: python3 -I arguments.py  (laptop, about 20 s).
"""
from fractions import Fraction as F
import sympy as sp
import mpmath as mp

t = sp.Symbol('t')


# ---------- small exact linear algebra over Q ----------
def rank(rows):
    M = [list(map(F, r)) for r in rows]
    rk, ncol = 0, len(M[0]) if M else 0
    for j in range(ncol):
        piv = next((i for i in range(rk, len(M)) if M[i][j] != 0), None)
        if piv is None:
            continue
        M[rk], M[piv] = M[piv], M[rk]
        for i in range(len(M)):
            if i != rk and M[i][j] != 0:
                f = M[i][j] / M[rk][j]
                M[i] = [a - f * b for a, b in zip(M[i], M[rk])]
        rk += 1
    return rk


def solve(M, rhs):
    """exact solve of a square nonsingular system; raises if singular"""
    n = len(M)
    A = [list(map(F, r)) + [F(v)] for r, v in zip(M, rhs)]
    for j in range(n):
        piv = next(i for i in range(j, n) if A[i][j] != 0)
        A[j], A[piv] = A[piv], A[j]
        for i in range(n):
            if i != j and A[i][j] != 0:
                f = A[i][j] / A[j][j]
                A[i] = [a - f * b for a, b in zip(A[i], A[j])]
    return [A[i][n] / A[i][i] for i in range(n)]


# functionals on P_d as coefficient vectors over t^0..t^d
def E(x, d): return [F(x) ** k for k in range(d + 1)]
def I(x, d): return [F(x) ** (k + 1) / (k + 1) for k in range(d + 1)]
def M1(j, d): return [F(1, k + j + 1) for k in range(d + 1)]   # f -> int_0^1 t^j f


def order33():
    print('== order 33: the midpoint functional')
    d = 16
    ys = [F(k, 23) for k in (2, 6, 10, 13, 17, 21)]
    funs = [E(0, d), E(1, d), I(1, d), M1(1, d)] + [E(y, d) for y in ys] + [I(y, d) for y in ys]
    assert len(funs) == 16
    r = rank(funs)
    print('  rank of the 16 listed degree-16 functionals on P_16 (dim 17):', r)
    assert r == 16
    assert rank(funs + [I(F(1, 2), d)]) == 16, 'I_{1/2} not in span'
    assert rank(funs + [E(F(1, 2), d)]) == 17
    print('  [X] I_{1/2} lies in their span; E_{1/2} completes P_16^*.')
    # control: I at 4/23 is not in the span (the 128-stage control needs a preparation)
    assert rank(funs + [I(F(4, 23), d)]) == 17
    print('  [X] control: I_{4/23} is NOT in the span (rank 17).')
    w = sp.expand(t * (t - 1) * sp.prod([t - sp.Rational(y.numerator, y.denominator) for y in ys]))
    xi = sp.integrate(t * w**2, (t, 0, 1)) / sp.integrate(w**2, (t, 0, 1))
    print('  [X] xi = int t w^2 / int w^2 =', xi)
    assert xi == sp.Rational(1, 2)
    # kernel generator u: Ju = w^2 (t - 1/2)
    u = sp.diff(w**2 * (t - sp.Rational(1, 2)), t)
    vals = [sp.integrate(u, (t, 0, 1)), sp.integrate(t * u, (t, 0, 1)), u.subs(t, 0), u.subs(t, 1)]
    vals += [u.subs(t, sp.Rational(y.numerator, y.denominator)) for y in ys]
    vals += [sp.integrate(u, (t, 0, sp.Rational(y.numerator, y.denominator))) for y in ys]
    assert all(v == 0 for v in vals) and sp.degree(u, t) == 16
    print('  [X] u = (w^2 (t-1/2))\' has degree 16 and is killed by all 16; u(1/2) =', u.subs(t, sp.Rational(1, 2)))
    # stage counts
    assert 39 + 1 + 16 + 6 + 9 == 71 and 1 + 2 + 3 + 4 + 6 == 16 and 25 + 1 + 15 + 8 + 7 == 56
    assert 71 + 56 == 127 and 72 + 56 == 128 and 1 + 2 + 3 + 4 + 5 == 15
    assert 17 + 1 - 11 == 7 and 17 + 14 + 2 == 33


def order34():
    print('== order 34: seventeen evaluations and the seed quadrature')
    nodes = [F(0), F(1)] + [F(k, 23) for k in (2, 6, 10, 13, 17, 21)] + [F(1, 2), F(8, 23), F(19, 23)]
    nodes += [F(k, 25) for k in (1, 3, 5, 7, 9, 11)]
    assert len(set(nodes)) == 17
    w = sp.expand(sp.prod([t - sp.Rational(x.numerator, x.denominator) for x in nodes]))
    val = sp.integrate(w, (t, 0, 1))
    print('  [X] int_0^1 w =', val)
    assert val == sp.Rational(-255433138401349423, 18739941138657801562500000)
    assert rank([E(x, 17) for x in nodes] + [M1(0, 17)]) == 18
    print('  [X] the 17 evaluations and int_0^1 form a basis of P_17^*.')
    assert 71 + 6 + 10 == 87 and 87 + 56 == 143 and 18 + 1 - 12 == 7 and 18 + 14 + 2 == 34


def moment_Q(W1, ends, ms, deg):
    """monic Q of degree deg with int_{y_{i-1}}^{y_i} W_i Q t^k = 0, k < m_i (own code)"""
    rows, rhs = [], []
    W = sp.Poly(W1, t)
    left = sp.Integer(0)
    for right, m in zip(ends, ms):
        for k in range(m):
            row = []
            for j in range(deg + 1):
                P = (W * sp.Poly(t ** (k + j), t)).integrate()
                row.append(F(str(P.eval(right) - P.eval(left))))
            rows.append(row[:deg])
            rhs.append(-row[deg])
        W = W * sp.Poly(t - right, t)
        left = right
    assert len(rows) == deg
    coef = solve(rows, rhs)   # raises if the moment matrix is singular
    return sp.Poly(t ** deg + sum(sp.Rational(c.numerator, c.denominator) * t ** i for i, c in enumerate(coef)), t)


def quad_check(Q, base_nodes, ends, n, label):
    """exact (rational) checks on Q, and a 400-digit check that each integration row is exact on P_{n-1}"""
    assert sp.gcd(Q, Q.diff(t)).degree() == 0, 'Q not squarefree'
    nreal = sp.Poly(Q, t).count_roots(0, 1)
    assert nreal == Q.degree() and Q.eval(0) != 0 and Q.eval(1) != 0
    for x in base_nodes + ends:
        assert Q.eval(x) != 0, ('Q vanishes at', x)
    print(f'  [X] {label}: Q of degree {Q.degree()} is squarefree, has {nreal} real roots in (0,1), none at 0, 1 or another node')
    mp.mp.dps = 400
    coeffs = [mp.mpf(sp.Rational(c).p) / sp.Rational(c).q for c in Q.all_coeffs()]
    roots = mp.polyroots(coeffs, maxsteps=2000, extraprec=4000)
    roots = sorted(mp.re(r) for r in roots)
    known = [mp.mpf(sp.Rational(x).p) / sp.Rational(x).q for x in base_nodes] + roots
    worst_exact, fail_next = mp.mpf(0), []
    for y in ends:
        Y = mp.mpf(sp.Rational(y).p) / sp.Rational(y).q
        N = len(known)
        # weights: int_0^Y of Lagrange basis; solve Vandermonde moment system sum w_k x_k^m = Y^{m+1}/(m+1), m < N
        V = mp.matrix([[x ** m for x in known] for m in range(N)])
        w = mp.lu_solve(V, mp.matrix([Y ** (m + 1) / (m + 1) for m in range(N)]))
        for m in range(n):   # exact on P_{n-1}?
            err = abs(mp.fsum(w[k] * known[k] ** m for k in range(N)) - Y ** (m + 1) / (m + 1)) / max(1, Y ** (m + 1))
            worst_exact = max(worst_exact, err)
        fail_next.append(abs(mp.fsum(w[k] * known[k] ** n for k in range(N)) - Y ** (n + 1) / (n + 1)))
        known.append(Y)
    assert len(known) == n
    print(f'  [N, 400 digits] with {len(base_nodes)}+{Q.degree()}+(i-1) nodes, int_0^(y_i) of the interpolant is exact on P_{n-1}: '
          f'max error {mp.nstr(worst_exact, 3)}; error on t^{n} (nonzero expected for i >= 2; step 1 has surplus moments): {[mp.nstr(v, 3) for v in fail_next]}')
    assert worst_exact < mp.mpf(10) ** -300 and all(v > mp.mpf(10) ** -100 for v in fail_next[1:])  # step 1 has surplus moments
    return roots


def order35():
    print('== order 35')
    ends = [sp.Rational(i, 5) for i in range(1, 5)]
    Q = moment_Q(t * (t - 1), ends, [7, 3, 2, 1], 13)
    roots = quad_check(Q, [sp.Integer(0), sp.Integer(1)], ends, 19, 'order 35')
    marks = ends + [sp.Rational(i, 17) for i in (1, 3, 5, 7, 9, 11, 13, 15)]
    assert len(set(marks + [0])) == 13
    assert 77 + 13 + 4 + 8 == 102 and 102 + 56 == 158 and 19 + 1 - 13 == 7 and 19 + 14 + 2 == 35 and 71 + 6 == 77
    return roots


def order36():
    print('== order 36')
    T = [sp.Integer(0)] + [sp.Rational(i, 5) for i in range(1, 5)]
    ends = [sp.Rational(200 * i - 1, 1000) for i in range(1, 5)]
    Q = moment_Q(sp.prod([t - s for s in T]), ends, [5, 3, 2, 1], 11)
    quad_check(Q, T, ends, 20, 'order 36')
    assert 102 - 8 == 94 and 94 + 11 + 4 + 9 == 118 and 118 + 56 == 174 and 20 + 1 - 14 == 7 and 20 + 14 + 2 == 36
    assert len(set([0] + ends + [sp.Rational(i, 19) for i in range(1, 18, 2)])) == 14


def order37():
    print('== order 37')
    X = [sp.Integer(0)] + [sp.Rational(200 * i - 1, 1000) for i in range(1, 5)]
    ends = [sp.Rational(200 * i - 2, 1000) for i in range(1, 5)]
    Q = moment_Q(sp.prod([t - s for s in X]), ends, [6, 3, 2, 1], 12)
    quad_check(Q, X, ends, 21, 'order 37')
    assert 118 - 9 == 109 and 109 + 12 + 4 + 10 == 135 and 135 + 56 == 191 and 21 + 1 - 15 == 7 and 21 + 14 + 2 == 37
    assert len(set([0] + ends + [sp.Rational(i, 23) for i in range(1, 20, 2)])) == 15


def remainder_degrees():
    """deg r <= 4-i and the multiplier degree 4-h < m_h, for each order"""
    for label, nbase, deg, n, ms in [('35', 2, 13, 19, (7, 3, 2, 1)), ('36', 5, 11, 20, (5, 3, 2, 1)), ('37', 5, 12, 21, (6, 3, 2, 1))]:
        for i in range(1, 5):
            nodes = nbase + deg + (i - 1)
            r = (n - 1) - nodes          # degree of r for f in P_{n-1}
            assert r == 4 - i, (label, i, r)
            for h in range(1, i + 1):
                assert (i - h) + r == 4 - h < ms[h - 1]
        assert sum(ms) == deg and nbase + deg + 4 == n
    print('== [X] remainder bookkeeping: deg r = 4-i, multiplier degree 4-h < m_h, and base+deg(Q)+4 = n, for orders 35-37')


def initial_dims():
    """dim U_j of the seed functionals: order-18 seed (E_0, E_1 to degree 18, I_1(t^i .) to degree 17-i) and the
    reflected order-14 seed (E_0, E_1 to degree 14, moment rows to degree 13-i); exact ranks"""
    for q, label in [(18, 'predictor (order-18 seed)'), (14, 'adjoint (reflected order-14 seed)')]:
        dims = {}
        for j in range(q - 9, q - 1):
            funs = [E(0, j)] + ([E(1, j)] if j <= q else []) + [M1(i, j) for i in range(0, q - j)]
            dims[j] = (j + 1) - rank(funs)
        print(f'  [X] {label}: dim U_j =', dims)
    # predictor: rows of degrees 11..15 (mult 1,2,3,4,6); adjoint: 9..13 (mult 1..5); generic reduction model
    for label, d0, mult, top in [('predictor', {j: 2*j-19 for j in range(10, 17)}, {11: 1, 12: 2, 13: 3, 14: 4, 15: 6}, 15),
                                 ('adjoint', {j: 2*j-15 for j in range(8, 14)}, {9: 1, 10: 2, 11: 3, 12: 4, 13: 5}, 13)]:
        d = dict(d0)
        for deg in sorted(mult):
            for _ in range(mult[deg]):
                for j in range(min(d), deg + 1):
                    if d[j] > 0:
                        d[j] -= 1
        print(f'  [X] {label}: after the signed rows (generic count), dim U_j =', d)


if __name__ == '__main__':
    initial_dims()
    order33()
    order34()
    order35()
    order36()
    order37()
    remainder_degrees()
    print('all argument checks passed')
