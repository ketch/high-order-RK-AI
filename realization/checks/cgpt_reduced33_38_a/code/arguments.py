"""Check A of cgpt/order38 and cgpt/reduced33-38: independent exact checks of the counting and polynomial
arguments in the two READMEs.

Own code (fractions; sympy only for exact real-root counting; mpmath for a 400-digit cross-check).
Nothing from cgpt/ is imported.  Run: python3 -I arguments.py   (laptop, under a minute).

Notation: P_j = polynomials of degree <= j; E_x f = f(x); I_x f = int_0^x f; M_i f = int_0^1 t^i f.
U_j = common kernel in P_j of the available functionals of degree >= j.
"""
from fractions import Fraction as F
import sympy as sp
import mpmath as mp

t = sp.Symbol('t')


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
    n = len(M)
    A = [list(map(F, r)) + [F(v)] for r, v in zip(M, rhs)]
    for j in range(n):
        piv = next(i for i in range(j, n) if A[i][j] != 0)   # StopIteration if singular
        A[j], A[piv] = A[piv], A[j]
        for i in range(n):
            if i != j and A[i][j] != 0:
                f = A[i][j] / A[j][j]
                A[i] = [a - f * b for a, b in zip(A[i], A[j])]
    return [A[i][n] / A[i][i] for i in range(n)]


def E(x, d): return [F(x) ** k for k in range(d + 1)]
def I(x, d): return [F(x) ** (k + 1) / (k + 1) for k in range(d + 1)]
def M1(i, d): return [F(1, k + i + 1) for k in range(d + 1)]


# ---------------------------------------------------------------- seeds and dimension bookkeeping
def seed_functionals(q, j):
    """functionals of degree >= j supplied by a seed of order q plus its endpoint (forward or reflected):
    E_0 (all degrees), E_1 (degree q), M_i (degree q-1-i)"""
    funs = [E(0, j)]
    if j <= q:
        funs.append(E(1, j))
    funs += [M1(i, j) for i in range(0, q - j)]
    return funs


def dims_after(q, counts):
    """generic model: dim U_j from the seed, then each signed row of degree deg lowers dim U_j by one for every
    j <= deg with dim U_j > 0 (the code asserts the real ranks; this only reproduces the README's counts)"""
    d = {j: (j + 1) - rank(seed_functionals(q, j)) for j in range(1, q + 1)}
    for deg, mult in counts:
        for _ in range(mult):
            # a generic row of degree deg needs 2 dim U_{deg-1} equations on P_deg, dimension deg+1
            assert 2 * d[deg - 1] <= deg, ('generic row overdetermined', deg)
            for j in range(1, deg + 1):
                if d[j] > 0:
                    d[j] -= 1
    return d


def adjoint_counts():
    print('== adjoint bookkeeping (README table "Constructing the adjoint")')
    # order: (seed order q, seed+endpoint, generic (degree, multiplicity), e, h, variable?, I, README count)
    cases = {
        33: (14, 26, [(9, 1), (10, 2), (11, 3), (12, 4), (13, 5)], 14, 6, True, 7, 55),
        34: (18, 40, [(11, 1), (12, 2), (13, 3), (14, 4)], 15, 5, True, 7, 63),
        35: (18, 40, [(11, 1), (12, 2), (13, 3), (14, 4), (15, 5)], 16, 6, True, 7, 69),
        36: (18, 40, [(11, 1), (12, 2), (13, 3), (14, 4), (15, 5), (16, 7)], 17, 7, False, 7, 77),
        37: (18, 40, [(11, 1), (12, 2), (13, 3), (14, 4), (15, 5), (16, 7)], 17, 7, False, 7, 77),
        38: (18, 40, [(11, 1), (12, 2), (13, 3), (14, 4), (15, 5), (16, 7), (17, 8)], 18, 8, False, 8, 87),
    }
    for p, (q, base, counts, e, h, variable, Ich, total) in cases.items():
        d = dims_after(q, counts)
        k = d[e - 1]
        log = []
        for m in range(h, 0, -1):
            opts = 2 * m          # F_0..F_m and psi_1..psi_{m-1}
            if variable:
                # integration equations first: k of them on 2m options, leaving k vectors; then a k x k pencil
                assert opts - k == k, (p, m, k)
            else:
                assert 2 * k <= opts - 1, (p, m, k)   # coefficient one on F_m, the rest solved
            log.append(k)
            if k > 0:
                k -= 1
        assert k == 0, (p, 'degree e-1 dual not complete')
        # degree e: E_0, E_1 (if e <= q), h preparations, the F_0 row; then chain stages of degree e+1
        Ue = (e + 1) - rank(seed_functionals(q, e)) - h - 1
        full_before = [i for i in range(1, Ich + 1) if Ue - (i - 1) <= 0]
        assert Ue - Ich <= 0 and Ue >= 0
        need_full = [i for i in range(1, Ich + 1) if i > h]
        assert all(i in full_before for i in need_full), (p, Ue, need_full)
        n_adj = base + sum(m for _, m in counts) + h + 1 + Ich
        assert n_adj == total, (p, n_adj, total)
        print(f'  [X] order {p}: dim U_(e-1) before the {h} preparations = {log} (variable nodes: {variable}); '
              f'dim U_e after F_0 row = {Ue}, chain stages that need full degree-e rank: {need_full}; '
              f'{base}+{sum(m for _, m in counts)}+{h}+1+{Ich} = {n_adj}')


def predictor_counts():
    print('== dense-order-18 predictor (orders 37, 38) bookkeeping')
    counts = [(11, 1), (12, 2), (13, 3), (14, 4), (15, 5), (16, 7)]
    d = dims_after(18, counts)
    k = d[16]
    for m in range(8, 0, -1):
        opts = 2 * m - 1          # I_{y_1..y_m}, E_{y_1..y_{m-1}}
        assert 2 * k <= opts - 1, (m, k)
        k = max(0, k - 1)
    assert k == 0
    ys = [F(i, 11) for i in range(1, 11)]
    # span at degree 17 after the preparations and r evaluations:
    #   E_0, E_1, M_0 (seed), G_1..G_8 (= I_{y_1..y_8} modulo E_{y_1..y_7}), E_{y_1..y_r}
    for r in (7, 8):
        funs = [E(0, 17), E(1, 17), M1(0, 17)] + [I(y, 17) for y in ys[:8]] + [E(y, 17) for y in ys[:r]]
        print(f'  [X] rank on P_17 (dim 18) after {r} evaluations: {rank(funs)}')
    funs = [E(0, 17), E(1, 17), M1(0, 17)] + [I(y, 17) for y in ys[:8]] + [E(y, 17) for y in ys[:8]]
    assert rank(funs) == 18
    for count, total in ((10, 80), (9, 79)):
        assert 39 + 1 + 22 + 8 + count == total
    # marks and chain lengths
    for p, count, e in ((37, 10, 17), (38, 9, 18)):
        marks = {F(0), F(1)} | set(ys[:count])
        n = p - e - 2
        Ich = n + 1 - len(marks)
        print(f'  [X] order {p}: n = {n}, e = {e}, marks = {len(marks)}, I = {Ich}, n+e+2 = {n + e + 2}')
        assert n == 18 and Ich == (7 if p == 37 else 8) and n + e + 2 == p and e <= n
    # orders 33-36 reuse the 71-stage dense-order-17 predictor: 11 marks, n = 17
    for p, e in ((33, 14), (34, 15), (35, 16), (36, 17)):
        assert p - e - 2 == 17 and 17 + 1 - 11 == 7 and e <= 17
    totals = {33: 71 + 55, 34: 71 + 63, 35: 71 + 69, 36: 71 + 77, 37: 80 + 77, 38: 79 + 87}
    assert totals == {33: 126, 34: 134, 35: 140, 36: 148, 37: 157, 38: 166}
    print('  [X] totals', totals)


def intermediate_counts():
    """README regeneration table: predictor sizes 71 (n=17), 87 (n=18, order34/build.py), 102 (n=19), 118 (n=20);
    80 for the direct n=18 predictor with ten evaluations; adjoint sizes for e = 15, 16, 17 without 'tight'"""
    pred = {17: 71, 18: 87, 19: 102, 20: 118}
    adj = {15: 40 + 10 + 7 + 1 + 7, 16: 40 + 16 + 7 + 1 + 7, 17: 40 + 23 + 7 + 1 + 7}
    table = {(34, 15): 136, (35, 16): 142, (36, 16): 158, (37, 16): 173, (38, 16): 189,
             (36, 17): 149, (37, 17): 165, (38, 17): 180}
    for (p, e), s in table.items():
        assert pred[p - e - 2] + adj[e] == s, (p, e)
    assert 80 + adj[17] == 158   # order 37, degree 17, 'direct'
    print('  [X] regeneration table counts agree:', table, '+ (37, 17, direct): 158')


# ---------------------------------------------------------------- order 38 (209 stages): the moment polynomial Q
def moment_Q(W1, ends, ms, deg):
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
    coef = solve(rows, rhs)
    return sp.Poly(t ** deg + sum(sp.Rational(c.numerator, c.denominator) * t ** i for i, c in enumerate(coef)), t)


def order38():
    print('== order 38 (209 stages): Q, interpolation remainder, marks')
    X = [sp.Integer(0)] + [sp.Rational(200 * i - 2, 1000) for i in range(1, 5)]
    ends = [sp.Rational(200 * i - 3, 1000) for i in range(1, 5)]
    ms = [7, 3, 2, 1]
    Q = moment_Q(sp.prod([t - s for s in X]), ends, ms, 13)
    assert sp.gcd(Q, Q.diff(t)).degree() == 0
    nreal = Q.count_roots(0, 1)
    assert nreal == 13 and Q.count_roots() == 13
    for x in X + ends + [sp.Integer(1)]:
        assert Q.eval(x) != 0
    print('  [X] Q (monic, degree 13) exists (moment matrix nonsingular), is squarefree, has 13 real roots, all in (0,1),'
          ' none at the base nodes, the y_i or 1')
    # remainder bookkeeping
    n = 22
    for i in range(1, 5):
        nodes = len(X) + 13 + (i - 1)
        assert nodes == 17 + i
        r = (n - 1) - nodes
        assert r == 4 - i
        for h in range(1, i + 1):
            assert (i - h) + r == 4 - h < ms[h - 1]
    assert sum(ms) == 13 and len(X) + 13 + 4 == n
    print('  [X] node counts 17+i, deg r = 4-i, multiplier degree 4-h < m_h (7,3,2,1), 5+13+4 = 22 nodes')
    # 400-digit numerical cross-check of the integration rows
    mp.mp.dps = 400
    coeffs = [mp.mpf(sp.Rational(c).p) / sp.Rational(c).q for c in Q.all_coeffs()]
    roots = sorted(mp.re(r) for r in mp.polyroots(coeffs, maxsteps=3000, extraprec=4000))
    known = [mp.mpf(sp.Rational(x).p) / sp.Rational(x).q for x in X] + roots
    worst, nxt = mp.mpf(0), []
    for y in ends:
        Y = mp.mpf(sp.Rational(y).p) / sp.Rational(y).q
        N = len(known)
        V = mp.matrix([[x ** m for x in known] for m in range(N)])
        w = mp.lu_solve(V, mp.matrix([Y ** (m + 1) / (m + 1) for m in range(N)]))
        for m in range(n):
            worst = max(worst, abs(mp.fsum(w[k] * known[k] ** m for k in range(N)) - Y ** (m + 1) / (m + 1)))
        nxt.append(abs(mp.fsum(w[k] * known[k] ** n for k in range(N)) - Y ** (n + 1) / (n + 1)))
        known.append(Y)
    print(f'  [N, 400 digits] int_0^(y_i) of the interpolant on 17+i nodes is exact on P_21: max error '
          f'{mp.nstr(worst, 3)}; error on t^22 (control): {[mp.nstr(v, 3) for v in nxt]}')
    assert worst < mp.mpf(10) ** -300 and all(v > mp.mpf(10) ** -100 for v in nxt[1:])
    gaps = sorted(known)
    print(f'  [N] the 22 interpolation nodes lie in [{mp.nstr(gaps[0], 3)}, {mp.nstr(gaps[-1], 5)}], '
          f'smallest gap {mp.nstr(min(b - a for a, b in zip(gaps, gaps[1:])), 3)}')
    # Lemma B: the 22 nodes give all functionals on P_21
    marks = set([sp.Integer(0)] + ends + [sp.Rational(k, 29) for k in range(1, 22, 2)])
    assert len(marks) == 16
    assert 125 + 13 + 4 + 11 == 153 and 153 + 56 == 209 and 22 + 1 - 16 == 7 and 22 + 14 + 2 == 38 and 14 <= 22
    assert 109 + 12 + 4 == 125
    print('  [X] 16 distinct marks; 125+13+4+11 = 153, 153+56 = 209, I = 22+1-16 = 7, order 22+14+2 = 38, '
          '2n+3 = 47 >= p+1 = 39')


if __name__ == '__main__':
    adjoint_counts()
    predictor_counts()
    intermediate_counts()
    order38()
    print('all argument checks passed')
