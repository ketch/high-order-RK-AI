"""Exact (fractions.Fraction) tools for the joining test (part joinbp, RKGen round 3).

Conventions follow the Lean library RKGen: a system is a normalized strictly lower triangular tableau `a`
(list of rows, c = A 1), stages 0-based, stage 0 has node 0; a row r (list of length N) has order j and functional
nu (list of values nu(t^d), d <= j) if r . w(A,C)1 = nu(w(J,t)1) for all words |w| <= j (gL_LinRow).
Words are tuples of 'A'/'C'; w = (Z1, ..., Zk) acts as Z1(Z2(...Zk(v))) (RKShort GTab.word, RK.wpoly).
"""
import itertools
import random
from fractions import Fraction as Fr
from math import factorial

# ---------------------------------------------------------------- polynomials (coefficient lists)


def ptrim(a):
    a = list(a)
    while a and a[-1] == 0:
        a.pop()
    return a


def padd(a, b):
    n = max(len(a), len(b))
    return ptrim([(a[i] if i < len(a) else 0) + (b[i] if i < len(b) else 0) for i in range(n)])


def pscale(c, a):
    return ptrim([c * x for x in a])


def pmul(a, b):
    if not a or not b:
        return []
    r = [0] * (len(a) + len(b) - 1)
    for i, x in enumerate(a):
        for j, y in enumerate(b):
            r[i + j] += x * y
    return ptrim(r)


def pJ(a):  # integral from 0
    return ptrim([Fr(0)] + [Fr(a[i]) / (i + 1) for i in range(len(a))])


def pX(a):
    return ptrim([0] + list(a))


def ang(a):  # integral over [0, 1]
    return sum((a[i] / Fr(i + 1) for i in range(len(a))), Fr(0))


def mono(k):
    return [0] * k + [1]


def one_minus_t_pow(d):
    p = [1]
    for _ in range(d):
        p = pmul(p, [1, -1])
    return p


# ---------------------------------------------------------------- words


def words_upto(j):
    out = [()]
    for L in range(1, j + 1):
        out += list(itertools.product('AC', repeat=L))
    return out


def nodes(a):
    return [sum(a[i][:i], Fr(0)) for i in range(len(a))]


def act(a, w, v):
    """w(A, C) v for the normalized tableau a (C = diag(A 1))."""
    c = nodes(a)
    N = len(a)
    for Z in reversed(w):
        if Z == 'A':
            v = [sum((a[i][k] * v[k] for k in range(i)), Fr(0)) for i in range(N)]
        else:
            v = [c[i] * v[i] for i in range(N)]
    return v


def wpoly(w, f):
    for Z in reversed(w):
        f = pJ(f) if Z == 'A' else pX(f)
    return f


class Cols:
    """Cache of the columns w(A,C)1 and polynomials w(J,t)1 of a tableau."""

    def __init__(self, a):
        self.a = a
        self.N = len(a)
        self.c = nodes(a)
        self.col = {(): [Fr(1)] * self.N}
        self.poly = {(): [Fr(1)]}

    def get(self, w):
        if w not in self.col:
            Z, rest = w[0], w[1:]
            v = self.get(rest)[0]
            if Z == 'A':
                nv = [sum((self.a[i][k] * v[k] for k in range(i)), Fr(0)) for i in range(self.N)]
                np_ = pJ(self.poly[rest])
            else:
                nv = [self.c[i] * v[i] for i in range(self.N)]
                np_ = pX(self.poly[rest])
            self.col[w] = nv
            self.poly[w] = np_
        return self.col[w], self.poly[w]


# ---------------------------------------------------------------- exact linear algebra


def solve(M, rhs):
    """Solve M x = rhs (M: list of rows). Return (particular solution with free variables 0, null basis) or None."""
    m = len(M)
    n = len(M[0]) if m else 0
    R = [list(map(Fr, M[i])) + [Fr(rhs[i])] for i in range(m)]
    piv = []
    row = 0
    for col in range(n):
        p = next((i for i in range(row, m) if R[i][col] != 0), None)
        if p is None:
            continue
        R[row], R[p] = R[p], R[row]
        inv = 1 / R[row][col]
        R[row] = [x * inv for x in R[row]]
        for i in range(m):
            if i != row and R[i][col] != 0:
                f = R[i][col]
                R[i] = [x - f * y for x, y in zip(R[i], R[row])]
        piv.append(col)
        row += 1
        if row == m:
            break
    for i in range(row, m):
        if R[i][n] != 0:
            return None
    x = [Fr(0)] * n
    for i, col in enumerate(piv):
        x[col] = R[i][n]
    null = []
    for f in range(n):
        if f in piv:
            continue
        v = [Fr(0)] * n
        v[f] = Fr(1)
        for i, col in enumerate(piv):
            v[col] = -R[i][f]
        null.append(v)
    return x, null


def rank(M):
    if not M:
        return 0
    res = solve(M, [0] * len(M))
    return len(M[0]) - len(res[1])


def row_system(cols, j, nu):
    """Rows r of order j with functional nu (values nu(t^d), d <= j): (particular, null rows) or None."""
    M, rhs = [], []
    for w in words_upto(j):
        v, p = cols.get(w)
        M.append(v)
        rhs.append(sum((p[d] * nu[d] for d in range(len(p))), Fr(0)))
    return solve(M, rhs)


def all_rows_basis(cols, j):
    """A basis of Lam_j (rows of order j with any functional): coefficient rows and null rows."""
    out = []
    null = None
    for d in range(j + 1):
        res = row_system(cols, j, [Fr(int(i == d)) for i in range(j + 1)])
        assert res is not None, "front A fails"
        out.append(res[0])
        null = res[1]
    return out + null


def frontA(a, j):
    cols = Cols(a)
    return all(row_system(cols, j, [Fr(int(i == d)) for i in range(j + 1)]) is not None for d in range(j + 1))


def unit_columns_in_F(a, j):
    """Stages v with e_v in F_j (= no row of order j is nonzero at v), assuming (a) at j."""
    cols = Cols(a)
    basis = all_rows_basis(cols, j)
    return [v for v in range(len(a)) if all(r[v] == 0 for r in basis)]


def lin(coefs, vecs, n):
    out = [Fr(0)] * n
    for c, v in zip(coefs, vecs):
        if c != 0:
            for i in range(n):
                out[i] += c * v[i]
    return out


# ---------------------------------------------------------------- systems


def add_stage(a, x, nu, j, g, mp):
    """PROOF step 2 / LOWER Lemma 1 (gL_stepTab, gL_stepRow, gL_stepZ): new stage N with node x, order j,
    functional nu; g, mp rows (length N). Returns (new tableau, new row r = z delta_N - m)."""
    N = len(a)
    c = nodes(a)
    m = [mp[i] / (c[i] - x) if mp[i] != 0 else Fr(0) for i in range(N)]
    z = nu[0] + sum(m, Fr(0))
    assert z != 0, "z = 0"
    mA = [sum((m[i] * a[i][k] for i in range(N)), Fr(0)) for k in range(N)]
    newrow = [(g[k] + mA[k]) / z for k in range(N)]
    a2 = [row + [Fr(0)] for row in a] + [newrow + [Fr(0)]]
    assert nodes(a2)[N] == x
    r = [-mi for mi in m] + [z]
    return a2, r


def rnum(i):
    m = 0
    while m * (m + 1) // 2 < i:
        m += 1
    return m


def fronts(K, n):
    return max(0, sum(1 for i in range(1, n + 1) if i + rnum(i) <= n + 1))


def tri(f):
    m = rnum(f)
    return m * (m + 1) // 2 == f


def pipeline(K, mode, rnd, avoid=()):
    """CONSTRUCT Theorem 1 (q = 0, one start stage), with free stages (ORDINARY) at the fronts selected by mode:
    'none', 'tri' (f < K triangular, m' = 0, beta = 1; Lean gL_pipeline_tri), 'all' (every front, generic m';
    Lean gL_pipeline_all). Rows g and the first m' of each layer are found by exact linear algebra (any choice
    is valid for Lemma 1), with random null rows added for genericity."""
    h = K + rnum(K) - 1
    nu = [Fr(rnd.randint(1, 9)) for _ in range(h + 1)]

    def psi(n, d):  # psi_n(t^d) = nu(J^(h-n) t^d)
        k = h - n
        return nu[d + k] * Fr(factorial(d), factorial(d + k))

    a = [[Fr(0)]]
    used = {Fr(0)} | {Fr(x) for x in avoid}

    def newnode():
        while True:
            x = Fr(rnd.randint(-60, 60), rnd.randint(1, 13))
            if x not in used:
                used.add(x)
                return x

    def fnl_of_poly(n, p, deg):  # values of f -> psi_n(p f) on t^0..t^deg
        return [sum((p[k] * psi(n, k + d) for k in range(len(p))), Fr(0)) for d in range(deg + 1)]

    def find_row(j, nuv):
        cols = Cols(a)
        res = row_system(cols, j, nuv)
        assert res is not None, f"no row of order {j}"
        part, null = res
        return lin([Fr(1)] + [Fr(rnd.randint(-3, 3)) for _ in null], [part] + null, len(a))

    for n in range(1, h + 1):
        f = fronts(K, n - 1)
        labels = list(range(f + 1, n + 1))
        xs = {i: newnode() for i in labels}

        def p_(i):
            p = [Fr(1)]
            for u in range(i + 1, n + 1):
                p = pmul(p, [-xs[u], Fr(1)])
            return p

        prev = None
        for i in labels:
            j = min(i, K)
            nuv = fnl_of_poly(n, p_(i), j)
            if prev is None:
                rho = find_row(j - 1, fnl_of_poly(n, p_(i - 1), j - 1))
                mp = [-x for x in rho]
            else:
                mp = [-x for x in prev] + [Fr(0)] * (len(a) - len(prev))
            gfn = [nuv[d + 1] / (d + 1) for d in range(j)]  # (nu J)(t^d) = nu(t^(d+1))/(d+1)
            g = find_row(j - 1, gfn)
            a, prev = add_stage(a, xs[i], nuv, j, g, mp)
        fn = fronts(K, n)
        if fn > f and ((mode == 'tri' and fn < K and tri(fn)) or mode == 'all'):
            x = newnode()
            if mode == 'tri':
                mp, beta = [Fr(0)] * len(a), Fr(1)
                mu = [Fr(0)] * fn
            else:
                basis = all_rows_basis(Cols(a), fn - 1)
                mp = lin([Fr(rnd.randint(-5, 5)) for _ in basis], basis, len(a))
                cols = Cols(a)
                mu = []
                for d in range(fn):  # functional of m' on t^d: pair with a word of polynomial t^d (C^d)
                    v, p = cols.get(('C',) * d)
                    mu.append(sum((mp[i] * v[i] for i in range(len(a))), Fr(0)))
                beta = Fr(rnd.randint(1, 9))
            nuv = [beta]
            for d in range(fn):
                nuv.append(x * nuv[d] - mu[d])
            g = find_row(fn - 1, [nuv[d + 1] / (d + 1) for d in range(fn)])
            a, _ = add_stage(a, x, nuv, fn, g, mp)
    return a


def euler_extrap(k):
    """Euler extrapolation with step sizes 1/m, m = 1..k+1, sharing the first stage: 1 + k(k+1)/2 stages."""
    rows = [{}]
    for m in range(2, k + 2):
        prev = []
        for _ in range(1, m):
            rw = {0: Fr(1, m)}
            rw.update({p: Fr(1, m) for p in prev})
            rows.append(rw)
            prev.append(len(rows) - 1)
    n = len(rows)
    return [[rows[i].get(j, Fr(0)) if j < i else Fr(0) for j in range(n)] for i in range(n)]


def coeff_rows(a, j, rnd, generic=True):
    """Rows B_d (d <= j) of order j with functional lcoeff d (gL_coeffRows), plus the null basis."""
    cols = Cols(a)
    out = []
    null = None
    for d in range(j + 1):
        res = row_system(cols, j, [Fr(int(i == d)) for i in range(j + 1)])
        assert res is not None
        part, null = res
        if generic:
            part = lin([Fr(1)] + [Fr(rnd.randint(-3, 3)) for _ in null], [part] + null, len(a))
        out.append(part)
    return out, null
