"""The environment of env.py over Q (python-flint), for lifting move sequences found modulo P.

Same moves (chain(y, m, H, Lc)); random choices are small integers; special nodes are the rational roots of
the rank-drop polynomial of X_m(y) (gcd of two random projections). verify() checks admissibility over Q from
(A, C, eta) alone.
"""
import random
from flint import fmpq, fmpq_mat, fmpq_poly
import nf

NFMODE = False   # True after an extension to a number field (nf.MOD); then generic elimination is used

Z = fmpq(0)
O = fmpq(1)


def mat(rows, ncols):
    return fmpq_mat(len(rows), ncols, [x for r in rows for x in r]) if rows else fmpq_mat(0, ncols)


def rref_rows(rows, ncols):
    if not rows:
        return [], []
    if NFMODE:
        return nf.rref_generic(rows, ncols)
    M = mat(rows, ncols)
    R, r = M.rref()
    out, piv = [], []
    for i in range(r):
        row = [R[i, j] for j in range(ncols)]
        out.append(row)
        piv.append(next(j for j in range(ncols) if row[j] != 0))
    return out, piv


def rank_rows(rows, ncols):
    if NFMODE:
        return len(nf.rref_generic(rows, ncols)[1]) if rows else 0
    return mat(rows, ncols).rank() if rows else 0


def nullspace(rows, ncols):
    R, piv = rref_rows(rows, ncols)
    ps = set(piv)
    out = []
    for f in range(ncols):
        if f in ps:
            continue
        v = [Z] * ncols
        v[f] = O
        for row, p in zip(R, piv):
            v[p] = -row[f]
        out.append(v)
    return out


def solve(Arows, b, ncols):
    """one x with Arows x = b, or None"""
    aug = [list(r) + [bi] for r, bi in zip(Arows, b)]
    R, piv = rref_rows(aug, ncols + 1)
    x = [Z] * ncols
    for row, p in zip(R, piv):
        if p == ncols:
            return None
        x[p] = row[ncols]
    return x


def Jpoly(u, L):
    out = [Z] * L
    for i, a in enumerate(u):
        out[i + 1] = a / (i + 1)
    return out


def Tpoly(u, y, L):
    out = [Z] * L
    for i, a in enumerate(u):
        out[i + 1] += a
        out[i] -= y * a
    return out


def dot(a, b):
    s = Z
    for x, y in zip(a, b):
        if x != 0 and y != 0:
            s += x * y
    return s


def fact(n):
    f = 1
    for i in range(2, n + 1):
        f *= i
    return f


def compJ(psi, a, L):
    return [psi[j + a] * fmpq(fact(j), fact(j + a)) for j in range(L)]


class QState:
    def __init__(self, k, seed=0, coef=30):
        self.k = k
        self.rnd = random.Random(seed)
        self.coef = coef
        self.c = [Z]
        self.h = [k]
        self.NU = [[O] + [Z] * k]
        self.R = [[O]]
        self.A = [[Z]]
        self.eta = [O]
        self.log = []

    @property
    def n(self):
        return len(self.c)

    def ri(self):
        return fmpq(self.rnd.randint(-self.coef, self.coef))

    def idx(self, j):
        return [s for s in range(self.n) if self.h[s] >= j]

    def U(self, j):
        return nullspace([self.NU[s][:j + 1] for s in self.idx(j)], j + 1)

    def Uy(self, y, j):
        Sy = [s for s in range(self.n) if self.c[s] == y]
        if not Sy:
            return self.U(j)
        ix = self.idx(j)
        G = [[self.R[s][t] if t < len(self.R[s]) else Z for s in ix] for t in Sy]  # rows: stages in Sy
        B = nullspace(G, len(ix))
        F = [[sum((b[a] * self.NU[s][i] for a, s in enumerate(ix)), Z) for i in range(j + 1)] for b in B]
        return nullspace(F, j + 1)

    def done(self):
        return len(self.U(self.k)) == 0

    def chain_rows(self, y, m, H, fresh=False):
        D = H + m - 1
        L = D + 1
        rows = []
        for u in self.U(H - 1):
            v = u
            for _ in range(m):
                v = Jpoly(v, len(v) + 1)
            rows.append(v + [Z] * (L - len(v)))
        for i in range(1, m + 1):
            j = H + i - 2
            for u in (self.U(j) if fresh else self.Uy(y, j)):
                v = Tpoly(u, y, len(u) + 1)
                for _ in range(m - i):
                    v = Jpoly(v, len(v) + 1)
                rows.append(v + [Z] * (L - len(v)))
        return rows

    def useful(self, nu, j):
        return any(dot(u, nu[:j + 1]) != 0 for u in self.U(j))

    def to_nf(self):
        """convert all data to elements of the number field nf.MOD (in place)"""
        t = nf.to_nf
        self.c = [t(x) for x in self.c]
        self.NU = [[t(x) for x in r] for r in self.NU]
        self.R = [[t(x) for x in r] for r in self.R]
        self.A = [[t(x) for x in r] for r in self.A]
        self.eta = [t(x) for x in self.eta]

    def copy(self):
        import copy
        T = QState.__new__(QState)
        T.k, T.coef, T.rnd = self.k, self.coef, copy.deepcopy(self.rnd)
        T.c, T.h = list(self.c), list(self.h)
        T.NU = [list(r) for r in self.NU]
        T.R = [list(r) for r in self.R]
        T.A = [list(r) for r in self.A]
        T.eta = list(self.eta)
        T.log = list(self.log)
        return T

    def special_nodes_nf(self, m, H):
        """special nodes in the current number field K: roots in K of the rank-drop locus (degree 1 only)"""
        L = H + m
        X0 = self.chain_rows(Z, m, H, fresh=True)
        X1 = self.chain_rows(O, m, H, fresh=True)
        D1 = [[b - a for a, b in zip(r0, r1)] for r0, r1 in zip(X0, X1)]
        yr = fmpq(self.rnd.randint(10**6, 10**7))
        r0 = rank_rows([[a + yr * d for a, d in zip(p, q)] for p, q in zip(X0, D1)], L)
        polys = []
        for _ in range(2):
            Lm = [[fmpq(self.rnd.randint(-5, 5)) for _ in range(len(X0))] for _ in range(r0)]
            Rm = [[fmpq(self.rnd.randint(-5, 5)) for _ in range(r0)] for _ in range(L)]
            def proj(X):
                LX = [[sum((Lm[a][i] * X[i][j] for i in range(len(X)) if X[i][j] != 0), Z) for j in range(L)] for a in range(r0)]
                return [[sum((LX[a][j] * Rm[j][b] for j in range(L)), Z) for b in range(r0)] for a in range(r0)]
            M0, M1 = proj(X0), proj(D1)
            xs = [fmpq(x) for x in range(r0 + 1)]
            ys = [nf.det_generic([[nf.to_nf(a + x * b) for a, b in zip(p, q)] for p, q in zip(M0, M1)]) for x in xs]
            polys.append(nf.interpolate([nf.to_nf(x) for x in xs], ys))
        g = nf.pgcd(polys[0], polys[1])
        for c0 in self.c:
            while len(g) > 1 and nf.peval(g, c0) == 0:
                g = nf.pdiv_lin(g, c0)
        self.last_special_poly_nf = g
        if len(g) != 2:
            return []
        y = -g[0] * g[1].inv()
        Xy = [[a + y * d for a, d in zip(p, q)] for p, q in zip(X0, D1)]
        return [y] if rank_rows(Xy, L) < r0 else []

    def special_nodes(self, m, H):
        if NFMODE:
            return self.special_nodes_nf(m, H)
        L = H + m
        X0 = self.chain_rows(Z, m, H, fresh=True)
        X1 = self.chain_rows(O, m, H, fresh=True)
        if not X0:
            return []
        D1 = [[b - a for a, b in zip(r0, r1)] for r0, r1 in zip(X0, X1)]
        yr = fmpq(self.rnd.randint(10**6, 10**7))
        Xr = [[a + yr * d for a, d in zip(r0, r1)] for r0, r1 in zip(X0, D1)]
        r0 = rank_rows(Xr, L)
        if r0 == 0:
            return []
        polys = []
        for _ in range(2):
            Lm = [[fmpq(self.rnd.randint(-5, 5)) for _ in range(len(X0))] for _ in range(r0)]
            Rm = [[fmpq(self.rnd.randint(-5, 5)) for _ in range(r0)] for _ in range(L)]
            M0 = mat(Lm, len(X0)) * mat(X0, L) * mat(Rm, r0)
            M1 = mat(Lm, len(X0)) * mat(D1, L) * mat(Rm, r0)
            xs = list(range(r0 + 1))
            ys = [(M0 + x * M1).det() for x in xs]
            # Lagrange interpolation
            f = fmpq_poly([0])
            for i, xi in enumerate(xs):
                term = fmpq_poly([ys[i]])
                for j, xj in enumerate(xs):
                    if j != i:
                        term = term * fmpq_poly([-xj, 1]) / (xi - xj)
                f = f + term
            polys.append(f)
        g = polys[0].gcd(polys[1])
        self.last_special_poly = g
        out = []
        for fac, e in g.factor()[1]:
            if fac.degree() == 1:
                cf = fac.coeffs()
                y = -cf[0] / cf[1]
                if y == 0 or y in self.c:
                    continue
                Xy = [[a + y * d for a, d in zip(r0_, r1)] for r0_, r1 in zip(X0, D1)]
                if rank_rows(Xy, L) < r0:
                    out.append(y)
        return out

    def chain(self, y, m, H, Lc=0):
        k = self.k
        rows = self.chain_rows(y, m, H)
        if Lc > 0 and m == 1:
            rows += [u + [Z] * (H + 1 - len(u)) for u in self.U(Lc - 1)]
        V = nullspace(rows, H + m)
        if not V:
            return False
        psi = [Z] * (H + m)
        for v in V:
            a = self.ri()
            psi = [p + a * x for p, x in zip(psi, v)]
        for i in range(1, m + 1):
            Hi = H + i - 1
            nu = compJ(psi, m - i, Hi + 1)
            if not self.useful(nu, Hi):
                return False
            if not self.add_stage(y, Hi, nu, extend=(i == m)):
                raise RuntimeError("Lemma A failed inside a chain over Q")
        self.log.append((y, m, H, Lc))
        return True

    def _extend(self, y, h, nu):
        L = h + 2
        rows = [x + [Z] for x in self.chain_rows(y, 1, h + 1)]
        for u in self.U(h):
            rows.append(list(u) + [Z] * (L - len(u)) + [-dot(u, nu)])
        N = nullspace(rows, L + 1)
        if not N or all(v[L] == 0 for v in N):
            return None
        while True:
            v = [Z] * (L + 1)
            for w in N:
                a = self.ri()
                v = [p + a * x for p, x in zip(v, w)]
            if v[L] != 0:
                break
        return [x / v[L] for x in v[:L]]

    def add_stage(self, y, H, nu, extend=True):
        k = self.k
        nu = list(nu[:H + 1])
        if extend:
            while H < k:
                nxt = self._extend(y, H, nu)
                if nxt is None:
                    break
                nu, H = nxt, H + 1
        ix = self.idx(H - 1)
        tg = [nu[j + 1] - y * nu[j] for j in range(H)]
        ta = [nu[j + 1] / (j + 1) for j in range(H)]
        F = [[self.NU[s][j] for s in ix] for j in range(H)]
        Sy = [s for s in range(self.n) if self.c[s] == y]
        G = [[self.R[s][t] if t < len(self.R[s]) else Z for s in ix] for t in Sy]
        bs = solve(F + G, tg + [Z] * len(Sy), len(ix))
        ba = solve(F, ta, len(ix))
        if bs is None or ba is None:
            return False
        n = self.n
        Rf = [r + [Z] * (n - len(r)) for r in self.R]
        sigma = [sum((bs[a] * Rf[s][i] for a, s in enumerate(ix)), Z) for i in range(n)]
        alpha = [sum((ba[a] * Rf[s][i] for a, s in enumerate(ix)), Z) for i in range(n)]
        row = [Z] * (n + 1)
        for i in range(n):
            if self.c[i] == y:
                if sigma[i] != 0:
                    return False
            else:
                row[i] = sigma[i] / (self.c[i] - y)
        row[n] = O
        arow = list(alpha)
        for i in range(n):
            if row[i] != 0:
                arow = [a - row[i] * x for a, x in zip(arow, self.A[i])]
        for r in self.A:
            r.append(Z)
        self.A.append(arow + [Z])
        self.eta.append(nu[0] - dot(row[:n], self.eta))
        self.R.append(row)
        self.NU.append(nu + [Z] * (k + 1 - len(nu)))
        self.c.append(y)
        self.h.append(H)
        return True


def verify(S):
    k, n = S.k, S.n
    L = k + 1
    cur = [list(S.eta) + [O] + [Z] * k]
    basis = cur
    for _ in range(k):
        new = []
        for v in cur:
            col, pol = v[:n], v[n:]
            a = [dot(S.A[i], col) for i in range(n)] + Jpoly(pol[:L - 1], L)
            t = [S.c[i] * col[i] for i in range(n)] + Tpoly(pol[:L - 1], Z, L)
            new += [a, t]
        R, piv = rref_rows(basis + new, n + L)
        basis = R
        cur = R
    dimE = rank_rows([r[:n] for r in basis], n)
    adm = rank_rows(basis, n + L) == dimE and rank_rows([r[n:] for r in basis], L) == L
    aeta = all(dot(S.A[i], S.eta) == S.c[i] * S.eta[i] for i in range(n))
    return dimE, adm, aeta
