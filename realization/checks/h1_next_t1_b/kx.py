"""kx.py: exact closure model (check B of h1_next and h1_t1), written from the definitions only.

No code from h1_next, h1_t1, check A or the earlier check B's xclos.py is used.

Polynomials: lists of Fractions, index = power of t (index 0 = constant term, always 0 here).
W1 = Q_1(W) = W + JW + tW, with an RREF basis B (pivot columns piv); a functional on W1 is the vector of its values
on B.  R f = f|W, S f = f(J.)|W, T f = f(t.)|W are x-by-m matrices (rows = coordinates of w_i, Jw_i, tw_i).
A stage functional at the node c with history g in a space V: f in E_c (T f = c R f), S f = R g, g in V and
g in G_c ((S + T - c R) g = 0).  For z = (f, y), g = sum y_j V_j: M(c) z = 0 with M(c) = M0 - c M1.

All nodes: special nodes are roots of D = gcd of two random compressed determinants det(P M(c) Q) (every c at which
the rank drops is a root of every r x r minor, hence of these determinants, by Cauchy-Binet); each irreducible factor
F of D is treated in Q[c]/(F) by the Kronecker form (the kernel over Q of z -> M0 Z - M1 Z C_F, C_F the matrix of
multiplication by the root), whose f-columns span over Q-bar the sum of the f-parts of the kernels at the conjugate
roots.  Generic part: kernels at r + 3 random rational points of generic rank (r = generic rank).
"""
from fractions import Fraction as Fr
import random
import sympy as sp

Z0 = Fr(0)

# ------------------------------------------------------------------ linear algebra over Q
def rref(rows, ncols):
    M = [list(r) for r in rows]
    piv = []
    r = 0
    for c in range(ncols):
        if r == len(M):
            break
        p = None
        for i in range(r, len(M)):
            if M[i][c] != 0:
                p = i
                break
        if p is None:
            continue
        M[r], M[p] = M[p], M[r]
        inv = 1 / M[r][c]
        M[r] = [v * inv for v in M[r]]
        Mr = M[r]
        for i in range(len(M)):
            if i != r:
                f = M[i][c]
                if f != 0:
                    M[i] = [a - f * b for a, b in zip(M[i], Mr)]
        piv.append(c)
        r += 1
    return M[:r], piv


def nullspace(rows, ncols):
    R, piv = rref(rows, ncols)
    ps = set(piv)
    out = []
    for fcol in range(ncols):
        if fcol in ps:
            continue
        z = [Z0] * ncols
        z[fcol] = Fr(1)
        for i, pc in enumerate(piv):
            z[pc] = -R[i][fcol]
        out.append(z)
    return out


def rank(rows, ncols):
    return len(rref(rows, ncols)[0])


def det(M):
    M = [list(r) for r in M]
    n = len(M)
    d = Fr(1)
    for c in range(n):
        p = None
        for i in range(c, n):
            if M[i][c] != 0:
                p = i
                break
        if p is None:
            return Z0
        if p != c:
            M[c], M[p] = M[p], M[c]
            d = -d
        d *= M[c][c]
        inv = 1 / M[c][c]
        for i in range(c + 1, n):
            f = M[i][c] * inv
            if f != 0:
                M[i] = [a - f * b for a, b in zip(M[i], M[c])]
    return d


def dot(a, b):
    s = Z0
    for x, y in zip(a, b):
        if x != 0 and y != 0:
            s += x * y
    return s


def matvec(A, v):
    return [dot(r, v) for r in A]


def span(vecs, n):
    """RREF basis of the span"""
    return rref(vecs, n)[0]


def contains(basis, vecs, n):
    """is every v in vecs in span(basis)?"""
    r0 = rank(basis, n)
    return rank(list(basis) + list(vecs), n) == r0


def intersect(A, B, n):
    """basis of span(A) cap span(B)"""
    if not A or not B:
        return []
    # solve sum a_i A_i = sum b_j B_j
    cols = [list(v) for v in A] + [[-x for x in v] for v in B]
    rows = [[cols[k][i] for k in range(len(cols))] for i in range(n)]
    N = nullspace(rows, len(cols))
    out = [[sum((z[k] * A[k][i] for k in range(len(A))), Z0) for i in range(n)] for z in N]
    return span(out, n)


# ------------------------------------------------------------------ polynomials
def pad(p, L):
    return list(p) + [Z0] * (L - len(p))


def J(p):
    q = [Z0] * (len(p) + 1)
    for i, a in enumerate(p):
        if a != 0:
            q[i + 1] = a / (i + 1)
    return q


def tmul(p):
    return [Z0] + list(p)


def Dp(p):
    return [(i + 1) * p[i + 1] for i in range(len(p) - 1)] + [Z0]


def deg(p):
    for i in range(len(p) - 1, -1, -1):
        if p[i] != 0:
            return i
    return -1


def ordp(p):
    for i, a in enumerate(p):
        if a != 0:
            return i
    return None


def from_rows(rows):
    """input format of the notes: row = coefficients of t^1..t^d"""
    return [[Z0] + [Fr(a) for a in r] for r in rows]


def Q1(Wp):
    """basis (RREF) of Q_1(span Wp) = W + JW + tW"""
    L = max(len(p) for p in Wp) + 1
    vecs = [pad(p, L) for p in Wp] + [pad(J(p), L) for p in Wp] + [pad(tmul(p), L) for p in Wp]
    return span(vecs, L)


def has_monomial(Wp):
    """does span(Wp) contain some t^a ?"""
    L = max(len(p) for p in Wp)
    B = span([pad(p, L) for p in Wp], L)
    for a in range(L):
        e = [Z0] * L
        e[a] = Fr(1)
        if contains(B, [e], L):
            return True
    return False


# ------------------------------------------------------------------ the model
class Space:
    def __init__(self, Wp):
        L = max(len(p) for p in Wp) + 2
        self.L = L
        Wb = span([pad(p, L) for p in Wp], L)
        self.W = [r for r in Wb]
        self.x = len(self.W)
        B, piv = rref([pad(J(p), L)[:L] for p in self.W] + [pad(tmul(p), L)[:L] for p in self.W] + self.W, L)
        self.B, self.piv = B, piv
        self.m = len(B)
        self.b = self.m - self.x
        self.Rm = [self.coords(w) for w in self.W]
        self.Sm = [self.coords(pad(J(w), L)[:L]) for w in self.W]
        self.Tm = [self.coords(pad(tmul(w), L)[:L]) for w in self.W]
        self.STm = [[a + c for a, c in zip(s, t)] for s, t in zip(self.Sm, self.Tm)]

    def coords(self, p):
        p = pad(p, self.L)[:self.L]
        c = [p[j] for j in self.piv]
        # reconstruct and verify membership in W1 (fail fast)
        rec = [Z0] * self.L
        for ci, bi in zip(c, self.B):
            if ci != 0:
                rec = [r + ci * v for r, v in zip(rec, bi)]
        assert rec == p, 'polynomial not in W1'
        return c

    def ev(self, f, p):
        return dot(self.coords(p), f)

    def R(self, f):
        return matvec(self.Rm, f)

    def S(self, f):
        return matvec(self.Sm, f)

    def T(self, f):
        return matvec(self.Tm, f)

    # stage system --------------------------------------------------------------
    def system(self, V):
        """M0, M1 with M(c) = M0 - c M1 acting on z = (f, y)"""
        m, s = self.m, len(V)
        RV = [[dot(r, v) for v in V] for r in self.Rm]
        STV = [[dot(r, v) for v in V] for r in self.STm]
        zs, zm = [Z0] * s, [Z0] * m
        M0 = [list(self.Tm[i]) + zs for i in range(self.x)]
        M0 += [list(self.Sm[i]) + [-a for a in RV[i]] for i in range(self.x)]
        M0 += [zm + list(STV[i]) for i in range(self.x)]
        M1 = [list(self.Rm[i]) + zs for i in range(self.x)]
        M1 += [zm + zs for i in range(self.x)]
        M1 += [zm + list(RV[i]) for i in range(self.x)]
        return M0, M1

    @staticmethod
    def Mc(M0, M1, c):
        return [[a - c * b for a, b in zip(r0, r1)] for r0, r1 in zip(M0, M1)]

    def stage_at(self, V, c, M0M1=None):
        """basis of {f : f stage functional at the rational node c with history in span V} (f-parts of ker M(c))"""
        M0, M1 = M0M1 or self.system(V)
        N = nullspace(self.Mc(M0, M1, c), self.m + len(V))
        return span([z[:self.m] for z in N], self.m)

    def special(self, V, rng, M0M1=None):
        """(generic rank r, list of irreducible factors (sympy Poly) of D, M0, M1)"""
        M0, M1 = M0M1 or self.system(V)
        nr, nc = len(M0), self.m + len(V)
        pts = [Fr(rng.randint(-10**6, 10**6), rng.randint(1, 10**6)) for _ in range(3)]
        r = max(rank(self.Mc(M0, M1, c), nc) for c in pts)
        if r == 0:
            return r, [], M0, M1
        cs = sp.Symbol('c')
        Ds = []
        tries = 0
        while len(Ds) < 2:
            tries += 1
            assert tries < 12, 'compressed determinants vanish identically'
            P = [[Fr(rng.randint(-9, 9)) for _ in range(nr)] for _ in range(r)]
            Qm = [[Fr(rng.randint(-9, 9)) for _ in range(r)] for _ in range(nc)]
            A0 = [[dot(P[i], [M0[k][j] for k in range(nr)]) for j in range(nc)] for i in range(r)]
            A1 = [[dot(P[i], [M1[k][j] for k in range(nr)]) for j in range(nc)] for i in range(r)]
            B0 = [[dot(A0[i], [Qm[k][j] for k in range(nc)]) for j in range(r)] for i in range(r)]
            B1 = [[dot(A1[i], [Qm[k][j] for k in range(nc)]) for j in range(r)] for i in range(r)]
            xs = list(range(r + 1))
            ys = [det([[a - c * b for a, b in zip(r0, r1)] for r0, r1 in zip(B0, B1)]) for c in xs]
            if all(y == 0 for y in ys):
                continue
            poly = sp.interpolate([(sp.Integer(xv), sp.Rational(yv.numerator, yv.denominator)) for xv, yv in zip(xs, ys)], cs)
            Ds.append(sp.Poly(poly, cs, domain='QQ'))
        D = sp.gcd(Ds[0], Ds[1])
        facs = [] if D.degree() <= 0 else [f for f, e in sp.factor_list(D)[1]]
        return r, facs, M0, M1

    def kron_kernel_f(self, M0, M1, F):
        """f-columns (rational) of the kernel of M(theta), theta a root of the irreducible F (degree k >= 1)"""
        a = [Fr(int(sp.Rational(v).p), int(sp.Rational(v).q)) for v in reversed(sp.Poly(F).monic().all_coeffs())]
        k = len(a) - 1  # a[0..k-1] coefficients, a[k] = 1
        nr, nc = len(M0), len(M0[0])
        big = []
        for j in range(k):
            for i in range(nr):
                row = [Z0] * (nc * k)
                for col in range(nc):
                    row[j * nc + col] += M0[i][col]
                    if j >= 1:
                        row[(j - 1) * nc + col] -= M1[i][col]
                    row[(k - 1) * nc + col] += a[j] * M1[i][col]
                big.append(row)
        N = nullspace(big, nc * k)
        assert len(N) % k == 0, 'Kronecker kernel dimension not a multiple of the degree'
        cols = [z[j * nc: j * nc + self.m] for z in N for j in range(k)]
        return span(cols, self.m), len(N) // k

    def step(self, V, rng):
        """next level: span(V) + all stage functionals (all nodes in Q-bar) with history in V.
        Returns (basis, info) with info = list of (node description, number of new directions)"""
        Vb = span(V, self.m)
        r, facs, M0, M1 = self.special(Vb, rng)
        new = list(Vb)
        info = []
        nc = self.m + len(Vb)
        # generic part
        got = 0
        for _ in range(r + 3):
            while True:
                c = Fr(rng.randint(-10**6, 10**6), rng.randint(1, 10**6))
                if rank(self.Mc(M0, M1, c), nc) == r:
                    break
            Fs = self.stage_at(Vb, c, (M0, M1))
            before = rank(new, self.m)
            new = span(new + Fs, self.m)
            got += len(new) - before
        if got:
            info.append(('generic', got))
        for F in facs:
            before = len(new)
            if sp.Poly(F).degree() == 1:
                c0 = sp.solve(F.as_expr(), sp.Symbol('c'))[0]
                c0 = Fr(int(c0.p), int(c0.q))
                Fs = self.stage_at(Vb, c0, (M0, M1))
                desc = str(c0)
            else:
                Fs, _ = self.kron_kernel_f(M0, M1, F)
                desc = str(F.as_expr())
            new = span(new + Fs, self.m)
            info.append((desc, len(new) - before))
        return new, info

    def closure(self, rng, maxlev=50):
        V = []
        dims, infos = [], []
        for _ in range(maxlev):
            Vn, info = self.step(V, rng)
            if len(Vn) == len(V):
                break
            V = Vn
            dims.append(len(V))
            infos.append(info)
        return dims, V, infos

    # helpers for kills ------------------------------------------------------------
    def kernel_W(self, fs):
        """polys of W on which all functionals fs vanish"""
        if not fs:
            return list(self.W)
        A = [[dot(self.Rm[i], f) for i in range(self.x)] for f in fs]  # f(w_i)
        N = nullspace(A, self.x)
        out = []
        for z in N:
            p = [Z0] * self.L
            for zi, w in zip(z, self.W):
                if zi != 0:
                    p = [a + zi * b for a, b in zip(p, w)]
            out.append(p)
        return span(out, self.L)

    def Rrank(self, fs):
        return rank([self.R(f) for f in fs], self.x) if fs else 0


def gap_of(Up):
    """(dim U, dim Q_1(U) - dim U)"""
    if not Up:
        return 0, 0
    L = max(len(p) for p in Up) + 1
    x = rank([pad(p, L) for p in Up], L)
    return x, len(Q1(Up)) - x


def is_killable(Wp, rng):
    S = Space(Wp)
    dims, V, infos = S.closure(rng)
    return (dims[-1] if dims else 0) == S.m, dims, S
