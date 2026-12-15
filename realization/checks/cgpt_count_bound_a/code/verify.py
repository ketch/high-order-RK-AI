"""Tests that use only (A, b) or (A, B): all rooted trees, and power series in h for a nonlinear system.
Independent of the construction. Arithmetic as set in build.py."""
import random
import numpy as np
import build as F
from build import el, red, inv, zeros, dot, vecmat, matmul

NTREES = [0, 1, 1, 2, 4, 9, 20, 48, 115, 286, 719, 1842, 4766, 12486, 32973]


def trees(pmax):
    """All rooted trees as (order, gamma, parent u, grafted v): t = u with v grafted to the root, v not
    smaller than the last child of u, so that every tree occurs once."""
    L = [(1, 1, None, None)]
    by = {1: [0]}
    for o in range(2, pmax + 1):
        by[o] = []
        for ou in range(1, o):
            for u in by[ou]:
                last = L[u][3]
                for v in by[o - ou]:
                    if last is None or v >= last:
                        g = L[u][1] * L[v][1] * o
                        assert g % ou == 0
                        L.append((o, g // ou, u, v))
                        by[o].append(len(L) - 1)
        assert len(by[o]) == NTREES[o], (o, len(by[o]))
    return L


def tree_columns(A, L):
    """eta(t) for all trees of L: eta(u o v) = eta(u) * (A eta(v)), elementwise."""
    N = A.shape[0]
    eta = zeros(len(L), N)
    Aeta = zeros(len(L), N)
    AT = A.T.copy()
    eta[0] = zeros(N) + el(1)
    pos = 0
    lo = 0
    while lo < len(L):
        o = L[lo][0]
        hi = lo
        while hi < len(L) and L[hi][0] == o:
            hi += 1
        if o > 1:
            us = [L[i][2] for i in range(lo, hi)]
            vs = [L[i][3] for i in range(lo, hi)]
            eta[lo:hi] = red(eta[us] * Aeta[vs])
        if F.MOD:
            # A has entries < 2^31: split to use BLAS-free integer sums safely
            X = eta[lo:hi]
            hiA, loA = AT >> 16, AT & 0xffff
            Y = np.zeros_like(X)
            for s in range(N):              # X @ AT column by column
                Y[:, s] = (((X * hiA[:, s]) % F.P).sum(1) % F.P * 65536
                           + ((X * loA[:, s]) % F.P).sum(1)) % F.P
            Aeta[lo:hi] = Y
        else:
            Aeta[lo:hi] = eta[lo:hi].dot(AT)
        lo = hi
    return eta


def tree_order(A, b, pmax, L=None, ret_counts=False):
    """Largest p <= pmax such that b eta(t) = 1/gamma(t) for all trees of order <= p."""
    if L is None:
        L = trees(pmax)
    L = [t for t in L if t[0] <= pmax]
    eta = tree_columns(A, L)
    bad = {}
    for i, (o, g, _, _) in enumerate(L):
        if red(dot(b, eta[i]) - el(1, g)) != 0:
            bad[o] = bad.get(o, 0) + 1
    p = 0
    while p < pmax and bad.get(p + 1, 0) == 0:
        p += 1
    return (p, bad) if ret_counts else p


def tree_dense_order(A, B, pmax, L=None):
    """Largest m <= pmax with Y = y mod h^(m+1), Y' = sum t^d B_d k, B of shape (n, N)."""
    if L is None:
        L = trees(pmax)
    L = [t for t in L if t[0] <= pmax]
    eta = tree_columns(A, L)
    n = B.shape[0]
    bad = set()
    for i, (o, g, _, _) in enumerate(L):
        if o in bad:
            continue
        if o > n:
            bad.add(o)          # degree too large: Y cannot contain t^o
            continue
        for d in range(n):
            if red(dot(B[d], eta[i]) - (el(o, g) if d == o - 1 else 0)) != 0:
                bad.add(o)
    m = 0
    while m < pmax and m + 1 not in bad:
        m += 1
    return m


# ---- power series: y' = h f(y) in dimension D, truncated after h^L
class Series:
    """f_i(y) = sum_j c_ij exp(l_j(y-y0)) + quadratic_i(y-y0) + cubic term + const: branching of every degree."""

    def __init__(self, dim, L, seed):
        rng = random.Random(seed)
        r = lambda: rng.randrange(1, F.P)
        self.D, self.L = dim, L
        self.l = [[r() for _ in range(dim)] for _ in range(dim)]
        self.c = [[r() for _ in range(dim)] for _ in range(dim)]
        self.q = [(r(), rng.randrange(dim), rng.randrange(dim)) for _ in range(dim)]
        self.k = [(r(), rng.randrange(dim)) for _ in range(dim)]
        self.con = [r() for _ in range(dim)]
        self.invs = [0] + [pow(i, -1, F.P) for i in range(1, L + 2)]

    def mul(self, a, b):
        L = self.L
        out = np.zeros(L + 1, dtype=np.int64)
        for i in range(L + 1):
            if a[i]:
                out[i:] = (out[i:] + int(a[i]) * b[:L + 1 - i]) % F.P
        return out

    def exp(self, a):
        assert a[0] == 0
        L = self.L
        e = np.zeros(L + 1, dtype=np.int64)
        e[0] = 1
        ia = a * np.arange(L + 1) % F.P
        for m in range(1, L + 1):
            e[m] = int((ia[1:m + 1] * e[m - 1::-1][:m] % F.P).sum() % F.P) * self.invs[m] % F.P
        return e

    def f(self, y):
        """y: D x (L+1), the deviation from y0 (y[:,0] = 0)"""
        D = self.D
        E = []
        for j in range(D):
            a = np.zeros(self.L + 1, dtype=np.int64)
            for i in range(D):
                a = (a + self.l[j][i] * y[i]) % F.P
            E.append(self.exp(a))
        out = np.zeros_like(y)
        for i in range(D):
            for j in range(D):
                out[i] = (out[i] + self.c[i][j] * E[j]) % F.P
            c, a, b = self.q[i]
            out[i] = (out[i] + c * self.mul(y[a], y[b])) % F.P
            c, a = self.k[i]
            out[i] = (out[i] + c * self.mul(y[a], self.mul(y[a], y[a]))) % F.P
            out[i, 0] = (out[i, 0] + self.con[i]) % F.P
        return out

    def hf(self, y):
        v = self.f(y)
        r = np.zeros_like(v)
        r[:, 1:] = v[:, :-1]
        return r

    def exact(self):
        """coefficients y_m of h^m t^m: (m+1) y_(m+1) = [h^m] f(y)"""
        y = np.zeros((self.D, self.L + 1), dtype=np.int64)
        for m in range(self.L):
            v = self.f(y)          # correct up to h^m
            y[:, m + 1] = v[:, m] * self.invs[m + 1] % F.P
        return y

    def stages(self, A):
        N = A.shape[0]
        k = np.zeros((N, self.D, self.L + 1), dtype=np.int64)
        U = np.zeros_like(k)
        for s in range(N):
            nz = np.nonzero(A[s])[0]
            assert len(nz) == 0 or nz[-1] < s
            u = np.zeros((self.D, self.L + 1), dtype=np.int64)
            if len(nz):
                u = (A[s, nz][:, None, None] * k[nz] % F.P).sum(0) % F.P
            U[s] = u
            k[s] = self.hf(u)
        return U, k


def first_wrong(d):
    """smallest m with a nonzero coefficient of h^m in d (D x (L+1)), or None"""
    w = np.nonzero(d.any(axis=0))[0]
    return int(w[0]) if len(w) else None


def series_order(A, b, L, dim=3, seed=5, detail=None):
    S = Series(dim, L, seed)
    y = S.exact()
    U, k = S.stages(A)
    y1 = (b[:, None, None] * k % F.P).sum(0) % F.P
    if detail is not None:
        detail.update(S=S, y=y, U=U, k=k)
    w = first_wrong((y1 - y) % F.P)
    return (w - 1) if w is not None else L


def series_dense_order(A, B, L, dim=3, seed=5):
    S = Series(dim, L, seed)
    y = S.exact()
    U, k = S.stages(A)
    n = B.shape[0]
    best = L
    for d in range(max(n, L)):
        ex = np.zeros((dim, L + 1), dtype=np.int64)
        if d + 1 <= L:
            ex[:, d + 1] = y[:, d + 1] * (d + 1) % F.P
        if d < n:
            v = (B[d][:, None, None] * k % F.P).sum(0) % F.P
            ex = (v - ex) % F.P
        w = first_wrong(ex)
        if w is not None:
            best = min(best, w - 1)
    return best


def valuations(A, c, L, dim=3, seed=5):
    """valuations of the stage errors U_s - y(c_s)"""
    S = Series(dim, L, seed)
    y = S.exact()
    U, _ = S.stages(A)
    out = []
    for s in range(A.shape[0]):
        pw, ys = 1, np.zeros_like(y)
        for m in range(L + 1):
            ys[:, m] = y[:, m] * pw % F.P
            pw = pw * int(c[s]) % F.P
        w = first_wrong((U[s] - ys) % F.P)
        out.append(w if w is not None else L + 1)
    return out
