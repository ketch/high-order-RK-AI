"""Check B: own order tests for tableaux modulo a prime P < 2^31.

tree_test(A, b, N, P): for every rooted tree t with |t| <= N, tests b . Phi(t) = 1/gamma(t) (autonomous form,
  Phi(leaf) = 1, Phi([t1..tk]) = prod (A Phi(ti))); returns the number of failing trees of each order 1..N.
series_order(A, b, p, P, seed): y' = f(y) in dimension 3, f = random cubic polynomial plus random multiples of
  1/(1+y1+2y2) and 1/((1+y1+2y2)(1+y3)); compares y0 + sum b_i k_i (k_i = h f(U_i)) with the Taylor series of the
  solution up to h^{p+3}; returns the first power of h where they differ, minus 1 (the observed order).
Trees are generated as multisets of children (canonical: nonincreasing child ids), a different generator from the
ones in realization/nonlinear/build/ and realization/checks/nonlinear/.
"""
import random

import numpy as np


def matvec(A, v, P):
    """A (m x n int64, entries < P < 2^31) times v (n), mod P, exact"""
    lo = v & 0xFFFF
    hi = v >> 16
    return ((A @ lo) % P + ((A @ hi) % P) * 65536 % P) % P


def dot(a, v, P):
    return int(matvec(a[None, :], v, P)[0])


def trees_upto(N):
    """list of (order, children tuple of ids); ids index this list; ordered by order"""
    T = [(1, ())]
    by_order = {1: [0]}
    for n in range(2, N + 1):
        out = []

        def forests(m, maxid, acc):
            if m == 0:
                out.append(tuple(acc))
                return
            for tid in range(min(maxid, len(T) - 1), -1, -1):
                o = T[tid][0]
                if o <= m:
                    acc.append(tid)
                    forests(m - o, tid, acc)
                    acc.pop()
        forests(n - 1, len(T) - 1, [])
        by_order[n] = []
        for ch in out:
            by_order[n].append(len(T))
            T.append((n, ch))
    return T, by_order


def tree_test(A, b, N, P):
    s = len(b)
    A = np.array(A, dtype=np.int64) % P
    b = np.array(b, dtype=np.int64) % P
    T, by_order = trees_upto(N)
    counts = {n: len(by_order[n]) for n in by_order}
    known = [1, 1, 2, 4, 9, 20, 48, 115, 286, 719, 1842, 4766, 12486, 32973, 87811]
    assert [counts[n] for n in range(1, N + 1)] == known[:N], "tree counts"
    AV = {}
    gam = {}
    fails = [0] * N
    for tid, (n, ch) in enumerate(T):
        phi = np.ones(s, dtype=np.int64)
        g = n
        for c in ch:
            phi = phi * AV[c] % P
            g = g * gam[c]
        gam[tid] = g
        val = dot(b, phi, P) * (g % P) % P
        if val != 1:
            fails[n - 1] += 1
        if n < N:
            AV[tid] = matvec(A, phi, P)
    return fails


# --------------------------------------------------------------------------------------------------- series test
def smul(a, b, N, P):
    out = [0] * N
    for i, x in enumerate(a[:N]):
        if x:
            for j in range(N - i):
                out[i + j] = (out[i + j] + x * b[j]) % P
    return out


def sinv(a, N, P):
    i0 = pow(a[0], -1, P)
    c = [0] * N
    c[0] = i0
    for k in range(1, N):
        s = 0
        for j in range(1, k + 1):
            s += a[j] * c[k - j]
        c[k] = (-s) * i0 % P
    return c


class System:
    def __init__(self, P, seed):
        rnd = random.Random(seed)
        self.P = P
        self.y0 = [rnd.randrange(P) for _ in range(3)]
        self.mons = [()] + [(i,) for i in range(3)] + [(i, j) for i in range(3) for j in range(i, 3)] + \
            [(i, j, k) for i in range(3) for j in range(i, 3) for k in range(j, 3)]
        self.C = [[rnd.randrange(P) for _ in range(len(self.mons) + 2)] for _ in range(3)]

    def f(self, y, N):
        P = self.P
        vals = []
        cache = {(): [1] + [0] * (N - 1)}
        for m in self.mons:
            if m not in cache:
                cache[m] = smul(cache[m[:-1]], y[m[-1]], N, P)
            vals.append(cache[m])
        u = [(a + 2 * b) % P for a, b in zip(y[0], y[1])]
        u[0] = (u[0] + 1) % P
        v = list(y[2])
        v[0] = (v[0] + 1) % P
        iu = sinv(u, N, P)
        vals.append(iu)
        vals.append(smul(iu, sinv(v, N, P), N, P))
        out = []
        for i in range(3):
            o = [0] * N
            for cf, vv in zip(self.C[i], vals):
                for d in range(N):
                    o[d] = (o[d] + cf * vv[d]) % P
            out.append(o)
        return out

    def exact(self, N):
        P = self.P
        z = [[self.y0[i]] + [0] * (N - 1) for i in range(3)]
        for m in range(N - 1):
            fz = self.f(z, N)
            for i in range(3):
                z[i][m + 1] = fz[i][m] * pow(m + 1, -1, P) % P
        return z


def series_order(A, b, p, P, seed):
    N = p + 3
    sysm = System(P, seed)
    s = len(b)
    A = np.array(A, dtype=np.int64) % P
    kmat = np.zeros((s, 3 * N), dtype=np.int64)
    for i in range(s):
        comb = matvec(kmat[:i].T.copy(), A[i, :i].copy(), P) if i else np.zeros(3 * N, dtype=np.int64)
        U = [[int(x) for x in comb[j * N:(j + 1) * N]] for j in range(3)]
        for j in range(3):
            U[j][0] = (U[j][0] + sysm.y0[j]) % P
        fu = sysm.f(U, N)
        for j in range(3):
            kmat[i, j * N + 1:(j + 1) * N] = fu[j][:N - 1]                 # k = h f(U)
    y1 = matvec(kmat.T.copy(), np.array(b, dtype=np.int64) % P, P)
    ex = sysm.exact(N)
    for m in range(N):
        for j in range(3):
            got = (int(y1[j * N + m]) + (sysm.y0[j] if m == 0 else 0)) % P
            if got != ex[j][m]:
                return m - 1
    return N - 1          # no difference up to h^{p+2}
