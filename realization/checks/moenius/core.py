"""Arithmetic over F_P or Q, stage recorder, rooted-tree conditions, power series test. Written from the text of the preprint only.
A 'form' is a vector of coefficients with respect to the stages k_1,...,k_cap; a polynomial in t with forms as coefficients is an
array (degree+1, cap). y_0 is never stored: Y - y_0 is."""
import sys
sys.dont_write_bytecode = True
import numpy as np
from fractions import Fraction as Fr

PR = 2147483629                                # prime below 2^31 (asserted in test_finite.py)


class Field:
    def __init__(s, exact=False):
        s.exact = exact

    def q(s, n, d=1):
        x = Fr(n) / Fr(d)
        return x if s.exact else x.numerator % PR * pow(x.denominator, -1, PR) % PR

    def inv(s, x):
        return 1 / Fr(x) if s.exact else pow(int(x), -1, PR)

    def red(s, x):
        return x if s.exact else x % PR

    def zeros(s, *shape):
        if s.exact:
            a = np.empty(shape, dtype=object); a.fill(Fr(0)); return a
        return np.zeros(shape, dtype=np.int64)

    def arr(s, rows):
        if s.exact:
            a = np.array(rows, dtype=object); return a
        return np.array(rows, dtype=object).astype(np.int64) if len(rows) else np.zeros((0,), np.int64)

    def dot(s, A, B):
        """matrix product"""
        if s.exact:
            return A.dot(B)
        # through doubles: pieces of 16 and 15 bits, sums of < 2^20 products stay below 2^53
        Ah, Al = (A >> 16).astype(float), (A & 0xffff).astype(float)
        Bh, Bl = (B >> 16).astype(float), (B & 0xffff).astype(float)
        f = lambda M: np.fmod(M, PR).astype(np.int64)
        m = f(Ah @ Bl + Al @ Bh)
        return ((((f(Ah @ Bh) << 16) % PR + m) % PR << 16) % PR + f(Al @ Bl)) % PR

    # ---- scalar polynomials: lists of field elements, lowest degree first
    def pmul(s, f, g):
        h = [s.q(0)] * (len(f) + len(g) - 1)
        for i, a in enumerate(f):
            for j, b in enumerate(g):
                h[i+j] = s.red(h[i+j] + a*b)
        return h

    def from_roots(s, xs):
        f = [s.q(1)]
        for x in xs:
            f = s.pmul(f, [s.red(-x), s.q(1)])
        return f

    def vander(s, xs, n):
        V = [[s.q(1)] * n for _ in xs]
        for r, x in zip(V, xs):
            for i in range(1, n):
                r[i] = s.red(r[i-1] * x)
        return s.arr(V)

    def interp(s, xs):
        """matrix: values at the distinct xs -> coefficients of the interpolant of degree < len(xs)"""
        xs = [s.red(x) for x in xs]
        assert len(set(xs)) == len(xs), "sites must be distinct"
        n, L, M = len(xs), s.from_roots(xs), []
        for x in xs:
            c = [s.q(0)] * n; a = s.q(0)
            for d in range(n, 0, -1):           # L/(t-x)
                a = s.red(a*x + L[d]); c[d-1] = a
            v = s.q(0)
            for d in range(n-1, -1, -1):
                v = s.red(v*x + c[d])
            v = s.inv(v); M.append([s.red(y*v) for y in c])
        return s.arr(M).T.copy()

    # ---- polynomials with vector coefficients (degree+1, width)
    def ev(s, F, xs):
        return s.dot(s.vander(xs, len(F)), F) if len(F) else s.zeros(len(xs), F.shape[1])

    def J(s, F):
        G = s.zeros(len(F)+1, F.shape[1])
        for i in range(len(F)):
            G[i+1] = s.red(F[i] * s.inv(s.q(i+1)))
        return G

    def D(s, F):
        G = s.zeros(max(len(F)-1, 0), F.shape[1])
        for i in range(1, len(F)):
            G[i-1] = s.red(F[i] * s.q(i))
        return G

    def add(s, F, G, sign=1):
        H = s.zeros(max(len(F), len(G)), F.shape[1])
        H[:len(F)] = F
        H[:len(G)] = s.red(H[:len(G)] + sign*G)
        return H

    def divmod(s, F, L):
        """division by the monic scalar polynomial L"""
        n, F = len(L)-1, F.copy()
        assert L[-1] == 1
        if len(F) <= n:
            return s.zeros(0, F.shape[1]), F
        Q = s.zeros(len(F)-n, F.shape[1])
        for i in range(len(F)-1, n-1, -1):
            c = F[i].copy(); Q[i-n] = c
            for j in range(n+1):
                if L[j] != 0:
                    F[i-n+j] = s.red(F[i-n+j] - L[j]*c)
        return Q, F[:n].copy()

    def mulpoly(s, L, F):
        G = s.zeros(len(F)+len(L)-1, F.shape[1])
        for i, a in enumerate(L):
            if a != 0:
                G[i:i+len(F)] = s.red(G[i:i+len(F)] + a*F)
        return G


class Recorder:
    """records field calls; identical rows are merged (as in the preprint's table), raw calls are counted separately"""
    def __init__(s, K, cap):
        s.K, s.cap, s.rows, s.seen, s.raw = K, cap, [], {}, 0

    def call(s, row):
        s.raw += 1
        n = len(s.rows)
        assert not np.any(row[n:] != 0), "refers to a later stage"
        key = tuple(row) if s.K.exact else row.tobytes()
        if key not in s.seen:
            assert n < s.cap
            s.seen[key] = n; s.rows.append(row.copy())
        u = s.K.zeros(s.cap); u[s.seen[key]] = s.K.q(1)
        return u

    def tableau(s, Y):
        n = len(s.rows)
        A = np.array(s.rows)[:, :n]
        assert not np.any(np.triu(A != 0)) and not np.any(Y[:, n:] != 0) and not np.any(Y[0] != 0)
        return A, Y[:, :n]


# ---------------- rooted trees -------------------------------------------------------------------------------
def trees(p):
    """lists by order of (child, rest): t = rest o [child], child >= all children of rest. Index pairs (order, number)."""
    T = {1: [None]}; kids = {(1, 0): ()}
    for n in range(2, p+1):
        T[n] = []
        for m in range(1, n):                   # child has order m, rest has order n-m
            for i in range(len(T[m])):
                for j in range(len(T[n-m])):
                    r = kids[(n-m, j)]
                    if not r or r[0] <= (m, i):
                        kids[(n, len(T[n]))] = ((m, i),) + r
                        T[n].append(((m, i), (n-m, j)))
    return T


A81 = {1: 1, 2: 1, 3: 2, 4: 4, 5: 9, 6: 20, 7: 48, 8: 115, 9: 286, 10: 719, 11: 1842, 12: 4766, 13: 12486, 14: 32973}


def tree_residuals(K, A, b, p, dense=False, shift=None):
    """Number of failing conditions per order 1..p. b: (s,) at the endpoint, or (deg+1, s) with dense=True:
    b(theta) Phi(t) = theta^|t| / gamma(t) coefficientwise."""
    T, Phi, APhi, gam, bad = trees(p), {}, {}, {}, {}
    s = len(A); bb = b if dense else b.reshape(1, s)
    for n in range(1, p+1):
        N = len(T[n]); assert N == A81[n]
        if n == 1:
            X = K.zeros(s, 1); X[:, 0] = K.q(1); g = [K.q(1)]
        else:
            cols, g = [], []
            by = {}
            for idx, (c, r) in enumerate(T[n]):
                by.setdefault((c[0], r[0]), []).append((idx, c[1], r[1]))
            X = K.zeros(s, N); g = [None]*N
            for (m, l), L in by.items():
                ix, ci, ri = (np.array(z) for z in zip(*L))
                X[:, ix] = K.red(APhi[m][:, ci] * Phi[l][:, ri])
                for i, c, r in L:               # gamma(t) = n gamma(child) gamma(rest)/|rest|
                    g[i] = K.red(K.red(K.q(n, l) * gam[m][c]) * gam[l][r])
        Phi[n], gam[n] = X, g
        R = K.dot(bb, X)
        row = n if dense else 0
        if row >= len(bb):
            bad[n] = N; continue
        R[row] = K.red(R[row] - K.arr([K.inv(x) for x in g]))
        bad[n] = int(np.count_nonzero(np.any(R != 0, axis=0)))
        if n < p:
            APhi[n] = K.dot(A, X)
    return bad


# ---------------- power series in h, modulo PR ----------------------------------------------------------------
def smul(a, b):
    n = len(a); r = [0]*n
    for i, x in enumerate(a):
        if x:
            for j in range(n-i):
                r[i+j] = (r[i+j] + x*b[j]) % PR
    return r


def sexp0(a):
    """exp of a series with a[0] = 0"""
    n = len(a); e = [1]+[0]*(n-1)
    for m in range(1, n):
        e[m] = sum(i*a[i]*e[m-i] for i in range(1, m+1)) * pow(m, -1, PR) % PR
    return e


def sinv(a):
    n = len(a); i0 = pow(a[0], -1, PR); r = [i0]+[0]*(n-1)
    for m in range(1, n):
        r[m] = -i0*sum(a[i]*r[m-i] for i in range(1, m+1)) % PR
    return r


def field3(y):
    """a non-polynomial system in dimension 3 with y(0) = (0,0,0):
    y1' = exp(y2) + y3^2, y2' = 1/(1 + y1 + 2 y3) - y1 y2, y3' = 2 + y1 exp(y3) + y2 y3"""
    a, b, c = y; n = len(a)
    f1 = [(x+z) % PR for x, z in zip(sexp0(b), smul(c, c))]
    den = [(x+2*z) % PR for x, z in zip(a, c)]; den[0] = (den[0]+1) % PR
    f2 = [(x-z) % PR for x, z in zip(sinv(den), smul(a, b))]
    f3 = [(x+z) % PR for x, z in zip(smul(a, sexp0(c)), smul(b, c))]; f3[0] = (f3[0]+2) % PR
    return [f1, f2, f3]


def exact3(n):
    """Taylor coefficients y(h), orders < n"""
    y = [[0]*n for _ in range(3)]
    for m in range(1, n):
        f = field3([c[:m] for c in y])
        for i in range(3):
            y[i][m] = f[i][m-1]*pow(m, -1, PR) % PR
    return y


def first_wrong_power(A, B, thetas, order):
    """smallest power of h (<= order) at which y_0 + sum b_i(theta) k_i differs from y(theta h), or None; B: (deg+1, s)"""
    K, n, s = Field(), order+1, len(A)
    k = np.zeros((s, 3*n), dtype=np.int64)
    for i in range(s):
        Y = K.dot(A[i:i+1, :i], k[:i])[0] if i else np.zeros(3*n, dtype=np.int64)
        f = field3([[int(x) for x in Y[j*n:(j+1)*n]] for j in range(3)])
        for j in range(3):
            k[i, j*n+1:(j+1)*n] = f[j][:n-1]
    ex, out = exact3(n), []
    for th in thetas:
        th = K.q(th); y = K.dot(K.ev(B, [th]), k)[0]
        bad = [m for j in range(3) for m in range(n) if (int(y[j*n+m]) - ex[j][m]*pow(th, m, PR)) % PR]
        out.append(min(bad) if bad else None)
    return out
