"""Exact linear algebra over F_P (numpy int64, P < 2^31) or over Q (object arrays of Fraction). Own code of the checker."""
import random
from fractions import Fraction
import numpy as np

class Field:
    def __init__(s, P, seed=1):
        s.P = P; s.rng = random.Random(seed)            # P = 0: rationals
        assert P == 0 or (P > 10**9 and P < 2**31)
    def num(s, a, b=1):
        if s.P == 0: return Fraction(a) / Fraction(b)
        a = Fraction(a) / Fraction(b)
        assert a.denominator % s.P
        return a.numerator * pow(a.denominator, -1, s.P) % s.P
    def inv(s, a):
        assert a != 0
        return 1 / Fraction(a) if s.P == 0 else pow(int(a), -1, s.P)
    def zeros(s, *sh):
        if s.P: return np.zeros(sh, dtype=np.int64)
        z = np.empty(sh, dtype=object); z.fill(Fraction(0)); return z
    def arr(s, L):
        L = list(L)
        return np.array([int(x) for x in L], dtype=np.int64) if s.P else np.array([Fraction(x) for x in L] + [None], dtype=object)[:-1]
    def red(s, X): return X % s.P if s.P else X
    def rnd(s):
        if s.P: return s.rng.randrange(1, s.P)
        return Fraction(s.rng.choice([-1, 1]) * s.rng.randint(1, 40), s.rng.randint(1, 3))
    def rvec(s, n): return s.arr([s.rnd() for _ in range(n)])
    def dot(s, X, Y):
        """matrix/vector product; X and Y reduced"""
        if s.P == 0:
            if X.shape[-1] == 0:
                return s.zeros(*(X.shape[:-1] + Y.shape[1:])) if X.ndim + Y.ndim > 2 else Fraction(0)
            return X.dot(Y)
        P = s.P; lo = Y & 0xffff; hi = Y >> 16           # split to avoid overflow: X<2^31, lo<2^16, sums up to 2^16 terms
        assert X.shape[-1] < 2**15
        return (((X @ hi) % P) * 65536 + (X @ lo)) % P
    def rref(s, M):
        M = M.copy(); r = 0; piv = []
        for c in range(M.shape[1]):
            if r == M.shape[0]: break
            nz = [i for i in range(r, M.shape[0]) if M[i, c] != 0] if s.P == 0 else (np.nonzero(M[r:, c])[0] + r)
            if len(nz) == 0: continue
            i = nz[0]
            if i != r: M[[r, i]] = M[[i, r]]
            M[r] = s.red(M[r] * s.inv(M[r, c]))
            f = M[:, c].copy(); f[r] = 0
            k = [i for i in range(len(f)) if f[i] != 0]
            if k: M[k] = s.red(M[k] - s.red(np.outer(f[k], M[r])))
            piv.append(c); r += 1
        return M[:r], piv
    def rank(s, M): return len(s.rref(M)[1])
    def null(s, M):
        """basis (rows) of {x : M x = 0}"""
        n = M.shape[1]; R, piv = s.rref(M); free = [c for c in range(n) if c not in piv]
        N = s.zeros(len(free), n)
        for k, c in enumerate(free):
            N[k, c] = s.num(1)
            for i, q in enumerate(piv): N[k, q] = s.red(-R[i, c])
        return N
    def solve(s, M, b):
        """some x with M x = b (free unknowns 0); AssertionError if there is none"""
        n = M.shape[1]; W = np.concatenate([M, b.reshape(-1, 1)], axis=1)
        R, piv = s.rref(W); assert n not in piv, "inconsistent"
        x = s.zeros(n)
        for i, q in enumerate(piv): x[q] = R[i, n]
        return x
