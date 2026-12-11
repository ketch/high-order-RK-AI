"""Closure modulo a prime p with all nodes c in F_p (check B of h1_lemmaIprime; own code).
Uses xclos.Space for the exact setup over Q (R, S, T matrices), then reduces modulo p.
A prime is 'good' for W only if the denominators are units and x, b, the ranks of R, S, T agree with Q
(checked by ranks of [Rm; Sm; Tm] blocks).
"""
import numpy as np
from fractions import Fraction as Fr

def red(M, p):
    return np.array([[ (a.numerator % p) * pow(a.denominator % p, -1, p) % p for a in row] for row in M], dtype=np.int64) if M else np.zeros((0, 0), dtype=np.int64)

def rref_p(A, p):
    A = A.copy() % p; rows, cols = A.shape; r = 0; piv = []
    for c in range(cols):
        if r == rows: break
        nz = np.nonzero(A[r:, c])[0]
        if len(nz) == 0: continue
        i = r + nz[0]
        if i != r: A[[r, i]] = A[[i, r]]
        A[r] = A[r] * pow(int(A[r, c]), -1, p) % p
        col = A[:, c].copy(); col[r] = 0
        nzr = np.nonzero(col)[0]
        if len(nzr): A[nzr] = (A[nzr] - np.outer(col[nzr], A[r])) % p
        piv.append(c); r += 1
    return A[:r], piv

def kernel_p(A, n, p):
    if A.shape[0] == 0: return np.eye(n, dtype=np.int64)
    R, piv = rref_p(A, p); ps = set(piv); out = []
    for j in range(n):
        if j in ps: continue
        v = np.zeros(n, dtype=np.int64); v[j] = 1
        for i, pc in enumerate(piv): v[pc] = (-R[i, j]) % p
        out.append(v)
    return np.array(out, dtype=np.int64).reshape(len(out), n)

def rank_p(A, p):
    return len(rref_p(A, p)[1]) if A.shape[0] else 0

def good(S, p):
    try:
        Rm, Sm, Tm = red(S.Rm, p), red(S.Sm, p), red(S.Tm, p)
    except ValueError:
        return None
    if any(a.denominator % p == 0 for M in (S.Rm, S.Sm, S.Tm) for row in M for a in row): return None
    # rank of [R; S; T] (as maps W1* -> W*^3) must be m (injective), and rank R = x
    if rank_p(np.vstack([Rm, Sm, Tm]).T.copy(), p) != S.m: return None
    if rank_p(Rm, p) != S.x or rank_p(Sm, p) != S.x: return None
    return Rm, Sm, Tm

def closure_p(S, p, maxlev=20):
    g = good(S, p)
    if g is None: return None
    Rm, Sm, Tm = g
    x, m = S.x, S.m
    Sb = np.zeros((0, m), dtype=np.int64); dims = []; nodes_by_level = []
    for lev in range(maxlev):
        s = Sb.shape[0]
        RSb = (Rm @ Sb.T) % p if s else np.zeros((x, 0), dtype=np.int64)
        SSb = (Sm @ Sb.T) % p if s else np.zeros((x, 0), dtype=np.int64)
        TSb = (Tm @ Sb.T) % p if s else np.zeros((x, 0), dtype=np.int64)
        acc = Sb.copy(); used = []
        for c in range(p):
            top = np.hstack([(Tm - c * Rm) % p, np.zeros((x, s), dtype=np.int64)])
            mid = np.hstack([Sm, (-RSb) % p])
            bot = np.hstack([np.zeros((x, m), dtype=np.int64), (SSb + TSb - c * RSb) % p])
            K = kernel_p(np.vstack([top, mid, bot]) % p, m + s, p)
            if K.shape[0]:
                cand = np.vstack([acc, K[:, :m]])
                Rr, _ = rref_p(cand, p)
                if Rr.shape[0] > acc.shape[0]:
                    used.append(c); acc = Rr
        if acc.shape[0] == Sb.shape[0]: break
        Sb = acc
        dims.append(Sb.shape[0]); nodes_by_level.append(used)
        if Sb.shape[0] == m: break
    return dims, nodes_by_level, rank_p((Rm @ Sb.T % p).T.copy(), p) if Sb.shape[0] else 0
