"""Exact rational linear algebra helpers for the check_p2a_* scripts (Fractions, no sympy)."""
from fractions import Fraction as Fr
import itertools

def rref(rows, ncols):
    M = [list(r) for r in rows]
    piv = []; r = 0
    for c in range(ncols):
        p = next((i for i in range(r, len(M)) if M[i][c] != 0), None)
        if p is None: continue
        M[r], M[p] = M[p], M[r]
        inv = 1 / M[r][c]
        M[r] = [v * inv for v in M[r]]
        for i in range(len(M)):
            if i != r and M[i][c] != 0:
                f = M[i][c]
                M[i] = [a - f * b for a, b in zip(M[i], M[r])]
        piv.append(c); r += 1
        if r == len(M): break
    return M[:r], piv

def rank(rows, ncols):
    return len(rref(rows, ncols)[1]) if rows else 0

def nullspace(rows, ncols):
    """basis of {x : row . x = 0 for all rows}"""
    R, piv = rref(rows, ncols) if rows else ([], [])
    free = [c for c in range(ncols) if c not in piv]
    basis = []
    for f in free:
        x = [Fr(0)] * ncols; x[f] = Fr(1)
        for i, c in enumerate(piv):
            x[c] = -R[i][f]
        basis.append(x)
    return basis

def words(k):
    for l in range(k + 1):
        for w in itertools.product('AC', repeat=l):
            yield ''.join(w)

def nodes(A):
    s = len(A); return [sum(A[i][j] for j in range(i)) for i in range(s)]

def mulA(A, v):
    s = len(A); return [sum(A[i][j] * v[j] for j in range(i)) for i in range(s)]

def wvec(A, w, c=None):
    c = nodes(A) if c is None else c
    v = list(c)
    for Z in reversed(w):
        v = mulA(A, v) if Z == 'A' else [ci * vi for ci, vi in zip(c, v)]
    return v

def lvec(A, w, b):
    """w^T b (Z1^T applied first)"""
    c = nodes(A); s = len(A); u = list(b)
    for Z in w:
        if Z == 'A':
            u = [sum(u[i] * A[i][j] for i in range(j + 1, s)) for j in range(s)]
        else:
            u = [ci * ui for ci, ui in zip(c, u)]
    return u

def lam(w):
    if w == '': return Fr(1)
    return lam(w[1:]) / (len(w) + 1) if w[0] == 'A' else lam(w[1:])

def dot(u, v, r=None):
    r = len(u) if r is None else r
    return sum(u[i] * v[i] for i in range(r))
