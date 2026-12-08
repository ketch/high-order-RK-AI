"""Numerical tests [N] for a tableau given as fixed-point integers (numpy object arrays, Q bits): spaces F_k, and all rooted trees by spans.
S_k = span of the pairs (product of the stage vectors of a forest with k vertices, product of 1/gamma) = T_k + sum S_i*S_j, T_k = {(Au, kappa/k): (u,kappa) in S_(k-1)}.
The conditions of order k+1 hold iff b u = kappa/(k+1) on S_k. Products are bilinear, so bases suffice."""
import numpy as np
from math import log10
Q = 1100
def fx(x, P): return x.m >> (P-Q) if P >= Q else x.m << (Q-P)
def mm(A, B): return np.dot(A, B) >> Q
def sh(n): n = abs(int(n)); e = max(0, n.bit_length()-60); return '0' if n == 0 else '%.1e' % 10**(log10(n >> e)+(e-Q)*log10(2)) if log10(n >> e)+(e-Q)*log10(2) > -300 else '<1e-300'
class Span:
    """reduced echelon basis; vectors are scaled to maximum 1; entries below tol count as 0; lo, hi: the largest rejected and the smallest accepted size"""
    def __init__(s, n, tol): s.B, s.p, s.tol, s.lo, s.hi = np.zeros((0, n), dtype=object), [], tol, 0, 1 << Q
    def add(s, V):
        m = np.max(np.abs(V), axis=1); V = V[m > s.tol]; m = m[m > s.tol]
        if len(V) == 0: return
        V = (V << Q)//m[:, None]
        if s.p: V = V-mm(V[:, s.p], s.B)
        while len(V):
            z = np.max(np.abs(V), axis=1); bad = z <= s.tol
            if bad.any(): s.lo = max(s.lo, max(z[bad])); V = V[~bad]; z = z[~bad]
            if not len(V): return
            i = int(np.argmax(z)); s.hi = min(s.hi, z[i]); v = V[i]; p = int(np.argmax(np.abs(v))); v = (v << Q)//v[p]; s.B = np.vstack([s.B-(np.outer(s.B[:, p], v) >> Q), v]) if s.p else v[None, :]; s.p.append(p)
            V = np.delete(V, i, 0); V = V-(np.outer(V[:, p], v) >> Q)
def defects(A, c, kmax, tol):
    """bases of F_2..F_kmax (columns of words with polynomial 0)"""
    n = len(c); one = 1 << Q; W = np.array([[one]*(n+1)], dtype=object); F = Span(n, tol); out = {}
    for h in range(1, kmax+1):
        AV = mm(W[:, :n], A.T); N = np.vstack([np.hstack([AV, W[:, n:]//h]), np.hstack([W[:, :n]*c >> Q, W[:, n:]])]); S = Span(n+1, tol); S.add(N); W = S.B; q = int(np.argmax(np.abs(W[:, n]))); w = W[q]
        D = [v[:n]-(((v[n] << Q)//w[n])*w[:n] >> Q) for i, v in enumerate(W) if i != q]
        if D: F.add(np.array(D, dtype=object))
        out[h] = (F.B.copy(), sh(min(S.hi, F.hi)), sh(max(S.lo, F.lo)))
    return out
def trees(A, b, p, tol, log=print, splits=False):
    """largest defect on a basis for each order; splits: for every k the root splittings i|k-i (and T: one tree at the root) with a defect above tol"""
    n = len(b); one = 1 << Q; c = A.sum(axis=1); S = {1: np.array([list(c)+[one]], dtype=object)}; res = {1: abs(b.sum()-one)}; fail = {}; bx = np.array(list(b)+[0], dtype=object)
    for k in range(1, p+1):
        if k > 1:
            X = Span(n+1, tol); T = np.hstack([mm(S[k-1][:, :n], A.T), S[k-1][:, n:]//k]); parts = [('T', T)]; X.add(T)
            for j in range(1, k//2+1): U, V = S[k-j], S[j]; W = (U[:, None, :]*V[None, :, :] >> Q).reshape(-1, n+1); X.add(W); parts.append(('%d|%d' % (k-j, j), W))
            S[k] = X.B; gap = sh(X.hi)+' / '+sh(X.lo)
            if splits:
                for nm, W in parts:
                    e = max(abs(mm(W[:, :n], b)-W[:, n]//(k+1)))
                    if e > splits: fail.setdefault(k+1, []).append((nm, sh(e)))
        else: gap = '-'
        res[k+1] = max(abs(mm(S[k][:, :n], b)-S[k][:, n]//(k+1)))
        if log: log('   order %d: dim S_%d = %d, max defect on the basis %s, rank gap %s' % (k+1, k, len(S[k]), sh(res[k+1]), gap), flush=True)
    return (res, fail) if splits else res
