"""Reduced order conditions for a layer vector (NOTES, Section 4).

m(l) = floor((p-1-l)/2). Stage i in layer L_i has b_i = 0 unless L_i = 0, a_ij = 0 unless L_j <= L_i + 1.
Every stage i has a prescribed order q_i >= m(L_i); M(l) = min q_i over the stages with L_i <= l, so M(l) >= m(l).
(S) row i satisfies the order conditions of all trees with 2 <= |tau| <= q_i in which no vertex at depth l has a child
    sigma with 2 <= |sigma| <= M(L_i + 1 + l):  (A Phi_tau)_i = c_i^|tau| / gamma(tau);
(T) b Phi_t = 1/gamma(t) for all trees t with at most p vertices in which no vertex at depth l has a child
    tau with 2 <= |tau| <= M(l).
(S) and (T) imply all order conditions up to p.
"""
import os, sys, numpy as np
from numba import njit
_H = os.path.dirname(os.path.abspath(__file__))
sys.path[:0] = [_H] + [p for p in (_H + '/search', _H + '/../../../search') if os.path.isdir(p)]
from trees import trees, size, gamma
from rkjit import resjac

def m_of(p, l): return max(1, (p - 1 - l) // 2)
def canonical(t, M, l=0):
    """M: list, M[l] = order that all stages at distance <= l are required to have"""
    return all(not (2 <= size(u) <= M[l]) and canonical(u, M, l + 1) for u in t)

@njit
def fill(P, dP, ks, st, g, pw, w, r, J, off, s, x):
    c = np.zeros(s); q = 0
    for i in range(s):
        for j in range(i): c[i] += x[q]; q += 1
    for n in range(len(ks)):
        k, i = ks[n], st[n]
        r[off + n] = w[n] * (P[k, i] - c[i] ** pw[n] / g[n])
        nc = i * (i + 1) // 2; base = i * (i - 1) // 2
        for q in range(J.shape[1]): J[off + n, q] = 0.0
        for q in range(nc): J[off + n, q] = w[n] * dP[k, i, q]
        dc = pw[n] * c[i] ** (pw[n] - 1) / g[n]
        for q in range(base, nc): J[off + n, q] -= w[n] * dc

class Reduced:
    def __init__(S, s, p, L, extra={}):
        """L: tuple of layers of stages 2..s; extra: stage -> larger order that is imposed on it"""
        S.s, S.p, S.L = s, p, dict(zip(range(2, s + 1), L)); S.m = s * (s - 1) // 2; S.n = S.m + s
        S.q = {i: max(m_of(p, S.L[i]), extra.get(i, 0)) for i in S.L}
        S.M = [min([S.q[i] for i in S.L if S.L[i] <= l], default=p) for l in range(p)]; assert all(S.M[l] >= m_of(p, l) for l in range(p - 1))
        S.T = [t for n in range(1, p + 1) for t in trees(n) if canonical(t, S.M)]
        kind, out, lf, rt = [], [], [], []; S.U = {}; phi = {(): 0}; cnt = [1]
        def new(k, a, b):
            kind.append(k); out.append(cnt[0]); lf.append(a); rt.append(b); cnt[0] += 1; return cnt[0] - 1
        def U(t):
            if t not in S.U: S.U[t] = new(0, Phi(t), -1)
            return S.U[t]
        def Phi(t):
            if t not in phi:
                phi[t] = U(t[0]) if len(t) == 1 else new(1, Phi(t[1:]), U(t[0]))
            return phi[t]
        S.sel = np.array([Phi(t) for t in S.T])
        S.st = [(i, t) for i in range(2, s + 1) for n in range(2, S.q[i] + 1) for t in trees(n) if canonical(t, S.M + [1], S.L[i] + 1)]
        S.ks = np.array([U(t) for i, t in S.st] or [0])[:len(S.st)]; S.si = np.array([i - 1 for i, t in S.st], dtype=np.int64)
        S.g = np.array([float(gamma(t)) for i, t in S.st]); S.pw = np.array([size(t) for i, t in S.st], dtype=np.int64)
        S.kind, S.out, S.lf, S.rt = [np.array(v, dtype=np.int64) for v in (kind, out, lf, rt)]
        S.nT = len(S.T); S.nr = S.nT + len(S.st)
        S.w = np.array([float(gamma(t)) for t in S.T]); S.c0 = np.ones(S.nT)
        S.P = np.zeros((cnt[0], s)); S.dP = np.zeros((cnt[0], s, S.m)); S.r = np.zeros(S.nr); S.J = np.zeros((S.nr, S.n))
        S.sw = S.g * 1.0
        idx = lambda i, j: (i - 1) * (i - 2) // 2 + j - 1
        S.free = np.array(sorted([idx(i, j) for i in range(2, s + 1) for j in range(1, i) if j == 1 or S.L[j] <= S.L[i] + 1]
                        + [S.m] + [S.m + i - 1 for i in range(2, s + 1) if S.L[i] == 0]))
    def __call__(S, x):
        resjac(x, S.s, S.kind, S.out, S.lf, S.rt, S.sel, S.w, S.c0, S.P, S.dP, S.r[:S.nT], S.J[:S.nT])
        if S.st: fill(S.P, S.dP, S.ks, S.si, S.g, S.pw, S.sw, S.r, S.J, S.nT, S.s, x)
        return S.r, S.J
    def AB(S, x):
        A = np.zeros((S.s, S.s)); q = 0
        for i in range(S.s):
            for j in range(i): A[i, j] = x[q]; q += 1
        return A, x[q:].copy()
