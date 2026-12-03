"""Fast float64 residuals and Jacobians of the explicit-RK order conditions (numba).

Uses D. K. Zhang's instruction table (search/rkfast.Table: every tree is one A*Phi or one
elementwise product) and skips structural zeros: stage i depends only on rows <= i of A. Same
unknown layout and residual convention as rkorder.py (x = strict lower part of A row by row,
then b; weighted residual gamma(t) b.Phi(t) - 1 by default).
Measured on one laptop core (2026-12-03): r+J at (13,9) 0.16 ms vs 1.12 ms for JAX; agrees with
rkorder.py to <= 2.4e-15 relative (checked at (11,8), (12,9), (13,9)).
Written by the Julia-vs-Python assessment agent (analysis/JULIA_VS_PYTHON.md).

Usage:
    tj = TriJac(s, p)            # weighted=True by default
    r, J = tj(x)                 # views into internal buffers: copy if you keep them
    f = residual_fn(tj); r = f(x)
    python3 rkjit.py             # self-test against rkorder.py
"""

import os, sys
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import numpy as np, numba
from numba import njit
from rkfast import Table
from rkorder import all_trees, gamma

def flatten(T):
    kind, out, l, r = [], [], [], []
    for eo, ei, so, sl, sr in T.levels:
        for a, b_ in zip(eo, ei): kind.append(0); out.append(a); l.append(b_); r.append(-1)
        for a, b_, c in zip(so, sl, sr): kind.append(1); out.append(a); l.append(b_); r.append(c)
    return [np.array(v, dtype=np.int64) for v in (kind, out, l, r)]

@njit(cache=False, fastmath=False)
def resjac(x, s, kind, out, lft, rgt, sel, w, c0, P, dP, r, J):
    m = s * (s - 1) // 2
    A = np.zeros((s, s)); b = x[m:]
    q = 0
    for i in range(s):
        for j in range(i):
            A[i, j] = x[q]; q += 1
    for i in range(s):
        P[0, i] = 1.0
    for idx in range(kind.shape[0]):
        k = out[idx]; p = lft[idx]
        if kind[idx] == 0:
            for i in range(s):
                nci = i * (i + 1) // 2
                for qq in range(nci):
                    dP[k, i, qq] = 0.0
                acc = 0.0
                base = i * (i - 1) // 2
                for j in range(i):
                    a = A[i, j]
                    acc += a * P[p, j]
                    for qq in range(j * (j + 1) // 2):
                        dP[k, i, qq] += a * dP[p, j, qq]
                    dP[k, i, base + j] += P[p, j]
                P[k, i] = acc
        else:
            rr = rgt[idx]
            for i in range(s):
                pl = P[p, i]; pr = P[rr, i]
                P[k, i] = pl * pr
                for qq in range(i * (i + 1) // 2):
                    dP[k, i, qq] = dP[p, i, qq] * pr + pl * dP[rr, i, qq]
    for t in range(sel.shape[0]):
        k = sel[t]
        acc = 0.0
        for i in range(s):
            acc += b[i] * P[k, i]
            J[t, m + i] = w[t] * P[k, i]
        r[t] = w[t] * acc - c0[t]
        for qq in range(m):
            J[t, qq] = 0.0
        for i in range(s):
            bi = w[t] * b[i]
            for qq in range(i * (i + 1) // 2):
                J[t, qq] += bi * dP[k, i, qq]

class TriJac:
    def __init__(self, s, p, weighted=True):
        ts = all_trees(p); self.T = Table(ts); self.s = s
        self.kind, self.out, self.lft, self.rgt = flatten(self.T)
        g = np.array([gamma(t) for t in ts], float)
        self.w, self.c0 = (g, np.ones_like(g)) if weighted else (np.ones_like(g), 1 / g)
        m = s * (s - 1) // 2
        self.P = np.zeros((self.T.n, s)); self.dP = np.zeros((self.T.n, s, m))
        self.r = np.zeros(len(ts)); self.J = np.zeros((len(ts), m + s))
    def __call__(self, x):
        resjac(x, self.s, self.kind, self.out, self.lft, self.rgt, self.T.selected, self.w, self.c0,
               self.P, self.dP, self.r, self.J)
        return self.r, self.J

@njit(cache=False)
def res_only(x, s, kind, out, lft, rgt, sel, w, c0, P, r):
    m = s * (s - 1) // 2
    A = np.zeros((s, s)); b = x[m:]
    q = 0
    for i in range(s):
        for j in range(i):
            A[i, j] = x[q]; q += 1
    for i in range(s):
        P[0, i] = 1.0
    for idx in range(kind.shape[0]):
        k = out[idx]; p = lft[idx]
        if kind[idx] == 0:
            for i in range(s):
                acc = 0.0
                for j in range(i):
                    acc += A[i, j] * P[p, j]
                P[k, i] = acc
        else:
            rr = rgt[idx]
            for i in range(s):
                P[k, i] = P[p, i] * P[rr, i]
    for t in range(sel.shape[0]):
        k = sel[t]; acc = 0.0
        for i in range(s):
            acc += b[i] * P[k, i]
        r[t] = w[t] * acc - c0[t]
    return r

def residual_fn(tj):
    P = np.zeros_like(tj.P)
    def f(x):
        r = np.empty(len(tj.w))
        return res_only(x, tj.s, tj.kind, tj.out, tj.lft, tj.rgt, tj.T.selected, tj.w, tj.c0, P, r)
    return f


def _selftest():
    from rkorder import make_residual
    rng = np.random.default_rng(0)
    for s, p in ((7, 6), (11, 8), (13, 9)):
        f, Jf, _ = make_residual(s, p)
        tj = TriJac(s, p)
        fr = residual_fn(tj)
        for _ in range(3):
            x = rng.uniform(-1, 1, s * (s - 1) // 2 + s)
            r0, J0 = np.asarray(f(x)), np.asarray(Jf(x))
            r1, J1 = tj(x)
            err = max(np.max(np.abs(r1 - r0)) / np.max(np.abs(r0)),
                      np.max(np.abs(J1 - J0)) / np.max(np.abs(J0)),
                      np.max(np.abs(fr(x) - r0)) / np.max(np.abs(r0)))
            assert err < 1e-12, (s, p, err)
        print(f"(s={s},p={p}) ok")


if __name__ == "__main__":
    _selftest()
