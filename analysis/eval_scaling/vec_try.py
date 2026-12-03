"""Quick test: does a separate accumulation buffer (no aliasing) or fastmath speed up rkjit's kernel?"""
import os, sys, time
HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, HERE); sys.path.insert(0, os.path.join(HERE, "..", "..", "search"))
import numpy as np
from numba import njit
from rkjit import TriJac, resjac

def make(fm):
    @njit(cache=False, fastmath=fm)
    def k(x, s, kind, out, lft, rgt, sel, w, c0, P, dP, r, J, tmp):
        m = s * (s - 1) // 2
        A = np.zeros((s, s)); b = x[m:]
        q = 0
        for i in range(s):
            for j in range(i):
                A[i, j] = x[q]; q += 1
        for i in range(s):
            P[0, i] = 1.0
        for idx in range(kind.shape[0]):
            k_ = out[idx]; p = lft[idx]
            if kind[idx] == 0:
                for i in range(s):
                    nci = i * (i + 1) // 2
                    for qq in range(nci):
                        tmp[qq] = 0.0
                    acc = 0.0
                    base = i * (i - 1) // 2
                    for j in range(i):
                        a = A[i, j]
                        acc += a * P[p, j]
                        src = dP[p, j]
                        for qq in range(j * (j + 1) // 2):
                            tmp[qq] += a * src[qq]
                        tmp[base + j] += P[p, j]
                    dst = dP[k_, i]
                    for qq in range(nci):
                        dst[qq] = tmp[qq]
                    P[k_, i] = acc
            else:
                rr = rgt[idx]
                for i in range(s):
                    pl = P[p, i]; pr = P[rr, i]
                    P[k_, i] = pl * pr
                    d1 = dP[p, i]; d2 = dP[rr, i]; dst = dP[k_, i]
                    for qq in range(i * (i + 1) // 2):
                        dst[qq] = d1[qq] * pr + pl * d2[qq]
        for t in range(sel.shape[0]):
            k_ = sel[t]
            acc = 0.0
            for i in range(s):
                acc += b[i] * P[k_, i]
                J[t, m + i] = w[t] * P[k_, i]
            r[t] = w[t] * acc - c0[t]
            row = J[t]
            for qq in range(m):
                row[qq] = 0.0
            for i in range(s):
                bi = w[t] * b[i]
                src = dP[k_, i]
                for qq in range(i * (i + 1) // 2):
                    row[qq] += bi * src[qq]
    return k

def bench(fn, secs=1.0):
    fn(); n = 0; t0 = time.perf_counter()
    while time.perf_counter() - t0 < secs:
        fn(); n += 1
    return (time.perf_counter() - t0) / n * 1e3

s, p = int(sys.argv[1]), int(sys.argv[2])
tj = TriJac(s, p)
x = 0.4 * np.sin(1.0 + np.arange(s * (s - 1) // 2 + s))
r0, J0 = (v.copy() for v in tj(x))
print(f"rkjit: {bench(lambda: tj(x)):.3f} ms")
m = s * (s - 1) // 2
for fm in (False, True):
    k = make(fm)
    P = np.zeros_like(tj.P); dP = np.zeros_like(tj.dP); r = np.zeros_like(tj.r); J = np.zeros_like(tj.J); tmp = np.zeros(m)
    call = lambda: k(x, s, tj.kind, tj.out, tj.lft, tj.rgt, tj.T.selected, tj.w, tj.c0, P, dP, r, J, tmp)
    call()
    err = max(np.max(np.abs(r - r0)) / np.max(np.abs(r0)), np.max(np.abs(J - J0)) / np.max(np.abs(J0)))
    print(f"buffered fastmath={fm}: {bench(call):.3f} ms, rel err {err:.1e}")
