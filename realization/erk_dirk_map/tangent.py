"""Dimension of the tangent space, at a stored method, of the solution set of the caterpillar conditions (linear
problems) [N]. This is the local dimension of the solution set if the method is a smooth point of it.

Unknowns: the entries of A below the diagonal, the diagonal entries a_ii for DIRK methods except a_11 (and except a_nn
if a_nn = 0 and c_n = 1 in the file, option 'keepO': then also c_n = 1 is imposed as an equation), and b. C = diag(A 1).
Rows of the Jacobian: gradients of g(x) = b M_1 ... M_L 1 with random M_k = al_k A + be_k C + ga_k I (small random
integers), L = p-1. Products of L random linear forms span all words of length <= p-1, so N > (number of unknowns)
random rows span the row space of the full Jacobian with probability 1.
Arithmetic: fixed-point integers with 800 bits (figures/structure/rkstruct.py), rank by rkstruct.reduce_gap (widest
gap between accepted pivots and rejected numbers, at least 1e10).

Usage (repository root): python3 realization/erk_dirk_map/tangent.py NAME [keepO]
"""
import random
import sys
from pathlib import Path

import numpy as np

HERE = Path(__file__).resolve().parent
ROOT = HERE.parent.parent
sys.path.insert(0, str(ROOT / "figures" / "structure"))
sys.path.insert(0, str(HERE))
import rkstruct as R  # noqa: E402
import profiles as P  # noqa: E402

FILES = {t[0]: t for t in P.FILES}
FILES["zhang10"] = ("zhang10", "realization/erk_dirk_map/methods/zhang_dirk_s11_p10.txt", 11, 10, "DIRK", 70)
FILES["rk4"] = ("rk4", None, 4, 4, "explicit", 200)


FIXZEROS = "fixzeros" in sys.argv[2:]  # keep every diagonal entry that is 0 in the file at 0 (explicit stages stay explicit)


def unknowns(M, kind, keepO):
    s = M.s
    idx = []
    for i in range(s):
        for j in range(i + 1):
            if j == i:
                if kind == "explicit" or i == 0:
                    continue
                if keepO and i == s - 1:
                    continue
                if FIXZEROS and M.A[i, i] == 0:
                    continue
            idx.append((i, j))
    return idx


def main():
    name = sys.argv[1]
    keepO = "keepO" in sys.argv[2:]
    nm, f, s, p, kind, digits = FILES[name]
    if name == "rk4":
        nm = "erk4"
    else:
        R.METHODS[nm] = (f, s, p, kind, digits, "")
    M = R.Method(nm)
    A, b, c = M.A, M.b, M.c
    if kind == "DIRK":
        assert A[0, 0] == 0, "a_11 must be 0"
    if keepO:
        assert A[s - 1, s - 1] == 0 and abs(R.flt(c[s - 1]) - 1) < 1e-30
    idx = unknowns(M, kind, keepO)
    nA = len(idx)
    n = nA + s
    rng = random.Random(7)
    L = p - 1
    N = n + 30
    rows = []
    one = R.zeros(s)
    one.fill(R.ONE)
    for _ in range(N):
        co = [(rng.randint(-3, 3), rng.randint(-3, 3), rng.randint(1, 4) * rng.choice((-1, 1))) for _ in range(L)]

        def apply_right(k, v):  # M_k v
            al, be, ga = co[k]
            return al * R.matmul(A, v) + be * R.mul(c, v) + ga * v

        def apply_left(k, u):  # u M_k
            al, be, ga = co[k]
            return al * R.matmul(A.T, u) + be * R.mul(c, u) + ga * u
        right = [None] * (L + 1)  # right[k] = M_(k+1) ... M_L 1  (0-based: M_k ... M_(L-1) applied)
        right[L] = one.copy()
        for k in range(L - 1, -1, -1):
            right[k] = apply_right(k, right[k + 1])
        left = [None] * (L + 1)  # left[k] = b M_0 ... M_(k-1)
        left[0] = b.copy()
        for k in range(L):
            left[k + 1] = apply_left(k, left[k])
        g = R.zeros(n)
        for k in range(L):
            al, be, ga = co[k]
            lk, rk = left[k], right[k + 1]
            for t, (i, j) in enumerate(idx):
                g[t] += (al * lk[i] * rk[j] + be * lk[i] * rk[i]) >> R.BITS
        for i in range(s):
            g[nA + i] = right[0][i]
        if keepO:
            pass
        m = max(abs(x) for x in g)
        if m == 0:
            continue
        rows.append((g << R.BITS) // m)
    if keepO:  # the equation c_n = 1: gradient e over the entries of row n of A
        g = R.zeros(n)
        for t, (i, j) in enumerate(idx):
            if i == s - 1:
                g[t] = R.ONE
        rows.append(g)
    V = R.zeros(n, len(rows))
    for k, g in enumerate(rows):
        V[:, k] = g
    # rank of the row space = number of pivots of the columns of V (V is unknowns x rows)
    best = None
    for d in sorted({20, 30, int(0.4 * digits)}):
        piv, B, small, large = R.echelon(V, R.ONE // 10 ** d)
        small = R.ONE if small is None else small
        gap = R.flt(small) / max(R.flt(large), 1e-300)
        print(f"   tol 1e-{d}: rank {len(piv)}, smallest pivot {R.flt(small):.1e}, largest rejected {R.flt(large):.1e}", flush=True)
        if best is None or gap > best[0]:
            best = (gap, len(piv), R.flt(small), R.flt(large), d)
    gap, rank, small, large, d = best
    print(f"{name} ({kind}, order {p}, {s} stages, keepO={keepO}): unknowns {n}, rank {rank}, "
          f"tangent dimension {n - rank}; smallest pivot {small:.1e}, largest rejected {large:.1e} (gap {gap:.1e}, tol 1e-{d})")


if __name__ == "__main__":
    main()
