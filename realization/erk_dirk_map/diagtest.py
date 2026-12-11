"""Negative test of 'differentiating' a DIRK: is A - diag(A) (strictly lower) the A of an explicit method of order
p_DIRK - 2 for SOME weights b'?  [N]  For a candidate strictly lower triangular A' (c' = A'1), the caterpillar conditions
are linear in b'. For q = 1, 2, ... solve them in the least-squares sense and report the largest q that is consistent
(relative residual below 1e-30). Candidates: (i) A - diag(A); (ii) the same without stage 1 (rows/columns 2..n);
(iii) A - diag(A) with nodes replaced by c - 2 diag(A) is not a tableau (c' must be A'1), so not tested.
Positive control: the explicit partner of each pair (A' = A of the ERK) must give q = p.
Usage (repository root): python3 realization/erk_dirk_map/diagtest.py
"""
import sys
from pathlib import Path

import mpmath as mp

HERE = Path(__file__).resolve().parent
ROOT = HERE.parent.parent
sys.path.insert(0, str(ROOT / "figures" / "structure"))
sys.path.insert(0, str(HERE))
import rkstruct as R  # noqa: E402
import profiles as P  # noqa: E402
import vardim as V  # noqa: E402

mp.mp.dps = 60
FILES = {t[0]: t for t in P.FILES}
FILES["zhang10"] = ("zhang10", "realization/erk_dirk_map/methods/zhang_dirk_s11_p10.txt", 11, 10, "DIRK", 70)


def load(name):
    nm, f, s, p, kind, digits = FILES[name]
    R.METHODS[nm] = (f, s, p, kind, digits, "")
    M = R.Method(nm)
    A = [[mp.mpf(int(M.A[i, j])) / mp.mpf(2) ** R.BITS for j in range(s)] for i in range(s)]
    return A, p


def max_order(A, qmax):
    s = len(A)
    c = [sum(r) for r in A]
    best = 0
    for q in range(1, qmax + 1):
        rows, rhs = [], []
        for w in V.words(q):
            v = [mp.mpf(1)] * s
            for ch in reversed(w):
                v = [sum(A[i][j] * v[j] for j in range(s)) for i in range(s)] if ch == "A" else [c[i] * v[i] for i in range(s)]
            rows.append(v)
            rhs.append(mp.mpf(V.exact_value(w)) if False else exact(w))
        M = mp.matrix(rows)
        My = mp.matrix([r + [y] for r, y in zip(rows, rhs)])

        def rank(X):
            sv = mp.svd_r(X, compute_uv=False)
            top = max(abs(x) for x in sv)
            return sum(1 for x in sv if abs(x) > mp.mpf(10) ** -30 * top)
        if rank(My) > rank(M):
            break
        best = q
    return best


def exact(w):
    from fractions import Fraction
    f = {0: Fraction(1)}
    for x in reversed(w):
        f = {k + 1: (v / (k + 1) if x == "A" else v) for k, v in f.items()}
    val = sum(v / (k + 1) for k, v in f.items())
    return mp.mpf(val.numerator) / val.denominator


def main():
    for e, d in [("erk12_smallcoef", "dirk14_first"), ("erk13_first", "dirk15_first"), (None, "zhang10")]:
        A, pD = load(d)
        n = len(A)
        Ai = [[A[i][j] if j < i else mp.mpf(0) for j in range(n)] for i in range(n)]
        Aii = [row[1:] for row in Ai[1:]]
        print(f"{d}: A - diag(A): largest consistent order {max_order(Ai, pD - 2)} (target {pD - 2}); "
              f"without stage 1: {max_order(Aii, pD - 2)}", flush=True)
        if e:
            Ae, pE = load(e)
            print(f"   positive control {e}: largest consistent order {max_order(Ae, pE)} (must be {pE})", flush=True)


if __name__ == "__main__":
    main()
