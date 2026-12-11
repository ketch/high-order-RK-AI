"""Task 5: remove the diagonal of a stored DIRK, A' = A - diag(A), and find the largest q such that some b' satisfies
the caterpillar conditions b' w(A', C') 1 = <w(J,t)1> for all |w| <= q-1 (a linear system in b').
Variants: (i) C' = diag(A'1); (ii) C' = C (nodes kept); (iii) as (i) with stage 1 deleted.
Control: the explicit partners (A' = A) reach their full order.  Usage: python3 t5_diag.py"""
import sys, os
from fractions import Fraction
import numpy as np
import mpmath as mp
sys.path.insert(0, os.path.dirname(__file__))
import rkb

mp.mp.dps = 150
TOL = mp.mpf(10) ** -40


def solvable_orders(A, C, qmax):
    """For q = 1..qmax: (q, rank of W, relative residual of the least-squares solution)."""
    n = A.shape[0]
    level = [(np.array([mp.mpf(1)] * n, dtype=object), [Fraction(1)])]   # words of the current length
    allw = list(level)
    out = []
    for q in range(1, qmax + 1):
        # conditions: all words of length <= q-1 (allw); rhs <P>
        cols = [np.array([v[i] for v, _ in allw], dtype=object) for i in range(n)]   # columns of W
        rhs = np.array([mp.mpf(sum(c / (j + 1) for j, c in enumerate(P)).numerator) / sum(c / (j + 1) for j, c in enumerate(P)).denominator
                        for _, P in allw], dtype=object)
        basis = []
        rkb.pivoted_gs(basis, cols, TOL * max(rkb.nrm(c) for c in cols))
        r = rhs.copy()
        for _ in range(2):
            for qv in basis:
                r = r - rkb.dot(qv, r) * qv
        rel = rkb.nrm(r) / rkb.nrm(rhs)
        out.append((q, len(basis), len(allw), rel))
        if rel > TOL and q >= 3 and len(out) >= 2 and out[-2][3] > TOL:
            break
        # next length
        new = []
        for v, P in level:
            new.append((A.dot(v), [Fraction(0)] + [c / (j + 1) for j, c in enumerate(P)]))
            new.append((C * v, [Fraction(0)] + list(P)))
        level = new
        allw += new
    return out


def report(name, A, C, qmax):
    res = solvable_orders(A, C, qmax)
    best = max([q for q, rk, nw, rel in res if rel < TOL] + [0])
    print("%s: largest solvable order q = %d" % (name, best))
    for q, rk, nw, rel in res:
        print("    q=%2d: %5d conditions, rank of W (= dim E_(q-1)) %2d, relative residual %s" % (q, nw, rk, rkb.fmt(rel)))
    sys.stdout.flush()


def main():
    cases = []
    A, b, *_ = rkb.zhang_exact()
    cases.append(("Zhang DIRK(10,11)", A, 10))
    for key, p in [("d14f", 14), ("d15f", 15), ("d16f", 16)]:
        cases.append((key, rkb.read_method(rkb.DIRK[key])[0], p))
    for name, A, p in cases:
        n = A.shape[0]
        c = A.dot(np.array([mp.mpf(1)] * n, dtype=object))
        A2 = A.copy()
        for i in range(n):
            A2[i, i] = mp.mpf(0)
        c2 = A2.dot(np.array([mp.mpf(1)] * n, dtype=object))
        report(name + " (i) A - diag(A), C' = diag(A'1)", A2, c2, p)
        report(name + " (ii) A - diag(A), C kept", A2, c, p)
        report(name + " (iii) as (i), stage 1 deleted", A2[1:, 1:], A2[1:, 1:].dot(np.array([mp.mpf(1)] * (n - 1), dtype=object)), p)
        if n <= 11:
            report(name + " (control) A itself", A, c, p)
    for key, p in [("e12s", 12), ("e13", 13)]:
        A, b = rkb.read_method(rkb.ERK[key])
        n = A.shape[0]
        report(key + " (ERK control) A itself", A, A.dot(np.array([mp.mpf(1)] * n, dtype=object)), p)


if __name__ == "__main__":
    main()
