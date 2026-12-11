"""Check A: 'removing the diagonal' of Zhang's DIRK (10, 11) [N]. A' = A - diag(A), c' = A' 1; for each p, is there
a weight vector b' with b' w(A', C') 1 = exact for all words of length <= p-1? (least squares, 60 digits)."""
import sys
from fractions import Fraction
from pathlib import Path
import mpmath as mp
sys.path.insert(0, str(Path(__file__).resolve().parent))
import zhang10_check as Z
mp.mp.dps = 60
A, b, _ = Z.load()
s = A.rows
for drop1 in (False, True):
    Ap = mp.matrix(s, s)
    for i in range(s):
        for j in range(i):
            Ap[i, j] = A[i, j]
    c = [sum(Ap[i, j] for j in range(s)) for i in range(s)]
    st = list(range(1, s)) if drop1 else list(range(s))
    for p in range(1, 9):
        rows, rhs = [], []
        fr = [("", [mp.mpf(1)] * s, {0: Fraction(1)})]
        allw = list(fr)
        for L in range(p - 1):
            nf = []
            for w, v, f in fr:
                nf.append(("A" + w, [sum(Ap[i, j] * v[j] for j in range(s)) for i in range(s)], {k + 1: x / (k + 1) for k, x in f.items()}))
                nf.append(("C" + w, [c[i] * v[i] for i in range(s)], {k + 1: x for k, x in f.items()}))
            allw += nf; fr = nf
        M = mp.matrix(len(allw), len(st)); y = mp.matrix(len(allw), 1)
        for r, (w, v, f) in enumerate(allw):
            for t, i in enumerate(st):
                M[r, t] = v[i]
            e = sum(x / (k + 1) for k, x in f.items()); y[r] = mp.mpf(e.numerator) / e.denominator
        def rk(Mm):
            sv = mp.svd_r(Mm, compute_uv=False)
            return sum(1 for z in sv if z > mp.mpf(10) ** -40), sorted(sv)
        r1, sv1 = rk(M)
        My = mp.matrix(M.rows, M.cols + 1)
        for a in range(M.rows):
            for t in range(M.cols):
                My[a, t] = M[a, t]
            My[a, M.cols] = y[a]
        r2, sv2 = rk(My)
        res = "solvable" if r1 == r2 else "not solvable"
        res += " (rank %d vs %d with right side; smallest sv of [M|y] above 1e-40: %s, largest below: %s)" % (
            r1, r2, mp.nstr(min([z for z in sv2 if z > mp.mpf(10) ** -40]), 3),
            mp.nstr(max([z for z in sv2 if z <= mp.mpf(10) ** -40] or [0]), 3))
        print("drop stage 1: %s  order %d: %d conditions, %d weights, %s" % (drop1, p, len(allw), len(st), mp.nstr(res, 3)))
