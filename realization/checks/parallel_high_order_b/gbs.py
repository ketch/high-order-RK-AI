"""Exact GBS tableau (Gragg's midpoint rule, no smoothing step, polynomial extrapolation in h^2).

Positive control for the order checker: GBS(2,4,...,2r) has classical order 2r
[Q: Hairer, Norsett, Wanner, Solving ODEs I, Section II.9]. Stage 1 = f(y0) is shared.
"""
from fractions import Fraction


def gbs_tableau(ns):
    blocks = []            # for each sequence: list of stage rows (dict local k -> coef) and output row
    for n in ns:
        h = Fraction(1, n)
        y = [dict(), {0: h}]          # y_0, y_1 as combinations of local K_0..K_{n-1}
        for j in range(1, n):
            nxt = dict(y[j - 1])
            nxt[j] = nxt.get(j, 0) + 2 * h
            y.append(nxt)
        blocks.append((n, y))
    # global stage numbering: stage 0 = K_0 shared; then for each block its K_1..K_{n-1}
    s = 1 + sum(n - 1 for n in ns)
    A = [[Fraction(0)] * s for _ in range(s)]
    b = [Fraction(0)] * s
    w = []
    for i, ni in enumerate(ns):
        wi = Fraction(1)
        for j, nj in enumerate(ns):
            if j != i:
                wi *= Fraction(ni * ni, ni * ni - nj * nj)
        w.append(wi)
    pos = 1
    for (n, y), wi in zip(blocks, w):
        gidx = {0: 0}
        for k in range(1, n):
            gidx[k] = pos + k - 1
        for k in range(1, n):           # stage K_k evaluated at y_k
            for loc, v in y[k].items():
                A[gidx[k]][gidx[loc]] += v
        for loc, v in y[n].items():
            b[gidx[loc]] += wi * v
        pos += n - 1
    return A, b
