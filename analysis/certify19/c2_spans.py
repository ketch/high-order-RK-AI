"""C2: cluster span inventory at a refined lob19 point (certifier, 2026-12-04).

Notation: clusters I = (I1, I2) (equal nodes c_I); d_n as in structure.py; Phi(v), E(v) as in spaces.py.
  x_{n,I} = d_n[I1]           (for n <= 3, d_n vanishes on columns 1..8 and d_n[I2] = -d_n[I1])
  Y_{I}(w) = (a_{I1,:} - a_{I2,:}) . Phi(w) = E(w)[I1] - E(w)[I2]   (cluster difference of the C-side defect;
             E(w) = A Phi(w) - c^|w|/gamma(w) has order |w|)
With the structure, the D-type conditions d_n . Phi(u) = 0 (n <= 3, |u| + n + 1 <= 11) reduce to
sum_I x_{n,I} c_I^l Y_I(w) = 0 for trees w with |w| >= 6 and n + l + |w| <= 9 (u = [w, l leaves], up to
lower-order terms): the D-side cluster vectors x_n o c^l (in R^5) must be orthogonal
to the C-side cluster vectors Y(v). This script reports the ranks of both families by order, the products
<x_n o c^l, Y(v)> (should vanish where required), and the support / cluster sums of d_4, d_5, d_6.
Usage: python c2_spans.py POINT [--dps 50]
"""
import argparse
import sys

import mpmath as mp

sys.path.insert(0, __file__.rsplit("/", 1)[0] if "/" in __file__ else ".")
from spaces import load, S, CLUSTERS  # noqa: E402
from rkorder import all_trees, order  # noqa: E402


def rank(vecs, tol):
    if not vecs:
        return 0, []
    sv = mp.svd_r(mp.matrix(vecs), compute_uv=False)
    sv = sorted([sv[i] for i in range(len(sv))], reverse=True)
    return sum(1 for v in sv if v > tol * max(sv[0], 1)), sv


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("point")
    ap.add_argument("--dps", type=int, default=50)
    args = ap.parse_args()
    mp.mp.dps = args.dps
    tol = mp.mpf(10) ** (-(args.dps // 2))
    A, b = load(args.point)
    c = [sum(r) for r in A]
    d = {n: [sum(b[i] * c[i] ** n * A[i][j] for i in range(j + 1, S)) - b[j] * (1 - c[j] ** (n + 1)) / (n + 1)
             for j in range(S)] for n in range(0, 8)}
    for n in range(0, 8):
        supp = [j + 1 for j in range(S) if abs(d[n][j]) > tol]
        sums = [mp.nstr(d[n][I[0] - 1] + d[n][I[1] - 1], 3) for I in CLUSTERS]
        print(f"d_{n}: nonzero at {supp}; cluster sums {sums}")
    cI = [c[I[0] - 1] for I in CLUSTERS]
    X = {}
    for n in range(1, 7):
        for l in range(0, 6):
            X[(n, l)] = [d[n][I[0] - 1] * cI[k] ** l for k, I in enumerate(CLUSTERS)]
    print("D-side cluster vectors x_n o c^l (R^5), cumulative ranks by level n + l:")
    for lev in range(1, 7):
        vs = [X[(n, l)] for (n, l) in X if n + l <= lev and n <= 3]
        r, sv = rank(vs, tol)
        print(f"  n <= 3, n + l <= {lev}: {len(vs)} vectors, rank {r}; sv " + " ".join(mp.nstr(v, 2) for v in sv))
    Av = lambda v: [sum(A[i][j] * v[j] for j in range(i)) for i in range(S)]
    phi, Aphi = {}, {}
    for t in all_trees(9):
        v = [mp.mpf(1)] * S
        for u in t:
            v = [p * q for p, q in zip(v, Aphi[u])]
        phi[t] = v
        Aphi[t] = Av(v)
    Y = {t: [Aphi[t][I[0] - 1] - Aphi[t][I[1] - 1] for I in CLUSTERS] for t in phi}
    print("C-side cluster differences Y(w) (R^5), ranks by order |w|:")
    cum = []
    for m in range(1, 10):
        vs = [Y[t] for t in Y if order(t) == m]
        cum += vs
        r, sv = rank(vs, tol)
        rc, _ = rank(cum, tol)
        print(f"  |v| = {m}: {len(vs)} trees, rank {r}, cumulative {rc}; sv " + " ".join(mp.nstr(v, 2) for v in sv[:6]))
    # orthogonality check: <x_n o c^l, Y(w)> for n <= 3, with n + l + |w| <= 9
    worst = {}
    for (n, l), xv in X.items():
        if n > 3:
            continue
        for t, yv in Y.items():
            m = order(t)
            if n + l + m <= 9:
                val = abs(sum(p * q for p, q in zip(xv, yv)))
                key = (n + l, m)
                worst[key] = max(worst.get(key, 0), val)
    print("max |<x_n o c^l, Y(w)>| by (n + l, |w|):",
          {k: mp.nstr(v, 2) for k, v in sorted(worst.items())})


if __name__ == "__main__":
    main()
