"""C2: defect spaces at a refined lob19 point (certifier, 2026-12-04).

Notation: trees t are tuples of children (rkorder.py); |t| = number of vertices, gamma(t) = density.
  Phi(t)_i = prod over children u of (A Phi(u))_i   (Phi(leaf) = 1), so b^T Phi(t) = 1/gamma(t) is the order condition.
  E(t) = A Phi(t) - c^|t| / gamma(t)                  (Stepanov's Q(t); E(leaf) = q_1 = 0, E([.]) = q_2, ...)
  D(t) = (b o Phi(t))^T A - b o (1 - c^|t|) / gamma(t) (Stepanov's D(t); D(leaf) = d_0, D([.]) = d_1, ...)
Order p holds iff B(p) and D(t) Phi(t') = 0 for |t| + |t'| <= p (Stepanov 2025, Sec. 2).
For each order k this reports: the numerical rank of {E(t): |t| = k} and of the cumulative set |t| <= k, the
rows on which they are nonzero, and the same restricted to each node cluster; likewise for D(t) and columns.
A value counts as zero below --zero (default 1e-40; refined points have residual ~1e-95).
Usage: python spaces.py POINT [--dps 60] [--kmax 10]
"""
import argparse
import sys

import mpmath as mp

sys.path.insert(0, __file__.rsplit("/", 1)[0] if "/" in __file__ else ".")
from rkorder import all_trees, gamma, order  # noqa: E402

S = 19
CLUSTERS = [(12, 13), (14, 15), (9, 16), (10, 17), (11, 18)]


def load(path):
    vals = [mp.mpf(l.split()[0]) for l in open(path) if l.strip() and not l.startswith("#")]
    A = [[mp.mpf(0)] * S for _ in range(S)]
    k = 0
    for i in range(S):
        for j in range(i):
            A[i][j] = vals[k]
            k += 1
    return A, vals[k:k + S]


def rank(vecs, tol):
    if not vecs:
        return 0
    Mx = mp.matrix(vecs)
    sv = mp.svd_r(Mx, compute_uv=False)
    big = max(sv) if len(sv) else 0
    return sum(1 for v in sv if v > tol * max(big, 1))


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("point")
    ap.add_argument("--dps", type=int, default=60)
    ap.add_argument("--kmax", type=int, default=10)
    ap.add_argument("--zero", type=float, default=1e-40)
    args = ap.parse_args()
    mp.mp.dps = args.dps
    tol = mp.mpf(args.zero)
    A, b = load(args.point)
    c = [sum(r) for r in A]
    Av = lambda v: [sum(A[i][j] * v[j] for j in range(i)) for i in range(S)]
    phi, Aphi = {}, {}
    for t in all_trees(args.kmax):
        v = [mp.mpf(1)] * S
        for u in t:
            v = [x * y for x, y in zip(v, Aphi[u])]
        phi[t] = v
        Aphi[t] = Av(v)
    E, D = {}, {}
    for t in phi:
        n, g = order(t), gamma(t)
        E[t] = [Aphi[t][i] - c[i] ** n / g for i in range(S)]
        bp = [b[i] * phi[t][i] for i in range(S)]
        D[t] = [sum(bp[i] * A[i][j] for i in range(j + 1, S)) - b[j] * (1 - c[j] ** n) / g for j in range(S)]
    for name, V in (("E (C side, rows)", E), ("D (D side, columns)", D)):
        print(f"== {name}")
        cum = []
        for k in range(1, args.kmax + 1):
            vs = [V[t] for t in V if order(t) == k]
            cum += vs
            supp = sorted({i + 1 for v in vs for i in range(S) if abs(v[i]) > tol})
            line = f"order {k:2d}: {len(vs):4d} trees, rank {rank(vs, tol)}, cumulative rank {rank(cum, tol)}; nonzero at {supp}"
            print(line, flush=True)
            cl = []
            for I in CLUSTERS:
                sub = [[v[i - 1] for i in I] for v in vs]
                subc = [[v[i - 1] for i in I] for v in cum]
                cl.append(f"{I}: {rank(sub, tol)}/{rank(subc, tol)}")
            print("      cluster ranks (order k / cumulative):", "  ".join(cl), flush=True)


if __name__ == "__main__":
    main()
