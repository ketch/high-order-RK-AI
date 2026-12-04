"""C3 (first step): which 7 natural parameters are local coordinates on the 7-dimensional family (certifier,
2026-12-04).

At a refined point, the tangent space T (190 x 7) of the solution set inside the design is the null space of
[J_order; J_structure] (as in c2_ranks.py). For every 7-subset of the candidate parameters
  c_2, c_3, c_5, c_6, c_7, c_8 (nodes = row sums), b_12, b_14, a_65, a_87
the smallest singular value of the 7 x 7 matrix (rows of T for those coordinates) is reported (after
normalizing T to orthonormal columns); a value near 0 means that subset is not a chart.
Usage: python c3_charts.py POINT [--dps 50]
"""
import argparse
import itertools
import sys

import numpy as np
import mpmath as mp

sys.path.insert(0, __file__.rsplit("/", 1)[0] if "/" in __file__ else ".")
from refine_struct import Design, IDX, M, S, load, to_mpf  # noqa: E402
from c2_ranks import strong_jacobian  # noqa: E402
from rkfast import Evaluator  # noqa: E402
from flint import arb_mat, ctx  # noqa: E402


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("point")
    ap.add_argument("--dps", type=int, default=50)
    args = ap.parse_args()
    mp.mp.dps = args.dps
    ctx.dps = args.dps
    x = np.array(load(args.point), dtype=object)
    D = Design(x, "full", mp.mpf("1e-35"))
    _, JS = D.evaluate(x)
    _, JT = strong_jacobian(x)
    _, JO = Evaluator(S, 11, dtype=object, one=mp.mpf(1)).residual_jacobian(x)
    J = np.vstack([JO, JS, JT])
    Ja = arb_mat(J.tolist())
    Hm = (Ja.transpose() * Ja).mid()
    H = mp.matrix([[to_mpf(Hm[i, j]) for j in range(Hm.ncols())] for i in range(Hm.nrows())])
    ev, Q = mp.eigsy(H)
    order = sorted(range(len(ev)), key=lambda i: abs(ev[i]))
    print("smallest sqrt-eigenvalues:", " ".join(mp.nstr(mp.sqrt(abs(ev[i])), 2) for i in order[:9]), flush=True)
    null = order[:7]
    rows = {}
    for name, i in (("c2", 1), ("c3", 2), ("c5", 4), ("c6", 5), ("c7", 6), ("c8", 7)):
        rows[name] = [sum(Q[IDX[(i, j)], k] for j in range(i)) for k in null]
    rows["b12"] = [Q[M + 11, k] for k in null]
    rows["b14"] = [Q[M + 13, k] for k in null]
    rows["a65"] = [Q[IDX[(5, 4)], k] for k in null]
    rows["a87"] = [Q[IDX[(7, 6)], k] for k in null]
    res = []
    for sub in itertools.combinations(rows, 7):
        sv = mp.svd_r(mp.matrix([rows[n] for n in sub]), compute_uv=False)
        res.append((min(sv), sub))
    res.sort(key=lambda r: -r[0])
    for v, sub in res[:12]:
        print(f"{mp.nstr(v, 3):>10}  {' '.join(sub)}")
    print("...")
    for v, sub in res[-5:]:
        print(f"{mp.nstr(v, 3):>10}  {' '.join(sub)}")
    # which single relations: singular vectors of the 10 x 7 matrix (left null space = linear relations)
    Mx = mp.matrix([rows[n] for n in rows])
    U, Sg, V = mp.svd_r(Mx, full_matrices=True)
    print("singular values of the 10 x 7 projection:", " ".join(mp.nstr(Sg[k], 3) for k in range(len(Sg))))
    # left null space: columns of U beyond rank 7 (relations among the 10 parameter differentials)
    names = list(rows)
    for k in range(7, 10):
        coef = [U[r, k] for r in range(10)]
        big = max(abs(cf) for cf in coef)
        print("relation:", " ".join(f"{mp.nstr(cf / big, 3)}*d{n}" for cf, n in zip(coef, names) if abs(cf) > big * mp.mpf("1e-20")))


if __name__ == "__main__":
    main()
