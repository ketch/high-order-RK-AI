"""C3: at which orders do the 25 core conditions (beyond the structure) arise? (certifier, 2026-12-04)

For m = 6..11: r(m) = rank([J_S; J_order(|t| <= m)]) - rank(J_S), where J_S is the structure Jacobian of
c2_ranks.py (design + emergent + strong stage order) and J_order(|t| <= m) the Jacobian of the order
conditions of order <= m. Also with the parameters c_2..c_8, b_12, b_14 fixed.
Ranks from the largest gap of the singular values (eigenvalues of J^T J at --dps digits).
Usage: python c3_levels.py POINT [--dps 50]
"""
import argparse
import sys

import numpy as np
import mpmath as mp

sys.path.insert(0, __file__.rsplit("/", 1)[0] if "/" in __file__ else ".")
from refine_struct import Design, IDX, M, S, load  # noqa: E402
from c2_ranks import strong_jacobian, spectrum  # noqa: E402
from rkfast import Evaluator  # noqa: E402
from rkorder import order  # noqa: E402
from flint import ctx  # noqa: E402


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
    JS = np.vstack([JS, JT])
    E = Evaluator(S, 11, dtype=object, one=mp.mpf(1))
    _, JO = E.residual_jacobian(x)
    ords = np.array([order(t) for t in E.trees])
    P = np.empty((9, M + S), dtype=object)
    P[:] = mp.mpf(0)
    for t, i in enumerate(range(1, 8)):
        for j in range(i):
            P[t, IDX[(i, j)]] = mp.mpf(1)
    P[7, M + 11] = mp.mpf(1)
    P[8, M + 13] = mp.mpf(1)
    k0 = spectrum(JS, "structure")
    k0p = spectrum(np.vstack([JS, P]), "structure, parameters fixed")
    for m in range(6, 12):
        rows = JO[ords <= m]
        k = spectrum(np.vstack([JS, rows]), f"structure + order <= {m}")
        kp = spectrum(np.vstack([JS, P, rows]), f"structure + order <= {m}, parameters fixed")
        print(f"ORDER <= {m}: core rank {k - k0}; with parameters fixed {kp - k0p}", flush=True)


if __name__ == "__main__":
    main()
