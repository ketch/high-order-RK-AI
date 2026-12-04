"""C2: how many equations beyond the structure (certifier, 2026-12-04).

At a refined point (C1 output), compute the singular values of
  J_S = Jacobian of the structural (design + emergent) equations of refine_struct.Design (mode 'full'),
        plus strong stage order (E(tau)_i = 0 for all trees with |tau| <= ord(i)),
  J   = [J_order; J_S]  (all 3047 order conditions added),
both with respect to the full tableau (190 unknowns). rank(J) - rank(J_S) is the number of independent
order conditions not implied to first order by the structure: the size of the nonlinear core.
Also: the same with the parameters c_2..c_8, b_12, b_14 fixed (9 extra rows), which gives the number of
A-unknowns left after the structure (as in linear_layer.py) and the local dimension at fixed parameters.
Usage: python c2_ranks.py POINT [--dps 60]
"""
import argparse
import sys

import numpy as np
import mpmath as mp

sys.path.insert(0, __file__.rsplit("/", 1)[0] if "/" in __file__ else ".")
from refine_struct import Design, IDX, M, S, load, to_mpf  # noqa: E402
from rkfast import Evaluator  # noqa: E402
from flint import arb_mat, ctx  # noqa: E402
from rkorder import all_trees, gamma, order  # noqa: E402


def strong_values(x):
    """E(tau)_i for all trees tau with 2 <= |tau| <= ord(i) (strong stage order; ord from the design, with
    ord = 5 for rows 9..19); E(tau) = A Phi(tau) - c^|tau| / gamma(tau). Works for real or complex x."""
    A = [[0] * S for _ in range(S)]
    for (i, j), k in IDX.items():
        A[i][j] = x[k]
    c = [sum(r) for r in A]
    ordr = [0, 1, 2, 3, 3, 3, 4, 4] + [5] * 11
    Aphi, out = {}, []
    for t in all_trees(5):
        v = [1] * S
        for u in t:
            v = [p * q for p, q in zip(v, Aphi[u])]
        Aphi[t] = [sum(A[i][j] * v[j] for j in range(i)) for i in range(S)]
        n = order(t)
        if n >= 2:
            for i in range(1, S):
                if n <= ordr[i]:
                    out.append(Aphi[t][i] - c[i] ** n / gamma(t))
    return out


def strong_jacobian(x):
    """complex-step Jacobian (exact up to h^2 = 1e-(2*dps/3) relative for these polynomials)."""
    h = mp.mpf(10) ** (-(mp.mp.dps // 2))
    v0 = strong_values(list(x))
    J = np.empty((len(v0), len(x)), dtype=object)
    for k in range(len(x)):
        xk = [mp.mpc(v) for v in x]
        xk[k] += mp.mpc(0, h)
        vk = strong_values(xk)
        for r in range(len(v0)):
            J[r, k] = vk[r].imag / h
    return v0, J


def spectrum(J, label):
    Ja = arb_mat(J.tolist())
    Hm = (Ja.transpose() * Ja).mid()
    H = mp.matrix([[to_mpf(Hm[i, j]) for j in range(Hm.ncols())] for i in range(Hm.nrows())])
    ev = sorted((abs(v) for v in mp.eigsy(H, eigvals_only=True)), reverse=True)
    sv = [mp.sqrt(v) for v in ev]
    ratios = [sv[i] / sv[i + 1] if sv[i + 1] > 0 else mp.inf for i in range(len(sv) - 1)]
    k = max(range(len(ratios)), key=lambda i: ratios[i]) + 1
    print(f"{label}: rank {k} of {len(sv)} (largest gap: {mp.nstr(sv[k - 1], 3)} | {mp.nstr(sv[k], 3)}); "
          f"largest {mp.nstr(sv[0], 3)}; kept tail: " + " ".join(mp.nstr(v, 2) for v in sv[max(0, k - 5):k]),
          flush=True)
    return k


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("point")
    ap.add_argument("--dps", type=int, default=60)
    args = ap.parse_args()
    mp.mp.dps = args.dps
    ctx.dps = args.dps
    x = np.array(load(args.point), dtype=object)
    D = Design(x, "full", mp.mpf("1e-40"))
    _, JS = D.evaluate(x)
    r, JO = Evaluator(S, 11, dtype=object, one=mp.mpf(1)).residual_jacobian(x)
    print("max |order residual| at this precision:", mp.nstr(max(abs(v) for v in r), 3), flush=True)
    P = np.empty((9, M + S), dtype=object)
    P[:] = mp.mpf(0)
    for t, i in enumerate(range(1, 8)):
        for j in range(i):
            P[t, IDX[(i, j)]] = mp.mpf(1)
    P[7, M + 11] = mp.mpf(1)
    P[8, M + 13] = mp.mpf(1)
    v0, JT = strong_jacobian(x)
    print("strong stage-order equations:", len(v0), "max |value|:", mp.nstr(max(abs(v) for v in v0), 3), flush=True)
    JS = np.vstack([JS, JT])
    kS = spectrum(JS, "structure only")
    kF = spectrum(np.vstack([JO, JS]), "structure + order conditions")
    kSP = spectrum(np.vstack([JS, P]), "structure, parameters fixed")
    kFP = spectrum(np.vstack([JO, JS, P]), "structure + order conditions, parameters fixed")
    print(f"family dimension {M + S - kF}; independent order conditions beyond the structure {kF - kS}; "
          f"with c_2..c_8, b_12, b_14 fixed: unknowns left after the structure {M + S - kSP}, "
          f"core rank {kFP - kSP}, local dimension {M + S - kFP}", flush=True)


if __name__ == "__main__":
    main()
