"""Tangent space of the structured (11,18) family at a refined point (certifier18, 2026-12-04).

Notation as in refine_struct18.py. Parameters P = (c_2..c_7, b_10, b_12, b_14) (stage numbers 1-based).
J = Jacobian of (3047 order conditions; design equations with the structure detected at tol) w.r.t. the 171
tableau entries. Family tangent space T = numerical null space of J (eigenvalues of J^T J below 1e-50 relative).
Reports: dim T; singular values of the projection P(T) (rank = number of free parameters); the parameter
combinations that are constant on the family (left singular vectors of P(T) with zero singular value);
for every 5-element subset of P whose projection has full rank, its smallest singular value.
Usage: python tangent18.py POINT [--o7 4] [--tol 1e-40]
"""
import itertools
import sys

import numpy as np
import mpmath as mp

sys.path.insert(0, __file__.rsplit("/", 1)[0] if "/" in __file__ else ".")
import refine_struct18 as R  # noqa: E402
from rkfast import Evaluator  # noqa: E402
from flint import arb_mat, ctx  # noqa: E402


def main():
    o7 = int(sys.argv[sys.argv.index("--o7") + 1]) if "--o7" in sys.argv else 4
    tol = mp.mpf(sys.argv[sys.argv.index("--tol") + 1]) if "--tol" in sys.argv else mp.mpf("1e-40")
    R.ORDER[6] = o7
    mp.mp.dps = 110
    ctx.dps = 110
    x = np.array(R.load(sys.argv[1]), dtype=object)
    D = R.Design(x, "full", tol)
    E = Evaluator(R.S, 11, dtype=object, one=mp.mpf(1))
    r1, J1 = E.residual_jacobian(x)
    r2, J2 = D.evaluate(x)
    print("max |order res|", mp.nstr(max(abs(v) for v in r1), 3), " max |design res|",
          mp.nstr(max(abs(v) for v in r2), 3), " design equations", len(r2), flush=True)
    J = np.vstack([J1, J2])
    Ja = arb_mat(J.tolist())
    Hm = (Ja.transpose() * Ja).mid()
    mp.mp.dps = 60
    H = mp.matrix([[R.to_mpf(Hm[i, j]) for j in range(Hm.ncols())] for i in range(Hm.nrows())])
    ev, Q = mp.eigsy(H)
    order = sorted(range(len(ev)), key=lambda i: -abs(ev[i]))
    e = [abs(ev[i]) for i in order]
    k = sum(1 for v in e if v > e[0] * mp.mpf(10) ** -50)
    print("rank", k, "family dimension", len(x) - k, "; singular values at the cut:",
          " ".join(mp.nstr(mp.sqrt(v), 2) for v in e[k - 3:k]), "|",
          " ".join(mp.nstr(mp.sqrt(v), 2) for v in e[k:k + 3]), flush=True)
    N = [[Q[j, i] for i in order[k:]] for j in range(len(x))]
    dim = len(order) - k
    names, P = [], []
    for i in range(1, 7):
        names.append(f"c{i + 1}")
        P.append([sum(N[R.IDX[(i, j)]][t] for j in range(i)) for t in range(dim)])
    for i in (9, 11, 13):
        names.append(f"b{i + 1}")
        P.append(N[R.M + i])
    Pm = mp.matrix(P)
    U, sv, V = mp.svd_r(Pm)
    sv = [sv[i] for i in range(len(sv))]
    print("projection onto", names, ": singular values", " ".join(mp.nstr(v, 3) for v in sv), flush=True)
    rk = sum(1 for v in sv if v > mp.mpf("1e-30"))
    print("free parameters (rank of the projection):", rk, flush=True)
    # parameter combinations constant on the family: vectors y with y^T P = 0
    Hp = Pm * Pm.T
    evp, Qp = mp.eigsy(Hp)
    for i in range(len(names)):
        if abs(evp[i]) < mp.mpf("1e-60"):
            y = [Qp[m, i] for m in range(len(names))]
            big = max(abs(v) for v in y)
            print("constant combination:", " ".join(f"{mp.nstr(v / big, 6)}*{nm}" for v, nm in zip(y, names)
                                                    if abs(v / big) > 1e-20), flush=True)
    if rk < dim:
        print("family moves at fixed parameters in", dim - rk, "directions", flush=True)
    if rk > 0:
        out = []
        for sub in itertools.combinations(range(len(names)), rk):
            Ms = mp.matrix([P[i] for i in sub])
            s = mp.svd_r(Ms, compute_uv=False)
            out.append((min(s[i] for i in range(rk)), [names[i] for i in sub]))
        out.sort(key=lambda z: -z[0])
        print("best coordinate subsets (smallest singular value):")
        for v, nm in out[:12]:
            print("  ", nm, mp.nstr(v, 3))
    if rk == dim:
        derivs(P, names)



def derivs(P, names, coords=("c2", "c4", "c5", "b10", "b14")):
    """derivatives of every parameter w.r.t. the coordinates along the family: P_all * P_coords^-1."""
    ix = [names.index(nm) for nm in coords]
    Pc = mp.matrix([P[i] for i in ix])
    inv = mp.inverse(Pc)                     # tangent vectors v = N y; coordinates = Pc y
    for i, nm in enumerate(names):
        row = mp.matrix([P[i]]) * inv       # d(param)/d(coords)
        print(f"d{nm}/d{coords}:", " ".join(mp.nstr(row[0, k], 6) for k in range(len(coords))), flush=True)


if __name__ == "__main__":
    main()
