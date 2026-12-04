"""C3: does the structure alone (without the 25 core conditions) force the 4 relations among the opening
parameters c_3, c_5..c_8, a_65, a_87? Rank of the projection onto these 7 parameters of the tangent space of
(a) the structured variety W (null space of J_S, as in c2_ranks.py) and (b) the family (null space of [J_order; J_S]).
Usage: python c3_openproj.py POINT [--dps 50]   (certifier, 2026-12-04)"""
import argparse, sys
import numpy as np, mpmath as mp
sys.path.insert(0, __file__.rsplit("/", 1)[0] if "/" in __file__ else ".")
from refine_struct import Design, IDX, M, S, load, to_mpf
from c2_ranks import strong_jacobian
from rkfast import Evaluator
from flint import arb_mat, ctx

def null(J, dim_expected=None):
    Ja = arb_mat(J.tolist()); Hm = (Ja.transpose() * Ja).mid()
    H = mp.matrix([[to_mpf(Hm[i, j]) for j in range(Hm.ncols())] for i in range(Hm.nrows())])
    ev, Q = mp.eigsy(H)
    order = sorted(range(len(ev)), key=lambda i: abs(ev[i]))
    sv = [mp.sqrt(abs(ev[i])) for i in order]
    k = max(range(len(sv) - 1), key=lambda i: sv[i + 1] / max(sv[i], mp.mpf(10) ** -300)) + 1
    print("null dimension", k, "gap", mp.nstr(sv[k - 1], 3), "|", mp.nstr(sv[k], 3), flush=True)
    return [[Q[j, order[t]] for t in range(k)] for j in range(M + S)]

ap = argparse.ArgumentParser(); ap.add_argument("point"); ap.add_argument("--dps", type=int, default=50); a = ap.parse_args()
mp.mp.dps = a.dps; ctx.dps = a.dps
x = np.array(load(a.point), dtype=object)
D = Design(x, "full", mp.mpf("1e-35")); _, JS = D.evaluate(x); _, JT = strong_jacobian(x); JS = np.vstack([JS, JT])
_, JO = Evaluator(S, 11, dtype=object, one=mp.mpf(1)).residual_jacobian(x)
def proj(N):
    rows = []
    for i in (2, 4, 5, 6, 7):
        rows.append([sum(N[IDX[(i, j)]][t] for j in range(i)) for t in range(len(N[0]))])
    rows.append(N[IDX[(5, 4)]]); rows.append(N[IDX[(7, 6)]])
    sv = mp.svd_r(mp.matrix(rows), compute_uv=False)
    return sorted([sv[i] for i in range(len(sv))], reverse=True)
for lab, J in (("structure W", JS), ("family", np.vstack([JO, JS]))):
    N = null(J)
    print(lab, ": projection onto (c3, c5, c6, c7, c8, a65, a87) singular values", " ".join(mp.nstr(v, 3) for v in proj(N)), flush=True)
