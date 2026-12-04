"""Constructor: interior charts with the opening fixed, with/without d4.u."""
import sys
import mpmath as mp
mp.mp.dps = 50
from linsys import params_from_point
from fullsys import Full, from_point, var_names
from seqsolve import jac_cols
par, b12, b14, x1, z, A, b = params_from_point(sys.argv[1])
V = from_point(A, b); full = Full(); names = var_names()
F0, cols = jac_cols(full, V, names, mp.mpf(10) ** -25)
eqn = full.eqnames
opn = ["c2", "c3", "c5", "c6", "c7", "c8", "a65", "a87"]
unk = [x for x in names if x not in opn]
for drop in ([], ["d4.u"]):
    rows = [e for e in range(len(eqn)) if eqn[e] not in drop]
    J = mp.matrix([[cols[x][e] for x in unk] for e in rows])
    _, Sg, Vt = mp.svd_r(J.T * J)
    ev = [Sg[i] for i in range(len(unk))]
    ker = [i for i in range(len(unk)) if ev[i] < mp.mpf(10) ** -40 * ev[0]]
    print("drop", drop, "interior dim with opening fixed:", len(ker))
    for chart in [["x1_0", "x1_1", "x1_2", "x1_3"], ["z1", "z2", "z3", "z4"], ["b12", "b14"], ["x1_0", "x1_1", "x1_2"], ["x1_1", "x1_2", "x1_3"], ["b12", "b14", "z1"], ["b12", "b14", "x1_0"], ["ga1", "g"]]:
        T = mp.matrix([[Vt[i, unk.index(x)] for x in chart] for i in ker])
        sv = mp.svd_r(T, compute_uv=False)
        print("  ", chart, " ".join(mp.nstr(sv[i], 3) for i in range(len(sv))))
