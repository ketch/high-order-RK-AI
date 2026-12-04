"""Constructor: is a given set of 7 variables a chart (transversal coordinates) on the family at a C1 point?"""
import sys
import mpmath as mp
mp.mp.dps = 50
from linsys import params_from_point
from fullsys import Full, from_point, var_names
from seqsolve import jac_cols
par, b12, b14, x1, z, A, b = params_from_point(sys.argv[1])
V = from_point(A, b); full = Full(); names = var_names()
F0, cols = jac_cols(full, V, names, mp.mpf(10) ** -25)
J = mp.matrix([[cols[x][e] for x in names] for e in range(len(F0))])
_, Sg, Vt = mp.svd_r(J.T * J)
ev = [Sg[i] for i in range(len(names))]
ker = [i for i in range(len(names)) if ev[i] < mp.mpf(10) ** -40 * ev[0]]
print("family dim", len(ker))
for chart in [["c2", "c3", "c5", "c7", "b12", "b14", "z1"], ["c2", "c3", "c5", "c7", "b12", "b14", "z2"],
              ["c2", "c3", "c5", "c7", "b12", "b14", "x1_0"], ["c2", "c3", "c5", "c7", "b12", "b14", "a19_18"],
              ["c2", "c3", "c5", "c6", "b12", "b14", "z1"], ["c2", "c3", "c5", "c8", "b12", "b14", "z1"]]:
    T = mp.matrix([[Vt[i, names.index(x)] for x in chart] for i in ker])
    sv = mp.svd_r(T, compute_uv=False)
    print(chart, "singular values:", " ".join(mp.nstr(sv[i], 3) for i in range(len(sv))))
