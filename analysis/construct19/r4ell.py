"""Constructor: the left null vector of the interior Jacobian that produces R4 (4th opening relation), and its support."""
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
opn = ["c3", "c5", "c6", "c7", "c8", "a65", "a87"]
unk = [x for x in names if x not in opn + ["c2"]]
Ju = mp.matrix([[cols[x][e] for x in unk] for e in range(len(eqn))])
Jo = mp.matrix([[cols[x][e] for x in opn] for e in range(len(eqn))])
Q, R = mp.qr(Ju, mode="full")
diag = [abs(R[i, i]) for i in range(min(R.rows, R.cols))]
# rank via SVD of Ju
sv = mp.svd_r(Ju, compute_uv=False)
sv = sorted([sv[i] for i in range(len(sv))], reverse=True)
rk = sum(1 for v in sv if v > mp.mpf(10) ** -30 * sv[0])
print("Ju:", Ju.rows, "x", Ju.cols, "rank", rk, "tail sv:", " ".join(mp.nstr(v, 2) for v in sv[rk - 3:rk + 3]))
# left null space via SVD of Ju^T Ju complement: use U from svd of Ju (full)
U, S_, Vt = mp.svd_r(Ju * Ju.T)
ev = [S_[i] for i in range(Ju.rows)]
L = [[U[e, i] for e in range(Ju.rows)] for i in range(Ju.rows) if ev[i] < mp.mpf(10) ** -40 * ev[0]]
print("left null dim:", len(L))
G = mp.matrix([[sum(l[e] * Jo[e, k] for e in range(Ju.rows)) for k in range(len(opn))] for l in L])
Ug, Sg, Vg = mp.svd_r(G)
print("opening-normal singular values:", " ".join(mp.nstr(Sg[i], 3) for i in range(min(G.rows, G.cols))))
# combinations of left null vectors giving the opening normals: rows of Ug^T * L
nn = sum(1 for i in range(min(G.rows, G.cols)) if Sg[i] > 1e-20)
for i in range(nn):
    ell = [sum(Ug[k, i] * L[k][e] for k in range(len(L))) for e in range(Ju.rows)]
    nv = [sum(ell[e] * Jo[e, k] for e in range(Ju.rows)) for k in range(len(opn))]
    big = max(abs(x) for x in ell)
    sup = sorted([(abs(ell[e]) / big, eqn[e]) for e in range(Ju.rows) if abs(ell[e]) > 1e-12 * big], reverse=True)
    print(f"normal {i}: sigma {mp.nstr(Sg[i], 3)}; opening normal", " ".join(f"{o}:{mp.nstr(x, 3)}" for o, x in zip(opn, nv)))
    print("   support (", len(sup), "eqs ):", " ".join(f"{n}:{mp.nstr(w, 2)}" for w, n in sup[:60]))
