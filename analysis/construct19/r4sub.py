"""Constructor: which equation groups determine the value of d4.u (i.e. its gradient w.r.t. the interior unknowns
lies in the row space of the subset's interior Jacobian)?  Opening fixed."""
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
k = eqn.index("d4.u")
gvec = mp.matrix([cols[x][k] for x in unk])
def test(keep):
    rows = [e for e in range(len(eqn)) if e != k and keep(eqn[e])]
    J = mp.matrix([[cols[x][e] for x in unk] for e in rows])
    # least squares: min || J^T y - g ||
    M = J * J.T
    U, S_, Vt = mp.svd_r(M)
    sv = [S_[i] for i in range(M.rows)]
    rhs = U.T * (J * gvec)
    y = mp.matrix(M.rows, 1)
    for i in range(M.rows):
        if sv[i] > mp.mpf(10) ** -60 * sv[0]:
            for r in range(M.rows): y[r] += Vt[i, r] * rhs[i] / sv[i]
    res = J.T * y - gvec
    return mp.nstr(mp.norm(res) / mp.norm(gvec), 3)
groups = {"all": lambda n: True}
drops = [["K2"], ["Wsum", "W.z"], ["x3.z"], ["ZX"], ["K1"], ["D1"], ["D3sum"], ["Y6q"], ["Y6al"], ["Y6u"], ["beta4"], ["d4.c5"],
         ["K2", "Wsum", "W.z", "x3.z", "ZX"], ["K2", "Wsum", "W.z", "x3.z", "ZX", "D1", "K1"], ["K2", "Wsum", "W.z", "x3.z", "ZX", "D1", "K1", "D3sum"],
         ["K2", "Wsum", "W.z", "x3.z", "ZX", "D1", "K1", "D3sum", "Y6"]]
print("all:", test(lambda n: True), flush=True)
for d in drops:
    print("drop", d, ":", test(lambda n, d=d: not any(n.startswith(x) for x in d)), flush=True)
