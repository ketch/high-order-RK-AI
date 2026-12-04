"""Constructor: linearized consistency conditions of the linear system w.r.t. the parameters, at a C1 point.
G = L^T dF/dp, L = left null space of M (equations x unknowns), F(y; p) the residual map."""
import sys
import mpmath as mp
from linsys import System, params_from_point, S, CL
mp.mp.dps = 50
par, b12, b14, x1, z, Ap, bp = params_from_point(sys.argv[1])
def build(par, b12, b14, x1, z):
    return System(par, b12, b14, x1, z)
sy = build(par, b12, b14, x1, z)
M, r = sy.matrix()
y = []
for key in sy.idx:
    if key[0] == "a": y.append(Ap[key[1]][key[2]])
    elif key[0] == "al": y.append(Ap[key[1]][3] / sy.v[0])
    else: y.append(mp.mpf(0))
n = len(y); ne = 5
res0 = M * mp.matrix(y) - mp.matrix(r)
Me = M[:, n - ne:n]
g = mp.lu_solve(Me.T * Me, Me.T * (-res0))
for k in range(ne): y[n - ne + k] = g[k]
# left null space via SVD of M^T
Q, R = mp.qr(M, mode="full")
rk = M.cols   # full column rank was checked (test_linsys / rank_pkl)
print("diag R min:", mp.nstr(min(abs(R[i, i]) for i in range(M.cols)), 3))
L = Q[:, rk:]          # left null space of M (full column rank)
pnames = ["c3", "c5", "c6", "c7", "c8", "a65", "a87", "b12", "b14"] + [f"x1_{m}" for m in range(5)] + [f"z_{m}" for m in range(1, 5)]
def F_at(pv):
    p2 = dict(par)
    for k, nm in enumerate(["c3", "c5", "c6", "c7", "c8", "a65", "a87"]): p2[nm] = pv[k]
    s2 = build(p2, pv[7], pv[8], pv[9:14], [mp.mpf(1)] + list(pv[14:18]))
    return mp.matrix(s2.F(y))
p0 = [par[k] for k in ["c3", "c5", "c6", "c7", "c8", "a65", "a87"]] + [b12, b14] + list(x1) + list(z[1:])
F0 = F_at(p0)
print("max |F| at point:", mp.nstr(max(abs(v) for v in F0), 3))
h = mp.mpf(10) ** -20
cols = []
for k in range(len(p0)):
    pp = list(p0); pp[k] += h
    pm = list(p0); pm[k] -= h
    cols.append((F_at(pp) - F_at(pm)) / (2 * h))
dF = mp.matrix(M.rows, len(p0))
for k in range(len(p0)):
    for rr in range(M.rows): dF[rr, k] = cols[k][rr]
G = L.T * dF
Ug, Sgg, Vg = mp.svd_r(G)
print("singular values of G:", " ".join(mp.nstr(Sgg[i], 3) for i in range(min(G.rows, G.cols))))
rg = sum(1 for i in range(min(G.rows, G.cols)) if Sgg[i] > mp.mpf(10) ** -15)
print("rank G =", rg)
# null space of G in parameter space (directions preserving consistency)
print("parameter-space kernel of G (rows = basis vectors over", pnames, "):")
Vt = Vg if Vg.rows == G.cols else None
if Vt is None:
    _, _, Vt = mp.svd_r(G.T * G)
for k in range(rg, G.cols):
    print("  ", " ".join(mp.nstr(Vt[k, j], 3) for j in range(G.cols)))
Vg = Vt
# row space of G: which parameters are involved
for k in range(rg):
    print("cond", k, " ".join(f"{pnames[j]}:{mp.nstr(Vg[k, j], 2)}" for j in range(G.cols) if abs(Vg[k, j]) > 1e-8))

# ---- test the kernel directions: move parameters, re-solve, evaluate order conditions
from ordercheck import residuals
from linsys import qvec
def solve_at(pv):
    p2 = dict(par)
    for k, nm in enumerate(["c3", "c5", "c6", "c7", "c8", "a65", "a87"]): p2[nm] = pv[k]
    s2 = build(p2, pv[7], pv[8], pv[9:14], [mp.mpf(1)] + list(pv[14:18]))
    M2, r2 = s2.matrix()
    yy = mp.lu_solve(M2.T * M2, M2.T * mp.matrix(r2))
    res = max(abs(v) for v in (M2 * yy - mp.matrix(r2)))
    A2, al, ex = s2.tableau(list(yy))
    return s2, A2, res
def diag(s2, A2):
    c = s2.c
    o = residuals(A2, s2.b, 11, mp.mpf(0), mp.mpf(1))
    om = max(abs(v) for t, v in o)
    q4, q5 = qvec(A2, c, 4), qvec(A2, c, 5)
    Aq4 = [sum(A2[i][j] * q4[j] for j in range(i)) for i in range(S)]
    col = q5[6] * Aq4[7] - q5[7] * Aq4[6]
    x1 = s2.x1; z = s2.z
    zx = [sum(z[m] * x1[m] * c[I1] ** l for m, (I1, I2) in enumerate(CL)) for l in range(3)]
    return om, col, zx
eps = mp.mpf(10) ** -15
s2, A2, res = solve_at(p0)
om, col, zx = diag(s2, A2)
print("at point: lin res", mp.nstr(res, 3), "order", mp.nstr(om, 3), "collin", mp.nstr(col, 3), "z.x1c^l", [mp.nstr(v, 3) for v in zx])
for k in range(rg, G.cols):
    pv = [p0[j] + eps * Vg[k, j] for j in range(len(p0))]
    s2, A2, res = solve_at(pv)
    om, col, zx = diag(s2, A2)
    print("dir", k, "lin res", mp.nstr(res, 3), "order", mp.nstr(om, 3), "collin", mp.nstr(col, 3), "z.x1c^l", [mp.nstr(v, 3) for v in zx])
