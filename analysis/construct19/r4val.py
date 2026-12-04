"""Constructor: is the value of d4.u (with d4.u dropped from the system) a function of the opening only?
Perturb c8 (c6, a65, a87 re-solved from row 9, COL1, COL2), solve the interior for two different choices of the
interior free parameters (ga1, a15_14, x1_0), and compare d4.u."""
import sys
import mpmath as mp
mp.mp.dps = 50
from linsys import params_from_point, opening, qvec, CL
from fullsys import Full, from_point, var_names
from seqsolve import plan, jac_cols
par, b12, b14, x1, z, A, b = params_from_point(sys.argv[1])
V0 = from_point(A, b); names = var_names()

class FullDrop(Full):
    def F(self, V):
        out = Full.F(self, V)
        k = self.eqnames.index("d4.u")
        self.d4u = out[k]
        self.eqnames = self.eqnames[:k] + self.eqnames[k + 1:]
        return out[:k] + out[k + 1:]
full = FullDrop()

def row9(V):
    p = {k: V[k] for k in ("c2", "c3", "c5", "c6", "c7", "c8", "a65", "a87")}
    A0, c = opening(p)
    q4 = qvec(A0, c, 4); X = [q4[j] for j in (3, 4, 5)]; Y = [A0[j][2] for j in (3, 4, 5)]
    v = [X[1]*Y[2]-X[2]*Y[1], X[2]*Y[0]-X[0]*Y[2], X[0]*Y[1]-X[1]*Y[0]]
    N = mp.matrix([[sum(v[k]*c[3+k]**m for k in range(3)), c[6]**m, c[7]**m, c[8]**(m+1)/(m+1)] for m in range(1, 5)])
    return mp.det(N) / max(abs(x) for x in v)
def open_eqs(V):
    F = Full.F(Full(), V); n = Full().eqnames if False else None
    return F
def solve_opening(V):
    V = dict(V)
    fu = Full()
    for it in range(8):
        def G(V):
            F = fu.F(V); nm = fu.eqnames
            return [F[nm.index("COL1")], F[nm.index("COL2")], row9(V)]
        g0 = G(V); h = mp.mpf(10) ** -25
        J = []
        for x in ("c6", "a65", "a87"):
            V2 = dict(V); V2[x] += h
            J.append([(a - bb) / h for a, bb in zip(G(V2), g0)])
        J = mp.matrix(J).T
        st = mp.lu_solve(J, mp.matrix(g0))
        for k, x in enumerate(("c6", "a65", "a87")):
            V[x] -= st[k]
    return V, max(abs(x) for x in G(V))
opening_n = ["c2", "c3", "c5", "c6", "c7", "c8", "a65", "a87"]
free_int = ["ga1", "a15_14", "x1_0"]
blocks = [opening_n + ["x1_4"] + free_int,
          ["a19_18"], ["a18_17", "a19_17", "x1_3"], ["g"], ["a17_16", "a18_16", "a19_16", "x1_2"],
          [f"a{i}_15" for i in range(16, 20)] + ["x1_1"] + [f"a{i}_14" for i in range(16, 20)] + ["b14"]]
used = set(x for B in blocks for x in B)
blocks.append([x for x in names if x not in used])
rep = plan(full, V0, blocks, check_affine=False, verbose=False)
def solve_seq(V, iters=8):
    V = dict(V)
    for k, B, E in rep[1:]:
        if not E: continue
        for it in range(iters if k == len(rep) - 1 else 1):
            F0, cols = jac_cols(full, V, B, mp.mpf(10) ** -35)
            J = mp.matrix([[cols[x][e] for x in B] for e in E])
            f = mp.matrix([F0[e] for e in E])
            step = mp.lu_solve(J.T * J, J.T * f)
            for bb, x in enumerate(B):
                V[x] -= step[bb]
        F1 = full.F(V)
        res = max(abs(F1[e]) for e in E)
    return V, res
for dc8 in (mp.mpf(0), mp.mpf(10) ** -6, -mp.mpf(10) ** -6, 2 * mp.mpf(10) ** -6):
    V = dict(V0); V["c8"] += dc8
    V, ro = solve_opening(V)
    vals = []
    for pert in (0, 1, 2):
        W = dict(V)
        if pert == 1: W["ga1"] *= 1 + mp.mpf(10) ** -4; W["x1_0"] *= 1 - mp.mpf(10) ** -4
        if pert == 2: W["a15_14"] *= 1 + mp.mpf(10) ** -4
        Ws, res = solve_seq(W)
        full.F(Ws)
        vals.append(full.d4u)
        print(f"dc8 {mp.nstr(dc8, 2)} pert {pert}: opening res {mp.nstr(ro, 2)}, last block res {mp.nstr(res, 2)}, z1 {mp.nstr(Ws['z1'], 12)}, b12 {mp.nstr(Ws['b12'], 10)}, d4.u {mp.nstr(full.d4u, 10)}", flush=True)
