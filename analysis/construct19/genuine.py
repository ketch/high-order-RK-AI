"""Constructor: number of genuine (parameter-dependent) consistency conditions in the last block of a plan.
Perturb each free parameter, solve blocks sequentially, and collect the least-squares residual of the last block."""
import sys
import mpmath as mp
mp.mp.dps = 60
from linsys import params_from_point
from fullsys import Full, from_point, var_names
from seqsolve import plan, jac_cols
par, b12, b14, x1, z, A, b = params_from_point(sys.argv[1])
V0 = from_point(A, b); full = Full(); names = var_names()
opening = ["c2", "c3", "c5", "c6", "c7", "c8", "a65", "a87"]
free_int = sys.argv[2].split(",")
b6 = [f"a{i}_13" for i in range(14, 20)] + ["x1_0"] + [f"a{i}_12" for i in range(14, 20)] + ["b12"]
b6 = [x for x in b6 if x not in free_int]
blocks = [opening + ["x1_4"] + free_int,
          ["a19_18"], ["a18_17", "a19_17", "x1_3"], ["g"], ["a17_16", "a18_16", "a19_16", "x1_2"],
          [f"a{i}_15" for i in range(16, 20)] + ["x1_1"] + [f"a{i}_14" for i in range(16, 20)] + ["b14"],
          b6, ["z0", "z2", "z3", "z4"] if "z1" in free_int else ["z0", "z1", "z2", "z3", "z4"]]
used = set(x for B in blocks for x in B)
blocks.append([x for x in names if x not in used])
rep = plan(full, V0, blocks, check_affine=False, verbose=True)

def solve_seq(V):
    V = dict(V)
    for k, B, E in rep[1:]:
        F0, cols = jac_cols(full, V, B, mp.mpf(10) ** -35)
        J = mp.matrix([[cols[x][e] for x in B] for e in E])
        f = mp.matrix([F0[e] for e in E])
        step = mp.lu_solve(J.T * J, J.T * f)
        for bb, x in enumerate(B):
            V[x] -= step[bb]
        F1 = full.F(V)
        last = mp.matrix([F1[e] for e in E])
    return V, last
Vb, rb = solve_seq(V0)
print("base last-block residual", mp.nstr(max(abs(x) for x in rb), 3))
eps = mp.mpf(10) ** -20
cols_ = []
for x in blocks[0]:
    V = dict(V0); V[x] += eps
    Vs, r = solve_seq(V)
    cols_.append([v / eps for v in r])
    print(x, "residual/eps max", mp.nstr(max(abs(v) for v in cols_[-1]), 3), flush=True)
G = mp.matrix(cols_).T
sv = mp.svd_r(G, compute_uv=False)
print("singular values of the condition map:", " ".join(mp.nstr(sv[i], 3) for i in range(len(sv))))
