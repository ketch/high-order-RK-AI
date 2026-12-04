"""Constructor: sparse basis of the left null space of the linear system (consistency conditions), at a C1 point.
Reports for each basis vector the equations involved and whether it is a genuine condition on the parameters."""
import sys
import mpmath as mp
from linsys import System, params_from_point, S, CL
mp.mp.dps = 50
exec(open("consist.py").read().split("# ---- test")[0].split("Ug, Sgg")[0].replace('print("singular', '#'))
# L: 125 x 21 ; compute RREF of L^T (21 x 125) choosing pivots greedily for sparsity
LT = L.T
rows = [[LT[i, j] for j in range(LT.cols)] for i in range(LT.rows)]
names = sy.names
piv = []
R = [r[:] for r in rows]
nr = len(R)
col = LT.cols - 1
used = set()
# pivot from the END of the equation list (so that late equations are eliminated first)
for rr in range(nr):
    best = None
    for j in range(LT.cols - 1, -1, -1):
        if j in used: continue
        cand = max(range(rr, nr), key=lambda k: abs(R[k][j]))
        if abs(R[cand][j]) > 1e-20:
            best = (j, cand); break
    if best is None: break
    j, cand = best
    R[rr], R[cand] = R[cand], R[rr]
    pv = R[rr][j]
    R[rr] = [v / pv for v in R[rr]]
    for k in range(nr):
        if k != rr and abs(R[k][j]) > 0:
            f = R[k][j]
            R[k] = [a - f * b for a, b in zip(R[k], R[rr])]
    used.add(j)
for rr in range(nr):
    vec = mp.matrix(R[rr])
    gen = max(abs(v) for v in (vec.T * dF))
    sup = [(names[j], mp.nstr(R[rr][j], 3)) for j in range(LT.cols) if abs(R[rr][j]) > 1e-20]
    print(f"[{'GENUINE' if gen > 1e-15 else 'auto'} {mp.nstr(gen, 2)}]", " ".join(f"{a}:{b}" for a, b in sup))
