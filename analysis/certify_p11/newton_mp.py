"""Gauss-Newton with high-precision Jacobians on all 3047 order conditions, all unknowns.
Each step: J (Arb, exact recursion via rkfast.Evaluator), M = J^T J (arb_mat), symmetric eigen-
decomposition of M in mpmath; minimum-norm step restricted to eigenvalues > tau^2 (sv > tau).
Prints the singular values (sqrt of eigenvalues) of J near zero and the residual per step.
Usage: python newton_mp.py POINT.json OUT.json DPS TAU STEPS"""
import json, sys, time
import numpy as np, mpmath as mp
import flint
from flint import arb, arb_mat
sys.path.insert(0, ".")
from rkfast import Evaluator

inp, out, DPS, TAU, STEPS = sys.argv[1], sys.argv[2], int(sys.argv[3]), float(sys.argv[4]), int(sys.argv[5])
flint.ctx.dps = DPS; mp.mp.dps = DPS
d = json.load(open(inp)); n = len(d["x"]); s = int(round((-1 + np.sqrt(1 + 8 * n)) / 2))
X = np.array([arb(v) for v in d["x"]], dtype=object)
ev = Evaluator(s, 11, dtype=object, one=arb(1))
t0 = time.time()
for it in range(STEPS + 1):
    r, J = ev.residual_jacobian(X)
    rmax = max(abs(float(v.mid())) for v in r)
    print(f"step {it}: max|r| {rmax:.3e}  ({time.time() - t0:.0f} s)", flush=True)
    if it == STEPS:
        break
    Jm = arb_mat([[J[i, j].mid() for j in range(n)] for i in range(J.shape[0])])
    rv = arb_mat([[v.mid()] for v in r])
    JT = Jm.transpose()
    M = JT * Jm; g = JT * rv
    Mm = mp.matrix([[mp.mpf(M[i, j].mid().str(DPS, radius=False)) for j in range(n)] for i in range(n)])
    E, Q = mp.eigsy(Mm)
    lam = [E[i] for i in range(n)]
    order_ = sorted(range(n), key=lambda i: -lam[i])
    svs = [mp.sqrt(abs(lam[i])) for i in order_]
    print("   sv near the gaps: " + " ".join(mp.nstr(v, 3) for v in svs[185:]), flush=True)
    gm = mp.matrix([mp.mpf(g[i, 0].mid().str(DPS, radius=False)) for i in range(n)])
    # adaptive rank: largest ratio gap among the singular values below TAU (TAU < 0: fixed cut -TAU)
    if TAU > 0:
        cand = [j for j in range(n - 1) if svs[j] < TAU and svs[j + 1] > 0]
        jbest = max(cand, key=lambda j: svs[j] / max(svs[j + 1], mp.mpf(10) ** (-DPS)))
        cut = svs[jbest] * mp.mpf("0.999")
        print(f"   adaptive cut after sv #{jbest + 1}: {mp.nstr(svs[jbest], 3)} -> {mp.nstr(svs[jbest + 1], 3)}", flush=True)
    else:
        cut = -TAU
    dx = mp.matrix(n, 1); k = 0
    for i in order_:
        if mp.sqrt(abs(lam[i])) >= cut:
            v = Q[:, i]; coef = (v.T * gm)[0] / lam[i]; dx += coef * v; k += 1
    print(f"   rank used {k}; |dx|_max {mp.nstr(max(abs(dx[i]) for i in range(n)), 3)}", flush=True)
    for i in range(n):
        X[i] = X[i] - arb(mp.nstr(dx[i], DPS + 5))
json.dump({"from": inp, "dps": DPS, "tau": TAU, "x": [X[i].mid().str(DPS, radius=False) for i in range(n)]},
          open(out, "w"))
