"""High-precision refinement on the STRUCTURED system G (build_G.System with every scalar key as its
own equation), then an independent check of all order conditions with rkfast's tree recursion.

G = S0 (stage-order atom equations) + S1 (declared D-defect zeros) + B(11) + every kept scalar key.
By the exact normal form (reduce.py), G = 0 implies all 3047 order conditions of order <= 11.
Chart: float Jacobian of G (complex step), rank r at the largest singular-value gap, pivoted QR ->
r free variables (others fixed at their float values = exact dyadics). Chord least-squares steps on
ALL equations of G in Arb at DPS digits. Writes OUT.json (variables, values, chart, history).
Usage: python refine_G.py FILE q-string OUT.json [DPS] [maxsteps]
  q-string: stage orders of stages 2..s, e.g. 12333444455555555555 (stage 1 is exact)."""
import json
import sys
import time

import numpy as np
import scipy.linalg as sl
import flint
from flint import arb

sys.path.insert(0, ".")
from build_G import System, load
from fractions import Fraction

fn, qs, out = sys.argv[1], sys.argv[2], sys.argv[3]
DPS = int(sys.argv[4]) if len(sys.argv) > 4 else 120
maxsteps = int(sys.argv[5]) if len(sys.argv) > 5 else 60
flint.ctx.dps = DPS
A, b = load(fn)
s = len(b)
q = [99] + [int(ch) for ch in qs]
assert len(q) == s
c = A.sum(1)
eta_zero = {m: frozenset(j for j in range(s) if abs((A.T @ (b * c ** m) - b * (1 - c ** (m + 1)) / (m + 1))[j]) < 1e-9)
            for m in range(10)}
G = System(A, b, q, use_D=True, eta_zero=eta_zero)
G.S3 = [{k: Fraction(1)} for k in G.keys]          # every key is its own equation
v0 = G.point(A, b)
g0 = np.array([float(z) for z in G.evaluate(v0)])
J = G.jac_cstep(v0)
sv = np.linalg.svd(J, compute_uv=False)
ratio = sv[:-1] / sv[1:]
k = int(np.argmax(ratio)); rank = k + 1
print(f"{fn}: G {J.shape}, float max|G| {np.max(np.abs(g0)):.2e}; rank {rank} at the largest gap "
      f"{sv[k]:.2e} -> {sv[k + 1]:.2e}; sv near: " + " ".join(f"{x:.1e}" for x in sv[max(0, k - 4):k + 4]), flush=True)
_, _, pc = sl.qr(J, pivoting=True, mode="economic")
free = np.sort(pc[:rank])
Q, R = np.linalg.qr(J[:, free])
X = [arb(float(x)) for x in v0]
zero, one = arb(0), arb(1)
t0 = time.time()
hist = []
for it in range(maxsteps):
    r = G.evaluate(X, zero, one)
    rm = np.array([float(z.mid()) for z in r])
    hist.append(float(np.max(np.abs(rm))))
    print(f"step {it}: max|G| {hist[-1]:.3e}  ({time.time() - t0:.0f} s)", flush=True)
    if hist[-1] < 10.0 ** (-(DPS - 20)):
        break
    if it >= 4 and hist[-1] > 0.1 * hist[-2]:
        print("STALL", flush=True)
        break
    dy = sl.solve_triangular(R, Q.T @ rm)
    for j, d in zip(free, dy):
        X[j] = X[j] - arb(float(d))
# independent check: all order conditions with rkfast (tree recursion), full 231-vector in Arb
from rkfast import Evaluator
Af, bf = G.unpack(X, zero)
il = np.tril_indices(s, -1)
xfull = np.array(list(Af[il]) + list(bf), dtype=object)
ev = Evaluator(s, 11, dtype=object, one=one)
F = ev.residual(xfull)
Fm = max(abs(float(z.mid())) for z in F)
print(f"order conditions (rkfast, 3047 trees) at the refined point: max|r| {Fm:.3e}", flush=True)
json.dump({"file": fn, "q": q, "dps": DPS, "rank": rank, "free": free.tolist(), "hist": hist,
           "vars": [list(map(int, v[1:])) if v[0] == "a" else [int(v[1])] for v in G.vars],
           "var_kind": [v[0] for v in G.vars],
           "x": [z.mid().str(DPS, radius=False) for z in X], "max_G": hist[-1], "max_F": Fm}, open(out, "w"))
