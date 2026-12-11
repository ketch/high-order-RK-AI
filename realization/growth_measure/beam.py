"""Beam search in the generic game (gen.py): systems admissible at k with few stages.

usage: python3 beam.py k B seed lam [maxdepth [out.json [clo chi [special]]]]
special=1: also try the special nodes of gen.special_nodes (where dim W_x(H) drops), for their H only.
key of a state = cost + lam * (sum of dim U[j]) / (k+1), cost = number of stages with order in [clo, chi]
(default clo=0, chi=k-1: cost = d_k; clo=K, chi=K+1 with k=K+2: cost = d_(K+2) - d_K).
With a window other than the default the search continues 2(k+1) stages past the first solution.
Prints the best system found: number of stages, d_0..d_k, orders, and saves it as JSON.
"""
import sys
import json
import time
import numpy as np
from gen import Game, special_nodes

k, B, seed, lam = int(sys.argv[1]), int(sys.argv[2]), int(sys.argv[3]), float(sys.argv[4])
maxdepth = int(sys.argv[5]) if len(sys.argv) > 5 else 4 * (k + 1) ** 2
out = sys.argv[6] if len(sys.argv) > 6 else None
clo, chi = (int(sys.argv[7]), int(sys.argv[8])) if len(sys.argv) > 8 else (0, k - 1)
default = (clo == 0 and chi == k - 1)
SPECIAL = int(sys.argv[9]) if len(sys.argv) > 9 else 0
costf = lambda c: sum(1 for o in c.orders if clo <= o <= chi)
g0 = Game(k, seed)
rng = np.random.default_rng(seed + 1000)
beam = [g0]
t0 = time.time()
best = None
for depth in range(1, maxdepth + 1):
    children = {}
    for g in beam:
        cands = [int(rng.integers(1, 2**28 - 100))]
        if 0 not in g.nodes:
            cands.append(0)
        spec = {}
        if SPECIAL:
            for H in range(1, k + 1):
                for x in special_nodes(g, H, rng):
                    spec.setdefault(x, []).append(H)
        for x in cands + sorted(spec):
            for H in (range(k + 1) if x not in spec else spec[x]):
                if g.U[H].shape[0] == 0:
                    continue
                for L in range(H + 1):
                    r = g.try_move(x, H, L)
                    if r is None:
                        continue
                    newU, h = r
                    dims = tuple(u.shape[0] for u in newU)
                    cost = costf(g) + (1 if clo <= h <= chi else 0)
                    sig = (dims, cost, tuple(sorted(g.orders + [h])))
                    if sig in children:
                        continue
                    c = g.copy()
                    c.apply(x, newU, h)
                    children[sig] = c
    if not children:
        break
    done = [c for c in children.values() if c.U[k].shape[0] == 0]
    if done:
        dd = min(done, key=costf)
        if best is None or costf(dd) < costf(best):
            best = dd
        if default:
            break
        for c in done:
            children = {s_: c_ for s_, c_ in children.items() if c_.U[k].shape[0] != 0}
    if best is not None and (len(best.orders) + 2 * (k + 1) < depth):
        break
    if best is not None:
        children = {s_: c_ for s_, c_ in children.items() if costf(c_) < costf(best)}
    def key(c):
        cost = costf(c)
        return cost + lam * sum(c.dims()) / (k + 1) + 1e-9 * rng.random()
    beam = sorted(children.values(), key=key)[:B]

if best is None:
    print("k", k, "no solution", flush=True)
    sys.exit(0)
d = best.d()
n = len(best.orders)
print(f"k {k} B {B} seed {seed} lam {lam} window [{clo},{chi}] cost {costf(best)}: stages {n} d_k {d[k]} time {time.time()-t0:.1f}s")
print("d_0..d_k", d)
print("orders", best.orders)
if out:
    json.dump({"k": k, "stages": n, "d": d, "orders": best.orders, "nodes": best.nodes,
               "B": B, "seed": seed, "lam": lam, "clo": clo, "chi": chi, "cost": costf(best)}, open(out, "w"))
