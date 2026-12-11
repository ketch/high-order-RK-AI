"""Beam search in the exact row model with single moves and pair moves (rows.py).

usage: python3 beam3.py k B seed lam nrep pairs clo chi [out.json]
cost = number of stages whose order lies in [clo, chi] (clo=0, chi=k-1: d_k, i.e. the number of stages - k - 1;
clo=K, chi=K+1 with k=K+2: d_(K+2) - d_K). Goal: U_k = 0. key = cost + lam * sum(dim U_j)/(k+1).
Beam over the number of stages; a pair move adds two stages.
"""
import sys
import json
import time
import numpy as np
from rows import System, P, propose_pair, apply_pair

k, B, seed, lam, nrep, pairs, clo, chi = (int(sys.argv[1]), int(sys.argv[2]), int(sys.argv[3]),
                                          float(sys.argv[4]), int(sys.argv[5]), int(sys.argv[6]),
                                          int(sys.argv[7]), int(sys.argv[8]))
out = sys.argv[9] if len(sys.argv) > 9 else None
rng = np.random.default_rng(seed)
cost = lambda c: sum(1 for o in c.h if clo <= o <= chi)
keyf = lambda c: cost(c) + lam * sum(c.dims()) / (k + 1) + 1e-9 * rng.random()
buckets = {0: {(): System(k, rng)}}
t0 = time.time()
best = None
maxdepth = 6 * (k + 1) ** 2
for depth in range(0, maxdepth):
    if depth not in buckets:
        continue
    cur = sorted(buckets.pop(depth).values(), key=keyf)[:B]
    done = [c for c in cur if c.dims()[k] == 0]
    if done:
        cand = min(done, key=cost)
        if best is None or cost(cand) < cost(best):
            best = cand
        if clo == 0 and chi == k - 1:
            break
        cur = [c for c in cur if c.dims()[k] != 0]
    if best is not None and depth > len(best.c) + 3 * (k + 1):
        break
    for g in cur:
        if best is not None and cost(g) >= cost(best):
            continue
        old = sorted(set(g.c))
        cands = [int(rng.integers(1, P))]
        if 0 not in old:
            cands.append(0)
        if old and nrep:
            cands += [old[i] for i in rng.choice(len(old), size=min(nrep, len(old)), replace=False)]
        dims = g.dims()
        nxt = []
        for y in cands:
            for H in range(k + 1):
                if dims[H] == 0:
                    continue
                for L in range(H + 1):
                    pr = g.propose(y, H, L)
                    if pr is None:
                        continue
                    c = g.copy()
                    c.add(y, H, *pr)
                    nxt.append(c)
        if pairs:
            xi = int(rng.integers(1, P))
            for H1 in range(k + 1):
                if dims[H1] == 0:
                    continue
                for H2 in (H1, H1 + 1):
                    if H2 < 1 or H2 > k:
                        continue
                    for (L1, L2) in ((0, 0), (H1, H2)):
                        pr = propose_pair(g, xi, H1, L1, H2, L2)
                        if pr is None:
                            continue
                        r = apply_pair(g, xi, H1, H2, pr)
                        if r is not None:
                            nxt.append(r[0])
        for c in nxt:
            b = buckets.setdefault(len(c.c), {})
            sig = (c.dims(), tuple(sorted(c.h)), len(c.c) - len(set(c.c)))
            if sig not in b:
                b[sig] = c
if best is None:
    print("k", k, "no solution")
    sys.exit(0)
d = best.d()
print(f"k {k} B {B} seed {seed} lam {lam} nrep {nrep} pairs {pairs} cost[{clo},{chi}] {cost(best)}: stages {len(best.c)} d_k {d[k]} repeated {len(best.c)-len(set(best.c))} time {time.time()-t0:.1f}s", flush=True)
print("d_0..d_k", d)
print("orders", best.h)
print("nodes", [0 if x == 0 else (sorted(set(best.c)).index(x)) for x in best.c])
if out:
    json.dump({"k": k, "stages": len(best.c), "d": d, "orders": best.h, "nodes": [int(x) for x in best.c],
               "B": B, "seed": seed, "lam": lam, "nrep": nrep, "pairs": pairs, "clo": clo, "chi": chi,
               "cost": cost(best)}, open(out, "w"))
