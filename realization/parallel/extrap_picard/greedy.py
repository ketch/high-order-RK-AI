"""Greedy prefix deletion on a pool of chains with free weights b.
Usage: python3 greedy.py p {cl|lin} RUNS SEED KINDS NLIST [MAXLEN]
  KINDS: comma list of mid,eul;  NLIST: comma list of step numbers n (H = 1/n) or fractions like 2/5 for H itself
  prefixed by 'H' (e.g. H2/5).  MAXLEN default p-1.
Starts from all chains at length MAXLEN; in random order tries to remove the last stage of a chain; a chain whose
shortening makes the order-p system (linear in b) inconsistent is frozen (spans only shrink, so this is final).
Reports, per run, the chain lengths left, the number of stages, and ceil((s-1)/(p-1)) processors (McNaughton).
Feasibility modulo the prime skel.Q after a random projection; the best skeletons are then re-checked exactly
(rational b, all trees) with exact.py."""
import sys, numpy as np, skel
from fractions import Fraction as Fr
from math import ceil

p = int(sys.argv[1]); lin = sys.argv[2] == 'lin'; runs = int(sys.argv[3]); seed = int(sys.argv[4])
kinds = sys.argv[5].split(','); Ns = sys.argv[6].split(',')
maxlen = int(sys.argv[7]) if len(sys.argv) > 7 else p - 1
Hs = []
for n in Ns:
    Hs.append(Fr(n[1:]) if n.startswith('H') else Fr(1, int(n)))
pool = [(k, H, maxlen) for k in kinds for H in Hs]
A, where = skel.build_A(pool)
T = skel.trees_upto(p, caterpillar=lin)
M = np.concatenate([skel.phi_mod(A, T), skel.rhs_mod(T)[:, None]], axis=1)
P = skel.project(M, min(len(A) + 12, len(T)), seed=seed)
# stage index of chain ci position j (1-based)
idx = {}
for i, (ci, j) in enumerate(where):
    if ci >= 0:
        idx[(ci, j)] = i
r0, ok0 = skel.feasible(P, range(len(A)))
print(f'p={p} {"linear" if lin else "classical"} pool: {len(pool)} chains, {len(A)} stages, rank {r0}, feasible {ok0}',
      flush=True)
if not ok0:
    sys.exit(0)
rng = np.random.default_rng(seed)
best = None
results = []
for run in range(runs):
    m = [maxlen] * len(pool)
    frozen = [False] * len(pool)
    while not all(frozen):
        live = [i for i in range(len(pool)) if not frozen[i]]
        ci = live[rng.integers(len(live))]
        if m[ci] == 0:
            frozen[ci] = True
            continue
        m2 = list(m)
        m2[ci] -= 1
        cols = [0] + [idx[(c, j)] for c in range(len(pool)) for j in range(1, m2[c] + 1)]
        r, ok = skel.feasible(P, cols)
        if ok:
            m = m2
        else:
            frozen[ci] = True
    s = 1 + sum(m)
    procs = ceil((s - 1) / (p - 1))
    used = [(pool[i][0], str(pool[i][1]), m[i]) for i in range(len(pool)) if m[i] > 0]
    results.append((procs, s, used))
    print(f'run {run}: s={s} procs={procs} maxlen={max(m)} chains={used}', flush=True)
results.sort(key=lambda x: (x[0], x[1]))
print('BEST', results[0])
