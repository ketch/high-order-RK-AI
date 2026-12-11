# Checker B: generic beam search in the distinct-node U-game, then realization of the best system
# as an actual (A, C, eta) modulo Q and direct verification (admissibility at k, dim F_j).
# usage: python3 beam_distinct.py k B lam seed
import sys, random, time
from engine import UGame, System, Q

k = int(sys.argv[1]); B = int(sys.argv[2]); lam = float(sys.argv[3]); seed = int(sys.argv[4])
rng = random.Random(seed)
t0 = time.time()

g0 = UGame(k).move(0, k, 0, rng)          # first stage: node 0, ev_0
assert g0 is not None and g0.stages[0][1] == k


def cost(g):
    return sum(1 for (_, h, _) in g.stages if h < k)


def key(g):
    return cost(g) + lam * sum(g.dims()) / (k + 1)


beam = [g0]
best = None
step = 0
while beam:
    step += 1
    children = []
    seen = {}
    for g in beam:
        for H in range(0, k + 1):
            for L in range(0, H + 1):
                x = rng.randrange(1, Q)            # fresh random node (distinct with probability ~1)
                ch = g.move(x, H, L, rng)
                if ch is None:
                    continue
                if best is not None and cost(ch) >= best[0]:
                    continue
                if not ch.U[k]:
                    if best is None or cost(ch) < best[0]:
                        best = (cost(ch), ch)
                    continue
                kk = (tuple(ch.dims()), tuple(ch.d()))
                if seen.get(kk, 0) >= 2:
                    continue
                seen[kk] = seen.get(kk, 0) + 1
                children.append(ch)
    children.sort(key=key)
    beam = children[:B]
    if best is not None:
        beam = [g for g in beam if cost(g) < best[0]]

c, g = best
nodes = [x for (x, _, _) in g.stages]
assert len(set(nodes)) == len(nodes), "nodes not distinct"
print(f"k {k} B {B} lam {lam} seed {seed}: d_k {c} -> dim E_k = {c + k + 1}; stages {len(g.stages)}; game d {g.d()}; "
      f"orders {[h for (_, h, _) in g.stages]}; time {time.time() - t0:.1f}s", flush=True)

# realize and verify
S = System(k)
for (x, h, nu) in g.stages:
    ok = S.add_stage(x, h, nu[:h + 1], rng)
    assert ok, "realization failed"
adm, dF, dE = S.verify(k)
print(f"  realized: n {S.n()}, admissible at k: {adm}, dim F_j {dF}, dim E_j {dE}, "
      f"matches game d: {dF == g.d()}", flush=True)
