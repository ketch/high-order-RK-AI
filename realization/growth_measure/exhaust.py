"""Exhaustive search of the one-end game over F_q, all nodes distinct and in F_q (exact for such systems).

usage: python3 exhaust.py q k D [profile]
Finds all ways to reach U[k] = 0 with at most D moves of order < k (so at most k+1+D stages),
and prints the achievable sequences (d_1, ..., d_k), d_j = number of stages of order < j.
States are identified up to the scaling t -> ct and up to the order of moves with the same profile.
"""
import sys
import time
from game import initial, moves, scale_key

q, k, D = int(sys.argv[1]), int(sys.argv[2]), int(sys.argv[3])
p = q
invs = [0] + [pow(i, p - 2, p) for i in range(1, k + 2)]
scales = list(range(1, p))
xs = list(range(p))
U0 = initial(k, p)
def ckey(U, nodes):
    best = None
    for c in scales:
        ic = pow(c, p - 2, p)
        key = (scale_key(U, k, p, c), tuple(sorted(x * ic % p for x in nodes)))
        if best is None or key < best:
            best = key
    return best


layer = {(ckey(U0, ()), (0,) * k)}
found = set()
t0 = time.time()
step = 0
while layer:
    step += 1
    nxt = set()
    for (U, nodes), prof in layer:
        free = [x for x in xs if x not in nodes]
        for H, x, nu, V in moves(U, k, p, invs, free):
            if H < k:
                if sum(prof) + 1 > D:
                    continue
                pr = list(prof)
                pr[H] += 1
                pr = tuple(pr)
            else:
                pr = prof
            if not V[k]:
                found.add(pr)
                continue
            nxt.add((ckey(V, nodes + (x,)), pr))
    print(f"step {step}: {len(nxt)} states, {len(found)} profiles found, {time.time()-t0:.1f}s", flush=True)
    layer = nxt


def dseq(pr):
    return tuple(sum(pr[:j]) for j in range(1, k + 1))


res = sorted({dseq(pr) for pr in found})
print("q", q, "k", k, "D", D)
if res:
    m = min(r[-1] for r in res)
    print("min d_k =", m, " min stages =", m + k + 1)
for r in res:
    print("d_1..d_k:", r)
