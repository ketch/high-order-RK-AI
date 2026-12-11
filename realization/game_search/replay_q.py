"""Replay a move sequence found modulo P (json from search.py) over Q and verify it there.

usage: python replay_q.py res.json [seed] [tries] [out.json]
Fresh nodes: random small rationals; psi: random small integer combinations; special nodes: rational roots of the
rank-drop polynomial over Q. A move that fails is retried with new random choices (up to `tries` times per move).
"""
import sys
import json
import time
from flint import fmpq
import env_q
import nf
from env_q import QState, verify

src = json.load(open(sys.argv[1]))
seed = int(sys.argv[2]) if len(sys.argv) > 2 else 0
tries = int(sys.argv[3]) if len(sys.argv) > 3 else 20
out = sys.argv[4] if len(sys.argv) > 4 else None
k = src["k"]
nodesP = src["nodes"]
moves = [m for m in src["log"] if m[0] == "chain"]
S = QState(k, seed)
t0 = time.time()
pos = 1  # index of the next stage
for mv in moves:
    _, yP, m, H, Lc, kind = mv
    ok = False
    for t in range(tries):
        if kind == "rep":
            s = nodesP.index(yP)
            y = S.c[s]
            cands = [y]
        elif kind == "spec":
            cands = S.special_nodes(m, H)
            if not cands and not env_q.NFMODE:
                # try an extension of Q by a root of an irreducible factor of the rank-drop locus
                g = S.last_special_poly
                facs = sorted([f for f, e in g.factor()[1] if 2 <= f.degree() <= 6], key=lambda f: f.degree())
                done_ext = False
                for f in facs:
                    T = S.copy()
                    nf.MOD = f
                    env_q.NFMODE = True
                    T.to_nf()
                    y = nf.gen()
                    if T.chain(y, m, H, Lc):
                        print(f"  extension: K = Q[x]/({f}), special node x, for m={m} H={H}", flush=True)
                        S = T
                        done_ext = True
                        break
                    env_q.NFMODE = False
                if done_ext:
                    ok = True
                    break
            if not cands:
                g = getattr(S, "last_special_poly", None)
                print(f"move {mv}: no special node found; gcd polynomial", g, flush=True)
                sys.exit(1)
        else:
            while True:
                y = fmpq(S.rnd.randint(1, 60), S.rnd.randint(1, 7))
                if y not in S.c:
                    break
            cands = [y]
        for y in cands:
            T = S.copy()
            if T.chain(y, m, H, Lc):
                S = T
                ok = True
                break
        if ok:
            break
    if not ok:
        print("move failed over Q:", mv, flush=True)
        sys.exit(1)
    if kind == "spec" and not env_q.NFMODE:
        print(f"  special node {y} for m={m} H={H}", flush=True)
    pos += m
dimE, adm, aeta = verify(S)
hts = -1 if env_q.NFMODE else max(max(abs(x.p).bit_length(), x.q.bit_length()) for r in S.A for x in r)
print(f"k {k} stages {S.n} (mod P: {src['stages']}) over Q: dimE {dimE} admissible {adm} Aeta=Ceta {aeta} "
      f"orders {S.h} max bits in A {hts} time {time.time()-t0:.1f}s", flush=True)
if out:
    json.dump({"k": k, "stages": S.n, "c": [str(x) for x in S.c], "eta": [str(x) for x in S.eta],
               "A": [[str(x) for x in r] for r in S.A], "orders": S.h,
               "verify": [dimE, adm, aeta], "field": str(nf.MOD) if env_q.NFMODE else "Q"}, open(out, "w"))
