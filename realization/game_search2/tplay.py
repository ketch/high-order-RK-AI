"""Template replay: rebuild a play (orders and node-repeat pattern) in the modular game of ../game_search/env.py.

usage: python tplay.py play.json k B nsamp nfresh seed [nstages] [out.json] [reorder]

play.json comes from play.py (h = orders in the reflected stage order, cls = node classes). The first `nstages`
stages (default: until U_k = 0 in the record) are replayed at level k (orders capped at k). Stage 1 is the start
(node 0). The rest is cut into moves:
  - a new node class followed directly by stages of the same class with orders H, H+1, ... -> chain(y, m, H);
  - a later stage of an earlier class -> chain(y_old, 1, H) (repeated node);
  - otherwise a single stage chain(y, 1, H) with a new node.
For a move with a new node the candidates are the special nodes of env.State.special_nodes(m, H) and `nfresh`
random nodes; every candidate is tried with `nsamp` random functionals (and for single stages every Lc in 0..H).
A candidate is kept if every stage of the move has order >= the template order (capped at k).
Beam: the B states with the smallest sum_j dim U_j after each move. reorder=1 moves every gapped repeat
directly behind the earlier stage of its class when the orders allow it (stage order changed, orders kept).
"""
import sys, json, time
import numpy as np
from env import State, verify, P


def moves_from_template(h, cls, n, k, reorder=False):
    hh = [min(x, k) for x in h[:n]]
    idx = list(range(1, n))
    if reorder:
        # move a later stage of an earlier class right behind the last stage of that class if its order is the next one
        out = []
        pending = list(idx)
        while pending:
            s = pending.pop(0)
            out.append(s)
            # pull forward the next stage of the same class with order hh[s]+1
            for t in list(pending):
                if cls[t] == cls[s]:
                    if hh[t] == hh[s] + 1 and hh[s] < k:
                        pending.remove(t); pending.insert(0, t)
                    break
        idx = out
    mv = []
    seen = {cls[0]}
    i = 0
    while i < len(idx):
        s = idx[i]
        if cls[s] in seen:
            mv.append(("rep", cls[s], 1, hh[s], [s])); i += 1; continue
        seen.add(cls[s])
        m = 1
        while i + m < len(idx) and cls[idx[i + m]] == cls[s] and hh[idx[i + m]] == hh[s] + m and hh[s] + m <= k:
            m += 1
        mv.append(("new", cls[s], m, hh[s], idx[i:i + m]))
        i += m
    return mv, hh


def main():
    a = sys.argv
    pl = json.load(open(a[1]))
    k, B, nsamp, nfresh, seed = int(a[2]), int(a[3]), int(a[4]), int(a[5]), int(a[6])
    h, cls = pl["h"], pl["cls"]
    if len(a) > 7 and a[7] != '-':
        n = int(a[7])
    else:
        # first stage after which u_k = 0 in the record
        n = next(i + 1 for i, inf in enumerate(pl["info"]) if inf["u"][k] == 0)
    out = a[8] if len(a) > 8 and a[8] != '-' else None
    reorder = len(a) > 9 and a[9] == '1'
    rng = np.random.default_rng(seed)
    mv, hh = moves_from_template(h, cls, n, k, reorder)
    print(f"template {a[1]} k={k} stages={n} d_k={sum(1 for x in hh if x < k)}; orders {hh}")
    print("moves:", [(t, c, m, H) for (t, c, m, H, _) in mv], flush=True)
    S0 = State(k, rng)
    beam = [(S0, {cls[0]: 0})]
    t0 = time.time()
    for step, (typ, c, m, H, stg) in enumerate(mv):
        nxt = []
        for S, nodes in beam:
            if typ == "rep":
                cands = [("rep", nodes[c])]
            else:
                cands = [("spec", y) for y in S.special_nodes(m, H)]
                cands += [("fresh", int(rng.integers(2, P))) for _ in range(nfresh)]
            for kind, y in cands:
                Ls = list(range(H + 1)) if m == 1 else [0]
                for Lc in Ls:
                    for _ in range(nsamp):
                        T = S.chain(y, m, H, Lc)
                        if T is None:
                            break
                        newh = T.h[-m:]
                        if any(newh[i] < hh[stg[i]] for i in range(m)):
                            continue
                        T.log[-1] = T.log[-1] + (kind,)
                        nd = dict(nodes); nd[c] = y
                        nxt.append((T, nd))
        if not nxt:
            print(f"step {step} move {(typ, c, m, H)} stages {stg}: NO candidate ({time.time()-t0:.1f}s)", flush=True)
            return
        # dedupe by signature, keep B best
        best = {}
        for T, nd in nxt:
            key = (T.dims(), tuple(T.h))
            sc = sum(T.dims())
            if key not in best or sc < best[key][0]:
                best[key] = (sc, T, nd)
        ranked = sorted(best.values(), key=lambda x: x[0])[:B]
        beam = [(T, nd) for _, T, nd in ranked]
        kinds = sorted(set(T.log[-1][-1] for T, _ in beam))
        print(f"step {step} move {(typ, c, m, H)} cands {len(nxt)} best sum dims {ranked[0][0]} dims {ranked[0][1].dims()} kinds {kinds} ({time.time()-t0:.1f}s)",
              flush=True)
    done = [T for T, _ in beam if T.done()]
    print(f"finished: {len(done)} of {len(beam)} states admissible at {k} with {beam[0][0].n} stages")
    if done:
        T = done[0]
        dimE, adm, aeta = verify(T)
        print(f"verify dimE {dimE} admissible {adm} Aeta=Ceta {aeta}; d {T.d()}; orders {T.h}")
        print("moves", T.log[1:])
        if out:
            json.dump({"k": k, "stages": T.n, "d": T.d(), "orders": T.h, "nodes": [int(x) for x in T.c],
                       "log": [list(x) for x in T.log], "args": a[1:], "verify": [int(dimE), bool(adm), bool(aeta)],
                       "NU": T.NU.tolist(), "A": T.A.tolist(), "eta": T.eta.tolist(), "P": P}, open(out, "w"))
    else:
        T = beam[0][0]
        print("best dims", T.dims(), "orders", T.h)


if __name__ == "__main__":
    main()
