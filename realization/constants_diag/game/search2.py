"""Beam search on the exact row model (env.py) with generic, repeated-node and special-node chain moves.

usage: python search.py k B seed lam ms nrep nfresh special Lmode [out.json] [maxH_span]
  ms      : chain lengths allowed, e.g. "1,2,3"
  nrep    : number of earlier nodes tried per state (random sample; -1 = all)
  nfresh  : number of fresh random nodes per state
  special : 1 = also try special nodes (roots of the rank-drop polynomial) for every (m, H) with m in ms;
            2 = only special nodes whose rank-drop locus (after removing 0 and earlier nodes) has degree 1 (rational over Q)
  Lmode   : 0 = Lc = 0 only; 1 = Lc in {0, H}; 2 = all Lc in 0..H (single-stage moves only)
Cost = number of stages when U_k = 0 (= d_k + k + 1); key = stages + lam * sum_j dim U_j / (k + 1).
"""
import sys
import json
import time
import numpy as np
from env import State, verify, P, jchain_distinct, layer
import os
TSLACK = os.environ.get('GS_TSLACK')   # if set: prune states with #{h_s < j} > sum_(i<j) ceil(i/3) + TSLACK
TSLACK = None if TSLACK is None else int(TSLACK)


TARGET = os.environ.get('GS_TARGET')  # if set: comma-separated d_1..d_k; prune states with #{h_s < j} > TARGET[j]
TARGET = None if TARGET is None else [0] + [int(x) for x in TARGET.split(',')]


def violates(T):
    if TARGET is not None:
        tot = 0
        for j in range(1, T.k + 1):
            tot = sum(1 for o in T.h if o < j)
            if j < len(TARGET) and tot > TARGET[j]:
                return True
    if TSLACK is None:
        return False
    cnt = [0] * (T.k + 2)
    for o in T.h:
        cnt[o + 1] += 1          # stage of order o counts for d_j with j > o
    tot, tgt = 0, 0
    for j in range(1, T.k + 1):
        tot += cnt[j]
        tgt += -(-(j - 1) // 3) if j > 1 else 0
        if tot > tgt + TSLACK:
            return True
    return False


MACRO = [int(x) for x in os.environ.get('GS_MACRO', '').split(',') if x]  # layer/jchain lengths


def moves(S, ms, nrep, nfresh, special, Lmode, rng):
    k = S.k
    dims = S.dims()
    out = []
    old = sorted(set(S.c))
    ys = [("fresh", int(rng.integers(2, P))) for _ in range(nfresh)]
    if nrep != 0 and old:
        pick = old if nrep < 0 or nrep >= len(old) else [old[i] for i in rng.choice(len(old), size=nrep, replace=False)]
        ys += [("rep", y) for y in pick]
    for m in ms:
        for H in range(1, k - m + 2):
            if dims[H + m - 1] == 0:
                continue
            yy = list(ys)
            if special:
                yy += [("spec", y) for y in S.special_nodes(m, H, rational=(special == 2))]
            for kind, y in yy:
                Ls = [0]
                if m == 1 and Lmode == 1:
                    Ls = [0, H]
                elif m == 1 and Lmode == 2:
                    Ls = list(range(H + 1))
                for Lc in Ls:
                    T = S.chain(y, m, H, Lc)
                    if T is not None:
                        T.log[-1] = T.log[-1] + (kind,)
                        out.append(T)
    for m in MACRO:
        for H in range(1, k - m + 2):
            if dims[H + m - 1] == 0:
                continue
            for mk in (layer, jchain_distinct):
                xs = [int(v) for v in rng.integers(2, P, size=m)]
                T = mk(S, xs, H)
                if T is not None:
                    T.log[-1] = T.log[-1] + ("fresh",)
                    out.append(T)
    return out


def beam(k, B, seed, lam, ms, nrep, nfresh, special, Lmode, tmax=1e9, verbose=True, init=None, rng=None):
    rng = np.random.default_rng(seed) if rng is None else rng
    S0 = State(k, rng)
    keyf = lambda s: s.n + lam * sum(s.dims()) / (k + 1) + 1e-9 * rng.random()
    buckets = {1: {S0.signature(): S0}}
    if init:
        buckets = {}
        for T in init:
            buckets.setdefault(T.n, {})[T.signature()] = T
    best = None
    t0 = time.time()
    depth = 1
    while buckets:
        depth = min(buckets)
        cur = sorted(buckets.pop(depth).values(), key=keyf)[:B]
        if best is not None and depth >= best.n:
            break
        if time.time() - t0 > tmax:
            break
        for g in cur:
            for T in moves(g, ms, nrep, nfresh, special, Lmode, rng):
                if T.done():
                    if best is None or T.n < best.n:
                        best = T
                        if verbose:
                            print(f"  found {T.n} stages at depth {depth} ({time.time()-t0:.1f}s)", flush=True)
                    continue
                if best is not None and T.n >= best.n:
                    continue
                if violates(T):
                    continue
                b = buckets.setdefault(T.n, {})
                sig = T.signature()
                if sig not in b or keyf(T) < keyf(b[sig]):
                    b[sig] = T
    return best, time.time() - t0


def report(best, k, el, args, out=None):
    if best is None:
        print("k", k, "no solution", args, flush=True)
        return
    dimE, adm, aeta = verify(best)
    d = best.d()
    rep = best.n - len(set(best.c))
    print(f"k {k} stages {best.n} d_k {d[k]} repeated {rep} verify dimE {dimE} admissible {adm} Aeta=Ceta {aeta} "
          f"time {el:.1f}s args {args}", flush=True)
    print("d", d)
    print("orders", best.h)
    print("moves", [m[1:] if m[0] == 'chain' else m for m in best.log][1:])
    if out:
        json.dump({"k": k, "stages": best.n, "d": d, "orders": best.h, "nodes": [int(x) for x in best.c],
                   "log": [list(m) for m in best.log], "args": args, "verify": [int(dimE), bool(adm), bool(aeta)],
                   "NU": best.NU.tolist(), "A": best.A.tolist(), "eta": best.eta.tolist(), "P": P},
                  open(out, "w"))


if __name__ == "__main__":
    a = sys.argv
    k, B, seed, lam = int(a[1]), int(a[2]), int(a[3]), float(a[4])
    ms = [int(x) for x in a[5].split(",")]
    nrep, nfresh, special, Lmode = int(a[6]), int(a[7]), int(a[8]), int(a[9])
    out = a[10] if len(a) > 10 and a[10] != "-" else None
    best, el = beam(k, B, seed, lam, ms, nrep, nfresh, special, Lmode)
    report(best, k, el, a[1:10], out)
