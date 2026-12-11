#!/usr/bin/env python3
"""Check B, part (d): exact upper bounds on P(p), p = 7..16, from the two extrapolation families, with own code.
odd p: odd-step GBS(1, 3, ..., p); even p: GBS(2, 4, ..., p). For each: all trees of order <= p exactly, the tall
tree of order p+1, depth, and the least P for which highest-level-first list scheduling fits p steps (verified; optimal for disjoint chains).
Usage: python3 table_check.py PMIN PMAX
"""
import sys
import time
from fractions import Fraction as F
import build_check as bc


def build_steps(ns):
    w = bc.extrap_weights(ns)
    A, b, s, chains = {}, {}, 1, []
    for n, wn in zip(ns, w):
        H = F(1, n)
        ym1, y = {}, {1: H}
        chain = []
        for k in range(1, n):
            s += 1
            chain.append(s)
            for j, v in y.items():
                if v != 0:
                    A[(s, j)] = v
            ynew = dict(ym1)
            ynew[s] = ynew.get(s, 0) + 2 * H
            ym1, y = y, ynew
        for j, v in y.items():
            b[j] = b.get(j, 0) + wn * v
        chains.append(chain)
    bl = [F(0)] * (s + 1)
    for j, v in b.items():
        bl[j] = F(v)
    return s, A, bl, chains


def main():
    pmin, pmax = int(sys.argv[1]), int(sys.argv[2])
    for p in range(pmin, pmax + 1):
        t0 = time.time()
        ns = list(range(1, p + 1, 2)) if p % 2 else list(range(2, p + 1, 2))
        s, A, b, chains = build_steps(ns)
        lev, deps = bc.levels(s, A)
        depth = 1 + max(lev.values())
        nproc = 1
        while True:
            step = bc.hlf_schedule(s, deps, p, nproc)
            if step is not None:
                break
            nproc += 1
        bc.verify_schedule(s, deps, step, p, nproc)
        lb = -(-(s - 1) // (p - 1))  # counting bound for this tableau: s-1 stages in p-1 steps
        counts, fails = bc.check_order(s, A, b, p, extra_all=False)
        nf = sum(fails.values())
        tv, te = bc.tall_tree(s, A, b, p + 1)
        fam = 'odd-step GBS' if p % 2 else 'GBS'
        print(f'p = {p:2d}: {fam}{tuple(ns)}: s = {s}, depth {depth}, trees <= p: {sum(counts.values())} '
              f'({nf} fail), tall tree p+1 fails: {tv != te}; HLF schedule on {nproc} processors (verified; '
              f'counting bound ceil((s-1)/(p-1)) = {lb}); ceil(p/4) = {-(-p // 4)}; {time.time() - t0:.1f} s', flush=True)


if __name__ == '__main__':
    main()
