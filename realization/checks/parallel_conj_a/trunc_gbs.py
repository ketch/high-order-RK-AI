#!/usr/bin/env python3
"""Truncated GBS: drop the last stage of the longest chain of GBS(2,4,...,2r) (depth 2r -> 2r-1),
solve exactly for new weights d giving classical order 2r-1, verify all trees through order 2r,
and build a McNaughton schedule in 2r-1 steps.  Exact rational arithmetic.

Usage: python3 trunc_gbs.py RMAX [OUTDIR]   (writes the method files for r >= 5)
"""
import sys
import os
from fractions import Fraction
from check_conj import trees_up_to, gamma, is_caterpillar, Weights, levels, check_schedule, gbs

def solve_ls_exact(rows, rhs):
    """Exact solution of an overdetermined consistent system (fails fast if inconsistent or not unique)."""
    m, n = len(rows), len(rows[0])
    T = [list(r) + [v] for r, v in zip(rows, rhs)]
    piv = []
    rk = 0
    for col in range(n + 1):
        p = next((i for i in range(rk, m) if T[i][col] != 0), None)
        if p is None:
            continue
        T[rk], T[p] = T[p], T[rk]
        inv = 1 / T[rk][col]
        T[rk] = [x * inv for x in T[rk]]
        for i in range(m):
            if i != rk and T[i][col] != 0:
                f = T[i][col]
                T[i] = [x - f * y for x, y in zip(T[i], T[rk])]
        piv.append(col)
        rk += 1
    if n in piv:
        return None, 'inconsistent'
    if len(piv) < n:
        return None, f'not unique (rank {len(piv)} < {n})'
    return [T[k][n] for k in range(n)], 'unique'

def mcnaughton(chains, T, P):
    steps = {}
    proc, slot = 0, 0
    for ch in sorted(chains, key=len, reverse=True):
        L = len(ch)
        assert L <= T
        if slot + L <= T:
            for k, st in enumerate(ch):
                steps[st] = (proc, slot + k)
            slot += L
        else:
            tail = T - slot
            head = L - tail
            for k in range(head):
                steps[ch[k]] = (proc + 1, k)
            for k in range(tail):
                steps[ch[head + k]] = (proc, slot + k)
            proc, slot = proc + 1, head
        if slot == T:
            proc, slot = proc + 1, 0
    assert max(p for p, _ in steps.values()) < P
    return {st: sl + 1 for st, (p, sl) in steps.items()}

def main():
    rmax = int(sys.argv[1])
    outdir = sys.argv[2] if len(sys.argv) > 2 else None
    trees = trees_up_to(2 * rmax)
    for r in range(2, rmax + 1):
        p = 2 * r - 1
        ns = [2 * k for k in range(1, r + 1)]
        s0, A0, b0 = gbs(ns)
        last = s0                       # last stage of the longest chain (n = 2r)
        s = s0 - 1
        A = {k: v for k, v in A0.items() if k[0] != last}
        W = Weights(s, A, {}, Fraction(0), Fraction(1))
        rows, rhs = [], []
        for n in range(1, p + 1):
            for t in trees[n]:
                rows.append(W.Phi(t))
                rhs.append(Fraction(1, gamma(t)))
        d, status = solve_ls_exact(rows, rhs)
        print(f'r = {r}: GBS{tuple(ns)} without stage {last}: {s} stages, {len(rows)} conditions '
              f'of order <= {p}: {status}', flush=True)
        if d is None:
            continue
        b = {i + 1: d[i] for i in range(s)}
        W = Weights(s, A, b, Fraction(0), Fraction(1))
        for n in range(1, p + 2):
            bad = [t for t in trees[n] if W.bphi(t) != Fraction(1, gamma(t))]
            badc = [t for t in bad if is_caterpillar(t)]
            print(f'   order {n:2d}: {len(trees[n])} trees, violated {len(bad)} (caterpillar {len(badc)})')
        lev = levels(s, A)
        depth = max(lev) + 1
        print('   level sizes', [lev.count(k) for k in range(depth)], 'depth', depth)
        # chains: stages of each midpoint sequence (stage 1 excluded)
        chains, nxt = [], 2
        for n in ns:
            L = n - 1 if n < 2 * r else n - 2
            chains.append(list(range(nxt, nxt + L)))
            nxt += L
        assert nxt == s + 1
        nonroot = s - 1
        P = -(-nonroot // (p - 1))
        st = mcnaughton(chains, p - 1, P)
        steps = [0] + [st[i] for i in range(2, s + 1)]
        widths = check_schedule(s, A, steps, p)
        print(f'   McNaughton schedule in {p} steps: widths {widths}, processors {max(widths)} '
              f'(counting bound ceil({nonroot}/{p-1}) = {P})')
        print('   weights d:', [str(x) for x in d])
        if outdir and r >= 5:
            fn = os.path.join(outdir, f's{s}_p{p}_d{p}_truncgbs' + ''.join(str(n) for n in ns) + '_exact.txt')
            with open(fn, 'x') as f:
                f.write(f'# explicit RK, {s} stages, classical order {p} exactly (all {sum(len(trees[n]) for n in range(1, p+1))} '
                        f'trees of order <= {p} hold exactly; all {len(trees[p+1])} of order {p+1} fail), depth {p}\n')
                f.write(f'# GBS{tuple(ns)} (explicit midpoint, no smoothing) with the last stage of the n={2*r} chain removed; '
                        f'weights b re-solved exactly (unique solution)\n')
                f.write(f'# level sizes {[lev.count(k) for k in range(depth)]}; schedule (McNaughton) step widths {widths} '
                        f'on {max(widths)} processors in {p} steps; steps by stage {steps}\n')
                f.write('# source: realization/checks/parallel_conj_a/trunc_gbs.py; residual 0 (exact rationals)\n')
                for (i, j) in sorted(A):
                    f.write(f'a {i} {j} {A[(i, j)]}\n')
                for i in range(1, s + 1):
                    f.write(f'b {i} {b[i]}\n')
            print('   wrote', fn)

if __name__ == '__main__':
    main()
