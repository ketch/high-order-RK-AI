#!/usr/bin/env python3
"""Check B: own exhaustive chain-skeleton search, exact over Q (Fractions), for small p.

Library: chain types (kind, H) with kind in {mid, eul} and H = 1/n, n in NLIST; chain stages y_1..y_m (m <= p-1)
started from stage 1 (y0):
  mid: y_1 = y0 + H f(y0), y_(k+1) = y_(k-1) + 2H f(y_k)
  eul: y_(k+1) = y_k + H f(y_k)
The first stage y_1 = y0 + H f(y0) is the same for mid and eul with the same H; it is one stage (shared).
A skeleton = a choice of prefix lengths, i.e. a set of distinct stages (closed under prefixes); b free on all
stages including stage 1. Feasible = the classical order-p conditions (linear in b) are consistent over Q.
Search: all skeletons with exactly BUDGET non-root distinct stages, all chains of length <= p-1, at least one of
length p-1 (order p needs depth p).
Mode 'author': as the author's library: mid and eul with the same H not both used (no shared first stage).
Mode 'branch': also allow mid and eul with the same H together, sharing the first stage (a superset).

Usage: python3 skel_search_b.py p BUDGET NLIST MODE      e.g.  python3 skel_search_b.py 5 6 1,2,3,4,5,6,7,8 branch
"""
import sys
import time
from fractions import Fraction as F
from itertools import product
import build_check as bc  # own code: gen_trees


def chain_rows(kind, H, m):
    """A rows (dict stage->coef; stage 0 = y0) for chain stages 1..m (local indices 1..m)."""
    rows = []
    if kind == 'mid':
        ym1, y = {}, {0: H}
        for k in range(1, m + 1):
            rows.append(dict(y))
            ynew = dict(ym1)
            ynew[k] = ynew.get(k, 0) + 2 * H
            ym1, y = y, ynew
    else:
        y = {0: H}
        for k in range(1, m + 1):
            rows.append(dict(y))
            y = dict(y)
            y[k] = y.get(k, 0) + H
    return rows


def phis(rows, order, children):
    """Phi(t) for every tree t and every stage 0..m (stage 0 = y0) of one chain; exact Fractions."""
    m = len(rows)
    APhi = []
    out = []
    for t in range(len(order)):
        if not children[t]:
            ph = [F(1)] * (m + 1)
        else:
            ph = list(APhi[children[t][0]])
            for c in children[t][1:]:
                ph = [x * y for x, y in zip(ph, APhi[c])]
        out.append(ph)
        APhi.append([F(0)] + [sum(v * ph[j] for j, v in rows[i].items()) for i in range(m)])
    return out  # out[t][stage]


def rank_int(M):
    """exact rank of an integer matrix (fraction-free Gaussian elimination, Bareiss)"""
    M = [list(r) for r in M]
    rk = 0
    prev = 1
    ncol = len(M[0]) if M else 0
    for c in range(ncol):
        piv = next((i for i in range(rk, len(M)) if M[i][c] != 0), None)
        if piv is None:
            continue
        M[rk], M[piv] = M[piv], M[rk]
        pv = M[rk][c]
        for i in range(rk + 1, len(M)):
            M[i] = [(pv * a - M[i][c] * b) // prev for a, b in zip(M[i], M[rk])]
        prev = pv
        rk += 1
    return rk


def rank(M):
    M = [list(r) for r in M]
    rk = 0
    ncol = len(M[0]) if M else 0
    for c in range(ncol):
        piv = next((i for i in range(rk, len(M)) if M[i][c] != 0), None)
        if piv is None:
            continue
        M[rk], M[piv] = M[piv], M[rk]
        pv = M[rk][c]
        for i in range(rk + 1, len(M)):
            if M[i][c] != 0:
                f = M[i][c] / pv
                M[i] = [a - f * b for a, b in zip(M[i], M[rk])]
        rk += 1
    return rk


def main():
    p, budget = int(sys.argv[1]), int(sys.argv[2])
    ns = [int(x) for x in sys.argv[3].split(',')]
    mode = sys.argv[4]
    assert mode in ('author', 'branch')
    alg = sys.argv[5] if len(sys.argv) > 5 else 'reduced'   # 'plain' (Fraction rank on all tree rows) or 'reduced'
    shard, nshard = (int(sys.argv[6]), int(sys.argv[7])) if len(sys.argv) > 7 else (0, 1)
    assert alg in ('plain', 'reduced')
    t0 = time.time()
    order, children, gamma, start = bc.gen_trees(p)
    ntr = len(order)
    g = [F(1, gamma[t]) for t in range(ntr)]
    # library stages: id 0 = y0; ('first', n) shared; ('mid', n, k), ('eul', n, k) for k >= 2
    col = {0: [F(1) if order[t] == 1 else F(0) for t in range(ntr)]}
    for n in ns:
        H = F(1, n)
        for kind in ('mid', 'eul'):
            ph = phis(chain_rows(kind, H, p - 1), order, children)
            for k in range(1, p):
                sid = ('first', n) if k == 1 else (kind, n, k)
                v = [ph[t][k] for t in range(ntr)]
                if sid in col:
                    assert col[sid] == v, 'shared first stage differs'
                col[sid] = v
    # sanity: distinct stage ids have distinct columns (else the stage count would be overstated)
    seen = {}
    for sid, v in col.items():
        key = tuple(v)
        if key in seen:
            print('  note: identical Phi columns for', seen[key], sid)
        seen[key] = sid
    # exact reduction: keep a subset of tree rows that is a basis of the row space of [Phi_lib | g] (column
    # relations, hence feasibility of every sub-skeleton, are unchanged); then scale each column to integers.
    sids = list(col)
    rowbasis = []
    if alg == 'reduced':
        from math import lcm
        echelon = []  # list of (pivot col, reduced row)
        full = [[col[sid][t] for sid in sids] + [g[t]] for t in range(ntr)]
        for t in range(ntr):
            v = list(full[t])
            for pc, r in echelon:
                if v[pc] != 0:
                    f = v[pc]
                    v = [a - f * b for a, b in zip(v, r)]
            nz = next((j for j, a in enumerate(v) if a != 0), None)
            if nz is not None:
                pv = v[nz]
                echelon.append((nz, [a / pv for a in v]))
                rowbasis.append(t)
        icol = {}
        for sid in sids + ['g']:
            vals = [g[t] if sid == 'g' else col[sid][t] for t in rowbasis]
            Lc = 1
            for a in vals:
                Lc = lcm(Lc, a.denominator)
            icol[sid] = [int(a * Lc) for a in vals]
        print(f'  reduced to {len(rowbasis)} of {ntr} tree rows (rank of [Phi_lib | g])', flush=True)
    # per H, the options (m_mid, m_eul) -> stage set
    opts = {}
    for n in ns:
        o = {}
        for mm, me in product(range(p), range(p)):
            if mode == 'author' and mm > 0 and me > 0:
                continue
            st = set()
            for k in range(1, mm + 1):
                st.add(('first', n) if k == 1 else ('mid', n, k))
            for k in range(1, me + 1):
                st.add(('first', n) if k == 1 else ('eul', n, k))
            fs = frozenset(st)
            if fs not in o:
                o[fs] = (mm, me)
        opts[n] = [(fs, mm_me) for fs, mm_me in o.items()]
    # enumerate skeletons (distinct stage sets) with |stages| == budget and max length == p-1
    results = []
    count = 0

    def maxlen(choice):
        return max(max(mm, me) for (_, (mm, me)) in choice)

    def rec(i, rem, choice):
        nonlocal count
        if i == len(ns):
            if rem == 0 and maxlen(choice) == p - 1:
                count += 1
                if (count - 1) % nshard != shard:
                    return
                stages = [0] + sorted(set().union(*[fs for fs, _ in choice]), key=str)
                if alg == 'plain':
                    M = [[col[sid][t] for sid in stages] for t in range(ntr)]
                    Mg = [row + [g[t]] for t, row in enumerate(M)]
                    r1, r2 = rank(M), rank(Mg)
                else:
                    nr = len(rowbasis)
                    M = [[icol[sid][t] for sid in stages] for t in range(nr)]
                    Mg = [row + [icol['g'][t]] for t, row in enumerate(M)]
                    r1, r2 = rank_int(M), rank_int(Mg)
                if r1 == r2:
                    results.append([(n, mm_me) for n, (_, mm_me) in zip(ns, choice) if mm_me != (0, 0)])
            return
        for fs, mm_me in opts[ns[i]]:
            if len(fs) <= rem:
                rec(i + 1, rem - len(fs), choice + [(fs, mm_me)])

    rec(0, budget, [])
    print(f'p = {p}, budget {budget} non-root stages, n in {ns}, mode {mode}, alg {alg}, shard {shard}/{nshard}: {count} skeletons (distinct stage sets), '
          f'{len(results)} feasible over Q; {time.time() - t0:.1f} s')
    for r in results:
        print('   feasible: ' + ', '.join(f'H=1/{n}: mid {a}, eul {b}' for n, (a, b) in r))


if __name__ == '__main__':
    main()
