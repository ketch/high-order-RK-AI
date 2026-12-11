#!/usr/bin/env python3
"""Check B of realization/parallel/extrap_picard/NOTES.md, claim 1 (own code, nothing imported from the author).

For p = 2r-1: build the odd-step GBS tableau from the description (explicit midpoint chains with n = 1, 3, ..., p
steps of size H = 1/n, Euler start, no smoothing; output = h^2-extrapolation of the values y_n), with the
extrapolation weights obtained by solving the Vandermonde system exactly (not from a closed form).
Then:
  - compare with the stored file entry by entry (if given);
  - check every rooted tree of order <= p exactly (Fractions; trees generated here);
  - check trees of order p+1 (all, or the tall tree only with --tall-only) and count failures;
  - compute the levels and the depth;
  - build a schedule on ceil(p/4) processors by pairing chains (not McNaughton) and verify it.

Usage: python3 build_check.py p [stored_file] [--tall-only]
"""
import sys
import time
from fractions import Fraction as F
from math import lcm


# ---------------------------------------------------------------- construction
def extrap_weights(ns):
    """w with sum_n w_n = 1 and sum_n w_n n^(-2j) = 0 (j = 1..len(ns)-1), by exact Gauss-Jordan."""
    k = len(ns)
    M = [[F(1, n ** (2 * j)) for n in ns] + [F(1 if j == 0 else 0)] for j in range(k)]
    for c in range(k):
        piv = next(i for i in range(c, k) if M[i][c] != 0)
        M[c], M[piv] = M[piv], M[c]
        pv = M[c][c]
        M[c] = [x / pv for x in M[c]]
        for i in range(k):
            if i != c and M[i][c] != 0:
                fac = M[i][c]
                M[i] = [a - fac * b for a, b in zip(M[i], M[c])]
    return [M[i][k] for i in range(k)]


def build(p):
    """Return (s, A as dict {(i,j): Fraction} 1-based, b list 1-based (index 0 unused), chains)."""
    assert p % 2 == 1 and p >= 3
    ns = list(range(1, p + 1, 2))
    w = extrap_weights(ns)
    A = {}
    s = 1  # stage 1 = y0
    b = {}
    chains = []  # list of lists of stage indices
    for n, wn in zip(ns, w):
        H = F(1, n)
        # value y_k represented as dict {stage: coefficient of f(stage)} (y0 implicit)
        ym1 = {}            # y_0
        y = {1: H}          # y_1 = y0 + H f(y0)
        stage_of = {}       # k -> stage index holding y_k
        chain = []
        for k in range(1, n):          # y_k for k = 1..n-1 is a stage
            s += 1
            stage_of[k] = s
            chain.append(s)
            for j, v in y.items():
                if v != 0:
                    A[(s, j)] = v
            ynew = dict(ym1)           # y_{k+1} = y_{k-1} + 2H f(y_k)
            ynew[s] = ynew.get(s, 0) + 2 * H
            ym1, y = y, ynew
        # now y = y_n
        for j, v in y.items():
            b[j] = b.get(j, 0) + wn * v
        chains.append(chain)
    bl = [F(0)] * (s + 1)
    for j, v in b.items():
        bl[j] = F(v)
    return s, A, bl, chains, ns, w


# ---------------------------------------------------------------- comparison with stored file
def read_stored(path):
    A, b = {}, {}
    for line in open(path):
        line = line.strip()
        if not line or line.startswith('#'):
            continue
        t = line.split()
        if t[0] == 'a':
            A[(int(t[1]), int(t[2]))] = F(t[3])
        elif t[0] == 'b':
            b[int(t[1])] = F(t[2])
        else:
            raise ValueError('unexpected line: ' + line)
    return A, b


def compare(s, A, b, path):
    SA, Sb = read_stored(path)
    sS = max([i for i, _ in SA] + list(Sb))
    if sS != s:
        return f'stage count differs: mine {s}, stored {sS}'
    nd = 0
    for i in range(1, s + 1):
        for j in range(1, i):
            if A.get((i, j), 0) != SA.get((i, j), 0):
                nd += 1
        if b[i] != Sb.get(i, 0):
            nd += 1
    bad_upper = [(i, j) for (i, j) in SA if j >= i]
    if bad_upper:
        return f'stored file has entries on/above diagonal: {bad_upper[:5]}'
    return 'identical (all %d entries of strict lower A and b)' % (s * (s - 1) // 2 + s) if nd == 0 else f'{nd} entries differ'


# ---------------------------------------------------------------- trees and order conditions
def gen_trees(maxord):
    """Trees as nondecreasing tuples of child ids; ids assigned by increasing order.
    Returns lists order[id], children[id], gamma[id], and first id of each order."""
    order, children, gamma = [1], [()], [1]
    start = {1: 0, 2: 1}
    for n in range(2, maxord + 1):
        start[n] = len(order)
        ids_upto = len(order)  # all trees of order <= n-1

        def parts(rem, mn):
            if rem == 0:
                yield ()
                return
            for i in range(mn, ids_upto):
                o = order[i]
                if o > rem:  # ids are sorted by order, so no later id fits
                    break
                for rest in parts(rem - o, i):
                    yield (i,) + rest

        new = list(parts(n - 1, 0))
        for ch in new:
            g = n
            for c in ch:
                g *= gamma[c]
            order.append(n)
            children.append(ch)
            gamma.append(g)
    start[maxord + 1] = len(order)
    return order, children, gamma, start


def check_order(s, A, b, p, extra_all=True):
    """Exact check. Integer arithmetic: AL = L*A integer; Phi_L(t) = L^(|t|-1) Phi(t)."""
    L = 1
    for (i, j), v in A.items():
        L = lcm(L, v.denominator)
    D = 1
    for v in b[1:]:
        D = lcm(D, v.denominator)
    Bint = [int(v * D) for v in b[1:]]
    rows = [[] for _ in range(s)]
    for (i, j), v in A.items():
        rows[i - 1].append((j - 1, int(v * L)))
    maxord = p + 1 if extra_all else p
    order, children, gamma, start = gen_trees(maxord)
    APhi = {}
    fails = {}
    counts = {}
    ones = [1] * s
    for t in range(len(order)):
        o = order[t]
        if not children[t]:
            phi = ones
        else:
            phi = list(APhi[children[t][0]])
            for c in children[t][1:]:
                v = APhi[c]
                phi = [x * y for x, y in zip(phi, v)]
        val = sum(bi * x for bi, x in zip(Bint, phi)) * gamma[t]
        ok = (val == D * L ** (o - 1))
        counts[o] = counts.get(o, 0) + 1
        if not ok:
            fails[o] = fails.get(o, 0) + 1
        if o <= maxord - 1:
            APhi[t] = [sum(a * phi[j] for j, a in r) for r in rows]
    return counts, fails


def tall_tree(s, A, b, k):
    """b A^(k-1) 1 vs 1/k! (tall tree of order k)."""
    v = [F(1)] * (s + 1)
    for _ in range(k - 1):
        w = [F(0)] * (s + 1)
        for (i, j), a in A.items():
            w[i] += a * v[j]
        v = w
    val = sum(b[i] * v[i] for i in range(1, s + 1))
    fact = 1
    for i in range(2, k + 1):
        fact *= i
    return val, F(1, fact)


# ---------------------------------------------------------------- depth and schedule
def levels(s, A):
    deps = {i: [j for (ii, j) in A if ii == i] for i in range(1, s + 1)}
    lev = {1: 0}
    for i in range(2, s + 1):
        lev[i] = 1 + max(lev[j] for j in deps[i]) if deps[i] else 0
    return lev, deps


def pairing_schedule(p, chains):
    """Longest chain alone; chain lengths 2k and p-1-2k paired on one processor (one after the other)."""
    D = p
    by_len = {len(c): c for c in chains if c}
    procs = []
    longest = by_len[p - 1]
    procs.append([longest])
    rest = sorted([L for L in by_len if L != p - 1])
    used = set()
    for L in rest:
        if L in used:
            continue
        M = p - 1 - L
        if M in by_len and M != L and M not in used and M != p - 1:
            procs.append([by_len[L], by_len[M]])
            used |= {L, M}
        else:
            procs.append([by_len[L]])
            used.add(L)
    step = {1: 0}
    for proc in procs:
        t = 1
        for ch in proc:
            for st in ch:
                step[st] = t
                t += 1
        assert t - 1 <= D - 1, 'processor overfull'
    return step, len(procs)


def hlf_schedule(s, deps, D, P):
    """Highest-level-first list scheduling (Hu): stage 1 at step 0; at each step 1..D-1 run up to P ready stages,
    those with the longest remaining chain first. Returns step dict or None if it does not finish in D steps."""
    succ = {i: [] for i in range(1, s + 1)}
    for i in range(1, s + 1):
        for j in deps[i]:
            succ[j].append(i)
    height = {}
    for i in range(s, 0, -1):
        height[i] = 1 + max((height[k] for k in succ[i]), default=0)
    step = {1: 0}
    done = {1}
    for t in range(1, D):
        ready = [i for i in range(2, s + 1) if i not in step and all(j in done for j in deps[i])]
        ready.sort(key=lambda i: (-height[i], i))
        for i in ready[:P]:
            step[i] = t
        done |= set(ready[:P])
    return step if len(step) == s else None


def verify_schedule(s, deps, step, D, P):
    assert step[1] == 0
    for i in range(2, s + 1):
        assert 1 <= step[i] <= D - 1, (i, step[i])
        for j in deps[i]:
            assert step[j] < step[i], ('dependency', i, j)
    width = [0] * D
    for i in range(1, s + 1):
        width[step[i]] += 1
    assert max(width[1:]) <= P and width[0] == 1
    return width


def main():
    p = int(sys.argv[1])
    stored = sys.argv[2] if len(sys.argv) > 2 and not sys.argv[2].startswith('--') else None
    tall_only = '--tall-only' in sys.argv
    t0 = time.time()
    s, A, b, chains, ns, w = build(p)
    print(f'p = {p}: step numbers {ns}; stages s = {s}; (p^2+3)/4 = {(p * p + 3) // 4}; s matches: {s == (p * p + 3) // 4}')
    print('  extrapolation weights w_n:', [str(x) for x in w], ' sum =', sum(w))
    print('  b(stage 1) =', b[1], '; sum b =', sum(b[1:]))
    if stored:
        print('  comparison with', stored.split('/')[-1], ':', compare(s, A, b, stored))
    lev, deps = levels(s, A)
    depth = 1 + max(lev.values())
    sizes = [sum(1 for v in lev.values() if v == k) for k in range(depth)]
    print(f'  depth = {depth}; level sizes {sizes}')
    P = -(-p // 4)
    step, nproc = pairing_schedule(p, chains)
    width = verify_schedule(s, deps, step, p, P)
    print(f'  pairing schedule: {nproc} processors (ceil(p/4) = {P}); widths per step {width}; verified valid')
    print('  step of each stage:', ' '.join(str(step[i]) for i in range(1, s + 1)))
    tv, te = tall_tree(s, A, b, p + 1)
    print(f'  tall tree of order {p + 1}: b A^{p} 1 = {tv}, needed {te}: fails = {tv != te}')
    if not tall_only:
        counts, fails = check_order(s, A, b, p, extra_all=True)
    else:
        counts, fails = check_order(s, A, b, p, extra_all=False)
    for o in sorted(counts):
        print(f'  order {o:2d}: {counts[o]:7d} trees, {fails.get(o, 0):7d} fail')
    nlow = sum(counts[o] for o in counts if o <= p)
    flow = sum(fails.get(o, 0) for o in counts if o <= p)
    print(f'  RESULT p = {p}: trees of order <= p: {nlow}, failures {flow}; '
          + (f'order p+1: {fails.get(p + 1, 0)} of {counts.get(p + 1, 0)} fail' if not tall_only else 'order p+1: tall tree only')
          + f'; time {time.time() - t0:.1f} s')


if __name__ == '__main__':
    main()
