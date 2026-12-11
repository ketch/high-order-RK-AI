"""Independent check (checker A, round 2) of the method files of realization/parallel/methods.
Written from scratch; does not use the author's code or the project testers.

For a file with lines 'a i j value' and 'b i value' (1-based), with mpmath at DPS digits:
- all rooted trees of order <= p+1, built as multisets of subtrees; elementary weights Phi(t) = product over the
  children u of A Phi(u) (entrywise), residual gamma(t) b.Phi(t) - 1; max |residual| per order, for all trees and for
  the caterpillar trees (every vertex has at most one child that is not a leaf; these are the conditions for
  y' = M(t) y);
- levels of the dependency graph (an entry counts iff its decimal string is not zero; also with thresholds);
- the least number of processors for a schedule in `depth` steps (exhaustive backtracking);
- same-level node gaps and row distances, equal rows, zero weights, unused stages.
Usage: python3 own_check2.py p FILE [FILE ...]   (p = the order to test; order p+1 is also evaluated)"""
import sys
from fractions import Fraction
from mpmath import mp, mpf, nstr
mp.dps = 110

def trees_upto(n):
    """trees as sorted tuples (non-increasing) of indices of child trees; returns list of (order, children)"""
    T = [(1, ())]; by_order = {1: [0]}
    def forests(m, maxidx):
        # non-increasing sequences of tree indices <= maxidx with total order m
        if m == 0:
            yield (); return
        for idx in range(min(maxidx, len(T) - 1), -1, -1):
            o = T[idx][0]
            if o <= m:
                for rest in forests(m - o, idx):
                    yield (idx,) + rest
    for k in range(2, n + 1):
        by_order[k] = []
        new = [(k, f) for f in forests(k - 1, len(T) - 1)]
        for t in new:
            by_order[k].append(len(T)); T.append(t)
    return T, by_order

def load(f):
    A = {}; b = {}; zero_str = set()
    for l in open(f):
        w = l.split()
        if not w or w[0].startswith('#'): continue
        if w[0] == 'a':
            i, j = int(w[1]), int(w[2]); A[(i, j)] = (mpf(w[3]), Fraction(w[3]))
        elif w[0] == 'b':
            b[int(w[1])] = mpf(w[2])
    s = len(b); assert sorted(b) == list(range(1, s + 1))
    assert all(1 <= j < i <= s for (i, j) in A)
    return s, A, [b[i] for i in range(1, s + 1)]

def levels(s, A, thr=None):
    lev = []
    for i in range(1, s + 1):
        deps = [j for (ii, j), (v, fr) in A.items() if ii == i and (fr != 0 if thr is None else abs(v) > thr)]
        lev.append(max((lev[j - 1] + 1 for j in deps), default=0))
    return lev

def min_processors(s, A, depth):
    deps = {i: [j for (ii, j), (v, fr) in A.items() if ii == i and fr != 0] for i in range(1, s + 1)}
    succ = {i: [k for k in range(1, s + 1) if i in deps[k]] for i in range(1, s + 1)}
    height = {}
    for i in range(s, 0, -1):
        height[i] = max((height[k] + 1 for k in succ[i]), default=0)
    for P in range(1, s + 1):
        if s > P * depth: continue
        step = {}; load = [0] * depth
        def bt(i):
            if i > s: return True
            lo = max((step[j] + 1 for j in deps[i]), default=0); hi = depth - 1 - height[i]
            for t in range(lo, hi + 1):
                if load[t] < P:
                    load[t] += 1; step[i] = t
                    if bt(i + 1): return True
                    load[t] -= 1; del step[i]
            return False
        if bt(1):
            return P, [load[t] for t in range(depth)]
    return None, None

def caterpillar(T, idx, memo={}):
    if idx in memo: return memo[idx]
    ch = T[idx][1]; nonleaf = [c for c in ch if T[c][0] > 1]
    r = len(nonleaf) <= 1 and all(caterpillar(T, c) for c in nonleaf)
    memo[idx] = r; return r

def residuals(s, Am, b, p):
    T, by_order = trees_upto(p + 1)
    g = {}; gam = {}; Phi = {}
    out = {}
    for idx, (o, ch) in enumerate(T):
        v = [mpf(1)] * s
        for c in ch:
            v = [x * y for x, y in zip(v, g[c])]
        gam[idx] = o
        for c in ch: gam[idx] *= gam[c]
        Phi[idx] = v
        g[idx] = [mp.fsum(Am[i][j] * v[j] for j in range(i)) for i in range(s)]
    for k in range(1, p + 2):
        rall = mpf(0); rcat = mpf(0); ncat = 0
        for idx in by_order[k]:
            r = abs(gam[idx] * mp.fsum(x * y for x, y in zip(b, Phi[idx])) - 1)
            rall = max(rall, r)
            if caterpillar(T, idx): rcat = max(rcat, r); ncat += 1
        out[k] = (len(by_order[k]), rall, ncat, rcat)
    return out

if __name__ == '__main__':
    p = int(sys.argv[1])
    for f in sys.argv[2:]:
        s, A, b = load(f)
        Am = [[A[(i + 1, j + 1)][0] if (i + 1, j + 1) in A else mpf(0) for j in range(s)] for i in range(s)]
        c = [mp.fsum(r) for r in Am]
        lev = levels(s, A); depth = max(lev) + 1
        sizes = [lev.count(L) for L in range(depth)]
        thr_same = all(levels(s, A, mpf(10) ** -e) == lev for e in (60, 50, 40, 30, 20))
        mask_full = all(((i, j) in A) == (lev[j - 1] < lev[i - 1]) for i in range(1, s + 1) for j in range(1, i))
        P, prof = min_processors(s, A, depth)
        print(f"== {f.split('/')[-1]}: s={s} depth={depth} level sizes={sizes} levels same for thresholds 1e-60..1e-20: {thr_same}; "
              f"listed entries = full level mask: {mask_full}")
        print(f"   least processors for a schedule in {depth} steps: {P} (one schedule's widths {prof})")
        print(f"   max|a_ij| {nstr(max(abs(x) for r in Am for x in r), 4)}  max|b_i| {nstr(max(abs(x) for x in b), 4)}  "
              f"c = {[nstr(x, 4) for x in c]}")
        # same-level pairs
        worst = None
        for L in range(depth):
            st = [i for i in range(s) if lev[i] == L]
            for x in range(len(st)):
                for y in range(x + 1, len(st)):
                    i, j = st[x], st[y]
                    rd = max(abs(Am[i][k] - Am[j][k]) for k in range(s))
                    gap = abs(c[i] - c[j])
                    if worst is None or rd < worst[0]: worst = (rd, gap, i + 1, j + 1, L)
                    if rd < mpf('0.05') or gap < mpf('0.05'):
                        print(f"   close pair: stages {i+1},{j+1} (level {L}) node gap {nstr(gap, 3)}, row distance {nstr(rd, 3)}, "
                              f"b = {nstr(b[i], 5)}, {nstr(b[j], 5)}")
        if worst: print(f"   smallest same-level row distance {nstr(worst[0], 3)} (stages {worst[2]},{worst[3]}, level {worst[4]}, node gap {nstr(worst[1], 3)})")
        small_b = [i + 1 for i in range(s) if abs(b[i]) < mpf(10) ** -40]
        unused = [k + 1 for k in range(s) if abs(b[k]) < mpf(10) ** -40 and all(abs(Am[i][k]) < mpf(10) ** -40 for i in range(s))]
        print(f"   |b_i| < 1e-40 at stages {small_b}; stages with b = 0 and zero column (unused): {unused}")
        res = residuals(s, Am, b, p)
        for k in sorted(res):
            n, ra, nc, rc = res[k]
            print(f"   order {k:2d}: {n:4d} trees, max residual {nstr(ra, 3):>9}; {nc:3d} caterpillar trees, max residual {nstr(rc, 3)}")
        sys.stdout.flush()
