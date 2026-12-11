"""Independent checker B (2026-12-11) for realization/parallel/NOTES2.md, item 1-2.

Own code, written before reading the author's scripts. For each tableau file (lines "a i j v", "b i v"):
 - classical order: b.Phi(t) = 1/gamma(t) for all rooted trees through order p+1 (trees enumerated here),
   Phi(t) = prod_children (A Phi(child)), leaf -> ones (so c = A 1 is implied, not read from the file);
 - linear order: the same restricted to caterpillar trees (each vertex has at most one non-leaf child);
 - levels: lev(1) = 0, lev(i) = 1 + max lev(j) over j < i with |a_ij| > thr (0 if no such j); depth = 1 + max lev;
   computed for thr = 0 (exact nonzero) and thr = 1e-60, 1e-40, 1e-20;
 - node gaps within each level, row distances within each level, max |b_i|, max |a_ij|;
 - reduction to an irreducible equivalent method (remove stages that do not influence the output; merge stages
   with equal rows in the coarsest stable partition), with tolerance tol, repeated until nothing changes.
Arithmetic: mpmath, 150 digits.
"""
import sys, itertools
from functools import lru_cache
import mpmath as mp

mp.mp.dps = 150


# ---------------- trees ----------------
def trees_of_order(n, _memo={}):
    """Rooted trees with n vertices as canonical nested sorted tuples (a tree = tuple of child trees)."""
    if n in _memo:
        return _memo[n]
    if n == 1:
        res = [()]
    else:
        res = set()
        # children multiset: partitions of n-1 into tree sizes
        for parts in partitions(n - 1):
            choices = [trees_of_order(k) for k in parts]
            for combo in itertools.product(*choices):
                res.add(tuple(sorted(combo)))
        res = sorted(res)
    _memo[n] = res
    return res


def partitions(n, maxpart=None):
    if maxpart is None:
        maxpart = n
    if n == 0:
        yield []
        return
    for k in range(min(n, maxpart), 0, -1):
        for rest in partitions(n - k, k):
            yield [k] + rest


def order(t):
    return 1 + sum(order(c) for c in t)


def gamma(t):
    g = order(t)
    for c in t:
        g *= gamma(c)
    return g


def is_caterpillar(t):
    nonleaf = [c for c in t if len(c) > 0]
    if len(nonleaf) > 1:
        return False
    return all(is_caterpillar(c) for c in nonleaf)


# ---------------- reading ----------------
def read_tableau(fn):
    A = {}
    b = {}
    s = 0
    other = []
    for line in open(fn):
        line = line.strip()
        if not line or line.startswith('#'):
            continue
        f = line.split()
        if f[0] == 'a' and len(f) == 4:
            i, j = int(f[1]), int(f[2])
            assert (i, j) not in A, ('duplicate', fn, i, j)
            assert j < i, ('not strictly lower', fn, i, j)
            A[(i, j)] = mp.mpf(f[3])
            s = max(s, i)
        elif f[0] == 'b' and len(f) == 3:
            i = int(f[1])
            assert i not in b
            b[i] = mp.mpf(f[2])
            s = max(s, i)
        else:
            other.append(line)
    assert not other, ('unparsed lines', fn, other[:3])
    Am = [[mp.mpf(0)] * s for _ in range(s)]
    for (i, j), v in A.items():
        Am[i - 1][j - 1] = v
    bv = [b.get(i + 1, mp.mpf(0)) for i in range(s)]
    return Am, bv


# ---------------- order ----------------
def defects(A, b, pmax, only_cat=False):
    s = len(b)

    @lru_cache(maxsize=None)
    def Phi(t):
        v = [mp.mpf(1)] * s
        for c in t:
            w = APhi(c)
            v = [v[i] * w[i] for i in range(s)]
        return tuple(v)

    @lru_cache(maxsize=None)
    def APhi(t):
        x = Phi(t)
        return tuple(mp.fsum(A[i][k] * x[k] for k in range(i)) for i in range(s))

    out = {}
    for n in range(1, pmax + 1):
        worst = mp.mpf(0)
        cnt = 0
        for t in trees_of_order(n):
            if only_cat and not is_caterpillar(t):
                continue
            cnt += 1
            x = Phi(t)
            val = mp.fsum(b[i] * x[i] for i in range(s))
            d = abs(gamma(t) * val - 1)  # relative defect, as in the file headers
            worst = max(worst, d)
        out[n] = (cnt, worst)
    return out


# ---------------- levels ----------------
def levels(A, thr):
    s = len(A)
    lev = [0] * s
    for i in range(s):
        deps = [lev[j] for j in range(i) if abs(A[i][j]) > thr]
        lev[i] = 1 + max(deps) if deps else 0
    return lev


def level_sizes(lev):
    d = max(lev) + 1
    return [lev.count(L) for L in range(d)]


# ---------------- reduction ----------------
def reduce_method(A, b, tol):
    """Return (A', b', log) of an irreducible equivalent method (stages kept in original order)."""
    log = []
    A = [row[:] for row in A]
    b = b[:]
    labels = [[i + 1] for i in range(len(b))]
    while True:
        changed = False
        s = len(b)
        # 1) influence: stage j used if b_j != 0 or a_ij != 0 for some used i > j
        used = [False] * s
        for j in range(s - 1, -1, -1):
            if abs(b[j]) > tol or any(used[i] and abs(A[i][j]) > tol for i in range(j + 1, s)):
                used[j] = True
        if not all(used):
            keep = [j for j in range(s) if used[j]]
            log.append('remove unused stages %s' % [labels[j] for j in range(s) if not used[j]])
            A = [[A[i][j] for j in keep] for i in keep]
            b = [b[j] for j in keep]
            labels = [labels[j] for j in keep]
            changed = True
            s = len(b)
        # 2) coarsest partition with equal block row sums
        blk = [0] * s
        while True:
            nb = max(blk) + 1
            sig = []
            for i in range(s):
                sums = [mp.fsum(A[i][k] for k in range(s) if blk[k] == B) for B in range(nb)]
                sig.append((blk[i], sums))
            # group stages with same old block and sums equal within tol
            newblk = [-1] * s
            reps = []
            for i in range(s):
                for r, (ri, rb) in enumerate(reps):
                    if sig[i][0] == rb and all(abs(x - y) <= tol for x, y in zip(sig[i][1], sig[ri][1])):
                        newblk[i] = r
                        break
                else:
                    reps.append((i, sig[i][0]))
                    newblk[i] = len(reps) - 1
            if max(newblk) == max(blk):
                break
            blk = newblk
        nb = max(blk) + 1
        if nb < s:
            members = [[i for i in range(s) if blk[i] == B] for B in range(nb)]
            order_ = sorted(range(nb), key=lambda B: members[B][0])
            members = [members[B] for B in order_]
            newA = [[mp.fsum(A[m[0]][k] for k in mm) for mm in members] for m in members]
            newb = [mp.fsum(b[k] for k in m) for m in members]
            for m in members:
                if len(m) > 1:
                    log.append('merge stages %s (row distance %s, b sum %s)' % (
                        [labels[k] for k in m],
                        mp.nstr(max(max(abs(A[m[0]][k] - A[x][k]) for k in range(s)) for x in m), 3),
                        mp.nstr(newb[members.index(m)], 5)))
            labels = [sum((labels[k] for k in m), []) for m in members]
            A, b = newA, newb
            changed = True
        if not changed:
            return A, b, labels, log


def same_level_stats(A, b, lev):
    s = len(b)
    c = [mp.fsum(A[i]) for i in range(s)]
    out = []
    for L in range(max(lev) + 1):
        st = [i for i in range(s) if lev[i] == L]
        if len(st) < 2:
            out.append((L, st, None, None, None))
            continue
        gap = min((abs(c[i] - c[j]), i + 1, j + 1) for i, j in itertools.combinations(st, 2))
        rd = min((max(abs(A[i][k] - A[j][k]) for k in range(s)), i + 1, j + 1)
                 for i, j in itertools.combinations(st, 2))
        out.append((L, [x + 1 for x in st], gap, rd, None))
    return c, out


def main(fn, pclaim, lin):
    A, b = read_tableau(fn)
    s = len(b)
    print('=' * 100)
    print(fn, 'stages', s)
    pm = pclaim + 1
    dc = defects(A, b, pm, only_cat=False) if not lin else None
    dl = defects(A, b, pm, only_cat=True)
    if dc:
        print('classical: order n: (#trees, max |gamma b.Phi - 1|)')
        for n in dc:
            print('  ', n, dc[n][0], mp.nstr(dc[n][1], 3))
    print('caterpillar (linear): order n: (#trees, max defect)')
    for n in dl:
        print('  ', n, dl[n][0], mp.nstr(dl[n][1], 3))
    if lin:
        dc5 = defects(A, b, 5)
        print('classical (for the linear files), through order 5:',
              [(n, dc5[n][0], mp.nstr(dc5[n][1], 3)) for n in dc5])
    for thr in [0, mp.mpf('1e-60'), mp.mpf('1e-40'), mp.mpf('1e-20')]:
        lev = levels(A, thr)
        print('thr %s: levels %s depth %d sizes %s' % (mp.nstr(thr, 2), lev, max(lev) + 1, level_sizes(lev)))
    small = sorted((abs(A[i][j]), i + 1, j + 1) for i in range(s) for j in range(i) if A[i][j] != 0)[:3]
    print('smallest nonzero |a_ij|:', [(mp.nstr(x, 3), i, j) for x, i, j in small])
    lev = levels(A, 0)
    c, st = same_level_stats(A, b, lev)
    print('c =', [mp.nstr(x, 6) for x in c])
    print('max |a_ij| %s, max |b_i| %s (stage %d), min |b_i| %s (stage %d)' % (
        mp.nstr(max(abs(x) for r in A for x in r), 4),
        mp.nstr(max(abs(x) for x in b), 4), max(range(s), key=lambda i: abs(b[i])) + 1,
        mp.nstr(min(abs(x) for x in b), 4), min(range(s), key=lambda i: abs(b[i])) + 1))
    for L, sts, gap, rd, _ in st:
        if gap is None:
            print('  level %d: stages %s' % (L, [x + 1 for x in sts]))
        else:
            print('  level %d: stages %s  min node gap %s (stages %d,%d)  min row distance %s (stages %d,%d)' % (
                L, sts, mp.nstr(gap[0], 4), gap[1], gap[2], mp.nstr(rd[0], 4), rd[1], rd[2]))
    for tol in [mp.mpf('1e-50'), mp.mpf('1e-30')]:
        Ar, br, labels, log = reduce_method(A, b, tol)
        levr = levels(Ar, tol)
        print('reduction tol %s: %d stages, depth %d, sizes %s' % (
            mp.nstr(tol, 2), len(br), max(levr) + 1, level_sizes(levr)))
        for l in log:
            print('    ', l)
        if len(br) < s:
            dr = defects(Ar, br, pm, only_cat=lin)
            print('    reduced method defects:', [(n, dr[n][0], mp.nstr(dr[n][1], 3)) for n in dr])
            print('    reduced max |a_ij| %s, max |b| %s, labels %s' % (
                mp.nstr(max(abs(x) for r in Ar for x in r), 4), mp.nstr(max(abs(x) for x in br), 4), labels))
    sys.stdout.flush()


if __name__ == '__main__':
    # sanity: tree counts
    cnt = [len(trees_of_order(n)) for n in range(1, 11)]
    print('trees per order', cnt, 'cumulative', list(itertools.accumulate(cnt)))
    print('caterpillars per order', [sum(is_caterpillar(t) for t in trees_of_order(n)) for n in range(1, 11)])
    for arg in sys.argv[1:]:
        fn, p, kind = arg.split(':')
        main(fn, int(p), kind == 'lin')
