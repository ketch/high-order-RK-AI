"""Structure checks of tableau files (lines "a i j value", "b i value", 1-based), checker B of realization/explicit33.
For each file: md5, strictly lower triangular, no duplicates, exactly STAGES b entries, nonzero counts, stages that influence
the output, pairs of equal nodes (and whether their rows agree), max |a|, max |b|, node range.
Then pairwise differences between the files.
Usage: python3 structure33.py STAGES FILE1 [FILE2 ...]"""
import sys, hashlib
from mpmath import mp, mpf, nstr
mp.dps = 130
n = int(sys.argv[1])

def load(f):
    A = {}; b = {}
    for l in open(f):
        w = l.split()
        if not w or w[0][0] == '#': continue
        if w[0] == 'a':
            i, j = int(w[1]), int(w[2]); assert len(w) == 4 and 1 <= j < i <= n, ('not strictly lower triangular', i, j)
            assert (i, j) not in A, 'duplicate'; A[(i, j)] = mpf(w[3])
        else:
            assert w[0] == 'b' and len(w) == 3; i = int(w[1]); assert 1 <= i <= n and i not in b, 'bad b'; b[i] = mpf(w[2])
    assert sorted(b) == list(range(1, n + 1)), 'b must have exactly STAGES entries'
    return A, b

res = []
for f in sys.argv[2:]:
    A, b = load(f); res.append((f, A, b))
    print(f.split('/')[-1], 'md5', hashlib.md5(open(f, 'rb').read()).hexdigest())
    print('   a entries %d (nonzero %d) of %d strictly lower; nonzero b %d of %d' % (len(A), sum(1 for v in A.values() if v != 0),
          n*(n-1)//2, sum(1 for v in b.values() if v != 0), n))
    used = {j for j in b if b[j] != 0}
    for i in range(n, 0, -1):
        if i in used: used |= {j for (ii, j), v in A.items() if ii == i and v != 0}
    print('   stages that influence the output: %d of %d; missing: %s' % (len(used), n, sorted(set(range(1, n + 1)) - used)))
    c = [mp.fsum(v for (ii, _), v in A.items() if ii == i) for i in range(1, n + 1)]
    print('   nodes in [%s, %s]; max|a| %s; max|b| %s; sum b - 1 = %s' % (nstr(min(c), 6), nstr(max(c), 6),
          nstr(max(abs(v) for v in A.values()), 3), nstr(max(abs(v) for v in b.values()), 3), nstr(mp.fsum(b.values()) - 1, 3)))
    pairs = [(i, k) for i in range(n) for k in range(i + 1, n) if abs(c[i] - c[k]) < mpf(10)**-30]
    print('   pairs of equal nodes (|c_i - c_k| < 1e-30): %d' % len(pairs))
    for i, k in pairs:
        d = max(abs(A.get((k + 1, j), 0) - A.get((i + 1, j), 0)) for j in range(1, k + 1))
        print('     (%d, %d) c = %s, max row difference %s' % (i + 1, k + 1, nstr(c[i], 6), nstr(d, 3)))
    srt = sorted(range(n), key=lambda i: c[i]); gaps = sorted((abs(c[srt[q+1]] - c[srt[q]]), srt[q] + 1, srt[q+1] + 1) for q in range(n - 1))
    print('   smallest nonzero node gaps:', ', '.join(['%s (%d,%d)' % (nstr(g, 2), i, k) for g, i, k in gaps if g >= mpf(10)**-30][:6]))
for x in range(len(res)):
    for y in range(x + 1, len(res)):
        (f1, A1, b1), (f2, A2, b2) = res[x], res[y]; keys = set(A1) | set(A2); d = [abs(A1.get(k, 0) - A2.get(k, 0)) for k in keys]
        c1 = [mp.fsum(v for (ii, _), v in A1.items() if ii == i) for i in range(1, n + 1)]
        c2 = [mp.fsum(v for (ii, _), v in A2.items() if ii == i) for i in range(1, n + 1)]
        same68 = max((abs(A1.get((i, j), 0) - A2.get((i, j), 0)) for i in range(1, 69) for j in range(1, i)), default=0)
        print('%s vs %s: max|a1-a2| %s, entries differing by > 1e-6: %d of %d; max|b1-b2| %s; max|c1-c2| %s; max difference in rows 1..68: %s'
              % (f1.split('/')[-1], f2.split('/')[-1], nstr(max(d), 3), sum(1 for q in d if q > 1e-6), len(keys),
                 nstr(max(abs(b1[i] - b2[i]) for i in b1), 3), nstr(max(abs(p - q) for p, q in zip(c1, c2)), 3), nstr(same68, 3)))
