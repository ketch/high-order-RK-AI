"""Structure checks of two tableau files (lines "a i j value", "b i value", 1-based):
strictly lower triangular, no duplicate entries, stage count, every stage influences the output,
stages with equal nodes c_i = c_k (and whether their rows also agree), and the differences between the two files.
Usage: python3 structure_check.py FILE1 FILE2 STAGES"""
import sys, hashlib
from mpmath import mp, mpf, nstr
mp.dps = 120
n = int(sys.argv[3])
def load(f):
    A = {}; b = {}; hdr = []
    for l in open(f):
        w = l.split()
        if not w: continue
        if w[0][0] == '#': hdr.append(l.strip()); continue
        if w[0] == 'a':
            i, j = int(w[1]), int(w[2]); assert 1 <= j < i <= n, ('not strictly lower triangular', i, j)
            assert (i, j) not in A, 'duplicate'; A[(i, j)] = mpf(w[3])
        else:
            assert w[0] == 'b' and len(w) == 3; i = int(w[1]); assert 1 <= i <= n and i not in b; b[i] = mpf(w[2])
    assert sorted(b) == list(range(1, n + 1)), 'b must have exactly STAGES entries'
    return A, b, hdr
res = []
for f in sys.argv[1:3]:
    A, b, hdr = load(f); res.append((A, b))
    print(f.split('/')[-1], 'md5', hashlib.md5(open(f, 'rb').read()).hexdigest())
    for x in hdr: print('   ', x)
    print('   a entries', len(A), '(nonzero %d)' % sum(1 for v in A.values() if v != 0), 'of', n*(n-1)//2,
          'strictly lower; b entries', len(b), '(nonzero %d)' % sum(1 for v in b.values() if v != 0))
    used = {j for j in b if b[j] != 0}
    for i in range(n, 0, -1):
        if i in used: used |= {j for (ii, j), v in A.items() if ii == i and v != 0}
    print('   stages that influence the output:', len(used), 'of', n, '; rows of A with entries:', len({i for i, _ in A}),
          '; highest stage index used:', max(max(i for i, _ in A), max(b)))
    c = [mp.fsum(v for (ii, _), v in A.items() if ii == i) for i in range(1, n + 1)]
    pairs = [(i, k) for i in range(n) for k in range(i + 1, n) if abs(c[i] - c[k]) < mpf(10)**-30]
    print('   pairs of stages with equal nodes (|c_i - c_k| < 1e-30):', len(pairs), '; largest row difference for each:',
          ', '.join('(%d,%d): %s' % (i + 1, k + 1, nstr(max(abs(A.get((k + 1, j), 0) - A.get((i + 1, j), 0)) for j in range(1, k + 1)), 2)) for i, k in pairs))
(A1, b1), (A2, b2) = res
keys = set(A1) | set(A2); d = [abs(A1.get(k, 0) - A2.get(k, 0)) for k in keys]
c1 = [mp.fsum(v for (ii, _), v in A1.items() if ii == i) for i in range(1, n + 1)]
c2 = [mp.fsum(v for (ii, _), v in A2.items() if ii == i) for i in range(1, n + 1)]
print('difference: max|a1 - a2| %s; entries differing by more than 1e-6: %d of %d; max|b1 - b2| %s; max|c1 - c2| %s'
      % (nstr(max(d), 3), sum(1 for x in d if x > 1e-6), len(keys), nstr(max(abs(b1[i] - b2[i]) for i in b1), 3),
         nstr(max(abs(x - y) for x, y in zip(c1, c2)), 3)))
