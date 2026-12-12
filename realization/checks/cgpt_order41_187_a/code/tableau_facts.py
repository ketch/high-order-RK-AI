"""Facts about the printed tableau: size, explicitness, zero weights, range of c, near-coincident abscissae.
Usage: python3 -I tableau_facts.py FILE STAGES"""
import sys
from fractions import Fraction as Fr
import mpmath as mp
mp.mp.dps = 300
path, s = sys.argv[1], int(sys.argv[2])
A = {}; b = {}; head = []
for line in open(path):
    if line.startswith('#'): head.append(line.rstrip()); continue
    if not line.strip(): continue
    t = line.split()
    if t[0] == 'a': A[(int(t[1]), int(t[2]))] = mp.mpf(t[3])
    elif t[0] == 'b': b[int(t[1])] = mp.mpf(t[2])
    else: raise SystemExit('bad line ' + line)
print('\n'.join(head))
assert sorted(b) == list(range(1, s+1)), 'b indices'
assert all(1 <= j < i <= s for i, j in A), 'not strictly lower triangular'
print('entries listed: a', len(A), '(strict lower part has', s*(s-1)//2, '), b', len(b))
print('nonzero a:', sum(1 for v in A.values() if v != 0), '; b == 0 at', sum(1 for v in b.values() if v == 0), 'stages:',
      [i for i in range(1, s+1) if b[i] == 0])
c = [mp.fsum(A.get((i, j), 0) for j in range(1, i)) for i in range(1, s+1)]
print('max |a| = %s at %s; max |b| = %s' % (mp.nstr(max(abs(v) for v in A.values()), 5),
      max(A, key=lambda k: abs(A[k])), mp.nstr(max(abs(v) for v in b.values()), 5)))
print('sum b - 1 =', mp.nstr(mp.fsum(b.values())-1, 5))
print('range of c: [%s, %s]' % (mp.nstr(min(c), 8), mp.nstr(max(c), 8)))
out = [(i+1, mp.nstr(x, 10)) for i, x in enumerate(c) if x < -mp.mpf('1e-30') or x > 1+mp.mpf('1e-30')]
print('stages with c outside [0,1] (1-based index, c):', out)
# near coincidences of abscissae (exact equalities are allowed outside multiplication supports)
pairs = []
for i in range(s):
    for j in range(i):
        d = abs(c[i]-c[j])
        if d < mp.mpf('1e-3'): pairs.append((mp.nstr(d, 3), j+1, i+1, mp.nstr(c[i], 8)))
pairs.sort(key=lambda t: mp.mpf(t[0]))
print('pairs of stages with |c_i - c_j| < 1e-3 (distance, j, i, c_i):', len(pairs))
for p in pairs[:60]: print('  ', p)
