"""All conditions b w(A,C) 1 = int_0^1 w(J,t)1, |w| <= p-1, for p = 17, from a tableau file only (c = A1 is computed).
Every word of length <= 16 is written as w1 w2 with |w1|, |w2| <= 8; the row b w1 and the column w2 1 are multiplied.  Length 17 as a control (must fail).
usage: check_words.py FILE [P] [perturb]      perturb: a_(20,15) is changed by 1e-40 (control)"""
import sys
from fractions import Fraction as Fr
from mpmath import mp, mpf, nstr, fdot
mp.dps = 120
a = {}; b = {}
for l in open(sys.argv[1]):
    q = l.split()
    if q and q[0] == 'a': a[int(q[1])-1, int(q[2])-1] = mpf(q[3])
    if q and q[0] == 'b': b[int(q[1])-1] = mpf(q[2])
n = len(b); p = int(sys.argv[2]) if len(sys.argv) > 2 else 17
if len(sys.argv) > 3: a[19, 14] += mpf(10)**-40
assert all(j <= i for i, j in a); z = mpf(0)
A = [[a.get((i, j), z) for j in range(n)] for i in range(n)]; c = [sum(A[i]) for i in range(n)]
h1 = (p-1)//2; h2 = p-h1                         # rows up to length h1, columns up to length h2, so lengths up to p
cols = [[([mpf(1)]*n, Fr(1))]]                   # column, coefficient of t^l
for l in range(h2):
    cols.append([e for v, k in cols[-1] for e in (([fdot(A[i][:i+1], v[:i+1]) for i in range(n)], k/(l+1)), ([c[i]*v[i] for i in range(n)], k))])
rows = [[([b[i] for i in range(n)], '')]]        # row b w1 and the word w1 (applied from the right end)
for l in range(h1):
    rows.append([e for v, w in rows[-1] for e in (([fdot([v[i] for i in range(j, n)], [A[i][j] for i in range(j, n)]) for j in range(n)], w+'A'), ([v[j]*c[j] for j in range(n)], w+'C'))])
def val(w, l):                                   # int_0^1 w(J,t) t^l
    k = Fr(1)
    for x in reversed(w):
        if x == 'A': k /= l+1
        l += 1
    return k/(l+1)
for L in range(p+1):
    r = min(L, h1); m = max(0, L-h2); r = max(min(r, L//2), m); s = L-r; big = z; rel = z; cnt = 0; bad = 0
    for v, w in rows[r]:
        e0 = val(w, s); e0 = mpf(e0.numerator)/e0.denominator
        for x, k in cols[s]:
            ex = e0*k.numerator/k.denominator; d = abs(fdot(v, x)-ex); big = max(big, d); rel = max(rel, d/ex); cnt += 1; bad += d > mpf(10)**-60
    print(f'length {L}: {cnt} words, largest residual {nstr(big,3)}, largest relative residual {nstr(rel,3)}, residual > 1e-60: {bad}', flush=True)
print('nodes', [nstr(x, 6) for x in c]); print('diagonal', [nstr(A[i][i], 5) for i in range(n)])
d = sorted((abs(c[i]-c[j]), i+1, j+1) for i in range(n) for j in range(i)); print('closest nodes', [(nstr(x, 3), i, j) for x, i, j in d[:3]])
print('max |a|', nstr(max(abs(x) for x in a.values()), 4), 'max |b|', nstr(max(abs(x) for x in b.values()), 4), 'min |b|', nstr(min(abs(x) for x in b.values()), 4))
