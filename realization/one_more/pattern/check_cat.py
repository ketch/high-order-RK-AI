"""Independent check from the definitions: reads only a tableau file; b w(A,C) 1 = <w(J,t) 1> for EVERY word w in A, C with |w| <= p-1, c = A1.
python3 check_cat.py file p     (uses integers scaled by 2^300, no code of the construction)"""
import sys
from fractions import Fraction as Fr
from decimal import Decimal
B = 300; ONE = 1 << B
def rd(t): q = Fr(t); return (q.numerator*ONE)//q.denominator
a, b = {}, {}
for l in open(sys.argv[1]):
    w = l.split()
    if w and w[0] == 'a': a[int(w[1]), int(w[2])] = rd(w[3])
    elif w and w[0] == 'b': b[int(w[1])] = rd(w[2])
p = int(sys.argv[2]); n = max(b); assert all(i > j for i, j in a), 'not explicit'
R = [[(j-1, a[i, j]) for j in range(1, i) if a.get((i, j))] for i in range(1, n+1)]; bb = [b[i] for i in range(1, n+1)]
c = [sum(x for _, x in r) for r in R]; worst = {}
def go(v, q, L):
    """v = column of a word, q = its polynomial (coefficients, exact)"""
    e = abs((sum(x*y for x, y in zip(bb, v)) >> B)-rd(sum(x/(i+1) for i, x in enumerate(q)))); worst[L] = max(worst.get(L, (0, 0))[0], e), worst.get(L, (0, 0))[1]+1
    if L == p: return
    go([sum(x*v[j] for j, x in r) >> B for r in R], [Fr(0)]+[x/(i+1) for i, x in enumerate(q)], L+1)
    go([(x*y) >> B for x, y in zip(c, v)], [Fr(0)]+q, L+1)
go([ONE]*n, [Fr(1)], 0)
print('stages', n, 'nodes', ' '.join('%.5f' % (x/ONE) for x in c)); tot = 0
for L in sorted(worst): print('word length', L, '(order %d)' % (L+1), 'words', worst[L][1], 'max error %.2e' % (worst[L][0]/ONE))
