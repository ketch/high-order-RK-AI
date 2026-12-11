"""Check a tableau file ("a i j re [im]" / "b i re [im]" lines) for linear order p: all caterpillar conditions
b w 1 = int_0^1 Q_w, |w| <= p-1, with c = A 1, in mpmath complex arithmetic. Prints the max relative defect through
order p and at order p+1, the levels (threshold 1e-30) and the largest number of stages on a level.
Usage: python3 check_tab.py file p [dps]
"""
import sys
from fractions import Fraction
import mpmath as mp

fn, p = sys.argv[1], int(sys.argv[2]); mp.mp.dps = int(sys.argv[3]) if len(sys.argv) > 3 else 60
A = {}; B = {}; S = 0
for ln in open(fn):
    t = ln.split()
    if not t or t[0].startswith('#'):
        continue
    if t[0] == 'a':
        i, j = int(t[1]), int(t[2]); A[(i, j)] = mp.mpc(t[3], t[4] if len(t) > 4 else 0); S = max(S, i)
    elif t[0] == 'b':
        i = int(t[1]); B[i] = mp.mpc(t[2], t[3] if len(t) > 3 else 0); S = max(S, i)
c = [sum(A.get((i, j), 0) for j in range(1, i)) for i in range(1, S + 1)]
bb = [B.get(i, 0) for i in range(1, S + 1)]
L = [0] * S
for i in range(S):
    for j in range(i):
        if abs(A.get((i + 1, j + 1), 0)) > mp.mpf('1e-30'):
            L[i] = max(L[i], L[j] + 1)
worst = {}
front = [([mp.mpc(1)] * S, [Fraction(1)], 0)]
for l in range(0, p + 1):
    new = []
    for col, q, ln in front:
        tau = sum(q[k] / (k + 1) for k in range(len(q)))
        val = sum(bb[i] * col[i] for i in range(S))
        d = abs(val * tau.denominator / tau.numerator - 1)
        worst[ln + 1] = max(worst.get(ln + 1, 0), d)
        if l < p:
            new.append(([c[i] * col[i] for i in range(S)], [Fraction(0)] + q, ln + 1))
            new.append(([sum(A.get((i + 1, j + 1), 0) * col[j] for j in range(i)) for i in range(S)],
                        [Fraction(0)] + [q[k] / (k + 1) for k in range(len(q))], ln + 1))
    front = new
print(fn)
print('  max relative defect by order (tree size |w|+1):', {k: mp.nstr(v, 3) for k, v in sorted(worst.items())})
print('  levels', L, ' depth', max(L) + 1, ' max stages per level', max(L.count(k) for k in set(L)))
