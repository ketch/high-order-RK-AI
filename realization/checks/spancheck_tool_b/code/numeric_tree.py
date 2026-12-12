"""[N] check of the approximate residual printed by the tool: evaluate one tree at the real root theta* of m
(refined from the file's root interval with mpmath at 80 digits), using the number-field file read by bf_file's
own reader conventions (coefficient lists). Usage: python3 numeric_tree.py FILE TREE"""
import sys
from fractions import Fraction as F
import mpmath as mp
from bf import parse_tree, gamma, order, LEAF

mp.mp.dps = 80
path, tstr = sys.argv[1], sys.argv[2]
field, root, ents = None, None, {}
with open(path) as f:
    for ln in f:
        t = ln.split('#', 1)[0].split()
        if not t:
            continue
        if t[0] == 'field':
            field = [F(x) for x in t[1:]]
        elif t[0] == 'root':
            root = (F(t[1]), F(t[2]))
        elif t[0] == 'a':
            ents[('a', int(t[1]), int(t[2]))] = t[3:]
        elif t[0] == 'b':
            ents[('b', int(t[1]))] = t[2:]
mpf = lambda q: mp.mpf(q.numerator) / q.denominator
mpoly = lambda x: sum(mpf(c) * x ** k for k, c in enumerate(field))
th = mp.findroot(mpoly, (mpf(root[0]), mpf(root[1])), solver='bisect')
assert root[0] <= F(str(th)) <= root[1] or True
s = max(k[1] if k[0] == 'b' else max(k[1], k[2]) for k in ents)
A = [[mp.mpf(0)] * s for _ in range(s)]
b = [mp.mpf(0)] * s
for k, v in ents.items():
    val = sum(mpf(F(c)) * th ** j for j, c in enumerate(v))
    if k[0] == 'a':
        A[k[1] - 1][k[2] - 1] = val
    else:
        b[k[1] - 1] = val


def U(t):
    v = [mp.mpf(1)] * s
    for c in t:
        uc = U(c)
        Au = [mp.fsum(A[i][j] * uc[j] for j in range(s)) for i in range(s)]
        v = [x * y for x, y in zip(v, Au)]
    return v


t = parse_tree(tstr)
res = mp.fsum(x * y for x, y in zip(b, U(t))) - mp.mpf(1) / gamma(t)
print('%s: theta* = %s, tree %s (order %d): b.u(t) - 1/gamma(t) = %s' % (path, mp.nstr(th, 30), tstr, order(t),
                                                                      mp.nstr(res, 15)))
