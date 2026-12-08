"""Exact check over Q(sqrt 21) of the facts on Cooper and Verner's method used in Section 3 of NOTES.md: order 8 (all 200 trees),
stage errors O(h^5) at the stages 8 to 11, weights 0 exactly at the stages 2 to 7. python3 -B cv_check.py"""
from fractions import Fraction as Q
from build import cv8
class S:
    """x + y sqrt 21"""
    __slots__ = ('x', 'y')
    def __init__(s, x, y=0): s.x, s.y = Q(x), Q(y)
    @staticmethod
    def of(o): return o if isinstance(o, S) else S(o)
    def __add__(s, o): o = S.of(o); return S(s.x + o.x, s.y + o.y)
    __radd__ = __add__
    def __neg__(s): return S(-s.x, -s.y)
    def __sub__(s, o): return s + (-S.of(o))
    def __rsub__(s, o): return S.of(o) - s
    def __mul__(s, o): o = S.of(o); return S(s.x * o.x + 21 * s.y * o.y, s.x * o.y + s.y * o.x)
    __rmul__ = __mul__
    def __eq__(s, o): o = S.of(o); return s.x == o.x and s.y == o.y
def tot(it):
    r = S(0)
    for x in it: r = r + x
    return r
A, b = cv8(S(0, 1)); A = [[S.of(x) for x in r] for r in A]; b = [S.of(x) for x in b]; c = [tot(r) for r in A]; assert [i + 1 for i in range(11) if b[i] == 0] == list(range(2, 8))
print('nodes (x, y) = x + y sqrt 21:', [(str(x.x), str(x.y)) for x in c]); U = {}; v = [99] * 11; cnt = 0; fails = [0] * 10
def forests(left, s, i):
    if not left: yield [S(1)] * 11, 1; return
    for m in range(min(left, s), 0, -1):
        for q in range(i if m == s else len(U[m]) - 1, -1, -1):
            for X, g in forests(left - m, m, q): u, h = U[m][q]; yield [x * y for x, y in zip(X, u)], g * h
for k in range(1, 10):
    L = list(forests(k - 1, k - 1, len(U[k - 1]) - 1)) if k > 1 else [([S(1)] * 11, 1)]; U[k] = []
    for X, g in L:
        g *= k; cnt += k <= 8; fails[k] += not tot(x * y for x, y in zip(b, X)) == Q(1, g); u = [tot(a * y for a, y in zip(r, X)) for r in A]; U[k].append((u, g)); pw = [S(1)] * 11
        for _ in range(k): pw = [x * y for x, y in zip(pw, c)]
        for i in range(11):
            if v[i] == 99 and not u[i] == pw[i] * Q(1, g): v[i] = k
print('trees through order 8:', cnt, ' failing:', sum(fails[:9]), ' failing at order 9:', fails[9], 'of', len(L)); print('valuations of the stage errors (99: no error through h^9):', v); assert cnt == 200 and not sum(fails[:9]) and min(v[7:]) >= 5 and v[0] == 99 and fails[9]
