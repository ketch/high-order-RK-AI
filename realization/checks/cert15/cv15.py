"""Exact test over Q(sqrt 21) of the 11-stage method of Cooper and Verner (coefficients typed in construct15.py), and of the 4-stage seed over Q"""
from fractions import Fraction as Q
import treetest
from construct15 import cooper_verner, rk4, CV_V, PAR, INF


class K:
    __slots__ = ("x", "y")
    def __init__(s, x, y=0): s.x, s.y = Q(x), Q(y)
    def __add__(s, o): o = o if isinstance(o, K) else K(o); return K(s.x + o.x, s.y + o.y)
    __radd__ = __add__
    def __mul__(s, o): o = o if isinstance(o, K) else K(o); return K(s.x * o.x + 21 * s.y * o.y, s.x * o.y + s.y * o.x)
    __rmul__ = __mul__
    def __bool__(s): return s.x != 0 or s.y != 0
    def __eq__(s, o): o = o if isinstance(o, K) else K(o); return s.x == o.x and s.y == o.y


def check(A, b, c, order):
    s = len(b)
    A = [[K(*r[j]) if j < len(r) else K(0) for j in range(s)] for r in A]
    b = [K(*x) for x in b]; c = [K(*x) for x in c]
    assert all(sum(r, K(0)) == x for r, x in zip(A, c))
    fails, v = {}, [INF] * s
    powc = [[K(1)] * s]
    for _ in range(order):
        powc.append([x * y for x, y in zip(powc[-1], c)])
    # stage errors: gamma(t) (A Phi(t))_s = c_s^|t|; collected through extra weight vectors
    trees = []
    treetest.run([[(j, x) for j, x in enumerate(r) if x] for r in A], b, order, lambda x: x, lambda x, g: not (x * g == 1), K(1),
                 lambda n, cnt, ds: fails.__setitem__(n, (cnt, sum(ds))))
    for i in range(s):
        for_stage = {}
        if not any(A[i]):
            continue
        treetest.run([[(j, x) for j, x in enumerate(r) if x] for r in A], A[i], order - 1 if order > 6 else order, lambda x: x, lambda x, g: x * g,
                     K(1), lambda n, cnt, ds: for_stage.__setitem__(n, all(d == powc[n][i] for d in ds)))
        bad = [n for n in for_stage if not for_stage[n]]
        v[i] = min(bad) if bad else INF
    return fails, v


A, b, c = cooper_verner()
f, v = check(A, b, c, 8)
print("Cooper-Verner over Q(sqrt 21): (trees, failing) by order:", f)
print("  zero weights at stages", [i + 1 for i, x in enumerate(b) if x == (0, 0)], " valuations of the stage errors", v)
assert all(x[1] == 0 for x in f.values()) and v == CV_V
f9, _ = check(A, b, c, 9)
print("  order 9: (trees, failing)", f9[9])
A[8] = list(A[8]); A[8][7] = (A[8][7][0] + Q(1, 10 ** 6), A[8][7][1]); A[8][0] = (A[8][0][0] - Q(1, 10 ** 6), Q(0))
print("  control, one entry changed by 1e-6:", check(A, b, c, 8)[0])
A, b, c = rk4(*PAR["seed"])
f, v = check([[(x, 0) for x in r] for r in A], [(x, 0) for x in b], [(x, 0) for x in c], 5)
print("4-stage seed over Q:", f, " b =", [str(x) for x in b])
assert all(f[n][1] == 0 for n in range(1, 5))
