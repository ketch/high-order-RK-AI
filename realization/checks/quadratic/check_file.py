"""Reads method_M2_order4.txt and evaluates the 8 order conditions; then tests the short proof of Lemma 2a:
with nu = coefficient of t^(e+h) all new z_s are nonzero for random nodes (over Q, steps m = 1..3)."""
import random
from fractions import Fraction as Q
from construct import System, mono
d = {}
for ln in open("method_M2_order4.txt"):
    if ln.strip() and ln[0] != "#": a, v = ln.split("="); d[a.strip()] = [Q(x) for x in v.split()]
b, c = d["b"], d["c"]; A = [d[f"A[{i}]"] + [Q(0)] * (9 - i) for i in range(1, 9)]
dot = lambda u, v: sum(x * y for x, y in zip(u, v)); mul = lambda v: [dot(r, v) for r in A]
assert mul([1] * 8) == c; Ac = mul(c); c2 = [x * x for x in c]
vals = [sum(b), dot(b, c), dot(b, c2), dot(b, Ac), dot(b, [x ** 3 for x in c]), dot(b, [x * y for x, y in zip(c, Ac)]), dot(b, mul(c2)), dot(b, mul(Ac))]
assert vals == [1, Q(1, 2), Q(1, 3), Q(1, 6), Q(1, 4), Q(1, 8), Q(1, 12), Q(1, 24)]; print("file: 8 conditions hold:", *vals)
rg = random.Random(2); it = iter(rg.sample(range(1, 2000), 100)); s = System(Q)
for m in range(1, 4):
    import copy
    e = s.e; h = 2 * m - 1; xs = {l: [Q(next(it), 1000) for _ in range(h - l)] for l in range(h)}
    t = copy.deepcopy(s); n0 = len(s.c)
    try: t.step(m, h, mono(e + h, Q), lambda l: xs[l])
    except ArithmeticError: pass                     # this nu need not satisfy Lemma 3; only z is of interest
    assert len(t.c) == n0 + h * (h + 1) // 2 and all(t.z); print(f"top coefficient functional, e={e}, h={h}: all new z_s nonzero")
    s.step(m, h, [Q(rg.randint(-9, 9)) for _ in range(e + h + 1)], lambda l: xs[l])
