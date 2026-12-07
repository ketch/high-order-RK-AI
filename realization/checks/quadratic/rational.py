"""M = 2 and M = 3 over Q.  M = 2: random search over small nodes and functionals for a tableau with small
numerators and denominators, written to method_M2_order4.txt.  All words are checked from A alone."""
import random, itertools, sys
from fractions import Fraction as Q
from construct import build
from math import lcm

def check(A, k, z_one=True):
    n = len(A); assert all(A[i][j] == 0 for i in range(n) for j in range(i, n))
    c = [sum(r) for r in A]; assert len(set(c)) == n
    W = [("", [Q(1)] * n, Q(1))]; lev = W
    for j in range(1, k + 2):
        lev = [x for w, v, q in lev for x in
               (("A" + w, [sum((a * y for a, y in zip(r, v) if a), Q(0)) for r in A], q / j),
                ("C" + w, [a * y for a, y in zip(c, v)], q))]
        W = W + lev
    # elimination over Q on (stage column | polynomial coefficients)
    def ranks(words):
        piv = {}; bad = 0
        for w, v, q in words:
            r = v + [Q(0)] * len(w) + [q] + [Q(0)] * (k + 1 - len(w))
            for p0 in sorted(piv):
                if r[p0]: f = r[p0]; r = [x - f * y for x, y in zip(r, piv[p0])]
            p0 = next((i for i, x in enumerate(r) if x), None)
            if p0 is None: continue
            piv[p0] = [x / r[p0] for x in r]
            if p0 >= n: return len(piv) - 1, False, None
        return len(piv), True, piv
    low = [x for x in W if len(x[0]) <= k]
    rk, good, piv = ranks(low); assert good and rk == n, (rk, good)
    assert ranks(W)[1] is False
    # weights: b X = integrals; take n independent words
    T = []; used = []
    for w, v, q in low:
        r = v + [q / (len(w) + 1)]
        for p0, t in T:
            if r[p0]: f = r[p0]; r = [x - f * y for x, y in zip(r, t)]
        p0 = next((i for i in range(n) if r[i]), None)
        if p0 is None: assert r[n] == 0; continue
        r = [x / r[p0] for x in r]
        T = [(p, [x - t[p0] * y for x, y in zip(t, r)]) for p, t in T] + [(p0, r)]
    b = [None] * n
    for p0, t in T: b[p0] = t[n]
    assert all(sum(x * y for x, y in zip(b, v)) == q / (len(w) + 1) for w, v, q in low)
    hi = [sum(x * y for x, y in zip(b, v)) == q / (len(w) + 1) for w, v, q in W if len(w) == k + 1]
    return b, c, len(low), sum(hi), len(hi)

def small(rg): return Q(rg.randint(-4, 4))
if __name__ == "__main__":
    best = None; rg = random.Random(5); pool = [Q(i, d) for d in (1, 2, 3, 4) for i in range(-d, 2 * d + 1)]
    for tr in range(4000):
        nodes = rg.sample(sorted(set(pool) - {Q(0)}), 7); it = iter(nodes)
        try: s = build(2, Q, lambda m, d: small(rg), lambda m, l, i: next(it))
        except ArithmeticError: continue
        except AssertionError as ex:
            if "z_s" in str(ex): continue
            raise
        A = s.normalized(); L = max(max(abs(x.numerator), x.denominator) for r in A for x in r)
        if best is None or L < best[0]: best = (L, A)
    L, A = best; b, c, nl, hi, nh = check(A, 3)
    print("M=2 over Q: n=8, all", nl, "words of length <=3 hold;", hi, "of", nh, "of length 4 hold; largest integer in A", L)
    Ac = [sum(x * y for x, y in zip(r, c)) for r in A]
    with open("method_M2_order4.txt", "w") as f:
        f.write("# 8 stages, order 4, from the construction with M = 2 (rational.py). A strictly lower triangular, c = A 1.\n")
        f.write("# Conditions: b.1=1, b.c=1/2, b.c^2=1/3, b.Ac=1/6, b.c^3=1/4, b.(c*Ac)=1/8, b.Ac^2=1/12, b.AAc=1/24.\n")
        f.write("# These 8 are also the 8 order conditions of order <= 4 for nonlinear problems.\n")
        f.write("c = " + "  ".join(map(str, c)) + "\nb = " + "  ".join(map(str, b)) + "\n")
        for i, r in enumerate(A): f.write(f"A[{i+1}] = " + "  ".join(map(str, r[:i])) + "\n")
        f.write("\n# A c = " + "  ".join(map(str, Ac)) + "\n")
        f.write("# b.(Ac)^2 = " + str(sum(x * y * y for x, y in zip(b, Ac))) + " (order 5 needs 1/20)\n")
    rg = random.Random(3); it = iter(rg.sample([Q(i, 23) for i in range(1, 24)], 22))
    s = build(3, Q, lambda m, d: Q(rg.randint(-9, 9)), lambda m, l, i: next(it))
    b, c, nl, hi, nh = check(s.normalized(), 6)
    Ac = [sum(x * y for x, y in zip(r, c)) for r in s.normalized()]
    print("M=3 over Q: n=23, all", nl, "words of length <=6 hold (order 7);", hi, "of", nh, "of length 7 hold;",
          "b.(Ac)^2 == 1/20:", sum(x * y * y for x, y in zip(b, Ac)) == Q(1, 20))
