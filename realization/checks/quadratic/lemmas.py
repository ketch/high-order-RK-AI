"""Exact tests of single steps of the proof (over Q).
 (1) p(t) J = sum_u J^{1+u} p^{(u)}(t) on monomials.
 (2) Lemma 2 in general: after a step with random O (from earlier steps) every row r_{l,i} has the claimed order
     and functional, tested on all words; also for e, h that do not occur in the theorem.
 (3) Lemma 2a: derivative of z_i in nu_top equals -kappa F(x_i)/prod_{u<i}(x_i-x_u).
 (4) Lemma 3: determinant for nu_x = eps^(x^2): lowest exponent and coefficient for m = 1..4; every other
     sigma has a larger exponent (enumeration for m <= 3)."""
import random, itertools
from fractions import Fraction as Q
from construct import *
rg = random.Random(11); rq = lambda: Q(rg.randint(-9, 9), rg.randint(1, 5))
J = lambda a: pJ(a, Q)
def padd(a, b):
    n = max(len(a), len(b)); a = a + [Q(0)] * (n - len(a)); b = b + [Q(0)] * (n - len(b))
    return [x + y for x, y in zip(a, b)]
for deg in range(7):
    p = [rq() for _ in range(deg)] + [Q(1)]
    for d in range(6):
        lhs = pmul(p, J(mono(d, Q)), Q); rhs = [Q(0)]; q = p; u = 0
        while q:
            v = pmul(q, mono(d, Q), Q)
            for _ in range(1 + u): v = J(v)
            rhs = padd(rhs, v); q = pder(q, Q); u += 1
        assert not any(padd(lhs, [-x for x in rhs]))
print("(1) ok")

def distinct(s, k):
    out = []
    while len(out) < k:
        x = Q(rg.randint(1, 400), 97)
        if x not in out and x not in s.c: out.append(x)
    return out
def run(s, h, nu, nodes):
    """Lemma 2 only; returns the rows, using System.step up to the end through a subclass hook"""
    rec = []
    orig = s.add_stage
    def hook(x, nu1, g, mp):
        r = orig(x, nu1, g, mp); rec.append(r); return r
    s.add_stage = hook
    try: s.step(h, h, nu, nodes)       # a = h: the final span test is irrelevant here
    except AssertionError as ex: assert "square case" in str(ex)
    except ArithmeticError: pass
    del s.add_stage
    return rec
def fresh(M, seed):
    r2 = random.Random(seed); it = iter(r2.sample([Q(i, 31) for i in range(1, 300)], 60))
    return build(M, Q, lambda m, d: Q(r2.randint(-9, 9)), lambda m, l, i: next(it))
for M, h in ((0, 1), (0, 2), (0, 3), (0, 4), (1, 1), (1, 2), (1, 4), (2, 1), (2, 2), (2, 3)):
    s = fresh(M, 5 + M) if M else System(Q); e = s.e; nO = len(s.c); zO = s.z[:]; cO = s.c[:]; Be = s.B[e][:]
    xs = {l: None for l in range(h)}; pool = distinct(s, h * (h + 1) // 2)
    for l in range(h): xs[l] = [pool.pop() for _ in range(h - l)]
    nu = [rq() for _ in range(e + h + 1)]
    import copy
    s2 = copy.deepcopy(s); rec = run(s, h, nu, lambda l: xs[l]); n = len(s.c); assert n == nO + h * (h + 1) // 2
    A = [r + [Q(0)] * (n - len(r)) for r in s.A]
    assert [sum(a * z for a, z in zip(r, s.z)) for r in A] == [c * z for c, z in zip(s.c, s.z)]      # Az = Cz
    W = [("", s.z, [Q(1)])]; lev = W
    for j in range(e + h):
        lev = [t for w, v, q in lev for t in (("A" + w, [sum(a * y for a, y in zip(r, v)) for r in A], J(q)),
                                             ("C" + w, [a * y for a, y in zip(s.c, v)], [Q(0)] + q))]
        W = W + lev
    it = iter(rec)
    for l in range(h - 1, -1, -1):
        for i in range(1, h - l + 1):
            r = next(it); p = [Q(1)]
            for x in xs[l][i:]: p = pmul(p, [-x, Q(1)], Q)
            for w, v, q in W:
                if len(w) <= e + i:
                    f = pmul(p, q, Q)
                    for _ in range(l): f = J(f)
                    assert sum(a * b for a, b in zip(r, v)) == ev(nu, f)
    nu2 = nu[:]; nu2[-1] += 1; run(s2, h, nu2, lambda l: xs[l]); idx = nO
    for l in range(h - 1, -1, -1):
        kap = Q(1)
        for u in range(l): kap /= e + h - u
        for i in range(h - l):
            x = xs[l][i]; F = sum(b * z / (c - x) for b, z, c in zip(Be, zO, cO)); pr = Q(1)
            for u in range(i): pr *= x - xs[l][u]
            assert s2.z[idx] - s.z[idx] == -kap * F / pr; idx += 1
    print(f"(2),(3) ok for e={e}, h={h}: {h*(h+1)//2} rows, {len(W)} words")

from sympy import symbols, Matrix, Poly, Rational
eps = symbols("eps")
def detpoly(D, S):
    """exact determinant as a dict exponent -> coefficient, by dynamic programming over the sets used (Laplace)"""
    rows = [(s, b) for s in range(S) for b in range(s + 1)]; assert len(rows) == D
    # expand along columns d = 1..D; state = bitmask of used rows
    st = {0: {0: Q(1)}}
    for d in range(1, D + 1):
        nx = {}
        for mask, pol in st.items():
            for i, (s, b) in enumerate(rows):
                if mask >> i & 1: continue
                val = Q(d) ** b
                for u in range(1, s + 1): val /= d + u
                sg = -1 if bin(mask >> (i + 1)).count("1") % 2 else 1
                t = nx.setdefault(mask | 1 << i, {}); ex = (d + s) ** 2
                for e0, c0 in pol.items(): t[e0 + ex] = t.get(e0 + ex, Q(0)) + sg * val * c0
        st = nx
    return {e0: c0 for e0, c0 in st[(1 << D) - 1].items() if c0 != 0}
for m in range(1, 5):
    D = m * (m + 1) // 2; pol = detpoly(D, m)
    dec = [s for s in range(m - 1, -1, -1) for _ in range(s + 1)]
    ex = sum((d + s) ** 2 for d, s in zip(range(1, D + 1), dec)); assert min(pol) == ex
    if m <= 3:
        ks = [sum((d + s) ** 2 for d, s in zip(range(1, D + 1), sg)) for sg in set(itertools.permutations(dec))]
        assert ks.count(min(ks)) == 1 and min(ks) == ex
    print(f"(4) m={m}: D={D}, lowest exponent {ex}, coefficient {pol[ex]}, {len(pol)} nonzero terms")
