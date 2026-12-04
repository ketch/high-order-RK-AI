"""Exact checks for linear_spine.tex (revised version, elementary-differential proof).

1. Counts: rooted trees and spine trees with at most p vertices, p = 1..10 (generated, not from a formula).
2. Lemma (elementary differentials): with f(z) = (1, M(z0) zy), compute F(t) symbolically for every tree with
   <= 6 vertices, using noncommuting symbols for M, M', M'', ... and the formula for f^(m); check that F(t) = 0
   exactly for the non-spine trees and is nonzero for the spine trees.
3. Theorem (necessity problem): for every spine tree with <= 6 vertices and a random rational tableau with
   c = A e, apply the method exactly to the test problem u_j' = t^{k_j} u_{j+1}, u_{r+1}' = 0 and check
   u1_num (method applied directly) = h^|t| b^T Phi(t) and u1_exact = h^|t| / gamma(t), with Phi and gamma from the tree recursions.
Run: python3 check_spine.py | tee check_spine.log  (a few seconds)
"""
import itertools
import random
from functools import lru_cache
import sympy as sp

# ---------- trees as sorted tuples of children ----------
@lru_cache(None)
def trees(n):
    """All rooted trees with n vertices, canonical form = sorted tuple of child trees."""
    if n == 1:
        return [()]
    out = set()
    def parts(remaining, maxsize):
        if remaining == 0:
            yield ()
            return
        for size in range(min(remaining, maxsize), 0, -1):
            for rest in parts(remaining - size, size):
                yield (size,) + rest
    for part in parts(n - 1, n - 1):
        for combo in itertools.product(*[trees(k) for k in part]):
            out.add(tuple(sorted(combo)))
    return sorted(out)


def size(t):
    return 1 + sum(size(c) for c in t)


def is_spine(t):
    nonleaf = [c for c in t if c != ()]
    return len(nonleaf) <= 1 and all(is_spine(c) for c in nonleaf)


print("1. counts through order p: (all trees, spine trees)")
for p in range(1, 11):
    allt = sum(len(trees(n)) for n in range(1, p + 1))
    sp_ = sum(sum(1 for t in trees(n) if is_spine(t)) for n in range(1, p + 1))
    print("   p = %2d: %5d %4d (2^(p-1) = %d)" % (p, allt, sp_, 2 ** (p - 1)))

# ---------- 2. elementary differentials with noncommuting M^(j) ----------
Ms = sp.symbols("M0:8", commutative=False)  # Ms[j] = j-th derivative of M at t0
y = sp.Symbol("y", commutative=False)


def F(t):
    """Return (first component, y-component) of the elementary differential, as sympy expressions."""
    if t == ():
        return (sp.Integer(1), Ms[0] * y)
    w = [F(c) for c in t]
    m = len(w)
    first = sp.Integer(0)
    prod0 = sp.Integer(1)
    for wi in w:
        prod0 *= wi[0]
    yc = Ms[m] * y * prod0
    for i in range(m):
        other = sp.Integer(1)
        for l in range(m):
            if l != i:
                other *= w[l][0]
        yc += Ms[m - 1] * w[i][1] * other
    return (first, sp.expand(yc))


bad = []
for n in range(1, 7):
    for t in trees(n):
        val = F(t)[1]
        if is_spine(t) != (val != 0):
            bad.append((t, val))
print("2. trees with <= 6 vertices: F(t) = 0 exactly for non-spine trees and != 0 for spine trees; violations:", len(bad))
print("   example F([tau^2])^y =", F(((), ()))[1])

# ---------- 3. the necessity test problem ----------
random.seed(7)
s = 5
A = sp.zeros(s, s)
for i in range(s):
    for j in range(i):
        A[i, j] = sp.Rational(random.randint(-9, 9), random.randint(1, 9))
b = sp.Matrix([sp.Rational(random.randint(-9, 9), random.randint(1, 9)) for _ in range(s)])
e = sp.ones(s, 1)
c = A * e
h, tt = sp.symbols("h t")


def Phi(t):
    v = e
    for ch in t:
        v = sp.Matrix([v[i] * (A * Phi(ch))[i] for i in range(s)])
    return v


def gamma(t):
    g = size(t)
    for ch in t:
        g *= gamma(ch)
    return g


def kappa(t):
    """Spine tree -> (k_1..k_r)."""
    leaves = sum(1 for ch in t if ch == ())
    rest = [ch for ch in t if ch != ()]
    return (leaves,) + (kappa(rest[0]) if rest else ())


bad3 = 0
nchecked = 0
for n in range(1, 7):
    for t in trees(n):
        if not is_spine(t):
            continue
        k = kappa(t)
        r = len(k)
        # numerical: apply the explicit method directly to u' = M(t) u (no formula assumed)
        d = r + 1
        Mt = lambda tau: sp.Matrix(d, d, lambda a_, b_: tau ** k[a_] if b_ == a_ + 1 else 0)
        u0 = sp.zeros(d, 1); u0[d - 1] = 1
        K = []
        for i in range(s):
            Yi = u0 + h * sum((A[i, j] * K[j] for j in range(i)), sp.zeros(d, 1))
            K.append(Mt(c[i] * h) * Yi)
        u1num = sp.expand((u0 + h * sum((b[i] * K[i] for i in range(s)), sp.zeros(d, 1)))[0])
        # exact: integrate backward up the chain
        u = sp.Integer(1)
        for j in range(r - 1, -1, -1):
            u = sp.integrate(tt ** k[j] * u, (tt, 0, tt))
        u1ex = u.subs(tt, h)
        ok = sp.simplify(u1num - h ** size(t) * (b.T * Phi(t))[0]) == 0 and sp.simplify(u1ex - h ** size(t) / gamma(t)) == 0
        bad3 += not ok
        nchecked += 1
print("3. test problems for %d spine trees with <= 6 vertices: u1_num (method applied directly) = h^|t| b^T Phi(t) and u1_exact = h^|t|/gamma(t); failures: %d" % (nchecked, bad3))
