"""Tests of cat.py (exact, Fractions).  Run: python3 test_cat.py"""
from fractions import Fraction as F
import random
import cat

random.seed(3)
one = F(1)
N = 6
cats = cat.caterpillars(N)
alltrees = None


def rnd_char(trees, zero_dot=False):
    c = {t: F(random.randint(-9, 9), random.randint(1, 5)) for t in trees}
    if zero_dot:
        c[()] = F(0)
    return c


# 1. splits of caterpillars stay in caterpillars
cs = set(cats)
for t in cats:
    for f, r in cat.splits(t):
        assert r in cs and all(x in cs for x in f)
print("1 caterpillars closed under cuts: ok")

# 2. associativity, inverse, e*e = e_2
a, b, c = rnd_char(cats), rnd_char(cats), rnd_char(cats)
lhs = cat.product(cat.product(a, b, cats, one), c, cats, one)
rhs = cat.product(a, cat.product(b, c, cats, one), cats, one)
assert lhs == rhs
ai = cat.inverse(a, cats, one)
for x in (cat.product(a, ai, cats, one), cat.product(ai, a, cats, one)):
    assert all(v == 0 for v in x.values())
e = cat.exact_flow(cats, one)
assert cat.product(e, e, cats, one) == cat.exact_flow(cats, one, 2)
print("2 associativity, inverse, e*e = e_2 on caterpillars of order <= %d: ok" % N)


# 3. product convention against tableau composition, and words against Phi
def rk_alpha(A, b, t):
    s = len(b)

    def phi(t):
        v = [one] * s
        for ch in t:
            pc = phi(ch)
            w = [sum(A[i][j] * pc[j] for j in range(s)) for i in range(s)]
            v = [v[i] * w[i] for i in range(s)]
        return v
    ph = phi(t)
    return sum(b[i] * ph[i] for i in range(s))


def rnd_tab(s):
    A = [[F(random.randint(-5, 5), random.randint(1, 4)) if j < i else F(0) for j in range(s)] for i in range(s)]
    b = [F(random.randint(-5, 5), random.randint(1, 4)) for _ in range(s)]
    return A, b


A1, b1 = rnd_tab(3)
A2, b2 = rnd_tab(2)
s1, s2 = 3, 2
A = [[F(0)] * 5 for _ in range(5)]
for i in range(3):
    for j in range(3):
        A[i][j] = A1[i][j]
for i in range(2):
    for j in range(3):
        A[3 + i][j] = b1[j]
    for j in range(2):
        A[3 + i][3 + j] = A2[i][j]
bb = b1 + b2
al1 = {t: rk_alpha(A1, b1, t) for t in cats}
al2 = {t: rk_alpha(A2, b2, t) for t in cats}
al12 = {t: rk_alpha(A, bb, t) for t in cats}
al1[()] = sum(b1); al2[()] = sum(b2); al12[()] = sum(bb)
assert cat.product(al1, al2, cats, one) == al12
print("3 product = composition (first method 1, then method 2): ok")


def apply_word(A, w, s):
    c = [sum(A[i]) for i in range(s)]
    x = [one] * s
    for ch in reversed(w):
        if ch == "A":
            x = [sum(A[i][j] * x[j] for j in range(s)) for i in range(s)]
        else:
            x = [c[i] * x[i] for i in range(s)]
    return x


for n in range(5):
    for w in cat.all_words(n):
        x = apply_word(A, w, 5)
        assert sum(bb[i] * x[i] for i in range(5)) == rk_alpha(A, bb, cat.word_tree(w))
print("4 b w 1 = alpha(t_w) for all words of length <= 4: ok")

# 5. beta = 0 gives gamma = e; classical profile exactly
for p in (5, 6, 7, 8):
    tr = cat.caterpillars(p)
    beta = {t: F(0) for t in tr}
    beta[()] = F(0)
    g = cat.conjugate(beta, tr, one)
    assert g == cat.exact_flow(tr, one)
print("5 conjugate(0) = e: ok")

# 6. gamma(tall trees) invariant under conjugation (generic beta)
p = 7
tr = cat.caterpillars(p)
beta = rnd_char(tr, zero_dot=True)
g = cat.conjugate(beta, tr, one)
for n in range(p):
    t = cat.word_tree("A" * n)
    assert g[t] == F(1, cat.density(t))
assert g[()] == 1
print("6 gamma(A^n) = 1/(n+1)! for generic beta: ok")
print("all tests passed")
