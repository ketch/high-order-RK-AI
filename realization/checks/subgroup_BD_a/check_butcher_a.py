"""Checker a: Butcher (2016) Definitions 387D/387F and Theorems 387E/387G, tested directly.
Book product = notes' product (alpha-labelled vertices form the cut-off forest, beta the root part);
t o u = u grafted at the root of t (book: (tau o tau) o tau = [tau, tau]).
 D(xi): alpha(t o u) + alpha(u o t) = alpha(t) alpha(u) for |t| <= xi, all u.
 C(xi): for |t| <= xi: alpha(t) = alpha(.)^|t| / t!  and  alpha([t, t1..tm]) = alpha([.^|t|, t1..tm]) / t!."""
import random, time
from fractions import Fraction as F
from functools import lru_cache
from itertools import combinations_with_replacement
from treelib_a import *
from linalg_a import solve_affine

rng = random.Random(387)
t0 = time.time()
N = 7
L = trees_up_to(N)
TR = all_trees(L, N)
idx = {M: {t: i for i, t in enumerate(L[M])} for M in L}
E = exact_flow(L, N)


@lru_cache(maxsize=None)
def tfact(t):  # t! = gamma(t)
    g = order(t)
    for ch in t:
        g *= tfact(ch)
    return g


def D_book_defects(a, xi, N):
    out = []
    for M in range(2, N + 1):
        for mt in range(1, min(xi, M - 1) + 1):
            for t in L[mt]:
                for u in L[M - mt]:
                    d = a[graft(t, u)] + a[graft(u, t)] - a[t] * a[u]
                    if d != 0:
                        out.append((tree_str(t), tree_str(u), d))
    return out


def multisets_of_trees(total, maxorder):
    """all sorted tuples of trees with total order 'total' (possibly empty for total 0)."""
    if total == 0:
        return [()]
    out = set()
    for M in range(1, min(total, maxorder) + 1):
        for t in L[M]:
            for rest in multisets_of_trees(total - M, maxorder):
                out.add(tuple(sorted(rest + (t,))))
    return sorted(out)


def C_book_defects(a, xi, N):
    out = []
    for mt in range(1, xi + 1):
        for t in L[mt]:
            d = a[t] - a[LEAF] ** mt / tfact(t)
            if d != 0:
                out.append(("value", tree_str(t), d))
            for rest_order in range(0, N - mt):
                for ts in multisets_of_trees(rest_order, N):
                    lhs = a[canon((t,) + ts)]
                    rhs = a[canon((LEAF,) * mt + ts)] / tfact(t)
                    if lhs != rhs:
                        out.append(("bracket", tree_str(t), [tree_str(x) for x in ts], lhs - rhs))
    return out


def random_D_book(xi, N):
    a = {LEAF: F(rng.randint(-5, 5), rng.randint(1, 4))}
    for M in range(2, N + 1):
        rows, rhs = [], []
        for mt in range(1, min(xi, M - 1) + 1):
            for t in L[mt]:
                for u in L[M - mt]:
                    row = [F(0)] * len(L[M])
                    row[idx[M][graft(t, u)]] += 1
                    row[idx[M][graft(u, t)]] += 1
                    rows.append(row); rhs.append(a[t] * a[u])
        sol = solve_affine(rows, rhs, len(L[M]))
        if sol is None:
            return None, M
        xp, basis = sol
        x = list(xp)
        for bv in basis:
            cc = F(rng.randint(-3, 3), rng.randint(1, 3))
            x = [p + cc * q for p, q in zip(x, bv)]
        for t, v in zip(L[M], x):
            a[t] = v
    return a, None


# sanity: e in D(xi), C(xi) (Theorem 387H); D(1) relations = D^1 relations
for xi in (1, 2, 3):
    assert not D_book_defects(E, xi, N) and not C_book_defects(E, xi, N)
print("e in D(xi) and C(xi), xi = 1,2,3, through order %d: ok (Theorem 387H)" % N)

# normality: conjugates of e by explicit Euler and by g = (0, 1, 0, 0, ...)
euler = rk_character([[F(0)]], [F(1)], L, N)
g = {t: F(0) for t in TR}; g[(LEAF,)] = F(1)
for name, h in (("explicit Euler", euler), ("g(.)=0, g([.])=1, g=0 elsewhere", g)):
    al = mult(mult(h, E, TR), inverse(h, L, N), TR)
    for xi in (1, 2, 3):
        dd = D_book_defects(al, xi, N)
        print("g e g^-1, g = %s: D(%d) defects (order <= %d): %d, first %s" % (name, xi, N, len(dd), dd[:1]))
    for xi in (2, 3):
        cd = C_book_defects(al, xi, N)
        print("g e g^-1, g = %s: C(%d) defects (order <= %d): %d, first %s" % (name, xi, N, len(cd), cd[:1]))

# is the book's D(xi) a subgroup?  random elements through order N, products and inverses
for xi in (1, 2, 3):
    res = []
    for trial in range(3):
        x, failM = random_D_book(xi, N)
        y, failM2 = random_D_book(xi, N)
        if x is None or y is None:
            res.append("relations inconsistent at order %s" % (failM or failM2))
            continue
        assert not D_book_defects(x, xi, N)
        pd = D_book_defects(mult(x, y, TR), xi, N)
        idf = D_book_defects(inverse(x, L, N), xi, N)
        res.append("product defects %d, inverse defects %d" % (len(pd), len(idf)))
    print("book D(%d), random elements through order %d: %s" % (xi, N, res))
print("time %.1f s" % (time.time() - t0))
