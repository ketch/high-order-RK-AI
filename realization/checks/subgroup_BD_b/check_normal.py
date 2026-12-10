"""Normality of S_n and of the book's D(xi) (Butcher 2016, Definition 387F), exact."""
import random, time
from fractions import Fraction as F
from bdb import *

rng = random.Random(3)
L = LEAF
t2, t3, t4 = (L,), (L, L), ((L,),)
N = 6


def graft(t, u):
    """Butcher product t o u: u grafted onto the root of t."""
    return canon(t + (u,))


def book_D_defects(a, xi, N):
    """alpha(t o u) + alpha(u o t) - alpha(t) alpha(u), |t| <= xi, |t| + |u| <= N."""
    out = {}
    for t in all_trees(min(xi, N - 1)):
        for u in all_trees(N - order(t)):
            out[(t, u)] = a[graft(t, u)] + a[graft(u, t)] - a[t] * a[u]
    return out


# ---- 1. explicit counterexample: beta(.) = 0, beta([.]) = 1, beta = 0 on order 3; gamma = beta E beta^-1
beta = {L: F(0), t2: F(1), t3: F(0), t4: F(0)}
E = exact(1, 3)
g1 = product(product(beta, E, 3), inverse(beta, 3), 3)
g2 = product(product(inverse(beta, 3), E, 3), beta, 3)
for name, g in [("beta E beta^-1", g1), ("beta^-1 E beta", g2)]:
    print(f"[1] {name}: values on ., [.], [.,.], [[.]] =", [str(g[t]) for t in (L, t2, t3, t4)],
          "; D^1([.]) =", Dk(g, 1, t2), "; B(2) defect =", Dk(g, 1, L))
print("    E: D^1([.]) =", Dk(E, 1, t2), " (E in S_n for all n and in book D(xi), Theorem 387H)")

# general beta: D^1([.]) of beta E beta^-1 as a function of beta([.]) (beta(.) = 0)
vals = []
for b2 in [F(-2), F(1, 3), F(5, 2)]:
    bb = random_char(3, rng, T=0)
    bb[t2] = b2
    g = product(product(bb, E, 3), inverse(bb, 3), 3)
    vals.append((str(b2), str(Dk(g, 1, t2))))
print("    random beta with beta(.)=0: (beta([.]), D^1_gamma([.])) =", vals)

# ---- 2. random alpha in S_n and random beta: conjugates leave S_n
print("[2] random alpha in S_n (order 6), random beta: number of violated S_n relations of beta alpha beta^-1")
for n in range(1, 5):
    a = random_Sn(n, N, F(1), rng)
    b = random_char(N, rng)
    g = product(product(b, a, N), inverse(b, N), N)
    nb = sum(1 for x in defects(g, n, N).values() if x != 0)
    print(f"    n={n}: {nb} of {len(defects(g, n, N))}")

# ---- 3. book's D(xi): relation to S_n, subgroup?, normal?
print("[3] Book Definition 387F, D(xi): alpha(t o u) + alpha(u o t) = alpha(t) alpha(u), |t| <= xi")
# xi = 1 equals the D^1 relations: same equations
a = random_char(N, rng)
d1 = book_D_defects(a, 1, N)
dd = defects(a, 1, N)
same = all(d1[(L, u)] == dd[(1, u)] for u in all_trees(N - 1))
print("    xi=1: book relation (t=.) equals D^1(u) for every u, random alpha:", same)


def random_bookD(xi, N, T, rng):
    """Random element of book D(xi) through order N, solved order by order (linear in top order)."""
    chi = {L: F(T)}
    for M in range(2, N + 1):
        cols = list(trees_of_order(M))
        idx = {t: i for i, t in enumerate(cols)}
        rows, rhs = [], []
        for t in all_trees(min(xi, M - 1)):
            for u in trees_of_order(M - order(t)):
                r = [F(0)] * len(cols)
                r[idx[graft(t, u)]] += 1
                r[idx[graft(u, t)]] += 1
                rows.append(r); rhs.append(chi[t] * chi[u])
        x, _ = rref_solve_random(rows, rhs, len(cols), rng)
        for t, v in zip(cols, x):
            chi[t] = v
    return chi


for xi in [2, 3]:
    for T in [F(1), F(2, 3)]:
        a = random_bookD(xi, N, T, rng)
        b = random_bookD(xi, N, F(-1, 2), rng)
        assert all(x == 0 for x in book_D_defects(a, xi, N).values())
        ab = product(a, b, N)
        ai = inverse(a, N)
        nab = sum(1 for x in book_D_defects(ab, xi, N).values() if x != 0)
        nai = sum(1 for x in book_D_defects(ai, xi, N).values() if x != 0)
        inS = sum(1 for x in defects(a, xi, N).values() if x != 0)
        print(f"    xi={xi}, T={T}: product violates {nab}, inverse violates {nai} book-D relations "
              f"(order <= {N}); random element of book D(xi) violates {inS} relations of S_{xi}")
    s = random_Sn(xi, N, F(1), rng)
    nb = sum(1 for x in book_D_defects(s, xi, N).values() if x != 0)
    print(f"    xi={xi}: random element of S_{xi} violates {nb} book-D({xi}) relations")
    e = exact(F(3, 4), N)
    assert all(x == 0 for x in book_D_defects(e, xi, N).values())
    print(f"    xi={xi}: e_T in book D(xi) (Theorem 387H) confirmed to order {N}")

# ---- 4. book's C(xi) (Definition 387D), xi = 2: conjugate of E
# alpha([t] stuff): alpha([[.], t1..tm]) = (1/2) alpha([., ., t1..tm]) and alpha([.]) = alpha(.)^2/2
g = g1
c2 = [g[t2] - g[L] ** 2 / 2, g[t4] - g[t3] / 2]
print("[4] book C(2) for gamma = beta E beta^-1: defects (alpha([.]) - alpha(.)^2/2, alpha([[.]]) - alpha([.,.])/2) =",
      [str(x) for x in c2])
print("done")
