"""Checker b: exact tests of the statements in subgroup_BD/NOTES.md (own code, bdb.py)."""
import random, sys, time
from fractions import Fraction as F
from math import comb
from bdb import *

N = int(sys.argv[1]) if len(sys.argv) > 1 else 8
rng = random.Random(20261210)
Tcount = {m: len(trees_of_order(m)) for m in range(1, N + 1)}
t0 = time.time()


def s_formula(n, M):
    return Tcount[M] - sum(Tcount[M - k] for k in range(1, min(n, M - 1) + 1))


# ---------- 1. Lemma 2 (PF) on random, unconstrained characters ----------
def I_coef(psi, j):
    return 0 if j < 2 else Dk(psi, j - 1, LEAF)


def PF_rhs(chi, psi, k, v):
    T1 = chi[LEAF]
    s = Dk(chi, k, v)
    for j in range(0, k + 1):
        inner = chi[v] * I_coef(psi, j)
        for (R, Fo), m in rk_subtrees(v).items():
            inner += m * fval(chi, Fo) * Dk(psi, j, R)
        s += comb(k, j) * T1 ** (k - j) * inner
    return s


cnt = 0
for trial in range(3):
    chi = random_char(N, rng)
    psi = random_char(N, rng)
    cp = product(chi, psi, N)
    for M in range(2, N + 1):
        for (k, v) in relations(N, M):
            assert Dk(cp, k, v) == PF_rhs(chi, psi, k, v), (k, v)
            cnt += 1
print(f"[1] Lemma 2 (PF): {cnt} identities D^k_(chi psi)(v) = RHS, |v|+k <= {N}, "
      f"random unconstrained chi, psi: all exact equalities")

# ---------- 2. Proposition 4: ranks and dimensions ----------
print("[2] Proposition 4: rank of L_M vs r_M, and s_M (n = 1..7)")
for n in range(1, 8):
    line = []
    for M in range(2, N + 1):
        rows, rels, cols = linear_part(n, M)
        r = rank(rows, len(cols))
        assert r == len(rels), (n, M, r, len(rels))
        assert len(cols) - r == s_formula(n, M)
        line.append(len(cols) - r)
    dim = 1 + sum(line)
    print(f"    n={n}: full row rank at every M=2..{N}; s_M (M=2..{N}) = {line}; dim through order {N} = {dim}")

# ---------- 3. Theorem 3: products and inverses of random elements ----------
print("[3] Theorem 3: random elements of S_n (exact), products and inverses, order", N)
for n in range(1, 8):
    for (T1, T2) in [(F(1), F(1)), (F(2, 3), F(-3, 2)), (F(0), F(5, 4)), (F(0), F(0))]:
        a = random_Sn(n, N, T1, rng)
        b = random_Sn(n, N, T2, rng)
        assert all(x == 0 for x in defects(a, n, N).values())
        assert all(x == 0 for x in defects(b, n, N).values())
        ab = product(a, b, N)
        ai = inverse(a, N)
        da = defects(ab, n, N)
        di = defects(ai, n, N)
        assert all(x == 0 for x in da.values()), ("product", n)
        assert all(x == 0 for x in di.values()), ("inverse", n)
        # a is generic: it violates the next relation D^(n+1) somewhere (if any exists to order N)
        if n + 2 <= N:
            dn1 = [Dk(a, n + 1, v) for M in range(n + 2, N + 1) for v in trees_of_order(M - n - 1)]
            nonzero = sum(1 for x in dn1 if x != 0)
        else:
            nonzero = None
    print(f"    n={n}: 4 pairs (T1,T2) incl. 0: products and inverses satisfy all {len(da)} relations; "
          f"last a violates {nonzero} relations D^(n+1)")

# truncated-group version: relations of order <= N for elements truncated at N (here same thing)

# ---------- 4. Corollary (order) ----------
print("[4] Corollary: chi = e_(chi(.)) on trees of order <= min(n+1,4), sharp")
for n in range(1, 8):
    K = min(n + 1, 4)
    for T in [F(1), F(3, 2)]:
        a = random_Sn(n, N, T, rng)
        e = exact(T, N)
        assert all(a[t] == e[t] for t in all_trees(K))
        diff = [t for t in trees_of_order(K + 1) if a[t] != e[t]]
        assert diff, (n, T)
    # which order-(K+1) trees can be chosen freely (columns not in the span of pivots)
    rows, rels, cols = linear_part(n, K + 1)
    # free set of the pivot choice P(k,v) = [v, .^(k-1)]
    piv = {bushy_with(v, k) for (k, v) in rels}
    free = [t for t in cols if t not in piv]
    print(f"    n={n}: equals e_T through order {K}; random element differs at order {K+1}; "
          f"order-{K+1} trees not of pivot form [v,.^(k-1)] (k<=n): {free}")

print(f"elapsed {time.time()-t0:.1f}s")
