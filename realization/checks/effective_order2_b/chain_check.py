"""NOTES2 Section 3.2 (chain trees T_m = {Gamma^j(v): j >= 0, |v| <= m}), exact rational arithmetic.

For p <= 9 and m = 1..8:
 (a) T_m (truncated at order p) is closed under cuts (trunks and pruned trees);
 (b) per-order number of conditions on T_m = |T_m of order n| - rank(L_n restricted to T_m);
     for n > m: the tall row is zero and the non-tall rows are independent (so the only remaining
     condition is the tall-tree one);
 (c) totals through order p for all trees, caterpillars, T_3..T_6 (table of NOTES2 3.2);
 (d) generic test: alpha = beta0*e*beta0^-1 (random rational beta0), then alpha changed at random
     on all trees of order > m except the tall trees: the T_m system must be solvable through order 9
     (exact); changing in addition one tall-tree value at order n0 > m must make order n0 inconsistent.
"""
import random
from fractions import Fraction as Fr
from effo import trees_by_order, rk_cuts, order, gamma, tall, canon, is_caterpillar, product, character_inverse, L_matrix

P = 9
by = trees_by_order(P)
alltrees = [t for n in range(1, P + 1) for t in by[n]]

def gam(t):
    return () if False else t

def in_Tm(t, m):
    # strip single-child links from the root
    while order(t) > m and len(t) == 1:
        t = t[0]
    return order(t) <= m

def rank_exact(M):
    M = [[Fr(x) for x in r] for r in M]
    if not M:
        return 0
    nr, nc = len(M), len(M[0])
    r = 0
    for c in range(nc):
        piv = next((i for i in range(r, nr) if M[i][c] != 0), None)
        if piv is None:
            continue
        M[r], M[piv] = M[piv], M[r]
        for i in range(nr):
            if i != r and M[i][c] != 0:
                f = M[i][c] / M[r][c]
                M[i] = [a - f * b for a, b in zip(M[i], M[r])]
        r += 1
    return r

def solve_exact(M, rhs):
    """solve M x = rhs exactly; returns (x, consistent)."""
    nr = len(M); nc = len(M[0]) if nr else 0
    A = [[Fr(x) for x in M[i]] + [Fr(rhs[i])] for i in range(nr)]
    r = 0; pivcols = []
    for c in range(nc):
        piv = next((i for i in range(r, nr) if A[i][c] != 0), None)
        if piv is None:
            continue
        A[r], A[piv] = A[piv], A[r]
        pv = A[r][c]
        A[r] = [a / pv for a in A[r]]
        for i in range(nr):
            if i != r and A[i][c] != 0:
                f = A[i][c]
                A[i] = [a - f * b for a, b in zip(A[i], A[r])]
        pivcols.append(c); r += 1
    consistent = all(A[i][nc] == 0 for i in range(r, nr))
    x = [Fr(0)] * nc
    for i, c in enumerate(pivcols):
        x[c] = A[i][nc]
    return x, consistent

def counts(sets):
    """per-order condition counts for a cut-closed family given as dict n -> list of trees."""
    out = {}
    for n in range(1, P + 1):
        rows = sets[n]
        if n <= 2:
            out[n] = len(rows)   # order 1, 2: beta(o) = 0, no unknowns enter
            continue
        L = L_matrix(rows, sets[n - 1])
        out[n] = len(rows) - rank_exact(L)
    return out

print('T_n:', [len(by[n]) for n in range(1, P + 1)])
# (c) all trees and caterpillars
c_all = counts(by)
cat = {n: [t for t in by[n] if is_caterpillar(t)] for n in by}
c_cat = counts(cat)
print('all trees per order', [c_all[n] for n in range(1, P + 1)], 'totals p=7,8,9:', [sum(c_all[n] for n in range(1, p + 1)) for p in (7, 8, 9)])
print('caterpillars per order', [c_cat[n] for n in range(1, P + 1)], 'totals p=7,8,9:', [sum(c_cat[n] for n in range(1, p + 1)) for p in (7, 8, 9)])

random.seed(12345)
def rnd():
    return Fr(random.randint(-30, 30), random.randint(1, 20))

for m in range(1, P):
    Tm = {n: [t for t in by[n] if in_Tm(t, m)] for n in by}
    S = set(t for n in Tm for t in Tm[n])
    # (a) closure
    closed = all(R in S and all(f in S for f in F) for t in S for (F, R), _ in rk_cuts(t).items())
    # (b)
    cnt = counts(Tm)
    detail = []
    for n in range(m + 1, P + 1):
        if n < 3:
            continue
        rows = Tm[n]; cols = Tm[n - 1]
        L = L_matrix(rows, cols)
        T = tall(n)
        ti = rows.index(T)
        tallzero = all(x == 0 for x in L[ti])
        nontall = [L[i] for i in range(len(rows)) if i != ti]
        indep = rank_exact(nontall) == len(nontall)
        detail.append((n, len(rows), len(cols), tallzero, indep))
    ok_b = all(d[3] and d[4] for d in detail)
    print('m=%d closed=%s per-order %s totals p=7,8,9: %s | n>m: tall row zero and non-tall rows independent: %s'
          % (m, closed, [cnt[n] for n in range(1, P + 1)], [sum(cnt[n] for n in range(1, p + 1)) for p in (7, 8, 9)], ok_b))
    # (d) generic test on T_m
    trees = sorted(S, key=order)
    e = {t: Fr(1, gamma(t)) for t in trees}
    for trial in range(2):
        b0 = {t: (Fr(0) if order(t) == 1 else rnd()) for t in trees}
        b0i = character_inverse(b0, trees)
        be = {t: product(b0, e, t) for t in trees}
        al = {t: product(be, b0i, t) for t in trees}
        talls = set(tall(n) for n in range(1, P + 1))
        for t in trees:
            if order(t) > m and t not in talls:
                al[t] += rnd()
        res = []
        for pert_tall in (None, max(m + 1, 3)):
            a2 = dict(al)
            if pert_tall is not None:
                a2[tall(pert_tall)] += Fr(1, 7)
            beta = {t: Fr(0) for t in trees}
            first_fail = None
            for n in range(1, P + 1):
                rows = Tm[n]
                if n >= 3:
                    cols = Tm[n - 1]
                    for u in cols:
                        beta[u] = Fr(0)
                    r0 = [product(a2, beta, t) - product(beta, e, t) for t in rows]
                    L = L_matrix(rows, cols)
                    x, cons = solve_exact(L, [-v for v in r0])
                    for u, v in zip(cols, x):
                        beta[u] = v
                    R = [product(a2, beta, t) - product(beta, e, t) for t in rows]
                    ok = all(v == 0 for v in R)
                else:
                    R = [product(a2, beta, t) - product(beta, e, t) for t in rows]
                    ok = all(v == 0 for v in R)
                if not ok:
                    first_fail = n
                    break
            res.append(first_fail)
        print('   m=%d trial %d: perturbed non-tall trees above m -> first failing order %s (expect None); '
              'also tall tree of order %d perturbed -> first failing order %s' % (m, trial, res[0], max(m + 1, 3), res[1]))
