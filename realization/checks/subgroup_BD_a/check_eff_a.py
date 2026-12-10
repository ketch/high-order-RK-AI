"""Checker a: Theorem 5 and Theorem 6 (effective order inside S_n).
Convention as in the notes: alpha(.) = 1, beta(.) = 0, alpha beta = beta e through order p
(chi psi = chi first).  rho_M(t) = (alpha beta)(t) - (beta e)(t), |t| = M."""
import random, time
from fractions import Fraction as F
from treelib_a import *
from linalg_a import solve_affine, rank_Q

rng = random.Random(77)
t0 = time.time()
NMAX = 8
L = trees_up_to(NMAX)
idx = {M: {t: i for i, t in enumerate(L[M])} for M in L}
E = exact_flow(L, NMAX)


def LM_rows(M, n):
    rows = []
    for k in range(1, min(n, M - 1) + 1):
        for v in L[M - k]:
            row = [F(0)] * len(L[M])
            row[idx[M][canon((v,) + (LEAF,) * (k - 1))]] += k
            row[idx[M][with_leaves(v, k)]] += 1
            rows.append(row)
    return rows


def kernel(M, n):
    rows = LM_rows(M, n)
    if not rows:
        return [[F(int(i == j)) for j in range(len(L[M]))] for i in range(len(L[M]))]
    xp, basis = solve_affine(rows, [F(0)] * len(rows), len(L[M]))
    return basis


def random_S(n, N, root):
    chi = {LEAF: F(root)}
    for M in range(2, N + 1):
        rows, rhs = [], []
        for k in range(1, min(n, M - 1) + 1):
            for v in L[M - k]:
                row = [F(0)] * len(L[M])
                row[idx[M][canon((v,) + (LEAF,) * (k - 1))]] += k
                row[idx[M][with_leaves(v, k)]] += 1
                rows.append(row)
                rhs.append(chi[LEAF] ** k * chi[v])
        if rows:
            xp, basis = solve_affine(rows, rhs, len(L[M]))
        else:
            xp, basis = [F(0)] * len(L[M]), [[F(int(i == j)) for j in range(len(L[M]))] for i in range(len(L[M]))]
        x = list(xp)
        for bv in basis:
            c = F(rng.randint(-3, 3), rng.randint(1, 3))
            x = [a + c * b for a, b in zip(x, bv)]
        for t, val in zip(L[M], x):
            chi[t] = val
    return chi


def trees_to(N):
    return [t for M in range(1, N + 1) for t in L[M]]


def bad_rel(chi, n, N, exact_order=None):
    out = []
    for (k, v) in relations(L, N, n):
        if exact_order is not None and order(v) + k != exact_order:
            continue
        if Dk(chi, k, v) != 0:
            out.append((k, v))
    return out


# (a) beta in S_n (beta(.) = 0) => alpha = beta e beta^-1 in S_n through order p; (b) beta violating
# the S_n relations only at order p-1 => alpha violates S_n relations at order p (and not below).
p = 8
TRp = trees_to(p)
for n in range(1, 5):
    beta = random_S(n, p, 0)
    alpha = mult(mult(beta, E, TRp), inverse(beta, L, p), TRp)
    assert alpha[LEAF] == 1
    assert mult(alpha, beta, TRp) == mult(beta, E, TRp)
    assert not bad_rel(alpha, n, p)
    # generic beta: count violated relations of alpha
    gb = random_char(L, p, rng); gb[LEAF] = F(0)
    ga = mult(mult(gb, E, TRp), inverse(gb, L, p), TRp)
    nb = len(bad_rel(ga, n, p)); nr = len(relations(L, p, n))
    # beta in S_n through order p-2, random at order p-1
    beta2 = dict(beta)
    for t in L[p - 1]:
        beta2[t] = beta[t] + F(rng.randint(-3, 3), rng.randint(1, 3))
    assert bad_rel(beta2, n, p - 1, exact_order=p - 1)
    alpha2 = mult(mult(beta2, E, TRp), inverse(beta2, L, p), TRp)
    print("n=%d: (a) beta in S_n => alpha in S_n through order %d: ok; generic beta: alpha violates %d of %d "
          "relations; (b) beta violating only at order %d => alpha violates %d relations, all of order %s"
          % (n, p, nb, nr, p - 1, len(bad_rel(alpha2, n, p)),
             sorted(set(order(v) + k for (k, v) in bad_rel(alpha2, n, p)))))

# (c) linear algebra of Theorem 6: Lambda injective; Lambda K_{M-1} in K_M; dim(K_M cap Im Lambda) = s_{M-1}.
print("(c) Theorem 6 linear algebra, M = 3..%d" % NMAX)
for n in range(1, 7):
    beta = random_S(n, NMAX, 0)
    alpha = mult(mult(beta, E, trees_to(NMAX)), inverse(beta, L, NMAX), trees_to(NMAX))
    conds = []
    for M in range(3, NMAX + 1):
        TRM = trees_to(M)
        base = {t: mult(alpha, beta, TRM)[t] - mult(beta, E, TRM)[t] for t in L[M]}
        Lam_cols = []
        for u in L[M - 1]:
            b2 = dict(beta); b2[u] += 1
            ab = mult(alpha, b2, TRM); be = mult(b2, E, TRM)
            Lam_cols.append([ab[t] - be[t] - base[t] for t in L[M]])
        # compare with the notes' formula Lambda y(t) = sum_leaves y(t-l) - [t=[u]] y(u)
        for ci, u in enumerate(L[M - 1]):
            for ri, t in enumerate(L[M]):
                # formula entry: number of leaves l of t with t - l = u, minus [t == [u]]
                cnt = 0
                def leaves_removed(t):
                    out = []
                    for i, c in enumerate(t):
                        rest = t[:i] + t[i + 1:]
                        if c == LEAF:
                            out.append(canon(rest))
                        else:
                            for c2 in leaves_removed(c):
                                out.append(canon(rest + (c2,)))
                    return out
                cnt = sum(1 for w in leaves_removed(t) if w == u) - (1 if t == (u,) else 0)
                assert Lam_cols[ci][ri] == cnt
        Lam = [list(r) for r in zip(*Lam_cols)]  # rows t, cols u
        rkLam = rank_Q(Lam, len(L[M - 1]))
        assert rkLam == len(L[M - 1])
        KM = kernel(M, n); KM1 = kernel(M - 1, n)
        LMr = LM_rows(M, n)
        for y in KM1:
            Ly = [sum(Lam[r][c] * y[c] for c in range(len(y))) for r in range(len(L[M]))]
            assert all(sum(a * b for a, b in zip(row, Ly)) == 0 for row in LMr)
        cols = [list(v) for v in KM] + Lam_cols
        rk_both = rank_Q([list(r) for r in zip(*cols)], len(cols)) if cols else 0
        conds.append(rk_both - rkLam)
        # (ii): alpha_M moved within its S_n fiber, beta_{M-1} moved within its S_n fiber => rho_M in K_M
        a3 = dict(alpha); b3 = dict(beta)
        for kv in KM:
            c = F(rng.randint(-3, 3), rng.randint(1, 3))
            for t, val in zip(L[M], kv):
                a3[t] += c * val
        for kv in KM1:
            c = F(rng.randint(-3, 3), rng.randint(1, 3))
            for t, val in zip(L[M - 1], kv):
                b3[t] += c * val
        ab = mult(a3, b3, TRM); be = mult(b3, E, TRM)
        rho = [ab[t] - be[t] for t in L[M]]
        assert all(sum(a * b for a, b in zip(row, rho)) == 0 for row in LMr)
    print("   n=%d: Lambda injective, formula ok, Lambda K_(M-1) in K_M, rho_M in K_M; "
          "conditions on alpha at M=3..%d: %s" % (n, NMAX, conds))
print("time %.1f s" % (time.time() - t0))
