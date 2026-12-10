"""Effective order inside S_n (exact rationals).
(a) beta in S_n (beta(.)=0)  ==>  alpha = beta e beta^-1 in S_n;  generic beta  ==>  alpha not in S_n.
(b) Order by order, with alpha in S_n (alpha(.)=1) and beta UNCONSTRAINED (beta(.)=0): the effective-order
    conditions at order M are linear in (alpha's free values at order M, beta at order M-1).  We compute the
    number of conditions on alpha (= rank[J_alpha J_beta] - rank J_beta), solve with a random solution, and
    check that the beta found satisfies the S_n relations of order M-1.
Run: python3 check_effective.py [p]  (default 8)."""
import sys, random
from fractions import Fraction as Fr
from bdlib import *

P = int(sys.argv[1]) if len(sys.argv) > 1 else 8
rnd = random.Random(11)


def fill_order(chi, M, n, free):
    """Set chi on trees of order M: non-pivot trees from the dict `free`, pivot trees from their relation."""
    T = chi[LEAF]
    for t in sorted(trees(M), key=lambda t: -root_leaves(t)):
        pv = pivot_of(t, n)
        if pv is None:
            chi[t] = free[t]
        else:
            k, v = pv
            chi[t] = T ** (k + 1) / (k + 1) if v == LEAF else (T ** k * chi[v] - chi[graft_leaves(v, k)]) / k


def rels_order(n, M):
    return [(k, v) for k in range(1, n + 1) if M - k >= 1 for v in trees(M - k)]


# (a)
for n in (1, 2, 3, 4):
    e = exact_flow(1, P)
    beta = random_S(n, P, Fr(0), rnd)
    al = prod(prod(beta, e, P), inverse(beta, P), P)
    ok = all(defect(al, k, v) == 0 for k, v in relations(n, P))
    g = random_char(P, Fr(0), rnd)
    alg = prod(prod(g, e, P), inverse(g, P), P)
    bad = sum(defect(alg, k, v) != 0 for k, v in relations(n, P))
    print(f"(a) n={n}: beta in S_n -> alpha in S_n through order {P}: {ok};  generic beta: alpha violates "
          f"{bad} of {len(relations(n, P))} relations")

# (b)
for n in (1, 2, 3, 4):
    e = exact_flow(1, P)
    alpha = {LEAF: Fr(1)}
    beta = {LEAF: Fr(0)}
    counts, betaok = [], []
    for M in range(2, P + 1):
        freeT = [t for t in trees(M) if pivot_of(t, n) is None]
        bT = list(trees(M - 1)) if M >= 3 else []
        for t in trees(M):                  # beta at order M: arbitrary (it cancels)
            beta[t] = Fr(rnd.randint(-5, 5))

        def rho(xa, xb):
            a = dict(alpha); b = dict(beta)
            fill_order(a, M, n, dict(zip(freeT, xa)))
            for t, x in zip(bT, xb):
                b[t] = x
            ab = prod(a, b, M); be = prod(b, e, M)
            return [ab[t] - be[t] for t in trees(M)]

        z_a = [Fr(0)] * len(freeT); z_b = [Fr(0)] * len(bT)
        r0 = rho(z_a, z_b)
        cols = []
        for i in range(len(freeT)):
            x = z_a[:]; x[i] = Fr(1); cols.append([p - q for p, q in zip(rho(x, z_b), r0)])
        Ja = [list(r) for r in zip(*cols)] if cols else [[] for _ in trees(M)]
        cols = []
        for i in range(len(bT)):
            x = z_b[:]; x[i] = Fr(1); cols.append([p - q for p, q in zip(rho(z_a, x), r0)])
        Jb = [list(r) for r in zip(*cols)] if cols else [[] for _ in trees(M)]
        J = [ra + rb for ra, rb in zip(Ja, Jb)]
        ncond = (rank(J) if J and J[0] else 0) - (rank(Jb) if Jb and Jb[0] else 0)
        counts.append(ncond)
        x = solve_random(J, [-r for r in r0], len(freeT) + len(bT), rnd) if J and J[0] else []
        fill_order(alpha, M, n, dict(zip(freeT, x[:len(freeT)])))
        for t, v in zip(bT, x[len(freeT):]):
            beta[t] = v
        # check: residual zero, beta in S_n at order M-1
        a2 = prod(alpha, beta, M); b2 = prod(beta, e, M)
        assert all(a2[t] == b2[t] for t in trees(M))
        if M >= 3:
            betaok.append(all(defect(beta, k, v) == 0 for k, v in rels_order(n, M - 1)))
    alok = all(defect(alpha, k, v) == 0 for k, v in relations(n, P))
    print(f"(b) n={n}: conditions on alpha in S_n at orders 2..{P}: {counts} (total incl. sum b = 1: "
          f"{1 + sum(counts)});  beta in S_n at orders 2..{P-1}: {all(betaok)} {betaok}; alpha in S_n: {alok}")
