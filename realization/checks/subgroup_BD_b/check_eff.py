"""Section 6 examples, Theorems 5 and 6 (effective order inside S_n), exact."""
import random, sys, time
from fractions import Fraction as F
from bdb import *

rng = random.Random(99)
t0 = time.time()
L = LEAF
t2, t3, t4 = (L,), (L, L), ((L,),)

# ---------- Section 6 examples ----------
N = 3
e = exact(1, N)
psi = {L: F(0), t2: F(1), t3: F(0), t4: F(0)}
ep = product(e, psi, N)
print("[S6] e psi values (., [.], [.,.], [[.]]):", [str(ep[t]) for t in (L, t2, t3, t4)])
print("     D^1([.]) of e, psi, e psi:", Dk(e, 1, t2), Dk(psi, 1, t2), Dk(ep, 1, t2),
      "; B(2) defect of psi:", Dk(psi, 1, L))
phi = {L: F(1), t2: F(0), t3: F(0), t4: F(0)}
pi = inverse(phi, N)
print("     phi^-1 values:", [str(pi[t]) for t in (L, t2, t3, t4)], "; D^1([.]) of phi, phi^-1:",
      Dk(phi, 1, t2), Dk(pi, 1, t2))


# ---------- helpers ----------
def kernel_param(n, P):
    """Bases of ker L_M, M = 2..P (beta(.) = 0 => S_n relations are homogeneous linear)."""
    out = {}
    for M in range(2, P + 1):
        rows, rels, cols = linear_part(n, M)
        out[M] = (cols, kernel_basis(rows, len(cols)))
    return out


def conj(beta, N):
    """alpha = beta e beta^{-1}, i.e. alpha beta = beta e."""
    return product(product(beta, exact(1, N), N), inverse(beta, N), N)


# ---------- Theorem 5, direction <= (beta in S_n through p-1 => alpha in S_n through p) ----------
NN = 8
print("[T5<=] beta(.)=0, beta in S_n through order p-1, random above; alpha = beta e beta^-1")
for n in range(1, 6):
    nviol = 0
    for p in range(3, NN + 1):
        kp = kernel_param(n, p - 1)
        beta = random_char(NN, rng, T=0)
        for M in range(2, p):
            cols, basis = kp[M]
            vec = [F(0)] * len(cols)
            for bv in basis:
                c = F(rng.randint(-3, 3), rng.randint(1, 3))
                vec = [x + c * y for x, y in zip(vec, bv)]
            for t, x in zip(cols, vec):
                beta[t] = x
        alpha = conj(beta, NN)
        assert alpha[L] == 1
        d = defects(alpha, n, NN)
        bad_le_p = [kv for kv, x in d.items() if x != 0 and kv[0] + order(kv[1]) <= p]
        bad_next = [kv for kv, x in d.items() if x != 0 and kv[0] + order(kv[1]) == p + 1]
        assert not bad_le_p, (n, p, bad_le_p[:3])
        if p + 1 <= NN:
            dbeta = defects(beta, n, p)
            beta_bad_p = any(x != 0 for kv, x in dbeta.items() if kv[0] + order(kv[1]) == p)
            assert bool(bad_next) == beta_bad_p, (n, p)
            nviol += beta_bad_p
    print(f"    n={n}: p=3..{NN}: alpha satisfies all relations of order <= p; and alpha violates one of "
          f"order p+1 iff beta violates one of order p (beta violated one in {nviol} of {NN-3} cases)")

# ---------- Theorem 5, direction => : linear injectivity ----------
# With beta in S_n through order m-1, alpha's order-(m+1) defects are affine in beta's order-m values;
# claim: their linear part has kernel exactly ker L_m, i.e. rank r_m.
print("[T5=>] rank of d(alpha's order-(m+1) defects)/d(beta's order-m values) vs r_m = rank L_m")
for n in range(1, 6):
    res = []
    for m in range(2, NN):
        kp = kernel_param(n, m - 1)
        beta = random_char(NN, rng, T=0)
        for M in range(2, m):
            cols, basis = kp[M]
            vec = [F(0)] * len(cols)
            for bv in basis:
                c = F(rng.randint(-3, 3), rng.randint(1, 3))
                vec = [x + c * y for x, y in zip(vec, bv)]
            for t, x in zip(cols, vec):
                beta[t] = x
        cols_m = trees_of_order(m)
        rels = relations(n, m + 1)
        J = []
        for tq in cols_m:
            bd = {t: Dual(v, 1 if t == tq else 0) for t, v in beta.items()}
            ad = conj(bd, m + 1)
            J.append([Dk(ad, k, v).b for (k, v) in rels])
        r = rank(J, len(rels))
        rows, relsm, _ = linear_part(n, m)
        res.append((m, r, len(relsm)))
        assert r == len(relsm), (n, m, r, len(relsm))
    print(f"    n={n}: (m, rank, r_m) = {res}")

# ---------- Theorem 6: count of effective-order conditions inside S_n ----------
# Domain: beta in S_n, beta(.)=0, through order p-1 (linear space, dim sigma_{p-1} = s_2+..+s_{p-1}).
# Map: beta -> alpha = beta e beta^-1 truncated at order p (lands in S_n with alpha(.)=1, dim sigma_p).
# Number of conditions inside S_n (besides alpha(.) = 1) = sigma_p - rank.
print("[T6] rank of beta -> alpha (truncated at p) on S_n-betas, vs sigma_(p-1); conditions = sigma_p - rank")
for n in range(1, 6):
    out = []
    for p in range(3, NN + 1):
        kp = kernel_param(n, p)
        s = {M: len(kp[M][1]) for M in kp}
        sig_pm1 = sum(s[M] for M in range(2, p))
        sig_p = sig_pm1 + s[p]
        # base point and directions
        dirs = []
        base = {L: F(0)}
        for M in range(2, p):
            cols, basis = kp[M]
            vec = [F(0)] * len(cols)
            for bv in basis:
                c = F(rng.randint(-3, 3), rng.randint(1, 3))
                vec = [x + c * y for x, y in zip(vec, bv)]
            for t, x in zip(cols, vec):
                base[t] = x
            for bv in basis:
                dirs.append({t: x for t, x in zip(cols, bv)})
        for t in trees_of_order(p):
            base[t] = F(0)  # irrelevant for alpha through order p
        trees = all_trees(p)
        J = []
        for dv in dirs:
            bd = {t: Dual(v, dv.get(t, 0)) for t, v in base.items()}
            ad = conj(bd, p)
            J.append([ad[t].b for t in trees])
        r = rank(J, len(trees)) if J else 0
        assert r == sig_pm1, (n, p, r, sig_pm1)
        out.append((p, sig_p - r, s[p]))
    print(f"    n={n}: (p, conditions besides alpha(.)=1, s_p) = {out}")

print(f"elapsed {time.time()-t0:.1f}s")
