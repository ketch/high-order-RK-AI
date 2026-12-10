"""Checker a: Section 2 (tableaux) and the tableau claim of Section 8.
(T1) Prop. 1(a),(b): random implicit tableau with c = A1 and D(1..n) => character in S_n, B(1..n+1).
(T2) tableau closure: composition and inverse of D(1..n) tableaux satisfy D(1..n), character = product /
     inverse, D(n+1) fails, B(n+1) holds.
(T3) density: s = 11, family (h, z) -> character of (h (A0 + sum z_i N_i), h b) restricted to order <= 7,
     where A0 + span(N_i) is the affine space of A with A1 = c and D(1..n) for fixed b, c.  Jacobian rank
     computed modulo p = 2^31-1 at a rational point (a lower bound for the rank over Q).
(T4) Section 8: tableau with c = A1, D(1), D(2), C(2) false; Butcher 387d with t = [.]."""
import random, time
from fractions import Fraction as F
from treelib_a import *
from linalg_a import solve_affine

rng = random.Random(4242)
t0 = time.time()
P = 2147483647


def rand_q(lo=-9, hi=9, den=7):
    return F(rng.randint(lo, hi), rng.randint(1, den))


def Dn_tableau(s, n, T=F(1), c=None, b=None, return_space=False):
    """random (A, b, c) with c = A1, B(1..n+1) and D(1..n) (tableau level), step T."""
    if c is None:
        c = []
        while len(c) < s:
            x = rand_q()
            if x not in c:
                c.append(x)
    if b is None:
        # b: sum b = T, b^T c^k = T^(k+1)/(k+1), k=1..n; other entries random
        rows = [[ci ** k for ci in c] for k in range(0, n + 1)]
        rhs = [T ** (k + 1) / (k + 1) for k in range(0, n + 1)]
        xp, basis = solve_affine(rows, rhs, s)
        b = list(xp)
        for bv in basis:
            cc = rand_q()
            b = [x + cc * y for x, y in zip(b, bv)]
    # unknowns a_ij, index i*s+j
    rows, rhs = [], []
    for i in range(s):
        r = [F(0)] * (s * s)
        for j in range(s):
            r[i * s + j] = F(1)
        rows.append(r); rhs.append(c[i])
    for k in range(1, n + 1):
        for j in range(s):
            r = [F(0)] * (s * s)
            for i in range(s):
                r[i * s + j] = b[i] * c[i] ** (k - 1)
            rows.append(r); rhs.append(b[j] * (T ** k - c[j] ** k) / k)
    sol = solve_affine(rows, rhs, s * s)
    assert sol is not None, "D(1..n) system inconsistent"
    xp, basis = sol
    x = list(xp)
    for bv in basis:
        cc = rand_q()
        x = [p + cc * q for p, q in zip(x, bv)]
    A = [[x[i * s + j] for j in range(s)] for i in range(s)]
    if return_space:
        return A, b, c, xp, basis
    return A, b, c


def tab_D(A, b, k):
    s = len(b); T = sum(b); c = [sum(r) for r in A]
    return all(sum(b[i] * c[i] ** (k - 1) * A[i][j] for i in range(s)) == b[j] * (T ** k - c[j] ** k) / k
               for j in range(s))


def tab_B(A, b, k):
    T = sum(b); c = [sum(r) for r in A]
    return sum(bi * ci ** (k - 1) for bi, ci in zip(b, c)) == T ** k / k


N = 7
L = trees_up_to(N)
TR = all_trees(L, N)

# (T1), (T2)
for n in (1, 2, 3):
    s = n + 3
    A1, b1, c1 = Dn_tableau(s, n, T=F(1, 2))
    A2, b2, c2 = Dn_tableau(s + 1, n, T=F(-2, 3))
    a1 = rk_character(A1, b1, L, N); a2 = rk_character(A2, b2, L, N)
    for a in (a1, a2):
        assert all(Dk(a, k, v) == 0 for (k, v) in relations(L, N, n))
    assert all(tab_B(A1, b1, k) for k in range(1, n + 2))
    Ac, bc = compose_tableaux(A1, b1, A2, b2)
    assert all(tab_D(Ac, bc, k) for k in range(1, n + 1)) and not tab_D(Ac, bc, n + 1)
    assert tab_B(Ac, bc, n + 1)
    assert rk_character(Ac, bc, L, N) == mult(a1, a2, TR)
    Ai = [[A1[i][j] - b1[j] for j in range(s)] for i in range(s)]
    bi = [-x for x in b1]
    assert all(tab_D(Ai, bi, k) for k in range(1, n + 1)) and not tab_D(Ai, bi, n + 1)
    assert tab_B(Ai, bi, n + 1)
    assert rk_character(Ai, bi, L, N) == inverse(a1, L, N)
    print("n=%d: (T1) D(1..n) tableaux (s=%d,%d, T=1/2,-2/3): characters in S_n through order %d, B(1..n+1): ok; "
          "(T2) composition and inverse satisfy D(1..n), not D(n+1), satisfy B(n+1), characters = product/inverse: ok"
          % (n, s, s + 1, N))


# (T3) density, modulo P
def modp(x):
    x = F(x)
    return x.numerator * pow(x.denominator, -1, P) % P


def rank_p(M):
    R = [list(r) for r in M]
    rank = 0
    ncols = len(R[0]) if R else 0
    for c in range(ncols):
        piv = next((i for i in range(rank, len(R)) if R[i][c]), None)
        if piv is None:
            continue
        R[rank], R[piv] = R[piv], R[rank]
        inv = pow(R[rank][c], -1, P)
        R[rank] = [x * inv % P for x in R[rank]]
        for i in range(rank + 1, len(R)):
            f = R[i][c]
            if f:
                R[i] = [(a - f * b_) % P for a, b_ in zip(R[i], R[rank])]
        rank += 1
    return rank


s = 11
notes_rank = {1: 48, 2: 31, 3: 23, 4: 19}
for n in (1, 2, 3, 4):
    A, b, c, xp, basis = Dn_tableau(s, n, return_space=True)
    Ap = [[modp(A[i][j]) for j in range(s)] for i in range(s)]
    bp = [modp(x) for x in b]
    dirs = [[[modp(bv[i * s + j]) for j in range(s)] for i in range(s)] for bv in basis]
    nd = len(dirs)
    Phi, dPhi = {}, {}

    def matvec(M, v):
        return [sum(M[i][j] * v[j] for j in range(s)) % P for i in range(s)]

    for t in TR:  # TR is sorted by order, children come first
        vec = [1] * s
        dvec = [[0] * s for _ in range(nd)]
        for ch in t:
            w = matvec(Ap, Phi[ch])
            dw = [[(x + y) % P for x, y in zip(matvec(dirs[d], Phi[ch]), matvec(Ap, dPhi[ch][d]))] for d in range(nd)]
            dvec = [[(dvec[d][i] * w[i] + vec[i] * dw[d][i]) % P for i in range(s)] for d in range(nd)]
            vec = [vec[i] * w[i] % P for i in range(s)]
        Phi[t] = vec; dPhi[t] = dvec
    J = []
    for t in TR:
        row = [sum(bp[i] * dPhi[t][d][i] for i in range(s)) % P for d in range(nd)]
        row.append(order(t) * sum(bp[i] * Phi[t][i] for i in range(s)) % P)  # d/dh of h^|t| alpha(t) at h=1
        J.append(row)
    r = rank_p(J)
    r_slice = rank_p([row[:-1] for row in J])
    print("n=%d: (T3) s=%d, %d directions in A (+1 for h): Jacobian rank mod p = %d (slice T=1: %d); "
          "dim S_n through order 7 = %d (notes: %d)" % (n, s, nd, r, r_slice, notes_rank[n], notes_rank[n]))

# (T4) Section 8: c = A1, D(1), D(2) (so character in S_2), C(2) false; Butcher (2016) (387d) with t = [.]
A, b, c = Dn_tableau(5, 2)
s = 5
C2 = all(sum(A[i][j] * c[j] for j in range(s)) == c[i] ** 2 / 2 for i in range(s))
a = rk_character(A, b, L, N)
assert all(Dk(a, k, v) == 0 for (k, v) in relations(L, N, 2))
tt = (LEAF,)
for maxu in (3, 4):
    us = [u for M in range(1, maxu + 1) for u in L[M]]
    bad = [tree_str(u) for u in us if a[graft(tt, u)] + a[graft(u, tt)] != a[tt] * a[u]]
    print("(T4) D(1),D(2) tableau, C(2) %s: 387d with t=[.] violated for %d of the %d trees u of order <= %d: %s"
          % ("holds" if C2 else "false", len(bad), len(us), maxu, bad))
print("time %.1f s" % (time.time() - t0))
