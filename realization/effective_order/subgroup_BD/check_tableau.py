"""Tableau-level checks: random (implicit) tableaux with c = A1 and D(1..n) (exact rationals);
their characters lie in S_n; composition and inverse tableaux satisfy D(1..n); density of the tableau
characters in S_n by a Jacobian rank (floating point, complex-step derivatives)."""
import random
from fractions import Fraction as Fr
import numpy as np
from bdlib import *

rnd = random.Random(7)
N = 8


def D_tab(A, b, k):
    """Residual vector of D(k): sum_i b_i c_i^(k-1) a_ij - b_j (T^k - c_j^k)/k, with c = A1, T = sum b."""
    s = len(b); c = [sum(r) for r in A]; T = sum(b)
    return [sum(b[i] * c[i] ** (k - 1) * A[i][j] for i in range(s)) - b[j] * (T ** k - c[j] ** k) / k
            for j in range(s)]


def tableau_D(n, s, T):
    """Exact random tableau with sum b = T, c = A1 and D(1..n)."""
    c = [Fr(rnd.randint(-20, 40), 37) for _ in range(s)]
    # b: B(1..n+1) (needed for consistency), random otherwise
    M = [[ci ** (m - 1) for ci in c] for m in range(1, n + 2)]
    b = solve_random(M, [T ** m / m for m in range(1, n + 2)], s, rnd)
    # A: unknowns a_ij, index i*s+j
    rows, rhs = [], []
    for k in range(1, n + 1):
        for j in range(s):
            r = [Fr(0)] * (s * s)
            for i in range(s):
                r[i * s + j] = b[i] * c[i] ** (k - 1)
            rows.append(r); rhs.append(b[j] * (T ** k - c[j] ** k) / k)
    for i in range(s):
        r = [Fr(0)] * (s * s)
        for j in range(s):
            r[i * s + j] = Fr(1)
        rows.append(r); rhs.append(c[i])
    x = solve_random(rows, rhs, s * s, rnd)
    A = [[x[i * s + j] for j in range(s)] for i in range(s)]
    return A, b


for n in (1, 2, 3):
    s = n + 3
    A1, b1 = tableau_D(n, s, Fr(1)); A2, b2 = tableau_D(n, s + 1, Fr(-2, 3))
    assert all(x == 0 for k in range(1, n + 1) for x in D_tab(A1, b1, k) + D_tab(A2, b2, k))
    al1, al2 = rk_char(A1, b1, N), rk_char(A2, b2, N)
    inS = all(defect(a, k, v) == 0 for a in (al1, al2) for k, v in relations(n, N))
    T1 = sum(b1); c1 = [sum(r) for r in A1]
    Bnext = [sum(b1[i] * c1[i] ** (m - 1) for i in range(s)) - T1 ** m / m for m in (n + 1, n + 2)]
    # composition and inverse tableaux
    s2 = s + 1
    A = [A1[i] + [Fr(0)] * s2 for i in range(s)] + [b1 + A2[i] for i in range(s2)]
    b = b1 + b2
    Dcomp = all(x == 0 for k in range(1, n + 1) for x in D_tab(A, b, k))
    match = rk_char(A, b, N) == prod(al1, al2, N)
    Ai = [[A1[i][j] - b1[j] for j in range(s)] for i in range(s)]; bi = [-x for x in b1]
    Dinv = all(x == 0 for k in range(1, n + 1) for x in D_tab(Ai, bi, k))
    minv = rk_char(Ai, bi, N) == inverse(al1, N)
    Dn1 = [x for x in D_tab(A1, b1, n + 1)]
    print(f"n={n}, s={s}: characters in S_n (orders <= {N}): {inS}; B(n+1), B(n+2) defects {Bnext[0]}, "
          f"{float(Bnext[1]):.3g}; D(n+1) holds: {all(x == 0 for x in Dn1)}")
    print(f"   composition: D(1..n) {Dcomp}, char = product {match};  inverse tableau: D(1..n) {Dinv}, "
          f"char = inverse {minv}")

# Butcher (2016) Definition 387F, xi = 2: alpha(t o u) + alpha(u o t) = alpha(t) alpha(u) for t = [.]
A1, b1 = tableau_D(2, 5, Fr(1))
al = rk_char(A1, b1, 6)
t = (LEAF,)
viol = [u for n_ in range(1, 4) for u in trees(n_)
        if al[canon(t + (u,))] + al[canon(u + (t,))] != al[t] * al[u]]
c1 = [sum(r) for r in A1]
C2 = [sum(A1[i][j] * c1[j] for j in range(5)) - c1[i] ** 2 / 2 for i in range(5)]
print("Tableau with C(1), D(1), D(2) (in S_2): Butcher-387F relations with t=[.] violated for", len(viol),
      "of", sum(len(trees(n_)) for n_ in range(1, 4)), "trees u of order <= 3; C(2) residual nonzero:", any(x != 0 for x in C2))

# ---------- density: Jacobian rank of the tableau -> character map on {c = A1, D(1..n)} ----------
def tab_float(n, s, T, rs):
    c = rs.uniform(-0.3, 1.2, s)
    M = np.array([c ** (m - 1) for m in range(1, n + 2)])
    rhsb = np.array([T ** m / m for m in range(1, n + 2)])
    b0 = np.linalg.lstsq(M, rhsb, rcond=None)[0]
    Nb = np.linalg.svd(M)[2][n + 1:].T
    b = b0 + Nb @ rs.normal(size=Nb.shape[1])
    rows, rhs = [], []
    for k in range(1, n + 1):
        for j in range(s):
            r = np.zeros(s * s); r[j::s] = b * c ** (k - 1)
            rows.append(r); rhs.append(b[j] * (T ** k - c[j] ** k) / k)
    for i in range(s):
        r = np.zeros(s * s); r[i * s:(i + 1) * s] = 1
        rows.append(r); rhs.append(c[i])
    R = np.array(rows); x0 = np.linalg.lstsq(R, np.array(rhs), rcond=None)[0]
    rk = np.linalg.matrix_rank(R)
    Nx = np.linalg.svd(R)[2][rk:].T
    x = x0 + Nx @ rs.normal(size=Nx.shape[1])
    return x.reshape(s, s), b


def constraints(A, b, n):
    s = len(b); c = A.sum(1); T = b.sum()
    out = []
    for k in range(1, n + 1):
        out.extend(list((b * c ** (k - 1)) @ A - b * (T ** k - c ** k) / k))
    return np.array(out)


def charvec(A, b, Nn):
    al = rk_char(A.tolist(), b.tolist(), Nn)
    return np.array([al[t] for t in trees_upto(Nn)])


def jac(f, A, b, h=1e-30):
    s = len(b); cols = []
    for p in range(s * s + s):
        dA = np.zeros((s, s), complex); db = np.zeros(s, complex)
        if p < s * s:
            dA[p // s, p % s] = 1j * h
        else:
            db[p - s * s] = 1j * h
        cols.append(f(A + dA, b + db).imag / h)
    return np.array(cols).T


rs = np.random.default_rng(3)
Nd = 7
print(f"Density check (orders <= {Nd}): rank of d(character)/d(tableau) on the tangent space of the D(1..n) set")
for n in (1, 2, 3, 4):
    s = 11
    A, b = tab_float(n, s, 1.0, rs)
    assert np.abs(constraints(A, b, n)).max() < 1e-10
    Jg = jac(lambda A_, b_: constraints(A_, b_, n), A, b)
    sv = np.linalg.svd(Jg, compute_uv=False); rg = int((sv > 1e-9 * sv[0]).sum())
    Nt = np.linalg.svd(Jg)[2][rg:].T
    JF = jac(lambda A_, b_: charvec(A_, b_, Nd), A, b) @ Nt
    sv2 = np.linalg.svd(JF, compute_uv=False)
    r = int((sv2 > 1e-8 * sv2[0]).sum())
    dimS = 1 + sum(len(trees(M)) - sum(len(trees(M - k)) for k in range(1, min(n, M - 1) + 1))
                   for M in range(2, Nd + 1))
    print(f"   n={n}, s={s}: constraint rank {rg}, tangent dim {Nt.shape[1]}, image rank {r} "
          f"(gap {sv2[r-1]:.2e} / {sv2[r] if r < len(sv2) else 0:.2e}), dim S_n through order {Nd}: {dimS}")
