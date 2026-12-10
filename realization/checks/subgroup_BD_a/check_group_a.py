"""Checker a: Lemma 2 (PF), Theorem 3 (subgroup), Section 6 examples, Section 8 (non-normality)."""
import random, sys, time
from math import comb
from fractions import Fraction as F
from treelib_a import *
from linalg_a import solve_affine

rng = random.Random(20261210)
t0 = time.time()

# ---------------------------------------------------------------- 1. product formula (PF)
NPF = 9
L = trees_up_to(NPF)
TR = all_trees(L, NPF)


def rhs_PF(chi, psi, k, v):
    T1 = chi[LEAF]
    tot = Dk(chi, k, v)
    for j in range(1, k + 1):  # j = 0 terms vanish (D^0 = I^0 = 0)
        Ij = Dk(psi, j - 1, LEAF) if j >= 2 else F(0)
        inner = chi[v] * Ij
        for (tr, fo) in cuts(v):
            inner += fval(chi, fo) * Dk(psi, j, tr)
        tot += comb(k, j) * T1 ** (k - j) * inner
    return tot


nrel = 0
for trial in range(2):
    chi = random_char(L, NPF, rng)
    psi = random_char(L, NPF, rng)
    cp = mult(chi, psi, TR)
    for (k, v) in relations(L, NPF, NPF):
        assert Dk(cp, k, v) == rhs_PF(chi, psi, k, v), (k, tree_str(v))
        nrel += 1
print("1. PF verified exactly on 2 random pairs of characters, %d relation evaluations (all k, |v|+k <= %d): ok"
      % (nrel, NPF))
print("   relations of order <= 9 (all k):", len(relations(L, NPF, NPF)))

# ---------------------------------------------------------------- 2. random elements of S_n (generic solve)
N = 8
L = trees_up_to(N)
TR = all_trees(L, N)
idx = {M: {t: i for i, t in enumerate(L[M])} for M in L}


def random_S(n, N, T=None, zero_at_root=False):
    chi = {}
    chi[LEAF] = F(0) if zero_at_root else (F(T) if T is not None else F(rng.randint(-5, 5), rng.randint(1, 4)))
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
            sol = solve_affine(rows, rhs, len(L[M]))
            assert sol is not None
            xp, basis = sol
        else:
            xp, basis = [F(0)] * len(L[M]), [[F(int(i == j)) for j in range(len(L[M]))] for i in range(len(L[M]))]
        x = list(xp)
        for bvec in basis:
            c = F(rng.randint(-3, 3), rng.randint(1, 3))
            x = [a + c * b for a, b in zip(x, bvec)]
        for t, val in zip(L[M], x):
            chi[t] = val
    return chi


def in_S(chi, n, N):
    bad = [(k, v) for (k, v) in relations(L, N, n) if Dk(chi, k, v) != 0]
    return len(bad) == 0, bad


for n in range(1, 6):
    for trial in range(2):
        x = random_S(n, N)
        y = random_S(n, N)
        assert in_S(x, n, N)[0] and in_S(y, n, N)[0]
        assert not in_S(x, n + 1, N)[0]  # generic element of S_n is not in S_{n+1}
        assert in_S(mult(x, y, TR), n, N)[0]
        assert in_S(inverse(x, L, N), n, N)[0]
print("2. Theorem 3: random exact elements of S_n (n=1..5, through order %d): products and inverses in S_n; "
      "generic element not in S_(n+1): ok" % N)
e = exact_flow(L, N)
assert in_S(e, N, N)[0]
eh = exact_flow(L, N, F(-2, 3))
assert in_S(eh, N, N)[0]
print("   e_1 and e_(-2/3) satisfy all relations of order <= %d: ok" % N)

# agreement with e_{chi(.)} on low orders (Corollary of Prop 4) and sharpness
for n in range(1, 6):
    x = random_S(n, N)
    eT = exact_flow(L, N, x[LEAF])
    m_agree = max(M for M in range(1, N + 1) if all(x[t] == eT[t] for MM in range(1, M + 1) for t in L[MM]))
    print("   n=%d: random chi in S_n equals e_chi(.) exactly up to order %d (notes: min(n+1,4) = %d)"
          % (n, m_agree, min(n + 1, 4)))

# ---------------------------------------------------------------- 3. Section 6 examples
N3 = 3
L3 = trees_up_to(N3)
TR3 = all_trees(L3, N3)
dot, t2, t31, t32 = LEAF, (LEAF,), ((LEAF,),), (LEAF, LEAF)  # ., [.], [[.]], [.,.]
e3 = exact_flow(L3, N3)
psi = {dot: F(0), t2: F(1), t31: F(0), t32: F(0)}
ep = mult(e3, psi, TR3)
print("3. Section 6: e psi values (., [.], [[.]], [.,.]) =", [str(ep[t]) for t in (dot, t2, t31, t32)],
      " D^1_{e psi}([.]) =", Dk(ep, 1, t2), " D^1_psi([.]) =", Dk(psi, 1, t2), " B(2) defect of psi =", Dk(psi, 1, dot))
phi = {dot: F(1), t2: F(0), t31: F(0), t32: F(0)}
pin = inverse(phi, L3, N3)
print("   phi^-1 values =", [str(pin[t]) for t in (dot, t2, t31, t32)], " D^1_{phi^-1}([.]) =", Dk(pin, 1, t2),
      " D^1_phi([.]) =", Dk(phi, 1, t2), " B(2) defect of phi =", Dk(phi, 1, dot))

# ---------------------------------------------------------------- 4. Section 8: non-normality
g = {dot: F(0), t2: F(1), t31: F(0), t32: F(0)}
alpha = mult(mult(g, e3, TR3), inverse(g, L3, N3), TR3)
print("4. Section 8: g e g^-1 values =", [str(alpha[t]) for t in (dot, t2, t31, t32)],
      " D^1([.]) =", Dk(alpha, 1, t2))
# conjugation of e by an actual RK method (explicit Euler, step 1), and by the 2-stage midpoint-like method
NN = 6
LN = trees_up_to(NN); TRN = all_trees(LN, NN)
eN = exact_flow(LN, NN)
for name, A, b in [("explicit Euler", [[F(0)]], [F(1)]),
                   ("explicit midpoint", [[F(0), F(0)], [F(1, 2), F(0)]], [F(0), F(1)]),
                   ("Heun (RK2, b=(1/2,1/2))", [[F(0), F(0)], [F(1), F(0)]], [F(1, 2), F(1, 2)])]:
    gm = rk_character(A, b, LN, NN)
    al = mult(mult(gm, eN, TRN), inverse(gm, LN, NN), TRN)
    bad = [(k, tree_str(v)) for (k, v) in relations(LN, NN, 1) if Dk(al, k, v) != 0]
    print("   conjugate g e g^-1 with g = %s: D^1 relations violated (|v|+1 <= %d): %d, first: %s; D^1_g([.]) = %s, D^1_g(.) = %s"
          % (name, NN, len(bad), bad[:1], Dk(gm, 1, t2), Dk(gm, 1, dot)))
# conjugating S_1 by an element of S_1 stays in S_1 (subgroup), by e: stays
x = random_S(1, N); y = random_S(3, N)
assert in_S(mult(mult(y, x, TR), inverse(y, L, N), TR), 1, N)[0]
print("   (conjugating an element of S_1 by an element of S_3 stays in S_1, as it must: ok)")
print("time %.1f s" % (time.time() - t0))
