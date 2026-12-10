"""Exact checks of the product formula, the subgroup S_n, its dimensions, and the counterexamples.
Run: python3 check_group.py [N]   (N = largest tree order, default 8)."""
import sys, random
from fractions import Fraction as Fr
from math import comb
from bdlib import *

N = int(sys.argv[1]) if len(sys.argv) > 1 else 8
rnd = random.Random(20261210)
print("tree counts", [len(trees(n)) for n in range(1, N + 1)])


def E(chi, j, v):                       # coefficient of x^j/j! in E_chi(v; x)
    return 0 if j == 0 else defect(chi, j, v)


def egf_shift(T, f, k):                 # coefficient of x^k/k! in e^{T x} * sum_j f(j) x^j/j!
    return sum(comb(k, j) * T ** (k - j) * f(j) for j in range(k + 1))


def formula_rhs(chi, psi, k, v):
    T1 = chi[LEAF]
    Ipsi = lambda m: psi_int(psi, m)
    def f(j):
        val = chi[v] * Ipsi(j)
        for R, P in cuts(v):
            val += fval(chi, P) * E(psi, j, R)
        return val
    return E(chi, k, v) + egf_shift(T1, f, k)


def psi_int(psi, m):                    # coefficient of x^m/m! in int_0^x E_psi(.; s) ds
    return 0 if m <= 1 else defect(psi, m - 1, LEAF)


# 1. product convention against tableau composition (exact, small explicit tableaux)
def rand_tab(s):
    A = [[Fr(rnd.randint(-5, 5), rnd.randint(1, 4)) for j in range(s)] for i in range(s)]
    b = [Fr(rnd.randint(-5, 5), rnd.randint(1, 4)) for i in range(s)]
    return A, b
A1, b1 = rand_tab(2); A2, b2 = rand_tab(3)
A = [A1[i] + [Fr(0)] * 3 for i in range(2)] + [b1 + A2[i] for i in range(3)]
Nc = min(N, 6)
lhs = rk_char(A, b1 + b2, Nc)
rhs = prod(rk_char(A1, b1, Nc), rk_char(A2, b2, Nc), Nc)
print("1. composition tableau == cut product, orders <=", Nc, ":", all(lhs[t] == rhs[t] for t in lhs))

# 2. product formula on random characters (not in S_n), all relations of order <= N, k up to N-1
ok = True; cnt = 0
for trial in range(2):
    chi = random_char(N, Fr(rnd.randint(-5, 5), 3), rnd)
    psi = random_char(N, Fr(rnd.randint(-5, 5), 2), rnd)
    cp = prod(chi, psi, N)
    for k, v in relations(N, N):
        cnt += 1
        if E(cp, k, v) != formula_rhs(chi, psi, k, v):
            ok = False
print("2. product formula exact on random characters:", ok, "(", cnt, "relations )")

# 3. S_n closed under product and inverse; e_T and the identity in S_n
for n in range(1, 6):
    chi = random_S(n, N, Fr(2, 3), rnd); psi = random_S(n, N, Fr(-5, 4), rnd)
    R = relations(n, N)
    a = all(defect(chi, k, v) == 0 for k, v in R) and all(defect(psi, k, v) == 0 for k, v in R)
    cp = prod(chi, psi, N); ci = inverse(chi, N)
    ii = prod(chi, ci, N)
    b_ = all(defect(cp, k, v) == 0 for k, v in R)
    c_ = all(defect(ci, k, v) == 0 for k, v in R) and all(ii[t] == 0 for t in ii)
    e = exact_flow(Fr(7, 3), N)
    d_ = all(defect(e, k, v) == 0 for k, v in relations(N, N))
    one = identity(N)
    f_ = all(defect(one, k, v) == 0 for k, v in R)
    print(f"3. n={n}: random chi,psi in S_n {a}; chi*psi in S_n {b_}; chi^-1 in S_n {c_}; e_T in S_inf {d_}; 1 in S_n {f_}")

# 4. dimensions: number of relations at order M, rank of their top-order linear part, s_M
print("4. s_M = T_M - #relations(order M) (rank of top-order part checked exactly for M <= %d)" % min(N, 9))
for n in range(1, 7):
    row = []
    for M in range(2, 11):
        rels = [(k, v) for k in range(1, n + 1) for v in trees(M - k)] if M - 1 >= 1 else []
        rels = [(k, v) for (k, v) in rels if order(v) + k == M]
        piv = {}
        for t in trees(M):
            p = pivot_of(t, n)
            if p is not None:
                piv[p] = t
        assert set(piv) == set(rels), (n, M)       # pivot map is a bijection onto the relations
        if M <= min(N, 9):
            idx = {t: i for i, t in enumerate(trees(M))}
            L = []
            for k, v in rels:
                r = [Fr(0)] * len(idx)
                r[idx[bracket_leaves(v, k - 1)]] += k
                r[idx[graft_leaves(v, k)]] += 1
                L.append(r)
            assert rank(L) == len(rels), (n, M)
        row.append(len(trees(M)) - len(rels))
    print(f"   n={n}: s_2..s_10 =", row)

# 5. Counterexample: relations D^k(v) only for |v| >= 2 (B dropped) are not closed
psi = {LEAF: Fr(0), (LEAF,): Fr(1), ((LEAF,),): Fr(0), (LEAF, LEAF): Fr(0)}
e3 = exact_flow(1, 3)
cp = prod(e3, psi, 3); pi = inverse(psi, 3)
print("5. psi: psi(.)=0, psi([.])=1, psi([[.]])=psi([.,.])=0. D^1_psi([.]) =", defect(psi, 1, (LEAF,)),
      "; D^1_psi(.) (=B(2) defect) =", defect(psi, 1, LEAF))
print("   e*psi: D^1([.]) =", defect(cp, 1, (LEAF,)), "; psi^-1: D^1([.]) =", defect(pi, 1, (LEAF,)),
      "; values e*psi:", {str(t): str(cp[t]) for t in cp})
phi = {LEAF: Fr(1), (LEAF,): Fr(0), ((LEAF,),): Fr(0), (LEAF, LEAF): Fr(0)}
pin = inverse(phi, 3)
print("   phi: phi(.)=1, phi([.])=0, order 3: 0.  D^1_phi([.]) =", defect(phi, 1, (LEAF,)), "; B(2) defect",
      defect(phi, 1, LEAF), "; phi^-1 values", {str(t): str(pin[t]) for t in pin}, "; D^1_{phi^-1}([.]) =",
      defect(pin, 1, (LEAF,)))

# 6. S_1 (= Butcher 2016 Def. 387F with xi = 1) is not normal: g e g^-1 for generic g
for n in (1, 2):
    g = random_char(N, Fr(1, 2), rnd)
    conj = prod(prod(g, exact_flow(1, N), N), inverse(g, N), N)
    R = relations(n, N)
    bad = sum(1 for k, v in R if defect(conj, k, v) != 0)
    print(f"6. n={n}: g e g^-1 violates {bad} of {len(R)} relations through order {N}")
g = {LEAF: Fr(0), (LEAF,): Fr(1), ((LEAF,),): Fr(0), (LEAF, LEAF): Fr(0)}
conj = prod(prod(g, exact_flow(1, 3), 3), inverse(g, 3), 3)
print("   explicit: g(.)=0, g([.])=1, g(order 3)=0: alpha = g e g^-1 has alpha([.]) =", conj[(LEAF,)],
      ", D^1_alpha([.]) =", defect(conj, 1, (LEAF,)))
