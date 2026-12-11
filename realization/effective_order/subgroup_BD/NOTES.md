# The simplifying assumptions D(1..n) define subgroups S_n of the Butcher group (2026-12-10)

Research agent, 2026-12-10. Not yet checked by a second agent when written (corrected 2026-12-11: checked twice, `../../checks/subgroup_BD_a/` and `../../checks/subgroup_BD_b/`; FINDINGS 172, commit 9cbd084).
Labels: [P] hand proof given here; [X] exact rational computation; [N] floating-point computation;
[Q] quoted; [H] heuristic. Scripts in this folder (independent code; nothing imported from `../` or
`../../checks/`): `bdlib.py` (trees, product, relations), `check_group.py`, `check_tableau.py`,
`check_effective.py`; logs `*.log`. Each runs in a few seconds on the laptop.

## 0. Summary

For n >= 1 let S_n be the set of characters chi (chi(empty) = 1, chi(.) = T arbitrary) with

    D^k_chi(v) := k chi([v, .^(k-1)]) + chi(v o .^k) - chi(.)^k chi(v) = 0     for all trees v, 1 <= k <= n.

1. **Tableaux** [P]. A tableau with c = A1, T = sum(b) and D(1..n) has its character in S_n. The case
   v = . of D^k is B(k+1): S_n implies B(2..n+1), and at tableau level D(k) with c = A1 implies B(k+1).
   **So B(n) is redundant**, both for tableaux and for characters. Conversely, D(1..n) tableau-wise follows
   from alpha in S_n if the stage vectors Phi(v) span K^s (as in NOTES Section 2). The D(1..n) tableaux are
   dense in S_n through order 7 for n <= 4 [N; reproduced exactly modulo a prime by both checkers, so [M]] (Jacobian rank = dim S_n), so S_n has no superfluous relation
   at those orders.
2. **Product formula** (Lemma 2) [P]: with E_chi(v; x) = sum_k D^k_chi(v) x^k/k!,
   E_{chi psi}(v; x) = E_chi(v; x) + e^{chi(.) x} [ chi(v) int_0^x E_psi(.; s) ds + sum_R chi(v \ R) E_psi(R; x) ],
   R over the nonempty root-keeping subtrees of v. For k = 1 this is Lemma 1 of `../NOTES.md`.
3. **Theorem 3** [P; **known**: Butcher 1972, Section 7, (7.23) and Theorem 7.17, see below]: S_n is a subgroup of the Butcher group G for every n >= 1 (also S_inf = intersection),
   and the relations of order <= N define a subgroup of the truncated group G_N. The exact flows e_T lie in
   every S_n.
   **Credit (added after the two checks, 2026-12-10).** Butcher (1972), J. C. Butcher, An algebraic theory of integration methods, Math. Comp. 26 (1972) 79-106 (`literature/`), Section 7,
   defines L^m by (7.23), which is D^k = 0 for k <= m-1; so S_n = L^(n+1). His Theorem 7.17 proves that it is a
   (homogeneous) subgroup containing the exact flow, and its proof contains the product formula of Lemma 2
   coefficient by coefficient; his remark L^m in L_m is B-in-D (the case v = .). So Theorem 3, Lemma 2 in
   coefficient form, Proposition 1(b) at character level and Proposition 1(d) are known. Not found in that paper
   (both checkers): Proposition 4 and its corollary, Section 6, Theorems 5 and 6, the density result, the
   generating-function form of Lemma 2 and the non-normality example. The author had not read the 1972 paper.
4. **Structure** (Proposition 4) [P]: at each order M the relations are independent and can be solved
   for one "pivot" tree each; S_n through order N is isomorphic to an affine space of dimension 1 + s_2 + ... + s_N (the graph of a polynomial
   map over the free coordinates; not itself a linear-affine set, since chi([.]) = chi(.)^2/2),
   s_M = T_M - (T_{M-1} + ... + T_{M-min(n,M-1)}). Every chi in S_n equals e_{chi(.)} on trees of order
   <= min(n+1, 4), and this is sharp. (The supervisor's "order min(n, 4)" should be min(n+1, 4), because
   D(n) gives B(n+1).)
5. **"Dropping B"** [P, X]: since B is the case v = . of D, it cannot be dropped from S_n. If one keeps
   only the relations with |v| >= 2, the set is not closed under products or inverses (explicit
   characters in Section 6).
6. **Effective order** (Theorem 5) [P]: if alpha(.) = 1, beta(.) = 0 and alpha beta = beta e through
   order p, then alpha satisfies the S_n relations of order <= p iff beta satisfies those of order
   <= p-1. **Count** (Theorem 6) [P]: inside S_n, effective order p is 1 + s_p conditions (p >= 2). This
   also closes the gap that the checker found in the count of `../NOTES.md` (the case n = 1).
7. S_n is **not normal** in G [P, X]. Butcher's book (2016, Theorem 387G, p. 315) states that its
   D(xi) subgroup is normal; for xi = 1 that subgroup equals S_1. Both checkers showed that 387G is false for
   **every** xi >= 1, and Theorem 387E (C(xi) normal) for every xi >= 2 (Section 8). Butcher (1972), which the
   book cites, claims only that these sets are subgroups; its only normal subgroups are K_n (Theorem 7.5).

## 1. Conventions

Trees as in `../NOTES.md`: . is the one-vertex tree, [t_1, ..., t_m] a root with children t_i,
u o w = u with w grafted at its root, |t| = number of vertices, T_M = number of trees of order M
(1, 1, 2, 4, 9, 20, 48, 115, 286, 719). Write v o .^k for v with k new leaves at the root and
[v, .^(k-1)] for a new root with children v and k-1 leaves; b_k := [.^k] (bushy tree with k leaves,
order k+1), b_0 = . . A character is chi: trees -> K with chi(empty) = 1, extended multiplicatively to
forests. Product ("chi first, then psi"):

    (chi psi)(t) = chi(t) + sum_R chi(t \ R) psi(R),

R over the nonempty root-keeping vertex subsets of t (each counted once; t \ R is the forest of cut-off
subtrees). Checked against tableau composition [X] (`check_group.py`, item 1). An RK method (A, b) has
alpha(t) = b^T Phi(t), with Phi(.) = 1 (vector of ones) and Phi([t_1..t_m]) = prod_i A Phi(t_i)
(componentwise). Exact flow over time T: e_T(t) = T^|t|/gamma(t).

The **order** of the relation (k, v) is |v| + k: it involves chi on trees of order |v| + k and the
lower-order term chi(.)^k chi(v). Generating function (formal in x):

    E_chi(v; x) := sum_{k>=1} D^k_chi(v) x^k/k! = x F_chi(v; x) + G_chi(v; x) - e^{chi(.) x} chi(v),
    F_chi(v; x) := sum_{j>=0} chi([v, .^j]) x^j/j!,    G_chi(v; x) := sum_{j>=0} chi(v o .^j) x^j/j!.

(The x^0 coefficient of the right side is chi(v) - chi(v) = 0; the x^k/k! coefficient is
k chi([v, .^(k-1)]) + chi(v o .^k) - chi(.)^k chi(v).) Thus chi in S_n iff E_chi(v; x) = O(x^(n+1)) for
all trees v. Set D^0 := 0.

## 2. Tableaux

**Proposition 1 [P].** Let T = sum(b), c = A1.
(a) D(k), i.e. sum_i b_i c_i^(k-1) a_ij = b_j (T^k - c_j^k)/k for all j, implies D^k_alpha(v) = 0 for
all trees v. Proof: multiply by Phi_j(v) and sum over j. The left side is b^T C^(k-1) A Phi(v) =
alpha([v, .^(k-1)]) (the root has the children v and k-1 leaves, c = A Phi(.)); the right side is
(T^k alpha(v) - b^T C^k Phi(v))/k = (T^k alpha(v) - alpha(v o .^k))/k.
(b) D^k_chi(.) = (k+1) chi(b_k) - chi(.)^(k+1), the B(k+1) defect. For tableaux: summing D(k) over j
gives b^T c^k = (T^(k+1) - b^T c^k)/k, i.e. B(k+1). Hence D(1..n) implies B(1..n+1) (B(1) is the
definition of T), and the hypothesis B(n) in the supervisor's formulation is redundant.
(c) Conversely, if alpha in S_n and the vectors Phi(v) span K^s, then D(1..n) holds: the vector
d_k^T = b^T C^(k-1) A - b^T (T^k I - C^k)/k is orthogonal to every Phi(v). Without the span hypothesis
this fails (duplicated stages), as the checker noted for n = 1.
(d) e_T is in S_inf [P]: with m = |v|, gamma([v, .^(k-1)]) = (m+k) gamma(v) and
gamma(v o .^k) = (m+k) gamma(v)/m, so D^k_{e_T}(v) = T^(m+k) [k/((m+k)gamma(v)) + m/((m+k)gamma(v))
- 1/gamma(v)] = 0.

Are the relations of S_n *all* the relations satisfied by D(1..n) tableaux? [N] (`check_tableau.py`):
at a random point of {(A, b): D(1..n), c = A1} with s = 11, the derivative of the map
(A, b) -> (alpha(t))_{|t| <= 7} restricted to the tangent space of that set has rank 48, 31, 23, 19 for
n = 1, 2, 3, 4, equal to dim S_n through order 7 (Proposition 4), with a gap of 10^-3 to 10^-13 in the
singular values. Since S_n through order N is isomorphic to an affine space (Proposition 4), it is irreducible, and
an image of full dimension is Zariski-dense: no further polynomial relation holds on all D(1..n)
tableaux, for these n and orders.

**Tableau-level closure (supervisor's derivation) [P, X].** With A = [[A1, 0], [1 b1^T, A2]],
b = (b1, b2), c = (c1, T1 + c2), T = T1 + T2: for a column j of the second block, expanding
(T1 + c2)^(k-1) and using D(m+1) of the second factor and C(k-1, m)/(m+1) = C(k, m+1)/k gives
b2_j [((T1+T2)^k - T1^k) - ((T1+c2_j)^k - T1^k)]/k, as required. For a column of the first block one
also needs sum_i b2_i (T1 + c2_i)^(k-1) = ((T1+T2)^k - T1^k)/k, which is B(1..k) of the second factor,
supplied by D(1..k-1) (part (b)). The inverse (A - 1 b^T, -b) (nodes c - T, step -T) works the same way:
sum_i b_i (c_i - T)^(k-1) a_ij = -b_j (c_j - T)^k/k and sum_i b_i (c_i - T)^(k-1) = -(-T)^k/k give
D(k). So the supervisor's derivation is correct, except that B(n) need not be assumed. Checked exactly
on random implicit tableaux with D(1..n), n = 1, 2, 3 (composition and inverse satisfy D(1..n), their
characters equal the product and the inverse, D(n+1) fails, B(n+1) holds) [X].

## 3. The product formula

**Lemma 2 [P].** For all characters chi, psi and trees v, with T1 = chi(.),

    E_{chi psi}(v; x) = E_chi(v; x) + e^{T1 x} [ chi(v) I_psi(x) + sum_R chi(v \ R) E_psi(R; x) ],
    I_psi(x) := int_0^x E_psi(.; s) ds = sum_{m>=2} D^(m-1)_psi(.) x^m/m!
              = sum_{m>=1} (m psi(b_(m-1)) - psi(.)^m) x^m/m!   (the B(m) defects of psi),

R over the nonempty root-keeping subtrees of v (R = v included, with chi(empty forest) = 1).
Coefficientwise, for k >= 1:

    D^k_{chi psi}(v) = D^k_chi(v) + sum_{j=0}^{k} C(k, j) T1^(k-j) [ chi(v) I^j_psi + sum_R chi(v \ R) D^j_psi(R) ],   (PF)

with I^j_psi = D^(j-1)_psi(.) for j >= 2 and I^0 = I^1 = 0.

*Proof.* Let T2 = psi(.). Expand the products by root-keeping subsets.
(i) Trees v o .^j: the vertex set is V(v) plus j new leaves. A nonempty root-keeping subset is R' plus
a set S of new leaves, R' a nonempty root-keeping subset of v; the forest is (v \ R') plus the j - |S|
leaves not in S. With R empty we get chi(v o .^j). So
(chi psi)(v o .^j) = chi(v o .^j) + sum_{R'} chi(v \ R') sum_i C(j, i) T1^(j-i) psi(R' o .^i), i.e.
G_{chi psi}(v; x) = G_chi(v; x) + e^{T1 x} sum_{R'} chi(v \ R') G_psi(R'; x).
(ii) Trees [v, .^j]: a nonempty root-keeping subset contains the new root, i of the j leaves, and a
root-keeping subset R' of v that may be empty (then the edge to v is cut and v is in the forest; the
trunk is b_i). So
F_{chi psi}(v; x) = F_chi(v; x) + e^{T1 x} [chi(v) G_psi(.; x) + sum_{R' nonempty} chi(v \ R') F_psi(R'; x)].
(iii) (chi psi)(v) = chi(v) + sum_{R'} chi(v \ R') psi(R') and (chi psi)(.) = T1 + T2.
Combine: x F + G - e^{(T1+T2)x} (chi psi)(v) equals

    [x F_chi + G_chi] + e^{T1 x} [ x chi(v) G_psi(.; x) + sum_{R'} chi(v \ R') (x F_psi(R') + G_psi(R')) ]
      - e^{T1 x} e^{T2 x} [ chi(v) + sum_{R'} chi(v \ R') psi(R') ].

Insert x F_chi + G_chi = E_chi(v) + e^{T1 x} chi(v) and x F_psi(R') + G_psi(R') = E_psi(R') +
e^{T2 x} psi(R'). The psi(R') terms cancel, leaving
E_chi(v) + e^{T1 x} chi(v) [1 + x G_psi(.; x) - e^{T2 x}] + e^{T1 x} sum_{R'} chi(v \ R') E_psi(R').
Finally 1 + x G_psi(.; x) - e^{T2 x} = sum_{m>=1} (m psi(b_(m-1)) - T2^m) x^m/m!, and
E_psi(.; x) = sum_{j>=1} ((j+1) psi(b_j) - T2^(j+1)) x^j/j! (from the definition with v = ., since
[., .^(j-1)] = . o .^j = b_j), whose integral is the same series (the m = 1 term is psi(.) - T2 = 0). QED

Checked exactly on random rational characters (not in S_n) for all relations of order <= 9 (708
relations) [X] (`check_group9.log`, item 2).

## 4. S_n is a subgroup

**Theorem 3 [P].** For every n >= 1 (and n = inf), S_n is a subgroup of G. For every N, the characters
truncated at order N that satisfy the relations of order <= N form a subgroup of G_N.

*Proof.* Identity: 1(.) = 0 and 1(t) = 0 for all trees, so every D^k_1(v) = 0. Products: in (PF) every
term on the right is chi(...) times a relation D^j_psi(R) (j <= k <= n, order |R| + j <= |v| + k), a
relation I^j_psi = D^(j-1)_psi(.) (j - 1 < k <= n, order j <= k < |v| + k), or D^k_chi(v). All vanish for
chi, psi in S_n (in the truncated case, all have order <= |v| + k <= N). Inverses: apply (PF) to
chi chi^{-1} = 1:

    0 = D^k_chi(v) + D^k_{chi^-1}(v) + (terms D^j_{chi^-1}(R) and I^j_{chi^-1} of order < |v| + k),

where D^k_{chi^-1}(v) is the term j = k, R = v (coefficient 1) and all other terms have j < k or |R| < |v|
or order j <= k < |v| + k. Induction on the order gives D^k_{chi^-1}(v) = 0. QED

Checked [X] (`check_group.log`, `check_group9.log`, item 3): random exact elements of S_n, n = 1..5,
through orders 8 and 9; products and inverses stay in S_n; e_T in S_inf.

## 5. Structure and dimension

**Proposition 4 [P].** Fix n and the values of chi on trees of order < M (satisfying the relations of
order < M). The relations of order M are the r_M = sum_{k=1}^{min(n, M-1)} T_{M-k} relations (k, v),
|v| = M - k. Their solutions (values on order-M trees) form an affine space of dimension
s_M = T_M - r_M, and the linear part L_M (x -> (k x([v, .^(k-1)]) + x(v o .^k))_{(k,v)}) has full row
rank r_M.

*Proof.* Assign to (k, v) its pivot P(k, v) = [v, .^(k-1)]. P is injective: if v != ., P(k, v) has exactly
one non-leaf child v and k-1 root leaves, which determine (k, v); if v = ., P(k, .) = b_k is bushy, and
bushy trees are not of the first kind. Let rl(t) be the number of leaf children of the root. For v != .,
the other tree in relation (k, v) is v o .^k with rl = rl(v) + k > k - 1 = rl(P(k, v)); for v = . the
relation is (k+1) chi(b_k) = chi(.)^(k+1) and involves only its pivot. Go through the order-M trees by
decreasing rl: give the non-pivot trees arbitrary values, and set
chi(P(k, v)) = (chi(.)^k chi(v) - chi(v o .^k))/k, whose right side involves a tree already assigned
(more root leaves) and a lower-order value. Every relation is satisfied by its pivot step, and every
solution arises this way. So the solution set is parametrized by the T_M - r_M non-pivot values. The
same ordering shows that the rows of L_M are independent: in a vanishing combination, take a relation
with nonzero coefficient whose pivot has the least rl; its pivot column receives no contribution from the
other rows (their pivots are different trees, and their second trees have rl larger than their own
pivot's rl, hence larger than this minimum). QED

So S_n through order N is isomorphic to an affine space of dimension 1 + s_2 + ... + s_N (the 1 is chi(.)), with an
explicit polynomial parametrization (`bdlib.random_S`). Values of s_M [X, rank of L_M also checked by
exact elimination for M <= 9]:

| n | s_2 | s_3 | s_4 | s_5 | s_6 | s_7 | s_8 | s_9 | s_10 |
|---|---|---|---|---|---|---|---|---|---|
| 1 | 0 | 1 | 2 | 5 | 11 | 28 | 67 | 171 | 433 |
| 2 | 0 | 0 | 1 | 3 | 7 | 19 | 47 | 123 | 318 |
| 3 | 0 | 0 | 0 | 2 | 5 | 15 | 38 | 103 | 270 |
| 4 | 0 | 0 | 0 | 1 | 4 | 13 | 34 | 94 | 250 |
| 5 | 0 | 0 | 0 | 1 | 3 | 12 | 32 | 90 | 241 |
| 6 | 0 | 0 | 0 | 1 | 3 | 11 | 31 | 88 | 237 |

(n = 1: s_M = T_M - T_{M-1}, the h_M of `../NOTES.md`.)

**Corollary (order) [P].** For M <= n+1, s_M = T_M - (T_1 + ... + T_{M-1}), which is 0 for M = 2, 3, 4
and 1 for M = 5. Since e_{chi(.)} lies in S_n, every chi in S_n equals e_{chi(.)} on all trees of order
<= min(n+1, 4); s_{min(n+1,4)+1} >= 1, so this is sharp. For n >= 4 the only free tree of order 5 is
[[.],[.]] (for n = 3 also the bushy tree b_4, whose relation B(5) = D^4(.) is not in S_3).

## 6. B cannot be dropped, but it is already in D

B(k+1) is the relation D^k(.) (Proposition 1(b)), so "D(1..n) without B" is not a different set. The
meaningful question is whether the relations with |v| >= 2 alone are closed. They are not [P, X]
(`check_group.log`, item 5):
- Product: chi = e (T = 1) and psi with psi(.) = 0, psi([.]) = 1, psi([[.]]) = psi([., .]) = 0. Both satisfy
  D^1(v) = 0 for |v| = 2 (the only relation of order 3 with |v| >= 2); psi violates B(2) (defect 2).
  e psi has values 1, 3/2, 7/3 ([., .]), 7/6 ([[.]]) and D^1_{e psi}([.]) = 7/6 + 7/3 - 3/2 = 2.
  By (PF) the defect is chi(v minus its root) times the B(2) defect of psi: here 1 x 2.
- Inverse: phi(.) = 1, phi([.]) = 0, phi = 0 on order 3 (B(2) defect -1). phi^{-1} has values -1, 1,
  -1 ([., .]), -1 ([[.]]), and D^1_{phi^-1}([.]) = -1 - 1 + 1 = -1.
These characters extend to all orders inside the set (the relations with |v| >= 2 are a subset of the
pivot relations, so Proposition 4 applies), so the failure is not an artifact of truncation. The same
examples work for every n.

## 7. Effective order inside S_n

Effective order p (Butcher 2016, Subsection 388 and Lemma 388A; the book writes beta alpha beta^{-1} in E(1 + H_p),
which is this relation with beta replaced by its inverse): alpha beta = beta e on trees of
order <= p, normalized to beta(.) = 0; alpha(.) = 1 (for e = e_1, order 1).

**Theorem 5 [P].** Let alpha(.) = 1, beta(.) = 0, alpha beta = beta e through order p >= 2. Then alpha
satisfies the S_n relations of order <= p iff beta satisfies the S_n relations of order <= p - 1.
(n = 1 is Theorem 3 of `../NOTES.md`.)

*Proof.* A relation of order m involves only values on trees of order <= m, so for |v| + k <= p the
relations of alpha beta and beta e coincide. By (PF) and e in S_inf (so D_e = 0, I_e = 0), and since
beta(.) = 0 kills the factor beta(.)^(k-j) unless j = k,
D^k_{beta e}(v) = D^k_beta(v). Hence, using alpha(.) = 1,

    D^k_alpha(v) + sum_{j=0}^{k} C(k, j) [ alpha(v) I^j_beta + sum_R alpha(v \ R) D^j_beta(R) ] = D^k_beta(v).

The term j = k, R = v on the left equals the right side. Every remaining term is a relation of beta of
order < |v| + k (j < k or |R| < |v|; I^j has order j <= k < |v| + k).
(<=) If beta satisfies its relations of order <= p - 1, all remaining terms vanish, so D^k_alpha(v) = 0
for |v| + k <= p.
(=>) Induction on N = 2, ..., p-1: assume beta satisfies its relations of order < N, and take
|v| + k = N + 1 <= p, k <= n. The surviving terms of order exactly N are:
  j = k-1, R = v: coefficient C(k, k-1) = k, term k D^(k-1)_beta(v);
  j = k, |R| = |v| - 1: then v \ R is a single leaf l of v (not the root), alpha(.) = 1: D^k_beta(v - l);
  I^k_beta = D^(k-1)_beta(.), order k = N, only when |v| = 1 (coefficient alpha(.) = 1).
So 0 = k D^(k-1)_beta(v) + sum_{leaves l} D^k_beta(v - l) [+ D^(k-1)_beta(.) if v = .]. Now induct on
k = 1, ..., min(n, N-1) (the relations of order N are (k, u) with |u| = N - k >= 1): with D^(k-1)_beta = 0
on order N (true for k = 1 since D^0 = 0), the equations for |v| = N + 1 - k >= 2 read
sum_{leaves l of v} D^k_beta(v - l) = 0. The leaf matrix (rows v of order m+1, columns u of order m,
entry = number of leaves l with v - l = u) has full column rank for m >= 1 (rows v = u o .: entry at u is
1 + rl(u) >= 1, other entries at trees (u - l') o . with l' a non-root leaf, whose root degree is larger;
order the u by decreasing root degree: triangular; the same argument as Butcher and Sanz-Serna 1996,
proof of Theorem 1 [Q], and `../NOTES.md` Theorem 3). So D^k_beta(u) = 0 for |u| = N - k. QED

**Theorem 6 (count) [P].** Restrict alpha to S_n with alpha(.) = 1. Then effective order p >= 2 is
equivalent to 1 + s_p conditions on alpha (alpha(.) = 1, and s_M - s_{M-1} conditions at each order
M = 3..p), and these are independent as functions on S_n.

*Proof.* By Theorem 5 we may take beta in S_n (any solution beta lies in S_n through order p-1; beta on
order p does not enter). Let V_M be the space of values on order-M trees and K_M = ker L_M (dim s_M).
At order M the residual is rho_M = alpha_M + Lambda beta_(M-1) + f, where alpha_M, beta_(M-1) are the
values at orders M and M-1, f depends only on lower orders (beta_M cancels:
it enters both products with coefficient 1), and
(Lambda y)(t) = sum_{leaves l of t} y(t - l) - [t = [u]] y(u)
(trunk of order M-1 with forest {.} in alpha beta; trunk = root with forest {u} in beta e).
(i) Lambda is injective on V_(M-1) for M >= 3: its rows t = u o . (|u| = M-1 >= 2, so t is not of the form
[u']) are rows of the leaf matrix, which has full column rank.
(ii) If alpha (orders <= M) and beta (orders <= M-1, extended to order M within S_n by Proposition 4)
satisfy the S_n relations and the conditions hold below order M, then alpha beta and beta e are in S_n
through order M (Theorem 3), have the same value 1 at . and the same values below order M; subtracting
their order-M relations gives L_M rho_M = 0. So rho_M is in K_M automatically.
(iii) Lambda K_(M-1) is contained in K_M: changing beta_(M-1) within its fiber (by y in K_(M-1)) does not
change the conditions below order M and changes rho_M by Lambda y; both residuals lie in K_M by (ii).
(iv) For fixed lower orders, alpha_M ranges over a coset of K_M and rho_M = alpha_M + (const in K_M
directions) + Lambda y. The conditions at order M (existence of y in K_(M-1) with rho_M = 0) say that
rho_M lies in Lambda K_(M-1), a subspace of K_M of dimension s_(M-1) (by (i)); that is s_M - s_(M-1)
independent affine conditions on alpha_M, and then y is unique. At M = 2, beta(.) = 0 and
rho([.]) = alpha([.]) - 1/2 = 0 in S_n (B(2)). Total: 1 + sum_{M=3}^{p} (s_M - s_(M-1)) = 1 + s_p
(s_2 = 0). QED

Step (iii) is the step the checker found missing in `../NOTES.md` (n = 1, "L_n maps h_(n-1) into the
kernel of the defect functionals"); it is now proved for all n and all orders.

Number of effective-order conditions inside S_n, 1 + s_p [P] (n = 1 column agrees with `../NOTES.md`;
general B-series: T_p + 1, Butcher and Sanz-Serna 1996, Corollary 1 [Q]):

| p | T_p + 1 | n = 1 | n = 2 | n = 3 | n = 4 | n = 5 | n = 6 |
|---|---|---|---|---|---|---|---|
| 3 | 3 | 2 | 1 | 1 | 1 | 1 | 1 |
| 4 | 5 | 3 | 2 | 1 | 1 | 1 | 1 |
| 5 | 10 | 6 | 4 | 3 | 2 | 2 | 2 |
| 6 | 21 | 12 | 8 | 6 | 5 | 4 | 4 |
| 7 | 49 | 29 | 20 | 16 | 14 | 13 | 12 |
| 8 | 116 | 68 | 48 | 39 | 35 | 33 | 32 |
| 9 | 287 | 172 | 124 | 104 | 95 | 91 | 89 |
| 10 | 720 | 434 | 319 | 271 | 251 | 242 | 238 |

Checks [X] (`check_effective.log`, p = 8, n = 1..4): (a) beta in S_n gives alpha = beta e beta^{-1} in
S_n; generic beta gives alpha violating all but a few relations (e.g. 84 of 85 for n = 1). (b) A
non-circular test of Theorems 5 and 6: at each order M, with alpha in S_n and beta *unconstrained*, the
order-M conditions are linear in (free values of alpha_M, beta_(M-1)); the number of conditions on alpha
(rank [J_alpha J_beta] - rank J_beta) is [0, 1, 1, 3, 6, 17, 39], [0, 0, 1, 2, 4, 12, 28],
[0, 0, 0, 2, 3, 10, 23], [0, 0, 0, 1, 3, 9, 21] for n = 1..4 and M = 2..8, equal to s_M - s_(M-1); and the
beta solved without constraint satisfies the S_n relations through order 7 in every case.

The count is for characters. The tableau map is dominant onto S_n at the orders tested (Section 2, [N]),
so for large enough s the conditions are also generically independent as functions of the tableau; for a
given s (e.g. explicit methods) this is not claimed.

## 8. S_n is not normal; Butcher's D(xi) subgroups

[P, X] Take g(.) = 0, g([.]) = 1, g = 0 on order 3. Then alpha = g e g^{-1} has alpha(.) = 1,
alpha([.]) = 1/2, alpha([[.]]) = 1/6, alpha([., .]) = -5/3 (by hand from the cut formula; the script
gives D^1_alpha([.]) = -2), so D^1_alpha([.]) = 1/6 - 5/3 - 1/2 = -2 != 0 although e is in S_n. So no S_n is
normal (Theorem 5 gives the same for any beta outside S_n with beta(.) = 0; a general beta is e_theta times such a
one, and e_theta is in S_n).

Butcher (2016), Subsection 387 (pp. 314-315) [Q]: Definition 387F defines D(xi) as the set of alpha with
alpha(t o u) + alpha(u o t) = alpha(t) alpha(u) for |t| <= xi; Theorem 387G says "The set D(xi) is a
normal subgroup of G1", with the proof referred to Butcher (1972). G1 is the set of all functions on trees
(Subsection 383). For xi = 1 the relation (symmetric in t, u) with t = . is D^1, so Butcher's
D(1) = S_1 = H, and the subgroup part agrees with Theorem 3 (and NOTES Section 2), but the normality
claim contradicts the example above. **Both checkers (2026-12-10):** 387G is false for every xi >= 1, since e is in
every D(xi) (Theorem 387H), D(xi) is contained in D(1), and g e g^{-1} above is not in D(1); a second example is
g = explicit Euler (D^1([.]) = 1), and with RK4 in S_1 the 6-stage tableau Euler, RK4, inverse of Euler violates 16
D^1 relations [X, `../../checks/subgroup_BD_a/`]. The same conjugate violates C(2), so Theorem 387E is false for
every xi >= 2. Butcher (1972), doi:10.1090/S0025-5718-1972-0305608-0, Section 7, proves only that the B-, C- and
D-type sets are subgroups (Theorems 7.16, 7.17); its normal subgroups are the K_n (Theorem 7.5). For xi >= 2 Butcher's D(xi) is a different set from S_xi: a
tableau with c = A1, D(1), D(2) (character in S_2, C(2) false) violates the relation of Definition 387F with
t = [.] for 3 of the 4 trees u of order <= 3 [X] (`check_tableau.log`; "7" corrected after the checks); his D(xi)
uses all trees t of order <= xi. Tableau C(xi) and D(xi) together imply Butcher's D(xi) [P, checker a]; that the
C-type assumptions are needed is not shown [H]. Random tests are consistent with Butcher's D(2) and D(3) being
subgroups; neither source proves it [H].

## 9. Literature [Q]

- Butcher and Sanz-Serna (1996), Appl. Numer. Math. 22, 103-111 (`literature/s0168-9274%2896%2900028-1.pdf`):
  Theorem 1 and Corollary 1 (pp. 108-109) count T_p + 1 effective-order conditions for B-series methods;
  the triangular leaf-removal argument is in the proof of Theorem 1. Section 4 (pp. 110-111) remarks,
  without proof, that inside the symplectic subgroup the count is one more than the number of
  nonsuperfluous free trees of order p: the same kind of statement as Theorem 6, for another subgroup.
  Simplifying assumptions and the D-subgroups are not mentioned.
- Butcher (2016), Subsection 387 (pp. 314-315): subgroups 1 + H_p, C(xi) (Definition 387D, Theorem 387E)
  and D(xi) (Definition 387F, Theorem 387G), E(theta) in C(xi) and D(xi) (Theorem 387H). Subsection 388
  (pp. 316-319): Lemma 388A (beta(.) = 0); "Deriving an effective order five method using simplifying
  assumptions" (pp. 318-319) imposes C(2) and D(1) on the method and the matching relations on beta
  ("we now need to assume beta3 = 0 and beta5 + beta7 = 0"), an instance of Theorem 5 at p = 5.
- Butcher (1972), J. C. Butcher, An algebraic theory of integration methods, Math. Comp. 26 (1972) 79-106, Section 7 (read by both checkers): L^m of (7.23) equals S_(m-1); Theorem 7.17 (subgroup, exact
  solution in it) is Theorem 3, with the product formula of Lemma 2 in coefficient form in its proof. Normal
  subgroups there: only K_n (Theorem 7.5).
- Not found in these sources: Proposition 4, Section 6, Theorems 5 and 6, the density result, the generating-
  function form of Lemma 2, the non-normality example. Also searched: the word "subgroup" in Hairer-Norsett-Wanner
  I and II (no hits).

## 10. What remains open

- The converse "alpha in S_n implies tableau D(1..n)" needs the span hypothesis (Proposition 1(c)).
- Density of D(1..n) tableaux in S_n is shown for N <= 7, n <= 4 only ([N], reproduced exactly modulo a prime by
  both checkers); no proof for all orders.
- Independence of the 1 + s_p conditions as functions of the tableau entries for a fixed number of stages
  (explicit methods in particular) is not addressed.
- Butcher (2016) Theorems 387G (all xi) and 387E (xi >= 2) are false (Section 8). Whether Butcher's D(xi) for
  xi >= 2 is a subgroup (random tests say yes) is not proved; it differs from S_xi and neither contains the other.
