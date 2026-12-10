# Independent check (checker b) of `realization/effective_order/subgroup_BD/NOTES.md`

Checker b, 2026-12-10. Method: read only Sections 0, 1 and the theorem statements first; proved or
disproved each statement and tested it with my own code (exact rationals, Python `fractions`) before
reading the author's proofs or scripts. Did not read `realization/checks/subgroup_BD_a/`.
Labels: [P] proved here, [M] exact computation (here: exact rational arithmetic, no prime reduction),
[N] numerical, [Q] quoted or paraphrased from a source, [H] hypothesis.

Files (all in this folder): `bdb.py` (own library: trees, product, inverse, relations, exact linear
algebra, dual numbers), `calibrate.py`/`.log`, `check_main.py`/`.log`, further scripts listed below.
Everything runs in a few seconds on the laptop.

## 1. Conventions (checked against Butcher 2016)

Notation used here: a tree is written [t_1, ..., t_m] (root with children t_i), . is the one-vertex tree,
|t| its number of vertices, T_M the number of trees with M vertices. u o w is u with w grafted at its
root. A character chi is a map from trees to Q (chi(empty) = 1, extended multiplicatively to forests).

- Product [Q, paraphrase]: Butcher (2016), Definition 383A with formula (383d)/(383e), is
  (alpha beta)(t) = alpha(t) + sum_{u <= t} alpha(t \ u) beta(u), u over the nonempty root-keeping
  subtrees (as vertex subsets, so with multiplicity), alpha applied multiplicatively to the cut forest.
  This is the product of the notes (Section 1). Theorem 384A of the book: the composite method
  "first m, then m-hat" has weights Phi Phi-hat, so the left factor acts first, as the notes say.
- Butcher product [Q, paraphrase]: in Subsection 383 (tau o tau) o tau is the bushy tree [., .], so
  t o u grafts u onto the root of t. Same as the notes' "u o w".
- Calibration [M] (`calibrate.log`): tree counts 1, 1, 2, 4, 9, 20, 48, 115; my product reproduces
  Table 383(I) (trees t3, t4, t6, t7, t8) and my inverse Table 383(II) (t5..t8) on random characters;
  associativity, left = right inverse, and "weights of (method 1 then method 2) = alpha_1 alpha_2" for
  random explicit tableaux, all to order 8; RK4 has order exactly 4, satisfies every D^1 relation
  through order 8 and violates 13 D^2 relations; e_T satisfies all relations of order <= 8 for three
  values of T.

The notes' conventions agree with the book. Definition of the relations (notes, Section 0):
D^k_chi(v) = k chi([v, .^(k-1)]) + chi(v o .^k) - chi(.)^k chi(v); the order of (k, v) is |v| + k.

## 2. Statements: my own proofs and tests (written before reading the author's proofs)

### Lemma 2 (product formula) -- correct [P, M]

Proof (mine). Write T1 = chi(.), T2 = psi(.). Root-keeping subtrees of [v, .^(k-1)]: the root, any
subset of i of the k-1 leaves, and either nothing of v (v cut off) or a root-keeping subtree R of v.
So (chi psi)([v, .^(k-1)]) = chi([v, .^(k-1)]) + sum_i C(k-1, i) T1^(k-1-i) g_i with
g_i = chi(v) psi(b_i) + sum_R chi(v \ R) psi([R, .^i]). Likewise
(chi psi)(v o .^k) = chi(v o .^k) + sum_i C(k, i) T1^(k-i) h_i, h_i = sum_R chi(v \ R) psi(R o .^i).
In exponential generating functions (EGFs) in x, a binomial convolution with T1^(.) is multiplication
by e^(T1 x), and k a_(k-1) becomes x times the EGF of a. Subtracting e^((T1+T2) x) (chi psi)(v) and
collecting terms gives E_chi(v; x) + e^(T1 x) [chi(v) (1 - e^(T2 x) + x Psi_b(x)) + sum_R chi(v \ R)
E_psi(R; x)], Psi_b(x) = sum_i psi(b_i) x^i/i!. The bracket multiplying chi(v) is
sum_(m>=1) (m psi(b_(m-1)) - T2^m) x^m/m! = I_psi(x), whose x^m/m! coefficient is the B(m) defect
D^(m-1)_psi(.) (zero for m = 1). The coefficient form (PF) follows. The k = 0 coefficient vanishes on
both sides. QED.

Test [M] (`check_main.log`, item 1): (PF) holds as an exact identity for all 462 pairs (k, v) with
|v| + k <= 8, for three pairs of random unconstrained characters (chi(.) != 0, psi(.) != 0).

### Theorem 3 (S_n is a subgroup; truncated version; e_T in S_inf) -- correct [P, M], but not new

Proof (mine). Identity: all D^k_1(v) = 0. Products: if chi, psi are in S_n then in (PF) every term
D^j_psi(R) (j <= k <= n), I^j_psi = D^(j-1)_psi(.) and D^k_chi(v) vanishes. Inverses: let psi = chi^(-1)
and induct on the order m = |v| + k of the relation. In (PF) for chi psi = 1 (all defects 0), the term
R = v, j = k is D^k_psi(v) (chi(empty) = 1); every other psi-term is a relation of order < m with index
<= n (D^j_psi(v), j < k; D^j_psi(R), |R| < |v|; I^j = D^(j-1)_psi(.), of order j <= k < m). So
D^k_psi(v) = 0. A relation of order m involves only values on trees of order <= m, so the same argument
works for truncated characters. e_T: with m = |v|, gamma([v, .^(k-1)]) = (m+k) gamma(v) and
gamma(v o .^k) = (m+k) gamma(v)/m, so D^k_(e_T)(v) = T^(m+k)/gamma(v) [k/(m+k) + m/(m+k) - 1] = 0.

Tests [M] (`check_main.log`, item 3): for n = 1..7, random exact elements of S_n through order 8 with
(chi(.), psi(.)) in {(1, 1), (2/3, -3/2), (0, 5/4), (0, 0)}: products and inverses satisfy all relations
of order <= 8 (85 to 154 relations depending on n); the random elements are generic (they violate
D^(n+1) relations). `calibrate.log`: e_T satisfies every relation of order <= 8.

**Priority.** This theorem is in Butcher (1972), Section 7 [Q, paraphrase; checked on the page images,
pp. 102-103]: Butcher defines L^n by the relations (7.23), for m = 1, ..., n-1 and all U, which in the
notation here read m alpha([U, .^(m-1)]) - alpha(.)^m alpha(U) + alpha(U o .^m) = 0 (his t_(m-1) is the
bushy tree with m-1 leaves, his product t U grafts U onto the root of t, and U_m = U with m leaves
added at the root). So L^n = S_(n-1). Theorem 7.17 there states that L^n is a homogeneous subgroup
containing the exact solution p, and its proof is the product computation of Lemma 2 in a different
notation. The notes (Sections 0, 4, 9) present Theorem 3 as a result of this project; they should cite
Butcher (1972), Theorem 7.17, as the source. (I have not read Section 9 of the notes yet at the time
of writing this paragraph; see Section 4 below for the comparison.)

### Proposition 1 -- correct [P, M]

(a) Multiply D(k) at column j by Phi_j(v) and sum over j: b^T C^(k-1) A Phi(v) = alpha([v, .^(k-1)])
because c = A Phi(.); the right side is (T^k alpha(v) - alpha(v o .^k))/k. (b) D^k_chi(.) =
k chi(b_k) + chi(b_k) - T^(k+1) = (k+1) chi(b_k) - T^(k+1), the B(k+1) defect. (c) d_k^T Phi(v) =
D^k_alpha(v)/k, so the span hypothesis gives d_k = 0. (d) as above.
Tests [M] (`check_tab.log`): random exact implicit 7-stage tableaux with D(1..n), c = A1 and
T = 1 or -2/3 (constructed by choosing c, then b with B(1..n+1), then solving the linear system for A)
satisfy all relations D^k, k <= n, of order <= 8, and B(1..n+1), and violate B(n+2), n = 1..4.
(c) without the span hypothesis: splitting one stage of a D(1) tableau into two identical stages with
unequal column splits gives the same elementary weights (so alpha is in S_1) but nonzero D(1)
residuals (-59/390, 59/390, 0, 0, 0).

Density claim (Section 2 of the notes, labeled [N] there): I reproduced it **exactly** [M]. At a random
rational point of {(A, b): D(1..n), c = A1}, s = 11, the constraint Jacobian has full row rank 11n
(so the point is a smooth point and the tangent space is its kernel), and the derivative of
(A, b) -> (alpha(t))_(|t| <= 7) on that tangent space (exact, with dual numbers) has rank 48, 31, 23, 19
for n = 1, 2, 3, 4, equal to dim S_n through order 7 (my item 2). So the notes' rank values are
confirmed with exact arithmetic. The conclusion (Zariski density of the image of the component through
that point) follows because S_n through order N is irreducible (see the remark under Proposition 4).

### Proposition 4 and the Corollary (order) -- correct [P, M]; one wording issue

Proof (mine) of full row rank: order the relations (k, v) of order M by k and use the pivot
[v, .^(k-1)]. For v != . this tree has a root with exactly k-1 leaf children plus the child v when v
is not a leaf, so (k, v) can be recovered from the pivot: if the pivot's root has j leaf children and
one non-leaf child v, then k = j+1; the only pivots that are bushy trees are b_k = [.^k] from (k, .),
and b_k is not [v, .^(k'-1)] with v != . for any k'. So the pivots are distinct. In row (k, v) the
other entry is v o .^k; I check full row rank exactly instead of completing the triangularity argument
by hand: `check_main.log` item 2 gives rank L_M = r_M for n = 1..7, M = 2..8, and
s_M = T_M - r_M as stated (e.g. n = 1: 0, 1, 2, 5, 11, 28, 67; n >= 7: 0, 0, 0, 1, 3, 11, 30).
Corollary: s_M = 0 for M = 2, 3, 4 when M <= n+1, and e_(chi(.)) is in S_n, so chi = e_(chi(.)) on
trees of order <= min(n+1, 4); random elements differ from e_T at the next order (item 4), so this is
sharp. Free order-5 trees for the pivot choice: [[.],[.]] for n >= 4, and also b_4 for n = 3 (item 4).

Wording issue (minor): Summary item 4 and Section 2 say that "S_n through order N is an affine space".
It is not an affine-linear subset of the coordinates chi(t): already for n = 1, chi([.]) = chi(.)^2/2.
What holds is that each fiber (fixed lower-order values) is an affine space of dimension s_M, so
S_n through order N is the graph of a polynomial map over a coordinate space of dimension
1 + s_2 + ... + s_N, hence isomorphic to affine space as a variety, and irreducible. With chi(.) fixed
at 0 it is a linear subspace. Suggest "is isomorphic to affine space A^d (a graph over d free
coordinates)".

### Section 6 examples -- correct [M]

`check_eff.log` [S6]: e psi has values 1, 3/2, 7/3, 7/6 on ., [.], [., .], [[.]]; D^1([.]) is 0 for e
and psi and 2 for e psi; B(2) defect of psi is 2. phi^(-1) has values -1, 1, -1, -1 and
D^1_(phi^(-1))([.]) = -1 while D^1_phi([.]) = 0. All as stated. The extension argument (the |v| >= 2
relations are a subset of rows of a full-row-rank triangular system) is right.

### Theorem 5 (effective order inside S_n) -- correct [P, M]

Proof (mine). With alpha(.) = 1, beta(.) = 0 and alpha beta = beta e, apply (PF) to both sides. Since
e is in S_inf and beta(.) = 0, E_(beta e)(v) = E_beta(v). Hence
D^k_alpha(v) = D^k_beta(v) - sum_j C(k, j) [alpha(v) I^j_beta + sum_R alpha(v \ R) D^j_beta(R)],
and the term R = v, j = k cancels D^k_beta(v). Every remaining beta-defect has order <= |v| + k - 1
and index <= k. This proves "beta satisfies the relations of order <= p-1 => alpha satisfies those of
order <= p". Converse by induction on m: assume beta satisfies relations of order <= m-2 and alpha those
of order m. The order-(m-1) defects d(j, u) = D^j_beta(u) enter alpha's order-m relation (k, v) only via
k d(k-1, v) (R = v, j = k-1), via sum over the leaves l of v of alpha(.) d(k, v - l) (R = v minus a leaf,
j = k), and, for v = ., via alpha(.) I^k_beta = d(k-1, .). So d(k-1, v) = -(1/k) sum_l d(k, v - l)
for 2 <= k <= n (with d(k-1, .) = 0), and the k = 1 relations give sum_l d(1, v - l) = 0 for all v of
order m-1. Eliminating, R^n d(n, .) = 0, where R maps a function d on trees of order q to
(R d)(w) = sum over leaves l of w of d(w - l). R is injective: if d != 0, take u with d(u) != 0 and the
largest number of leaf children of the root; in (R d)(u o .), removing a root leaf gives u, and removing
any other leaf gives a tree with at least as many root leaves as u o ., i.e. more than u, where d = 0.
(If n >= m-1 the chain starts at relation (m-1, .), which gives d(m-2, .) = 0 directly.) Hence all
d = 0. QED. alpha(.) = 1 is used (alpha(.) multiplies d(k, v - l)).

Tests [M] (`check_eff.log`): for n = 1..5 and p = 3..8, beta with beta(.) = 0 in S_n through order p-1
and random above: alpha = beta e beta^(-1) satisfies all relations of order <= p, and violates one of
order p+1 exactly when beta violates one of order p. Exact rank test of the converse: with beta in S_n
through order m-1, the derivative of alpha's order-(m+1) defects with respect to beta's order-m values
has rank exactly r_m = rank L_m for n = 1..5, m = 2..7 (so its kernel is exactly ker L_m).

### Theorem 6 (count) -- correct [P, M]

Proof (mine). By Theorem 5, the alpha in S_n with alpha(.) = 1 and effective order p are the
truncations to order p of beta e beta^(-1), beta in S_n with beta(.) = 0 through order p-1. With
beta(.) = 0 the S_n relations are homogeneous, so these beta form the linear space
ker L_2 x ... x ker L_(p-1) of dimension s_2 + ... + s_(p-1). The map to alpha is triangular: alpha's
order-M values depend on beta through order M-1, affinely in beta's order-(M-1) values, with linear
part L(beta)(t) = [t = [u]] beta(u) - sum over leaves l of t of beta(t - l). This is injective on
trees of order >= 2 (same leaf-counting argument; for |u| >= 2 the tree u o . is not of the form [w]).
So at order M the image is a graph over s_(M-1) coordinates inside a fiber of dimension s_M: s_M - s_(M-1)
conditions; total 1 + s_p (s_2 = 0).
Test [M] (`check_eff.log` [T6]): exact rank of the derivative of beta -> alpha equals
s_2 + ... + s_(p-1) at random points, so the number of conditions besides alpha(.) = 1 is s_p, for
n = 1..5, p = 3..8 (e.g. n = 1: 1, 2, 5, 11, 28, 67; n = 4: 0, 0, 1, 4, 13, 34).

Remark on conventions: the notes write the effective-order relation as alpha beta = beta e. The book
(Subsection 388, Table 388(I)) uses beta alpha = E beta. The two differ by beta <-> beta^(-1); since
beta(.) = 0 is preserved under inversion and S_n through order p-1 is a group, the set of alpha of
effective order p and Theorem 5 are the same in both conventions. The citation "(Butcher 2016,
Subsection 388 and Lemma 388A [Q]): alpha beta = beta e" should say that this is the book's relation
with beta replaced by its inverse.

## 3. Normality and Butcher (2016), Theorem 387G

Definitions [Q, paraphrase]: Butcher (2016), Definition 387F: alpha in G1 is in D(xi) if
alpha(t o u) + alpha(u o t) = alpha(t) alpha(u) for all trees t, u with |t| <= xi. Theorem 387G says
D(xi) is a normal subgroup of G1; the text states that the proof of 387E and 387G is in Butcher (1972).
G1 is the group of all real functions on trees (Subsection 383), with no restriction on alpha(.).

(a) Book D(1) = S_1 [P, M]: with t = . the relation is alpha([u]) + alpha(u o .) = alpha(.) alpha(u),
which is D^1(u); confirmed term by term on a random character (`check_normal.log` [3]).

(b) Counterexample to 387G, for every xi >= 1 [P, M] (`check_normal.log` [1]). Let beta(.) = 0,
beta([.]) = 1, beta = 0 on order 3, and gamma = beta E beta^(-1) (E = e_1). Then gamma has values
1, 1/2, -5/3, 1/6 on ., [.], [., .], [[.]], so D^1_gamma([.]) = gamma([[.]]) + gamma([., .]) -
gamma(.) gamma([.]) = -2. (The other conjugate beta^(-1) E beta gives +2; for random beta with
beta(.) = 0 the defect is -2 beta([.]).) E lies in D(xi) for every xi (Theorem 387H; confirmed to
order 6) and D(xi) is contained in D(1), but gamma is not in D(1). So **no D(xi) is normal**, and no S_n
is normal (E is in S_n, S_n is contained in S_1). Random alpha in S_n (n = 1..4) conjugated by random
beta violate all but one of the S_n relations through order 6 ([2]). Theorem 387G is false as stated.
Aside, same element: gamma([[.]]) - gamma([., .])/2 = 1, so gamma is not in the book's C(2)
(Definition 387D) although E is (387H); Theorem 387E (C(xi) normal) is false for xi = 2 as well [M].

(c) What Butcher (1972) proves [Q, paraphrase, page images pp. 100-103]: K_n (agreement with zero
through order n) is shown to be an invariant (normal) subgroup (Theorem 7.5). The C- and D-type sets
L_{n,n} and L^n are shown only to be *homogeneous subgroups* (Theorems 7.16, 7.17; homogeneous means
closed under alpha -> alpha^(A), the scaling by a real A, Definition 7.11). I found no normality claim
for them. As computed in Section 2, L^n = S_(n-1); the book's Definition 387F is a different set for
xi >= 2 (point (d)). So the book's normality claims are not supported by the 1972 paper it cites.

(d) Book D(xi) for xi = 2, 3 vs S_xi [M] (`check_normal.log` [3]): random elements of book D(xi)
(solved order by order) violate 8 (xi = 2) and 12 (xi = 3) S_xi relations through order 6, and random
elements of S_xi violate 7 and 12 book-D(xi) relations, so neither set contains the other. On the
samples tested (two products and two inverses per xi, through order 6), book D(2) and D(3) were
closed under products and inverses; I did not prove that they are subgroups [H].

## 4. Comparison with the author's proofs (read after Sections 1-3 above were written)

- Lemma 2: the author's proof (generating functions F, G per tree family) is the same computation as
  mine. Correct. The author's check covers order <= 9 (708 relations); mine order <= 8.
- Theorem 3: same proof as mine. Correct. See the priority remark: it is Butcher (1972), Theorem 7.17.
- Proposition 4: the author completes the triangularity argument by ordering on the number of root
  leaves (rl); the argument is correct (the second tree v o .^k has rl > k-1 = rl of the pivot). My
  version checked full row rank by exact elimination. The s_M table agrees with mine for n = 1..6,
  M = 2..10 (`check_main.log`, `check_extra.log` [X2]: M = 9: 171, 123, 103, 94, 90, 88; M = 10: 433,
  318, 270, 250, 241, 237).
- Tableau-level closure (Section 2): confirmed on random exact tableaux, n = 1..3: the composite and
  inverse tableaux satisfy D(1..n) at tableau level, not D(n+1) (`check_extra.log` [X1]).
- Theorem 5: the author's proof is the same as mine (same three order-(m-1) terms, same injectivity of
  the leaf-removal matrix by root-leaf counting). Correct.
- Theorem 6: the author's proof agrees with mine in substance and is more careful about why the order-M
  residual lies in K_M (steps (ii)-(iii)). Correct. Table of 1 + s_p agrees with my s_p values; the
  general B-series value T_p + 1 is consistent (in the full group the order-2 condition alpha([.]) = 1/2
  is not automatic).
- Section 8: same counterexample as mine (same values -5/3, 1/6, defect -2). The sentence "Theorem 5
  gives the same for any beta outside S_n" needs beta(.) = 0 (Theorem 5's hypothesis).

## 5. Errors and suggested corrections

1. **Priority (substantive).** Theorem 3 (S_n is a subgroup, e_T in S_n) and the product computation
   behind Lemma 2 are in Butcher (1972), Theorem 7.17 and its proof, with L^n = S_(n-1). The notes say
   the 1972 paper was not seen (Sections 8, 10) and that the D(1..n) subgroups and the product formula
   were not found in the literature (Section 9). The paper is in `literature/S0025-5718-1972-0305608-0.pdf`.
   Summary item 3 and Sections 4, 9, 10 should credit Butcher (1972). What seems new (as far as these
   sources go): the closed generating-function form of Lemma 2, Proposition 4's dimension count,
   Theorems 5 and 6, the density computation, and the counterexample to 387G.
2. **387G (strengthen).** The counterexample disproves 387G for every xi, not only xi = 1, because E is
   in every D(xi) and D(xi) is contained in D(1). The same element disproves Theorem 387E (C(xi) normal)
   for xi = 2. The 1972 paper claims only "homogeneous subgroup" for its C- and D-type sets.
3. **Wording.** "S_n through order N is an affine space" (Summary item 4, Sections 2 and 5) should be
   "is isomorphic to affine space (a graph of a polynomial map over 1 + s_2 + ... + s_N free coordinates)";
   it is not an affine-linear subset, e.g. chi([.]) = chi(.)^2/2.
4. **Label upgrade (optional).** The density ranks 48, 31, 23, 19 (Section 2, [N]) are confirmed with
   exact arithmetic at a smooth point (Section 2 above); they could be labeled exact.
5. **Convention (minor).** Section 7 attributes "alpha beta = beta e" to Subsection 388 of the book; the
   book writes beta alpha = E beta (Table 388(I)). Equivalent under beta -> beta^(-1), which should be said.
6. **Minor.** Section 8: "for any beta outside S_n" should add "with beta(.) = 0".

No mathematical error found in the statements or proofs of Proposition 1, Lemma 2, Theorem 3,
Proposition 4 and its Corollary, the Section 6 examples, Theorems 5 and 6, or the non-normality claim.

## 6. Verdict

All mathematical statements checked are correct [P, M]. The notes can be committed after corrections
1-3 (1 and 2 are needed for an accurate account of the literature; 3 is a wording fix); 4-6 are optional.
