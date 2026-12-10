# Check (checker "a") of `realization/effective_order/subgroup_BD/NOTES.md` (2026-12-10)

Independent checker "a", 2026-12-10, reporting to the realization supervisor. I did not read
`realization/checks/subgroup_BD_b/`.

Labels: [P] proved (by hand, re-derived here), [M] exact computation (over Q, or modulo the prime
p = 2^31 - 1 where stated), [N] numerical (floating point), [Q] quoted or paraphrased from a source,
[H] hypothesis. All code in this folder is my own and was written before I read the author's scripts (I
read the author's logs and one part of `check_tableau.py` afterwards, only to compare). Every script runs in
under 20 s on the laptop, single process.

Notation (as in the notes): . is the one-vertex tree; [t_1, ..., t_m] a root with children t_i;
u o w is u with w grafted at its root; v o .^k is v with k extra root leaves; b_k = [.^k]; |t| is the
number of vertices; T_M the number of trees of order M. A character chi maps trees to numbers;
(chi psi)(t) = chi(t) + sum_R chi(t \ R) psi(R), R over the nonempty root-keeping vertex subsets ("chi
first"). D^k_chi(v) = k chi([v, .^(k-1)]) + chi(v o .^k) - chi(.)^k chi(v); S_n = {chi : D^k_chi(v) = 0 for
all v, 1 <= k <= n}. e_T(t) = T^|t|/gamma(t) is the exact flow; e = e_1. G1 denotes Butcher's group of all
characters.

## Summary

- **Mathematics: no error found in any proof.** I re-derived Lemma 2 (the product formula), Proposition 1,
  Theorem 3, Proposition 4 and its corollary, the Section 6 examples, Theorems 5 and 6, and the Section 8
  counterexample. All computational claims reproduce with my own code (tables of s_M and 1 + s_p, the
  708-relation check of Lemma 2, subgroup checks, effective-order counts, the examples). The density claim
  of Section 2 ([N] in the notes) reproduces exactly: ranks 48, 31, 23, 19 by exact arithmetic modulo p at a
  rational point, which is a lower bound for the rank over Q, so it can be relabeled [M].
- **Butcher (2016), Theorem 387G is false as stated, and the notes read it correctly.** The book's group
  G1, product, tree product and D(xi) are the notes' (checked below), D(1) = S_1, and g e g^{-1} is not in
  D(1) for g = explicit Euler (an actual RK method) or the notes' g. Since D(xi) is contained in D(1) and
  contains e (Theorem 387H), **D(xi) is not normal for any xi >= 1**, not only for xi = 1. The same conjugate
  shows that **Theorem 387E (C(xi) normal) is also false for every xi >= 2** (C(1) = G1 is trivially
  normal). Butcher (1972), to which the book refers for the proofs, proves only that these sets are
  subgroups; its only normal subgroups are the K_n (agreement with e up to order n).
- **Main correction needed: literature attribution.** Butcher (1972), Section 7 (the file is in
  `literature/`) already contains S_n under the name L^(n+1) (definition (7.23)), the theorem that it is a
  subgroup containing the exact flow (Theorem 7.17), the remark that the case U = tau of (7.23) is the
  B condition (so B is contained in D), and, in the proof of Theorem 7.17, the coefficientwise product
  formula (PF). So Theorem 3, Lemma 2 (in coefficient form), Proposition 1(b) at character level and
  Proposition 1(d) are known results. The notes say the 1972 paper was not read; Sections 0, 8, 9 and 10
  must be revised accordingly. Proposition 4 and its corollary, Section 6, Theorems 5 and 6, the tableau
  density result, and the non-normality example are not in the 1972 paper or in the parts of the 2016 book I
  read.
- Small errors: "3 of the 7 trees u of order <= 3" (Section 8) should be "3 of the 4 trees"; "S_n through
  order N is an affine space" should say "isomorphic to an affine space" (it is not a linear-affine subset
  of the coordinates). Some minor gaps and wording points are listed per section.
- **Recommendation:** commit after the corrections listed at the end.

## 1. Calibration (`calib_a.py`, `calib_a.log`) [M]

Tree counts 1, 1, 2, 4, 9, 20, 48; e_1 e_1 = e_2 through order 7; classical RK4 has order exactly 4,
satisfies tableau D(1), and its character has D^1_alpha(v) = 0 for all |v| <= 6 (it fails 7 D^2
relations); the character of "method 1 then method 2" (A = [[A1, 0], [1 b1^T, A2]], b = (b1, b2))
equals alpha_1 alpha_2 and differs from alpha_2 alpha_1 (3 random implicit pairs, order <= 7);
associativity and two-sided inverse on random characters; (A - 1 b^T, -b) has the inverse character;
e_T satisfies every D^k(v) through order 7. So the product convention "chi first" is the composition
convention, and my code computes what the notes define.

## 2. Section-by-section verdicts

### Section 0 (summary)

Correct, except for the attribution in item 7 and the novelty implied by items 2 and 3 (see Section 9
below), and the "affine space" wording in item 4.

### Section 1 (conventions)

Correct. The generating function identity E_chi(v; x) = x F + G - e^{chi(.) x} chi(v) has the stated
coefficients (x F contributes k chi([v, .^(k-1)]) at x^k/k!), and chi in S_n iff E = O(x^(n+1)) [P].
The product formula was checked against tableau composition (Section 1 above) [M].

### Section 2 (tableaux)

- Prop. 1(a): correct [P]. With c = A1 and T = sum b, b^T C^(k-1) A Phi(v) = alpha([v, .^(k-1)]) and
  b^T C^k Phi(v) = alpha(v o .^k).
- Prop. 1(b): correct [P]. D^k(.) = (k+1) chi(b_k) - chi(.)^(k+1); summing tableau D(k) over j gives
  (k+1) b^T c^k = T^(k+1). Known at character level: Butcher (1972), remark before Theorem 7.17 ("L^n is
  contained in L_n", the case U = tau of (7.23)).
- Prop. 1(c): correct [P] (d_k^T Phi(v) = D^k/k).
- Prop. 1(d): correct [P] (gamma([v, .^(k-1)]) = (m+k) gamma(v), gamma(v o .^k) = (m+k) gamma(v)/m).
  Checked [M] through order 7 (all k). Also in Butcher (1972), Theorem 7.17 ("p in L^n", p = exact flow).
- Density (rank 48, 31, 23, 19 for n = 1..4, s = 11, order <= 7): **correct; can be upgraded from [N] to
  [M]** (`check_density_a.py`, `check_density_a.log`). At a rational point of V = {(A, b): c = A1, D(1..n)}
  I computed, modulo p, the Jacobian dF of the D(1..n) equations (rank s n = 11, 22, 33, 44, full, so V is
  smooth there with tangent space ker dF) and rank [dF; d alpha] - rank dF = 48, 31, 23, 19 = dim S_n
  through order 7. Rank modulo p is a lower bound for the rank over Q, and the rank of dF modulo p equals
  its maximum, so the restricted rank over Q is at least these numbers; it cannot exceed dim S_n. The
  irreducibility argument of the notes then gives density. Remark: my first attempt kept b and c fixed
  and varied only A (`check_tableau_a.py`, item T3); that family has rank 43, 27, 20, 17, short by 5, 4, 3,
  2 = the number of bushy trees b_k with n < k <= 6, whose values b^T c^k are frozen. So varying b and c is
  essential; the notes' computation (on the full tangent space) does that.
- Tableau-level closure: correct [P]; I re-derived both block computations (binomial expansion with
  C(k-1, m)/(m+1) = C(k, m+1)/k, and sum_i b_i (c_i - T)^(k-1) = -(-T)^k/k). Checked [M]
  (`check_tableau_a.py`, T1-T2): random implicit D(1..n) tableaux for n = 1, 2, 3 with T = 1/2 and -2/3;
  composition and inverse satisfy D(1..n), not D(n+1), satisfy B(n+1), and their characters are the
  product and the inverse.

### Section 3 (Lemma 2, product formula)

**Correct [P].** I re-derived it independently: (i) for v o .^j a root-keeping subset is R' plus i of the
j new leaves, giving G_{chi psi}(v) = G_chi(v) + e^{T1 x} sum_{R'} chi(v \ R') G_psi(R'); (ii) for
[v, .^j] the root-keeping part of v may be empty (trunk b_i, forest contains v), giving
F_{chi psi}(v) = F_chi(v) + e^{T1 x} [chi(v) G_psi(.) + sum_{R' nonempty} chi(v \ R') F_psi(R')]; combining
with (iii) the psi(R') e^{T2 x} terms cancel and 1 + x G_psi(.; x) - e^{T2 x} has x^m/m! coefficient
m psi(b_(m-1)) - T2^m = D^(m-1)_psi(.) for m >= 2 and 0 for m = 1. Extracting x^k/k! from e^{T1 x} times a
series gives (PF). Checked [M] (`check_group_a.py`, item 1): 2 random pairs of rational characters, all
354 relations of order <= 9 (any k), 708 evaluations, exact agreement.

**Not new:** the coefficientwise formula is the displayed identity in the proof of Theorem 7.17 of Butcher
(1972) (with Lambda(alpha, U) = sum_R alpha(U \ R) R, the B-defect term written as
(m-i) tau_(m-1-i)(beta) - tau(beta)^(m-i)). The generating-function form is a repackaging.

### Section 4 (Theorem 3: S_n is a subgroup)

**Correct [P]**, including the truncated version and the order bookkeeping (every term on the right of
(PF) is a relation of order <= |v| + k with j <= k <= n, or I^j = D^(j-1)(.) of order j <= k). The inverse
argument (term j = k, R = v has coefficient 1; all others have lower order) is right. Checked [M]
(`check_group_a.py`, item 2): random exact elements of S_n, generated by a generic linear solve (not the
pivot parametrization), n = 1..5, through order 8: products and inverses in S_n; a generic element of S_n
is not in S_(n+1); e_1 and e_(-2/3) satisfy all relations (any k) of order <= 8.

**Not new:** S_n = L^(n+1) of Butcher (1972), defined by (7.23) for m = 1, ..., n and all U, and Theorem 7.17
there states that L^n is a (homogeneous) subgroup containing the exact flow. I confirmed the reading of
(7.23) on the page image (p. 103): the condition is m alpha([U, .^(m-1)]) - alpha(.)^m alpha(U) +
alpha(U o .^m) = 0, which is D^m_alpha(U) = 0, because in that paper t u means u grafted at the root of t,
tau_(m-1) is the bushy tree with m-1 leaves, and U_m = U tau ... tau.

### Section 5 (Proposition 4, dimension table, corollary)

- Proposition 4: **correct [P].** The pivot map (k, v) -> [v, .^(k-1)] is injective (one non-leaf child,
  or bushy); in relation (k, v), v != ., the other tree v o .^k has more root leaves than the pivot;
  processing by decreasing number of root leaves gives the parametrization and full row rank.
- Wording: "S_n through order N is an affine space of dimension ..." is true only as "isomorphic (as a
  variety) to affine space": it is the graph of a polynomial map (e.g. n = 1, order 2: 2 chi([.]) =
  chi(.)^2), not a linear-affine subset of the coordinates. Irreducibility, which Section 2 uses, holds.
- Table of s_M, n = 1..6, M = 2..10: **all 54 entries reproduce** [M] (`check_dim_a.py`): I computed the
  rank of L_M exactly over Q for M <= 8 and modulo p for M = 9, 10; in every case it equals the number of
  rows r_M (a rank modulo p equal to the row count certifies full row rank over Q).
- Corollary: correct [P]; T_M - (T_1 + ... + T_(M-1)) = 0, 0, 0, 1 for M = 2..5 [M]; random elements of
  S_n agree with e_chi(.) exactly through order min(n+1, 4) and not beyond (n = 1..5) [M]; the order-5
  non-pivot trees are [[.],[.]] for n = 4 and additionally b_4 for n = 3 [M].

### Section 6 (dropping B)

**Correct.** I reproduced every number by hand and by code [M] (`check_group_a.py`, item 3): e psi has
values 1, 3/2, 7/6 ([[.]]), 7/3 ([., .]), D^1_{e psi}([.]) = 2 = 1 x (B(2) defect 2 of psi); phi^{-1} has
values -1, 1, -1, -1 and D^1_{phi^-1}([.]) = -1. The extension argument (the |v| >= 2 relations are a
subset of the pivot relations) is right.

### Section 7 (effective order: Theorems 5 and 6, table)

- Theorem 5: **correct [P].** I re-derived the list of order-N terms (j = k-1, R = v with coefficient k;
  j = k, R = v minus a leaf; the I-term only for v = .), the inner induction on k, and the triangularity of
  the leaf matrix (row u o . has entry 1 + rl(u) at u and other entries only at trees of root degree
  deg(u) + 1). Minor: the clause "since beta(.) = 0 kills the factor beta(.)^(k-j) unless j = k" is not
  needed (D_e = 0 and I_e = 0 already remove all terms). Checked [M] (`check_eff_a.py`, p = 8, n = 1..4):
  beta in S_n gives alpha = beta e beta^{-1} in S_n and alpha beta = beta e; a beta violating the S_n
  relations only at order 7 gives an alpha violating relations only at order 8 (45, 67, 76, 79 of them);
  generic beta: 84/85, 121/122, 138/139, 146/147 violated (the notes' log has 136/139 for n = 3 with
  another random beta; the text only says "all but a few").
- Theorem 6: **correct [P].** Lambda y(t) = sum_leaves y(t - l) - [t = [u]] y(u) checked entry by entry
  against the product [M]; Lambda injective, Lambda K_(M-1) contained in K_M, rho_M in K_M after moving
  alpha_M and beta_(M-1) in their S_n fibers, and the number of conditions on alpha,
  rank[K_M | Lambda] - rank Lambda = s_M - s_(M-1), for n = 1..6 and M = 3..8 [M]. (This last equality
  means K_M intersect Im Lambda = Lambda K_(M-1), i.e. an unconstrained beta_(M-1) solving rho_M = 0 is
  automatically in S_n.) Step (iii) applies (ii) at a configuration satisfying the conditions below order
  M; since Lambda depends only on alpha(.) = 1, any such configuration (e.g. alpha = e, beta = identity)
  suffices, so there is no gap.
- Table 1 + s_p (p = 3..10, n = 1..6) and T_p + 1: **all entries reproduce** [M] (`check_dim_a.py`).
- Attribution detail: the notes write the effective-order condition as alpha beta = beta e and label it
  [Q] from Butcher (2016), Subsection 388. The book writes beta alpha beta^{-1} in E(1 + H_p) with the same
  product convention, i.e. the notes' beta is the book's beta^{-1}. Equivalent (S_n is a group and
  beta(.) = 0 iff beta^{-1}(.) = 0), but the formula is not a quotation; say "equivalently".
- Last paragraph ("for large enough s the conditions are also generically independent as functions of the
  tableau"): holds in the sense of linearly independent differentials at generic tableaux, which follows
  from dominance with full-rank differential; it says nothing about existence of solutions, and dominance
  is shown only for s = 11, orders <= 7, n <= 4. Keep it hedged.
- The book's effective-order-5 example (pp. 318-319) is accurately described: its conditions beta3 = 0,
  beta5 + beta7 = 0 are, given its C(2)-relations on beta, exactly the S_1 relations of beta of orders 3
  and 4 (book tree numbering t3 = [.,.], t4 = [[.]], t5 = [.,.,.], t7 = [[.,.]]) [P].

### Section 8 (non-normality; Butcher's D(xi))

- Counterexample: **correct** [P, M]. g(.) = 0, g([.]) = 1, g = 0 on order 3 gives g^{-1} = (0, -1, 0, 0),
  g e = (1, 3/2, 7/6, 1/3) on (., [.], [[.]], [.,.]), alpha = g e g^{-1} = (1, 1/2, 1/6, -5/3), and
  D^1_alpha([.]) = -2 (by hand and by code). A counterexample made of RK methods only
  (`check_conj_rk4_a.py`): RK4 is in S_1, but the 6-stage tableau "explicit Euler, then RK4, then
  Euler^{-1}" (Euler^{-1} = ([[-1]], [-1])) has D^1([.]) = 1 and violates 16 D^1 relations through order 6;
  likewise g e g^{-1} with g = explicit Euler has alpha = (1, 1/2, 1/6, 4/3) and D^1([.]) = 1 (hand-checked).
- "(Theorem 5 gives the same for any beta outside S_n)": correct, but Theorem 5 assumes beta(.) = 0. Close
  the gap by writing beta = e_theta beta_hat with theta = beta(.), beta_hat(.) = 0: then
  beta e beta^{-1} = e_theta (beta_hat e beta_hat^{-1}) e_(-theta), and e_theta is in S_n. Consequence
  worth stating: g e g^{-1} is in S_n if and only if g is in S_n.
- "a tableau with c = A1, D(1), D(2) ... violates the relation of Definition 387F with t = [.] for 3 of the
  7 trees u of order <= 3": **wrong count.** There are 4 trees of order <= 3 (., [.], [[.]], [.,.]); the
  relation fails for the 3 trees other than . (for u = . it is D^1([.])) [M] (`check_tableau_a.py`, T4).
  The "7" is hard-coded in the print statement of the author's `check_tableau.py` (line 76). Through
  order 4 it fails for 7 of the 8 trees u.
- "his D(xi) ... corresponds to tableau D(xi) only together with C-type assumptions": sufficiency is true
  [P]: if C(xi) holds then Phi(t) = |t| c^(|t|-1)/gamma(t) and A Phi(t) = c^|t|/gamma(t) for |t| <= xi, and
  D(xi) turns (387d) into alpha(u)/gamma(t) = alpha(t) alpha(u). Necessity ("only") is not shown; label it
  [H] or drop "only".

### Section 9 (literature) and Section 10 (open items)

- The paraphrases of Butcher (2016) Subsections 383, 387, 388 and of the effective-order-5 example are
  accurate [Q]. I did not re-check the Butcher and Sanz-Serna (1996) statements.
- "Not found in these two sources: the homogeneous D(1..n) subgroups S_n ..., the product formula
  (Lemma 2)": literally true for those two sources, but **both are in Butcher (1972)** (Section 3 and 4
  above). Section 10's item "the 1972 source is unread" is resolved by this check.

## 3. Butcher (2016), Theorem 387G: conclusion

Reading of the definitions [Q]:
- Book, Subsection 383: G1 is the set of all real functions on rooted trees; in the product alpha beta,
  vertices labeled alpha may not have children labeled beta, so alpha sits on the cut-off forest and beta on
  the root part: the notes' product, same order. The tree product t o u attaches u at the root of t (the
  book writes [tau, tau] as (tau o tau) o tau).
- Book, Definition 387F: alpha is in D(xi) when alpha(t o u) + alpha(u o t) = alpha(t) alpha(u) for all
  trees u and all t with |t| <= xi. For t = . this reads alpha([u]) + alpha(u o .) = alpha(.) alpha(u),
  i.e. D^1_alpha(u) = 0, and it is symmetric in t, u, so the product convention does not matter. Hence
  D(1) = S_1. Theorem 387G states that D(xi) is a normal subgroup of G1; the text before it says the C and D
  sets are "also known to generate a normal subgroup", and Subsection 380 ("Motivation", p. 296) also says the C and D conditions reappear as normal subgroups.
  The book refers to Butcher (1972) for the proofs of 387E and 387G.
- Butcher (1972), Section 7 [Q]: K_n (characters vanishing on trees of order <= n) is shown to be an
  invariant (normal) subgroup (Theorem 7.5). The B-type set L_n (Theorem 7.12), the C-type set L_(n,n)
  (Theorem 7.16) and the D-type set L^n (Theorem 7.17) are shown to be homogeneous subgroups; normality is
  neither claimed nor proved for them. L^n is the D(1..n-1) set S_(n-1) (all trees U, bushy "t" only); it
  differs from the book's D(xi) for xi >= 2, which uses all trees t of order <= xi.

Conclusion: the notes do not misread the theorem (same group, same product, same definition for
xi = 1; the product order is irrelevant for normality). **Theorem 387G is false for every xi >= 1**
[P, M]: e is in D(xi) (Theorem 387H; checked [M] for xi = 1, 2, 3 through order 7), D(xi) is contained in
D(1) = S_1, and g e g^{-1} is not in D(1) for g = explicit Euler (alpha([[.]]) + alpha([.,.]) -
alpha(.) alpha([.]) = 1/6 + 4/3 - 1/2 = 1) or for the notes' g (value -2). `check_butcher_a.py` counts the
violated relations of (387d) through order 7: 36, 53, 69 for xi = 1, 2, 3 (g = Euler). **Theorem 387E is
false for every xi >= 2** by the same example: the C(2) condition alpha([t]) = alpha([., .])/2 for t = [.]
gives 1/6 - 2/3 = -1/2 != 0 (g = Euler), and 16 further C(2) violations with extra subtrees t_1..t_m,
m >= 1 (`check_butcher_C_a.py`), so the failure does not depend on whether m = 0 is allowed in (387c).
The error is in the book, not in the 1972 paper, which claims only "subgroup". A sound statement is that
C(xi), D(xi) are subgroups containing every E(theta). Whether the book's D(xi) is a subgroup for xi >= 2 is
not proved in either source; my random tests are consistent with it (`check_butcher_a.py`: random
elements of D(2), D(3) with 0, 1, 1, 3, 7, 19 and 0, 1, 1, 3, 4, 11 free values at orders 2..7; products and
inverses satisfy all relations through order 7, 3 trials each) [M, evidence only].

## 4. Corrections requested before committing

1. Sections 0, 4, 8, 9, 10: cite Butcher (1972), Section 7: S_n = L^(n+1) (definition (7.23)), Theorem 7.17
   (subgroup, contains the exact flow), the remark L^n contained in L_n (B is the case U = tau), and the
   coefficientwise (PF) in the proof of Theorem 7.17. Present Theorem 3, Lemma 2, Prop. 1(b) (character
   level) and 1(d) as known (re-proved here). Remove "I have not seen Butcher (1972)" and the open item.
2. Section 8 and 0.7: state that 387G fails for every xi (D(xi) inside D(1), E in D(xi)), that 387E fails
   for xi >= 2, and that the 1972 paper proves only the subgroup property; optionally add the all-RK
   counterexample (Euler, RK4, Euler^{-1}).
3. Section 8: "3 of the 7 trees u of order <= 3" -> "3 of the 4 trees"; fix the print in
   `check_tableau.py` and regenerate its log. Label "only together with C-type assumptions" [H] or rephrase
   (sufficiency is proved above).
4. Section 5 (and 0.4, 2): "affine space" -> "isomorphic to affine space (graph of a polynomial map)".
5. Section 2: density may be relabeled [M] (exact rank modulo p at a rational point; see
   `check_density_a.py`), or keep [N] and cite this check.
6. Section 7: "[Q]" for alpha beta = beta e -> "equivalent to Butcher's beta alpha beta^{-1} in
   E(1 + H_p) with beta replaced by beta^{-1}"; drop the unnecessary "beta(.) = 0 kills" clause.
7. Section 8: close the beta(.) != 0 gap in "(Theorem 5 gives the same for any beta outside S_n)".

## 5. Files (all in `realization/checks/subgroup_BD_a/`)

- `treelib_a.py`, `linalg_a.py`: trees, cuts, product, inverse, RK characters, exact and modular linear
  algebra.
- `calib_a.py` / `.log`: calibration.
- `check_dim_a.py` / `.log`: Proposition 4, s_M table, 1 + s_p table, corollary.
- `check_group_a.py` / `.log`: Lemma 2, Theorem 3, Section 6 examples, Section 8 counterexamples.
- `check_eff_a.py` / `.log`: Theorems 5 and 6.
- `check_tableau_a.py` / `.log`: Proposition 1, tableau closure, fixed-(b, c) density test, Section 8
  tableau claim.
- `check_density_a.py` / `.log`: density on the full tangent space, exact modulo p.
- `check_butcher_a.py` / `.log`, `check_butcher_dims_a.py` / `.log`, `check_butcher_C_a.py` / `.log`:
  the book's C(xi) and D(xi).
- `check_conj_rk4_a.py` / `.log`: RK-only counterexample to normality.
