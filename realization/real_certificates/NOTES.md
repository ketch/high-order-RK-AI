# Real-field certificates: sign variation and sums of squares (idea 4 of `../strategy_review/NEW_APPROACHES.md`)

Date: 2026-12-11. One agent, for the realization supervisor. The author's work is finished.

**Checked twice** (2026-12-11), both verdicts "holds with corrections": `../checks/real_certificates_a/CHECK.md`
(check A, C1-C7) and `../checks/real_certificates_b/CHECK.md` (check B, C1-C8 and an undefined label). An editing agent
applied the corrections, each marked "[corrected, check A]" or "[corrected, check B]". Where the two checks differed
(the normalization of the Gordan margins), the editor recomputed two margins independently; see Section 2. No
correction changes a conclusion of the note.

**Status (summary).**
1. Idea A's derivation is correct, for every RK method (explicit, DIRK, implicit): Lemma R, with Corollaries 1-5
   (isotropy, sign variation, a subspace form, positivity counts, and a Gordan test with all rows bw) [P]. Checked
   numerically on five stored methods of orders 12-17 for all trees (identities to 1e-88 or better, every inequality
   holds) [N].
2. The dimensions forced by 25 (28) stages do not by themselves contradict the inequalities of Corollaries 2-4: a sign
   pattern of b with 15 positive and 9 negative weights (18 and 9 at 28 stages), the negatives isolated, satisfies all
   of them [P]. A fully alternating pattern does not: it violates Corollary 4 [corrected, check A] [corrected, check B].
   Corollary 5 is not a counting inequality (it depends on the rows bw), so this item says nothing about it
   [corrected, check A].
3. On 21 distinct (16,25) and (17,28) linear tableaux (4 stored, 17 newly built; two of the 19 files built are
   identical to stored tableaux) [N] [corrected, check A] [corrected, check B]: the sign-variation conditions hold
   with a wide margin (14-22 sign changes of b, counted over all stages by node; about 10 needed); every tableau
   violates either the positivity count at the top degree (short by 1 to 4 weights) or the Gordan test for the cubic
   defect, but neither test fails at all of them. So the real tests are filters, not a proof.
4. Idea B: exact SOS certificates obtained for 1- and 2-variable systems; at 4 variables and degree 4 the SDPs are
   small but degenerate and could not be rounded [N/X].

Labels: [P] proved here by hand; [X] exact computation; [M] modulo a prime; [N] numerical; [Q] quoted from the record;
[H] heuristic or conjecture; [J] the author's judgment or assessment (an opinion on feasibility or usefulness, not a
mathematical claim) [corrected, check B: the label was used but not defined].

## 0. Notation

- A tableau (A, b, c) with s stages, c = A1, real entries. No assumption on the shape of A unless stated (explicit,
  DIRK, or fully implicit).
- *Forest stage vectors.* For a rooted tree tau let u(tau) = A v(phi) where phi is the forest of subtrees of the root,
  and for a forest phi = (tau_1, ..., tau_r) let v(phi) = u(tau_1) o ... o u(tau_r) (o = componentwise product;
  v(empty forest) = 1, the vector of ones). |phi| = number of vertices. The *polynomial* of v(phi) is
  P_phi(t) = t^|phi| / gamma(phi), gamma(phi) = product of the densities gamma(tau_l). The order condition for the tree
  tau = [phi] is b^T v(phi) = 1/gamma(tau) = int_0^1 P_phi(t) dt.
- Word columns w1 (w a word in A, C) are special forest stage vectors (C = diag(c) multiplies by u(bullet) = c).
- E_k = span of the word columns w1 with |w| <= k; F_k = those combinations with polynomial 0 (*defects*), d_k = dim F_k
  (as in `../growth12/NOTES.md` and `../dirk/order17_28/NOTES.md`). E^f_k, H_k: the same for all forest stage vectors
  with at most k vertices. For a method of order 17 with 28 stages, H_8 = F_8 (`../dirk/order17_28/NOTES.md`,
  Proposition 3 [Q]).
- Z0 = set of stages with b_i = 0 ("zero-weight stages"); L = the others ("live").
- For a real vector y indexed by stages, the *measure* mu_y = sum_i y_i delta_{c_i} (equal nodes merged). Its number
  of *sign changes* V(mu_y) is the number of sign changes of its nonzero masses ordered by node.
- *Sign changes of b* (Sections 2 and 3) are counted over all stages, ordered by node (the count V printed in
  `logs/def_*.log`), not over the live support of F_k only [corrected, check A] [corrected, check B: one convention].

## 1. Idea A: the derivation, checked

**Lemma R [P].** *Let the tableau have order p for all rooted trees. Let 2k+1 <= p, m = p-1-2k. For x, y in E^f_k with
polynomials P_x, P_y and every polynomial Q of degree <= m,*

    sum_i b_i Q(c_i) x_i y_i = int_0^1 Q(t) P_x(t) P_y(t) dt.

*Proof.* Both sides are bilinear in (x, y) and linear in Q, so it suffices to take x = v(phi), y = v(psi) with
|phi|, |psi| <= k, and Q = t^j, j <= m. Then c^j o v(phi) o v(psi) = v(chi), where chi is the forest made of phi, psi and
j single vertices, so the left side is b^T v(chi), the order condition of the tree [chi] with 1 + j + |phi| + |psi| <=
1 + m + 2k = p vertices, which equals 1/gamma([chi]) = 1/((1+j+|phi|+|psi|) gamma(phi) gamma(psi)). The right side is
int t^(j+|phi|+|psi|) dt / (gamma(phi) gamma(psi)), the same number. QED

Remarks. (i) Only the trees [phi psi bullet^j] are used, with |phi|, |psi| <= k and j <= m (at most p vertices): the
subtrees of the root are the trees of the forest phi, the trees of the forest psi, and j leaves, so for general x, y in
E^f_k the root can have many non-leaf subtrees; for word columns (forests of leaves and at most one further tree) the
root has at most two non-leaf subtrees [corrected, check A] [corrected, check B].
(ii) Nothing about the shape of A is used: the lemma holds for explicit, DIRK and implicit methods. (iii) The polynomial
map is well defined on E^f_k for 2k+1 <= p: if a combination x of stage vectors is the zero vector, then
0 = b^T(c^j o x) = int t^j P_x dt for j <= p-1-k, and p-1-k >= k, so P_x = 0. (iv) The statement of `NEW_APPROACHES.md`, idea 4,
is the case Q = t^j, x = y in H_k, with "trees with at most k+1 vertices" meaning that x is a combination of stage
vectors v(phi), |phi| <= k, i.e. of the stage values Phi(tau) of trees tau = [phi] with at most k+1 vertices. **So the
derivation of idea A holds as stated, for every RK method, with the trees named above.**

**Corollary 1 (isotropy) [P].** H_k (and so F_k) is totally isotropic for each form diag(b o Q(c)), deg Q <= m, and
orthogonal to E^f_k for it.

**Corollary 2 (sign variation; idea A) [P].** For x in H_k, the measure mu = sum_i b_i x_i^2 delta_{c_i} satisfies
int Q dmu = 0 for deg Q <= m. Hence either mu = 0 (all masses w_nu = sum over c_i = nu of b_i x_i^2 vanish) or mu has at
least m+1 sign changes, hence at least m+2 distinct nodes carrying nonzero mass.
*Proof of the last step.* If mu != 0 had V <= m sign changes, let Q be the product of (t - theta_r) over one point
theta_r strictly between the two nodes of each sign change. Then deg Q = V <= m and Q(nu) w_nu has one sign and is
nonzero for every nonzero mass, so int Q dmu != 0. QED
For distinct nodes, b_i x_i^2 has the sign of b_i (or is 0), so the condition is on the signs of b along the support of
x: *every defect of degree k is supported on Z0, or the weights on its live support change sign at least p-2k times
(ordered by node)*. Equal nodes ("clusters") can cancel inside a cluster, but only if the live stages of the cluster in
supp(x) carry weights of both signs, since x_i^2 >= 0; zero-weight stages add nothing to the mass, so a cluster whose
nonzero weights have one sign has zero mass only if x vanishes on its live stages [corrected, check A]. So the three
alternatives of `NEW_APPROACHES.md` (zero-weight carriers, cancelling clusters, many sign alternations) are exactly
right, with "cancelling cluster" meaning a set of stages with one node and weights of both signs.

**Corollary 3 (subspace form) [P].** Let S be the support of F_k inside L, r_k = dim of F_k restricted to S. For every
real polynomial Q of degree <= m without zeros at the nodes of S, the form diag(b_i Q(c_i))_(i in S) is nondegenerate and
F_k|_S is totally isotropic for it, so r_k <= min(n_+, n_-) (numbers of positive and negative b_i Q(c_i), i in S).
Minimizing over Q: **r_k <= g_m := the least number of positions at which the sign sequence of b on S (by node, a
cluster of equal nodes taking one value of the step function) differs from a sign sequence with at most m changes.**
Polynomials with zeros at nodes give no better bound (a zero costs as much as a wrong sign).
In particular, if b has at most m sign changes on S, then F_k|_L = 0: all of F_k lives on Z0.

**Corollary 4 (positivity; the sign condition of `../one_more/LEADS.md` [Q], extended) [P].** For Q >= 0 on [0,1],
Q != 0, deg Q <= m, the form diag(b o Q(c)) restricted to E^f_k is positive semidefinite with kernel exactly H_k (since
int Q P^2 = 0 forces P = 0). With S_Q = {i: b_i Q(c_i) != 0} and r = rank of H_k on S_Q: at least k+1+r of the
b_i Q(c_i) are positive and at least r negative. (Q = 1 is the statement of LEADS; Q = t - a, a outside (0,1), is its
second sentence in part.)

**Lemma R' and Corollary 5 (rows; a Gordan alternative) [P].** *Under the hypotheses of Lemma R, for every word w with
|w| <= m and x, y in E^f_k: (bw)^T (x o y) = the exact value of the same combination of trees; in particular it is 0
if x or y is a defect.* Proof: w(x o y) is a combination of forest stage vectors (A wraps a forest into one subtree, C
adds a leaf), and b w v(phi o psi) is the order condition of a tree with 1 + |w| + |phi| + |psi| <= p vertices whose
exact value is obtained by applying w(J, t) to P_phi P_psi. QED.
Hence for x in H_k the nonnegative vector x o x is orthogonal to the row space R_m = span{bw : |w| <= m}. By Gordan's
alternative: *if some row rho in R_m satisfies rho_i > 0 at every stage of supp(x), no such method exists.* The rows
b Q(C) give Corollary 2 (for distinct nodes); the other rows of R_m give more. (A formula dim R_m = m+1+d^_m given
here before presupposed that the weight map on R_m is well defined, which needs about 2m <= p-1 and fails for the small
k used in the tests (k = 3: m = 9 at p = 16, m = 10 at p = 17); the formula is not used anywhere. The rows generated by
`defects.py` at k = 3 span 20 dimensions at p = 16 and 23 at p = 17 [corrected, check A].) A positive row is an open
(robust) condition only within tableaux whose defect support T = supp F_k cannot grow under perturbation, for example
T = all stages but the first with the first row of A zero, as in every tableau tested here; in general T can grow
under perturbation, and then a positive row at one tableau need not exclude a neighborhood [corrected, check A]
[corrected, check B].

**What these give by counting alone [P].** Corollaries 2-4 constrain only the sign sequence of b by node. A fully
alternating sign sequence on n live stages with distinct nodes has g_m = ceil((n-1-m)/2) (each wrong sign removes at
most two of the n-1 changes). For DIRK order 16 with 25 stages (n <= 24 live stages) this gives g_9 >= 7 >= d_3 = 1 at
k = 3, and g_1 >= 11 >= d_7 = 7 at k = 7, and similarly for all k <= 7. Corollary 4 needs at least k+1+r positive and
r negative weights. [corrected, check A] [corrected, check B] A fully alternating sequence does *not* satisfy it: 24
alternating weights include only 12 positive ones, where k+1+r = 15 are needed at k = 7 (the earlier argument "8+2r <=
24 for r <= 8" counted only the total). Check B's `count_check.py` gives slack -3 at k = 7 and -1 at k = 6 for (16,25),
and -3 at k = 8 for (17,28); check A's `count_patterns.py` finds the same failures. The conclusion holds with another
witness: 15 positive and 9 negative weights on the stages 2..25, the negatives isolated (18 sign changes), satisfy every
inequality of Corollaries 2-4 at the dimensions forced by 25 stages (k = 3..7), and 18 positive and 9 negative weights
on 27 stages do so at 28 stages (k = 3..8), with slack 0 at the top degree (checks A and B, by enumeration of the sign
patterns of Q; check B used a sample of Q for m >= 3). **So the dimensions forced by 25 (or 28) stages do not by
themselves violate the inequalities of Corollaries 2-4**; a contradiction needs information on the signs of b (or on
the clusters and Z0) that the linear structure has to supply. This statement is about these inequalities only: it does
not construct a subspace that is totally isotropic for all the forms at once, nor a tableau, and it says nothing about
Corollary 5, which depends on the rows bw [corrected, check A]. See Section 3 for what the stored tableaux show.

**Corollary 4 at the top degree, for the two target cases [P, given the dimensions quoted].** Only word columns are
needed here: on E_k the form diag(b Q(c)) equals int Q P^2 (Lemma R), so it is PSD with kernel exactly F_k (Q >= 0 on
[0,1], Q != 0). **Assume c_1 = a_11 = 0**, i.e. the first row of A is zero (true after reordering whenever some stage
has a zero row of A; it holds for every tableau tested here) [corrected, check A] [corrected, check B]. Then every word
column w1 with |w| >= 1 vanishes at stage 1 and a defect has empty-word coefficient 0, so F_k vanishes at stage 1. Let
z_Q be the number of stages i != 1 with b_i Q(c_i) = 0. Then
r >= d_k - z_Q, so at least k+1+d_k-z_Q of the b_i Q(c_i) are positive and at least d_k-z_Q negative. Without the
assumption c_1 = 0 (e.g. a DIRK with a_11 != 0), z_Q must count all stages with b_i Q(c_i) = 0, stage 1 included; for
Q = t the bound holds as stated anyway (check A, C4).
- DIRK order 17 with 28 stages, k = 8, m = 0, Q = 1, d_8 = 9 (`../dirk/order17_28/NOTES.md`, Proposition 1 [Q]):
  *a real method has at least 18 - z positive and at least 9 - z negative weights* (z = number of zero weights, over
  all stages; this needs no assumption on stage 1 [check A]).
- DIRK order 16 with 25 stages, k = 7, m = 1, d_7 = 7 (`../dirk/order16/NOTES.md`, Section 1 [Q]): *if c_1 = 0, at
  least 15 - z_Q of the b_i Q(c_i) are positive and at least 7 - z_Q negative, for Q = 1, t, 1-t, t-a (a <= 0), a-t
  (a >= 1).*

## 2. First experiment: the stored linear tableaux (and controls)

**Program.** `defects.py FILE P` (mpmath, 120 digits) computes, for the left end (eta = 1): the signs of b ordered by
node; E_k, F_k (word columns, by graded pairs (vector, coefficient of t^k)); E^f_k, H_k (all forest stage vectors);
and for every k with 2k+1 <= P: (a) max |x^T diag(b c^j) y| over an orthonormal basis of F_k, j <= m (Lemma R: 0);
(b) inertia of diag(b Q(c)) on E_k for Q = 1, t, 1-t, t(1-t) (Corollary 4: PSD of rank k+1); (c) r_k (rank of F_k on
its live support) against the sign bound g_m of Corollary 3; (d) for d_k = 1, the sign changes of b x^2; (e) the sign
counts of Corollary 4 over Q in {1, t, 1-t, t-a, a-t (a a node outside [0,1]), t(1-t), (t-c_i)^2}, worst case printed;
(f) Corollary 5: a float LP (scipy HiGHS) for a row rho in R_m with rho_i >= margin > 0 on T = supp F_k, with the
optimal rho recomputed in mpmath. Run on the workstation (one core, under 1 minute per tableau): `batch1.sh`,
`batch2.sh`, `batch3.sh`; logs `logs/def_*.log`.

**Bugs found and fixed on the way** (all three would have produced false "violations"; the controls caught them):
(1) the live support first included zero-weight stages; (2) ranks of F_k restricted to a subset of stages were
computed by Gram-Schmidt after normalizing each restricted vector by its own size, which turns rounding noise of size
1e-84 into rank (the true rank was found with singular values, `dbg_e.py`); (3) in (f) each row was scaled by its
maximum over T, which again blew up rows that vanish on T. All results below are from the final version.

**Controls: methods of order p for all trees [N].** `s19_p12_small` (explicit, order 12), `s20_p14_smaller` (DIRK 14),
`s25_p14_small` (explicit 14), `s26_p16_small` (DIRK 16), `s29_p17_first` (DIRK 17). Lemma R holds to 1e-88 ... 1e-212
(test (a)), the forms of (b) are PSD of rank exactly k+1, H_k = F_k at every k computed, and (c), (d), (e) hold. The
Gordan LP (f) gives margin 0 (largest |rho| on T at most 2e-18) at every k. In all of them the low-degree defects lie
on zero-weight stages (r_k = 0 for k <= p/2 - 2 or so), and at the top degree r_k is 1 to 3 while d_k is 5 to 10:
F_top lives almost entirely on Z0.

**Further controls, by check B [corrected, check B].** (i) Exact rational tests [X]: on 16 methods with rational
coefficients (`../nonlinear/build/methods/order*` and rational methods of orders 5-10), Lemma R, Lemma R' and the exact
inertia hold, Corollaries 2-4 do not fail, and for Corollary 5 R_m(x o x) = 0 exactly. *But in all 16 methods H_k lies
entirely on Z0 (r = 0), so these exact tests cover only the trivial case of Corollaries 3-5* (defects on zero-weight
stages). (ii) Counterexample search [N]: random sign vectors for b, all order conditions solved by least squares and
refined by Newton in mpmath (residual < 1e-95), gave 155 full-order tableaux (explicit (5,6), (5,7), (6,8); DIRK (5,5);
implicit (5,3), (6,4); written (order, stages)), 62 of them with defects on live stages (r > 0, the nontrivial case;
the implicit ones all have r = 0). No violation of Corollaries 2, 3, 4 or 5 in any of the 155; Lemma R holds to 3e-96
or better. Corollary 4 is sharp: 44 of the 62 nontrivial tableaux have slack exactly 0 (exactly k+1+r positive or
exactly r negative weights). See `../checks/real_certificates_b/CHECK.md`, Sections 1.3 and 1.4.

**The linear tableaux [N].** Z0 is empty in all four (smallest |b_i| 1e-10 to 3e-6); every F_k (k = 3..8) is nonzero
on all stages but the first, so r_k = d_k; d_3..d_8 = 1, 2, 3, 5, 7, 9 (and d_9 = 12 at 28 stages); H_k is larger than
F_k from k = 6 on (6, 10, 16 against 5, 7, 9), as expected for tableaux that fail trees of order 7.

| tableau | P | sign changes of b by node (all stages) | b > 0 / b < 0 | (c) Cor. 2-3 | (e) Cor. 4, top degree | (f) Gordan margin, k = 3 (k = 4) [corrected, check B] |
|---|---|---|---|---|---|---|
| `lin16_s25_4` | 16 | 17 [corrected, check A] [corrected, check B] | 15 / 10 | holds for all k (e.g. k=3: r=1 <= g_9=3; k=7: 7 <= 8) | k=7, Q=t: 14 positive, 15 needed | 2.6e-4 (3.3e-6) |
| `lin16_s25_2` | 16 | 17 | 15 / 10 | holds | k=7, Q=1-t: 14 positive, 15 needed | 4.5e-4 (2.6e-7) |
| `lin17_s28_a` | 17 | 21 | 17 / 11 | holds | k=8, Q=1: 17 positive, 18 needed; k=7 also short by 1 | 9.6e-6 (0) |
| `lin17_s28_b` | 17 | 22 | 15 / 13 | holds | k=8, Q=1: 15 positive, 18 needed; k=7 short by 3 | 1.6e-3 (0) |

[corrected, check B; normalization checked by the editor] The *Gordan margin* is max over rho in R_m of
min_{i in T} rho_i / max_{all i} |rho_i|, T = supp F_k. It does not depend on a basis of R_m, and it is positive exactly
when Corollary 5 excludes the tableau. The values in the table are check B's
(`../checks/real_certificates_b/logs/lin_*.log`, float LP with the optimal row rechecked in mpmath). The values first
printed here (7.2e-4 (4.8e-6), 8.2e-4 (4.7e-7), 2.5e-5, 3.4e-3) were described as "min_T rho_i for rows normalized
to max-entry 1 over all stages", which is wrong:
`defects.py` (function `gordan`) maximizes min_T rho_i over rho = sum_l alpha_l R_l / max_i |R_l,i| with |alpha_l| <= 1,
where R_l is an orthonormal basis of R_m. That quantity depends on the basis and allows max|rho| of 2 to 4 on T, as the
logs show. Check A used the same box normalization and so reproduced the old numbers. The editor recomputed the margin
with check B's normalization by an independent script (own generation of the rows bw in mpmath, 80 digits; scipy
HiGHS LP with |rho_i| <= 1 on all stages; mpmath recheck): 2.62e-4 for `lin16_s25_4` and 9.61e-6 for `lin17_s28_a`, the
same as check B's values. The signs agree in both normalizations, so no conclusion changes. At k = 4 the margin is 0
for both 28-stage tableaux (author's and check B's logs).
So: **the sign-variation conditions of idea A (Corollaries 2 and 3) are satisfied by these tableaux with a wide
margin** (the weights change sign 17 to 22 times by node over all stages [corrected, check A] [corrected, check B];
10 or 11 changes are needed for the lowest defect), whereas
**the positivity counts at the top degree (Corollary 4) fail by 1 to 3 weights, and the Gordan test (Corollary 5) at
k = 3 finds a row of R_9 (R_10) that is positive on all 24 (27) stages carrying the cubic defect.** Both failures are
open conditions (for Corollary 5 because T stays all stages but the first in these tableaux, see Section 1
[corrected, check A] [corrected, check B]), so they exclude a neighborhood of each tableau in its family.

## 3. Are the violations forced by 25 or 28 stages?

**By counting: no [P].** Section 1 ("What these give by counting alone"): the inequalities depend only on the sign
pattern of b by node and on z = |Z0|; for 24 live stages with 15 positive and 9 negative weights, the negatives
isolated (as many alternations as these counts allow: 18), every inequality of Corollaries 2-4 holds at the dimensions
forced by 25 stages (and the same with 18 positive and 9 negative weights on 27 live stages at 28); e.g. they satisfy
n+ >= 15, n- >= 7 for Q = 1, and the remaining Q (t, 1-t, ...) only need the nodes of the right signs. A fully
alternating pattern (12 positive weights) violates Corollary 4 [corrected, check A] [corrected, check B]. So no
contradiction can come from the dimensions alone; it has to come from equalities.

**In the family: not everywhere [N].** The (16,25) family has 6 visible and 4 hidden parameters
(`../dirk/order16/NOTES.md` Section 8). I built 19 further tableaux on the workstation with the author's programs
(`o16/`, unchanged copies of `build_lin.jl` etc. except that k_3, k_4 are read from the environment; `fam16.sh`): the
13 points of `zeros_both_all.txt` with k_3, k_4 = .1, .15, and lines 1-3 with (k_3, k_4) = (-.3, .5) and (.6, -.2).
[corrected, check A] [corrected, check B] Two of these 19 files are identical to stored tableaux:
`fam16_L2_k0.1_0.15.txt` = `lin16_s25_2.txt` and `fam16_L4_k0.1_0.15.txt` = `lin16_s25_4.txt` (byte-identical, check A;
largest coefficient difference 0, check B). The stored tableaux are points of this family, so only 17 of the 19 are
new, and there are 21 distinct linear tableaux in all, not 23. The counts "of 19" below are counts of files.
All have d_3..d_8 = 1, 2, 3, 5, 7, 9; five of them (`chk_fam.sh`, `check_cat.py` copied from `../dirk/order16/`) were
checked on all 65535 words of length <= 15 (largest residual at most 1.1e-98; length 16 fails). Results (`logs/def_fam16_*.log`):
- Corollaries 2-3 hold at all 19 (14 to 20 sign changes of b by node, over all stages).
- Corollary 4 at k = 7 fails at 16 of 19 (by 1 to 4) and holds with zero slack at three (lines 3, 8, 13).
- Gordan at k = 3 (margins normalized as in Section 2, check B's values [corrected, check B]): positive margin
  (1.2e-5 to 1.5e-3; one of 2.2e-8, line 10) at the 13 points with k_3, k_4 = .1, .15, including the three that pass
  Corollary 4; margin 0 (|margin| < 3e-11 in check B's normalization, at most 1.04e-10 in the old one; no positive row
  found, and check B found an LP dual certificate to float precision [N]) at the six points with other k_3, k_4.
- Every one of the 21 distinct linear tableaux (4 stored, 17 new; 23 files) violates at least one of the two tests,
  but neither test is violated at all of them [corrected, check A] [corrected, check B].

So the real tests are useful filters (as LEADS says of its sign condition at order 12), but on this evidence they do
not exclude the (16,25) family by themselves, and a proof along these lines would have to show that some combination
of them is violated on the whole real 10-parameter family, which is a semialgebraic question of the same difficulty
as the original one. [H] The observation that the stored methods with all trees (controls) put the low-degree defects
on Z0, while the linear tableaux have no zero weights, suggests that the decisive constraint is the Z0 structure, i.e.
the counts of `../dirk/order16/NOTES.md` Sections 2 and 7 (types t6, t7: overdetermined by count [C] there), not the
signs.

**Classical order 14 with 24 and order 15 with 27.** No real tableau for linear problems is known in either case
(order 15 with 27: only modulo 31, `../one_more/order15_27c/`), so there was nothing to test. Lemma R and the
corollaries hold for explicit methods as well; for explicit order 14 (k = 6, m = 1) Corollary 4 gives at least
7 + d_6 - z_Q positive and d_6 - z_Q negative numbers b_i Q(c_i) for Q in {1, t, 1-t}.

## 4. Idea B: sums-of-squares (Positivstellensatz) certificates, a small test

**Method.** `sos_test.py`: for equations g_i = 0 with rational coefficients, find 1 + sigma + sum h_i g_i = 0 with
sigma = z^T G z a sum of squares (z = monomials of degree <= d, G PSD) and deg(h_i g_i) <= 2d; this proves that there
is no real solution (Stengle's Positivstellensatz, equality case [G. Stengle, A nullstellensatz and a
positivstellensatz in semialgebraic geometry, Math. Ann. 207 (1974) 87-97; reference supplied by check A, not verified
by either check]; the semidefinite formulation is Parrilo's and Lasserre's [P. A. Parrilo, Math. Program. Ser. B 96(2)
(2003) 293-320, doi:10.1007/s10107-003-0387-5; J. B. Lasserre, SIAM J. Optim. 11(3) (2001) 796-817,
doi:10.1137/S1052623400366802; both checked against Crossref by check A, so the earlier mark "from memory, not
verified" is removed [corrected, check A]]).
SDP with cvxpy/Clarabel, maximizing the smallest eigenvalue of G; then the h_i are rounded to rationals, sigma is
recomputed exactly, G is projected exactly onto the Gram matrices of that sigma, and an exact LDL^T factorization
decides PSD (the rounding scheme of H. Peyrl and P. A. Parrilo, Theor. Comput. Sci. 409 (2008) 269-281,
doi:10.1016/j.tcs.2008.09.025 [checked against Crossref by check A; mark "from memory" removed, corrected, check A]).
An accepted certificate is an exact identity over Q, checked by sympy.
*Monomial order of the multipliers* [corrected, check B]. The logs print each h_i as a list of coefficients without
the monomials. The order is that of `monos` in `sos_test.py`: by total degree, and within one degree by increasing
exponent tuple (e_1, ..., e_n) in the variable order of the case, so the last variable comes first. For signed2
(variables c1, c2) this is 1, c2, c1, c2^2, c1 c2, c1^2, ... (the editor read this from the code; check B found that
the printed certificates reproduce only with this order: with (1, c1, c2) at d = 1, sigma is not PSD). The logs
themselves are run output and are left unchanged; the order is stated here instead.
`realroots.py` lists all complex solutions (lex Groebner basis) as a control.

**Test cases and results [X for certified identities, N otherwise]** (`logs/sos*.log`; each SDP under 10 s):

| system | complex / real solutions | Gram size, multipliers (d) | result |
|---|---|---|---|
| 6k^2-15k+10, 2y^2-6y+5, 2x^2-7x+7, 6k^2-13k+8 (the "not real" cases of `../one_more/order14_proof*`, `../checks/order16_end`) | 2 / 0 each | 2x2, 1 (d=1) | **certified**, exact identities (quad1 needed a larger trace bound) |
| two nodes, weights (2,-1), exact to degree 2 | 2 / 0 | 3x3, 4 (d=1); 6x6, 16 (d=2) | **certified** at d = 1 and 2 |
| three nodes, weights (2,-2,1), (3,-3,1), (1,-1,1), exact to degree 3 | 4/2, 4/2, 2/2 | 4x4 to 20x20 | no certificate, correctly (real solutions exist) |
| four nodes, weights (2,-1,-1,1), exact to degree 4 | 8 / 0 (imaginary parts 0.04-0.25) | 15x15, 56 (d=2); 35x35, 246 (d=3); 70x70, 736 (d=4) | **not certified**: smallest eigenvalue of G at the optimum 3e-6 (d=2), -3e-6 (d=3), solver failure at d=4; rounding fails with denominators up to 1e9, also with centered nodes |
| four nodes, weights (3,-3,2,-1), exact to degree 4 | 0 / 0 (inconsistent over C) | as above | **not certified**: smallest eigenvalue 1e-10 at d = 2, 3, 4 (no interior point; here a Nullstellensatz certificate by exact linear algebra is the right tool) |

**Assessment [J].** The pipeline works and gives exact certificates for systems in one or two variables of degree 2,
which the project could already settle by hand. At four variables and degree 4 the semidefinite programs are small
(Gram matrices 15 to 70) and solve in seconds, but the optimal Gram matrices sit on the boundary of the PSD cone
(smallest eigenvalue 1e-6 to 1e-10), so rounding to an exact certificate fails; making it work needs higher degree,
facial reduction or a better-conditioned formulation, and I did not pursue this. For the 10 to 20 variables that a
reduction of the DIRK cases would leave, the sizes grow as binomial(n+d, d): a Gram matrix of 66 (n = 10) or 231
(n = 20) at d = 2, 286 or 1771 at d = 3, with as many coefficient equations as monomials of degree 2d (1001 or 10626
at d = 2; 8008 or 230230 at d = 3). Degree 2 is feasible with interior-point solvers; degree 3 at n = 20 is not on
this machine without exploiting structure. Since the experiment of Section 3 shows no small real system that
the real tests leave over at (16,25) or (17,28), Idea B has no target there yet.

## 5. Files, commands, jobs

All computations ran on the workstation in `~/rk_realcert/` (cores 5 and 34, one process each, `run.sh`, PIDs in
`~/rk_realcert/pids.txt`); the laptop was used only to edit files.
- `defects.py FILE P`: the tests of Section 2 (under one minute per tableau). `batch1.sh`, `batch2.sh`, `batch3.sh`:
  the runs; final logs `logs/def_*.log` (earlier versions with the bugs of Section 2 are in `~/rk_realcert/logs/v1..v4`
  on the workstation only).
- `dbg_e.py`: the check that exposed the rank bug.
- `o16/`: copies of `../dirk/order16/{build_lin,lrec,poly16,halves,lin16,half16,base,t7left}.jl`, `start14.txt`,
  `zeros_both*.txt`; only change: `lin16.jl` reads k_3, k_4 from the environment variables K3, K4 (defaults .1, .15).
  `fam16.sh`: builds the 19 family tableaux (17 new ones and copies of `lin16_s25_2`, `lin16_s25_4`; Section 3)
  (`julia --project=~/rk_julia/jlenv_ns build_lin.jl ...`, about a minute
  each) and runs `defects.py`. The tableaux are in `~/rk_realcert/methods/fam16_*.txt` (workstation only; they are
  tableaux for linear problems, not methods, and are rebuilt by `fam16.sh`). `check_cat.py` (copy of
  `../dirk/order16/check_cat.py`), `chk_fam.sh`: all words of length <= 16 for five of them.
- `sos_test.py`, `realroots.py`, `sos_batch*.sh`, `install_venv.sh` (cvxpy 1.9.4 with Clarabel, in
  `~/rk_realcert/venv`, own directory), `after.sh`: Section 4.
- Jobs: none running. The last job (`sos_batch3.sh`, PID 685740, core 34) finished; `logs/sos3.log` is its full log
  (no certificate in any of its runs).
- Home-directory paths in the Python tracebacks and warnings of `logs/sos.log`, `logs/sos2.log`, `logs/sos3.log` were
  replaced by `~` when the corrections were applied; nothing else in the logs was changed.
- Not done: the same family exploration for (17,28) (only the two stored tableaux were tested); an exact
  (interval) version of the Gordan margins, needed before using any of them as a statement about a family region.
