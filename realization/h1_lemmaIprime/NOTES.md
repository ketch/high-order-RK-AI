# Lemma I' for b = 3 and b = 4: exact tests, a sufficient condition, and reductions

Date: 2026-12-11. One AI agent. **Checked twice (`../checks/h1_lemmaIprime_a`, `../checks/h1_lemmaIprime_b`);
corrections applied.** Not peer reviewed, not formalized.

## Checks

Two independent checks, both "holds with corrections": check A = `../checks/h1_lemmaIprime_a/CHECK.md`, check B =
`../checks/h1_lemmaIprime_b/CHECK.md`. Both re-derived Lemmas 3, 4, 5, 9, Theorems 10, 11, Lemma 7, Proposition 1 and
Corollary 12 and found no gap; **Theorem 11 and Corollary 12 are [P, checked twice]**. Both recomputed the conditional
stage bounds of Section 5 with their own drivers and agree (37 orders, total gain 73; kappa = 2 alone: 36 and 69). No
number or proved statement changed. Corrections applied below, marked [corrected, check A] or [corrected, check B]:
- A1/B1: "H1m(b) implies H1 for kappa = b - 1" needs H1m(b') for all 2 <= b' <= b (Section 1).
- A2: "no monomial" is not needed in Theorem 11 and Corollary 12 (a) (Section 4).
- A3: wording of Corollary 12 (c) (only the new stages and the first down stage are listed).
- A4: remark on where the loss of Theorem 11 comes from (Section 6).
- B2: for singular pencils the missing statement is non-killability, not S_3 = S_2 alone (Status 2, Section 6).
- B3: the treatment of the special nodes in Section 2 is deterministic.
- B4: the pairs (lam, r) of the sharp examples depend on the stage order (Section 4).
- B5: check B's exact results added (Sections 2, 3); the single-prime counts of Section 3 are evidence only.

Labels: [P] proved here by hand (proof written out); [X] exact computation over Q or Q-bar; [M] computation modulo a
prime; [Q] quoted (file and place given); [H] hypothesis, not proved.
[H1N] = `../h1/NOTES.md`; [CB] = `../checks/h1_b/CHECK.md`; [G10] = `../growth10/NOTES.md`; [G14] = `../growth14/NOTES.md`.

## Status

**Lemma I' is not proved, for b = 3 or for b = 4, and H1 (x <= 2 kappa) for kappa = 2, 3 stays open. A weaker cap is
proved: x <= kappa (kappa + 1), that is x <= 6 for kappa = 2 and x <= 12 for kappa = 3 (Theorem 11) [P, checked
twice].**

1. **Lemma I' holds exactly [X]** on all examples of check B with x >= 2b - 1 (12 spaces: exA-exF and the six "gap"
   spaces; levels computed over Q-bar with all nodes), and on every space of the samples of check B's families
   tested exactly (Section 2; counts there). No counterexample for b <= 4. The b = 5 failure of [CB] is
   reproduced modulo 41 on two other spaces (levels 4, 6, 7 and 3, 6, 7).
2. **Proposition 1 [P]** (Section 3). *If the spaces R(N_c) of W\* (c running over the nodes) are independent, then
   S_3 = S_2 and S_2 != W1\*.* The condition, called (H), is equivalent to: every functional of S_2 that vanishes on W
   also vanishes on tW. (H) is weaker than Lemma I. It holds in all counterexamples to Lemma I of [CB] except exB
   [M], and in every one of the 3,239 tested spaces with 2 <= b <= 4, x >= 2b - 1 and a regular pencil [M, one prime].
   It fails when the pencil (T - cR) on Lambda is singular (exB), where Lemma I' still holds [X, M]; that case is
   not covered. **So Lemma I' for b = 3, 4 is reduced to (H) for regular pencils plus the singular case; neither is
   proved.** [corrected, check B] "The singular case" means Lemma I' for singular pencils, both parts: S_3 = S_2 **and**
   S_2 != W1\* (that is, W is not killable); S_3 = S_2 alone does not exclude a kill.
3. **Structure of a kill [P]** (Section 4). A killable state is the same as a pair of operators A, C on W1 that
   extend J and t (Lemma 3). From this:
   - the stages before the first one that does not cut W all lie in S_2, and on their span the histories form a map
     a with a^2 = 0 that commutes with the nodes (Lemmas 4, 5);
   - **Lemma 9**: if R is injective on Lambda and Lambda is spanned by the L_c, then f_0 (the lowest coefficient) is
     not a history at the node 0: there is no f in E_0 with Sf = R f_0. (For b = 2 this is the step "g = al f_0" of
     [G10] Lemma 5; the proof here is different and holds for every b.)
   - **Theorem 10**: in a killable state with gap b, at most 2b - 2 = 2 kappa stages come before the first stage
     that does not cut W. (For tableaux, L1 of `../growth13/NOTES.md` has 2 kappa + 1 for a block.)
   - **Theorem 11**: a space W with gap b >= 2 that is killable has **x <= b(b - 1) = kappa (kappa + 1)**
     (stated first for W without monomial; that hypothesis is not needed [corrected, check A]):
     2, 6, 12 for b = 2, 3, 4. For b = 2 this is H1 ([G10] Lemma 5, proved again here in the closure model). For
     b = 3 the count of `../growth13` now uses 7 in effect ([G14] Section 1), so 6 is new. H1 would be 4 and 6.
   - **Reduction to the threshold** (Lemma 7): if H1 holds in the model for all gaps b' with 2 <= b' < b, then H1 for
     b follows from the single case x = 2b - 1. So H1 for kappa = 2 follows from: no W without monomial with x = 5
     and dim Q_1(W) = 8 is killable; such a kill would consist of 4 new stages, a down stage, 1 new stage, or of
     3 new stages, a down stage, 2 new stages (Corollary 12).
4. **Stage bounds that follow from Theorem 11** [X, computed with `../growth14/gains.py`'s functions, and recomputed by
   both checks with the same result; Theorem 11 is now checked twice] (Section 5): with the caps (2, no beta later) <= 6 and (3, no beta later) <= 12,
   N(3,2) = 20, N(3,3) = 27, N(4,2) = 34, and the lower bound improves at 37 orders from 46 on (total gain 73):
   128, 133, 136 at orders 46-48; 259 at 80; 351 at 100 (now 127, 131, 135; 258; 349). The cap for kappa = 2 alone
   gives 36 orders and a total gain of 69, as in the row "cap (2, no beta later) <= 6" of [G14] Section 1.
5. Where the obstruction is (Section 6): to go from 6 to 4 for kappa = 2 one has to exclude the two forms of
   Corollary 12 and the form "4 new, down, 2 new" (x = 6). The linear algebra used here does not do it; it needs more
   properties of polynomials (orders at 0, degrees), for example in the form (H) at (x, b) = (5, 3).

## 1. Setting and notation

As in [H1N] Section 4. F is a field of characteristic 0. J = integral from 0, t = multiplication by t on polynomials
that vanish at 0; tJ - Jt = J^2. W is a space of such polynomials, x = dim W >= 1, W1 = Q_1(W) = W + JW + tW,
b = dim W1 - x ("gap"). "No monomial" means that W contains no t^a.
Functionals on W1: R f = f|W, S f = f(J .)|W, T f = f(t .)|W (maps W1\* -> W\*). (R, S, T) is injective on W1\*.
K = ker R = W^perp, Lambda = ker S = (JW)^perp, H = (W + tW)^perp (a subspace of K).
E_c = ker(T - cR) = ((t - c)W)^perp, G_c = ker(S + T - cR), L_c = Lambda cap E_c, N_c = {f in E_c: Sf in R(L_c)}.
A *stage functional* at the node c with history g: f in E_c, Sf = Rg, g in G_c.
S_0 = 0, S_(r+1) = S_r + (span of the stage functionals with history in S_r). S_1 = sum of the L_c, S_2 = sum of the N_c
([H1N] Step 1 [Q]). W is *killable* if S_infinity = W1\*. The *pencil* is (T - cR) restricted to Lambda; it is
*singular* if L_c != 0 for every c, otherwise *regular*. A *node* is a c with L_c != 0 (N_c != 0 only at nodes).
f_0 = the coefficient of t^o on W1, o the lowest order at 0 in W; f_0 lies in L_0 ([G10] Lemma 1 (ii)).

Two facts used several times [P]:
- (F0) **L_c cap K = 0, so R is injective on each L_c.** An l in L_c cap K vanishes on W, on JW and on (t - c)W, hence
  on W + JW + tW = W1.
- (F1) E_c cap K = (W + (t - c)W)^perp = H for every c.

**Lemma I'** [H] ([CB] Correction 6(a)): for b >= 2, x >= 2b - 1 and W without monomial, S_3 = S_2 and S_2 != W1\*.
It is false for b = 5 ([CB], [M]). **H1 in the model**, written H1m(b): no W without monomial with gap b and x >= 2b - 1 is
killable. Lemma I' for b implies H1m(b). [corrected, checks A and B] H1 for kappa = b - 1 in tableaux follows from
**H1m(b') for all 2 <= b' <= b** ([G14] 3.1, [H1N] Section 0 and Step 0 [Q]): Step 0 passes from W1 to Q_1(W), which can
lower the gap to some b' <= b, and x >= 2b - 1 >= 2b' - 1. With Theorem 6 (H1m(2)), H1 for kappa = 2 needs H1m(3), and
H1 for kappa = 3 needs H1m(3) and H1m(4). (The first version said "H1m(b) implies H1 for kappa = b - 1".)

## 2. Lemma I' tested exactly [X]

`exact_levels.py` computes the levels S_1, S_2, ... exactly over Q-bar, with all nodes. The linear algebra is over Q
(Fractions; helpers of check B's `lemi.py`). All nodes are covered as in check A of growth14
(`../checks/growth14_a/exact_closure.py`, whose helper functions are imported): the generic nodes by n + 1 random
rational c, the special nodes as the roots of the gcd of two random r x r determinants of the system matrix M(c),
each irreducible factor being treated in the field Q[c]/(factor).

Positive controls (spaces known to be killable must show three levels and a full closure): `ctrl3`, `ctrl4` (b = 2,
x = 2): levels 2, 3, 4 of 4; `sharp6`, `sharp8` (b = 3, x = 4): 3, 5, 7 of 7; `sharp12` (b = 4, x = 6): 4, 7, 10 of 10.
All as expected (`logs/ex_exact.log`).

**Examples of [CB]** (`../checks/h1_b/ex/`, `logs/ex_exact.log`), all with x >= 2b - 1:

| space | x | b | exact levels | closure / x + b | rank on W / x |
|---|---|---|---|---|---|
| exA | 7 | 4 | 3, 5 | 5 / 11 | 4 / 7 |
| exB (pencil singular, H_J fails) | 7 | 4 | 3, 4 | 4 / 11 | 2 / 7 |
| exC | 5 | 3 | 3, 4 | 4 / 8 | 3 / 5 |
| exD | 8 | 3 | 3, 4 | 4 / 11 | 3 / 8 |
| exE | 8 | 4 | 4, 6 | 6 / 12 | 5 / 8 |
| exF | 7 | 4 | 3, 5 | 5 / 11 | 4 / 7 |
| gap, xi = 1, 2, k = 7, 9, 11 (six spaces) | 5, 7, 9 | 3 | 3, 4 | 4 / x + 3 | 3 / x |

So **in all of check B's counterexamples to Lemma I the closure stops at level 2 exactly over Q-bar** [X]; before, this
was known modulo primes only.

**Samples of check B's families** (`fam_exact.py`, same generators as `../checks/h1_b/run_fam.py`; spaces with
2 <= b <= 5, x >= 2b - 1, no monomial; workstation). Seven runs, 2,314 spaces
(the runs use different seeds; a space may occur in two runs):

| run (log in `logs/`) | b = 2 | b = 3 | b = 4 | b = 5 | more than two levels | killed |
|---|---|---|---|---|---|---|
| backchain, k = 8..13, seed 11 (`fx_backchain_partial.log`; stopped by me after 651 spaces) | 314 | 274 | 63 | 0 | 0 | 0 |
| backchain, k = 8..12, seed 41, b <= 4 (`fx_backchain2.log`) | 253 | 209 | 38 | - | 0 | 0 |
| backsharp, k = 6..12, seed 12 (`fx_backsharp_partial.log`; stopped by me after 272 spaces) | 103 | 93 | 55 | 21 | 0 | 0 |
| backsharp, k = 6..12, seed 42, b <= 4 (`fx_backsharp2.log`) | 167 | 165 | 69 | - | 0 | 0 |
| pointmix, k = 7..12 (`fx_pointmix.log`) | 85 | 87 | 48 | 0 | 0 | 0 |
| sparsepoly, k = 7..11 (`fx_sparsepoly.log`) | 34 | 65 | 21 | 0 | 0 | 0 |
| backward, k = 7..12 (`fx_backward.log`) | 110 | 37 | 3 | 0 | 0 | 0 |
| total | 1,066 | 930 | 297 | 21 | 0 | 0 |
| of these with a second level (S_2 != S_1) | 123 | 223 | 170 | 10 | | |

**So Lemma I' holds exactly over Q-bar in all 930 spaces with b = 3 and all 297 spaces with b = 4 of these samples**
(and in the 21 with b = 5; the b = 5 failure is rare and did not occur among them). Most spaces have only one level;
the rows "with a second level" count the spaces where the statement S_3 = S_2 is not empty of content.
Limits: these are samples of the families of [CB], which were built to contain counterexamples to Lemma I; other kinds
of spaces are not covered. [corrected, check B] The treatment of the special nodes is not probabilistic: every c at
which the rank of M(c) drops is a root of every r x r minor, hence (Cauchy-Binet) of det(P M(c) Q) for all P, Q, so a
nonzero random determinant can only add roots, never lose one (the program stops if a determinant vanishes identically;
it did not happen). For the generic part, r + 1 distinct points suffice (r = generic rank). (The first version called
this step probabilistic.)

**Check B's exact results** [X, check B; `../checks/h1_lemmaIprime_b/CHECK.md` Section 2]. Check B's own exact closure
program (`xclos.py`, written independently) reproduces the levels of all 12 examples and 5 controls, and of all 2,314
family spaces line by line (0 mismatches). In addition:
- **(H) holds exactly in all 2,314 family spaces** (no singular pencil occurs in them), and in exA, exC, exD, exE, exF
  and the gap spaces; it fails exactly in exB and in the five killable controls.
- New exact samples of check B (272 spaces of `backchain` at k = 12..14, and 601 spaces of a family with algebraic
  nodes): no space with b <= 4 has a third level or is killed, and (H) holds in all of them.
- **The b = 5 failure of Lemma I' is exact over Q-bar**: three spaces with x = 9, b = 5 have levels 4, 6, 7 / 3, 6, 7 /
  4, 6, 7, closure 7 < 14, (H) false (a fourth was found in the new sample).
- Counts at the single prime 41 can mislead: in 21 of 2,589 spaces of [CB]'s families the levels modulo 41 are larger
  than the exact ones (bad reductions), and in 203 of 601 spaces with algebraic nodes they are smaller (nodes not in
  F_41).

## 3. A sufficient condition for Lemma I'

**Condition (H).** For every finite set of distinct nodes xi and elements beta_xi in N_xi:
if sum beta_xi vanishes on W, then every beta_xi vanishes on W. (The subspaces R(N_xi) of W\* are independent.)

Lemma I of [H1N] asks, in addition, that R be injective on each N_xi. That part fails in the counterexamples of
[CB]; (H) does not ask for it.

**Proposition 1 [P].** *Let W be any space of polynomials vanishing at 0, W1 = Q_1(W).*
(i) *(H) holds if and only if S_2 cap K is contained in H = (W + tW)^perp.*
(ii) *If (H) holds, then S_3 = S_2, and S_2 != W1\* (if W != 0). So W is not killable.*

*Proof.* (i) Let (H) hold and kappa in S_2 cap K, kappa = sum beta_xi with beta_xi in N_xi. By (H) each beta_xi lies in
E_xi cap K = H (F1). Conversely let S_2 cap K lie in H and let kappa = sum beta_xi vanish on W. For j >= 0 put
kappa_j = sum xi^j beta_xi, an element of S_2. R kappa_(j+1) = sum xi^(j+1) R beta_xi = sum xi^j T beta_xi = T kappa_j.
kappa_0 = kappa is in S_2 cap K, hence in H, so T kappa_0 = 0 and kappa_1 is in S_2 cap K. By induction all kappa_j are in K:
sum xi^j R beta_xi = 0 for all j. The xi are distinct (Vandermonde), so every R beta_xi = 0.

(ii) Let f be a stage functional at c with history g in S_2 cap G_c. Write g = sum over a finite set Xi of nodes of
h_xi, h_xi in N_xi, and choose l_xi in L_xi with S h_xi = R l_xi. If c is not in Xi, add it with h_c = l_c = 0. Since
T h_xi = xi R h_xi,

    0 = (S + T - cR) g = R sum beta_xi,   beta_xi = l_xi + (xi - c) h_xi  (an element of N_xi, since L_xi is in N_xi).

By (H), R beta_xi = 0 for every xi.
- xi = c: R l_c = 0, so l_c = 0 by (F0). Then S h_c = 0, and h_c lies in Lambda cap E_c = L_c.
- xi != c: R h_xi = - R l_xi / (xi - c).
Put phi = f + sum over xi != c of [ h_xi / (xi - c) + l_xi / (xi - c)^2 ]. Then
S phi = Rg + sum_(xi != c) R l_xi / (xi - c) = R h_c + sum_(xi != c) [R h_xi + R l_xi / (xi - c)] = R h_c, and
(T - cR) phi = 0 + sum_(xi != c) [ R h_xi + R l_xi / (xi - c) ] = 0 (using (T - cR) h_xi = (xi - c) R h_xi and
(T - cR) l_xi = (xi - c) R l_xi). So phi is in E_c with S phi in R(L_c): phi is in N_c. Hence f = phi - (an element of S_2)
is in S_2, and S_3 = S_2.
If S_2 = W1\*, then K = S_2 cap K is contained in H by (i), so K = H, dim(W + tW) = x and tW = W, which is impossible
for W != 0 (degrees). QED

Remarks.
- The proof shows what a level-3 functional needs: an element kappa = sum beta_xi of S_2 that vanishes on W but not
  on tW. In the sharp (killable) examples it is a combination of e_1, I_1(xi_i), I_0(xi_i) that vanishes on W. In the
  counterexamples to Lemma I of [CB] the elements of S_2 cap K are single h in N_xi that vanish on W + tW, and they
  create nothing; this explains the remark at the end of [CB] Correction 6(a).
- If the pencil is singular, (H) fails for trivial reasons (infinitely many nonzero R(N_c) in W\*). Proposition 1 then
  says nothing. In exB and in the one such space with x >= 2b - 1 found here (b = 4, x = 9, k = 13) the closure still
  stops at level 2 [X for exB, M for the other].
- The converse of (ii) is false as stated, because of the singular pencils. For regular pencils it held in the one
  sample that includes x < 2b - 1 [M] (`logs/hom_backchain_41_all.log`, 402 spaces with x >= 2, prime 41):

  | pencil | (H) | closure | x < 2b - 1 | x >= 2b - 1 |
  |---|---|---|---|---|
  | regular | holds | stops at S_2 | 83 | 270 |
  | regular | fails | level 3 occurs | 12 | 1 (b = 5) |
  | singular | fails | stops at S_2 | 35 | 1 (b = 4) |

  So in this sample, for regular pencils, (H) fails exactly where level 3 occurs, and all 36 singular pencils stop at
  S_2. Neither statement is proved [H].

**Tests of (H)** [M, prime 41] (`hom.py`, logs `logs/hom_*.log`; spaces with x >= 2b - 1, no monomial; "stops" means
that the closure stops at S_2):

| family (log) | b = 2 | b = 3 | b = 4 | b = 5 |
|---|---|---|---|---|
| backchain (`hom_backchain_41.log`, `_41b.log`) | 848, all (H) | 677, all (H) | 171, all (H) | 3 (H); **1 not (H), level 3 occurs** |
| backsharp | 193, all (H) | 190, all (H) | 92, all (H) | 25, all (H) |
| pointmix | 193, all (H) | 211, all (H) | 96, all (H) | - |
| sparsepoly | 83, all (H) | 163, all (H) | 54, all (H) | - |
| backchain, another seed, all x (`hom_backchain_41_all.log`), part x >= 2b - 1 | 140, all (H) | 107, all (H) | 21 (H); 1 not (H): singular pencil, stops | 2 (H); 1 not (H), level 3 |

- In all 3,402 logged spaces, "(H) and level 3" never occurs (as Proposition 1 says).
- For 2 <= b <= 4 and x >= 2b - 1: (H) holds in 3,239 of 3,240 spaces; the exception has a singular pencil. (The two
  backchain runs with different seeds may contain some spaces twice.)
- b = 5: (H) fails in two spaces (k = 13, x = 9; four and three nodes; sum of dim R(N_c) = 5, dim of the sum = 4), and
  level 3 occurs there (levels 4, 6, 7 and 3, 6, 7). This reproduces the failure of Lemma I' for b = 5 of [CB] on other spaces.
- Examples of [CB] (`logs/hom_ex.log`, primes 41 and 53): (H) holds in exA, exC, exD, exE, exF and the six gap spaces;
  it fails in exB (singular) and in the killable controls and sharp examples (as it must).
These counts are modulo one prime, and a test over F_41 sees only the nodes in F_41.
[corrected, check B] They are evidence only [M] and are used in no proof: check B found that single-prime results at 41
can be wrong in both directions (Section 2, last item), so a few entries of the table may be artifacts. The exact
statement is check B's: (H) holds exactly in all 2,314 spaces of the exact family samples [X].

## 4. The structure of a kill

Unless a statement says otherwise, in this section W has no monomial and is killable: S_infinity = W1\*, m = x + b.
Lemmas 2 and 9 do not assume a kill; Lemmas 3-5 and Theorem 10 do not use the condition on monomials.

**Lemma 2 [P]** (no kill assumed). (i) *dim L_c <= b - 1 for every c.* (ii) *If dim L_0 = b - 1 and x >= 2, there is no
f in E_0 with Sf = R f_0.*

*Proof.* (i) L_c = (JW + (t - c)W)^perp, and both summands have dimension x. If dim L_c = b, then JW = (t - c)W, so for
every w in W the polynomial ((t - c)w)' lies in W. The operator w -> ((t - c)w)' has the eigenvectors (t - c)^j with the
distinct eigenvalues j + 1, so W is spanned by some (t - c)^j. For c != 0 these do not vanish at 0; for c = 0 they are
monomials. Contradiction.
(ii) ([G10], proof of Lemma 5, case g = al f_0.) dim(JW + tW) = x + 1, so G = {w in W: Jw in tW} has dimension x - 1.
For w in G, f_0(w) = f(Jw) = 0, because f kills tW. So G is the space of all w in W of order > o. For w in G,
(Jw)/t lies in W and has the order of w, so it lies in G. The operator w -> (Jw)/t multiplies t^j by 1/(j + 1), so G
is spanned by monomials, and G != 0. Contradiction. QED

Tests [M, prime 41]: (i) holds in all 3,402 logged spaces (`check_facts.py`, `logs/check_facts.log`). (ii) holds in
all 427 spaces tested with dim L_0 = b - 1 (`test_f0.py`, `logs/test_f0.log`). The hypothesis dim L_0 = b - 1 is needed:
among 776 spaces with dim L_0 < b - 1 such an f exists in 67. So the analog of "f_0 is not a history" is false for
b >= 3 in general (also exF: dim L_0 = 1, dim N_0 = 2).

**Lemma 3 [P] (operators).** *There are a basis f_1, ..., f_m of W1\*, nodes c_i, and linear maps a, gamma of W1\* with*
- *gamma f_i = c_i f_i, and a f_i in M_(i-1), where M_i = span(f_1, ..., f_i);*
- *(K1) R gamma = T, (K2) R a = S, (K3) Z = a^2 + gamma a - a gamma maps W1\* into K.*

*(Dually: the transposed maps A, C on W1 satisfy A = J and C = t on W, (A^2 + AC - CA)W = 0, C is diagonal and A
strictly triangular in one basis. Conversely such A, C make W killable.)*

*Proof.* Choose a basis of S_1 consisting of stage functionals with history 0, extend it to a basis of S_2 by stage
functionals with history in S_1, and so on. This gives f_i, each a stage functional at some c_i with a history g_i in
M_(i-1). Put a f_i = g_i and gamma f_i = c_i f_i. (K1) is f_i in E_(c_i); (K2) is S f_i = R g_i; and
R Z f_i = S g_i + T g_i - c_i R g_i = 0 because g_i is in G_(c_i). QED

**Lemma 4 [P] (algebra).** *Let P be a subspace of W1\* with a P in P, gamma P in P and Z = 0 on P. Then a^2 = 0 and
a gamma = gamma a on P; P is the direct sum of P_c = {f in P: gamma f = c f}; and P_c is contained in N_c, with
a P_c in P_c cap L_c. In particular P is in S_2.*

*Proof.* The spaces P cap M_i are invariant under gamma, and a maps P cap M_i into P cap M_(i-1). Since gamma is
diagonalizable, P has a basis p_1, p_2, ... of eigenvectors of gamma (gamma p_j = d_j p_j) such that every P cap M_i is
spanned by an initial part of it. Then a p_j = sum_(l<j) al_(jl) p_l, and Z p_j = 0 reads
(d_j - d_l) al_(jl) = sum_(l<i<j) al_(ji) al_(il) for l < j. By induction on j - l: (1) al_(jl) != 0 only if d_j = d_l, and
(2) the right side is 0. Indeed, by (1) for smaller differences a product al_(ji) al_(il) != 0 needs d_j = d_i = d_l.
If d_j != d_l the right side is therefore 0 and al_(jl) = 0. If d_j = d_l the left side is 0. So a^2 = 0, and a preserves
the eigenspaces of gamma. For f in P_c: T f = R gamma f = c R f, so f is in E_c; a f is in P_c, S(a f) = R a^2 f = 0, so
a f is in Lambda cap E_c = L_c; and S f = R(a f). QED

**Lemma 5 [P] (the first block).** *Let f_1, ..., f_i be independent on W (R injective on M_i). Then Z = 0 on M_i, so
Lemma 4 applies to P = M_i, and*

    i = dim(M_i cap Lambda) + rank(a on M_i) <= 2 dim(M_i cap Lambda) <= 2 (dim(W + JW) - x) <= 2b.

*Proof.* Z(M_i) lies in M_i cap K = 0 by (K3). ker(a on M_i) = M_i cap Lambda: if a f = 0 then S f = 0; if S f = 0 then
R(a f) = 0 and a f in M_i gives a f = 0. The image of a lies in the kernel (a^2 = 0). R is injective on M_i cap Lambda, and
dim R(Lambda) = b - dim(Lambda cap K) = dim(W + JW) - x. QED

(A bound of this kind for tableaux is L1 of `../growth13/NOTES.md`: 2 kappa + 1 new stages in a block. Lemma 5 is the
statement in the closure model, with the structure of the block.)

**Theorem 6 [P] (H1m(2)).** *If b = 2 and W has no monomial, then W is not killable for x >= 3.*

*Proof* (that of [G10] Lemma 5). Take f_i, a, gamma as in Lemma 3. Call stage i *new* if f_i is not in M_(i-1) + K, and
*down* otherwise. With W(i) = W cap ker f_1 cap ... cap ker f_i and W1(i) defined in the same way,
Q_1(W(i)) is in W1(i) (for w in W(i) and l <= i: f_l(tw) = c_l f_l(w) = 0 and f_l(Jw) = (a f_l)(w) = 0). A down stage
before W is killed would give dim Q_1(W(i)) <= dim W(i) + 1 with W(i) != 0, so W(i) = t^d P_n ([G10] (Q4) [Q]), which
contains a monomial. So the first x stages are new, and Lemma 5 gives x = lam + r with lam = dim(M_x cap Lambda) <= 2 and
r = rank(a) <= lam. As x >= 3: lam = 2, so Lambda is in M_x, R is injective on Lambda, and Lambda is the sum of its
gamma-eigenspaces, which lie in spaces L_c. By Lemma 2 (i) each L_c has dimension <= 1, so Lambda = L_(c_1) + L_(c_2)
with c_1 != c_2, spanned by l_1, l_2. Write f_0 = al l_1 + be l_2; T f_0 = 0 and the injectivity of R on Lambda give
al c_1 = be c_2 = 0, so one node is 0 and f_0 spans its L. So Lambda = <f_0> + <f_X>, X != 0, and L_c = 0 for all other c
(the same computation for an l in L_c). The image of a is invariant under gamma and does not contain f_0 (Lemma 2 (ii)). So r = 1,
x = 3, and M_3 = <f_0, f_X, psi> with a psi = f_X.
Stage 4: g = a f_4 is in M_3, and Z f_4 = (a + gamma - c_4) g lies in M_3 cap K = 0. Split g into its components g_xi in
(M_3)_xi: (a + xi - c_4) g_xi = 0. For xi != c_4 the map a + (xi - c_4) is invertible (a is nilpotent), so g_xi = 0. For
xi = c_4, a g_xi = 0, so g is in L_(c_4). Hence f_4 is in N_(c_4). If g = 0, f_4 is in L_(c_4), which is in Lambda, in M_3.
If c_4 = 0 and g = al f_0 != 0: impossible by Lemma 2 (ii). If c_4 = X and g = al f_X: f_4 - al psi is in E_X cap Lambda =
L_X, in M_3. So f_4 is in M_3 in every case, but m = 5. Contradiction. QED

**Lemma 7 [P] (reduction to the threshold).** *Let b >= 3 and assume H1m(b') for all 2 <= b' < b. If some W without
monomial with gap b and x >= 2b - 1 is killable, then some W_0 without monomial with gap b and x = 2b - 1 is killable.*

*Proof.* Take the f_i of Lemma 3 and W(i), W1(i) as in the proof of Theorem 6. The restrictions of f_j, j > i, to W1(i)
are stage functionals for (W(i), W1(i)) with histories in the span of the earlier restrictions (the f_l with l <= i
vanish on W1(i)), and they span W1(i)\*. So (W(i), W1(i)) is killed, and by [H1N] Step 0 [Q] so is
(W(i), Q_1(W(i))), whose gap b_i satisfies 2 <= b_i <= dim W1(i) - dim W(i) while W(i) != 0 ([G10] (Q4)). Each
stage lowers dim W1(i) by one, and dim W(i) by one (new) or zero (down). If a down stage came at a state with
dim W(i) >= 2b - 1, then b_i <= b - 1 afterwards, and H1m(b_i) would give dim W(i) <= 2 b_i - 2 <= 2b - 4. So the first
x - (2b - 1) stages are new. For i = x - (2b - 1): dim W(i) = 2b - 1, b_i <= b, and b_i < b is excluded in the same way.
So W_0 = W(i) has gap b, x = 2b - 1 and is killable. QED

**Lemma 9 [P] (f_0 is not a history).** (No kill assumed; W any space of polynomials vanishing at 0, W != 0.)
*Assume that R is injective on Lambda and that Lambda is spanned by the spaces L_c. Then there is no f in E_0 with
Sf = R f_0.*

*Proof.* Let e = (o + 1) times the coefficient of t^(o+1), a functional on W1. For w in W with lowest coefficient
w_o = f_0(w): e(Jw) = w_o and e(tw) = (o + 1) w_o. So S e = R f_0 and T e = (o + 1) R f_0. Let f be in E_0 with
Sf = R f_0, and chi = f - e. Then S chi = 0, so chi is in Lambda, and T chi = T f - T e = -(o + 1) R f_0 (T f = 0 because
f is in E_0). Write chi = sum of chi_c with chi_c in L_c. Then T chi = sum c R chi_c, so R(sum c chi_c + (o + 1) f_0) = 0, and
since R is injective on Lambda, sum c chi_c + (o + 1) f_0 = 0. The sum of the L_c is direct: if sum l_c = 0, then
0 = T sum l_c = R sum c l_c, so sum c l_c = 0, and so on with c^j; Vandermonde gives l_c = 0. f_0 lies in L_0. The
component in L_0 of the relation is (o + 1) f_0 = 0. But f_0 != 0 on W. QED

Tests [M, prime 41]. `test_f0.py` (`logs/test_f0b.log`): in all 448 spaces where the hypotheses of Lemma 9 hold
(H_J and sum of dim L_c = b) there is no such f; in the 755 others, f exists in 67 (so the test can fail).
Consequence S(N_0) != R(L_0) on the logs of `hom.py`: it holds in all 1,620 spaces with the hypotheses, and
S(N_0) = R(L_0) occurs in 70 spaces without them.

**Theorem 10 [P] (the first block has at most 2b - 2 stages).** *Let W1 = Q_1(W) with gap b >= 1 be killable, with
f_i, a, gamma as in Lemma 3. If R is injective on M_n, then n <= 2b - 2.* (No condition on monomials.)

*Proof.* Let R be injective on M_n and n >= 2b - 1. By Lemma 5, n = lam + r with lam = dim(M_n cap Lambda) <= dim Lambda = b
and r = rank(a on M_n) <= lam. So lam = b and r >= b - 1: Lambda is contained in M_n, R is injective on Lambda, and Lambda
(the kernel of a on M_n) is invariant under gamma, which commutes with a there (Lemma 4). An eigenvector l of gamma in
Lambda, gamma l = c l, has T l = c R l, so it lies in L_c. So Lambda is spanned by the L_c, and Lemma 9 applies:

    (*) there is no f in E_0 with Sf = R f_0.

Also gamma f_0 = 0: write f_0 = sum l_c with l_c in L_c cap M_n; 0 = T f_0 = R sum c l_c gives l_c = 0 for c != 0.
The image a(M_n) lies in Lambda and is invariant under gamma.
*If f_0 is in a(M_n):* f_0 = a u, and the component u_0 of u in the eigenspace of 0 has a u_0 = f_0 (a preserves the
eigenspaces). u_0 is in E_0 (Lemma 4) and S u_0 = R a u_0 = R f_0, against (\*). In particular r = b is impossible. So
r = b - 1, n = 2b - 1, and a(M_n) is a hyperplane of Lambda that does not contain f_0.
*Stage n + 1* exists (m = x + b > n, since n <= x). Let c be its node and g = a f_(n+1), an element of M_n.
Z f_(n+1) = (a + gamma - c) g lies in M_n cap K = 0. For the components g_xi of g in the eigenspaces of gamma on M_n:
(a + xi - c) g_xi = 0. If xi != c, then a + (xi - c) is invertible (a^2 = 0), so g_xi = 0. If xi = c, then a g_c = 0. So
g lies in Lambda, gamma g = c g, and g is in L_c.
g is not in a(M_n): if g = a u with u in M_n, we may take u in the eigenspace of c; then f_(n+1) - u is in E_c and
S(f_(n+1) - u) = Rg - R a u = 0, so f_(n+1) - u is in L_c, in Lambda, in M_n, and f_(n+1) would be in M_n.
So Lambda = a(M_n) + <g>, and f_0 = a u + al g with al != 0 (al = 0 was excluded above). If c != 0, the component of
this equation in the eigenspace of 0 is f_0 = a u_0, excluded above. So c = 0 and f_0 = a u_0 + al g with u_0 in the
eigenspace of 0. Then f' = al f_(n+1) + u_0 is in E_0 and S f' = al R g + R a u_0 = R f_0, against (\*). QED

For b = 2 and W without monomial this gives Theorem 6 again (two new stages at most, and a down stage would give a
monomial). In the killable sharp examples the bound is attained: `sharp6`, `sharp8` (b = 3) have dim S_2 = 5 with
rank 4 on W, and `sharp12` (b = 4) has dim S_2 = 7 with rank 6 [X, `logs/ex_exact.log`].

Test of Lemmas 3-5 and Theorem 10 on kills [M, primes 41 and 53] (`kill_ops.py`, `logs/kill_ops.log`): for the five
killable examples (`ctrl3`, `ctrl4`, `sharp6`, `sharp8`, `sharp12`) the program builds a stage basis (functionals that
cut W first), the matrices of a and gamma, and checks (K1)-(K3) on W1\*, and Z = 0, a^2 = 0, a gamma = gamma a,
n = lam + r on the first block. All hold; the first block has n = 2, 2, 4, 4, 6 = 2b - 2 stages, with
(lam, r) = (2, 0), (2, 0), (3, 1), (3, 1), (4, 2). No killable example with x > 2b - 2 is known, so Theorem 11 itself
cannot be tested on a kill beyond this.
[corrected, check B] These pairs (lam, r) belong to the stage basis that the program happened to build. Other valid
stage orders of the same examples give (2, 2) for b = 3 and (3, 3) for b = 4; n = lam + r = 2b - 2 in every case.

**Theorem 11 [P, checked twice] (a cap for every gap).** *Let W have no monomial, W1 = Q_1(W), gap b >= 2. If W is killable, then
x <= b(b - 1).* So x <= 2, 6, 12 for b = 2, 3, 4.

[corrected, check A] **The hypothesis "no monomial" is not needed** [P, check A]: a space W != 0 with gap 1 is never
killable. Its first stage functional has history 0, so it lies in some L_c, on which R is injective (F0); so the first
block has n >= 1, while Theorem 10 with b = 1 gives n <= 2b - 2 = 0. Hence in the induction below b'' >= 2 holds for
every killable W(n) != 0 without (Q4). So: *if W1 = Q_1(W) has gap b >= 2 and W is killable, then x <= b(b - 1).*
Corollary 12 (a) does not need "W has no monomial" either.

*Proof.* Induction on b. Take the f_i of Lemma 3 and W(i), W1(i) as in the proof of Theorem 6. Let n be the largest
index with R injective on M_n. Then n <= 2b - 2 (Theorem 10). If n = x we are done. Otherwise stage n + 1 does not cut
W: W(n+1) = W(n) != 0, and dim W1(n+1) - dim W(n) = b - 1. As in the proof of Lemma 7, (W(n), Q_1(W(n))) is
killable, with a gap b'' <= b - 1, and b'' >= 2 because W(n) has no monomial ((Q4)). For b = 2 this is impossible, so
x = n <= 2. For b >= 3 the induction hypothesis gives x - n = dim W(n) <= b''(b'' - 1) <= (b - 1)(b - 2), and
x <= 2b - 2 + (b - 1)(b - 2) = b(b - 1). QED

**Corollary 12 [P, checked twice].** (a) *(Tableaux.) Under the hypotheses of H1 ([G14] Section 2: one end of a minimal tableau,
2(k+1) <= p, F_(k+2) exhausted at s), x(s) <= kappa (kappa + 1) with kappa = b(s) - 1: x(s) <= 6 for kappa = 2 and
x(s) <= 12 for kappa = 3.* Proof: by [G14] 3.1 and [H1N] Section 0 [Q], the entries f_i of the later stages satisfy
(a)-(c) and span W1\*, so (W, W1) is killed in the model, and W has no monomial; by [H1N] Step 0 [Q] (W, Q_1(W)) is
killable, with a gap b' between 2 and b(s). Theorem 11 gives x <= b'(b' - 1) <= b(s)(b(s) - 1).
(b) *H1m(3) holds if and only if no W without monomial with x = 5 and dim Q_1(W) = 8 is killable; if H1m(3) holds,
H1m(4) holds if and only if no W without monomial with x = 7 and dim Q_1(W) = 11 is killable* (Theorem 6, Lemma 7).
So Lemma I', or (H) together with the singular case, is needed only for (x, b) = (5, 3) and (7, 4).
(c) *Let W have no monomial, b = 3, and be killable with x >= 5. Then S_2 contains a functional that vanishes on W and
not on tW (Proposition 1), and the stages are: for x = 5, four new stages, a down stage, one new stage; or three new
stages, a down stage, two new stages; for x = 6, four new stages, a down stage, two new stages. The state after the
down stage has gap 2, and its two-dimensional case is the extremal case of Theorem 6.* (Theorems 6, 10 and the proof
of Theorem 11; "five new stages first" is excluded by Theorem 10.)
[corrected, check A] These patterns list only the new stages and the **first** down stage. A kill has x new stages and
b down stages in all; the other b - 1 = 2 down stages come later, interleaved with the last new stages.

## 5. Stage bounds that follow from Theorem 11 [X]

`gains_caps.py` imports the functions of `../growth14/gains.py` (count of `../growth13/count13.py`, stage bounds of
`bounds13.py`, never below `figures/lower_bounds.txt`) and adds the caps of Corollary 12 (a) as
`caps={(kappa, True): kappa (kappa + 1)}`. Logs: `logs/gains_cap2_6.log`, `logs/gains_cap2_6_cap3_12.log`,
`logs/gains_allkappa.log`.

| caps | N(3,2) | N(3,3) | N(3,4) | N(4,2) | N(4,3) | N(5,2) | orders improved | sum of gains |
|---|---|---|---|---|---|---|---|---|
| none (now) | 21 | 28 | 35 | 36 | 46 | 55 | | |
| (2, no beta later) <= 6 | 20 | 27 | 34 | 35 | 45 | 54 | 36 | 69 |
| and (3, no beta later) <= 12 | 20 | 27 | 34 | 34 | 44 | 53 | 37 | 73 |
| all kappa: kappa (kappa + 1) | 20 | 27 | 34 | 34 | 44 | 52 | 37 | 73 |

With the caps for kappa = 2 and 3 (order: now -> new): 46: 127 -> 128, 47: 131 -> 133, 48: 135 -> 136, 64: 192 -> 193,
65: 196 -> 198, 66: 200 -> 201, 68: 208 -> 209, 69: 212 -> 214, 70: 216 -> 217, 72: 224 -> 225, 73: 228 -> 230,
74: 232 -> 234, 75: 237 -> 239, 76: 240 -> 243, 77: 244 -> 248, 78: 249 -> 251, 80: 258 -> 259, 81: 262 -> 264,
82: 266 -> 268, 83: 271 -> 273, 84: 275 -> 277, 85: 280 -> 282, 86: 284 -> 286, 87: 289 -> 291, 88: 293 -> 295,
89: 298 -> 300, 90: 302 -> 305, 91: 307 -> 311, 92: 312 -> 315, 93: 318 -> 320, 94: 322 -> 324, 95: 327 -> 329,
96: 331 -> 333, 97: 336 -> 338, 98: 340 -> 342, 99: 345 -> 347, 100: 349 -> 351.
The first row with a cap reproduces the row "(c) cap (2, no beta later) <= 6" of [G14] Section 1 (36 orders, 69).
These numbers are consequences of Theorem 11 and of the count of growth13. The first version asked that they not enter
`figures/lower_bounds.txt` before Theorem 11 (with Lemmas 3, 4, 5, 9 and Theorem 10) had been checked independently;
both checks have now confirmed the proofs and reproduced this table with their own drivers.
With H1 itself the table of `../growth14/logs/h1_bounds.log` would follow (50 orders, total gain 300).

## 6. What is missing, and suggestions

- **The missing step** [H]: for W without monomial, (x, b) = (5, 3) [and (7, 4)]: every functional of S_2 that vanishes
  on W vanishes on tW (regular pencil); and, when the pencil is singular, that W is not killable (S_3 = S_2 and
  S_2 != W1\*; S_3 = S_2 alone is not enough) [corrected, check B]. By Section 3 and Corollary 12 this
  gives H1 for kappa = 2 [and 3]. Everything proved above is linear algebra on (W, W1, J|W, t|W) plus Lemma 2; it would
  hold for any operators with tJ - Jt = J^2 and the two facts of Lemma 2. Since (H) fails for b = 5 at x = 2b - 1 [M],
  a proof must use something that distinguishes b <= 4. In the two b = 5 failures the relation involves three or four
  nodes, and sum of dim R(N_c) = 5 = b.
- A relation sum rho_xi = 0 with rho_xi in R(N_xi) over n nodes forces every rho_xi to vanish on
  {w: w, tw, ..., t^(n-1) w in W} and its multiples by t^j, j < n (apply T repeatedly; Vandermonde) [P, not used above].
  So the relation lives on the short t-chains of W. For n = 2 the common value rho vanishes on W_t + tW_t,
  W_t = {w in W: tw in W}. A proof for b = 3 could start from n = 2 and n = 3 with this and the J-chain analog, in the
  style of [G10] Lemma 1 (i).
- To reach H1 for kappa = 2 one has to exclude the three forms of Corollary 12 (c). In each, a first block M of 3 or 4
  stages (R injective, a^2 = 0, dim(M cap Lambda) >= 2) is followed by a down stage f_d, which lies in some N_c with
  history in L_c cap M (the computation of Theorem 10, stage n + 1), and kappa = f_d - (an element of M) spans M^+ cap K;
  the next stage, new for the gap-2 state, has Z f = (a multiple of) kappa. Lemma 9 does not apply directly, because
  Lambda need not lie in M. A variant of Lemma 9 for these blocks (which histories in L_0 are possible when
  dim(M cap Lambda) = 2) is the natural next step [H].
- A tool that Lemma 9 suggests [P for the identity, H for its use]: the coefficient functionals e_j (coefficient of
  t^j on W1) satisfy T e_j = R e_(j-1) and S e_j = R e_(j-1) / j, so in a kill (gamma - j a) e_j lies in K for every j.
  Lemma 9 is the case j = o + 1. The lowest coefficient of the gap-2 state after the down stage (j = o') and the highest
  coefficient (j = deg W + 1, where e_j itself lies in K) give further conditions of this kind; I did not carry them
  through. (One step, not checked: in the form "4 new, down, ..." with Lambda in M, if the next new stage has node 0,
  these conditions force the component of kappa at the node 0 to vanish.)
- The singular pencils (exB; 1 of the 3,240 spaces with x >= 2b - 1, b <= 4 of Section 3) need their own argument for
  Lemma I'. All 36 singular pencils of the sample with all x stop at S_2 [M]; "singular implies S_3 = S_2" may be
  provable.
  For H1 they matter only if a killable state with x = 2b - 1 can have a singular pencil.
- [added, check A] Where the loss of Theorem 11 comes from. Theorem 10 gives H1 at once for every kill without a down
  stage before W is killed (n = x <= 2b - 2). The loss comes only from kills in which a down stage comes early, and
  such kills exist [X, check A]: W = {w in V_4: w(1) = 0, (J^2 w)(1) = 0} (x = 2, b = 3) has exact kills over Q with
  n = 1, then a down stage, then a gap-2 state of dimension 1. So a proof of H1 cannot show "no down stage before W is
  killed"; it has to bound x - n after the down stage better than the induction does.
- Since Lemma I' is false for b = 5 (exactly over Q-bar, check B), a proof of H1 for all kappa cannot go through S_3 = S_2. Lemmas 3-5, 7, 9 and
  Theorems 10, 11 do not depend on b and may be a better base for that. Theorem 11 is quadratic in kappa where H1 is
  linear; the loss is in the induction (each down stage is given a full new block).

## 7. Files and reproduction

| file | purpose |
|---|---|
| `exact_levels.py` | exact levels over Q-bar, all nodes; `python3 -B exact_levels.py BASISFILE ...` |
| `fam_exact.py`, `run_ws.sh` | exact levels on samples of check B's families (workstation) |
| `hom.py` | condition (H) and levels modulo a prime on the families |
| `check_facts.py`, `test_f0.py` | tests of Lemma 2 (i), (ii) and of Lemma 9 |
| `kill_ops.py` | stage basis and operators a, gamma of killable examples; test of Lemmas 3-5 and Theorem 10 |
| `gains_caps.py` | stage bounds from the caps of Corollary 12 (a) (about 40 s per run) |
| `logs/ex_exact.log` | exact levels of check B's examples (27 s) |
| `logs/fx_*.log` | exact family runs |
| `logs/hom_*.log`, `logs/hom_ex.log`, `logs/check_facts.log`, `logs/test_f0.log`, `logs/test_f0b.log`, `logs/kill_ops.log` | tests modulo 41 (and 53 for the examples) |
| `logs/gains_*.log` | stage bounds with the caps |

The programs import `../checks/h1_b/lemi.py`, `run_fam.py` and `../checks/growth14_a/exact_closure.py`, `myclosure.py`; `gains_caps.py` imports `../growth14/gains.py`.
Laptop runs: each under one minute, one thread. Workstation: two cores, one single-threaded process each, 16 GB
cap. The exact family runs took between 2 and 35 minutes each (about 0.6 to 2 s per space);
peak resident memory 80 MB (measured for the two runs with seeds 41 and 42; the earlier runs were not measured). The two
runs marked "stopped by me" were launched with more spaces than needed and stopped by their recorded PIDs; the files
`fx_*_partial.log` hold every space finished before that. `run_ws.sh` is the first launch script; the later runs were
launched in the same way (`nohup setsid taskset -c CORE ... fam_exact.py FAMILY KMIN KMAX N SEED BMAX LOG`).

No Runge-Kutta method was computed, so there is no `methods/` folder.
