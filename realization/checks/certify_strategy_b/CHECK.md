# Check of `realization/certify_strategy/STRATEGY.md` (checker B)

Date: 2026-12-11. Independent checker B; the other checker worked in parallel without coordination.
Item: `realization/certify_strategy/STRATEGY.md` with `fullsys.py` and `logs/`. Main finding checked: at seven numerical zeros of second
parts (orders 26-32), the full system of stage conditions has no dependencies other than those of Lemma D (Section 4.1 there).
Labels: [P] proved here by hand; [I] ball arithmetic (FLINT arb through python-flint 0.9.0, 640 bits); [N] numerical; [Q] quoted
from a file of the project (path given); [H] my judgment.

**Verdict: holds with corrections.** The main finding is confirmed with a different formulation, exact derivatives and ball arithmetic
at all seven zeros: the rank of the Jacobian is certified to be at least
(equations) - (Lemma D count) on a ball around each stored zero [I], and Lemma D, proved here independently (Section 2), gives the
opposite inequality at every exact zero [P]. At the two zeros whose exact versions were certified in `realization/certify28/`
(26/76 and 28/89) the rank at the exact zero is therefore certified. The corrections (Section 4) concern a wrong statement on the
precision of the stored zeros, an inconsistent count, labels, and the status of the plan, which has meanwhile been carried out at
order 28 (FINDINGS 174). Section 5 assesses the plan for orders 29-32.

## 1. What I did

Files (this folder): `mkopen.py` (writes the opening's tableau and the bookkeeping rows of `openings.py` to json; the only use of the
authors' code, as a data source, with the hidden parameters of `build12.hidden`, seed 1, as in `fullsys.py`), `own.py` (everything
else), `runall.sh`, `run90.sh`, `logs/own_*.log`. Workstation, one core per run, 16 GB cap; each run 15 s to 1.5 min, under 175 MB.

**Formulation (own).** Lemma A of BUILD (`realization/nonlinear/build/NOTES.md`) written with its two rows as unknown combinations
of the available rows ("row-space form"), not with bases of the kernels U(j). For a new stage of order o, node y, functional f
(moments f(1), ..., f(s^o), all unknowns, no gauge fixed):

    f(J .)     = sum_rho alpha_rho rho   on P_(o-1)   (o equations: the k-row g of order o-1)
    f((s-y) .) = sum_rho beta_rho  rho   on P_(o-1)   (o equations: the good row m' of order o-1)

with rho over a basis of the functionals available at order o-1. Chain (Theorem E with the chain stages of BUILD's Lemma D of
Section 4): psi_0 = sum gamma rho on P_e, and psi_i(J .) = sum gamma rho on P_e for i = 1..I, where the rows at order e include
psi_0 and psi_1..psi_(i-1); psi_I(p) = int_0^(1/d) prod_(m in {0} u marks)(1 - m - d t) p(t) dt and psi_(i-1) = psi_i((t - x_i) .).
Unknowns: d, x_1..x_I, y_k, f_k, alpha, beta, gamma. All derivatives are exact (the equations are polynomial in the unknowns; psi
with forward-mode derivatives in d and x).

**Opening (own).** The functionals available from the 15-stage opening are computed from its tableau (A, c, z), not from the row
list of `openings.py`: mu on P_j is available at order j iff some row r has r w(A,C) z = mu(w(J,t) 1) for all words |w| <= j
(the definition in LOWER / BUILD, Section 3). The pairs (w(A,C)z, w(J,t)1) span S_j with S_(j+1) = S_j + (A+J) S_j + (C+t) S_j;
the available mu are the projections of the annihilator of S_j (160 digits).

**Reduction (exact).** In each block the coefficients alpha, beta, gamma are eliminated with a pivot block of the row matrix whose
nonsingularity is certified in ball arithmetic (`arb_mat.inv`). Then rank J = (sum of the pivot sizes) + rank Jred exactly, where Jred
is the Jacobian, in the unknowns d, x, y_k, f_k, of the projected equations, one per vector of the pivot basis of U(o-1) (resp. U(e)).
These projected equations are the equations of `fullsys.py` (and of `certify28/cert2.py`, Section 2 there), so their number and
the dimensions dim U(o-1), dim U(o-2) per stage can be compared with the note's logs.

## 2. Lemma D, proved independently

Notation: L(j) = the functionals of the rows of order >= j available at a given moment, restricted to P_j; U(j) = {p in P_j :
nu(p) = 0 for all nu in L(j)}. Lists only grow, so U(j) only shrinks. E_0 is in every L(j).

**Lemma D' [P].** *Suppose (i) every row nu in L(j) satisfies nu(J g) = nu(s g) = 0 for g in U(j-1) ("closure"), for all j that
occur. Let a new stage of order o, node y and functional f satisfy (A_J): f J kills U(o-1). Then f((s - y) J g) = 0 for every g in
U(o-2). Hence of the dim U(o-1) conditions "f((s-y) .) kills U(o-1)", the dim U(o-2) ones on J U(o-2) follow from (A_J), and
2 dim U(o-1) - dim U(o-2) independent conditions remain per stage.*

*Proof.* The identity s Jg = J(sg) + J(Jg) holds: both sides vanish at 0 and have derivative Jg + sg. So
(s - y) Jg = J(sg) + J(Jg) - y Jg. Let g be in U(o-2). Then g is in U(o-1) (L(o-1) restricted to P_(o-2) lies in L(o-2)), and
sg, Jg are in U(o-1) by (i) with j = o-1. So f((s-y)Jg) = (fJ)(sg) + (fJ)(Jg) - y (fJ)(g) = 0 by (A_J). J is injective, so
dim J U(o-2) = dim U(o-2). QED

**Closure (i) holds for every row that occurs [P].**
- *Rows added by Lemma A* (new stages; the opening stages 6'-15', which `openings.py` adds through `Sys.stage`): let nu have order
  q >= j, node y_nu, and let it have satisfied (A_J), (A_s) for the list L_then(q-1) when it was added. For g in U(j-1) now:
  U(j-1) lies in the space of p in P_(j-1) killed by L_then(q-1) (q-1 >= j-1 and lists only grow), so (nu J)(g) = 0 and
  nu((s - y_nu) g) = 0; also nu(g) = 0 since nu is in L(j-1). Hence nu(Jg) = 0 and nu(sg) = nu((s-y_nu)g) + y_nu nu(g) = 0.
- *Any row of a tableau* (this covers E_0, the starting rows of `Sys` and the combination of order 9 of `row9`): if r has order q
  with functional nu, i.e. r w(A,C) z = nu(w(J,t)1) for |w| <= q, then r A and r C have order q-1 with functionals nu J and
  nu(t .) (prepend a letter to w). So nu J and nu(t .) are available at order q-1 >= j-1 and kill U(j-1) **if U(j-1) is computed
  from all available functionals**. For the bookkeeping lists this requires that they span all available functionals.
  For the opening I checked this from the tableau (Section 1): at all seven zeros the dimensions of U(j) from words and from the
  row list of `openings.py` agree for every j <= e+1 (0, 0, 0, 0, 0, 0, 0, 2, 5, 8, 10, 11, 12, 13, 14, 15), and every bookkeeping row
  lies in the span of the available functionals to 5e-150 relative [N, 160 digits]. `certify28/NOTES.md`, Section 3, verifies the
  same inclusions for the exact opening [Q: X, `exact_opening.py`].
- *Chain rows* come after all new stages and play no role in Lemma D' for the stages.

**The dependency is not an identity in the unknowns.** Away from the zero set of the earlier equations, sg and Jg are not in U(o-1)
and the relation fails. Written out, f((s-y)Jg(v)) - [the projected (A_J) equations combined with smooth coefficients] equals a
combination, with smooth coefficients, of the earlier stages' equations (each nu(Jg), nu(sg) with nu = f_l is a combination of the
equations of stage l, by the first bullet). So the Jacobian rows are dependent **at every exact zero**, while at a stored
(inexact) zero they are only within about the residual of a dependent set. This is why a numerical rank at a stored zero can only
show a gap, and why the upper bound on the rank in Section 3 comes from this proof, not from the computation.

**Comparison with the note.** The sketch in STRATEGY.md, Section 4.1, is the same argument. (Its statement and the inline sketch
were in view when I first listed the note's headings, so this proof is not blind to it; `certify28/NOTES.md`, Section 3, where the
lemma is written out and the opening inclusions are verified exactly, I read only after writing the above.) The two agree.
The tableau argument for closure (r A, r C) is not in either. Correction 4 concerns the note's wording.

## 3. Certified ranks

Logs: `logs/own_<zero>_point.log` (stored decimals as exact inputs), `_60.log` / `_90.log` (balls of radius 1e-60 / 1e-90 on all
unknowns and marks). E = equations in the note's form (= projected equations here), D = Lemma D count, both as in the note's table.

| zero | order/stages, word | own eq. (row form) | pivots eliminated | E (note) | D (note) | certified rank of Jred | ‖I-XM‖ point / ball | ball radius | ‖X‖ | Lemma D rows: distance to span of kept rows (rel.) | max ‖eq‖ at stored point | kernel: here - (new stages) = note's unknowns - rank | time |
|---|---|---:|---:|---:|---:|---:|---|---|---|---|---|---|---|
| `t26c_1` (control) | 26/76, Tt | 508 | 349 | 159 | 4 | **155** | 2.8e-99 / 0.029 | 1e-60 | 4.8e18 | 1.2e-125 | 5.3e-122 | 248-19-155 = 74 = 229-155 | 14 s |
| `t28b_1` | 28/89 | 521 | 362 | 159 | 4 | **155** | 7.1e-100 / 0.051 | 1e-60 | 1.6e20 | 7.0e-125 | 9.9e-126 | 249-19-155 = 75 = 230-155 | 16 s |
| `b28w_1` | 28/88, TEp | 666 | 447 | 219 | 9 | **210** | 3.4e-113 / 1.3e-14 | 1e-60 | 7.6e16 | 6.7e-124 | 1.7e-126 | 327-24-210 = 93 = 303-210 | 30 s |
| `P29E_fit_1` | 29/94, TEt | 664 | 447 | 217 | 7 | **210** | 6.5e-101 / 0.011 | 1e-60 | 6.7e18 | 1.0e-123 | 2.1e-123 | 326-24-210 = 92 = 302-210 | 36 s |
| `u30P_1` | 30/100, TEPt | 845 | 564 | 281 | 10 | **271** | 1.2e-91 / 1.0e-23 | 1e-90 | 4.5e22 | 2.0e-119 | 2.3e-120 | 424-30-271 = 123 = 394-271 | 68 s |
| `j31P_94` | 31/107, TEPt | 845 | 564 | 281 | 10 | **271** | 2.1e-88 / 1.5e-23 | 1e-90 | 5.2e24 | 1.4e-122 | 8.1e-118 | 424-30-271 = 123 = 394-271 | 75 s |
| `Y32a_1` | 32/118, TEPt | 860 | 579 | 281 | 10 | **271** | 4.3e-92 / 9.3e-23 | 1e-90 | 1.1e22 | 4.9e-120 | 1.5e-120 | 425-30-271 = 124 = 395-271 | 75 s |

All seven agree with the note's Section 5 / 5.1: equation counts, Lemma D counts, and rank E - D (including the three zeros where the
note needed a rerun at 100 digits for the chain blocks; with exact derivatives the chain blocks are certified independent directly).
Per stage, dim U(o-1) and dim U(o-2) agree with `fullsys.py`'s logs (compared line by line at `t26c_1`; the totals at all seven).
The Lemma D rows dropped are those of the stages with dim U(o-2) > 0, chosen (as in `certify28/cert2.py`) as free coordinates
where the coefficients of J g, g in U(o-2), form a regular minor. On the 1e-60 balls the test failed for the three zeros with
e = 14 (||I-XM|| about 1e7: ball arithmetic overestimates the radii of the projected equations by a factor of about 1e38-1e39, as
`certify28/NOTES.md`, 5.5 observed for the marks); on 1e-90 balls it passes. Every run: one core, under 175 MB.

**How a rank is certified here.**
1. *Lower bound [I].* Jred is evaluated in ball arithmetic, with exact derivatives, (a) at the stored decimals and (b) on the ball
   in which every unknown (d, x_i, y_k, all moments) and every mark has radius 1e-60 (orders 26-29) or 1e-90 (orders 30-32) around
   the stored decimal. A set of columns is
   chosen by complete pivoting on the midpoints (50 digits; selection only), and for the square block M on all rows except the
   Lemma D rows, X = (mid M)^(-1) is computed and ||I - X M||_inf < 1 is verified in ball arithmetic. Then every matrix in the ball
   M is nonsingular, so rank Jred >= m on the whole ball. The pivot blocks of the elimination are certified nonsingular on the same
   ball, so rank J >= (pivots) + m.
2. *Upper bound [P].* Lemma D' (Section 2): at every exact zero the Lemma D rows are dependent on the others. Numerically, at the
   stored point each Lemma D row is within the bound in the table (relative, max norm) of the span of the kept rows [I].
3. *Link to an exact zero.* The rank statement at an exact zero needs a certified zero inside the ball. For 26/76 (`t26c_1`) and
   28/89 (`t28b_1`) this exists: `certify28/cert2.py` proved by Krawczyk's test a zero within 1e-70 (26/76, marks of the stored
   zero) and within 1e-200 of a point 2.9e-120 from the stored zero (28/89, ChatGPT's marks, within 1e-109 of the stored ones), in
   the same unknowns up to the scale of each f, which is a gauge [Q, `certify28/NOTES.md`, Sections 5.2, 5.4]. These zeros lie in
   the 1e-60 balls, so **at the exact zeros of 26/76 and 28/89 the rank equals (equations) - (Lemma D count)** [I + P]. For the
   other five zeros the statement is: rank >= E - D on the ball [I], and = E - D at any exact zero in it [P]; that such a zero
   exists is what the planned Krawczyk certificate would prove. [H] The stored points satisfy the equations to 1e-120..1e-123 and
   ||X|| is at most 5.2e24, so a zero within about 4e-93 (j31P) to 1e-98 is expected, inside the balls.
4. The opening functionals enter as balls of radius 1e-150 around values computed at 160 digits; their dimensions agree with the
   exact computation of `certify28` (U(7), U(8), U(9) of dimensions 2, 5, 8; U(j) = s P_(j-1) for j >= 10). This part is [N]; the
   lower bound has a margin of about 1e-80 or more against perturbations of that size.

## 4. Corrections

1. **The stored zeros are not limited to 1e-48..1e-53** (Section 5: "All stored zeros satisfy the Lemma-A equations to
   1e-48..1e-53 (the precision of the json files)"; Section 4.2, step 1: "Newton-refine each stored zero ... to 150+ digits first").
   The json decimals have about 130 significant digits, and at 640 bits the projected equations at the stored decimals are at most
   5.3e-122 (t26c), 9.9e-126 (t28b), 2.1e-123 (P29E), 2.3e-120 (u30P), 8.1e-118 (j31P), 1.5e-120 (Y32a), 1.7e-126 (b28w) [I, table above];
   `certify28/cert2.py` finds 4.1e-126 (t28b) and 2.1e-125 (b28w) [Q, `certify28/logs/c28.log`, `t88.log`]. The values in the note's
   logs (2e-30 to 4e-32 in `counts_*.log`, 1e-58 to 1e-62 in `jac_*.log`) are the working precision of `fullsys.py` (mpmath at 60-70
   digits), not a property of the files. A Newton refinement is not needed (cert2's Newton point is 2.9e-120 from the stored zero).
2. **Section 4.1, "268-271 (orders 30-32)"** is inconsistent with Section 5.1 and the table: after the rerun the rank is 271 at
   all three zeros of orders 30-32 (u30P, j31P, Y32a), as certified here. Likewise the dps-70 entries "rank 268 (271)",
   "270 (271)" and the chain dependencies in the table of Section 5 are superseded and should be marked so.
3. **Section 0 states an inference as a finding.** "So the second parts of 28/88 to 32/118 can be certified without new
   word-specific theory, by a Krawczyk test" is [H]: full rank is necessary for Krawczyk's test, not sufficient (the box must be
   small and the data, in particular the marks of the first part, enclosed tightly enough). Evidence that it is the right
   expectation exists now: `certify28` passed Krawczyk's test at 26/76, 28/89 (155 equations) and, as a trial, at 28/88 (210
   equations), and the trial at 28/88 is not a certificate only because the marks of its first part are enclosed to 2.7e-49
   [Q, `certify28/NOTES.md`, Section 5.5]. The sentence should carry [H] and name the remaining conditions.
4. **Wording of Lemma D (Section 4.1).** (a) The hypothesis "rows added by Lemma A" does not cover E_0, the starting rows of the
   opening and the order-9 combination of `row9`, which are not added by Lemma A; the note covers them by a pointer to
   `exact_opening.py`. The proof should say that closure is checked separately for these rows (it holds: Section 2 above, and
   `certify28/NOTES.md`, Section 3, exactly). (b) "nu(Jg) = 0 because nu J has order >= j-1" should read: because nu J, restricted
   to P_(o_nu - 1), lies in the span of the list at the time nu was added (condition (A_J) of nu), and U(j-1) lies in the
   annihilator of that list. (c) The dependency holds modulo the earlier equations, i.e. at exact zeros, not identically; the note
   calls them "dependencies" of the Jacobian at numerical zeros without saying this. None of this changes the result.
5. **Status.** STRATEGY.md says (Section 2 table, row 28/89: "none attempted"; Section 5.2, item 1: "expected cost: a day of
   programming") what was true when it was written. The plan has since been carried out at 28/89 (FINDINGS 174,
   `realization/certify28/`, checked by two checkers), with the correction to Section 5.2, item 1 that the marks are those of
   `explicit5/data/k13_A1.json` (`certify28/NOTES.md`, Section 0, item 4). The note should point to it.
6. **Labels (upgrade, not an error).** The result of Section 5 is [N] in the note (central differences; the chain blocks needed a
   rerun at 100 digits). With this check: rank >= (equations) - (Lemma D) on balls around all seven stored zeros [I], equality at
   every exact zero in these balls [P], and at the certified exact zeros of 26/76 and 28/89 [I + P]. The family dimensions of the
   note (n - rank - gauge) are consistent: in my unknowns (which also contain f(1), a gauge) the kernel of Jred has dimension
   (note's unknowns - rank) + (number of new stages) at every zero.

## 5. What the finding implies for orders 29-32

**What the finding does and does not give.** It removes the obstacle named in STRATEGY.md, Section 3, item 2, for the second
parts: no word-specific reduction is needed, because the full Lemma-A system minus the Lemma D equations has full rank at the
zeros of the words t, Tt, TEp, TEt, TEPt (certified here at the stored points). It says nothing about the first parts, the seeds,
or how tightly the marks must be enclosed, and these are now the critical path. A certificate of a method needs: (1) an exact seed,
(2) a first part with certified dense order and marks enclosed tightly, (3) the second part (Krawczyk on the square system),
(4) the join (Theorem E, (H3), node separation), (5) the checks.

| target | stages | first part | seed | second part (equations after Lemma D) | what is missing |
|---|---|---|---|---|---|
| 29 | 94 = 47 + 47 (TEt, e = 13, I = 8) | `k13_A1`, the same 47-stage predictor as the certified 28/89: the mark ratios of `P29E_fit_1` agree with those of `t28b_1` to 6e-131 (only the scale a differs, an unknown of cert2) [N, own comparison]; enclosed to 1e-587 in `certify28/data/pred28_exact.json` [Q] | order 16, 31 stages, certified (FINDINGS 137) | 217 - 7 = 210 (rank certified here) | the second-part run of cert2.py with e = 13, the join, two checks |
| 30 | 100 = 47 + 53 (TEPt, e = 14, I = 8) | same as 29 (ratios agree to 2e-130) | same | 281 - 10 = 271 (certified here) | same as 29 |
| 31 | 107 = 54 + 53 (TEPt, e = 14, I = 8) | `k14_E1` (54 stages, K = 14), **not certified**, with product conditions (STRATEGY 4.2, step 3) | order 16, certified | 281 - 10 = 271 (certified here) | a first-part certificate (new), then as 29 |
| 32 | 118 = 64 + 54 (TEPt, e = 14, I = 9) | `k15_S1` (64 stages, K = 15), not certified; no product conditions [Q, `explicit32/NOTES.md` via STRATEGY] | order 17 with 36 stages, **not certified** | 281 - 10 = 271 (certified here) | the seed certificate, the first part, then as 29 |

**Cost per order [H, based on the recorded times].** Computation is not the limit at any of these orders. Measured: cert2.py's
Krawczyk run at 155 equations takes 41-57 s and at 210 equations 93 s on one core, 2000 bits, about 120 MB [Q, `certify28/logs`];
my rank certificate at 271 equations takes 68-75 s at 640 bits. The square systems at orders 30-32 (271 equations) should take a few
minutes. The work is in programs and checks:
- **29/94 and 30/100: realistic now, about a day each** including two independent checks, by the precedent of 28/89 (planned as "a
  day of programming", done and checked within 2026-12-11). Both reuse the certified first part with its marks at radius 1e-587;
  cert2.py already handles e = 13 (trial 28/88) and needs e = 14 and the words with E, P (generic Lemma-A code, so no new theory).
  Risks: the conditioning (||X|| up to 4.5e22 here in unscaled unknowns, smallest |zt| 9e-7 at 28/89; cert2 runs at 2000 bits,
  which leaves a wide margin) and the marks' sensitivity (image radius about 1e37 times the marks' radius at 26-28,
  `certify28/NOTES.md`, 5.5), harmless with marks at 1e-587.
- **31/107: one more piece of real work**, a certificate of the 54-stage first part with its product conditions (ChatGPT's
  predictor certificates at orders 28-30 were 7-15 equations; our checkers' own formulations 45-310 equations). Days rather than
  hours, and the marks must come out enclosed to about 1e-150 or better (for the factor 1e37).
- **32/118: the most work**: the 36-stage order-17 seed (the 35-stage proof of FINDINGS 145 is the model), then the 64-stage first
  part (linear once the seed is exact), then the second part.
- **28/88** (not in the question, but the same plan): only the tighter enclosure of the marks of `k12_W4a4` is missing
  (`certify28/NOTES.md`, 5.5).

**Is the plan realistic?** Yes for the second parts, and the evidence is now stronger than the note's own: the rank is certified
at all seven zeros, Lemma D is proved and checked, and the plan has already produced a checked exact method at 28/89 and a passing
trial at 28/88. The note's division of work (Section 6) and order of experiments (Section 5.2) remain sensible; the critical path
for 31 and 32 is the first parts and the order-17 seed, as the note says (Section 4.4, items 4, 5). [H] One gap of the note: it does
not budget the checks, which at 28/89 took two checkers and found input-enclosure errors that required a rerun
(`certify28/NOTES.md`, 5.7); each further order needs the same.
