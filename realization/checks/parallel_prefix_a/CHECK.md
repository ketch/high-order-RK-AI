# Check of `realization/parallel/PREFIX_LEMMA.md` and `realization/parallel/DEPTH_OF_CONSTRUCTION.md`, checker A

Date: 2026-12-11. Independent checker A (another checker works on the same files in parallel; no coordination).
Line-by-line reading of both proofs against their sources, own code for the cited facts, reruns of the cited scripts.
Computations: laptop for the two reruns (under 1 s each), workstation (cores 38 and 58, single-threaded, `ulimit -v`
8 GB) for the rest; logs copied here. Labels as in `realization/parallel/NOTES.md`: [P] proof by hand, [X] exact
computation (over Q or modulo a prime, said which), [N] numerical, [Q] quoted, [H] heuristic.

**Notation.** SP = `writeup/proof/short_proofs.tex` (current working tree; its theorem-like environments share one
counter, so the numbers below are those of the compiled `short_proofs.aux`). LOWER = `realization/quadratic/lower/NOTES.md`.
p = order, s = stages, a *schedule in p steps* = map k from stages to {0, ..., p-1} with a_ij != 0 => k(j) < k(i);
n_k = stages at step k, s_m = n_0 + ... + n_m, a = p-1-m, omega_a(t) = (1-t)^a/a!, <f> = int_0^1 f;
L(q) = 3q/2 - 2 (q even), 3(q-1)/2 (q odd); P = processors (largest n_k).

**Status before this check.** The task brief calls both files unchecked. That is not quite right: both were checked once,
in `../parallel_a/CHECK.md` (2026-12-09, Sections 2 and 3), and the corrections of that check are already in the files.
This is therefore the second check of each.

## Verdicts

| file | verdict | recommendation |
|---|---|---|
| `PREFIX_LEMMA.md` | **holds with corrections** (all minor: references, a sign, one unstated normalization, one imprecise [H] remark, a missing attribution to Butcher 1965) | **commit** after the corrections |
| `DEPTH_OF_CONSTRUCTION.md` | **holds** (two wording notes) | **commit** |

Reason to commit: the committed `NOTES.md` (Sections 1, 4, 5, 6) and `NOTES2.md` (Notation, Sections 0, 1, 3, 5) cite
these two files as the source of [P] statements, so the committed record currently points to files that are not in the
repository.

**New relative to NOTES2.md?** Neither file restates NOTES2. Both were written on 2026-12-09, before NOTES2, and NOTES2
builds on PREFIX_LEMMA (its Section 5 solves the prefix problems numerically; its "What does not work: Counts" cites
the last section). The only overlap: the [H] bullet of PREFIX_LEMMA "every row b u with at least a letters A is
supported on I_m" is the row half of NOTES2 Lemma 3.1, which NOTES2 proves [P]. DEPTH_OF_CONSTRUCTION is not
mentioned in NOTES2 at all; NOTES.md Section 5 summarizes it.

**Effect of the corrections to FINDINGS 179 (checks `../parallel2_a/`, `../parallel2_b/`).** None on either file:
- *Lemma 3.2 needs eta_i != 0 for generalized tableaux*: neither file uses stage order. Theorem 2 of PREFIX_LEMMA works
  with a general eta but uses only eta_1 != 0, which it takes from minimality (SP lem:min), as SP does.
- *Lemma 3.3 holds for a grading, not for longest-chain levels*: PREFIX_LEMMA is stated for an arbitrary schedule in p
  steps (a grading) from the start, Lemma 1 holds for any schedule, and Corollary 3 uses only the stage count of a
  minimal weighted tableau (n <= s_m), never a grading of it. DEPTH_OF_CONSTRUCTION constructs an explicit schedule.
- *Lemma 3.6 repaired by a completion argument*: not used by either file.
- Related: checker A of round 2 found that SP lem:opening uses only column spanning, not row spanning or D(1). This bears
  on the [H] remark in PREFIX_LEMMA, last section (correction P4 below).

## 1. `PREFIX_LEMMA.md`

### 1.1 Lemma 1 (prefix) [P]: correct

(b A^a)_j != 0 needs b_i (A^a)_ij != 0 for some i, hence a chain of a dependencies from j to i, so
k(i) >= k(j) + a, and k(i) <= p-1 gives k(j) <= m. Stages in I_m depend only on stages in I_m (a_ij != 0 => k(j) < k(i)
<= m), so the block of A from I_m to its complement is zero, and the restriction of w(A,C)1 to I_m is w(A',C')1' for
every word (C is diagonal). Since b A^a is supported on I_m, b A^a w 1 = beta' w(A',C') 1'. For |w| <= m the word A^a w
has length <= p-1; Q_{A^a w} = J^a Q_w, and a applications of <P JQ> = <(J*P) Q> (SP, Section 3, before eq:pair)
give <J^a Q_w> = <((J*)^a 1) Q_w> = <omega_a Q_w>. Row sums over I_m are full row sums, so A'1' = C'1'. Nothing else is
needed; the lemma holds for any schedule, not only for the longest-chain levels.

Context (correction P5): for a schedule with one stage per step and a = 1 this is Butcher's device of 1965.

### 1.2 Theorem 2 (weighted count) [P]: correct

I followed items 1-6 against SP lem:min, lem:sep, lem:growth, lem:end, thm:count (lines 318-538 of the working tree).
- *Item 1.* lem:min uses only that a change of basis on an invariant subspace preserves A eta = C eta and the values
  beta w eta; the right-hand sides play no role. Correct; it gives eta_1 != 0, c_1 = 0, beta_n != 0.
- *Item 2.* J* raises the order of the zero at t = 1 by one, multiplication by t keeps it; the row polynomials of
  expressions of length <= k span exactly omega_a P_k (beta C^i gives t^i omega_a). A word containing A gives a
  multiple of (1-t)^(a+1). Correct (checked symbolically for words of length <= 3 and a = 0..10, Part 1 of
  `prefix_own.log`).
- *Item 3.* Columns: P = tQ, deg Q <= l-1, pairing with beta C^i, i <= l-1, is allowed (i + l <= 2l - 1 <= q-1) and
  gives <omega_a t^(i+1) Q> = 0, so Q = 0 (weight omega_a t > 0 on (0,1)). Rows: pairing with C^i eta, i <= k, needs
  2k <= q-1. Correct. Defining Fhat_k as the rows with an expression of length <= k and row polynomial zero is a valid
  definition (image of a subspace of formal expressions); it is the kernel of the row-polynomial map on Ehat_k when
  2k <= q-1, it satisfies Fhat_k A, Fhat_k C in Fhat_{k+1}, and Fhat_k E_l = 0 for k + l <= q-1 by eq:pair. This
  replaces SP's spanning set b mu^_j w, which is not needed in the proof.
- *Item 4.* Columns: unchanged except beta C eta = <omega_a t> > 0. Rows: J* omega_a = omega_(a+1); the three row
  polynomials omega_a, omega_(a+1), t omega_a span a 2-dimensional space, so Fhat_1 = span{beta mu'},
  mu' = (I-C) - (a+1)A; with z = beta(I-C), z(I-C) - (a+2) zA has row polynomial (a+1)(a+2) omega_(a+2) -
  (a+2)(a+1) omega_(a+2) = 0 and length 2; z(I-C)B = z because z_i = 0 where c_i = 1; AB is nilpotent; z eta =
  <(1-t) omega_a> = (a+1)/(a+2)! > 0. Correct (all identities checked symbolically for a = 0..10).
  Sign (correction P2): for a = 0, mu' = I - C - A = -mu^_1, not mu^_1.
- *Item 5.* (a) The last entry of beta mu' is beta_n(1-c_n) because the last column of A is zero. (b) This is the one
  new step: SP's identity v x = omega(1) b x fails because omega_a(1) = 0 for a >= 1. The replacement is correct: for
  a zero-polynomial expression sum alpha_u beta u, the words with an A contribute multiples of (1-t)^(a+1), the words
  C^i contribute t^i omega_a, so sum_i alpha_(C^i) t^i vanishes at t = 1, and the row applied to x is
  (beta x) sum_i alpha_(C^i) = 0. The proof that x = e_n is not in E_k (differences of <omega_a t^i P> = beta x for
  i = 0..k give <omega_a t^(i+1)(1-t) Q> = 0 for i <= k-1, so Q = 0 and beta x = 0, against beta_n != 0) is correct.
  (For k = 0 the factorization P = tQ is not needed: P is constant with P(0) = 0. Not used anyway, since k = r >= 2.)
- *Item 6.* Even q = 2r: n >= dim E_r + dim Fhat_(r-1) >= (r+1) + (r-1) + (r-2) = 3r-2 (uses r >= 2, i.e. q >= 4).
  Odd q = 2r+1: n >= 2r + r in both cases (with e_n when beta mu' = 0). Values 4, 6, 7, 9 for q = 4..7. Correct.

### 1.3 Corollary 3 and its consequences [P]: correct

Lemma 1 gives a weighted tableau of order m+1 with s_m stages; a minimal one has at most s_m stages; Theorem 2 applies.
For classical order the caterpillar conditions are a subset, so "linear or classical" is right. My enumeration
(Part 2 of `prefix_own.log`): p = 7, s = 9, all n_k >= 1: 21 profiles, exactly the three named ones excluded; p = 7,
s = 10, width <= 2: 20 profiles, none excluded; p = 8, s = 11, width <= 2: 35 profiles, one excluded,
(1,1,1,1,2,2,2); and on all 84 profiles with p = 8, s = 11, "s_m >= L(m+1) for m = 3..7" is equivalent to
"n_5+n_6+n_7 <= 5, n_6+n_7 <= 4, n_7 <= 2", as the file says.

**Rerun on all stored tableaux** (own code, `prefix_own.py`, 90 digits, levels from the exact decimal strings): for
all 28 files in `parallel/methods/` whose depth equals their order (orders 5-9, including the 12 depth-p files of round 2),
b A^a vanishes outside I_m exactly (the entries there are structural zeros), the restricted weighted conditions
beta' w(A',C')1' = <omega_a Q_w> hold for all |w| <= m and all m to a relative 7.9e-74 (77-digit files) or 3.8e-59
(61-digit order-9 files), and s_m >= L(m+1) holds for every m >= 3. The two depth-10 files of linear order 9 are
outside the lemma (depth != order) and were skipped. Two of the three 11-stage order-8 tableaux of round 2 (k104, k42) meet the prefix
bounds with equality at m = 3, 4, 5 (s_m = 4, 6, 7); k8 at m = 4, 5. [N]

### 1.4 Last section ("What this does and does not give for processors")

- (L(q)-1)/(q-1) = 3/2 - 3/(2(q-1)) (q even) or 3/2 - 1/(q-1) (q odd), so < 3/2 for every q (exact check for
  q = 4..400; values 1, 5/4, 6/5, 4/3, 9/7, 11/8, 4/3, 7/5, 15/11 for q = 4..12, not monotone). The repaired reason is
  correct, and the conclusion "the prefix bounds never give more than P >= 2" is right: the profile with n_k = 2 for
  all k >= 1 has s_m = 2m+1 >= L(m+1) for every m. The conditional remark for nondecreasing (L(q)-1)/(q-1) is right.
- "s_m <= 1 + mP" assumes n_0 = 1 (correction P3).
- [H] b(CA - A/2 - AC/2): row polynomial (1-t^2)/2 - (1-t)/2 - t(1-t)/2 = 0 (checked symbolically), supported on
  I_(p-2), annihilates E_(p-3), vanishes under D(1) and D(2). Correct. It is not of the form b A^a u restricted to a
  prefix, so it is indeed extra information.
- [H] remark on stronger bounds: imprecise reason (correction P4).
- [H] "suffix" sketch: plausible as stated (Lemma 1 extends verbatim to a generalized tableau with a schedule, and
  lem:reflection with D(1) turns a reversed schedule into a schedule); not used; not checked further.

### 1.5 Corrections to `PREFIX_LEMMA.md`

**P1 (references).** The file cites "SP Lemma 1 (minimality)", "SP Lemma 2 (uniqueness)", "SP Lemma 3 (growth)",
"SP Lemma 4", "SP Theorem 3 (the count)", "SP Lemma 5 (reflection)". In SP these are Lemma 2 (lem:min), Lemma 3
(lem:sep), Lemma 4 (lem:growth), Lemma 5 (lem:end), Theorem 6 (thm:count), Lemma 7 (lem:reflection) (one shared counter;
`short_proofs.aux`). "SP Definition 1" is right. E_l, F_l and lem:min are in SP Section 2
(sec:setting), not Section 3. Since each citation also names the statement, nothing is ambiguous; better to cite the
labels. Also, SP has its own `lem:prefix` (Lemma 8, rows on stages 2..r orthogonal to F_r), unrelated to Lemma 1 here,
and NOTES2 cites both; a one-line note would avoid confusion.

**P2 (sign).** Item 4: for a = 0, mu' = (I-C) - A = -mu^_1, so beta mu' = -b mu^_1 ("this is b mu^_1 of SP" should say
"minus" or "up to sign"). No effect on the proof (only the span is used).

**P3 (n_0 = 1).** The last section uses s_m <= 1 + mP, which needs n_0 = 1; the file only says "without loss of
generality k(1) = 0". The normalization holds without loss: a stage at step 0 has a zero row (a_ij != 0 would need
k(j) < 0), so all step-0 stages evaluate f(y_n); merging them into stage 1 (add their weights and their columns of A)
changes no elementary weight, keeps the schedule and does not increase any n_k. (Jackson and Norsett 1995, Section 3,
make the same observation, as quoted in `parallel/LITERATURE.md`, item 3.) The README counting bound
(S(p)-1)/(p-1) <= P(p) uses the same normalization. One sentence suffices.

**P4 ([H] remark on stronger bounds).** "Several of them use the opening lemma, which uses D(1)-type structure and the
reflection" is imprecise. SP lem:opening is a column-side statement: its proof uses column spanning, SP lem:prefix,
the column part of lem:sep and nilpotence of C^+A, not D(1) and not lem:reflection (round-2 checker A read it the same
way, `../parallel2_a/CHECK.md`, Section 1). What needs D(1) is applying it at the row end through lem:reflection, as in
SP thm:eight. For a weighted tableau the column side is unchanged, so [H] lem:opening probably carries over at the
column end (the weight enters only through pairings, as in item 3; not checked in detail here), while the row end has
no reflection when a >= 1. The conclusion of the bullet ("not checked") stands.

**P5 (attribution).** Lemma 1 for a sequential schedule and a = 1 is Butcher's Lemma 2 of "On the attainable order of
Runge-Kutta methods", Math. Comp. 19 (1965) 408-417 [Q, read in the project copy
`literature/Butcher-1965-nonexistence.pdf`, pp. 410-412 (OCR)]: dropping the last stage and replacing b by b-bar with
b-bar_j = sum_i b_i a_ij maps his class S_n(p, v) into S_(n+1)(p-1, v-1). Butcher's S_n(p, v) is defined by the
right-hand sides r!/(gamma (n+r)!) for trees of order r, which on caterpillars equal <omega_n Q_w>
(<omega_n (r/gamma) t^(r-1)> = r!/(gamma (r+n)!)); so the weighted tableaux here are the caterpillar version of his
classes, and Theorem 2 is the caterpillar-only analogue of his emptiness results for S(p, v) (his Lemma 11: S(p, p)
empty for p >= 5; Lemma 13: S(7, 8) empty), extended to every q. The new parts are the schedule version (removing a
whole step at once, several stages per step) and the count from the caterpillar conditions alone. The file claims no
novelty, so this is a missing citation, not an error. (The working tree of SP has, in its new "Remarks" paragraph, a
sentence on the same device of Butcher 1965.)

## 2. `DEPTH_OF_CONSTRUCTION.md`

### 2.1 Proposition [P]: correct

I read the proof against LOWER (Lemma 1: new row g + m A_O, m = m'(C_O - x)^{-1}, so supp m = supp m' because x is a new
node; Lemma 2: layers l = h-1, ..., 0, layer l has h-l stages; Section 4: block m has e = m(m-1)/2, a = m, h = 2m-1)
and against its implementation `quadratic/lower/build.py` (`rowA = g + vm(mrow, A)`; for i = 1, g and m' are
combinations of the rows B of order e of the system before the block; for i >= 2, m' = -r_(i-1) and g is a combination
of rows r_(i') of deeper layers).
- A row of the pre-block system keeps its order when stages are appended (A is lower triangular), and is supported on
  pre-block stages; so stage 1 of every layer depends only on pre-block stages (steps <= D).
- supp r_i = {stage i} union supp m_i, supp m_i = supp r_(i-1) (i >= 2) or pre-block (i = 1); so supp r_(i-1) is
  stages 1..i-1 of layer l plus pre-block stages. Stage i >= 2 depends on supp g (stages of layers l' > l, at steps
  <= max(D+1, D+h-l') <= D+h-l-1, using l' >= l+1 and h-l >= 2) and on the *predecessors* of supp m (pre-block stages,
  and predecessors of stages 1..i-1 of layer l, at steps < D+h-l by induction), never on stages 1..i-1 of its own
  layer. So all stages i >= 2 of layer l fit in step D+h-l.
- Block m uses steps D+1, ..., D+h = (m-1)^2 + 2m-1 = m^2; step D+1 holds h stages, step D+h-l holds h-l-1 (l =
  0..h-2); so at most h <= 2M-1 per step; last step M^2; M^2 + 1 = 2p-1-M for p = M(M+1)/2 + 1. Stage count
  1 + sum m(2m-1) = 1 + M(M+1)(4M-1)/6. The normalization D A D^{-1} keeps the sparsity. Correct.
- Small overstatement, harmless: for i >= 2, g is a combination of rows of deeper layers only (LOWER Lemma 2 and
  build.py); "and old rows" is not needed. The proof's conclusion is unaffected.

The consequences: with depth d the counting bound gives P >= (S_lin(p)-1)/(d-1) (with n_0 = 1, as in P3), and
S_lin(p) >= 0.236 p^(3/2) - O(p) [Q, LOWER Corollary 2; `stage_bounds.md`] gives about 0.118 p^(1/2) at d about 2p;
2M-1 is about 2 sqrt(2p). So Theta(p^(1/2)) at depth M^2+1 = 2p-1-M, for linear problems. Correct as stated, with the
file's own restriction (nothing about depth exactly p, nothing about nonlinear problems).

### 2.2 Table and computation

Rerun of `depth_of_construction.py 7` (laptop, 0.2 s, `depth_of_construction_rerun.log`; round 1 had rerun M <= 6
only): for M = 1..7, stages 2, 8, 23, 51, 96, 162, 253, depth M^2+1 = 2, 5, 10, 17, 26, 37, 50, max level width
2M-1, the schedule of the proof valid for the computed sparsity. All table entries agree. Counting-bound column: with
the lower bounds S_lin(4) = 4, S_lin(7) = 9, S_lin(11) = 17, S_lin(16) >= 30 (FINDINGS 151, caterpillar conditions
only), S_lin(22) >= 48, S_lin(29) >= 70 (`stage_bounds.md`, caterpillar table and `figures/lower_bounds.txt`),
(S_lin-1)/(d-1) = 0.75, 0.89, 1.0, 1.16, 1.31, 1.41, i.e. 1, 1, 1, 2, 2, 2 after rounding up. Correct.

Wording note on the [X] caveat: a residue that is nonzero modulo the prime comes from a nonzero rational entry, so the
dependencies seen modulo the prime are a subset of those over Q (for the rational system obtained by lifting the same
parameter choices; every division in `build.py` is by a residue that is nonzero, hence by a nonzero rational). So the
computed depth is a lower bound for that rational system deterministically, not "only with high probability", and
with the proof's upper bound the depth of that system is exactly M^2+1. Harmless; the proposition does not depend on it.

### 2.3 Remarks [H]

`tradeoff_model.py 30` (`tradeoff_rerun.log`) gives max level width 29, 18, 14, 11, 9 at depths 30, 39, 46, 54, 65, as
quoted, and the corrected "about p processors (width 29 at p = 30)" matches the model. The model's rule "a block (a, h)
needs r(r+1)/2 >= e + a with h = a + r - 1" is LOWER Lemma 3's condition D = e+a <= (h-a+1)(h-a+2)/2 with r = h-a+1;
a block then costs h = a + r - 1 steps for a degrees, i.e. r-1 extra steps, so at depth exactly p only blocks with
r = 1 (e = 0, a = 1) and Euler steps remain. Correct as a statement about the model, which is labeled [H] and is not a
lower bound, as the file says.

## 3. Numerical falsification test of Theorem 2 [N, weak evidence only]

`weighted_falsify.py` (own code): unknowns A (strictly lower), c, eta, beta; residuals A eta - C eta and the relative
defects of beta w eta = <omega_a Q_w> for all |w| <= q-1; scipy LM from random starts. Theorem 2 says that n = L(q)-1
stages are impossible; n = L(q) is a control. It is feasible for a = 0 (explicit methods of orders 4, 5, 6, 7 with 4,
6, 7, 9 stages exist) and for some a >= 1 (the prefixes of the stored 11-stage order-8 tableaux k104 and k42 have
s_m = L(m+1) at (q, a) = (4, 4), (5, 3), (6, 2)); the file does not claim that L(q) is attained for every a. Success: max residual < 1e-10 with all unknowns below 1e4.

| q | L(q) | a | n = L(q)-1: successes / starts (best max residual) | n = L(q) (control): successes / starts (best) |
|---|---|---|---|---|
| 4 | 4 | 0 | 0/100 (1.0) | 38/100 |
| 4 | 4 | 1 | 0/100 (1.0) | 19/100 |
| 4 | 4 | 3 | 0/100 (1.0) | 7/100 |
| 5 | 6 | 0 | 0/60 (2.1e-4) | 7/60 |
| 5 | 6 | 1 | 0/60 (4.5e-4) | 6/60 |
| 5 | 6 | 3 | 0/60 (9.4e-4) | 2/60 |
| 6 | 7 | 0 | 0/180 (7.3e-4) | 1/180 (best of the rest 1.7e-9) |
| 6 | 7 | 1 | 0/30 (8.5e-4) | 1/30 |
| 6 | 7 | 3 | 0/30 (9.7e-3) | 0/180 (best 1.5e-9) |
| 7 | 9 | 1 | 0/115 (8.7e-4) | 0/115 (best 1.6e-4) |
| 7 | 9 | 3 | 0/15 (7.7e-3) | 0/15 (best 2.0e-3) |

(Logs `falsify38.log`, `falsify58.log`, and the larger second runs `falsify38b.log`, `falsify58b.log`; counts for
q = 6, a = 0 and q = 7, a = 1 add the two runs.) Below the bound nothing converged and the best residuals stay at
1e-4 or above, while the controls succeed for q = 4, 5, and once each for q = 6, a = 0, 1. At q = 6, a = 3 and at
q = 7 the controls failed too, so those rows say nothing. This agrees with Theorem 2 and adds evidence only for
q = 4, 5 (and weakly q = 6); the proof check in Section 1.2 is what the verdict rests on.

## Files (all in `realization/checks/parallel_prefix_a/`)

- `CHECK.md` (this file).
- `prefix_own.py`, `prefix_own.log`: symbolic identities (a = 0..10), ratios and profiles, Lemma 1 and Corollary 3 on
  the 30 stored tableaux.
- `weighted_falsify.py`, `falsify38.log`, `falsify58.log`, `falsify38b.log`, `falsify58b.log`: Section 3.
- `depth_of_construction_rerun.log`, `tradeoff_rerun.log`: reruns of the two scripts cited by DEPTH_OF_CONSTRUCTION.

## Not checked

- Whether SP's stronger bounds (orders >= 8) hold for weighted tableaux (left open by the file, [H]).
- The "suffix" sketch beyond plausibility.
- The construction of LOWER itself (checked elsewhere: `../quadratic/CHECK.md`); I used only its dependency structure.
