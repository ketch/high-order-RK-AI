# Check of `realization/parallel/NOTES2.md` (round 2), checker A

Date: 2026-12-11. Independent checker A: line-by-line reading of the proofs, reruns of the author's tests, and my own
tester. All computations on the workstation, core 11, in `~/rk_chk_par_a/` (logs copied here). Labels as in NOTES2:
[P] proved by hand, [X] exact, [M] modulo a prime, [N] numerical, [H] heuristic or interpretation.

Notation. As in NOTES2: s stages, depth = number of levels, n_L = stages on level L, P(p) = least number of processors
at depth p for classical order p, S_dep(p) = least s at depth p, S_2(p) = least s on 2 processors at depth p.
SP = `writeup/proof/short_proofs.tex`. A *schedule in d steps on P processors* puts every stage at a step 0..d-1 after
all the stages it depends on, with at most P stages per step (this can differ from the level sizes, since a stage may be
run later than its level). e = number of window levels minus 1 (Section 3.6 of NOTES2); h = floor(e/2).

## Verdict: holds with corrections

| item | claim | verdict |
|---|---|---|
| 3.1 | A moves columns up / rows down one level | **correct [P]** |
| 3.2 | stage order <= level | **correct [P]** |
| 3.3 | minimal realizations keep a level structure with n'_j <= n_j | **correct [P]** |
| 3.4 | under d_j = j-1 (j <= 4): stage 4 on level >= 2, stage 5 on level >= 3 | **correct [P]**; the author's reading of SP lem:opening is right (details below). Wording: the bound n'_1 + n'_2 <= 3 is for the column-minimal realization, not for the method's own levels unless the method is column-minimal |
| 3.5 | order conditions as chain quadratures | **correct [P]** (a restatement) |
| 3.6 | exact values cannot certify rank > floor(e/2)+1 on a window of e+1 levels | **conclusion correct, argument incomplete**: the text bounds only fully known square submatrices; a partially known matrix can force a larger rank in general. One-line repair (Gauss quadrature completion) below; it also covers mixed letter counts |
| "pivot inequalities" | dim U_L(i) + dim V_L(k) <= max(i,k)+1, lower bounds sum to i+k+2-p <= 1 | **correct** |
| methods | 11 new files: order, depth, profile | **confirmed [N]** by my own tester and by rerunning `check_method.py` and the project testers (table below) |
| P(9) <= 3 [N] | from k120 | **confirmed [N]**; the close pair in k120 is not a confluent artifact (|b| (c_3-c_2) ~ 1e-3); better witness: k135 merged to 24 stages (no close pairs) |
| k135 | stages 2, 3 identical; merging gives 24 stages, depth 9, 3 processors | **confirmed [N]**; also b_5 = 0 (not mentioned) |
| S_dep(8) = 11 [N] | three 11-stage methods, each needs one level of width 3 | **confirmed [N]**: exhaustive scheduling shows each of the three needs 3 processors in 8 steps (no rearrangement fits 2). Lower bound 11 = S(8) is proved (SP thm:eight; Butcher 1985) |
| S_2(8) <= 12 [N] | four 12-stage methods on 2 processors | **confirmed [N]** |
| P(9) >= 3 (numerical only) | screen sound, controls comparable | **supported, but weaker than stated; see Section 3**. The screen is a reasonable filter with false positives. The 3-processor control is an *underdetermined* system (301 unknowns, 256 conditions), so it is not comparable. The depth-10 control, which the author never screened, is the comparable one. In my rerun, 2 of its 11 float64 successes polish to genuine methods (k38, k53: 1e-75, linear order exactly 9, depth 10, 2 processors) and 9 fail. So the comparison is **2 regular solutions in 60 starts at depth 10 vs 0 in 234 at depth 9**, not "many regular solutions" (NOTES2 4.2) |

## 1. The lemmas (Section 3 of NOTES2)

**3.1.** Correct as written: (Ax)_i sums over k with lev(k) < lev(i); if lev(i) <= j all such k have level < j. Rows by
transposition. Consequences for words: eta vacuously vanishes on levels < 0, each A raises the bound by one, C keeps
supports; b is supported on levels <= p-1. Correct.

**3.2.** Correct. J^{l+1}1 = t^{l+1}/(l+1)!, so r = A^{l+1}1 - C^{l+1}1/(l+1)! has polynomial zero and lies in
F_{l+1}; A^{l+1}1 vanishes on levels <= l (3.1), so r_i = -c_i^{l+1}/(l+1)!. The classical restatement needs C(l+1)
at stage i and at every stage it depends on transitively, as the text says.

**3.3.** Correct. I checked: U_j = U cap V_{>=j} is C-invariant (C diagonal) and A U_j is in U_{j+1} (3.1 and AU in U);
a C-eigenvector basis adapted to the filtration exists because each U_j splits into its eigenspace components and
U_{j+1} cap E_lambda is a subspace of U_j cap E_lambda; A maps a level-j basis vector into span(levels >= j+1), so A is
strictly lower triangular (zero blocks within a level) when sorted by level; U_j/U_{j+1} injects into
V_{>=j}/V_{>=j+1}, giving n'_j <= n_j. The new eta is the coordinate vector of eta, A'eta' = C'eta', and b' = bP gives
the same values b w eta. Note that the realization's levels are the *assigned* levels of the basis (A' has nonzero
entries only from lower to higher assigned level), which may be larger than the dependency levels of A'; Lemma 3.1
holds for assigned levels, which is all that 3.4 uses.

**3.4 and the reading of SP lem:opening.** I read the proofs of lem:min, lem:sep, lem:growth, thm:count, lem:prefix and
lem:opening in SP (lines 320-700 of the current file). Where lem:opening uses minimality:
- *u_j exists*: needs dim F_j = j-1 and stages 2..j+1 to exist (j <= 4). SP cites n >= 10 from thm:count. For the
  column-minimal realization of a tableau of order p >= 8 this also holds: the even-p bound uses only (eq:cut-E) with
  l = 4, lem:sep (column part: needs eta_1 != 0, which follows from column spanning, and the pairing (eq:pair), valid
  for every generalized tableau) and lem:growth (no spanning used). Simpler: n >= dim E_4 = 5 + d_4 = 8 >= 5 suffices.
  (The odd-p case of thm:count uses b_n != 0, i.e. *row* spanning, via lem:end; it is not needed here.)
- *uniqueness of u_j and the nonzero entry at stage j+1*: lem:prefix, which uses only (*) = column spanning plus
  2AC eta - C^2 eta in F_2.
- *Step 1*: lem:prefix (injectivity of F_4 on stages 2..4 when d_4 = 3), lem:sep (column part), nilpotency of C^+A.
- *Step 2*: "as in the proof of lem:prefix": column spanning again.
- Steps 3, 4: algebra.
No step uses row spanning or global minimality. So the author's reading is correct: lem:opening holds for any
generalized tableau of order p >= 8 whose word columns span K^n (as for the column-minimal realization of 3.3), with
d_j = j-1 for j <= 4.

The proof of 3.4 is then correct: u_3 (A^2 eta - C^2 eta/2) = 0 because A^2eta - C^2eta/2 is in F_2, a subspace of F_3, so
u_3 A^2 eta = (1/2) int_0^xi t^2 dt = xi^3/6 != 0; likewise u_4 A^3 eta = xi^3/6 (u_4 P(C) eta = P(xi) for P = t^3/6).
A^2 eta vanishes on levels 0, 1 and A^3 eta on levels 0..2 (3.1), and stages are sorted by level, so stage 4 has level >= 2
and stage 5 level >= 3. Hence levels 0..2 lie in stages 1..4 (n'_1 + n'_2 <= 3) and levels 0..1 in stages 1..3
(n'_1 <= 2). (The products u_j x are ordinary products, since u_j has no entry at stage 1.)

Correction (wording): Section 0 item 3 says "at most 3 stages on levels 1-2"; this is about the column-minimal
realization (n'_j). For the method itself it follows only when the method is column-minimal (then n'_j = n_j because
sum n'_j = s = sum n_j). All tableaux tested in 3.7 are column-minimal, and none has d_4 = 3, so this is never in force
for them, as NOTES2 says.

**3.5.** Correct. b w 1 expands into chains i_1 < ... < i_m with the letters C_{k_r} on node r; the exact value is the
iterated integral of Q_w = w(J, t)1, i.e. the simplex integral. The window statement: a contributing chain needs r-1
predecessors and m-r successors, so lev(i_r) is in [r-1, p-1-(m-r)].

**3.6.** The facts used are right: rows b u with a letters A live on levels <= p-1-a and columns w1 with j letters A on
levels >= j (3.1); known entries have at most e letters C; by 3.5 the entry is a moment of the uniform order statistics
of m = a+j+1 points; the Markov property gives E[f g] = E[E[f|t_{j+1}] E[g|t_{j+1}]] with E[f|t_{j+1} = x] = const x^{deg f}
and E[g|t_{j+1} = x] a polynomial of degree <= deg g. The example e = 2 is right (E[t_r t_s] = r(s+1)/((m+1)(m+2)) for
r <= s, an outer product, rank 1).

Gap: the text concludes from "the largest fully known nonsingular square submatrix has size at most h+1" that "the rank
bound obtainable from the exact values is at most h+1". For a partially known matrix the least rank over all completions
can exceed the largest fully known nonsingular submatrix (e.g. [[x, 1], [1, 0]] has rank 2 for every x). Repair (makes
the statement exact): in polynomial terms the known entry is the SP pairing <P_u Q_w> with P_u divisible by (1-t)^a and
Q_w by t^j (this also covers rows with >= a and columns with >= j letters A), so it equals
int_0^1 t^j (1-t)^a Ptilde_u Qtilde_w dt with deg Ptilde_u + deg Qtilde_w <= e. Gauss quadrature for the weight
t^j(1-t)^a with h+1 nodes is exact to degree 2h+1 >= e, so the matrix with entries sum_i omega_i Ptilde_u(x_i) Qtilde_w(x_i)
agrees with every known entry and has rank <= h+1. Hence no argument that uses only the exact values on such a window can
certify rank > h+1 (and h+1 is attained by the Hankel block). The conclusion "any processor bound must come from the
residual spaces" is an interpretation [H]: it excludes arguments that use the exact values *alone*, not arguments that
combine them with structural constraints on the unknown entries.

**"Pivot inequalities by level".** Correct: U_L(i) and V_L(k) are orthogonal under <.,.> (disjoint supports and
(eq:pair) with k+i <= p-1), the pairing P_k x P_i is nondegenerate on the smaller space, so the sum of dimensions is at
most max(i,k)+1; the lower bounds i-L and k+L+2-p come from the monomials t^r (r = L+1..i) and (1-t)^r
(r = p-1-L..k), and they sum to i+k+2-p <= 1.

## 2. The 11 new methods

Own tester `own_check2.py` (written from scratch: trees as multisets of subtrees, counts 1, 1, 2, 4, 9, 20, 48, 115, 286,
719 for orders 1..10; elementary weights at 110 digits; caterpillar trees = every vertex has at most one non-leaf child,
2^(k-2) of order k; levels from the exact decimal strings and with thresholds 1e-60..1e-20; least number of processors by
exhaustive backtracking over schedules in `depth` steps). Log: `own_check2.log`. Reruns of the author's
`check_method.py` (both project testers) and of `linear_series.py` / `forest_random.py` for the linear files: `testers2.log`.
The 9 classical files on the workstation are byte-identical to the author's `~/rk_parallel2/pol/` copies; the other two
and the 25-stage ones differ only in the header lines added later.

| file | s | levels | least processors (exhaustive) | max residual through p (all trees) | order p+1 (all / caterpillar) | check_method / testers |
|---|---|---|---|---|---|---|
| s11_p8_d8_w1112131_k104 | 11 | 1,1,1,1,2,1,3,1 | **3** | 4.8e-76 | 1.5 / 1.3 | PASS |
| s11_p8_d8_w1112131_k42 | 11 | 1,1,1,1,2,1,3,1 | **3** | 1.5e-75 | 1.4 / 1.3 | PASS |
| s11_p8_d8_w2111131_k8 | 11 | 1,2,1,1,1,1,3,1 | **3** | 3.6e-75 | 1.2 / 1.2 | PASS |
| s12_p8_d8_w1122221_k27 | 12 | 1,1,1,2,2,2,2,1 | 2 | 2.8e-75 | 1.6 / 1.6 | PASS |
| s12_p8_d8_w2112221_k47 | 12 | 1,2,1,1,2,2,2,1 | 2 | 3.9e-76 | 3.4 / 1.0 | PASS |
| s12_p8_d8_w2122121_k85 | 12 | 1,2,1,2,2,1,2,1 | 2 | 5.1e-76 | 1.1 / 1.1 | PASS |
| s12_p8_d8_w2122211_k7 | 12 | 1,2,1,2,2,2,1,1 | 2 | 2.1e-76 | 1.0 / 1.0 | PASS |
| s25_p9_d9_w33333333_k120 | 25 | 1,3,...,3 | 3 | 3.8e-59 | 1.4 / 1.4 | PASS |
| s25_p9_d9_w33333333_k135 | 25 | 1,3,...,3 | 3 | 8.1e-60 | 1.0 / 1.0 | PASS |
| s11_p8lin_d8_w2112121_k42 | 11 | 1,2,1,1,2,1,2,1 | 2 | caterpillar 8.0e-76; all trees: order 5 fails (11) | caterpillar 1.0 | linear_series: order 8 to 1.5e-76, order 9 7e-3 / 2.6e-2 |
| s11_p8lin_d8_w2122111_k51 | 11 | 1,2,1,2,2,1,1,1 | 2 | caterpillar 4.8e-75; all trees: order 5 fails (6.1) | caterpillar 1.0 | linear_series: order 8 to 3.3e-75, order 9 1e-2 / 2.2e-2 |

In every file the listed entries of A are exactly the full level mask, and the levels are the same for all thresholds.
The 25-stage files store 61 significant digits, so their residuals (3.8e-59, 8.1e-60) are at the rounding level; the
header value 3e-75 refers to the unrounded polish. The other numbers in NOTES2 Sections 2 and 4.1 (nodes, max |a_ij|,
max |b_i|, gaps) agree with my output where I compared them.

**S_dep(8) = 11 [N].** Each 11-stage method needs 3 processors also for schedules that run a stage later than its level
(exhaustive search, `own_check2.log`). This settles the
question whether the width-3 level could be removed by rescheduling: it cannot, for these three tableaux. The claim is
an upper bound [N] plus the proved lower bound S(8) = 11; it does not say that every 11-stage depth-8 method needs 3
processors (11 stages on 2 processors: not found, 7000 starts in round 1).

**k120 (P(9) <= 3).** The close pair is stages 2, 3 on level 1 (rows (c_2) and (c_3), c_2 = 0.640878, c_3 = 0.641795, gap
9.17e-4, b_2 = 1.3311, b_3 = -1.3030). `diag_k120.py` (log `diag_k120.log`) writes
b_2 K_2 + b_3 K_3 = (b_2+b_3) K_mid + (b_2-b_3)(c_2-c_3)/2 * (divided difference): the coefficients are 0.028 and
-1.2e-3, and the same split of the columns a_i2, a_i3 (i >= 5) gives derivative coefficients at most 4.5e-4 in absolute
value, against merged entries a_i2 + a_i3 up to 1.3. A confluent artifact (a limit needing derivative evaluations) would
show weights of size about 1/gap; here |b| gap is about 1e-3, and the coefficients are bounded (max |a_ij| 4.57). The gap
did not move during the polish (float64 start: gap 9.171e-4; polished: 9.17e-4), and the method satisfies all 486
conditions to the 61-digit rounding level, so it is a genuine order-9 tableau. If the gap closed along the family with
bounded b, the limit would be a reducible method like k135, which is also harmless. My judgment [H]: not an artifact,
and polishing cannot turn this into a non-RK object without the weights growing like 1/gap, which is not what is seen.
I did not run a continuation to a better-separated member of the family.

**k135.** Rows 2 and 3 are identical as exact decimal strings (both equal to (c_2) with c_2 = 0.36528). b_2 + b_3 = 0
exactly in the stored decimals; b_4 = -3.6e-75 and **b_5 = 8.6e-76** (NOTES2 mentions only b_4). Merging (`merge_k135.py`:
b_2 := b_2 + b_3 = 0, a_i2 := a_i2 + a_i3, stage 3 removed; exact rational sums) gives `s24_p9_merged_k135.txt`: 24
stages, all 486 conditions to 8.1e-60, order 10 fails (1.0), levels 1,2,3,3,3,3,3,3,3 (depth 9), least processors 3 in 9
steps, smallest same-level row distance 0.25 (the three c = 1 stages on level 8 have different rows), max |a_ij| 1.54,
max |b_i| 0.62. The merged stage 2 has b = 0 but a nonzero column (max 0.62), so it cannot be dropped. This 24-stage
tableau is a cleaner witness for P(9) <= 3 [N] than k120. Note that the polish converged here to a *reducible* point (two
equal stages with opposite weights 24.05): polishing can converge to such degenerate points; they are harmless when, as
here, the reduced method keeps depth and order.

## 3. The numerical evidence for P(9) >= 3

**The screen (`newton64.jl`).** I read it and reran it. Gauss-Newton on the free entries, minimum-norm step from an SVD
truncated at 1e-10 sigma_max, step halving on the 2-norm (12 halvings), stop when no decrease. The judgment "pass" is
made by eye from the printed 2-norms (drop by 10-100 to about 1e-13 or 1e-14). As a filter it is reasonable: a point
near a regular solution must show a fast drop; the depth-9 two-processor points show none (my rerun reproduces the
author's numbers exactly: k62 3.3e-11 -> 8.9e-12, then flat; k97, k131, k1016, k2303 flat from the start). Two caveats:
(i) it has false positives (NOTES2 4.3 says so), so only the BigFloat polish decides; (ii) a solution set that is singular
at the solution (non-constant rank) would converge only linearly and could be classified as "stall" after 2-3 steps;
the stalls here are at the starting value (no decrease at all), which points to an inconsistent linearization rather
than a slow convergence, so (ii) does not seem to apply. The rank threshold 1e-10 is conservative compared with the
float64 resolution (about 1e-14 sigma_max); a regular solution with sigma_min/sigma_max below 1e-10 in the needed
directions would be missed. The reported sv[rk] are 3e-7 to 8e-6 (relative), so this is not what happens at these points.

**The controls are not comparable.**
- *Depth 9, 3 processors* (40 starts, 10 successes, 9 pass): 301 unknowns for 256 linear conditions, an
  **underdetermined** system. That LM finds solutions there says nothing about how often it finds solutions of the
  overdetermined depth-9 two-processor system (145 unknowns, 256 conditions). I polished all 10 points (`ctrl2.log`):
  all 10 converge to 1e-75 or better. So they are genuine, but in an easy regime (one of them, k10, even has two unused
  stages, by `own_ctrl.log`).
- *Depth 10, 2 processors* (60 starts, 11 successes; 181 unknowns, 256 conditions). The author never screened these
  points. My rerun of the author's screen and polish (`ctrl.log`) gives the following. The screen drops to <= 1e-13 for
  k23, k38, k53 and nearly so for k51, and stalls for the rest. The BigFloat polish (256 bits, 15 iterations) converges
  quadratically only for **k38 and k53** (final 1.1e-75 and 2.4e-75). The other 9 stall or decrease slowly: k0 1.1e-12,
  k10 8.2e-13, k12 1.2e-12, k17 1.9e-13, k23 1.5e-14, k33 3.2e-13, k34 9.0e-11, k48 1.2e-12, k51 7.3e-14. My own tester
  (`own_ctrl.log`) confirms k38 and k53: caterpillar conditions through order 9 to 2e-59, order 10 violated (0.75, 0.2),
  depth 10 with level sizes 1,2,...,2, 2 processors, smallest same-level row distances 0.72 and 0.19, max |a_ij| 2.3
  and 2.9. The screen again had false positives (k23, k51).
  So the comparable control gives **2 regular solutions in 60 starts**, against **0 in 234** at depth 9. If the depth-9
  success rate were the same as the depth-10 one, the probability of 0 in 234 is about 0.01 (Beta(3, 59) posterior for
  the depth-10 rate from 2/60 under a uniform prior: E[(1-r)^234] = 59*60*61/(293*294*295) = 0.0085) [N/H]. This
  supports the author's conclusion, but more weakly than "many regular solutions". Also, the depth-9 problem has fewer
  unknowns (145 vs 181), so equal success rates are not the right null hypothesis either.
- *Linear order 8, 2 processors, 15 stages* (calibration): 113 unknowns, 128 conditions; closer, but much less
  overdetermined.
- A tighter comparison from round 1: tight cases where solutions exist are found at rates of about 1-2% per start on the
  right profile (classical order 8, 11 stages: 2/150 and 1/150; linear order 8, 11 stages on 2 processors: 3/200, 1/200,
  3/200, and 0/200 on the other 31 profiles). At such rates, 234 linear starts at depth 9 would be expected to give a
  handful of float64 successes (3 were found). At depth 10 only 2 of 11 float64 successes were regular. So the depth-9
  failure is consistent with nonexistence. It is also consistent, at the 1% level computed above, with a rare-success
  regime. The counts make nonexistence likely but do not settle it.

Search settings are otherwise the same across the linear runs compared (`psearch.jl`, geodesic LM, "nodes" starts,
seed 1, coefficient bound 0, 4000 iterations; checked in the log headers), and the start and success counts of the
table in NOTES2 4.2 agree with the logs (classical: 55 gauss + 60 + 21 + 11 + 400 nodes = 547 starts, 2 successes;
linear: 150 nodes (3 successes) + 84 gauss (0)).

## 4. Problems found (for the author / supervisor)

1. NOTES2 4.2 says "depth 10 on 2 processors ... give[s] many regular solutions of linear order 9", but the author never
   screened or polished those points. In my rerun, only 2 of the 11 float64 successes are regular (k38, k53, files in
   `ctrl/`); the other 9 are not. The 3-processor control is underdetermined (301 unknowns, 256 conditions) and says
   little. Suggested wording: "no two-processor solution at depth 9 in 234 linear starts, against 2 regular solutions in 60
   starts at depth 10 (a difference at about the 1% level)". The two depth-10 tableaux are worth keeping: they show
   P_lin(9) <= 2 at depth 10 [N].
2. NOTES2 3.6: the step from "largest fully known nonsingular submatrix" to "rank bound obtainable" needs the completion
   argument (Gauss quadrature, above). Conclusion unchanged.
3. NOTES2 0 item 3 / 3.4: "at most 3 stages on levels 1-2" holds for the column-minimal realization; say so.
4. NOTES2 4.1: k135 also has b_5 = 0 (to 1e-75). The merged 24-stage method is the better witness for P(9) <= 3; it
   could be stored (24 stages, depth 9, levels 1,2,3,...,3).
5. Minor: the 25-stage files keep 61 digits, so their stored residual is 1e-59/1e-60, not the 1e-75 of the header line.

## 5. Files (all in this folder; workstation copies in `~/rk_chk_par_a/chk/`)

- `own_check2.py`, `run_own.sh`, `own_check2.log`: own tester, all 11 files.
- `run_testers2.sh`, `testers2.log`: reruns of `check_method.py` and of the project testers.
- `merge_k135.py`, `s24_p9_merged_k135.txt`, its check is in `own_ctrl.log` (last block): the merged 24-stage tableau.
- `diag_k120.py`, `diag_k120.log`: the close pair of k120.
- `run_ctrl.sh`, `run_ctrl2.sh`, `ctrl.log`, `ctrl2.log`: rerun of the screen and polish on the depth-9 two-processor
  points and on the two controls. `ctrl/s19_p9lin_d10_k38.txt`, `ctrl/s19_p9lin_d10_k53.txt` are the two polished
  depth-10 two-processor tableaux of linear order 9 (written by the author's `polish.jl`). The ten 25-stage
  3-processor control tableaux stay on the workstation (`~/rk_chk_par_a/chk/ctrl/`).
- `run_own_ctrl.sh`, `own_ctrl.log`: my tester on k38, k53, one 3-processor control and the merged k135.
- `run_lemtest.sh`, `lemtest.log`: rerun of the author's `lemma_tests.py`. It reproduces NOTES2 3.7 for the nine depth-8
  files: dim U = s, n'_j = n_j, and d_1..d_4 = 0, 1, 2, 4. For the merged 24-stage k135: dim U = 24, n'_j = n_j, and
  d_1..d_4 = 0, 1, 3, 8.

Compute: one core (11) on the workstation, every job single-threaded and under 16 GB virtual memory. The total was
about one hour of CPU time, mostly the BigFloat polishes.
