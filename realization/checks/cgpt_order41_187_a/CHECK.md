# Check A: ChatGPT's exact explicit RK method of classical order 41 with 187 stages

Date: 2026-12-12. Checker A (arguments and reproduction), reporting to the realization supervisor. Another checker (B)
works independently; there was no coordination. Not peer reviewed, not formalized.

Checked: `cgpt/order41/` (README.md, method.py, layers.py, audit.py, chart.json, run.sh, verify.log) and the tableau
`search/solutions/s187_p41_exact_1.txt` (both untracked when checked; SHA-256 of these and of the main files they run
in `inputs.sha256`). The code they import from `cgpt/order39-40/`, `cgpt/exact33-34/`, `cgpt/priority-work/`,
`realization/checks/orders20_23_exact/`, `realization/moderate/`, `realization/certify30/cert2.py` and
`cgpt/certify-records-28-32/check_bush.py` is tracked and unmodified at commit 31da060 (`git status` shows no change
of tracked files there). Nothing in `cgpt/` was edited; all runs used scratch copies.

This builds on check A of orders 39-40 (`../cgpt_orders39_40_a/CHECK.md`, "A39-40" below), which checked the same
seed, reflection, ball-arithmetic constructor (`cgpt/order39-40/build.py`), pencil verifier (`pencil.py`) and join
(`cert2.py` body); those results are used as [Q] with section numbers. Check B of orders 39-40
(`../cgpt_orders39_40_b/CHECK.md`) found the stored order-39/40 decimals consistent with them [Q].

Labels: [P] proved (argument read and rederived here); [X] exact computation (own code, rational arithmetic);
[I] interval/ball arithmetic (the authors' certificate, rerun here); [N] numerical; [Q] quoted (location given);
[H] heuristic.

Notation (as in `realization/nonlinear/build/NOTES.md`): P_j = polynomials of degree <= j; J = integration from 0;
E_y u = u(y), I_y u = (Ju)(y); a row of order ("degree") k represents a functional on P_k; U_k = common kernel in P_k
of the available functionals of order >= k; n = dense order of the predictor, e = degree of the adjoint (correction)
system, g = number of marks, I = n + 1 - g = chain length; d = 23/25, a = 17/19 the two scales.

## 1. Verdict

| order | stages | file | verdict |
|---:|---:|---|---|
| 41 | 187 = 94 + 93 | `s187_p41_exact_1.txt` | **holds** (remarks 1-6 below do not change the result) |

Statement that holds: **there is a strictly explicit Runge-Kutta tableau with 187 stages and real algebraic
coefficients whose classical order (all rooted trees, general nonlinear systems) is exactly 41, and every printed
decimal v of a coefficient x satisfies |v - x| < 2e-190 max(1, |v|).** With the lower bound 110
(`figures/lower_bounds.txt`, line 36 [Q]) this gives 110 <= s_min(41) <= 187 over the reals. No earlier exact or
numerical method of order 41 is recorded in FINDINGS.md.

What the claim rests on:
1. [Q, I] The 47-stage order-20 seed and its support (zero weights on the 17 unmarked predictor stages, stage-error
   valuation >= 10 elsewhere), the row identity b^T A = b^T (I - C) and the reversed seed: A39-40, items 1-3 of
   Section 1 and Section 3.1. `run.sh` reruns the same seed certificate and word minor, with the same output
   (Section 2).
2. [P, X] The new layered opening (27 stages shared by both blocks), rederived in Section 3.1 and regenerated
   exactly by my own code.
3. [P, X, N] The predictor with two rational preparations and seven square preparations at degree 19, ten evaluations,
   dense order 20 (Section 3.2), and the correction with two rational preparations, six pencil preparations, the base
   row and the chain (Section 3.3); all counts and memberships recomputed by my own code (exact up to the first
   pencil and through the two rational preparations of the predictor; mpmath with 400 digits after that).
4. [I] The authors' ball-arithmetic certificates of every finite condition (Section 2, "what the certificates
   cover"), rerun here.
5. [Q] Lemmas A, B and Theorem E of `realization/nonlinear/build/NOTES.md` (Sections 1-3 checked in
   `realization/checks/nonlinear/CHECK.md`), and the `cert2.py` join (A39-40, Sections 1 and 5).
6. [I] Order not 42: 42 b^T c^41 - 1 in [-0.0256962931583249527321899114893 +/- 5.06e-33] on the exact tableau
   (`method.py`), and excluded again from the printed decimals with the 2e-190 bound and integer endpoints
   (`check_bush.py` via `audit.py`).

As in A39-40, order >= 41 is **not** certified by any interval computation on the decimals; it is Theorem E applied
to the exact tableau, with hypotheses items 1-4. The series tests are [N].

### Numbered corrections and remarks (none changes the result)

1. **Remark: the opening leaves dim U_17 = 2, and this explains the "dependent" predecessor equations.** After the 27
   layer stages, dim U_j = 0 for j <= 16, dim U_17 = 2, dim U_18 = 8 [X]. In the one-degree-at-a-time opening of
   order 40 (degrees 12-18), U_17 = 0 and dim U_18 = 8 (A39-40, `logs/mirror40.log` line 36). The README states only dim U_18 = 8,
   which is correct and is all the later steps need (U_17 is contained in U_18, and U_19 = 0 at the end forces
   U_17 = 0). In my replay the excess nullity of each rational preparation equals dim U_17 before it: predictor m = 9
   (dim U_17 = 2, solution space 3 instead of 1), m = 8 (1, 2 instead of 1); correction m = 8 (2, 2 instead of 0),
   m = 7 (1, 1 instead of 0); from then on U_17 = 0 and the systems are square and nonsingular [X]. So the four
   "dependent" systems are what makes fixed rational nodes possible at those four preparations; the README describes
   this correctly but does not say why. Not needed for the proof.
2. **Remark: abscissae outside [0, 1].** The README makes no claim about the range of c. From the printed decimals
   [N]: c ranges over [-0.498, 3.181]; outside [0, 1] are the seed stages already present in orders 39-40 (stages 7,
   8, 28, 37, 38, 39 and their reflected counterparts 147, 148, 177, 178, 179, all in [-0.50, 1.15]) and stage 105,
   c_105 = 3.1815, which is the stage of the size-1 pencil: its root -2.37116 in reversed coordinates gives
   1 - (23/25)(-2.37116) = 3.1815. The largest coefficient, |a_{105,70}| = 3.26e68, is in that row (a plausible
   source of the size, [H]). Order 40 had a similar stage at -81.24 (A39-40, remark 4).
3. **Remark: near-coincident abscissae.** The size-6 pencil root 4.648e-5 gives the physical node 0.9999572, 4.28e-5
   from c_187 = 1 (stages 110 and 187); other distinct nodes differ by at least 3.7e-5 [N]. Exactly equal nodes
   (distance below 1e-228 in the decimals) occur only at seed stages and their reflections, as in orders 39-40, and
   are allowed outside the support of a multiplication predecessor (Lemma A). The certificates check every division
   by a node difference that is used, and the separation of all reflected abscissae from the marks (H3), so these
   near coincidences affect only coefficient size.
4. **Remark: parts of the exact specification are only in the code.** The README's description of the layered opening
   ("Choose a rational functional eta ...") does not fix eta; the tableau uses the specific eta of `layers.py`:
   nodes and weights drawn by Python's `random.Random(37)` as k/101, 1 <= k <= 96, and the canonical RREF null-space
   basis. The rational preparations use the particular solution w = sum_i (i+1) v_i of the canonical null-space basis
   v_i, and the predictor's square preparations at (115+57m)/1031 (README gives this formula only for the "rational
   preparations"; `method.py` uses it for all nine predictor preparations). The README links `layers.py` and
   `method.py`, so this is complete as a specification.
5. **Remark: `has0` checks are consistency checks.** As in A39-40 (remark 5): in `express`, the unused equations of
   the overdetermined solves are checked only with ball `has0`. Their exactness follows from finite-dimensional
   duality (a functional on P_k that vanishes on U_k is in the span of the available ones) and the exact constructions;
   my replay checks every such membership exactly through the opening and the rational preparations, and with mpmath
   at 400 digits after that (largest relative residual 1.5e-391) (Section 3).
6. **Remark: the README's claim "An earlier construction attained 187 in prime fields"** agrees with
   `realization/nonlinear/build/results.jsonl` (p = 41, 187 stages) and `table.log` line 41 [Q]; "A separate
   enumeration proposes 183 stages as a heuristic target" agrees with `realization/recipe_enum/NOTES.md` Section 9.3
   (row "41, 42 | 183, 192") [Q].

## 2. Reproduction [I]

`sh cgpt/order41/run.sh`, unmodified, on a scratch copy of `cgpt/`, `realization/` and `search/solutions/`.

The run was started on the workstation (one core, 16 GB virtual-memory cap), but the workstation became unreachable
from the laptop right afterwards and stayed unreachable for more than an hour; its log could not be read. The run was
therefore repeated on the laptop, which is within the laptop's quick-check limit (27 s wall time, 149 MB maximum
resident set, one core): macOS, Python 3.13.9, python-flint 0.9.0 (in a scratch virtual environment), NumPy 2.3.4,
SciPy 1.16.2, SymPy 1.14.0, mpmath 1.3.0, FLINT 3.6.0 (Homebrew) via pkg-config.

| run | result | log |
|---|---|---|
| `sh cgpt/order41/run.sh` | exit 0; "Verified every byte of s187_p41_exact_1.txt"; every line of the log equals `verify.log` apart from the per-step "case resources" lines (`diff` empty) | `logs/run41_unmodified_laptop.log` |

Values confirmed by the identical log: the seed certificate (Krawczyk tests at radii 1e-87, 1e-400, 1e-72, 1e-300
passed; 21 b c^20 - 1 = 4.274e-9), the word minor (47 columns, certified ranks up to 47), "Rational preparation 9,
nullity 3", "8, nullity 2" (predictor), "8, nullity 2", "7, nullity 1" (correction), the six pencil sizes and
centers, "Stages: 94 predictor + 93 correction = 187", the bush interval of item 6, largest scaled export error
1.59e-190 (< 2e-190), the integer bush endpoints, largest |a| 3.2562e68 and |b| 3.1645e37, and the series tests
(scaled defect through order 41 at most 4.8e-123, 8.5e-127, 4.5e-121; at order 42 at least 1.4e60).

**What the [I] certificates cover** (read in the code; the ball arithmetic is that of A39-40, Section 2: FLINT arb
with outward rounding, divisions raise when the divisor ball contains 0, `solve` raises when a pivot ball contains 0,
`is0` = exactly 0 with radius 0):
- *Seed, word minor, reversal*: unchanged from orders 39-40 (A39-40, Section 2).
- *Layered opening* (`LayerSystem`): the 27 functionals are exact rationals from `layers.py`; their predecessor
  memberships and the identities "multiplication predecessor = previous functional" are checked there by exact
  `fmpq_mat` ranks and coefficient equality [X]. `method.py` then realizes the stages in ball arithmetic: the first
  stage of each layer by `express` (certified pivots), later stages with `previous=row`, i.e. the previous stage's
  signed row as the multiplication predecessor, whose correctness is the exact identity just mentioned.
  `available` replaces the chart's choice among the redundant rational rows by an exact basis (`fmpq_mat.rref`), so
  the solves use independent rows.
- *Rational preparations*: solved exactly in `layers.prescribed` (null space, check of every constraint, nonzero
  distinguished coefficient), then enclosed in balls.
- *Square preparations, evaluations, pencils, base row, chain, join*: the code of A39-40 (`System.prepare`,
  `System.stage`, `pencil.choose`, `rk.join`), with the same checks: certified nonsingular minors, nonzero predictor
  inputs z, exact zeros of every predictor multiplication predecessor on the 17 unmarked seed stages, full degree-19
  rank before the tenth evaluation and before the ninth chain stage, U_18 = 0 before the base row, pencil roots
  (derivative enclosure nonzero on the radius-1e-19 interval: at most one root; interval Newton inclusion on a
  radius-1e-600 box within 1e-19 of the center: existence), nonzero F_m coefficients, nonzero terminal-row entries,
  distinct marks, every reflected abscissa different from every mark, strictly lower triangular result, and
  `assert not rk.CHART` (all archived index choices consumed).
- *Not proofs*: the `has0` checks (remark 5); the series tests [N]; the integer bush enclosures through order 41 from
  the decimals (they contain 0, as they must, and prove nothing about the order).

## 3. The arguments [P], and the replay [X, N]

Own replay: `code/mirror41.py` (nothing from `cgpt/` imported; own Gauss-Jordan/RREF, kernels, preparations,
pencils, chain), log `logs/mirror41_predmpf.log`. It works at the level of functionals, which depend only on the seed's
functionals (E_0 of every order, E_1 of order 20, f -> int_0^1 t^j f of order 19 - j), on the rational data of
`layers.py`/`method.py` and on the pencil roots, not on the seed's coefficients or on the archived pivot choices
(the choices only select bases: a different basis of U or of the pencil's solution space multiplies the determinant
by a nonzero constant, and every solved system that fixes a functional is square and nonsingular or, for the rational
preparations, uses the canonical RREF basis). Exact rational arithmetic (python-flint `fmpq` as the number type only)
for the opening, the four rational preparations and the first pencil; mpmath with 400 digits for the seven square
predictor preparations onward (they are rational, but their exact entries grow too fast for a laptop check) and for
the correction after the first pencil. `code/compare_opening.py` confirms that my regenerated opening equals
`layers.opening()` exactly (27 nodes, degrees and functionals; `logs/compare_opening.log`).

### 3.1 The layered opening (27 stages instead of 28)

[P] A stage of degree k with functional f and node x is admissible iff f(J .) and f((t - x) .) on P_{k-1} lie in the
span of the available functionals of order >= k-1, i.e. iff f vanishes on J U_{k-1} and on (t - x) U_{k-1}
(duality; Lemma A of NOTES.md; A39-40, Section 3.2). A layer has nodes x_1..x_w and degrees k_1..k_w with
k_i <= k_{i-1} + 1 (true for every layer of `PLAN`, degrees min(start + i, cap)). Put P_i = prod_{j > i} (t - x_j)
(P_w = 1) and f_i(u) = eta(P_i u) on P_{k_i}, where eta annihilates P_0 U_{k_1-1} and P_i J U_{k_i-1} for every i,
with the kernels U taken at the start of the layer. Then:
- integration: f_i(Ju) = eta(P_i Ju) = 0 for u in U_{k_i-1}; adding rows only shrinks U, so this holds for the kernel
  at the time stage i is added;
- multiplication, i = 1: f_1((t - x_1)u) = eta(P_0 u) = 0 on U_{k_1-1};
- multiplication, i > 1: f_i((t - x_i)u) = eta(P_{i-1} u) = f_{i-1}(u) for u in P_{k_i-1} subset P_{k_{i-1}}, so the
  previous stage's row r_{i-1} (good of order k_{i-1} >= k_i - 1 with functional f_{i-1}, by Lemma A) serves as -m'.
  Its support has valuation >= 10 in the predictor (it consists of the previous stage and of rows already checked).
This is the README's argument; it is correct. The degree of eta needed is max_i (k_i + w - i) (`width`), and the
constraint count is dim U_{k_1-1} + sum_i dim U_{k_i-1}.

[X] Replay (`logs/mirror41_predmpf.log`): the layers (degrees in execution order 12, 13, 14, 15 | 13, 14, 15 | 14, 15 |
15 | 15, 16 | 15, 16, 17 | 16, 17, 18 | 16, 17, 18, 18 | 17, 18, 18 | 18, 18) agree with the README's table; counts by
degree 12: 1, 13: 2, 14: 3, 15: 6, 16: 4, 17: 4, 18: 7, total 27 (the one-at-a-time opening uses 1, 2, ..., 7 = 28 at
degrees 12-18). Every one of the 54 predecessor memberships holds exactly, and every later multiplication predecessor
equals the previous functional coefficient by coefficient. Starting from the seed functionals (dim U_j = 2j - 21 for
11 <= j <= 19), after the 27 stages dim U_j = 0 for j <= 16, dim U_17 = 2, dim U_18 = 8, dim U_19 = 17. The 27 nodes
are distinct multiples of 1/101. With eight other random seeds (1001-1008) the same plan passes every check and gives
the same dimensions, so the counts are generic for this plan, not an accident of seed 37 [X].

### 3.2 The predictor: dense order 20 in 94 stages

[P] Available functionals at the start: E_0 (stage 1, every order), E_1 (appended seed endpoint, order 20, valuation
>= 21 by order 20 of the seed), and b^T C^j with f -> int_0^1 t^j f of order 19 - j (A39-40, Section 3.1). With
y_i = (2i - 1)/21, i = 1..10 (the code's `Y`), preparation m = 9, ..., 1 is a degree-19 stage whose functional is a
combination of I_{y_1}..I_{y_m}, E_{y_1}..E_{y_{m-1}} with coefficient one on I_{y_m}, vanishing on J U_18 and
(t - x) U_18. Then the evaluations at y_1..y_10 (degree 20, multiplication predecessor 0). For i <= 9 the integral
I_{y_i} on P_19 is available by triangular substitution: I_{y_i} = G_i - (combination of I_{y_j}, E_{y_j}, j < i),
with G_i the preparation row (order 19) and E_{y_j} the earlier evaluation rows (order 20). Before the tenth, U_19 = 0
(certified), so I_{y_10} is available. With U_19 = 0 every functional on P_19 is a k-row of order 19, so Lemma B gives
dense order 20. Correct.

[P] Valuations (Lemma A): every predictor multiplication predecessor is certified exactly zero on the 17 unmarked seed
stages, so its support has valuation >= 10; the signed degrees are 12-19 and 2 * 10 >= 19 + 1 (equality at the
degree-19 preparations, so the bound is tight but sufficient); hence all new stages keep valuation >= 10, and the
evaluations (m' = 0, j = 20) have valuation >= 21 = n + 1. Marks: 0 (stage 1), the seed endpoint and the ten
evaluations, g = 12, all with valuation >= 21.

[X, N] Replay: before preparation m, dim U_18 = m - 1 (8, 7, ..., 0) in every step. m = 9 at 628/1031: 16 conditions
of rank 14 on 17 options, solution space 3; m = 8 at 571/1031: 14 conditions of rank 13 on 15 options, solution space
2 [X] (README and log: 3 and 2). m = 7..1 at (115+57m)/1031: 2(m - 1) conditions on 2m - 2 unknowns, square and
nonsingular, so the solution does not depend on the chart [N, 400 digits]. Every predecessor membership holds;
dim U_19 before evaluation i is 9 - i (8, ..., 1, 0) and 0 before the tenth; the integral at y_i is available for
every i. Count 48 + 27 + 9 + 10 = 94.

### 3.3 The correction and Theorem E

[P] The reversed seed (A39-40, Section 3.1) has the same available functionals, so the same 27 rational layer
functionals apply (realized in reversed generalized coordinates; no valuation condition is needed, since Theorem E
uses this block as a linear system). pi = monic polynomial with roots the physical marks 0, a, a y_i;
psi_9(t^j) = d^{-j} int_0^1 pi(1 - s) s^j ds (the code's `chain_functionals`: product of ((1 - y) - t) is pi(1 - t)),
psi_{i-1} = psi_i((t - x_i) .) with x_i = (3, 5, 8, 12, 15, 18, 21, 10, 16)/23, F_0 = psi_0, F_i = psi_i J. Same
normalization as orders 39-40 and `cert2.py`.
- Preparation m = 8, ..., 1 (degree e = 19): a combination of the 2m options F_0..F_m, psi_1..psi_{m-1} on P_19 with
  coefficient one on F_m, vanishing on J U_18 and (t - x)U_18. With x fixed these are 2 dim U_18 = 2m homogeneous
  conditions on 2m unknowns, generically only the zero solution; m = 8, 7 have solution spaces 2 and 1 (remark 1),
  so fixed nodes (115+57m)/1031 work there. For m <= 6 the integration conditions leave an m-dimensional space and the
  multiplication conditions give the square pencil L - xT (A39-40, Section 3.3, argument unchanged).
- Base row F_0 + sum G_m at 61/103 after U_18 = 0; chain stage i at x_i (degree 20) with integration predecessor
  F_i (triangular substitution through G_i for i <= 8, full degree-19 rank for i = 9) and multiplication predecessor
  the previous chain row (psi_i((t - x_i).) = psi_{i-1}); rho = r_9 C^i expands in the suffix products, which give
  (H1) at e = 19 for i <= I = 9 and (H2) at e + 1 for i <= 8 (A39-40, Section 3.3). Full degree-19 rank at the end:
  admissible at e = 19. (H3): all rho_s certified nonzero, all reflected abscissae 1 - d c_s certified different from
  the marks.
- Theorem E with n = 20, g = 12, I = n + 1 - g = 9 (asserted `len(marks) + len(CHAIN) == 21`), e = 19 <= n, all marks
  existing stages (g' = 0): classical order >= n + e + 2 = 41; its condition 2n + 3 >= p + 1 holds (43 >= 42).
  Count 48 + 27 + 8 + 1 + 9 = 93; total 94 + 93 = 187. Correct.

[X, N] Replay: before preparation m, dim U_18 = m (8, ..., 1). m = 8 at 571/1031: 16 conditions of rank 14 on 16
options, solution space 2; m = 7 at 514/1031: 14 conditions of rank 13 on 14 options, solution space 1 [X]. The first
pencil (m = 6) has rational data: its determinant polynomial (own exact determinants and interpolation) has degree 6,
is squarefree and has six real roots (4.648e-5, 0.178, 0.376, 0.499, 0.554, 1.0015) [X, SymPy root isolation to
width 5e-41]; the selected root 4.6483411195557897621469048600886e-5 is 8.9e-34 from the archived center, the
nearest other root 0.178 away. The later pencils [N, 400 digits]: all roots real (degrees 5, 4, 3, 2, 1), selected
roots 0.53702593259244758731196592747779, 0.88537523560082535999065765265842, 0.51099551969381218339038379459037,
1.0031996942796670301887486544416, -2.3711579564418110776494342808916, each within 4.5e-28 of its center
(radius 1e-19); nearest other roots 0.11, 0.027, 0.49, 1.02; nonzero derivative; one-dimensional null space (second
smallest singular value >= 6e-22 against <= 6e-416); nonzero F_m coefficient; residuals of the predecessor
conditions <= 8e-409. Then U_18 = 0, F_0 available, dim U_19 before chain stage i is 9 - i, F_i available for every
i, U_19 = 0 at the end. Rank decisions in the mpmath phase: smallest accepted pivot 7.8e-26, and no pivot candidate
between 0 and the tolerance 1e-200 occurred (every rejected candidate was exactly 0).

[P] Real algebraic: the seed is algebraic (A39-40, Section 3.3, last item); the layer and preparation data are
rational; each pencil root is a simple root of a polynomial whose coefficients are polynomial in earlier algebraic
numbers; all coefficients are rational functions of these.

## 4. Independent facts about the printed tableau [N]

`code/tableau_facts.py` (own reader, mpmath 300 digits; `logs/tableau_facts.log`): 187 stages, all 17,391 strict lower
entries and 187 weights listed, strictly lower triangular, 15,294 nonzero a_ij, 34 zero weights (stages 2-13, 15-19
and 142-153, 155-159: 17 in each block), sum b - 1 = 8.1e-239, max |a| = 3.2562e68 at (105, 70),
max |b| = 3.1645e37, c in [-0.498, 3.181] (remarks 2, 3).

## 5. Not done or not verified here

- The workstation copy of the run, and an own tree-by-tree test of the decimals (the order-39/40 test
  `code/tableau_check.py` takes about 10-12 minutes per file, beyond the laptop limit), were not completed because
  the workstation was unreachable. The authors' series test (three quadratic systems, 320 digits) ran in the
  reproduction; checker B's numerical tests cover the decimals.
- The exact (rational) replay of the seven square predictor preparations and of the evaluations: done in mpmath with
  400 digits [N]; their exactness rests on the authors' certified solves [I] and on the argument of Section 3.2 [P].
- Theorem E and Lemmas A, B themselves, the seed certificate programs and the `cert2.py` join (quoted, items 1 and 5).

## Files

- `CHECK.md` (this file); `inputs.sha256`.
- `code/mirror41.py` (own replay; run as `MIRROR_NUM=fmpq MIRROR_PRED_MPF=1 python3 -I code/mirror41.py
  cgpt/order41/chart.json 400 --generic 8`, about 20 s; needs python-flint for `MIRROR_NUM=fmpq`, otherwise it uses
  gmpy2 or `fractions` and is much slower); `code/compare_opening.py`; `code/tableau_facts.py`;
  `code/tableau_check.py` (copy of the order-39/40 check A tree test, not run here); `code/launch.sh` (workstation
  launcher).
- `logs/run41_unmodified_laptop.log`, `logs/mirror41_predmpf.log`, `logs/compare_opening.log`,
  `logs/tableau_facts.log`.
