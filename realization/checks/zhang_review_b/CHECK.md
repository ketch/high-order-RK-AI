# Check B of the three reports on D. K. Zhang's RKResearch archive

Date: 2026-12-11. Independent checker B (one AI agent), laptop only, each run under 1 minute and well under 1 GB.
Reports checked: `realization/zhang_review/ERK.md`, `DIRK.md`, `GENERAL.md`. Focus of check B: independent
recomputation with own code. Nothing was imported from `realization/zhang_review/` or from Zhang's archive; the archive
(`external/RKResearch/`, read-only) was used only as data (JSON/CSV read with `python3 -I`) and as the source of
definitions (READMEs). Zhang agreed to any use; the archive is summarized, not copied. Not peer reviewed.

Labels: [X] exact computation over Q; [M] computation modulo a prime; [N] numerical (high precision unless stated);
[P] short argument given here; [Q] quoted (path given); [H] judgment. All numbers below come from the logs in `logs/`.

Notation: grade of a rooted tree = size - 1. Phi(leaf) = 1, Phi([t_1..t_m]) = prod_i A Phi(t_i) (componentwise
product); c = A1, C = diag(c), Y = I - C. E_g = span{Phi(t): grade <= g}; F_g = {Phi(alpha): model(alpha) = 0}, the model
of t being (|t|/gamma(t)) X^(|t|-1), so F_g = span{Phi(t) - (|t|/gamma(t)) c^(|t|-1)}; f_g = dim F_g (Zhang's "pure
space", `external/RKResearch/ai-generated/research/erk12-nineteen-aligned-five-seven-terminal-alias-ranks/README.md`).
Aligned: bA = bY. Full spread: F_6 = F_5 + C F_5; one-spill: dim(F_5 + C F_5) = 6 < f_6 = 7 (same file, Section 3,
and `erk12-nineteen-aligned-five-seven-unprotected/README.md`). For DIRK, e_j = dim E_j.

## Verdicts

| report | verdict |
|---|---|
| `ERK.md` | **holds** (every item in scope recomputed; only immaterial differences in the last digits of residual sizes) |
| `DIRK.md` | **holds with corrections** (corrections 1-2 below; conclusions unchanged) |
| `GENERAL.md` | **holds with corrections** (corrections 3-4 below; one claim can be upgraded from [M] to [X]) |

## Corrections (numbered)

1. **DIRK.md, Section 1, method `dirk_methods/s4_p5_c1nonzero.txt`.** The stored tableau satisfies the order-5
   conditions to 1.4e-15, but its entries are accurate only to about 2e-6: it lies next to a *singular* solution.
   Unconstrained Gauss-Newton at 60 digits from the stored values converges only linearly (residual ratio 1/4 per step,
   2.1e-30 after 29 steps), with b_1 -> 0 (8.6e-46) and a_44 -> 0 (4.1e-16, halving per step)
   (`logs/refine_s4_p5.log`). With b_1 = a_44 = 0 imposed it converges quadratically to residual 1.2e-47, and the
   17 x 11 Jacobian has full column rank (smallest singular value 1.9e-3) (`logs/refine_s4_p5_fixed.log`) [N]. So the
   nearby method has **b_1 = 0 and a_44 = 0** (stored values -3.7e-14 and 4.4e-7 are artifacts). It still has
   a_11 = c_1 = 3/10, no zero row and no node equal to 0 (c = 0.3, 0.155051, 0.644949, 1; stages 2-4 carry the
   3-point Radau quadrature), so the conclusion of DIRK.md stands. The refined tableau is
   `methods/s4_p5_dirk_a11_3over10_b1_0_a44_0_refined.txt` (orders <= 5 hold to 6e-48 in `ordercheck.py`, order 6 fails
   at 1.7e-3); it should replace the stored one or be cited with it. (The 3-stage order-4 method refines
   quadratically to 7.8e-62 with one zero singular value, i.e. a one-parameter family; no correction.)
2. **DIRK.md, Section 1, "Scan of all 129 tableau JSON files".** The count 129 is not reproducible from the scripts in
   `dirk_scripts/` (none scans the archive), and depends on what counts as a tableau file. My scan
   (`code/dirk_json_scan.py`, any value under a key `A` that is a square or triangular list of lists, at any depth;
   entries tested for exact zero, including Zhang's rational-function format `[num coeffs, den coeffs]`) finds 691 JSON
   files under `research/*dirk*/`: **110 files with 142 Butcher matrices in DIRK folders not named SDIRK/strict, of which
   exactly one matrix has a nonzero first row** (`dirk12-factorial-midpoint-21/tableau21.json`, a_11 = 1/2), and 16 files
   (21 matrices) in SDIRK/strict folders, all with nonzero first rows, as expected for strict SDIRK [X, reading]. The
   statement of DIRK.md (only one non-SDIRK DIRK tableau has a nonzero first row) holds; the number should be stated
   as "110 files / 142 matrices by the criterion of check B" or with the report's own criterion written out.
3. **GENERAL.md, Section 3, item 1, "Limits".** "With Python Fraction the exact check of the 57-stage order-16 file
   did not finish in 50 s" is a property of that implementation, not of the method (and there is no 57-stage order-16
   file; presumably `s57_p15_...` checked through order 16 is meant). My span-closure verifier (Python `Fraction`, fully
   reduced echelon basis) checks `s57_p15_d15_oddgbs3_5_7_9_11_13_15_exact.txt` through order 16 over Q in 1.9 s, and
   the 92-stage order-20 pipeline method `realization/parallel/high_order/methods/s92_p20_d20_pipe_exact.txt` over Q
   in 38 s: **all rooted trees through order 20 hold exactly over Q and the first failure is at order 21**
   (`logs/spancheck_other.log`) [X, one program, see the controls below]. This upgrades the report's [M] (modulo
   2^31 - 1) for that file to [X]; I also reproduced the [M] result (2,585 candidates in my scheduling, 2,971 in the
   report's; the count depends on the order of insertion and is not an invariant).
4. **GENERAL.md, Section 1.1, minor.** The odd-p count is right; I add that Zhang's statement for **even** p (levels
   2, 4, ..., p, 1 + p^2/4 stages, exact order p) also checks out: own tableaux for p = 2..16, both parities, have exact
   order p over Q and fail at p+1 (`logs/spancheck.log`) [X]. No correction to the text is needed, but the [Q] for the
   even case can be backed by this [X].

Remarks that are not corrections: ERK.md reports max order-12 defects 3.4e-110, 4.1e-110, 2.3e-110 for balanced,
minerr, smallcoef; I get 1.0e-110, 1.5e-110, 5.6e-111, and 1.0e-108 (report: <= 5.3e-107) for the 22-stage method
through order 13; both are far below the accuracy of the stored decimals (FINDINGS 72: within 1e-109 of the exact
methods) and differ only through rounding in different fixed-point programs. ERK.md says every rank decision had a gap
"at least 1e-6 versus 1e-57"; with my normalization (relative residual after two Gram-Schmidt passes, vectors of norm
< 1 not rescaled) the smallest accepted residual is 6.0e-9 (F, balanced) and the largest rejected 3.6e-94, so the gaps
are equally clear but the lower number differs; it depends on the normalization and the insertion order.

## 1. ERK (report `ERK.md`)

Code: `code/rkcore.py` (tree generation, Phi in Python-integer fixed point with 130 digits, greedy Gram-Schmidt with
gap record and fail-fast gap test: accepted relative residuals must exceed 1e-30, rejected ones stay below 1e-60),
`code/ordercheck.py`, `code/erk_invariants.py`, `code/terminal_read.py`. Tree counts by size 1..15 are 1, 1, 2, 4, 9, 20,
48, 115, 286, 719, 1842, 4766, 12486, 32973, 87811 (OEIS A000081).

**Order checks [N].** (`logs/order_erk.log`, `logs/order_erk13_14.log`, `logs/order_erk14.log`)

| tableau | max defect, orders <= p | order p+1 (all trees) | negative control |
|---|---|---|---|
| `s19_p12_small` (order12_nonlinear) | 8.3e-100 (7813 trees) | 1.65e-7 | a_10,3 + 1e-30: defects 1.4e-31 at every order >= 2 |
| `s19_p12_first` | 2.0e-96 | 4.9e-5 | |
| `s19_p12_balanced` (order12_opt) | 1.0e-110 | 1.7e-7 | a_19,18 + 1e-30: 2.8e-31 |
| `s19_p12_minerr` | 1.5e-110 | 1.4e-7 | |
| `s19_p12_smallcoef` | 5.6e-111 | 7.4e-7 | |
| `s22_p13_first` (order 13) | 1.0e-108 (20,299 trees) | 6.7e-7 (all 32,973) | a_22,21 + 1e-40: 2.6e-41 |
| `s25_p14_small` (order 14) | 2.6e-107 (53,272 trees) | 1.8e-6 (all 87,811) | a_12,5 + 1e-40: 1.9e-41 |

The report sampled 40,000 order-15 trees for `s25_p14_small`; I checked all 87,811 (max 1.76e-6, same conclusion).

**Invariants for the case tree [N].** (`logs/erk_invariants.log`, `logs/terminal_read.log`) Identical for all five
19-stage tableaux, and identical to the table of ERK.md Section 1:

| invariant | value (all five) | rank gaps (min accepted / max rejected) |
|---|---|---|
| dim E_g, g = 0..10 | 1, 2, 4, 6, 8, 11, 14, 16, 17, 18, 19 | >= 1.7e-7 / <= 2.8e-96 |
| f_g, g = 0..10 | 0, 0, 1, 2, 3, 5, 7, 10, 12, 14, 16; (f_5, f_6) = (5, 7) | >= 6.0e-9 / <= 3.6e-94 |
| dim E_g - f_g - (13 - g), g = 6..10 | 0 (Zhang's dim E_g = f_g + 13 - g holds) | |
| max \|bA - b(I - C)\| | 3.7e-100, 4.0e-99, 3.0e-109, 1.1e-109, 1.4e-110: aligned | exact arithmetic on the decimals |
| (bA)_18 = b_18(1 - c_18) = b_19 a_19,18 | -0.0964, 0.0256, -0.0241, 0.00856, 0.0371: nonzero | |
| dim(F_5 + C F_5); C F_5 in F_6 | 6 (residual of C F_5 against F_6 <= 2.7e-91); f_6 = 7: **one-spill, not full spread** | gap >= 2.4e-2 / <= 3.3e-91 |
| c_19 | 1 (\|c_19 - 1\| <= 2.1e-99); last column of A zero | |
| b_19, b_19 - 1/42 | 0.02255, 0.03040, 0.02516, 0.02441, 0.04096; differences -1.26e-3, 6.6e-3, 1.35e-3, 6.0e-4, 1.7e-2: **b_19 != 1/42** | |
| e_19 in E_6 | relative residual <= 2.0e-93 | |
| 42 b_19 F(c) - e_19 in F_6, F = X D(X), D = 132X^5 - 330X^4 + 300X^3 - 120X^2 + 20X - 1 | relative residual <= 5.9e-97 | |
| last entries of F_5 / F_6 | max over orthonormal basis of F_5: <= 2.5e-91; of F_6: 0.19, 0.046, 0.58, 0.34, 0.42 | |
| zero weights; repeated nodes | stages 2, 3, 4, 6; (4,5), (6,7), (15,16), plus (3,8) in the three opt tableaux | |
| head | c_4 = c_5 = 2 c_3; Ac - c^2/2 supported on stage 2 only | |

The last-entry row is Zhang's mechanism (terminal-alias-ranks, Section 3): F_5 vanishes at the unit last stage, and
b_19 != 1/42 forces a vector of F_6 with nonzero last entry, i.e. a one-spill. Our data agree with it.

Negative controls: `s19_p12_small` with a_10,3 + 1e-3 gives dim E_g = 1, 2, 4, 8, 17, 19, ..., f_g up to 18,
dim(F_5 + C F_5) = 16 and \|bA - bY\| = 3.3e-5 (`logs/erk_invariants_negctrl2.log`); with a_10,3 + 1e-20 the fail-fast
gap test stops the run (a rejected residual of 9.6e-43 lies in the forbidden window; `logs/erk_invariants_negctrl_1e-20.log`).

Not checked here: dim L_g, dim W, dim(W + WC), the maximal C-invariant subspace of F_6, the caterpillar growth claim
(`catF.py`), the order-16 spot check, the Krawczyk rerun, and the reading of Zhang's 944 `erk12-nineteen-*` notes.

## 2. DIRK (report `DIRK.md`)

**Zhang's record tableaux** (`code/zhang_dirk_records.py`, `logs/zhang_dirk_records.log`; data read only):

| order | file (under `external/RKResearch/ai-generated/research/`) | first row | c_1, a_11 | last stage | order check |
|---|---|---|---|---|---|
| 10 | `causal-profile-reduction/dirk-order10-eleven-real-decimal.csv` (11 stages) | zero | 0, 0 | c_11 = 1, a_11,11 = 0; c_2 = 2, b_2 = 0 | double precision: orders <= 10 hold to 2.1e-14, order 11 fails (2.2e-6) [N] |
| 10 | `dirk10-twelve-rational-three-ports/tableau.json` (12) | zero | 0, 0 | c = 1, a_ss = 0 | not rerun |
| 11 | `dirk11-thirteen-f331-k3/tableau.json` (13, mod 331) | zero | 0, 0 | c_13 = 1, a_13,13 = 0 | all 3,047 trees of size <= 11 hold mod 331; all 4,766 of size 12 fail [M] |
| 11 | `dirk11-width14-real-reflected-shell/tableau.json` (14, nested quadratic field) | zero | 0, 0 | a_14,14 = 0 | not rerun |
| 12 | `dirk12-fifteen-midpoint-prime-fields/witness-131-111-57-69.json` (15, mod 131) | zero | 0, 0 | c_15 = 1, a_15,15 = 0 | all 7,813 trees of size <= 12 hold mod 131; 12,430 of 12,486 of size 13 fail [M] |
| 12 | `dirk12-seventeen-rational-boole/tableau17.json` (17) | zero | 0, 0 | c = 1, a_ss = 0 | not rerun |
| 13 | `dirk13-two-free-copy-eight-bank/generic-eight.json` (first 8 rows, rational functions of r) | zero | 0, 0 | — | a_21 = a_22 = 1/8, c_2 = 1/4 [X] |
| 14 | `dirk14-twenty-one-restored/` | — | — | — | not recomputed (data are a root enclosure; [Q] in the report) |

All agree with DIRK.md Section 1. Scan: correction 2.

**Our 20-stage order-14 DIRK methods** (`realization/dirk/order14_nonlinear/methods/s20_p14_{first,second,smaller}.txt`;
`code/dirk_invariants.py`, `logs/dirk_invariants.log`, `logs/dirk_fdims.log`, `logs/order_dirk14.log`) [N]:
- e_0..e_11 = **1, 2, 3, 5, 7, 9, 12, 15, 17, 18, 19, 20** for all three (gaps: accepted >= 1.05e-9, rejected <= 1.1e-85);
  f_0..f_11 = 0, 0, 0, 1, 2, 3, 5, 7, 10, 12, 14, 16, so f_3 = 1 and (f_6, f_7) = (5, 7) as stated.
- C(2): max \|Ac - c^2/2\| = 3.2e-86, 5.1e-86, 2.5e-88. First row of A exactly zero (a_11 = c_1 = 0).
- c_20 = 1 (\|c_20 - 1\| <= 5.1e-90), a_20,20 = 0 exactly, b_20 = 0.01820, 0.01820, 0.01822 (nonzero).
- D_1 = A^T b - (1-c) o b and D_2: max 3.8e-90 and 1.0e-88. e_20 in E_7 (relative residual <= 2.2e-83), not in E_6 (0.09-0.15).
- Zero weights: stages 2, 3, 4, 6. Orders <= 14: max defect 2.3e-90, 1.5e-90, 4.2e-90 (all 53,272 trees); order 15 fails
  (5.8e-8, `s20_p14_first`, all 87,811 trees); negative control a_9,9 + 1e-40: defects 1.7e-39.

**The two small methods in `realization/zhang_review/dirk_methods/`** (`logs/order_small_dirk.log`,
`logs/refine_*.log`, `logs/order_small_dirk_refined.log`):
- `s3_p4_c1nonzero.txt`: orders <= 4 hold to 4.7e-17 (stored decimals), order 5 fails (1.1e-2); a_11 = c_1 = 0.4, nodes
  0.4, -0.146, 0.920 (none zero), no zero row. Refined at 60 digits with a_11 = 2/5: residual 7.8e-62 in 2 steps, one
  zero singular value (a one-parameter family) [N]; stored as `methods/s3_p4_dirk_a11_2over5_refined.txt`.
- `s4_p5_c1nonzero.txt`: orders <= 5 hold to 1.4e-15, order 6 fails (1.7e-3); see correction 1 (refined: b_1 = a_44 = 0).
- **Minimality [P from a checked theorem, Q].** Our Theorem 10 (`realization/dirk/lower/NOTES.md`, checked in
  `realization/checks/dirk_lower/CHECK.md`) gives at least 3 stages at order 4 and 4 at order 5 for every DIRK over any
  field of characteristic 0; Zhang's table (`lower-bounds/README.md`, DIRK column) has the same numbers, over every ring.
  So both methods have the minimal number of stages for DIRK methods of their order, and **the highest order at which a
  minimal DIRK with c_1 != 0 is known is at least 5** [N existence + P bound], as DIRK.md says.

Not checked here: the [P*] arguments of DIRK.md (origin rows, "all e_7 = 14 windows are empty"), the order-6 search,
the quoted counts of Zhang's folders.

## 3. GENERAL (report `GENERAL.md`)

**Midpoint extrapolation counts.** `code/midpoint_extrap.py` builds Zhang's tableau from the description in
`research/paid-midpoint-extrapolation/PAID-MIDPOINT-EXTRAPOLATION.md` (Euler start, unsmoothed midpoint steps, levels
1, 3, ..., p or 2, 4, ..., p, Lagrange weights at z = 0 in z = 1/n^2). Stage count 1 + sum_i (n_i - 1) = 1 + floor(p^2/4)
[P]: for p = 2m+1, 1 + sum_{k=0}^m 2k = 1 + m(m+1) = 1 + floor(p^2/4); for p = 2m, 1 + sum_{k=1}^m (2k-1) = 1 + m^2. Built for
p = 2..16: 2, 3, 5, 7, 10, 13, 17, 21, 26, 31, 37, 43, 50, 57, 65 stages, and each has **exact order p over Q, first
failure at order p+1** (`logs/spancheck.log`) [X]. Our seven oddGBS files in
`realization/parallel/extrap_picard/methods/` have 3, 7, 13, 21, 31, 43, 57 stages = 1 + floor(p^2/4) at p = 3..15, and
each has exact order p over Q, first failure at p+1, with the same failing tree and candidate count as my tableau of the
same p (`logs/spancheck_oddgbs.log`) [X]. FINDINGS 207's GBS(2,...,10) has 26 = 1 + 10^2/4 stages [Q]. The corollary of
GENERAL.md Section 1.1 (W >= p/4 + 1 at p = 0 mod 4 for leapfrog-path methods; ceil(p/4) not excluded otherwise) follows
from s - 1 <= W(p-1) and s - 1 >= floor(p^2/4) by the arithmetic stated there [P, rechecked for the four residues of p mod 4].

**Refined Moenius bound** (`code/moenius_refined.py`, `logs/moenius_refined.log`, own code from the formulas in
`research/moenius-asymptotic-lower-refinement/README.md`) [X]:

| p | basic 1 + sum G(N_j) | further refinement | closed form 3 + S(p) + G(floor((p-1)/2)+1) | explicit-only |
|---|---|---|---|---|
| 20 | 15 | 18 | 18 | 19 |
| 100 | 195 | 200 | 200 | **203** |
| 256 | 851 | **858** | 858 | **863** |
| 500 | 2395 | 2404 | 2404 | **2411** |
| 1000 | 6975 | 6988 | 6988 | 6999 |

858 and 863 at p = 256 and 203 at p = 100 agree with GENERAL.md (and with the expected output stored in Zhang's folder,
which I read but did not run). Also verified: G(N) = floor(sqrt(N)/2) for N < 10^5; the closed form
S(p) = M(p+2) - (4/3)M(M+1)(2M+1), M = floor(sqrt((p+1)/8)), equals the sum for p = 2..3000; 3 + S(p) >= p^(3/2)/5 for
141 <= p <= 2000, and 141 is the smallest start of that range. Comparison with `figures/lower_bounds.txt` (p = 12..100):
ours is larger at every p (e.g. 19 vs 11 at p = 12, 42 vs 19 at 20, 143 vs 71 at 50, **351 vs 203 at 100**); the value
3182 at p = 500 was not checked. Leading constant: sqrt(2)/6 = 1/(3 sqrt 2), the same number as ours (FINDINGS 50).

**Span-closure verifier** (`code/spancheck.py`, own implementation of the description in
`research/rk-filtered-exact-order-verification/README.md`: joint space K^s + K[x]/(x^p), candidates by grade, retain iff
the span grows, schedule extension and rooted sums with every retained nonleaf; exact over Q with `Fraction` or modulo a
prime):
- Positive control: RK4 holds through order 4 (over Q and modulo 1000003), first failure at order 5, tree [[*],[*]]
  (size 5). Negative controls: RK4 with a_31 = 1/1000, a_32 = 499/1000 (row sums kept) fails first at order 3;
  `s21_p9_midpoint_extrap` with a_15,1 + 1/1000 fails at order 2.
- Cross-check against brute-force enumeration of all trees with exact rationals (`code/crosscheck_span.py`,
  `logs/crosscheck_span.log`): on 13 tableaux (RK4, perturbed RK4, four extrapolation tableaux, six random ERK/DIRK
  tableaux, one planted perturbation) the dimension of the joint span at every grade and the first failing order agree.
- Results: corrections 3 and 4 above; `s25_p9_d9_truncgbs246810_exact.txt` (`realization/checks/parallel_conj_a/methods/`)
  holds through order 9 and fails first at 10 over Q, as GENERAL.md says.

Not checked here: the dates of Zhang's commits, the Lean and archive-map statements, the RKN/characteristic-transfer
discussion, FINDINGS 44's wording, and the [H] rankings.

## Items safe to cite in FINDINGS

1. ERK: the invariant table above for the five 19-stage order-12 tableaux (dims of E_g and F_g, aligned, (bA)_18 != 0,
   one-spill, c_19 = 1, b_19 != 1/42, e_19 in E_6, terminal model 42 b_19 X D(X)), recomputed by two independent programs
   [N]; so our methods lie in the aligned, protected, one-spill (5,7) branch that Zhang's case analysis has not treated.
2. ERK: all 87,811 trees of order 15 fail for `s25_p14_small` (max 1.8e-6), all 32,973 of order 14 for `s22_p13_first`
   [N] (exact order 14 and 13 respectively, given the existence proofs of FINDINGS 74 and 71).
3. DIRK: Zhang's stored record DIRK tableaux at orders 10, 11 (mod 331), 12 (mod 131) and the order-13 bank have a
   literally zero first row (c_1 = a_11 = 0) and the stored ones an explicit last stage with c_s = 1; the finite-field
   witnesses satisfy all trees through orders 11 and 12 modulo 331 and 131 [M]; among 142 Butcher matrices in 110 JSON
   files of non-SDIRK DIRK folders only the 21-stage order-12 extrapolated midpoint tableau has a nonzero first row.
4. DIRK: e_0..e_11 = 1, 2, 3, 5, 7, 9, 12, 15, 17, 18, 19, 20, C(2), c_20 = 1, a_20,20 = 0, f_3 = 1, (f_6, f_7) = (5, 7)
   for all three 20-stage order-14 methods [N].
5. DIRK: minimal DIRK methods with c_1 != 0 exist at order 4 (3 stages) and order 5 (4 stages) [N existence, refined to
   7.8e-62 and 1.2e-47; P lower bound, Theorem 10]; at order 5 the method found has b_1 = 0 and a_44 = 0 (correction 1).
6. GENERAL: Zhang's midpoint extrapolation (both parities) has 1 + floor(p^2/4) stages and exact order p for p = 2..16
   [X]; our oddGBS files agree in stage count and exact order [X].
7. GENERAL: `s92_p20_d20_pipe_exact.txt` has exact order 20 over Q (all trees through 20, first failure at 21) [X, one
   program with controls] — an upgrade of the current [M].
8. GENERAL: the refined Moenius values (858, 863 at p = 256; 203 at p = 100; 2411 at p = 500) and that our lower bounds
   in `figures/lower_bounds.txt` exceed Zhang's explicit refinement at every p = 12..100 [X].

## Reproduce (from this folder; Python 3 with mpmath; each command < 40 s)

```
python3 code/ordercheck.py ../../one_more/order12_nonlinear/methods/s19_p12_small.txt 13 130
python3 code/ordercheck.py ../../one_more/order12_nonlinear/methods/s19_p12_small.txt 12 130 --perturb 10 3 1e-30
python3 code/erk_invariants.py ../../one_more/order12_nonlinear/methods/s19_p12_small.txt 10 130
python3 code/terminal_read.py ../../one_more/order12_nonlinear/methods/s19_p12_small.txt
python3 code/ordercheck.py ../../one_more/order14_nonlinear2/methods/s25_p14_small.txt 15 130
python3 -I code/dirk_json_scan.py ../../../external/RKResearch/ai-generated/research
python3 -I code/zhang_dirk_records.py ../../../external/RKResearch/ai-generated/research
python3 code/dirk_invariants.py ../../dirk/order14_nonlinear/methods/s20_p14_first.txt 11 120
python3 code/refine_dirk.py ../../zhang_review/dirk_methods/s4_p5_c1nonzero.txt 5 3/10 60 30
FIXZERO="a4,4 b1" python3 code/refine_dirk.py ../../zhang_review/dirk_methods/s4_p5_c1nonzero.txt 5 3/10 60 30
python3 code/midpoint_extrap.py 9 logs/s21_p9_rebuilt.txt
python3 code/spancheck.py methods/midpoint_extrap/s57_p15_midpoint_extrap.txt 16
python3 code/spancheck.py ../../parallel/high_order/methods/s92_p20_d20_pipe_exact.txt 21
python3 code/crosscheck_span.py
python3 code/moenius_refined.py ../../../figures/lower_bounds.txt
```
