# Check B of the 122-stage methods of order 33 (2026-12-11)

Checker B, reporting to the realization supervisor; independent of checker A (no contact). Claims checked
(`realization/explicit33/NOTES.md`, Sec. 1, 2, 5): the tableaux `search/solutions/s122_p33_exactA33t_1.txt`, `search/solutions/s122_p33_exactA33t_2.txt`,
`erk33_122_A33u_1d.txt` (removed 2026-12-12; kept copy `search/solutions/s122_p33_exactA33u_1.txt`; see realization/cleanup/METHODS.md) (110 digits) are explicit Runge-Kutta methods with 122 stages and classical order 33 [N]; the
construction 122 = 61 + 16 + 45 with a tight K = 16 first part (`k16T1`, `k16T2`) whose 41 equations have rank 11.
The 123-stage tableaux were not checked.

Labels: [N] numerical; [X] exact checks of the file structure; [P] proved (short argument given here); [H] estimate or
heuristic count; [Q] quoted (location given). Notation: h = step size; "exponent" = log2(E(h)/E(h/2)) for an error E(h)
(about p+1 for the local and p for the global error of a method of order exactly p, once the leading term dominates);
A, b, c = A1 as usual; tree order = number of vertices; "stage order" of stage s = largest q such that
Phi_s(tau) = c_s^|tau|/gamma(tau) for all trees with |tau| <= q; the relative defects are those defined in the two project
tools (forest: |(k+1) b.v - kappa| / max(|b_i v_i|, |kappa|); series: |numerical - exact| / |exact| for the coefficient of
h^k); K, e, X1, R0, w1, I, T_k, z as in `realization/explicit33/NOTES.md` (first lines).

## Verdict

**Holds with corrections [N].** All three 122-stage tableaux have order 33 and not 34, to the accuracy of the stored
digits, in every test I ran (new forest seed, new random series systems, three ODEs with exact solutions, power series of
the local error). The construction claims check out: the K = 16 first part has dense order 17 and seven marks of stage
order 17 (own evaluation), its 41 equations have rank exactly 11 at a refined zero (own Jacobian in 600-bit arithmetic,
gap from 1.4e-5 to 8e-155), and the "tiny z" stages are genuine stages. Corrections, none of which affects the order
claim:

1. NOTES Sec. 0 says that the only stated upper bound covering order 33 is the general formula (2/3)p^(3/2) + 4p (about 258).
   The repository has better general-construction counts at p = 33: **155** stages (plain construction of Theorem 3) and
   **130** (optimized sequences), both in `realization/nonlinear/build/` (Sec. 4 below). 122 is still below both. The
   value 186 may be the column "D(q)+S_lin(p)" = 185 of that table plus the one joining stage its caption allows [H].
2. NOTES Sec. 3 ("other recipes") omits one counted 121-stage recipe that uses the same first part: 121 = 61 + 16 + 44
   (e = 14, l2 = 1, w2 = 8), listed in `realization/recipe_enum/logs/enum2_all.log`; no program exists for that second
   part (R Sec. 9.5 item 3 says `redo.jl` handles l2 = 1 only at e = 13). Not an error in the result; a missing option.
3. Remarks for the write-up (not errors): (a) on nonlinear ODEs the asymptotic exponents 34 (local) and 33 (global) cannot
   be seen with 110-digit coefficients; the observed exponents are 37-39 (Sec. 2). (b) The rank 11 was computed at a zero
   refined by me, 6e-8 from the author's point (the unknown vector of `k16T1` is not stored, Sec. 3a).

## 1. Files and project tools with new settings [X, N]

`structure33.py` (own), log `logs/structure.log` [X]. All three files: strictly lower triangular, no duplicate entries,
122 b entries (109 nonzero), 6334, 6333, 6334 nonzero entries of A; all 122 stages influence the output; 10 pairs of equal
nodes, in every pair the rows differ (by 0.03 to 3e19); max |a| 5.57e34, 5.47e34, 1.40e34; max |b| 2.71e11, 1.33e11,
1.79e8; sum b - 1 = 2e-86, -6e-86, -7e-86. md5: 103ab857..., a50a5e15..., 3a7fa738... (the workstation copies in the
author's `tmp/` have other headers but identical numeric lines). The files are distinct: t1d vs t2d max |a1 - a2| = 1.4e33
(5568 entries differ by more than 1e-6; even rows 1-68 differ by 2e5, since the join scales the first part by a = c_40,
0.5438707 vs 0.5438873); u1d differs from both in the first part.

Project tools, new seeds and systems (workstation, one core each; peak memory 347 MB, about 3 min per forest run):
`forest_random.py FILE 122 34 8191 160` (author: seeds 4711 and 23, 140/150 digits) and `series_sys.py` = `series_test_own.py`
with random systems 13, 14, 15 and 170 digits (author: systems 1-3; one-line changes, `diff` in Sec. 6).

| method | forest, orders 1-33 (largest) | forest, order 34 / 35 | series, systems 13/14/15, orders 1-33 (largest) | series, order 34 | series, order 35 |
|---|---|---|---|---|---|
| A33t_1d | 1.4e-70 | 3.5e-9 / 2.4e-8 | 3.7e-60, 8.7e-61, 5.4e-61 | 13, 120, 2.2 | 1.1e6, 1.6e4, 2.4e5 |
| A33t_2d | 1.7e-70 | 2.7e-10 / 1.8e-8 | 1.1e-60, 6.4e-61, 1.4e-61 | 13, 120, 2.2 | 1.1e6, 1.6e4, 2.3e5 |
| A33u_1d | 7.1e-71 | 1.2e-11 / 5.6e-11 | 3.6e-59, 1.4e-60, 2.8e-60 | 130, 61, 20 | 9.9e5, 1.1e4, 2.1e5 |

Order 33 holds to the stored digits; order 34 fails in the series test with relative defects of 2 to 130. The forest value
at order 34 is small only because it is divided by max |b_i v_i|; it is 59-61 orders of magnitude above the values through
order 33. Logs: `logs/forest_*_s8191.log`, `logs/series_*_131415.log` [N].

## 2. ODEs with exact solutions [N]

`ode33.py` (own), mpmath, problems different from those of the order-32 checks:
- **L** (linear, nonautonomous, 2x2): y' = M(t)y, M(t) = cos t [[0,-1],[1,0]] + R(sin t) diag(-1, 1/2) R(-sin t), R = rotation;
  y = R(sin t) exp(diag(-1, 1/2) t) (1, 1). M(t) and M(s) do not commute, all derivatives of M are nonzero, so all the
  conditions b w 1 (words w in A and C) enter.
- **R** (Riccati, scalar, nonlinear, nonautonomous): y' = y^2 + t, y = Ai'(-t)/Ai(-t).
- **K** (Kepler, nonlinear, autonomous, 4-dim, eccentricity 1/2), exact solution from Kepler's equation.
Local: one step from t0 = 0.3, h = 2^-1..2^-12; global: N = 2..1024 steps on [0, 1]. A step is abandoned if a stage value
exceeds 1e3 (fail fast; never retried). Runs at 600 and 900 bits with the stored coefficients and at 600 bits with all
coefficients rounded to 100 and 90 digits. Controls: classical RK4 gives local exponents 5.00 and global 4.00 on all three
problems (`controls/ode_rk4.log`); the exact solutions satisfy the ODEs to 5e-60 (checked with numerical derivatives).

**Stage blowup:** for h >= 1/8 (L, R), h >= 1/16 (K, one step) and h >= 1/32 (K, N <= 32 steps), stage values above 1e3 occur (stages 24-107, most often 106), so
the usable steps are small. All results below use smaller h.

Observed exponents (600 bits, stored coefficients; 900 bits gave identical output in every printed digit):

| problem | method | local, h = 2^-5..2^-9 (or ..2^-10) | global, N = 32..256 (or ..512, 1024) |
|---|---|---|---|
| L | t1d | 34.4, 34.3, 33.9, 33.9 | 33.3, 33.2, 33.1, 33.0 |
| L | t2d | 34.4, 34.3, 33.9, 33.9 | 33.3, 33.2, 33.1, 33.0 |
| L | u1d | 33.9, 34.0, 34.0, 34.0 | 33.1, 33.0, 33.0, 33.0 |
| R | t1d / t2d / u1d | 38.9-39.0 (h = 2^-5..2^-9) | 37.6, 37.8, 37.9, 38.0, 38.0 |
| K | t1d | 37.5, 37.0, 37.0, 37.0, 37.0 | 39.6, 38.9, 37.7, 36.8 (N = 128..1024) |
| K | u1d | 37.1, 36.6, 36.8, 36.9, 37.0 | 40.3, 42.8, 37.1, 34.6 (N = 128..1024) |

- **L (linear): exponents 34 (local) and 33 (global)**, as expected for order exactly 33 on linear problems.
- **R, K (nonlinear): exponents 37-39 (local), 37-38 (global)**: the errors are consistent with order >= 33, but the
  h^34 term of the local error never dominates at a resolvable h. To see why, `local_series.py` (own) computes the power
  series in h of the local error of one step from t0 = 0.3 (stage values as truncated series, exact solution by the Taylor
  recursion), degree 45, 220 digits; control: RK4 reproduces its ODE errors (`controls/lser_rk4.log`). For A33t_1d
  (`logs/lser_A33t_1d.log`; u1d alike): the coefficients e_k vanish to 1e-67 (R) and 7e-51 (K; exact coefficients there are
  up to 2e8) for k <= 33; **e_34 = 1.3e-7 (R) and 1.9e13 (K)** are nonzero, so the local error starts at h^34 [N]; the higher
  coefficients grow fast (R: e_37 = 6e8, e_39 = 3e20; K: e_37 = 1e30, e_45 = 3e39). The summed series reproduces the
  observed local errors to 2-3 digits for h <= 2^-6 (e.g. R, h = 2^-7: 2.11e-62 both). Estimate [H] from these
  coefficients: the h^34 term dominates only for h below about 3e-6, where the local error is about 1e-190 (R) or 1e-177
  (K), far below the floor set by 110-digit coefficients. **So on nonlinear problems the coefficient size hides the
  asymptotic order before the precision floor;** the series computation, not the integration, shows the h^34 term.
- **Floor:** local about 1e-89 (decreasing like h), global about 5e-86 (u1d 7e-86), i.e. at the size of sum b - 1. With
  coefficients rounded to 100 / 90 digits the floor rises to about 1e-79..1e-77 / 1e-69..1e-67 (local) and the local error
  then scales like h^2, so the floor comes from the stored digits, not from the working precision.
Full tables: `logs/ode_*.log`; summary `python3 tabulate33.py logs`.

## 3. Construction claims [P, N]

### (a) 41 equations, 11 independent

*Count, re-derived from NOTES Sec. 2 and `fp6.jl` (read, not modified).* The tight top level has six stages T_6..T_1 of
order K = 16; before T_k the space L = U(K-1) has dimension k (6 before T_6, one element removed per T stage). T_k must
vanish on J L and (t - y_k) L: 2k equations. Its functional is I_xk + sum_{i<k}(a_i I_xi + b_i E_xi): 2(k-1) coefficients,
which `elim` (game.jl) removes by least squares, leaving the residual vector r = M a + b of length 2k. T_1 = I_x1 with
y_1 = x_1 gives one equation (I_x((t-y)v) = (x-y) I_x(v) - I_x(Jv)). Hence **2(6+5+4+3+2) + 1 = 41 equations**. Unknowns: the
free stages of orders 11, 12 (2), 13 (3), 14 (4), 15 (5) have 1, 1+2, 1+2+3, 1+2+3+4, 1+2+3+4+5 = 35 parameters (`fpar`,
printed in `jl/logs/rank16.log`), plus 6 marks and 6 nodes y_k: **47**.
*Why at most 11 are independent [P, short].* At a zero, r = (I - P)b with P the orthogonal projector onto the range of M
(2k x 2(k-1), full column rank); since P b = b and dP P = (I - P) dP, the differential dr = (I - P) db - (I - P) dP b lies
in the 2-dimensional range of I - P. So each T_k with k >= 2 contributes at most 2 to the rank of the Jacobian and T_1 at
most 1: rank <= 2*5 + 1 = 11 (and 2*4 + 1 = 9 for K = 15, the rank 9 of 29 quoted in R Sec. 9.4).
*Rank at a zero [N]* (`rank16.jl`, `svd_rank.py`; equations evaluated with the author's `fp6.jl`/`game.jl`, md5 834103f3...,
d2dabac3...; refinement, Jacobian and SVD my own): chord-Newton from line 1 of `pf16.all.jsonl` (the point of `k16T1`) in
600-bit arithmetic, residual 2e-152 after 33 steps; Jacobian in BigFloat by ForwardDiff; singular values in mpmath:
**rank 11, singular values 176 .. 1.35e-5, next 8.0e-155**. Blocks T_6, T_5, T_4, T_3, T_2, T_1: ranks 2, 2, 2, 2, 2, 1;
cumulative 2, 4, 6, 8, 10, 11, as `popfp16.jl` reports. So the zero set is locally a manifold of dimension 47 - 11 = 36.
Caveat: the refined point differs from the stored double-precision point by 5.7e-8 and its marks differ from those in
`data/k16T1.json` by up to 9e-8, so it is a nearby point of the same 36-dimensional zero set, not `k16T1` itself
(`k16T1.json` stores the stages, not the 47 unknowns). My first run used a fixed relative cut (1e-6) on the unscaled
Jacobian, which took rank 9 and stalled at 2e-12 (`jl/logs/rank16_run1_stalled.log`); the final run scales the rows as the
author does and cuts at the largest singular-value gap.

### (b) Dense order and marks of the first part (`fp_check.py`, own code)

Tested on rows/columns 1-68 of the final tableaux (the first part as embedded, scaled by a = c_40; the tests are invariant
under this scaling), 150 digits: generic elements of the forest spans through 17 vertices (78 per order), stage orders of all
68 stages, dense-output rows B_0..B_16 by pivoted least squares, and 30 explicit random trees per order 1-18.
Positive control: the first part of the order-32 method `erk32_115_Z32s_231d` (K = 15): six marks of stage order exactly 16,
dense order 16, dense order 17 fails (`logs/fp_ctl115_K15.log`).

| | A33t_1d (`k16T1`) | A33u_1d (`k16T2`) |
|---|---|---|
| stages with stage order >= 17 | 1, 40 (seed endpoint), 62-68 | 1, 40, 62-68 |
| marks c_s / c_40 | 0.15847, 0.84267, 0.57359, 0.23733, 0.59392, 0.18348, 0.90493 (= `marks_k16T1.txt`) | (= `marks_k16T2.txt`) |
| largest relative defect of these stages through order 17; at order 18 | 1.8e-101; 1.5e-9 .. 2.3e-8 (fails) | 1.2e-99; 5e-10 .. 1.4e-8 (fails) |
| dense output B_0..B_16: rank of the forest matrix; largest relative residual, orders 1-17 | 68 of 68; 6.7e-102 | 68 of 68; 4.0e-100 |
| dense order 18 (negative control): residuals at tree orders 2-18 | 3e-16 .. 2e-9 | 8e-30 .. 3e-12 |
| 30 random trees per order 1-17: marks; dense output | 1.6e-102; 1.9e-100 | 6.4e-101; 5.1e-99 |

So both first parts have **dense order 17 (= K + 1, hence also 16)** and seven marks of stage order exactly 17, as claimed
(NOTES Sec. 5: through order 17, 9.8e-83 and 4.8e-95 in the author's absolute measure) [N]. The other stages after the seed
(41-61) have stage order 8 (stage errors at h^9, the valuation v = 9 of the seed), as the construction allows.

### (c) Are the "tiny z" stages genuine? (`zstages.py`, `fp_check.py`)

Identification: the 21 new first-part stages are tableau stages 41-61 (|c_s/c_40 - node| <= 2e-98 against `k16T1.json`,
`k16T2.json`). Tiny relative z (NOTES): `k16T1` stages 14, 17, 19 = tableau stages **54, 57, 59** (t1d, t2d); `k16T2`
stages 14, 4, 19 = **54, 44, 59** (u1d).
- *Not duplicates:* nearest other nodes 0.0021, 0.017, 0.020 (t1d; for 54 the nearest are second-part stages 120 and 83,
  rows differing by 8e21 and 1e22); u1d: 0.014, 0.0004 (stage 120, rows differ by 1.4e19), 0.021. No equal-node pair
  involves them.
- *Not nearly unused:* their columns are used with coefficients 1.9e23 to 5e25 (t1d), as large as for the other first-part
  stages (range over stages 41-61: 1.9e23 to 3.9e34). Deleting any one of them (column of A and b_s set to 0) destroys the
  order at tree order 3 (relative forest defect 0.02, then 3 to 11 at orders 4-11), exactly as deleting any other
  first-part stage does (stages 41, 47, 52, 58, 61 tried). So none can be dropped, and the method is not effectively
  smaller [N].
- *Rows:* max |a_sj| 6.6e9, 2.2e9, 5.6e7 (t1d): stage 54 carries the largest row of the first part, still 25 orders below
  the method's largest entry (5.6e34, in the second part).
- *Where the small z shows:* stage 54 has the largest stage-error coefficient of the first part (absolute defect 30 at tree
  order 9 against at most 0.3 for stages 41-61 otherwise, t1d; in u1d stage 44: 1.1e3 and stage 54: 93, others <= 0.64);
  stages 57, 59 are ordinary (0.013, 9e-5). For y' = lambda y the growth rate of the stage-error coefficients is 0.47 for
  stage 54, within the range of the method (up to 3.5; the stage blowups in Sec. 2 come from second-part stages).
Assessment: the tiny-z stages are genuine, well-separated stages that the method needs; the small z appears only as a
larger stage-error constant of one or two stages, which is harmless next to the size of the second part [N].

## 4. Previous upper bound on S(33) and the recipe count [Q, H]

- `README.md` and `stage_bounds.md` (read 2026-12-11) list no method of order 33; their tables end at 32 (115). The general
  bound there is (2/3)p^(3/2) + 4p (FINDINGS 55), 258 at p = 33 [Q].
- `realization/nonlinear/build/NOTES.md` Sec. 6 and `table.log` line "| 33 | 72 | 130 | 155 | 185 | 153 |": the general
  construction of FINDINGS 55-56 gives **155** stages at p = 33 in its plain form (Theorem 3; `theorem_test.log`: "order 33
  stages 155 ... series order 33", tested modulo a prime) and **130** with optimized sequences (`results.jsonl`,
  `build_large.log`: built and series-tested modulo the prime 2147483579; Lemmas C, D and the search are marked "not
  checked" there). Rational coefficients, but no real tableau stored. So the previous best upper bound in the repository is
  130 (modulo-prime construction) or 155 (plain construction of a checked theorem), not 258. 122 improves on both, with the
  usual caveat that it is numerical [Q, N].
- Recipe arithmetic [X]: X1 = 39 (seed) + 1 (endpoint) + 15 free + 6 T stages = 61; K = 16 = w1 + I = 7 marks + 9 chain
  stages; R0 = 45; total 61 + 16 + 45 = 122; order K + e + 3 = 16 + 14 + 3 = 33. In the tableau: first part = stages 1-68
  (61 + 7 marks, Sec. 3b), second part 54 = 45 + 9.
- Count heuristic (FINDINGS 181, R Sec. 9.3) [H]: least counted total 119 at order 33 (pencil first part from s35_p17 +
  l2 = 1 at e = 15), 120 without pencil stages, several 121 recipes (among them 61 + 16 + 44 with this first part, Correction
  2), 122 = recipe 2(a), the one built. As at order 32 (least count 112, built 115, FINDINGS 193), the built method is 3
  above the least count, and every cheaper recipe needs a second part that has no program. The surplus of the first part
  is 47 - 11 = 36 (local dimension of the zero set, Sec. 3a); the author's log prints "surplus 35" (`logs/pf16_a.log`); I did
  not trace the difference of one.
- Consistency: the two A33t zeros are 0.045 apart in the 56 unknowns and all 12 lie within 0.121 of zero 1 (max pairwise
  0.141), as NOTES Sec. 1 says (`data/A33t.zeros_final.jsonl`).

## 5. Not done

Existence of exact methods near these decimals (not claimed by the author either); the second-part claims (20 independent
equations of `redup.jl`, quadratic convergence) were not recomputed; the 123-stage tableaux were not tested.

## 6. Files and reproduction

Programs: `structure33.py`, `series_sys.py` (= `../tools/series_test_own.py` with systems and digits as arguments: lines 1, 4,
22 changed), `ode33.py`, `local_series.py`, `fp_check.py`, `zstages.py`, `rank16.jl`, `svd_rank.py`, `tabulate33.py`;
job scripts `launch.sh`, `run_tools.sh`, `run_series.sh`, `run_ode.sh`, `run_rest19.sh`, `run_rest20.sh`, `run_rank23.sh`.
`forest_random.py` was used unchanged from `../tools/`. Logs: `logs/` (forest, series, ODE, `fp_*`, `z_*`, `lser_*`,
`structure.log`, `*.time` with time and peak memory, `job_*.out` with md5 sums, `pids_workstation.txt`), `jl/logs/` and
`jl/jac_k16T1.txt` (the 41 x 47 Jacobian), `controls/` (RK4 runs of `ode33.py` and `local_series.py`).
Workstation folder `~/rk_chk33_b` (one process per core, 16 GB resident cap each; peak memory 587 MB
(Julia), 347 MB (forest)). Commands (in that folder; `jl/` holds copies of `fp6.jl`, `game.jl`, `data/pr_s39_p18_first.txt`
from the author's workstation folder and `data/pf16_all_line1.jsonl` from `realization/explicit33/data/`):

    python3 -B forest_random.py methods/s122_p33_exactA33t_1.txt 122 34 8191 160
    python3 -B series_sys.py methods/s122_p33_exactA33t_1.txt 122 34 13,14,15 170
    python3 -B ode33.py methods/s122_p33_exactA33t_1.txt 122 600 0 L,R,K          # also 900 0, 600 100, 600 90
    python3 -B local_series.py methods/s122_p33_exactA33t_1.txt 122 45 220
    python3 -B fp_check.py methods/s122_p33_exactA33t_1.txt 122 68 16 5 150 30
    python3 -B fp_check.py methods/s115_p32_exactZ32s_231.txt 115 61 15 3 150 30   # positive control
    python3 -B zstages.py methods/s122_p33_exactA33t_1.txt 122 k16T1.json 54,57,59 54,57,59,41,47,52,58,61,70,100 11
    cd jl; julia -t1 --project=<jlenv_ns> rank16.jl data/pf16_all_line1.jsonl 1 jac_k16T1.txt; python3 svd_rank.py jac_k16T1.txt
