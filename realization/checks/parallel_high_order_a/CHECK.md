# Check A of `realization/parallel/high_order/NOTES.md`: the theory (Sections 1, 3.1-3.3) and the Pareto table (Section 4)

Date: 2026-12-11. Independent checker A for the realization supervisor. The author's folder was not modified. A
second checker works independently.

**Verdict: holds with corrections.** The main statement, P(p, p + 5.5 p^(1/2)) <= p^(1/2) + 3 for classical order and
hence P(p, p + O(p^(1/2))) = Theta(p^(1/2)), holds [P, on top of PROOF.md (checked, FINDINGS 55)], but only after two
corrections to the argument: the support statement of 3.2 omits the free stages of PROOF.md Step 3 (C1), and the
asymptotic count of 3.3 is true for the generation list of PROOF.md Step 4 (top-down halving), not for the bottom-up
doubling that the text describes (C2). With top-down halving the O(log p) terms can be dropped. The Pareto table's LB
and GBS entries are all correct (420 cells recomputed); twelve spot checks agree; three numbers in the prose are wrong
(C5).

**Labels.** [P] proved here (argument in this file); [X] exact computation (graph computations on stored tableaux,
integer counts); [M] modulo the prime P = 2147483579 of `nonlinear/build/game.py`; [N] numerical; [Q] quoted; [H]
heuristic.

**Notation** (as in NOTES). r_i = least r with r(r+1)/2 >= i. A generation (q, K): pool of q+1 evaluations of the
dense output of order q, then layers n = q+1, ..., h = K + r_K - 1 of PROOF.md Step 3, with fronts f_n; a *free stage*
is the stage of Step 3, "Free stage at the front f", added after layer n when f_n = f_(n-1) + 1. lambda(m) = largest
level in the support of the dense output of order m. n = floor((p-1)/2), e = p - n - 2. *Layer schedule*: stage 1 at
step 0, the pool of a generation at step lambda(q) + 1, layer n at step lambda(q) + 1 + (n - q).

## 1. Definitions and the counting bound (NOTES Section 1) [P]

- W(D), P(p, D), depth, dead stages: consistent. Dead stages are removed and stages i > 1 with an empty row are merged
  into stage 1 before scheduling (`sched.py`, `graph`). Both operations give an equivalent method of the same order, so
  the effective stage count is still >= S(p) >= S_lb(p).
- Counting bound: with stage 1 alone at step 0, a schedule in D steps of width W holds at most 1 + W(D-1) stages, so
  W >= ceil((S_lb(p) - 1)/(D - 1)). Correct. S_lb(p) >= 0.236 p^(3/2) - O(p) [Q, FINDINGS 50:
  (2/3)(q-3)^(3/2) - q/2, q = floor(p/2), and (2/3)/2^(3/2) = 0.2357].
- GBS family: GBS(2,...,2r) has 1 + r^2 stages, oddGBS(1,...,2r-1) has 1 + r(r-1) = (p^2+3)/4 stages [Q, FINDINGS 201,
  204], independent chains of length <= depth - 1 <= D - 1 after stage 1. McNaughton's wrap-around then gives width
  ceil((s-1)/(D-1)) (a chain split over two processors puts its first part at the early steps of the next processor
  and the rest at the late steps of the current one; no overlap since the chain length is <= D-1), which is optimal for
  that tableau by the counting bound. The formulas in `pareto.py` (`r*r` and `r*(r-1)`) agree.

## 2. The support statement (NOTES 3.2)

**As written it is not correct, but a corrected version holds and gives the same counts.**

*Problem.* In PROOF.md Step 3, for a stage i of layer n that is not the first of its layer, g is a combination of the
rows r_(i') of stages of layers n' = n-1-u (u >= 0). The row of the first stage of a layer is z delta - m with
m' = rho + theta eps, where eps (the null row of (c)) is nonzero at the latest free stage F; theta is chosen generic
(the z != 0 argument), and the later rows of the layer inherit this support through m' = -r_(i-1). So the rows r_(i')
of layer n' contain F, generically, and g contains F. Hence a stage of layer n >= n_F + 2 depends **directly** on the
free stage F added after layer n_F; F is not in "stage 1, the earlier generations, the pool of this generation, and
layers q+1..n-1". The sentence "the free stages ... enter later layers only through m' ..., hence only through their
predecessors" is true only for the layer right after F (layer n_F + 1, whose g comes from the claim for n_F, i.e. from
rows created before F).

*Corrected statement [P].* With the choices of the proof of PROOF.md Step 3:
(i) the row of A of a stage of layer n is supported on stage 1, the earlier generations, the pool, layers q+1..n-1, and
the free stages added after layers q+1..n-2;
(ii) the row of A of the free stage added after layer n is supported on stage 1, the earlier generations, the pool,
layers q+1..n, and the free stages added after layers q+1..n-1.
Proof: induction in the order of construction, as in Proposition 4 (a) of `../../parallel/lower/NOTES.md`. A new row is
(g + mA)/z with supp(m) = supp(m'). For (i): supp(g) lies in the supports of rows of stages of layers <= n-1 (or of the
claim rows, which are rows of such stages, or of the rows delta_s on S), and such a row is supported on its stage and
on supp(m') of that stage, i.e. on layers <= n-1, the pool, stage 1 and the free stages created before that layer
(after layers <= n-2); m' is -r_(i-1), rho + theta eps or a row on S, so mA is a combination of rows of A of stages of
layer n (supported as claimed, by induction), of earlier layers, of free stages (supported on layers <= n-1 by (ii)),
of the pool (the dense output of the previous generation) and of stage 1. For (ii): g_F and m'_F are rows of order
f-1 of the stages existing after layer n. QED.
*Schedule.* Put the free stage added after layer n at the step of layer n+1. By (i) and (ii) every dependency goes to an
earlier step. Each step then holds at most r_K + 1 stages (layer n has n - f_(n-1) <= r_(f_(n-1)+1) <= r_K stages, as
in Proposition 4 (b) of `lower/NOTES.md`, plus at most one free stage). The free stage after the last layer h of a
dense generation is used by nothing (the dense output B_d comes from the claim rows, the next generation only uses its
pool) and is dropped as dead; in the second system (linear sense, q = 0, K' = e) the free stage after the last layer is
not dead (all rho_s != 0, b2 = 1) and becomes the first step of the reflected system.

*Consequences.* NOTES' bounds hold as stated: pool at step lambda(q)+1, layer n at step <= lambda(q) + 1 + (n-q),
lambda(K+1) <= lambda(q) + (K-q) + r_K (lambda(q+1) = lambda(q) + 1 for a generation (q, q)), and
depth <= lambda(n) + e + r_e + 3; the "+3" is attained exactly when the second system has a free stage after its last
layer (otherwise +2). The exact number of steps of the layer schedule is
D_layer = p + sum over generations with K > q of (r_K - 1) + r_e - 1 + [free stage after the last linear layer]
(`bounds.py`, `bound_formula`, equal to the step-by-step count for all p <= 3000 [X]).
A generation (q, q) (pool only, used by all of the author's lists) is outside the literal statement of PROOF.md Step 4
(q < K'), but its proof covers it: q+1 evaluations and stage 1 already give rows of order q for every functional, so
Y has dense order q+1.

*Remark.* The levels (ASAP schedule) of the proof's construction can be lower than the layer steps; all width
statements must use the layer schedule, not "levels" (NOTES 3.3 says "the only wide levels are the evaluation blocks";
read "steps of the layer schedule").

## 3. The asymptotic count (NOTES 3.3)

**Correction C2: the generation list.** NOTES 3.3 uses "doubling generations K_(j+1) = 2K_j + 1 up to K = n-1" and
then that "the K's ... decrease geometrically by a factor 2" and that the blocks total n + sum(q+1) <= p + O(log p).
With bottom-up doubling truncated at n-1 (as in `pipe.doubling_gens(n, 'double')`), the last two generations can both
have K close to n (e.g. p = 66: (14,29), (30,31)), the pools then total up to about 1.5p, and the claims fail by
a multiple of p^(1/2), not by O(log p) [X, exact counts of the corrected layer schedule, `large_p.py`,
`logs/large_p.log`]: at p = 262867, D_layer - p = 5.35 p^(1/2) (438 above p + 4.5 p^(1/2)) and the spread schedule
needs 6.83 p^(1/2) extra steps (681 above p + 5.5 p^(1/2)); the excess grows like 0.85 p^(1/2). For bottom-up doubling
the provable constants are about 1 + 3.41 + 1 = 5.41 (depth) and 6.9 (spread).
With the generation list of PROOF.md Step 4 (top-down: dense order m from dense order q = ceil(m/2) - 1 with
K' = m - 1, recursively, starting from m = n) the argument of NOTES goes through, and the O(log p) terms are not
needed:

**[P]** With m_0 = n, m_(j+1) = ceil(m_j/2) - 1 < m_j/2, the generations are (m_(j+1), m_j - 1), so K_j < n 2^(-j) and
q_j = m_(j+1) < n 2^(-j-1). With r_i < (2i)^(1/2) + 1/2 (from (r-1)r <= 2i - 2) and 2n <= p - 1, 2e <= p - 2:
- D_layer <= p + sum_j (r_(K_j) - 1) + r_e < p + (2n)^(1/2)/(1 - 2^(-1/2)) + (2e)^(1/2) + 1/2 < p + 4.42 p^(1/2) + 1/2;
- widths: every non-block step has <= max(r_K, r_e) + 1 <= ceil(p^(1/2)) + 2 =: W stages (r_K < (p-1)^(1/2) + 1/2);
- the blocks (pools q_j + 1 and the n evaluations, each block of independent stages alone at its step) are spread over
  ceil(m/W) steps each, costing sum (ceil(m/W) - 1) <= sum (m - 1)/W < 2n/W < p/(p^(1/2) + 2) < p^(1/2) steps;
- so D_spread < p + 5.42 p^(1/2) + 1/2 <= p + 5.5 p^(1/2) for p >= 35, and for 4 <= p <= 3000 the exact count gives
  D_layer <= p + 4.5 p^(1/2) and D_spread <= p + 5.5 p^(1/2) as well (largest ratios 4.06 and 4.96; `bounds.py`,
  `logs/bounds_3000.log`) [X]. The top-down ratios approach 4.41 and 5.41 slowly (4.37 and 5.34 at p = 262867).

Hence **P(p, D) <= ceil(p^(1/2)) + 2 <= p^(1/2) + 3 for every D >= p + 5.5 p^(1/2), p >= 4** [P, resting on PROOF.md
(checked, FINDINGS 55) for the order and on the corrected support statement]; with the counting bound,
P(p, D) >= (S_lb(p) - 1)/(D - 1), which is >= c p^(1/2) for all D <= C p, so P(p, p + c p^(1/2)) = Theta(p^(1/2)) for
every fixed c >= 5.5 [P]. The Theta statement should be written with this range of c (for c < 5.5 only the lower
bound is shown). This is the classical-order counterpart of FINDINGS 197, as NOTES says.

Further small points of 3.3 (no effect on the result): "sum over generations of r_K (+1) plus r_e (+3)" is a valid
but loose form of the count above; "r_K <= sqrt(p) + 1" is correct (even r_K < sqrt(p) + 1/2).

## 4. Tests on builds [M]

The builds are made by the author's code (`pipe.py` with `../../nonlinear/build`), which is **not** PROOF.md's
construction verbatim: least-level choices of g and m' (`nldepth.py`), the layer moves of `game.py`, "single" stages at
the end of each generation (`nl.cut_down`), no free stages inside generations. So the tests below are evidence about
those builds; they cannot test the free-stage issue of C1. Only the scheduling code is mine.

1. **All 337 plain-pipeline builds of the author's scans** (`scan/{scan,dp,dp2}_*.jsonl`, p = 10..100; modes double,
   even, top, dp; all with series order exactly p): observed depth <= D_layer for the same generation list and n, by 1
   to 7 (histogram in `logs/test_builds.log`), and the recorded W(D') at the largest computed D' <= D_spread is
   <= ceil(p^(1/2)) + 2 in all 337 [M, `test_builds.py`].
2. **41 builds of my own** (p = 10..41, 44, 45, 48, 50, 52, 55, 56, 60, 64; bottom-up doubling; workstation cores 14
   and 15; `roles.py`, `logs/roles_c1*.jsonl`), with the role of every stage recorded: series order exactly p in all;
   every layer-j stage of a generation has level <= (pool level) + j (0 violations); role form of the support statement
   (a layer-j stage depends directly only on stage 1, earlier generations, the pool, and layers < j): 0 violations;
   second (reflected linear) system: layer j at relative level <= h_e + 1 - j, its stage 1 at <= h_e + 1; depth
   <= lambda(n) + e + r_e + 3 in all, with depth - (lambda(n) + e + r_e + 2) in {-1, 0}; lambda(K+1) - [lambda(q) +
   K - q + r_K] in {-1, 0} for every generation (37 and 61 cases; trivial generations counted with r_K -> 1)
   (`logs/lambda_gen.log`). NOTES' "lambda(K+1) = lambda(q) + (K - q) + r_K - 1 in most generations" is "in many"
   in my builds; minor.

**Correction C4 (NOTES 3.1, last lines).** "The computed depth is a lower bound for the depth of the rational method ...;
the upper bound is the support statement of 3.2." The support statement is about the choices of PROOF.md's proof, not
about these builds (C4 applies to all T entries of Section 4 and to the scan tables). For the rational method with the
same parameters, the depth from residues modulo P is a lower bound, and neither the depth nor W(D) of the build is
proved for it (an entry that is 0 modulo P but not over Q would add a dependency). So the T entries are statements
about methods over F_P [M], except where the exact rational tableaux of Section 5 are used. Example: the starred entry
(p, D) = (14, 16), width 3, comes from a fewest-layer build (40 stages, depth 15), not from the exact method
`s41_p14_d14_pipe_exact.txt`, which has W(16) = 4 and W(17) = 3 [X, my code, `logs/s41_spot.log`; agrees with NOTES 5.1].

## 5. Pareto table (NOTES Section 4)

**All 420 cells, LB and G parts [X]** (`table_check.py`, own formulas, `logs/table_check.log`): the S_lb column agrees
with `figures/lower_bounds.txt` and `stage_bounds.md`; every LB agrees with max(1, ceil((S_lb - 1)/(D - 1))); every
cell marked G has the GBS-family value; in every cell not marked G the GBS family is strictly larger; no cell is below
its LB; all 139 starred cells are T-only.

**Spot checks** (own scheduler `mysched.py`: window lower bound, greedy, and an exact 0/1 program in an aggregated
formulation different from the author's; every schedule verified; positive control: 700 random small graphs against
exhaustive enumeration, all equal, `control_sched.py`, `logs/control_sched.log`). T entries: the build was regenerated
with the author's code from the scan record's parameters (stage count and depth equal to the record in every case,
series order exactly p), and widths W and W-1 were tested at the given D (`rebuild.py`, `pareto_job.sh`,
`logs/pareto_c1*.log`, workstation cores 14-15).

| p | D | table | own result | G | stored best |
|---|---|---|---|---|---|
| 9 | 9 | 3 GS / 2 | truncated GBS (25 st.) and oddGBS (21 st.): W = 3 [X] | 3 | 3 |
| 12 | 16 | 2 S / 2 | `s19_p12_realization_first.txt`: depth 16, W = 2 [X] | 3 | 2 |
| 14 | 16 | 3* T / 2 | build lw3 (1,1)(2,5): W = 3, W = 2 infeasible [M] | 4 | 4 |
| 16 | 22 | 3* T / 2 | build lw3 (1,1)(2,2)(3,3)(4,6): W = 3, 2 infeasible [M] | 4 | - |
| 19 | 23 | 4* T / 2 | build lw4: W = 4, 3 infeasible [M] | 5 | - |
| 20 | 30 | 3* T / 2 | build lw3 at D = 27: W = 3, 2 infeasible [M] | 4 | - |
| 23 | 27 | 5* T / 2 | build lw5: W = 5, 4 infeasible [M] | 6 | - |
| 29 | 69 | 2* T / 2 | build lw4: W = 2 (1 infeasible) [M]; `erk29_94_a.txt`: W(69) = 3, W(67) = 4 [X, tol 0 and 1e-40] | 4 | 3 |
| 30 | 40 | 5* T / 2 | order-32 build lw5 at D = 40: W = 5, 4 infeasible [M] | 6 | - |
| 40 | 50 | 7* T / 3 | build lw5: W = 7, 6 infeasible [M] | 9 | - |
| 52 | 72 | 7* T / 3 | build dp at D = 71: W = 7, 6 infeasible [M] | 10 | - |
| 100 | 130 | 13* T / 3 | build dp (846 stages, depth 126): W = 13, 12 infeasible [M] | 20 | - |

All agree. ("stored best" is the author's survey value, which I recomputed only for the files named.)

**Correction C5 (numbers in the prose).** Summary item 4: "order 52 at depth 72 on 7, GBS 11" should be GBS 10
(GBS(2..52): 676/71 -> 10); "by 9-13 at p = 100 (D = 130: 13 against 22)" should be "by 7-9 (D = 130: 13 against 20;
D = 140: 9 against 18)" (22 is the GBS value at D = 120). Section 4, "by 2-4 at p = 30-60 and D = p + 15..40": the
differences there are 1-4 (e.g. (30, 60): 3 against 4). The table itself is right in all these cells.

## 6. Corrections (summary)

- **C1** (3.2): add the free stages to the support statement as in Section 2 ((i), (ii)), and place the free stage
  after layer n at the step of layer n+1; delete "the free stages enter later layers only through m'" or restrict it to
  the next layer.
- **C2** (3.3): use PROOF.md Step 4's top-down generation list; then depth <= p + 4.42 p^(1/2) + 1/2 and
  P(p, p + 5.5 p^(1/2)) <= p^(1/2) + 3 for all p >= 4, without O(log p). With the bottom-up doubling described in the
  text the constants 4.5 and 5.5 are false (excess growing like 0.85 p^(1/2)).
- **C3** (3.3): width arguments refer to steps of the layer schedule, not to levels; state the Theta result for
  D = p + c p^(1/2) with c >= 5.5.
- **C4** (3.1, Section 4): the support statement gives no upper bound for the builds; T entries are [M] about methods
  over F_P.
- **C5** (Summary 4, Section 4 prose): GBS 10 (not 11) at (52, 72); 20 (not 22) at (100, 130), "by 7-9"; "1-4" for
  p = 30-60.

Not checked here: Sections 2, 3.4-3.6, 5, 6 beyond the items named above; the claim that feasibility in `nldepth.py`
is monotone in L; the 10163 W(D) values of the scans except as used above.

## 7. Files and reproduction

In this folder (`realization/checks/parallel_high_order_a/`):
- `bounds.py`: exact step counts of the corrected layer schedule for both generation lists (`python3 bounds.py 3000`,
  14 s) -> `logs/bounds_3000.log`; `large_p.py` -> `logs/large_p.log`.
- `test_builds.py` -> `logs/test_builds.log` (the author's 337 plain-pipeline scan records).
- `roles.py` (imports the author's `pipe.py` unchanged and records stage roles), `run.sh` -> `logs/roles_c14.jsonl`,
  `logs/roles_c15.jsonl`; summary of the per-generation test in `logs/lambda_gen.log`.
- `mysched.py` (own depth/width code), `control_sched.py` -> `logs/control_sched.log`; `rebuild.py`, `pareto_job.sh`
  -> `logs/pareto_c14.log`, `logs/pareto_c15.log`; `patterns/p14_lw3.json` (one regenerated pattern);
  `logs/stored_spot.log`, `logs/s41_spot.log`.
- `table_check.py` -> `logs/table_check.log`.
Workstation folder `rk_par_ho_chkA` (copies of `nonlinear/build` and the author's folder, patterns of the regenerated
builds). All workstation jobs ran on cores 14-15 under `ulimit -v` 16 GB and have finished; peak memory was not
recorded (no job came near the cap).
