# Parallel explicit RK methods of high order: depth, width, and how far from optimal

Date: 2026-12-11. Research agent for the realization supervisor (user's new direction: "good methods of high order
that are somewhat close to optimal in depth and width"). Work folder on the workstation: `rk_par_ho` (logs, raw scan
output).

**Checked twice (checks/parallel_high_order_a, checks/parallel_high_order_b); corrections applied 2026-12-11.** Check A
(`../../checks/parallel_high_order_a/CHECK.md`): theory (Sections 1, 3.1-3.3) and the Pareto table (Section 4),
corrections C1-C5, cited below as A-C1 ... A-C5. Check B (`../../checks/parallel_high_order_b/CHECK.md`): the 11 exact
methods of Section 5.1 and the survey of Section 2.1, cited as B. The p = 20 order check over Q is from a third program,
the span-closure verifier of `../../checks/zhang_review_b/` (CHECK.md there, correction 3).

**Labels.** [P] proved here (argument in this file); [X] exact computation over Q; [M] exact computation modulo the
prime P = 2147483579 of `../../nonlinear/build/game.py` (in the order checks of Section 5.1: modulo the primes named
there); [N] numerical; [Q] quoted (file and location); [H] heuristic,
interpretation or conjecture.

**Notation** (as in `../NOTES.md`, `../NOTES2.md`, `../extrap_picard/NOTES.md`). An explicit RK method (A, b), s
stages, c = A1. The *level* of a stage is the length of the longest dependency chain ending at it (a_ij != 0 is a
dependency of stage i on stage j; stage 1 has level 0). *Depth* d = 1 + largest level = number of sequential
f-evaluations. A *schedule in D steps* (D >= d) puts stage 1 at step 0 and every other stage at a step in 1..D-1
after all stages it depends on; its *width* is the largest number of stages at one step (= processors).
**W(D)** = least width over schedules of the given tableau in D steps. **P(p, D)** = least W(D) over all methods of
classical order p (P(p) = P(p, p)). S(p) = least number of stages for order p; **S_lb(p)** = the proved lower bound
(`stage_bounds.md`, `figures/lower_bounds.txt`). GBS(2,...,2r) = Gragg-Bulirsch-Stoer extrapolation (even orders),
oddGBS(1,3,...,2r-1) = odd-step midpoint extrapolation (odd orders, FINDINGS 204). r_i = least r with r(r+1)/2 >= i.
"Dead" stage: b_i = 0 and no stage depends on it (removed before counting). Zero entries: |a_ij| <= 1e-40 counts
as zero in stored tableaux with 61-110 digits (the depth with threshold 0 is also reported; see Section 2).

## 0. Summary

1. **Survey [X for the graph computations] (Section 2).** The record (fewest-stage) methods of orders 9-33 are almost
   sequential: depth 1.3p to 2.5p (13 of 13 stages at order 9, 70 of 100 at order 30, 80 of 122 at order 33). At their
   own depth they need 2-5 processors and 2 a few steps later, which is optimal there (counting bound 2). Below order 17
   the best stored methods at depth p..p+10 are GBS-type; from order 17 on no stored method had depth below 1.5p.
2. **Classical order p at depth p + O(p^(1/2)) on O(p^(1/2)) processors [P, resting on PROOF.md (FINDINGS 55); M data]
   (Section 3.1-3.4).** The nonlinear construction of FINDINGS 55 (PROOF.md) with the top-down generation list of
   PROOF.md Step 4 and plain pipelines (layer schedule of 3.2) has depth < p + 4.42 p^(1/2) + 1/2, and with the
   evaluation blocks spread, **P(p, D) <= p^(1/2) + 3 for every D >= p + 5.5 p^(1/2) and p >= 4**; with the counting
   bound, **P(p, p + c p^(1/2)) = Theta(p^(1/2)) for every fixed c >= 5.5**, for classical order (FINDINGS 197 had this
   for linear problems only) [P, resting on PROOF.md (FINDINGS 55); proof completed by check A: the support statement
   corrected (A-C1) and the generation list changed from bottom-up doubling to top-down halving (A-C2)]. Built modulo
   a prime for p = 10..100 [M]: depth p + 2.6 p^(1/2) at p = 100; at D = p + 5 p^(1/2) width 8 at p = 100 (GBS 17,
   counting bound 3).
3. **Fewest-layer sequences: depth exactly p for p = 12..20 [X for p = 12..17 and 20; X for depth and stages and M for
   the order at p = 18, 19; exact rational tableaux for all of them] (Sections 3.5, 3.6, 5.1).** Choosing the layers of each pipeline by a breadth-first search for the fewest layers of width <= W
   (W = 3..8) gives methods of depth exactly p for every p from 12 to 20 (p + 1 at p = 21..26 and at p = 30 with
   W = 10), with fewer stages than extrapolation: **S_dep(p) <= 32, 37, 41, 51, 57, 65, 71, 83, 92 at p = 12..20**
   (before: 37, 43, 50, 57, 65, 73, 82, 91, 101 from GBS/oddGBS; FINDINGS 204, 207). Exact rational tableaux for
   p = 12..20 are stored, with order verified over Q (every rooted tree through order p) for p = 12..17 and 20 [X]
   (p = 12..15 by `verify_file.py` and by check B; p = 16, 17 by check B's reduction modulo primes with a proved height
   bound; p = 20 by the span-closure verifier of `../../checks/zhang_review_b/`), and modulo primes (all trees modulo
   5 and 4 primes, check B) for p = 18, 19 [M], and exactly over Q for p = 18, 19 by the span-closure verifier (supervisor, 2026-12-12) [X]. Their width at depth p is larger than that of
   GBS (5-9 against 4-6): the stages form a diamond-shaped profile with about p^2/4 stages and a peak of about p/2.
4. **Pareto table (Section 4).** At D = p the best width is still GBS-type (about p/4) against a counting bound of
   2-3. From p = 14 on the pipeline methods beat the GBS family at D = p + 2..40: by one processor at D = p + 2..8
   (order 14 at depth 16 on 3 processors, GBS 4, from a 40-stage build modulo P, not from the exact 41-stage method of
   Section 5.1, whose W(16) is 4 (A-C4); order 23 at depth 27 on 5, GBS 6), by 1-4 at p = 30-60 and D = p + 15..40
   (order 30 at depth 37 on 5, GBS 7; order 52 at depth 72 on 7, GBS 10), by 7-9 at p = 100 (D = 130: 13 against 20;
   D = 140: 9 against 18) (numbers corrected by A-C5). The T entries are [M] statements about the builds over F_P
   (A-C4). They stay within a factor 1.5-4 of the counting bound. The records remain best (and optimal) at D around 1.5p-2.5p.
5. **Not found:** any method with width below GBS at depth exactly p; any lower bound beyond the counting bound;
   two-processor methods of order 10-12 at depth p+1..p+3 (a few float64 starts only, inconclusive, Section 5.2).

## 1. What "close to optimal" means

For a method of classical order p evaluated in D >= p steps on W processors:

- **Depth:** D >= p [Q, Iserles-Norsett 1990, Theorem 1, as in `../LITERATURE.md`: order <= depth].
- **Width (counting bound):** a schedule in D steps on W processors holds at most 1 + W(D-1) stages (stage 1 alone at
  step 0), so **W >= ceil((S_lb(p) - 1)/(D - 1))** [P; the counting bound of `../README.md` with D steps]. With
  S_lb(p) >= 0.236 p^(3/2) - O(p) this is about 0.236 p^(1/2) at D = p + O(p^(1/2)).
- **Stages:** at width W and depth D the method has at most 1 + W(D-1) stages; conversely a method with s stages
  needs W >= ceil((s-1)/(D-1)). So width at a given depth is the stage count divided by the depth, *provided the
  stages can be packed evenly*. GBS and oddGBS pack perfectly (independent chains, McNaughton's wrap-around rule:
  W = ceil((s-1)/(D-1)) exactly, `../extrap_picard/NOTES.md`, trade-off paragraph [P]); everything else loses some
  width to narrow levels at the start and end.
- **Better lower bounds?** I found none beyond the counting bound. The tools of `../lower/NOTES.md` (Lemmas 1-3,
  Observation 5) and `../PREFIX_LEMMA.md` give nothing better (Observation 5 there: any argument that loses a bounded
  number of orders per extra step gives at most O(p^(1/2)) for linear problems [P for the implication]). The only
  improvement known at D = p is numerical: P(9) = 3 is likely (FINDINGS 179, 206; not proved).

So a method is "close to optimal" if D - p is small (O(1) or O(p^(1/2))) and W is within a small factor of
ceil((S_lb(p)-1)/(D-1)), i.e. W = O(p^(1/2)) at depth p + O(p^(1/2)). At D = p the best known widths are GBS-type,
W = ceil(p/4) or floor(p/4)+1 (FINDINGS 204), about p/4, against the lower bound 2 or 3 for 5 <= p <= 40.

## 2. Survey of stored methods (task 1)

Tool: `sched.py` (depth, levels, dead stages, W(D): lower bound from step windows, upper bound from list
scheduling, and an exact 0/1 integer program (scipy `milp`, HiGHS) when they differ; every W reported below is exact,
status "exact-bounds" or "exact-milp" in `survey.jsonl`; the schedules are checked by assertion). Positive controls:
oddGBS p = 11, 15 give W = 3, 4 at depth p (FINDINGS 204), the merged 24-stage order-9 method W = 3 at depth 9, the
11-stage order-8 methods W = 3 at depth 8 and 2 at depth 9 (FINDINGS 179: "needs 3 processors also when stages may
run later"), truncated GBS order 9 W = 3: all reproduced [X for the graph computations].

`survey.py` ran over 284 stored explicit tableaux (search/solutions, realization/moderate/*/methods,
one_more/*/methods, explicit33, diag32, nonlinear/build/methods, parallel/*, cgpt/, data/; 8 of them flagged as
linear-order only and left out of the tables; DIRK and unparseable files skipped, listed in `logs/survey.log`). The
order of each file is read from its header or file name (the file name wins where they differ, e.g. the truncated GBS
files); I did not retest the orders, they are as recorded in FINDINGS. All 3,131 values W(D) are exact (2,917 from
matching bounds, 214 by the integer program). Output: `survey.jsonl`.

### 2.1 Record methods (the README table)

`table_records.md` (generated; reproduced here). d = depth with the 1e-40 threshold.

| p | file | s | depth (tol 0 / 1e-40) | max level size | W at own depth d | W(d+2) | W(d+5) | W(d+10) | least D with W=2 (in d..d+10) | LB at D=d | GBS W at D=d |
|---|---|---|---|---|---|---|---|---|---|---|---|
| 9 | `search/solutions/s13_p9_hpproj_moenius0_j4.txt` | 13 | 13 / 13 | 1 | 1 | 1 | 1 | 1 | 13 | 1 | 2 |
| 10 | `search/solutions/s15_p10_structgeo_k1694.txt` | 15 | 15 / 15 | 1 | 1 | 1 | 1 | 1 | 15 | 1 | 2 |
| 11 | `search/solutions/s17_p11_zhang_rkresearch.txt` | 17 | 16 / 16 | 2 | 2 | 1 | 1 | 1 | 16 | 2 | 2 |
| 12 | `search/solutions/s19_p12_realization_first.txt` | 19 | 16 / 16 | 2 | 2 | 2 | 1 | 1 | 16 | 2 | 3 |
| 13 | `search/solutions/s22_p13_realization_first.txt` | 22 | 18 / 18 | 2 | 2 | 2 | 1 | 1 | 18 | 2 | 3 |
| 14 | `search/solutions/s25_p14_realization_small.txt` | 25 | 22 / 20 | 2 | 2 | 2 | 1 | 1 | 20 | 2 | 3 |
| 15 | `realization/one_more/order15/methods/s28_p15_first.txt` | 28 | 25 / 23 | 2 | 2 | 2 | 1 | 1 | 23 | 2 | 3 |
| 16 | `realization/one_more/order16_31/methods/s31_p16_first.txt` | 31 | 28 / 24 | 3 | 3 | 2 | 2 | 1 | 25 | 2 | 3 |
| 17 | `realization/one_more/order17c/methods/s35_p17_first.txt` | 35 | 32 / 27 | 3 | 3 | 2 | 2 | 1 | 28 | 2 | 3 |
| 18 | `realization/moderate/explicit18two/methods/s39_p18_first.txt` | 39 | 36 / 28 | 3 | 3 | 2 | 2 | 2 | 29 | 2 | 3 |
| 19 | `realization/moderate/explicit19two/methods/s43_p19_first.txt` | 43 | 40 / 29 | 3 | 3 | 2 | 2 | 2 | 31 | 2 | 4 |
| 20 | `realization/moderate/explicit20b/methods/s20_47_a.txt` | 47 | 41 / 41 | 2 | 2 | 2 | 2 | 1 | 41 | 2 | 3 |
| 21 | `realization/moderate/explicit20to22/methods/s21_52_a.txt` | 52 | 42 / 42 | 3 | 3 | 2 | 2 | 1 | 43 | 2 | 3 |
| 22 | `realization/moderate/explicit20to22/methods/s22_56_a.txt` | 56 | 45 / 45 | 2 | 2 | 2 | 2 | 2 | 45 | 2 | 3 |
| 23 | `realization/moderate/explicit9/methods/erk23_60_a.txt` | 60 | 47 / 47 | 3 | 3 | 2 | 2 | 2 | 49 | 2 | 3 |
| 24 | `realization/moderate/explicit7/methods/erk24_65_a.txt` | 65 | 50 / 50 | 3 | 3 | 3 | 2 | 2 | 53 | 2 | 3 |
| 25 | `realization/moderate/explicit8/methods/erk25_71_a.txt` | 71 | 50 / 50 | 4 | 4 | 3 | 2 | 2 | 55 | 2 | 4 |
| 26 | `realization/moderate/explicit8/methods/erk26_76_a.txt` | 76 | 54 / 54 | 4 | 4 | 3 | 3 | 2 | 60 | 2 | 4 |
| 27 | `realization/moderate/explicit8/methods/erk27_83_a.txt` | 83 | 63 / 63 | 3 | 3 | 3 | 2 | 2 | 68 | 1 | 3 |
| 28 | `realization/moderate/explicit13/methods/erk28_88_a.txt` | 88 | 60 / 60 | 4 | 4 | 4 | 3 | 2 | 67 | 2 | 4 |
| 29 | `realization/moderate/explicit12/methods/erk29_94_a.txt` | 94 | 67 / 67 | 4 | 4 | 3 | 3 | 2 | 74 | 2 | 4 |
| 30 | `realization/moderate/explicit12/methods/erk30_100_a.txt` | 100 | 70 / 70 | 4 | 4 | 3 | 3 | 2 | 78 | 2 | 4 |
| 31 | `realization/moderate/explicit13/methods/erk31_107_a.txt` | 107 | 82 / 75 | 4 | 4 | 4 | 3 | 2 | 84 | 1 | 4 |
| 32 | `realization/diag32/methods/erk32_115_Z32s_120d.txt` | 115 | 86 / 76 | 5 | 4 | 4 | 3 | 2 | 85 | 2 | 4 |
| 33 | `realization/explicit33/methods/erk33_122_A33t_1d.txt` | 122 | 91 / 80 | 5 | 5 | 4 | 3 | 2 | 90 | 2 | 4 |

Findings:
- **[X, graph computation on the stored tableaux] The record (fewest-stage) methods are almost sequential:** depth
  d is 0.65 to 1 times the number of stages (13 of 13 at order 9, 16 of 19 at order 12, 28 of 39 at order 18, 70 of
  100 at order 30, 80 of 122 at order 33), i.e. d = 1.3p to 2.5p. The threshold matters from order 14 on: tiny
  entries in the stored files (rounding noise of exact zeros [H]) add up to 11 levels (order 33: 91 levels with
  threshold 0, 80 with 1e-40; the same with 1e-20). *Corrected by B:* the noise entries are not all of size 1e-90 to
  1e-100; in the 10 files checked by B they are 1e-126..1e-261 at order 14, 1e-228..1e-240 at order 16, 1e-221 down
  to below 1e-308 at order 18, and 1e-92..1e-110 at orders 31 and 33 [X for the sizes]. The conclusion is unchanged:
  in all 10 files the depth is the same for every threshold from 1e-80 to 1e-20 [X, B, Section 4 there].
- At their own depth the records need 2 to 5 processors, and **2 processors** a few steps later (last-but-one
  column). Since their stage counts are close to S_lb(p), they are **width-optimal at their depth**: e.g. order 19 at
  depth 31 on 2 processors, order 30 at depth 78 on 2 processors; the counting bound at those depths is 2. So the
  records are good parallel methods for D around 1.5p-2.5p, and they are the best known points there.
- Below order 17 the best stored methods at depth p..p+3 are the GBS-type tableaux and the numerical depth-p
  methods of `../methods/` (p <= 9); from about depth p+4 on the records themselves are best (order 12 at depth 16
  and order 15 at depth 23 on 2 processors). From order 17 on no stored method has depth below 1.5p.

## 3. Depth-oriented pipeline construction (task 2, ideas (a) and (b))

### 3.1 Why the record constructions are deep, and what changes

The two-part constructions (dense predictor + linearized correction; `../../nonlinear/PROOF.md`, FINDINGS 55, 56;
`../../moderate/`) add stages one at a time by Lemma A of `../../nonlinear/build/NOTES.md`: the new stage has the row
(g + m A)/z, where g is a "k-row" of order o-1 with a prescribed functional and m = m'(C - x)^(-1) with m' a "good
row" of order o-1. **The new stage depends directly on supp(g) and on the predecessors of supp(m')**, so its level
is at most max(1 + maxlev(supp g), maxlev(supp m')). The proofs need only *some* rows with the prescribed
functionals. The code of `../../nonlinear/build` takes the pivot solution of one linear solve over all rows, and its
move sequences were optimized for the stage count; the result is almost sequential (order 20: 55 stages, depth 36;
order 16: 37 stages, depth 27 [M]).

Two changes, nothing else:
1. **Least-level rows** (`nldepth.py`): for each new stage, g is sought among rows supported on levels <= L-1 and m'
   among good rows supported on levels <= L, with the least L for which both linear solves succeed (binary search;
   feasibility is monotone in L). With the optimized move sequences this alone changes nothing (same depths 14, 18,
   27, 36 at p = 10, 12, 16, 20 [M]): those sequences are chains by design.
2. **Plain pipelines** (`pipe.py`): the construction of PROOF.md, Steps 3-5, as written there: the dense part in
   generations (q, K), K <= 2q+1, each made of q+1 evaluation stages of the previous dense output (the "pool") and
   the pipeline layers n = q+1, ..., h = K + r_K - 1 (layer n: stages i = f_(n-1)+1..n of orders min(i, K)); the
   endpoint (Theorem E, Step 5) with n+1 evaluation nodes and the reflected linear pipeline of order e; p = n+e+2,
   0 <= e <= n. The generation list and the split n are parameters (`depthdp.py` picks them by a depth recursion,
   Section 3.3). Two small changes to the code of `../../nonlinear/build`: evaluation moves at new random nodes, and
   for I = 0 the row rho of Step 5 is the particular solution plus a random combination of the null rows (otherwise
   rho had zero entries and Step 5 failed; PROOF.md asks for a generic rho).

All 604 builds reported (orders 10-100; plain pipelines and fewest-layer sequences) passed the order test. Of their 10163 values W(D), 9766 are exact and 397 (large p, integer program stopped after 5 s) are upper bounds from an explicit schedule. Every method built is tested
with `series.py` of `../../nonlinear/build` (power series modulo P of the numerical and
exact solutions of two random nonlinear systems in dimension 3 whose right-hand sides have vertices of every
degree; the first wrong power of h must be p+1): **all builds reported below pass, i.e. classical order exactly p
[M]**. Depth and W(D) are computed from the pattern of nonzero residues (`sched.py`). A residue that is nonzero modulo
P comes from a nonzero rational, so the computed depth is a lower bound for the depth of the rational method with the
same parameters (`../DEPTH_OF_CONSTRUCTION.md`, the caveat there). *Corrected by A-C4:* there is no proved upper
bound for these builds. The support statement of 3.2 is about the choices made in the proof of PROOF.md, not about
the builds (least-level choices, the layer moves of `game.py`, single stages at the end of each generation, no free
stages inside generations); an entry that is 0 modulo P but not over Q would add a dependency to the rational method.
So the depths and W(D) of the builds (Sections 3.4-3.6 and the T entries of Section 4) are statements about methods
over F_P [M]. The exact rational methods of Section 5 have exact depths [X].

### 3.2 The support statement [P, corrected by check A (A-C1)]

*Corrected statement (A-C1; check A, Section 2) [P].* In a generation (q, K) built with the choices made in the proof
of PROOF.md, Step 3 (g for the first stage of a layer from the claim for n-1, otherwise a combination of rows r_(i')
of layers n' = n-1-u; m' = the row rho + theta eps of the claim (eps the null row, theta generic), or -r_(i-1)):
(i) the row of A of a stage of layer n is supported on stage 1, the earlier generations, the pool of this generation,
layers q+1..n-1 of this generation, **and the free stages of Step 3 added after layers q+1..n-2**;
(ii) the row of A of the free stage added after layer n is supported on stage 1, the earlier generations, the pool,
layers q+1..n, and the free stages added after layers q+1..n-1.
Proof (check A, Section 2): induction in the order of construction, as in `../lower/NOTES.md`, Proposition 4 (a). A
new row is (g + mA)/z with supp(m) = supp(m'). For (i): supp(g) lies in the supports of rows of stages of layers
<= n-1 (or of the claim rows, or of the rows delta_s on S), each supported on its stage and on supp(m') of that stage;
m' is -r_(i-1), rho + theta eps, or a row on S, so mA is a combination of rows of A of stages of layer n, of earlier
layers, of free stages (supported on layers <= n-1 by (ii)), of the pool and of stage 1. For (ii): g_F and m'_F are
rows of order f-1 of the stages existing after layer n.
*What was wrong before.* The earlier text said that the free stages "enter later layers only through m' (the null row
eps), hence only through their predecessors". That holds only for the layer right after the free stage F. Since eps is
nonzero at F and theta is generic, the rows of a layer contain F, so g of a stage of layer n >= n_F + 2 contains F, and
such a stage depends directly on F (A-C1).
*Layer schedule.* Stage 1 at step 0; the pool of a generation at step lambda(q) + 1; layer n at step
lambda(q) + 1 + (n - q); **the free stage added after layer n at the step of layer n+1**. By (i) and (ii) every
dependency goes to an earlier step, and each step holds at most r_K + 1 stages (layer n has at most r_K stages, plus
at most one free stage). The free stage after the last layer of a dense generation is used by nothing and is dropped
as dead; in the second (linear) system the free stage after the last layer is not dead and becomes the first step of
the reflected system (check A, Section 2). A generation (q, q) (pool only) is outside the literal statement of
PROOF.md Step 4 (q < K'), but its proof covers it (check A).
Consequences (unchanged counts), with lambda(m) = the largest step of the layer schedule in the support of the dense
output of order m (an upper bound for the largest level there):
- pool of generation (q, K) at step lambda(q)+1; layer n at step <= lambda(q) + 1 + (n - q); so
  **lambda(K+1) <= lambda(q) + (K - q) + r_K**;
- endpoint: evaluations at step lambda(n)+1; the reflected linear pipeline (layers 1..h_e, h_e = e + r_e - 1, each
  supported on later layers after reflection, as in Proposition 4 (c) of `../lower/NOTES.md`) takes h_e + 1 more
  steps; **depth <= lambda(n) + e + r_e + 3** (the +3 is attained exactly when the second system has a free stage
  after its last layer, otherwise +2; check A).
The exact number of steps of the layer schedule is D_layer = p + (sum over generations with K > q of (r_K - 1)) +
r_e - 1 + [1 if the linear system has a free stage after its last layer], equal to the step-by-step count for all
p <= 3000 [X, check A, `bounds.py`].
Observed in the builds [M]: lambda(K+1) = lambda(q) + (K - q) + r_K - 1 in many generations (check A finds
lambda(K+1) - [lambda(q) + K - q + r_K] in {-1, 0} in its 41 builds) (the least-level choice saves one level),
lambda(2) = 1, and depth = lambda(n) + e + r_e + 2 (`depthdp.py`; predictions agree with the builds to within 0-3
levels; the builds are what is reported). These builds are not PROOF.md's construction verbatim (no free stages
inside generations), so they cannot test A-C1 (check A, Section 4).

### 3.3 Asymptotics [P, resting on PROOF.md (FINDINGS 55) and the corrected support statement of 3.2; corrected by check A (A-C2, A-C3)]

*Generation list (A-C2).* The earlier text used bottom-up doubling generations K_(j+1) = 2K_j + 1 truncated at n-1
(`pipe.doubling_gens(n, 'double')`) and claimed depth <= p + 4.5 sqrt(p) + O(log p) and the P bound below with
"+ O(log p)". With that list the last two generations can both have K close to n (e.g. p = 66: (14,29), (30,31)), the
pools total up to about 1.5p, and the claims fail by about 0.85 p^(1/2), not by O(log p) [X, check A: at p = 262867,
D_layer - p = 5.35 p^(1/2) and the spread schedule needs 6.83 p^(1/2) extra steps; provable constants for bottom-up
doubling about 5.41 (depth) and 6.9 (spread)]. The argument goes through with the generation list of PROOF.md Step 4
(top-down halving), and then no O(log p) terms are needed:

With n = floor((p-1)/2), e = p-n-2, m_0 = n and m_(j+1) = ceil(m_j/2) - 1 (< m_j/2), the generations are
(m_(j+1), m_j - 1) (dense order m_j from dense order q = ceil(m_j/2) - 1 with K' = m_j - 1, recursively), so
K_j < n 2^(-j) and q_j = m_(j+1) < n 2^(-j-1). With r_i < (2i)^(1/2) + 1/2, 2n <= p-1 and 2e <= p-2 (check A,
Section 3) [P]:
- **depth <= D_layer <= p + sum_j (r_(K_j) - 1) + r_e < p + (2n)^(1/2)/(1 - 2^(-1/2)) + (2e)^(1/2) + 1/2
  < p + 4.42 p^(1/2) + 1/2**;
- width: every step of the layer schedule other than an evaluation block holds at most max(r_K, r_e) + 1 <=
  ceil(p^(1/2)) + 2 =: W stages (a layer has at most r_K < (p-1)^(1/2) + 1/2 stages, plus at most one free stage);
  the wide steps of the layer schedule (A-C3: steps, not levels) are the evaluation blocks (q_j + 1 stages per
  generation, n stages at the endpoint), whose stages do not depend on each other;
- spreading a block of m stages over ceil(m/W) consecutive steps delays everything after it by ceil(m/W) - 1 steps;
  the blocks cost sum (ceil(m/W) - 1) <= sum (m-1)/W < 2n/W < p/(p^(1/2) + 2) < p^(1/2) extra steps;
- so the spread schedule has **D_spread < p + 5.42 p^(1/2) + 1/2 <= p + 5.5 p^(1/2) steps for p >= 35**, and for
  4 <= p <= 3000 the exact counts give D_layer <= p + 4.5 p^(1/2) and D_spread <= p + 5.5 p^(1/2) as well (largest
  ratios (D - p)/p^(1/2) 4.06 and 4.96) [X, check A, `bounds.py`, `logs/bounds_3000.log`]. The top-down ratios approach
  4.41 and 5.41 slowly (4.37 and 5.34 at p = 262867).

Hence

**P(p, D) <= ceil(p^(1/2)) + 2 <= p^(1/2) + 3 for every D >= p + 5.5 p^(1/2) and every p >= 4, for classical order p**
[P, resting on PROOF.md (checked, FINDINGS 55) for the order and on the corrected support statement of 3.2; checked
by A].

With the counting bound P(p, D) >= (S_lb(p) - 1)/(D - 1), which is >= c' p^(1/2) for some c' > 0 and all D <= C p (C any fixed constant)
(about 0.236 p^(1/2) at D = p + O(p^(1/2))), this gives **P(p, p + c p^(1/2)) = Theta(p^(1/2)) for every fixed
c >= 5.5, for classical order** [P] (A-C3; for c < 5.5 only the lower bound is shown), the classical-order counterpart of FINDINGS 197
(P_lin(p, p + 4p^(1/2) + 4) <= p^(1/2) + 1 for linear problems). Before, for classical order at depth p + O(p^(1/2))
only GBS-type widths of about p/4 were known. [H] I have not seen this statement in the literature read by the
project (`../LITERATURE.md`, `../LITERATURE3.md`).

### 3.4 Data [M]

`table_asym.md` (generated by `asym.py` from `scan/*.jsonl`: 3-9 configurations per order, built modulo P, every one
of classical order exactly p by the series test). Columns: least depth d over the configurations built; the
effective stage count of that configuration; the least width at D = p + c sqrt(p) (c = 2..5, rounded), with the GBS
family's width and the counting lower bound at that D in parentheses.

| p | least depth d (d - p, (d-p)/sqrt p) | s_eff there | W at D = p + 2 sqrt p (D; GBS; LB) | W at D = p + 3 sqrt p (D; GBS; LB) | W at D = p + 4 sqrt p (D; GBS; LB) | W at D = p + 5 sqrt p (D; GBS; LB) | sqrt p |
|---|---|---|---|---|---|---|---|
| 10 | 11 (1, 0.32) | 22 | 2 (16; 2; 1) | 2 (19; 2; 1) | 1 (23; 2; 1) | 1 (26; 1; 1) | 3.2 |
| 11 | 12 (1, 0.30) | 27 | 2 (18; 2; 1) | 2 (21; 2; 1) | 2 (24; 2; 1) | 1 (28; 2; 1) | 3.3 |
| 12 | 13 (1, 0.29) | 34 | 2 (19; 2; 1) | 2 (22; 2; 1) | 2 (26; 2; 1) | 2 (29; 2; 1) | 3.5 |
| 13 | 14 (1, 0.28) | 37 | 3 (20; 3; 2) | 2 (24; 2; 1) | 2 (27; 2; 1) | 2 (31; 2; 1) | 3.6 |
| 14 | 16 (2, 0.53) | 40 | 3 (21; 3; 2) | 2 (25; 3; 1) | 2 (29; 2; 1) | 2 (33; 2; 1) | 3.7 |
| 15 | 17 (2, 0.52) | 50 | 3 (23; 3; 2) | 2 (27; 3; 1) | 2 (30; 2; 1) | 2 (34; 2; 1) | 3.9 |
| 16 | 19 (3, 0.75) | 52 | 3 (24; 3; 2) | 3 (28; 3; 2) | 2 (32; 3; 1) | 2 (36; 2; 1) | 4.0 |
| 17 | 20 (3, 0.73) | 60 | 3 (25; 3; 2) | 3 (29; 3; 2) | 3 (33; 3; 1) | 2 (38; 2; 1) | 4.1 |
| 18 | 21 (3, 0.71) | 64 | 4 (26; 4; 2) | 3 (31; 3; 2) | 3 (35; 3; 2) | 2 (39; 3; 1) | 4.2 |
| 19 | 23 (4, 0.92) | 67 | 4 (28; 4; 2) | 3 (32; 3; 2) | 3 (36; 3; 2) | 2 (41; 3; 1) | 4.4 |
| 20 | 25 (5, 1.12) | 71 | 4 (29; 4; 2) | 3 (33; 4; 2) | 3 (38; 3; 2) | 2 (42; 3; 1) | 4.5 |
| 21 | 27 (6, 1.31) | 77 | 4 (30; 4; 2) | 3 (35; 4; 2) | 3 (39; 3; 2) | 3 (44; 3; 2) | 4.6 |
| 22 | 28 (6, 1.28) | 81 | 4 (31; 5; 2) | 3 (36; 4; 2) | 3 (41; 4; 2) | 3 (45; 3; 2) | 4.7 |
| 23 | 29 (6, 1.25) | 89 | 4 (33; 5; 2) | 4 (37; 4; 2) | 3 (42; 4; 2) | 3 (47; 3; 2) | 4.8 |
| 24 | 30 (6, 1.22) | 98 | 4 (34; 5; 2) | 4 (39; 4; 2) | 3 (44; 4; 2) | 3 (48; 4; 2) | 4.9 |
| 25 | 31 (6, 1.20) | 105 | 5 (35; 5; 2) | 4 (40; 4; 2) | 3 (45; 4; 2) | 3 (50; 4; 2) | 5.0 |
| 26 | 33 (7, 1.37) | 110 | 5 (36; 5; 2) | 4 (41; 5; 2) | 3 (46; 4; 2) | 3 (51; 4; 2) | 5.1 |
| 27 | 34 (7, 1.35) | 117 | 6 (37; 6; 2) | 4 (43; 5; 2) | 4 (48; 4; 2) | 3 (53; 4; 2) | 5.2 |
| 28 | 36 (8, 1.51) | 122 | 6 (39; 6; 2) | 4 (44; 5; 2) | 4 (49; 5; 2) | 3 (54; 4; 2) | 5.3 |
| 29 | 37 (8, 1.49) | 131 | 5 (40; 6; 2) | 4 (45; 5; 2) | 4 (51; 5; 2) | 3 (56; 4; 2) | 5.4 |
| 30 | 38 (8, 1.46) | 136 | 5 (41; 6; 2) | 4 (46; 5; 2) | 4 (52; 5; 2) | 4 (57; 5; 2) | 5.5 |
| 31 | 39 (8, 1.44) | 152 | 7 (42; 6; 2) | 5 (48; 6; 2) | 4 (53; 5; 2) | 4 (59; 5; 2) | 5.6 |
| 32 | 41 (9, 1.59) | 149 | 7 (43; 7; 2) | 5 (49; 6; 2) | 4 (55; 5; 2) | 4 (60; 5; 2) | 5.7 |
| 33 | 42 (9, 1.57) | 160 | 8 (44; 7; 2) | 5 (50; 6; 2) | 4 (56; 5; 2) | 4 (62; 5; 2) | 5.7 |
| 34 | 43 (9, 1.54) | 167 | 7 (46; 7; 2) | 5 (51; 6; 2) | 5 (57; 6; 2) | 4 (63; 5; 2) | 5.8 |
| 35 | 44 (9, 1.52) | 178 | 7 (47; 7; 2) | 5 (53; 6; 2) | 4 (59; 6; 2) | 4 (65; 5; 2) | 5.9 |
| 36 | 45 (9, 1.50) | 184 | 7 (48; 7; 2) | 5 (54; 7; 2) | 5 (60; 6; 2) | 4 (66; 5; 2) | 6.0 |
| 37 | 48 (11, 1.81) | 190 | 10 (49; 8; 2) | 5 (55; 7; 2) | 5 (61; 6; 2) | 4 (67; 6; 2) | 6.1 |
| 38 | 50 (12, 1.95) | 200 | 18 (50; 8; 2) | 6 (56; 7; 2) | 5 (63; 6; 2) | 4 (69; 6; 2) | 6.2 |
| 39 | 51 (12, 1.92) | 208 | 22 (51; 8; 3) | 6 (58; 7; 2) | 5 (64; 7; 2) | 4 (70; 6; 2) | 6.2 |
| 40 | 52 (12, 1.90) | 211 | 10 (53; 8; 3) | 5 (59; 7; 2) | 5 (65; 7; 2) | 4 (72; 6; 2) | 6.3 |
| 44 | 57 (13, 1.96) | 241 | 21 (57; 9; 3) | 6 (64; 8; 2) | 5 (71; 7; 2) | 5 (77; 7; 2) | 6.6 |
| 48 | 61 (13, 1.88) | 280 | 12 (62; 10; 3) | 6 (69; 9; 2) | 6 (76; 8; 2) | 5 (83; 8; 2) | 6.9 |
| 52 | 67 (15, 2.08) | 313 | - (66; 11; 3) | 6 (74; 10; 3) | 6 (81; 9; 2) | 5 (88; 8; 2) | 7.2 |
| 56 | 71 (15, 2.00) | 350 | 27 (71; 12; 3) | 7 (78; 11; 3) | 6 (86; 10; 2) | 6 (93; 9; 2) | 7.5 |
| 60 | 76 (16, 2.07) | 392 | - (75; 13; 3) | 7 (83; 11; 3) | 7 (91; 10; 2) | 6 (99; 10; 2) | 7.7 |
| 64 | 83 (19, 2.38) | 429 | - (80; 13; 3) | 8 (88; 12; 3) | 7 (96; 11; 3) | 6 (104; 10; 2) | 8.0 |
| 72 | 92 (20, 2.36) | 505 | - (89; 15; 3) | 9 (97; 14; 3) | 7 (106; 13; 3) | 7 (114; 12; 2) | 8.5 |
| 80 | 102 (22, 2.46) | 595 | - (98; 17; 3) | 10 (107; 16; 3) | 8 (116; 14; 3) | 7 (125; 13; 3) | 8.9 |
| 90 | 114 (24, 2.53) | 701 | - (109; 19; 3) | 11 (118; 18; 3) | 9 (128; 16; 3) | 8 (137; 15; 3) | 9.5 |
| 100 | 126 (26, 2.60) | 823 | - (120; 22; 3) | 13 (130; 20; 3) | 9 (140; 18; 3) | 8 (150; 17; 3) | 10.0 |

Reading [M for the numbers, H for the trend]:
- **Depth:** d - p = 1 at p = 10..13, 6 at p = 21..25, 8-9 at p = 28..36, 15 at p = 52, 56, 22 at p = 80, i.e. about
  1.2 sqrt(p) at p = 20-30 and 2-2.6 sqrt(p) at p = 50-100 (26 at p = 100; the bound 4.42 sqrt(p) + 1/2 of 3.3 is not reached; check A found observed depth <= D_layer for
  the same generation list in all 337 plain-pipeline scan builds [M]).
- **Width:** at D = p + 4 sqrt(p) the width is 0.75-0.95 sqrt(p) (5 at p = 40, 7 at p = 72, 8 at p = 80), against
  GBS 7, 13, 14 and the lower bound 2-3. At D = p + 5 sqrt(p): 7 at p = 80, 8 at p = 100 (GBS 13, 17; lower bound 3).
- **Stages:** 136 at order 30, 211 at 40, 350 at 56, 595 at 80, 823 at 100 (the records: 100 at order 30; the
  stage-optimized builds of `../../nonlinear/build`: 111 at 30, 180 at 40, 769 at 100; GBS: 226, 401, 785, 1601, 2501).
- Below p = 20 the plain pipeline gives nothing new: GBS (and the records from D = 1.3p on) are as good or better. The
  fewest-layer version (3.5, 3.6) does.

### 3.5 Fewer levels per generation: fewest-layer sequences [M]

The plain pipeline spends r_K - 1 levels per generation beyond the K - q levels that the orders need, and r_e - 1 in
the linear part. `layersearch.py` searches the game of `../../nonlinear/build/game.py` (random instance modulo P;
layer moves (o1, tau, w) of the kinds that need no rows of the same layer for g, so that one layer is one level) for
the fewest layers with at most W stages per layer, breadth first with a beam of 30 states. Examples [M, game model]:
generation (q, K) = (6, 13): 11 layers for W = 4, 5, 6 (= plain pipeline), 10 for W = 7, 9 for W = 9; linear part
of order e = 14: **14 layers for W = 5 against 18 for the plain pipeline** (69 stages instead of about 57).
`pipe.py` with `LAYER['W'] = W` builds methods from these sequences (the evaluation pools and the endpoint are
unchanged). First build: **order 30 (n = 14, generations (1,1), (2,5), (6,13), W = 5): depth 34 instead of 38, 144
effective stages, order exactly 30 by the series test [M]; W(D) = 6, 5, 5, 4 at D = 36, 38, 40, 45** (GBS: 7, 7, 6,
6; counting bound 3, 2, 2, 2). The scan over p and W is `scan_lw.py` (results in 3.6).

### 3.6 Results of the fewest-layer builds [M; X where stated]

`scan_lw.py` (cores 14-17, 19; `scan/lw_c*.jsonl`; summary `python3 lwshow.py`): orders 12-34, 36, 38, 40 with
W = 3, 4, 5, 6, 8 (order 33 only up to W = 6), order 30 also with W = 10, 12 and order 40 with W = 10; two or three
generation lists each. The runs for orders 44-60 with W up to 12 were stopped at hand-back without results. Every
build passes the series test (classical order exactly p) [M].

**Depth p is reached** (least depth over the builds; effective stages = after removing dead stages):

| p | least depth | effective stages | layer width W | n | generations | W at that depth (GBS family) | stages of GBS/oddGBS at depth p |
|---|---|---|---|---|---|---|---|
| 12 | 12 | 32 | 4 | 5 | (1,1) (2,4) | 5 (4) | 37 |
| 13 | 13 | 37 | 3 | 6 | (1,1) (2,2) (3,3) (4,5) | 6 (4) | 43 |
| 14 | 14 | 41 | 3 | 6 | (1,1) (2,2) (3,3) (4,5) | 6 (4) | 50 |
| 15 | 15 | 51 | 5 | 7 | (1,1) (2,5) (6,6) | 7 (4) | 57 |
| 16 | 16 | 57 | 5 | 7 | (1,1) (2,5) (6,6) | 7 (5) | 65 |
| 17 | 17 | 65 | 5 | 8 | (1,1) (2,5) (6,7) | 8 (5) | 73 |
| 18 | 18 | 71 | 5 | 8 | (1,1) (2,5) (6,7) | 8 (5) | 82 |
| 19 | 19 | 83 | 8 | 9 | (1,1) (2,2) (3,3) (4,8) | 9 (5) | 91 |
| 20 | 20 | 92 | 8 | 9 | (1,1) (2,2) (3,3) (4,8) | 9 (6) | 101 |
| 21 | 22 | 94 | 6 | 10 | (1,1) (2,2) (3,3) (4,9) | 10 (6) | 111 |
| 22 | 23 | 101 | 6 | 10 | (1,1) (2,2) (3,3) (4,9) | 10 (6) | 122 |
| 23 | 24 | 117 | 8 | 11 | (1,1) (2,2) (3,3) (4,4) (5,10) | 11 (6) | 133 |
| 24 | 25 | 126 | 8 | 11 | (1,1) (2,2) (3,3) (4,4) (5,10) | 11 (6) | 145 |
| 25 | 26 | 137 | 8 | 12 | (1,1) (2,5) (6,11) | 12 (7) | 157 |
| 26 | 27 | 146 | 8 | 12 | (1,1) (2,5) (6,11) | 12 (7) | 170 |
| 27 | 29 | 155 | 8 | 13 | (1,1) (2,5) (6,12) | 13 (7) | 183 |
| 28 | 30 | 164 | 8 | 13 | (1,1) (2,5) (6,12) | 13 (7) | 197 |
| 29 | 31 | 177 | 8 | 14 | (1,1) (2,2) (3,3) (4,5) (6,13) | 14 (7) | 211 |
| 30 | 31 | 197 | 10 | 14 | (1,1) (2,2) (3,3) (4,5) (6,13) | 14 (8) | 226 |
| 31 | 33 | 201 | 8 | 15 | (1,1) (2,5) (6,13) (14,14) | 15 (8) | 241 |
| 32 | 34 | 210 | 8 | 15 | (1,1) (2,5) (6,13) (14,14) | 15 (8) | 257 |
| 33 | 37 | 181 | 5 | 16 | (1,1) (2,5) (6,13) (14,15) | 16 (8) | 273 |
| 34 | 36 | 235 | 8 | 16 | (1,1) (2,5) (6,13) (14,15) | 16 (9) | 290 |
| 36 | 39 | 259 | 8 | 17 | (1,1) (2,5) (6,13) (14,16) | 17 (9) | 325 |
| 38 | 44 | 226 | 6 | 21 | (1,1) (2,2) (3,3) (4,9) (10,20) | 21 (9) | 362 |
| 40 | 44 | 327 | 10 | 19 | (1,1) (2,2) (3,3) (4,8) (9,18) | 19 (10) | 401 |

So with layer width 3-8 the construction reaches the least possible depth p for every p from 12 to 20, with fewer
stages than the extrapolation methods of depth p (GBS(2..p) or oddGBS(1..p): 37, 43, 50, 57, 65, 73, 82, 91, 101
stages at p = 12..20). **New upper bounds on S_dep(p)** (least number of stages at depth p): **32, 37, 41, 51, 57, 65,
71, 83, 92 at p = 12, ..., 20** (before: the extrapolation counts just listed, FINDINGS 204, 207): [X] for p = 12..17
and 20 (71, 83 at p = 18, 19: [X] for depth and stages, [M] for the order), from the exact rational tableaux of
Section 5.1 (checks B and zhang_review_b; the builds of this table are [M]). The width at depth p is larger than that of GBS (5 against 4 at p = 12, 9
against 5 at p = 19): the stages form a "diamond" profile, e.g. 1, 1, 2, 3, ..., 8, 9, 8, ..., 3, 2, 1, 1 at p = 19
(the peak is the level of the n = 9 evaluations of the endpoint; the dense part rises one stage per level, the
reflected linear part falls one per level), so about p^2/4 stages and width about p/2 at depth p, while the
independent chains of GBS can be folded onto p/4 processors. For larger p the least depth found is p + 1 at
p = 21..26 and 30 (W = 6-10), p + 2 at p = 27..29, 31, 32, 34, p + 3 at 36, p + 4 at 33 (W <= 6 only) and 40
(W = 10), p + 6 at 38 (W <= 8). Larger W was explored only at p = 30 (10, 12) and 40 (10): the layer search is slow for
W >= 10 and K >= 15.

Trade-off within one order (examples, W(D) = least width of the method at D steps, GBS family in parentheses):
- p = 16: D=16: 7 (5), D=17: 6 (4), D=18: 4 (4), D=19: 4 (4), D=20: 4 (4), D=21: 3 (4), D=22: 3 (4), D=23: 3 (3), D=24: 3 (3), D=25: 3 (3), D=26: 3 (3), D=27: 3 (3), D=28: 2 (3), D=31: 2 (3); counting bound 2 at D = p.
- p = 20: D=20: 9 (6), D=21: 8 (5), D=22: 5 (5), D=23: 5 (5), D=24: 4 (5), D=25: 4 (5), D=26: 4 (4), D=27: 3 (4), D=28: 3 (4), D=29: 3 (4), D=30: 3 (4), D=31: 3 (4), D=32: 3 (4), D=33: 3 (4); counting bound 3 at D = p.
- p = 24: D=25: 11 (6), D=26: 7 (6), D=27: 6 (6), D=28: 5 (6), D=29: 5 (6), D=30: 5 (5), D=31: 4 (5), D=32: 4 (5), D=33: 4 (5), D=34: 4 (5), D=35: 4 (5), D=36: 3 (5), D=37: 3 (4), D=38: 3 (4); counting bound 3 at D = p.
- p = 30: D=31: 14 (8), D=32: 10 (8), D=33: 8 (8), D=34: 8 (7), D=35: 7 (7), D=36: 6 (7), D=37: 5 (7), D=38: 5 (7), D=39: 5 (6), D=40: 5 (6), D=41: 4 (6), D=42: 4 (6), D=43: 4 (6), D=44: 4 (6); counting bound 3 at D = p.

## 4. Pareto table

Best known width at D = p + Delta, with its source, and the counting lower bound: entry "W src / LB". Sources: G =
GBS family (GBS(2..p') or oddGBS(1..p'), p' >= p, formula of `../extrap_picard/NOTES.md` [P]); S = a stored
method (survey, exact schedule computation [X for the graph part]; the orders of stored methods are as recorded in
FINDINGS); T = pipeline construction of Section 3 ([M]: statements about the author's builds over F_P, not about
rational methods, A-C4); "*" = T strictly better than G and S. Widths are monotone in D (a schedule in D steps is one
in D+1 steps). Generated by `pareto.py` (`table_pareto.md`). Check A recomputed all 420 LB and G entries [X] and
spot-checked 12 cells (agree). The starred entry (p, D) = (14, 16), width 3, comes from a fewest-layer build with
40 stages and depth 15 [M], not from the exact method `s41_p14_d14_pipe_exact.txt`, whose W(16) is 4 and W(17) is 3
[X, A and B] (A-C4).

| p | S_lb | D=p+0 | D=p+2 | D=p+4 | D=p+6 | D=p+8 | D=p+10 | D=p+15 | D=p+20 | D=p+30 | D=p+40 |
|---|---|---|---|---|---|---|---|---|---|---|---|
| 9 | 13 | 3 GS / 2 | 2 GS / 2 | 1 S / 1 | 1 S / 1 | 1 S / 1 | 1 S / 1 | 1 GST / 1 | 1 GST / 1 | 1 GST / 1 | 1 GST / 1 |
| 10 | 15 | 3 GS / 2 | 3 GST / 2 | 2 GS / 2 | 1 S / 1 | 1 S / 1 | 1 S / 1 | 1 ST / 1 | 1 GST / 1 | 1 GST / 1 | 1 GST / 1 |
| 11 | 17 | 3 GS / 2 | 3 GS / 2 | 3 GST / 2 | 1 S / 1 | 1 S / 1 | 1 S / 1 | 1 S / 1 | 1 GST / 1 | 1 GST / 1 | 1 GST / 1 |
| 12 | 19 | 4 G / 2 | 3 GT / 2 | 2 S / 2 | 2 ST / 2 | 1 S / 1 | 1 S / 1 | 1 S / 1 | 1 ST / 1 | 1 GST / 1 | 1 GST / 1 |
| 13 | 22 | 4 GS / 2 | 3 GST / 2 | 3 GST / 2 | 2 S / 2 | 2 ST / 2 | 1 S / 1 | 1 S / 1 | 1 S / 1 | 1 GST / 1 | 1 GST / 1 |
| 14 | 24 | 4 G / 2 | 3* T / 2 | 3 GT / 2 | 2 S / 2 | 2 ST / 2 | 2 ST / 1 | 1 S / 1 | 1 S / 1 | 1 ST / 1 | 1 GST / 1 |
| 15 | 27 | 4 GS / 2 | 4 GST / 2 | 3* T / 2 | 2 S / 2 | 2 S / 2 | 2 S / 2 | 1 S / 1 | 1 S / 1 | 1 ST / 1 | 1 ST / 1 |
| 16 | 30 | 5 G / 2 | 4 GT / 2 | 4 GT / 2 | 3* T / 2 | 3 GST / 2 | 2 S / 2 | 1 S / 1 | 1 S / 1 | 1 S / 1 | 1 ST / 1 |
| 17 | 33 | 5 G / 2 | 4 G / 2 | 4 GT / 2 | 3* T / 2 | 3 GT / 2 | 3 GST / 2 | 2 ST / 2 | 1 S / 1 | 1 S / 1 | 1 ST / 1 |
| 18 | 36 | 5 G / 3 | 5 G / 2 | 4 GT / 2 | 4 GT / 2 | 3* T / 2 | 3 GST / 2 | 2 S / 2 | 2 ST / 1 | 1 S / 1 | 1 S / 1 |
| 19 | 39 | 5 G / 3 | 5 GT / 2 | 4* T / 2 | 4 GT / 2 | 3* T / 2 | 3 ST / 2 | 2 S / 2 | 2 ST / 1 | 1 S / 1 | 1 S / 1 |
| 20 | 42 | 6 G / 3 | 5 GT / 2 | 4* T / 2 | 4 GT / 2 | 3* T / 2 | 3* T / 2 | 3 GT / 2 | 2 ST / 2 | 1 S / 1 | 1 S / 1 |
| 21 | 46 | 6 G / 3 | 5 G / 3 | 5 GT / 2 | 4* T / 2 | 3* T / 2 | 3* T / 2 | 3* T / 2 | 3 GST / 2 | 2 ST / 1 | 1 S / 1 |
| 22 | 48 | 6 G / 3 | 6 GT / 3 | 5 GT / 2 | 4* T / 2 | 4* T / 2 | 3* T / 2 | 3* T / 2 | 3 GST / 2 | 2 ST / 1 | 1 S / 1 |
| 23 | 51 | 6 G / 3 | 6 G / 3 | 5* T / 2 | 4* T / 2 | 4* T / 2 | 4* T / 2 | 3* T / 2 | 3* T / 2 | 2 ST / 1 | 2 ST / 1 |
| 24 | 54 | 7 G / 3 | 6 G / 3 | 5* T / 2 | 5 GT / 2 | 4* T / 2 | 4* T / 2 | 3* T / 2 | 3* T / 2 | 2 ST / 1 | 2 ST / 1 |
| 25 | 58 | 7 G / 3 | 6 G / 3 | 6 GT / 3 | 5* T / 2 | 5 GT / 2 | 4* T / 2 | 3* T / 2 | 3* T / 2 | 2 S / 2 | 2 ST / 1 |
| 26 | 60 | 7 G / 3 | 7 G / 3 | 6 GT / 3 | 5* T / 2 | 5* T / 2 | 4* T / 2 | 3* T / 2 | 3* T / 2 | 3 ST / 2 | 2 ST / 1 |
| 27 | 63 | 7 G / 3 | 7 G / 3 | 7 GT / 3 | 6 GT / 2 | 5* T / 2 | 4* T / 2 | 4* T / 2 | 3* T / 2 | 3* T / 2 | 2 ST / 1 |
| 28 | 66 | 8 G / 3 | 7 G / 3 | 7 GT / 3 | 6 GT / 2 | 5* T / 2 | 4* T / 2 | 4* T / 2 | 3* T / 2 | 3* T / 2 | 2 ST / 1 |
| 29 | 70 | 8 G / 3 | 7 G / 3 | 7 G / 3 | 6* T / 3 | 5* T / 2 | 4* T / 2 | 4* T / 2 | 3* T / 2 | 3* T / 2 | 2* T / 2 |
| 30 | 72 | 8 G / 3 | 8 G / 3 | 7 G / 3 | 6* T / 3 | 5* T / 2 | 5* T / 2 | 4* T / 2 | 3* T / 2 | 3* T / 2 | 2* T / 2 |
| 31 | 75 | 8 G / 3 | 8 G / 3 | 8 GT / 3 | 7 G / 3 | 5* T / 2 | 5* T / 2 | 4* T / 2 | 4* T / 2 | 3* T / 2 | 3* T / 2 |
| 32 | 78 | 9 G / 3 | 8 G / 3 | 8 GT / 3 | 7 G / 3 | 5* T / 2 | 5* T / 2 | 4* T / 2 | 4* T / 2 | 3* T / 2 | 3* T / 2 |
| 33 | 82 | 9 G / 3 | 8 G / 3 | 8 G / 3 | 8 GT / 3 | 6* T / 3 | 5* T / 2 | 4* T / 2 | 4* T / 2 | 3* T / 2 | 3* T / 2 |
| 34 | 85 | 9 G / 3 | 9 G / 3 | 8 G / 3 | 8 GT / 3 | 6* T / 3 | 5* T / 2 | 4* T / 2 | 4* T / 2 | 3* T / 2 | 3* T / 2 |
| 35 | 89 | 9 G / 3 | 9 G / 3 | 9 G / 3 | 8 G / 3 | 8 GT / 3 | 7 GT / 2 | 5* T / 2 | 4* T / 2 | 4* T / 2 | 3* T / 2 |
| 36 | 92 | 10 G / 3 | 9 G / 3 | 9 G / 3 | 8 G / 3 | 8 GT / 3 | 5* T / 3 | 5* T / 2 | 4* T / 2 | 4* T / 2 | 3* T / 2 |
| 37 | 96 | 10 G / 3 | 9 G / 3 | 9 G / 3 | 9 G / 3 | 8 G / 3 | 7* T / 3 | 5* T / 2 | 5* T / 2 | 4* T / 2 | 3* T / 2 |
| 38 | 99 | 10 G / 3 | 10 G / 3 | 9 G / 3 | 9 G / 3 | 9 G / 3 | 6* T / 3 | 5* T / 2 | 5* T / 2 | 4* T / 2 | 3* T / 2 |
| 39 | 103 | 10 G / 3 | 10 G / 3 | 10 G / 3 | 9 G / 3 | 9 G / 3 | 8 GT / 3 | 5* T / 2 | 5* T / 2 | 4* T / 2 | 4* T / 2 |
| 40 | 106 | 11 G / 3 | 10 G / 3 | 10 G / 3 | 9 G / 3 | 9 GT / 3 | 7* T / 3 | 5* T / 2 | 5* T / 2 | 4* T / 2 | 4* T / 2 |
| 44 | 120 | 12 G / 3 | 11 G / 3 | 11 G / 3 | 10 G / 3 | 10 G / 3 | 10 G / 3 | 9 G / 3 | 6* T / 2 | 5* T / 2 | 4* T / 2 |
| 48 | 136 | 13 G / 3 | 12 G / 3 | 12 G / 3 | 11 G / 3 | 11 G / 3 | 11 G / 3 | 10 G / 3 | 6* T / 3 | 5* T / 2 | 5* T / 2 |
| 52 | 150 | 14 G / 3 | 13 G / 3 | 13 G / 3 | 12 G / 3 | 12 G / 3 | 12 G / 3 | 11 G / 3 | 7* T / 3 | 6* T / 2 | 5* T / 2 |
| 56 | 164 | 15 G / 3 | 14 G / 3 | 14 G / 3 | 13 G / 3 | 13 G / 3 | 13 G / 3 | 12 G / 3 | 7* T / 3 | 6* T / 2 | 6* T / 2 |
| 60 | 178 | 16 G / 3 | 15 G / 3 | 15 G / 3 | 14 G / 3 | 14 G / 3 | 14 G / 3 | 13 G / 3 | 9* T / 3 | 7* T / 2 | 6* T / 2 |
| 64 | 193 | 17 G / 4 | 16 G / 3 | 16 G / 3 | 15 G / 3 | 15 G / 3 | 15 G / 3 | 14 G / 3 | 13 G / 3 | 7* T / 3 | 6* T / 2 |
| 72 | 225 | 19 G / 4 | 18 G / 4 | 18 G / 3 | 17 G / 3 | 17 G / 3 | 16 G / 3 | 16 G / 3 | 15 G / 3 | 8* T / 3 | 7* T / 3 |
| 80 | 259 | 21 G / 4 | 20 G / 4 | 20 G / 4 | 19 G / 4 | 19 G / 3 | 18 G / 3 | 18 G / 3 | 17 G / 3 | 9* T / 3 | 8* T / 3 |
| 90 | 305 | 23 G / 4 | 23 G / 4 | 22 G / 4 | 22 G / 4 | 21 G / 4 | 21 G / 4 | 20 G / 3 | 19 G / 3 | 10* T / 3 | 8* T / 3 |
| 100 | 351 | 26 G / 4 | 25 G / 4 | 25 G / 4 | 24 G / 4 | 24 G / 4 | 23 G / 4 | 22 G / 4 | 22 G / 3 | 13* T / 3 | 9* T / 3 |

**Distance from the lower bounds** [from the table]:
- **At D = p** (least depth): only GBS-type methods (and the numerical depth-p methods of `../methods/` at p <= 9)
  exist; width about p/4 (3 at p = 9..11, 5 at p = 16, 8 at p = 30, 11 at p = 40), against the counting bound 2-3
  for 5 <= p <= 63. The ratio grows linearly in p. Nothing found here changes this.
- **At D = p + 2..10**, for 12 <= p <= 40: the GBS family needs about p/4 - 1 processors, the counting bound is 2-3.
  The fewest-layer pipeline methods beat the GBS family by one processor from p = 14 on (order 14 at depth 16 on 3
  (40-stage build [M], A-C4), order 19 at depth 23 on 4, order 23 at depth 27 on 5; GBS 4, 5, 6) and by two from about p = 30 (order 32 at depth
  40 on 5, GBS 7); still 1.5-2.5 times the counting bound.
- **At D = p + 15..40**, from p = 21 on: the pipeline methods are best everywhere in the table (3-9 processors for
  p = 21..60; 13 and 9 at p = 100 with D = p + 30, p + 40), within a factor 1.5-4 of the counting bound; the GBS family
  needs 1.3-2.5 times as many processors.
- **At D around 1.3p-2.5p:** the record (fewest-stage) methods need 2 processors, which is optimal there (counting
  bound 2) (Section 2.1).

## 5. New methods

### 5.1 Exact methods (pipeline construction; orders 10-20) [X / M / N, see the text]

All with exact rational coefficients (built by `exact.py` with the precomputed layer sequences in `seqs/`, parameters
rationals with denominators <= 100, Mersenne prime 2^9689 - 1, rational reconstruction), dead stages removed by
`prune.py` (an equivalent tableau). "Depth" from the exact nonzero pattern [X]. Order checks: (Q) every rooted tree
through order p holds exactly over Q and a tree of order p+1 fails (`../../nonlinear/build/verify_file.py`, with a
perturbed entry detected) [X]; (M) power-series test of the exact tableau modulo three primes (2147483579, 2147483563,
2147483549; `check_exact.py`, `logs/check_exact_series.log`; a perturbed tableau fails) [M]; (N) the two 100-digit
testers of `../../checks/tools` (`series_test_own.py`, `forest_random.py`) on a 120-digit decimal rounding, defects
through order p below 1e-50, order p+1 violated (`logs/testers/`) [N]. Checks done: p = 10, 12 (both), 13, 14: (Q)
and (M); p = 15: (Q), (M), (N) (`logs/verifyQ_s51_p15_d15.log`, 327 s); p = 16: (M), (N) (the check over Q was still running at hand-back, workstation folder `rk_par_ho/exact`, log
`verifyQ_s57_p16_d16.log`); p = 17..20: (M) and (N). The two methods of depth p + 1 and p + 2
(`s23_p10_d11`, `s30_p12_d14`) are plain pipelines; the others use the fewest-layer sequences.

*Independent checks (B; zhang_review_b).* Check B (own code) verified all 11 files: (CRT) **every rooted tree through
order p holds exactly over Q for p = 10, 12 (both), 13, 14, 15, 16, 17** [X], by evaluation modulo enough primes
(below 2^26) that their product exceeds a proved bound on the numerator of gamma(t) Phi(t) - 1 (check B, Section 2;
for p = 16 and 17 this upgrades (M)+(N) to [X]); for p = 18, 19, 20 every rooted tree through order p holds modulo 5,
4 and 3 primes [M]; in all 11 files the bushy tree of order p+1 fails exactly over Q [X]. For p = 20
(`s92_p20_d20`) a second program, the span-closure verifier of `../../checks/zhang_review_b/` (`code/spancheck.py`,
CHECK.md there, correction 3), finds **every rooted tree through order 20 holds exactly over Q and the first failure
is at order 21** [X, one program with positive and negative controls]. So the order is [X] for p = 10..17 and 20 and
[M] for p = 18, 19. Check B also recomputed stage count, depth, and the 55 values W(D) and 55 GBS-family values of the
table below (all agree, each W with an explicit schedule and a proof of optimality) [X], found no dead stages, zero
rows, equal rows or Dahlquist-Jeltsch reductions, and confirmed that the copies in `search/solutions/` are
byte-for-byte identical.

| file (`methods/`) | order p | stages | depth | W(D) (GBS family) for D = depth, ..., depth+4 | counting bound at D = depth | max abs a, b |
|---|---|---|---|---|---|---|
| `s23_p10_d11_pipe_exact.txt` | 10 | 23 | 11 | 5 (3), 3 (3), 3 (3), 3 (2), 2 (2) | 2 | 1.1e+05, 2.4e+09 |
| `s32_p12_d12_pipe_exact.txt` | 12 | 32 | 12 | 5 (4), 4 (3), 3 (3), 3 (3), 3 (3) | 2 | 4.0e+07, 1.6e+06 |
| `s30_p12_d14_pipe_exact.txt` | 12 | 30 | 14 | 5 (3), 4 (3), 3 (3), 3 (3), 3 (3) | 2 | 2.8e+04, 3.8e+13 |
| `s37_p13_d13_pipe_exact.txt` | 13 | 37 | 13 | 6 (4), 5 (4), 4 (3), 3 (3), 3 (3) | 2 | 1.6e+06, 7.2e+07 |
| `s41_p14_d14_pipe_exact.txt` | 14 | 41 | 14 | 6 (4), 5 (4), 4 (4), 3 (4), 3 (3) | 2 | 1.6e+06, 4.4e+09 |
| `s51_p15_d15_pipe_exact.txt` | 15 | 51 | 15 | 7 (4), 6 (4), 5 (4), 4 (4), 4 (4) | 2 | 7.7e+14, 2.2e+11 |
| `s57_p16_d16_pipe_exact.txt` | 16 | 57 | 16 | 7 (5), 6 (4), 5 (4), 4 (4), 4 (4) | 2 | 3.5e+11, 5.6e+09 |
| `s65_p17_d17_pipe_exact.txt` | 17 | 65 | 17 | 8 (5), 7 (5), 6 (4), 5 (4), 4 (4) | 2 | 3.5e+11, 5.7e+09 |
| `s71_p18_d18_pipe_exact.txt` | 18 | 71 | 18 | 8 (5), 7 (5), 6 (5), 5 (5), 5 (4) | 3 | 7.7e+14, 1.2e+17 |
| `s83_p19_d19_pipe_exact.txt` | 19 | 83 | 19 | 9 (5), 8 (5), 7 (5), 6 (5), 5 (5) | 3 | 4.0e+33, 5.4e+10 |
| `s92_p20_d20_pipe_exact.txt` | 20 | 92 | 20 | 9 (6), 8 (5), 7 (5), 6 (5), 5 (5) | 3 | 1.9e+20, 1.4e+14 |

Only `s41_p14_d14` improves on the GBS family in width (3 processors at D = 17, GBS 4); the others are new points in
(order, depth, stages) at depth p: **S_dep(p) <= 32, 37, 41, 51, 57, 65 at p = 12..17 [X], 71, 83 at p = 18, 19 [X, span-closure verifier, 2026-12-12],
92 at p = 20 [X]** (depth and stage count [X] for all; the label is that of the order check: [X] for p <= 17 (B) and
p = 20 (zhang_review_b), [M] for p = 18, 19 (B: all trees modulo 5 and 4 primes)).

All are stored in `methods/` and in `search/solutions/` (names `s{s}_p{p}_parpipe_d{depth}.txt`). The coefficients are
large (|b| up to 1e17 at order 18, |a| up to 4e33 at order 19): these tableaux settle existence and the depth/width/stage counts,
not practical use in double precision (Section 6, item 3).

### 5.2 Numerical searches with prescribed two-wide schedules (idea (d)) [N]

`../psearch.jl` (NonlinearSolve LM with geodesic acceleration, triangular kernel; "nodes" starts) on all-2 profiles,
i.e. 2 processors, where the GBS family needs 3 and the counting bound is 2: order 10 at depth 11 (21 stages): 65
starts, no success (best max residual 1.4e-9 at MaxIters); order 10 at depth 12 (23 stages): 54 starts, none (best
3.1e-10); order 11 at depth 13 (25 stages): 4 starts (60 s each), none; order 12 at depth 15 (29 stages): no start
finished in 10 minutes (stopped). A BigFloat polish (256 bits) of the best order-10 near miss did not finish in 33
minutes and was stopped. **Inconclusive** (FINDINGS 206, 207 show that such near misses are often border points, and
these counts are far too small); the cores were moved to the construction, which gave more.

## 6. Ranked directions

Ranked by expected yield per effort [H, my judgment].

1. **Width at depth p: flatten the diamond.** The fewest-layer methods already have depth p (p <= 20) and fewer
   stages than GBS, but their profile rises linearly, peaks at the evaluation blocks (the pool of the last generation
   and the n evaluations of the endpoint) and falls; GBS packs its chains evenly. If the profile were flat, 57 stages at
   depth 16 would fit 4 processors (GBS: 5). Concrete steps: (a) the reuse of evaluation stages between generations
   and the option I > 0 of Step 5 (both in `../../nonlinear/build`, not used here) remove most of the evaluation
   spike; (b) give the layer search a per-level width budget that includes the pools and the endpoint, and minimize
   the largest level instead of the number of layers; (c) search over the split n and the generation list jointly
   with the layer widths (`depthdp.py` does this only for the plain pipeline). Expected: one processor less than GBS
   at D = p..p+3 for some p in 16-30 (my estimate; nothing measured).
2. **Push the fewest-layer construction to larger p.** Depth p + 1..3 up to p = 30 with W = 8-10; the searches for
   p = 40-60 with W up to 12 were still slow at hand-back. A faster layer search (memoized, or the number of stages
   as a second objective with a larger beam) would show whether depth p + O(1) persists, and at which width. Within the
   family, depth p + O(1) seems to need layers of width about K in the last generation (for (q, K) = (6, 13), 7
   layers need W = 14 [M, game model]), i.e. width about p/4 at the end of the dense part; the evaluation blocks of size about p/2 then
   need p^(1/2) extra steps at width p^(1/2). So I expect depth p + Theta(p^(1/2)) at width Theta(p^(1/2)) in this
   family, with a smaller constant than in 3.3 [H].
3. **Coefficient size.** All exact pipeline methods have very large coefficients (|b| up to 1e17 at order 18, from
   random rational parameters); in double precision they lose most digits. The records have the same problem at high
   order (FINDINGS 128, 162, 170). A version of `pipe.py` over the reals with well-spread nodes, followed by an
   optimization of the free parameters (nodes, functionals) for small coefficients, is needed before any of these
   methods is useful in floating point; GBS-type methods remain the practical choice at D = p.
4. **Prescribed-schedule searches at orders 10-12 with width 2 at depth p+1..p+3** (Section 5.2): the places where
   neither GBS nor the stored methods are known to be optimal and the counting bound is 2. They need extended precision
   near border points (FINDINGS 207) and a positive control; the float64 runs here were too few to say anything. Seeds
   from the fewest-layer methods (projected onto a two-wide schedule) would be a structured start.
5. **Lower bounds at D = p + Delta.** Nothing beyond the counting bound is known; Observation 5 of `../lower/NOTES.md`
   shows that the present tools cannot give more than O(p^(1/2)). At D = p the gap is GBS about p/4 against 2-3; at
   D = p + O(p^(1/2)) it is now a constant factor (2.5-3 at orders 30-100).
6. *(Done by check A: the support statement of 3.2 was corrected (A-C1) and 3.3 now holds with the top-down
   generation list (A-C2).)* Remaining: the exact order over Q of `s71_p18_d18` and `s83_p19_d19` (check B estimates
   about 10 and 35 core-hours for its CRT check; the span-closure verifier of `../../checks/zhang_review_b/` did
   p = 20 in 38 s and would likely be faster [H]).

## 7. Files and reproduction

In this folder (`realization/parallel/high_order/`); nothing outside it was modified (the code of
`../../nonlinear/build` is imported and patched at run time only):
- `sched.py`: reading tableaux, levels, dead stages, W(D) (window lower bound, list scheduling, exact 0/1 program).
  `python3 sched.py FILE --extra 10` prints the depth and W(D) for D = depth..depth+10 with a schedule profile.
- `survey.py` -> `survey.jsonl` (task 1; about 2 minutes on one core); `records.txt` (the README record files);
  `table_records.md` (Section 2.1); `logs/survey.log`.
- `nldepth.py` (least-level rows), `pipe.py` (plain pipelines, generations, endpoint; fewest-layer sequences when
  `LAYER['W']` is set), `depthdp.py` (depth recursion, candidate generation lists), `layersearch.py` (fewest-layer
  search in the game), `scan.py`, `scan_dp.py`, `scan_lw.py` (builds modulo P, order test, W(D)) -> `scan/*.jsonl`;
  `asym.py` -> `table_asym.md`, `pareto.py` -> `table_pareto.md` (`python3 -c "import pareto,glob;
  print(pareto.compact(sorted(glob.glob('scan/*.jsonl'))))"`), `lwtable.py`, `lwshow.py` (Section 3.6).
- `exact.py` (exact rational methods: `NLBITS=9689 python3 exact.py p SEED OUT DEN n gens=... W SEQS.json`),
  `seqs.py` (precomputed layer sequences, `seqs/`), `prune.py` (removes dead stages), `check_exact.py` (series test of
  an exact tableau modulo a prime; decimal export), `methods_table.py`; `methods/` (Section 5);
  `logs/check_exact_series.log`, `logs/testers/`.
Reproduce: a scan row `python3 scan_lw.py OUT.jsonl --p=18 --w=5 --maxn=1` (seconds at p = 18, minutes at p = 30;
workstation for p >= 30); an exact method, e.g. `python3 seqs.py S.json 16 7 "gens=1,1;2,5;6,6" 5` then
`NLBITS=9689 python3 exact.py 16 0 OUT 100 7 "gens=1,1;2,5;6,6" 5 S.json` and `python3 prune.py OUT OUT2` (about 15 s).
Needs numba (the modular code of `../../nonlinear/build`), scipy >= 1.9 (milp), mpmath.
