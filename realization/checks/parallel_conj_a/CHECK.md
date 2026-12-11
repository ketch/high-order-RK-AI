# Check A of `realization/parallel/conjecture/NOTES.md` (methods and the remark on P(9), P(10))

Date: 2026-12-11. Checker A for the realization supervisor. I did not edit the checked file.

**Labels.** [P] proved; [X] exact computation over Q; [N] numerical (high precision, not a proof); [H] heuristic or
interpretation; [Q] quoted (file and location).

**Notation** (as in `../../parallel/NOTES.md`). An explicit tableau (A, b), c = A1, s stages. *Level* of a stage =
length of the longest dependency chain from stage 1 (a_ij != 0 means stage i depends on stage j); *depth* = number of
levels. A *schedule in d steps* puts stage 1 at step 0 and every other stage at a step in 1..d-1 with
step(j) < step(i) whenever a_ij != 0; *widths* = numbers of stages per step; the schedule runs on max(width)
processors. P(p) = least number of processors over explicit methods of classical order p with a schedule in p steps.
*Linear order* p = the caterpillar (word) conditions b w 1 = <Q_w> for words w in A, C of length <= p-1, where
Q_w = w(J, t)1 (J = integration from 0) and <f> = int_0^1 f; equivalently the order conditions of the rooted trees in
which every vertex has at most one non-leaf child. gamma(t) = density of a tree. GBS(n_1, ..., n_r) = explicit
midpoint rule with n_j steps of size 1/n_j, no smoothing step, extrapolated in h^2.

## Verdict

**Holds with corrections.** Both stored methods have the stated properties. The citation for P(10) <= 3 is right.
The remark (3) is right in substance (P(10) >= 3 does not follow from P(9) >= 3 by any known argument), but one
sentence of it is false as written, and its label should be [H], not [P] (Section 3). While checking the remark I
found an exact 25-stage method of classical order 9 and depth 9 on 3 processors (GBS(2,4,6,8,10) with its last stage
removed and the weights solved again). So **P(9) <= 3 [X]**; the record had only [N] (NOTES2). The same construction
gives **P(11) <= 4 [X]** (Section 4).

## 1. `methods/s26_p10_d10_gbs246810_exact.txt` (claimed [X]: classical order exactly 10, 3 processors)

Own code: `check_conj.py` (rooted trees, elementary weights, schedule; Fraction arithmetic), log `check_conj.log`.

- **Tree counts** [X]: my generator gives 1, 1, 2, 4, 9, 20, 48, 115, 286, 719, 1842 trees of orders 1..11 (equal to
  OEIS A000081). So there are **1205 trees of order <= 10**, and 1842 trees of order 11 alone. (The task statement's
  "1,842 trees through order 10" mixes these up; the checked NOTES do not state a tree count.)
- **The tableau is GBS(2,4,6,8,10)** [X]: identical, entry by entry and in the same stage order, to my own
  construction (midpoint chains built from the recursion y_(m+1) = y_(m-1) + 2h f(y_m), y_1 = y_0 + h f(y_0); the
  extrapolation weights come from an exact solve of sum_j g_j = 1, sum_j g_j n_j^(-2k) = 0, k = 1..4).
- **Order** [X]: b.Phi(t) = 1/gamma(t) exactly for all 1205 trees of order <= 10; **all 1842** order-11 conditions are
  violated (relative defects |gamma b.Phi - 1| from 5.8e-5 to 1). So the classical order is exactly 10. The
  project testers (`../../parallel/check_method.py`) also PASS (defects through order 10 below 2.8e-98; order 11:
  8.3e-5 and 2.0e-2), as the NOTES state.
- **Levels and depth** [X]: level sizes 1, 5, 4, 4, 3, 3, 2, 2, 1, 1; depth 10. As stated.
- **Schedule** [X]: the "steps by stage" list in the header is a valid schedule in 10 steps (every nonzero a_ij has
  step(j) < step(i)); widths 1, 3, 3, 3, 3, 3, 3, 3, 2, 2, so **3 processors**. My own implementation of McNaughton's
  wrap-around rule gives exactly the same list. How stages are assigned: apart from stage 1, the tableau consists of
  five independent chains (one per sequence n = 10, 8, 6, 4, 2, of lengths 9, 7, 5, 3, 1; each stage depends only
  on stage 1 and on the previous one or two stages of its chain). Steps 1..9 give each processor 9 slots. Processor 1
  takes the n = 10 chain (steps 1-9). Processor 2 takes the n = 8 chain (steps 1-7); the n = 6 chain does not fit in
  the 2 slots left, so its first 3 stages go to processor 3 at steps 1-3 and its last 2 stages to processor 2 at steps
  8-9 (precedence holds: step 3 < step 8). Processor 3 then takes the n = 4 chain (steps 4-6) and the n = 2 stage
  (step 7). Stages are often computed later than their level (e.g. stage 2, level 1, at step 7), which is allowed by
  the definition of P(p).
- **Citation** [Q, checked]: `../literature_a/CHECK.md`, Section 3 proves the McNaughton schedule for GBS(2, 4, ..., p)
  for every even p and gives P(p) <= floor(p/4) + 1 = ceil((p+2)/4); for p = 10 this is 3. FINDINGS 168 (correction
  of 2026-12-09) states P(p) <= ceil((p+2)/4) for even p, from Ketcheson-bin Waheed 2014, with that check. So
  P(10) <= 3 was known before this work, as the NOTES say.

## 2. `methods/s28_p10lin_d10_w333333333_gbs46810_k28.txt` (claimed [N]: linear order 10, depth 10, levels 1,3,...,3)

- **Linear order at the stored point** [X for the stored rational numbers]: the 61-digit decimals are exact rationals
  (common denominator 10^134); I evaluated all 2047 words of length <= 10 exactly with integers (`check_conj.py`).
  Max relative defect |b w 1 / <Q_w> - 1| per order: 8.7e-61 (order 1) rising to **7.1e-60 (order 10, 512 words)**;
  order 11: max 1 (b A^10 1 = 0 at depth 10), so linear order 11 fails. Counts: 2^(q-1) distinct conditions at order
  q >= 2 (words ending in C repeat words ending in A since c = A1), 512 through order 10, as stated.
- **Nearby exact solution** [N]: my own BigFloat Gauss-Newton (`gn_lin.jl`, 640 bits; residuals gamma_w b w 1 - 1
  for the 512 words; Jacobian by prefix rows and suffix columns, checked against central differences to 1.5e-59;
  pivoted QR truncated at the largest gap of |R_kk|) from the stored point: 7.1e-60, 2.0e-120, 2.5e-191 (precision
  floor), with a stable numerical rank 238 of 379 unknowns (|R_238|/|R_11| = 2.3e-10, then a gap of 53, 112 and 183
  decades). The limit is within 7.4e-61 of the stored point. Quadratic convergence on a set of constant rank is the
  usual evidence that a solution exists there; it is not a proof (no interval certificate). This agrees with the
  NOTES ("quadratic convergence to 4e-76", 238 singular values above the gap). From random relative perturbations
  (rank chosen at the largest gap among |R_kk|/|R_11| > 1e-30, `MINR=1e-30`): perturbation 1e-25 gives 4.0e-24,
  1.6e-48, 1.4e-86, 5.3e-170, 1.5e-191 (`gn_p25.log`), rank 238 at every step; perturbation 1e-15 gives 1.7e-14,
  2.6e-18 (first step at a wrongly chosen rank 342), then 1.1e-35, 1.1e-61, 9.9e-121, 2.0e-191 at rank 238
  (`gn_p15.log`; the limit is 4.9e-8 from the stored point, another point of the solution set, which has dimension
  about 379 - 238 = 141 near there [N]). Without the floor `MINR`, the largest-gap rule picks rank 377 (two
  structurally tiny pivots near 1e-53 and 1e-67) at a 1e-20 perturbation and diverges (`gn_p20_largestgap.log`);
  this is a fault of my rank rule, not of the method.
- **Classical order** (not claimed) [X for the stored point]: all conditions of order <= 4 hold to 2.3e-60 (every
  tree of order <= 4 is a caterpillar tree); at order 5 the one non-caterpillar tree [[tau],[tau]] has relative
  defect 6.6e-4, and every non-caterpillar tree of orders 5-10 fails (largest defects 4e-4 to 1.7e-2). So the
  **classical order is 4**.
- **Levels and schedule** [X]: the levels computed from the stored nonzero entries equal the header's list; level
  sizes 1, 3, 3, 3, 3, 3, 3, 3, 3, 3; depth 10; the levels are a schedule on 3 processors. As stated.
- **Correction (minor)**: a_21 = 2.86e-74 (all other |a_ij| >= 8.9e-6), so c_2 = 2.9e-74 and stage 2 equals stage 1
  to about 1e-74. If this entry is read as zero, the level sizes are 2, 2, 3, ..., 3 and stage 2 can be merged into
  stage 1 (27 stages, levels 1, 2, 3, ..., 3). Depth 10 and 3 processors are unaffected; the NOTES should say that
  the stored method is numerically reducible to 27 stages. (Consistent with this: with weights on the stages of
  levels <= 8, the Phi-matrix has numerical rank 24 of 25 with the next singular value at 1e-78 of the largest.)

## 3. The remark: P(10) >= 3 does not follow from P(9) >= 3

What the NOTES say: Summary item 2, "a depth-10 method of order 10 does not contain a depth-9 method of order 9 (the
prefix lemma gives only a *weighted* tableau), so P(10) >= 3 needs its own argument"; Section 5, labeled [P]:
"P(10) >= 3 is not a consequence of P(9) >= 3 by any argument I know".

- The logic is right: deriving P(10) >= 3 from P(9) >= 3 needs "a 2-processor method of order 10 in 10 steps gives
  a 2-processor method of order 9 in 9 steps", i.e. P(9) <= P(10). The obvious route is to drop the last step and
  solve again for the weights. Lemma 1 of `../../parallel/PREFIX_LEMMA.md` (checked three times) gives, for the
  stages of steps 0..8, only the weighted conditions bA w 1 = <(1-t) Q_w>, not a method. Correct.
- **The sentence "a depth-10 method of order 10 does not contain a depth-9 method of order 9" is false as written.**
  GBS(2,4,6,8,10) does: the 25 stages on levels 0..8 admit unique exact weights giving classical order 9 [X]
  (Section 4). The correct statement is "need not contain". Examples where containment fails:
  (a) classical RK4 (depth 4, order 4): its 3 stages on levels 0..2 admit no weights of order 3 (inconsistent
  exact system; `rk4_prefix.py`) [X]; (b) the 28-stage method above: its 25 stages on levels <= 8 admit no weights of
  linear order 9 (least-squares residual 0.079 in the 2-norm of the relative conditions, at 150 digits, with a clear
  rank gap) [N], and likewise for linear order 8 on levels <= 7 (residual 0.13). A dependency-closed set of stages of
  depth <= 9 is a subset of the stages on levels <= 8, so no such subset works either. Positive control for (b): the
  same mpmath code on GBS(2,4,6,8,10), levels <= 8, gives residual 0 (`ctl_trunc_mp.log`).
  Also: with the 3-processor McNaughton schedule of Section 1, the 24 stages at steps <= 8 do not contain an
  order-9 method (exact: inconsistent for classical and linear order 9), while the 25 stages on levels <= 8 do; so
  whether a prefix works depends on which prefix (levels or a given schedule) is cut.
- **Label**: "not a consequence ... by any argument I know" is a statement about the absence of an argument; it
  should be [H] (or reworded as "[P] the prefix lemma gives only a weighted tableau; [H] no other argument is
  known"). Also note that P(9) >= 3 itself is not proved (NOTES2: numerical evidence only), so the remark is about a
  hypothetical implication.

## 4. New: truncated GBS gives exact methods of odd order (P(9) <= 3, P(11) <= 4) [X]

`trunc_gbs.py R`: take GBS(2, 4, ..., 2r), delete the last stage of the n = 2r chain (depth 2r -> 2r-1), and solve
exactly for weights giving classical order 2r-1. Results (`trunc5.log`, `trunc6.log`):

| r | p = 2r-1 | stages | order-p system | order p+1 | level sizes | McNaughton schedule widths | processors |
|---|---|---|---|---|---|---|---|
| 2 | 3 | 4 | unique solution | all 4 trees fail | 1,2,1 | 1,2,1 | 2 |
| 3 | 5 | 9 | unique | all 20 fail | 1,3,2,2,1 | 1,2,2,2,2 | 2 |
| 4 | 7 | 16 | unique | all 115 fail | 1,4,3,3,2,2,1 | 1,3,3,3,2,2,2 | 3 |
| 5 | 9 | 25 | unique | all 719 fail | 1,5,4,4,3,3,2,2,1 | 1,3,3,3,3,3,3,3,3 | **3** |
| 6 | 11 | 36 | unique | all 4766 fail | 1,6,5,5,4,4,3,3,2,2,1 | 1,4,4,4,4,4,3,3,3,3,3 | **4** |

Every condition of order <= p holds exactly, all conditions of order p+1 fail (exact), and the schedule is checked
by assertion (each stage after all stages it depends on). The project testers PASS on the r = 5 and r = 6 methods
(`check_method.py`: defects through order p below 5.4e-98; order p+1: 1.3e-3 / 1.4e-1 and 1.7e-4 / 1.3e-2).
Processors: (r^2 - 1) non-root stages in 2r-2 slots, ceil((r+1)/2) = floor((p+1)/4) + 1, which equals the
GBS bound at p+1. So:

- **P(9) <= 3 [X]** (exact rational 25-stage method, `methods/s25_p9_d9_truncgbs246810_exact.txt`); NOTES2 had
  P(9) <= 3 only [N]. With the numerical evidence for P(9) >= 3 (NOTES2), P(9) = 3 remains [N/H] on the lower side.
- **P(11) <= 4 [X]** (`methods/s36_p11_d11_truncgbs24681012_exact.txt`). The conjecture ceil(p/4) predicts 3.
- [H] That this works for every r is a conjecture; I checked r = 2..6 only and have no proof. I have not searched the
  literature for this construction (a GBS step with the last midpoint stage dropped and new weights); it may be
  known in the dense-output or "internal" extrapolation literature.

## 5. Files and reproduction

In this folder: `check_conj.py` (Sections 1-3; laptop, 8 s), `check_conj.log`; `trunc_gbs.py` (Section 4; laptop for
R = 5 in under 1 s; R = 6 ran on the workstation), `trunc5.log`, `trunc6.log`; `rk4_prefix.py`, `rk4_prefix.log`;
`ctl_trunc_mp.py`, `ctl_trunc_mp.log`; `gn_lin.jl` (workstation, `MINR=1e-30 julia gn_lin.jl FILE 640 SEED PERT
ITERS`, about 3 minutes per run, under 1 GB), `gn_p0.log`, `gn_p25.log`, `gn_p15.log`, `gn_p20_largestgap.log`; `methods/` (the two truncated-GBS methods, exact rationals).
Commands: `python3 check_conj.py ../../parallel/conjecture/methods`, `python3 trunc_gbs.py 5 methods`,
`python3 ../../parallel/check_method.py methods/*.txt`.
