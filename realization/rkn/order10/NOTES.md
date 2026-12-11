# Explicit RKN methods of order 9 with 9 stages and order 10 with 10 stages

Started 2026-12-11 by one research agent (reports to the realization supervisor).
**Status: checked twice (checks/rkn_order10_a, checks/rkn_order10_b).** The corrections of both checks are applied
below (2026-12-11).

**Labels.** [N] numerical; [X] exact computation; [P] proved; [Q] quoted (location given); [H] hypothesis or
interpretation. Notation as in `../NOTES.md` Section 0: an s-stage explicit RKN method for y'' = f(t, y) has
A = abar (strictly lower triangular, s x s), nodes c, C = diag(c), y' weights d (HNW's b) and y weights b (HNW's bbar);
order p means local errors O(h^{p+1}) in y and y'. (p, s) = (order, stages). Lower bound S_RKN(p) >= p - 1
(Theorem 2 of `../NOTES.md`). "START" means c_1 = 0; "END" means c_s = 1 and b_s = 0 (as in check B). "Local
dimension" of a method = dimension of the real solution set of all order conditions near it.

## Checks

- Check A (`../../checks/rkn_order10_a/CHECK.md`): holds, with two corrections to Section 6 (the equal pair of 2624;
  the shared first four stages of 1639 and 2883); own SN-tree generator from HNW and a tree-free power-series check.
- Check B (`../../checks/rkn_order10_b/CHECK.md`): holds with corrections (local dimension 2 for 1250, 1639, 2883;
  cause of the singularity in the full variables; distances of the raw (9, 9) points; point 2249 resolved as a third
  (9, 9) method without structure H; correct digits of the files; new observation c_8 = 2 c_9 - 1).

## 1. Results

| (p, s) | result | status |
|---|---|---|
| (9, 9) | **two explicit 9-stage RKN methods of order 9** (`methods/s9_p9_full_91_483.txt`, `methods/s9_p9_full_91_2315.txt`), plus hundreds of numerical solutions of a structured search (Section 4); **a third, without structure H**, found by check B from point 2249 (`../../checks/rkn_order10_b/methods/s9_p9_full_91_2249_refined.txt`, Section 2) | [N]: all order conditions hold to 1e-61 in 60-digit arithmetic (to 1e-64 at 77 digits); observed local order 9.0 on four test problems (Section 3). Third method (check B): order-9 residual 1.1e-80 at 120 digits, order 10 fails (4.5e-6); global orders 8.93-8.99 on four problems after 8 levels |
| (10, 10) | **explicit 10-stage RKN methods of order 10**: 12 numerical solutions (`methods/s10_p10_*.txt`), the first `s10_p10_H_1_1250.txt` (described in Section 5), the best-conditioned `s10_p10_H_1_2883.txt` (distinct nodes in [0, 1], max entry 1.63; Section 6) | [N], for 1250: all 439 order conditions hold to 9e-141 in 154-digit arithmetic (quadratic convergence of the refinement: 1.2e-13, 1.1e-18, 1.2e-38, 2.7e-70, 4.4e-141); 2.3e-62 in an independent 60-digit Python evaluation of the SN-tree conditions; observed local order 9.9-10.1 on four test problems and global order 10.0-10.2 on the Kepler problem (Section 5). The other 11: refined at 256 bits to full residuals 2e-58 to 7e-74; order 10 by `../check_method.py` (Section 6) |

Both checks confirm the residuals with their own condition generators (check A: 3e-81 for 1250, 1e-62 or better for
all 12 (10, 10) files, 4e-66 and 1e-70 for the (9, 9) pair; check B the same) and find that some
condition of the next order fails [N]. Count of conditions: 439 for order 10, obtained independently by both checks
(check A: 288 conditions on d and 151 on b) [X]. Hairer 1982 (abstract, p. 83) speaks of "440 algebraic equations"
for a tenth-order method [Q]; the difference of one is unexplained (check A: perhaps a different counting
convention [H]). It does not affect the results: check A's tree-free power-series check does not use the tree list.

So, numerically, **S_RKN(9) <= 9** and **S_RKN(10) <= 10** [N], against 11 stages for the best methods of orders 9
and 10 in the papers read (Filippi-Graf 1986; Hairer 1982, `../NOTES.md` Section 1) [Q]. With Theorem 2 [P]:
8 <= S_RKN(9) <= 9 and 9 <= S_RKN(10) <= 10 [P + N]. Hairer 1982 (p. 84) [Q] calls order 10 with 10 evaluations an
open question; these methods answer it in the affirmative, numerically. **Neither method is certified**: the
statements rest on high-precision numerical solutions (no interval or exact certificate yet; see Section 7).
S_RKN(9) = 8 would need two equal nodes (Lemma 5 of `../NOTES.md`); 8-stage searches have found nothing
(`../NOTES.md` Section 4.2).
Whether 9-stage order-9 or 10-stage order-10 RKN methods are already in the literature: not in the papers in
`literature/` read for `../NOTES.md` (Hairer 1982 p. 84 says 10 evaluations are open; DEP 1987b and Filippi-Graf 1986
use more stages); Fehlberg 1972, Bettis 1973, Horn 1977, El-Mikkawy 1986 and later literature (after 1987) were not
searched [H].

## 2. The (9, 9) and (10, 10) runs of 2026-12-11 (step 1 of the task)

Unstructured searches of `../NOTES.md` Section 4.2 (`../rkn_ns.jl`, NonlinearSolve LM, all SN-tree conditions, nothing
fixed; logs on the workstation in the read-only folder of the first RKN agent):
- (9, 9), seed 91: 2370 starts in 3600 s, 3 "successes" (max gamma-scaled residual < 1e-11; starts 483, 2249, 2315)
  and 33 near-misses (1e-11 to 1e-8) [N].
- (10, 10), seed 82: 861 starts in 3600 s, 0 successes, 0 near-misses, best max residual 1.4e-8 [N].

**Refinement.** In the full variables the three (9, 9) points do not refine: Levenberg-Marquardt in 512-bit
arithmetic (`refine_bf.jl`) stalls at residual 2-norms 3e-14, 1e-13, 2e-14 (60 iterations). The same program refines
Hairer's (10, 11) method of `../methods_known/` from 3e-18 to 1e-74, but only linearly after the first step (factor 4
per step): Hairer's method is a singular point of the full system. **The cause is START and END, not d_2 = 0
(check B, Section 3(b) of its CHECK.md).** Fixing c_1 = 0, c_s = 1, b_s = 0 restores quadratic convergence in the
full variables (for 1250 and for Hairer's (10, 11) method), and d_2 then stays 0 by itself; fixing d_2 = 0 (and
b_2 = 0) instead does not help [N]. Interpretation [H, check B]: START and END enter the conditions quadratically
(c_1 through c_1^2, as in Lemma 2 of `../NOTES.md`; END through d_s(1 - c_s)^2), so the Jacobian loses the directions
that move c_1, c_s and b_s. The interpretation given here originally, that d_2 = 0 causes the singularity, was
wrong. In the reduced
variables of that structure (`refine_z.jl`, structure kept exactly, Section 4) points 483 and 2315 refine
quadratically (2.5e-6, 3.5e-10, 6.9e-18, 2.9e-33, 3.0e-64 for 483) to full max residuals 2.1e-64 and 8.0e-70 in
256-bit arithmetic [N]. Point 2249 (nodes 0, 0.30019, 0.60038, 0.08155, 0.86389, 0.30019, 0.69984, 0.30019, 1: a
triple node) is not close to that structure (projecting it moves the variables by 0.13) and was not resolved here.
**Check B resolved it [N]:** with START and END set (c_1 = 0, c_9 = 1, b_9 = 0; a move of 6.1e-7) Gauss-Newton in
the remaining full variables converges quadratically (residuals 1.9e-7, 9.6e-13, ..., 5.8e-362 at 1200 bits) to a
third 9-stage method of order 9, `../../checks/rkn_order10_b/methods/s9_p9_full_91_2249_refined.txt`. It does
**not** have structure H: d_2 = 0.1253 (all d_i nonzero), a triple node c_2 = c_6 = c_8 = 0.30019043 (with
c_3 = 2 c_2), and Ac = c^3/6 fails at stages 2, 6, 8; B, S0 and D hold, b_9 = 0, max |entry| 2.02. It lies on a
3-dimensional family. So structure H is not necessary at (9, 9).
**Relation to the supervisor's note (another checker, Lemma G): the raw points look like near-misses.** In double
precision they are: c_1 about 2e-8 to 5e-8, c_9 about 1 - 3e-7, b_9 about 7e-9, so they sit next to START and END
without satisfying them, which numerically conflicts with Lemma 2 of `../NOTES.md`. The high-precision refinement
settles this for 483 and 2315: in the full variables each lies about 1.3e-5 (483) and 1.1e-5 (2315) (largest entry)
from the solution set, as measured by check B [N]; the values 1.5e-6 and 5.2e-6 given here originally were probably
measured in the reduced variables [H]. The nearby exact solutions have c_1 = 0, c_9 = 1, b_9 = 0 (START and END hold
exactly, as Lemma 2 allows), and the refined points satisfy all conditions to 1e-64 and 1e-70 [N]. So the raw doubles
were near-misses of methods that exist, not of nothing.
Point 2249 (the triple node) is the one the note's description fits best; check B showed that it, too, is a
near-miss of an existing method (5.1e-6 from the solution set), the third (9, 9) method above [N].
Lesson: the success threshold 1e-11 of the search does not separate methods from near-misses here; only a
refinement that converges decides, and in the full variables it converges quadratically only with START and END
imposed (check B).

## 3. Checks of the (9, 9) methods

Each method file holds the refined values to 80 digits, but not 80 correct digits: check B finds the files 1.7e-63
(483) and 8.0e-69 (2315) from the solution set (largest entry) [N].
1. `../check_method.py` (order from the SN-tree conditions in 60-digit arithmetic, zero test 1e-20): order 9 for both;
   largest residual of the order-9 conditions 3.9e-62 and 1.2e-61; some order-10 condition fails [N].
   Its local-error test (`y1'' = -sin(y1) + t y2, y2'' = -y1 y2 + cos t`, against mpmath's Taylor solver) gives
   observed orders 9.06, 9.03 and 9.00, 9.00 [N].
2. `check_local.py` (new; no tree theory): three random non-autonomous cubic problems in R^3, h = 0.2 / 2^k,
   k = 0..3, reference mpmath.odefun at 60 digits: observed orders 9.01-9.08 (483) and 8.78-9.45, tending to 9.0-9.1
   (2315) [N]. Positive controls: Nystrom's 4-stage order-5 method gives 5.01-5.02 (one problem); Hairer's (10, 11) method, refined,
   gives 10.03-10.17.
Both methods have distinct nodes, c_1 = 0, c_9 = 1, d_2 = 0, and satisfy the simplifying assumptions of Section 4
exactly (to the refinement precision): bbar = b(1-c), A1 = c^2/2, Ac = c^3/6 and Ac^2 = c^4/12 for stages >= 3,
dA = d(1-c)^2/2 (output of `structure.py`). Nodes (to 8 digits):
- 483: 0, 0.16963353, 0.33926707, 0.69932199, 0.12898361, 0.44797843, 0.24803853, 0.91253553, 1; max |entry| 1.83.
- 2315: 0, 0.22258754, 0.44517508, 0.3368349, -0.0065419055, 0.42130216, 0.84050631, 0.58910213, 1; max |entry| 5.4
  (y' weights up to 5.4 in absolute value, one node slightly negative).

## 4. Structured searches (step 2 of the task)

**What the literature imposes.** Hairer 1982 (pp. 84-87, equations (2.1)-(2.16)) [Q], in our notation: c_1 = 0,
c_11 = 1 and repeated nodes c_8 = c_4, c_9 = c_3, c_10 = c_1; d_2 = 0, d_3 + d_9 = 0; quadrature d c^k = 1/(k+1),
k <= 9; bbar = b(1 - c) ((2.4)); A1 = c^2/2 for all stages ((2.8)); Ac = c^3/6 and Ac^2 = c^4/12 for stages >= 3
((2.9), (2.10)), which for stage 3 forces c_2 = c_3/2 ((2.17)); further column and row conditions for some stages
((2.11)-(2.16)), and four interior nodes on the 6-point Lobatto nodes (p. 85). `structure.py` shows the same
pattern in every known method of order >= 8 in `../methods_known/` (Hairer 1977 (8,8), DEP 1987b (8,8),
Filippi-Graf 1986 (9,11), Hairer 1982 (10,11)): bbar = b(1-c), A1 = c^2/2, Ac = c^3/6 and Ac^2 = c^4/12 at stages
>= 3, dA = d(1-c)^2/2 at every stage, d_2 = 0, c_1 = 0, c_s = 1 [N, 20-28 digits]. Check B confirms this (exactly for
the two rational (8, 8) methods [X], to the stored precision for the other two [N]) and notes that it fails for the
order-7 method of Hairer 1977. It is a statement about the known methods, not a necessary condition: check B's
third (9, 9) method (Section 2) does not have structure H.

**Driver.** `rkn_ns2.jl`: NonlinearSolve.jl `LevenbergMarquardt()` (the project default) in a reduced
parametrization z with the structure imposed exactly; residuals gamma-scaled as in `../rkn_ns.jl`. Tokens of the
structure ("mode"):
- B: b := d(1-c), and the b-conditions are dropped (implied; HNW Lemma 14.13).
- S0: c_1 = 0, a_i1 := c_i^2/2 - sum_{j>=2} a_ij; conditions of trees with a kid (0, ()) dropped (implied).
- S1: c_3 = 2 c_2, a_31, a_32 fixed, a_i2 and a_i3 solved from Ac = c^3/6, Ac^2 = c^4/12 for i >= 4.
- E: c_s = 1. Z2: d_2 = 0. D: dA = d(1-c)^2/2 as s extra residuals; conditions of trees (0, (sigma)) dropped
  (implied by D).
- Ri_j: c_j := c_i. Ci=v, Ai_j=v: prescribed values (only for the calibrations below).
"H" = B,S0,S1,E,D,Z2 (the common structure above, without repeated nodes). "L" = H plus Hairer's node pattern.
Jacobian: analytic forward mode in the full variables times dx/dz (ForwardDiff of the parametrization); 0.9 ms
against 5.8 ms for ForwardDiff of the whole residual at (10, 11) [N]; checked against ForwardDiff at every start of a run
(relative difference <= 1e-12). After LM, up to 8 Gauss-Newton steps (pivoted QR) polish the result: LM stalls near
1e-12 at true solutions. Success: full max residual (all SN-tree conditions) < 1e-11 after polishing. Candidates
(1e-11 to 1e-8) are saved. A result is a method only after `refine_z.jl` (BigFloat, 256 bits, LM with mu = ||r||^2
in the reduced variables) converges; it then writes the method file.

**Local dimension of the structured solution sets** [N, from the rank of the reduced Jacobian at refined
solutions, relative tolerance 1e-10]: (8, 8) H: 22 unknowns, rank 17, dimension 5; (9, 9) H without D (the
refinement of points 483, 2315): 29 unknowns, rank 25, dimension 4; (10, 11) H: 46 unknowns, rank 37 at four of six refined
points (36 and 38 at the other two; numerical ranks depend on the tolerance), dimension about 9. Check B, in the full
variables with START and END fixed, confirms dimension 4 for 483 and 2315 and about 9 for Hairer's (10, 11) method [N].
A (10, 10) H method needs 37 unknowns. If the rank stayed 37, (10, 10) H would be a square system,
with isolated solutions if any [H: a count, not an argument]. Removing stage 10 from an (10, 11) H method
(d_10 = 0, a_{11,10} = 0, row 10 irrelevant) gives the same count.

## 5. The 10-stage method of order 10 (`methods/s10_p10_H_1_1250.txt`)

Found by `rkn_ns2.jl` at (10, 10) with structure H (seed 1, start 1250; double max residual 4.1e-12 after polishing),
refined by `refine_z.jl` at 256 and 512 bits (Section 1 table). The file holds 80 significant digits of the 512-bit
solution; check B finds it 5.7e-80 from the solution set (largest entry), so here nearly all stored digits are
correct [N]. Checks [N]:
1. `../check_method.py`: order 10 from the SN-tree conditions in 60-digit Python arithmetic (largest residual of the
   order-10 conditions 2.3e-62; some order-11 condition fails); local errors 1.7e-16, 9.8e-20, 5.1e-23 at h = 0.1,
   0.05, 0.025, observed order 9.78, 9.90.
2. `check_local.py` (no tree theory, three random cubic problems): observed orders 9.50 9.81 9.91; 10.45 10.25 10.13;
   9.83 9.98 10.00.
3. `check_kepler.py` (global error after one period of the Kepler problem, e = 0.5, 40 digits): errors 1.45e-5,
   1.45e-8, 1.26e-11, 1.13e-14 for N = 40, 80, 160, 320 steps; observed orders 9.96, 10.17, 10.13. Controls: Hairer's
   (10, 11) method 8.02, 9.41, 9.78; the (9, 9) methods 8.51-8.91 and 9.02-9.11. Check B reproduces these errors and
   the Hairer control to the digits printed.

Structure (`structure.py`): c = 0, 0.76413680, 1.52827360, 0.37706102, 0.88435147, 0.56103048, 0.62070726,
0.12206096, 0.56103048, 1. **c_6 = c_9** to all 80 printed digits, although the search did not impose it; also
c_8 = 2 c_9 - 1 (check B; see Section 6). The row defects d C A - d p_1(C)
and d C^2 A - d p_2(C) are nonzero only at stages 6 and 9, with opposite signs (the pattern
of Lemma 5 of `../NOTES.md`) [N]. c_3 = 2 c_2 = 1.528 lies outside [0, 1]. Weights: d_2 = 0, d_3 = 8.5e-7 (small but
nonzero), b_10 = 0, all other d_i of size 0.005-0.45; max |a_ij| = 12.2 (row 9). Every stage is used: stage 2 feeds
stages 3-10, stage 9 enters y'_1 and stage 10. **Local dimension 2** [N, check B]: in the full variables with START,
END and d_2 = b_2 = 0 fixed, the Jacobian at the refined point (1200 bits) has a 2-dimensional kernel (gap of about
353 decades in the pivots of a column-pivoted QR), and shift tests confirm it from below (holding 2 variables shifted
by 1e-3 or 3e-3 still gives solutions, with quadratic convergence; holding 3 does not). The reduced Jacobian rank
34 of 37 found here, which suggested "about 3", probably counted a genuine small singular value as zero (in check B's
variables the smallest nonzero pivot is 1.4e-8, against 71 for the largest) [H, check B]. The method is one point of
a family, not an isolated solution. Points of this family found by check B without imposing H (only START, END,
d_2 = b_2 = 0) satisfy all of H to 1e-100, so H is forced locally on this family [N]; along it c_6 = c_9 and
c_8 = 2 c_9 - 1 persist while c_2 and c_3 move.
The method is not tuned for practical use (c_3 > 1, entries up to 12, a tiny d_3); other members of the family may be
better, but stage counts are the goal and we did not look.

## 6. Search statistics (step 3: success rates) [N]

All runs: `rkn_ns2.jl`, one process per core, workstation, 2026-12-11. "Methods" = results that `refine_z.jl` refined
to a full max residual below 1e-40 (all others are counted as failures). Successes and candidates are defined in
Section 4.

| (p, s) | structure | starts | time | successes / candidates | refined to methods | role |
|---|---|---|---|---|---|---|
| (8, 8) | H | 8995 | 900 s | 1363 / - | 2 of 2 tried | positive control (Hairer 1977, DEP 1987b have this structure) |
| (9, 9) | H | 2306 | 900 s | 692 / 226 | (483, 2315 of Section 2, refined in H without D) | target |
| (9, 9) | H + 4 nodes prescribed (square, 25 unknowns) | 3052 | 1800 s | 26 / 0 | - | calibration: isolated solutions are found at about 1 % |
| (10, 11) | H (old version: no polish, candidates < 1e-9) | about 1900 | 1885 s (stopped) | 0 / 461 | 6 of 6 tried | positive control |
| (10, 11) | L = H + c_8 = c_4, c_9 = c_3, c_10 = c_1 (Hairer's pattern) | 926 | 1200 s | 42 / 119 | not refined | positive control |
| (10, 11) | B,S0,S1,E (no D, no Z2), ForwardDiff Jacobian | about 40 | stopped | 1 / 10 | not refined | early test |
| **(10, 10)** | **H** | **about 4300** | **5700 s (stopped)** | **4 / 4** | **6 of 8** | target |
| **(10, 10)** | **H + c_9 = c_6** | **2731 + about 210** | **3600 s + 250 s** | **3 / 4** | **6 of 7** | target, after the first method had c_6 = c_9 |
| (10, 10) | H + c_8 = c_4, c_9 = c_3 | 2829 | 3600 s | 0 / 0 (best 1e-5) | - | Hairer-like pattern |
| (10, 10) | H + c_8 = c_4, c_9 = c_1 | about 210 | 270 s (stopped) | 0 / 0 | - | Hairer-like pattern |
| (10, 10) | unstructured (2026-12-11 run, `../rkn_ns.jl`) | 861 | 3600 s | 0 / 0 (best 1.4e-8) | - | Section 2 |

So at (10, 10) the structured search finds a method in about 1 of 700 starts (H) and 1 of 500 (H + c_9 = c_6), about
1.3 s per start: roughly one method per 15 CPU-minutes. The unstructured search of the morning (861 starts) would have
needed several thousand starts at that rate even if the unstructured rate were as high, which it presumably is not.
A calibration on the square (10, 11) system (H + 8 nodes and one entry prescribed; 37 unknowns) failed: every start
stopped with an error (NaN in the parametrization; not diagnosed), so it gives no rate.

The 12 methods at (10, 10) (`methods/s10_p10_*.txt`): all have c_1 = 0, c_10 = 1, d_2 = 0, c_3 = 2 c_2 (imposed);
of the six found with H alone, four have one pair of equal nodes that was not imposed (c_9 = c_6: 1250;
c_9 = c_7: 2624 (corrected by both checks; c_6 = 0.8818, c_9 = c_7 = 0.54721473); c_9 = c_5: 1659, 2033) and two
have distinct nodes (1639, 2883). 1639 and 2883 share their whole first four stages, c_2, c_3, c_4 and rows 2-4 of A,
to about 1e-74, the accuracy of the files (both checks; 12 digits were stated here originally), and differ from stage
5 on (c_5 = 0.350 and 0.118) [N]; an unexplained coincidence. At both points the kernel vectors of the Jacobian (check
B) involve only rows 8-10 of A. The six from H + c_9 = c_6 have that pair imposed.
**Observation (check B) [N]:** in all 10 methods with a repeated node c_9 = c_j (the four above and the six with
c_9 = c_6 imposed), also c_8 = 2 c_9 - 1, to the accuracy of each file (1e-61 to 1e-80); equivalently
1 - c_8 = 2(1 - c_9), the mirror image of c_3 = 2 c_2. It persists along the family of 1250 and fails in the two
methods with distinct nodes. Whether it follows from the order conditions (with structure H) when c_9 equals an
earlier node is open.
Reduced Jacobian ranks at the solutions 32-35 of 36-37 unknowns (local dimension 2-5; numerical ranks depend on the
tolerance). Check B measured the local dimension at three of the 12: it is 2 for 1250, 1639 and 2883 (Section 5)
[N]; the other nine were not measured independently. All 12 checked with `../check_method.py`: order 10 (order-10
residuals 2e-62 to 7e-61 at 60 digits), observed local orders 9.78-10.01. The best-conditioned one,
**`s10_p10_H_1_2883.txt`**: distinct nodes 0, 0.32843055, 0.65686109, 0.87581479, 0.11789524, 0.35693448,
0.78220958, 0.35396274, 0.47825223, 1, all in [0, 1]; max |entry| 1.63; `check_local.py` orders 10.07-10.08 at the
smallest step; Kepler global orders 10.59, 10.58, 10.44 (pre-asymptotic). Check B ran all 12 files on four test
problems (Kepler included): local exponents 10.89-11.06 (expected 11) and global orders 9.95-10.04 at its smallest
step, except Kepler for 2883 (10.17), 2624 (10.27) and 2033 (10.48; continued to 10.32, 10.19, still falling toward
10, pre-asymptotic) [N].
**Correct digits of the files** [N, check B]: the files store 80 digits, but the distance to the solution set
(largest entry) is 5.7e-80 for 1250, 1.7e-72 for 1639, 3.3e-72 for 2883 (and 1.7e-63, 8.0e-69 for the (9, 9) files
483, 2315). Only 1250 is within about 1e-80 of an exact solution. The other nine (10, 10) files were not measured;
their residuals (check A: 1e-62 to 1e-78) suggest similar levels [H].

## 7. What is open

1. **Certification.** Both new upper bounds, S_RKN(9) <= 9 and S_RKN(10) <= 10, are [N]. The solution sets are
   positive-dimensional and the systems overdetermined (141 reduced equations of numerical rank 34-35 in 36-37
   unknowns by our tolerance; local dimension 2 at 1250, 1639 and 2883 by check B), so an interval Newton certificate
   needs a square subsystem plus an argument that the remaining equations vanish on it (e.g. an exact construction
   in a number field, as in FINDINGS 30, or an algebraic reduction that leaves a square system). In the full
   variables such a certificate has to impose START and END exactly: with them fixed the families are smooth
   (quadratic convergence, constant rank; check B). Suggested next step: the (9, 9) H family (dimension 4) and the
   (10, 10) family with c_9 = c_6 (dimension 2 at 1250, check B), with nodes prescribed as rationals, to see whether
   a member is exact or of low algebraic degree.
2. **S_RKN(9) = 8?** and **S_RKN(10) = 9?** Not addressed here. Lemma 5 of `../NOTES.md` forces two equal nodes at
   (9, 8); an H search at (9, 8) and (10, 9) with each pair of equal nodes is cheap with `rkn_ns2.jl` (mode token
   Ri_j) and was not run. By the dimension count of Section 4 the H structure is overdetermined there [H]. Since H is
   not necessary at (9, 9) (check B's method 2249), a negative H search alone would not settle these cases.
3. Point 2249 of the morning (9, 9) run: resolved by check B (a third (9, 9) method, without H; Section 2).
   Open: whether c_8 = 2 c_9 - 1 follows from the order conditions when c_9 equals an earlier node (Section 6), and
   why 1639 and 2883 share their first four stages.
4. Literature: a brief web search (2026-12-11) found no 10-stage order-10 or 9-stage order-9 explicit RKN method; it
   was not thorough. Papers that would settle priority if read: E. Fehlberg, NASA TR R-381 (1972); M. E. A.
   El-Mikkawy, PhD thesis (CNAA, 1986); later RKN surveys (e.g. by Ch. Tsitouras) [H: titles not checked].

## 8. Files and reproduction

Laptop folder (this folder): `rkn_prog_exact.py` (tree program with exact right-hand sides), `rkn_ns2.jl`
(structured search), `refine_z.jl` (BigFloat refinement in the structured variables; writes method files),
`refine_bf.jl` (BigFloat refinement in the full variables; converges only linearly at these singular solutions,
since it does not fix START and END; Section 2),
`structure.py` (simplifying-assumption defects), `check_local.py` and `check_kepler.py` (order checks without tree
theory), `to_raw.py`, `summarize.sh`, `launch.sh`, `run_ns2.sh`, `after.sh`, `refine_batch.sh`. Methods (`methods/`,
80 digits, layout a/c/d/b with header; correct digits: Section 6): 12 at (10, 10), 2 at (9, 9), 6 at (10, 11)
(structure H), and Hairer's (10, 11) Table 2 method refined to residual 1e-74 (`ref_hairer1982_o10_s11_table2.txt`).
That file was refined in the full variables, so START and END do not hold exactly: c_11 - 1 = 7.9e-40 (check B);
the "1e-74" describes the residual, not the distance to a point with exact START and END. Check B's copy with START
and END exact: `../../checks/rkn_order10_b/methods/ref_hairer1982_o10_s11_chkB.txt`. The third (9, 9) method and
further points of the 1250, 2883, 483, 2315 and 2249 families are in `../../checks/rkn_order10_b/methods/`.
Workstation folder `~/rk_rkn_o10` (14 MB): logs in `logs/`, raw double solutions in `sols/` (692 (9, 9) H, 42 (10, 11)
L, 1363 (8, 8) H, 125 + 119 (10, 11) candidates; not refined individually, kept per the project rule on storing
methods of order >= 9), 256- and 512-bit refinements in `methods/`, `methods512/`.
Reproduce, e.g.: `python3 rkn_prog_exact.py 10 full progs/exact_full_10.txt` (with `../rkn_trees.py` on the path);
`julia --project=<NonlinearSolve env> rkn_ns2.jl progs/exact_full_10.txt 10 10 100000 3600 1 H sols B,S0,S1,E,D,Z2`;
`julia ... refine_z.jl progs/exact_full_10.txt 10 10 B,S0,S1,E,D,Z2 256 80 methods sols/raw_s10_p10_H_1_1250.txt`;
`python3 ../check_method.py methods/s10_p10_H_1_2883.txt`; `python3 check_local.py methods/s10_p10_H_1_2883.txt`.
