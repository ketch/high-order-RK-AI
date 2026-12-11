# Check B of `realization/rkn/order10/NOTES.md` (RKN methods of order 9 with 9 stages and order 10 with 10 stages)

Checker B, 2026-12-11. Focus (as assigned): behavior on actual ODEs, independent refinement and local dimension, and
the claim that structure H holds in all known methods of order >= 8. All code here is my own; nothing is imported
from `realization/rkn/`. Labels: [N] numerical, [X] exact computation over Q, [Q] quoted (location given),
[H] interpretation.

**Notation.** As in the checked notes: an s-stage explicit RKN method for y'' = f(t, y) has A = abar (strictly lower
triangular), nodes c, y' weights d (HNW's b) and y weights b (HNW's bbar). "START" means c_1 = 0; "END" means c_s = 1
and b_s = 0. "Full variables" = all entries of (A, c, d, b): 75 at s = 10, 63 at s = 9, 88 at s = 11.
"Local dimension" = dimension of the real solution set of all order conditions near a point. Structure H is the list
B, S0, S1, D, Z2, E of NOTES Section 4 (b = d(1-c); A1 = c^2/2 and c_1 = 0; Ac = c^3/6 and Ac^2 = c^4/12 at stages
>= 3; dA = d(1-c)^2/2; d_2 = 0; c_s = 1).

## Verdict: **holds with corrections**

The main claims hold: all 12 files `s10_p10_*.txt` behave as order-10 methods and both `s9_p9_*.txt` files as
order-9 methods on four nonlinear test problems (two nonautonomous, Kepler included), and they lie within 1e-79 to
5e-63 of exact solutions of all order conditions (quadratic convergence of my own Gauss-Newton to residual 1e-361).
Structure H holds in the four literature methods of order >= 8 and in all 14 new methods. Corrections and additions:

1. **The (10, 10) method 1250 has local dimension 2, not "about 3"** (NOTES Section 5; Section 6 gives "2-5" for
   all 12). Measured: 2 for 1250, 1639 and 2883 (Section 3 below). [N]
2. **The interpretation of the singularity (NOTES Section 2, labeled [H]) is wrong.** The full system is singular at
   these methods because START and END enter quadratically, not because d_2 = 0: fixing d_2 = 0 (and b_2 = 0) does
   not restore quadratic convergence, fixing c_1 = 0, c_s = 1, b_s = 0 does, and d_2 then stays 0 by itself (also
   for Hairer's (10, 11) method). [N]
3. **Distances of the raw (9, 9) points 483 and 2315.** In the full variables these points are about 1.3e-5 and
   1.1e-5 (largest entry) from the solution set, not 1.5e-6 and 5.2e-6. The 1.5e-6 and 5.2e-6 were presumably
   measured in the reduced variables. The conclusion is unchanged: they are near-misses of existing methods. [N]
4. **Point 2249 is resolved.** With START and END imposed it converges quadratically to an exact solution, which is a
   third 9-stage method of order 9. It does **not** have structure H: d_2 = 0.1253, a triple node c_2 = c_6 = c_8, and
   S1 fails at stages 6 and 8. It lies on a 3-dimensional family. Stored as `methods/s9_p9_full_91_2249_refined.txt`.
   So H is not necessary at (9, 9). [N]
5. Small factual corrections: method 2624 has c_9 = **c_7**, not c_6 (NOTES Section 6). Methods 1639 and 2883 share
   c_2, c_3, c_4 **and rows 2-4 of A** to the accuracy of the files (1e-74), not just to 12 digits. The file
   `s10_p10_H_1_2883.txt` is 3e-72 from the solution set, so about 72 of its 80 digits are correct; 1639: 2e-72;
   1250: 6e-80. [N]
6. New observation [N]: in all 10 methods with a repeated node c_9 = c_j, also **c_8 = 2 c_9 - 1** holds, to the
   accuracy of each file (1e-61 to 1e-80). Equivalently 1 - c_8 = 2(1 - c_9), the mirror image of c_3 = 2 c_2. It
   persists along the family of 1250. It fails in the two methods with distinct nodes.

## 1. Order conditions (own tree generator) and validation

`rknlib.py` derives the conditions directly from the stage equations and the Picard form of the exact solution,
y(tau h) = y0 + tau h y0' + h^2 int_0^tau (tau - s) f ds. It does not use HNW's SN-tree bookkeeping. A tree is a fat
vertex with k meagre leaves (factors c) and fat subtrees (factors A). Weight w = 2 #fat + #meagre. The y' conditions
are needed for w <= p+1 and the y conditions for w <= p. The exact values are alpha(t)/(w-1) and alpha(t)/((w-1)w).
Dependence on t is covered by the meagre leaves (t'' = 0).
- Number of conditions by order 1..12: 1, 3, 6, 11, 20, 36, 66, 122, 230, **439**, 851, 1667 (439 at order 10 agrees
  with NOTES). [X]
- Positive controls, exact over Q: Nystrom (4,3) order 4; Nystrom (5,4) order 5; Hairer-Wanner 1976 (6,5) order 6;
  Hairer 1977 Table 7 (as fractions) order 8; DEP 1987b corrected order 8. None has a higher order. [X]
- Residuals of the stored files (`order_resid.py`, mpmath 120 digits; `logs/resid10.log`, `logs/resid9.log`) [N]:

| files | max residual, conditions of order <= p | max residual, order p+1 |
|---|---|---|
| 12 x `s10_p10_*` (p = 10) | 3e-81 (1250) to 1e-62 (2033) | 2e-6 to 3e-4 (fail) |
| `s9_p9_full_91_483`, `_2315` (p = 9) | 4e-66, 1e-70 | 4e-6, 2e-5 (fail) |
| new `s9_p9_full_91_2249_refined` (p = 9) | 1.1e-80 | 4.5e-6 (fail) |
| controls: Hairer (10,11) printed / NOTES-refined; Filippi-Graf (9,11) | 6e-21 / 3e-77; 6e-29 | 1.7e-6; 1e-6 |

## 2. Behavior on ODEs (`ode_orders.py`, mpmath 60 digits, no tree theory)

Problems, all vector-valued:
- PA: nonautonomous, manufactured exact solution (exp(sin t), cos t (1 + t^2/4)).
- PB: Kepler, e = 1/2, exact solution from Kepler's equation.
- PC: Henon-Heiles.
- PD: nonautonomous polynomial system.

PC and PD use a 70-term Taylor-series reference. That reference agrees with mpmath.odefun to 1e-31 at 30 digits and
with itself at half the step to 1e-60. The manufactured problem and the Kepler solution were checked by
differentiation (1e-61).

Tests:
- Local: one step with h = 0.4/2^k, k = 0..6. The exponent q -> p+1.
- Global: N0 2^k steps, k = 0..5, over T = 2 (PA), 2 pi (PB, one period), 5 (PC), 3 (PD). The order -> p.

Values at the smallest step [N] (full sequences in `logs/ode_*.log`):

| method | local q: PA PB PC PD | global order: PA PB PC PD |
|---|---|---|
| control Nystrom (4,3) | 5.01 5.00 5.00 5.01 | 3.99 4.04 4.00 4.00 |
| control Hairer (10,11), refined file | 10.98 10.99 11.00 11.01 | 9.99 9.96 10.00 9.96 |
| s10_p10_H_1_1250 | 11.02 10.97 11.01 11.03 | 10.01 10.04 10.00 10.01 |
| s10_p10_H_1_2883 | 11.03 10.89 11.00 11.01 | 10.00 10.17 9.99 10.00 |
| s10_p10_HR69_1_209 | 11.02 10.98 11.00 11.01 | 10.00 10.02 10.01 10.00 |
| the other 9 s10_p10 files | 10.91-11.06 (all) | 9.95-10.04, except Kepler 10.27 (2624) and 10.48 (2033) |
| s9_p9_full_91_483 | 10.00 10.01 10.00 10.01 | 9.00 8.98 8.98 8.99 |
| s9_p9_full_91_2315 | 10.01 9.95 10.00 10.01 | 8.97 9.03 8.99 9.02 |
| new s9_p9_full_91_2249_refined | 10.02 9.95 10.02 9.91 | 8.96 8.64 8.96 8.77 |

Two runs were extended to 8 levels (`logs/ode_glob8.log`):
- 2033 on Kepler: orders 10.48, 10.32, 10.19, still decreasing toward 10. This is pre-asymptotic; the global errors
  fall from 3.2e-6 to 1.5e-28.
- 2249: global orders at the last level PA 8.96, PB 8.93, PC 8.99, PD 8.95.

My Kepler errors for 1250 (1.45e-5, 1.45e-8, 1.26e-11, 1.13e-14 at N = 40..320) agree with NOTES Section 5 to the
digits printed there. The Hairer control reproduces NOTES' 8.02, 9.41, 9.78.

## 3. Refinement and local dimension (`refine.py`)

**Method.** Gauss-Newton on all 439 (or 230) conditions in the full variables, gmpy2 at 1200 bits (about 361 digits),
with exact forward-mode Jacobians.
- A column-pivoted QR of J at the start gives the numerical rank r from the gap in |R_kk|.
- The variables of the first r pivot columns are the unknowns. The others are held fixed, at their values or shifted
  (`--shift`).
- Option `--fix` removes chosen variables at prescribed values.
- At the end the program prints the kernel of J and the part of (start - final) orthogonal to the tangent space. That
  part estimates, to first order, the distance from the start point to the solution set.

**(a) Full variables: the system is singular at these methods [N].**

| start | outcome | `logs/` |
|---|---|---|
| 1250 file, full variables | 4 small |R_kk| (2.8e-82 to 3.2e-84); residual stalls at 1.6e-164 = (1.3e-82)^2 | `ref_1250_full.log` |
| 2883 file, full variables | stalls at 1.4e-148 | `ref_2883_full.log` |
| 483 file, full variables | stalls at 4.6e-131 | `ref_483_full.log` |
| Hairer's printed (10, 11) table, full variables | stalls at 4.9e-47 | `ref_hairer_full.log` |
| raw doubles 483, 2315, 2249 | linear convergence, residual factor 4 and step factor 2 per iteration; c_1, 1 - c_s and b_s shrink like the square root of the residual | `ref_raw*_full.log` |

**(b) The cause is START/END, not d_2 = 0 [N].**

| variables fixed | 1250 | Hairer (10, 11) |
|---|---|---|
| d_2 = 0, b_2 = 0 | stalls as in the full variables | stalls (d_2 = 0 alone) |
| c_1 = 0, c_s = 1, b_s = 0 only (d_2 free) | quadratic: 2.9e-81, 1.4e-160, 4.0e-313, 1.2e-361; d_2 stays at 3e-362 | quadratic from the printed 20 digits: 6e-21, 8e-41, 2e-72, 6e-362; d_2 stays at 7e-358 |

Interpretation [H]: c_1 enters the conditions through c_1^2 (as in Lemma 2 of `../../rkn/NOTES.md`: the first entry
of A1 - c^2/2 is -c_1^2/2). END enters through d_s(1 - c_s)^2. The Jacobian therefore loses the directions that move
c_1, c_s, b_s, and the raw doubles sit about sqrt(residual) away from START/END. This replaces the [H] explanation
of NOTES Section 2.

**(c) Distances from the stored files to exact solutions, with START/END fixed [N]** (`logs/d_*.log`):

| file | residual of file | Gauss-Newton residuals | distance to solution set (max entry) |
|---|---|---|---|
| s10_p10_H_1_1250 | 2.9e-81 | 1.4e-160, 4.3e-314, 6e-362 | 5.7e-80 |
| s10_p10_H_1_2883 | 4.1e-78 | 1.0e-146, 2.1e-290, 6e-362 | 3.3e-72 |
| s10_p10_H_1_1639 | 9.3e-78 | 4.0e-147, 4.4e-292, 6e-362 | 1.7e-72 |
| s9_p9_full_91_483 | 4.1e-66 | 1.3e-128, 3.8e-253, 6e-362 | 1.7e-63 |
| s9_p9_full_91_2315 | 1.2e-70 | 2.6e-140, 3e-361 | 8.0e-69 |

For 1250 the claim "within ~1e-80 of an exact solution" holds. For the others the stored 80 digits carry 63-72
correct digits.

Quadratic convergence from far starts (1250, START/END fixed):
- From the values rounded to 16 digits: 2.6e-17, 6.3e-33, 1.5e-55, 1.4e-108, 1.3e-210, 2.9e-362.
- From a 1e-8 relative perturbation (rank forced to 68): 5.3e-9, 7.9e-17, 2.6e-26, 3.6e-51, 1.3e-92, 2.6e-183, 1.4e-360.
- 2883 from 16 digits: 5.2e-17, 5.2e-33, 5.2e-60, 7.2e-117, 3.9e-227, 2.3e-361.

**(d) Local dimension [N].** In the variables with START/END fixed (plus d_2 = b_2 = 0 for the H methods), the
kernel of J at the refined points has the following dimension (gap of about 353 decades in |R_kk|):

| point | kernel dimension |
|---|---|
| 1250 | 2 |
| 2883 | 2 |
| 1639 | 2 |
| 483 | 4 |
| 2315 | 4 |
| 2249 | 3 |
| Hairer (10, 11) | 9 |

The kernel dimension bounds the local dimension from above. Shift tests bound it from below: hold k of the variables
off the pivot at values shifted by about 1e-3, solve for the rest, and see whether a solution exists.

| point | k = kernel dimension | k + 1 |
|---|---|---|
| 1250 | k = 2 converges quadratically to 1e-361 for shifts +1e-3, -1e-3, +3e-3 | k = 3 stalls at 3.7e-12 |
| 2883 | k = 2 converges | k = 3 stalls at 1.0e-11 |
| 2249 | k = 3 converges | k = 4 stalls at 2.9e-11 |

So the local dimension is **2 for 1250, 1639 and 2883** (NOTES: about 3 for 1250; 2-5 for the 12). It is **4 for 483
and 2315** (agrees with NOTES Section 4) and about **9 for Hairer's (10, 11) method** (agrees with "about 9").
NOTES' rank 34 of 37 for 1250 probably counts a genuine small singular value as zero. The smallest nonzero |R_kk| here
is 1.4e-8, against 71 for the largest, which is below a relative tolerance of 1e-10 after rescaling [H].

Along the families:
- 1250's family keeps c_6 = c_9 and c_8 = 2 c_9 - 1 exactly, while c_2, c_3 move (c_2 = 0.763349 to 0.764418 in
  the samples).
- For 2883 and 1639 the kernel vectors involve only rows 8-10 of A; the nodes c_2..c_6 did not change (to 10 digits)
  under a 1e-3 shift. This is consistent with the shared first four stages of 1639 and 2883 [H: not explained].
- Points of the 1250 family found **without imposing H** (only START/END, d_2 = b_2 = 0) satisfy all of H to 1e-100.
  So H is forced locally on this family, not only imposed by the search.

**(e) The morning's (9, 9) near-misses [N].**
- Raw 483 and 2315: with START/END and d_2 = b_2 = 0 set, Gauss-Newton converges quadratically (483: 5.8e-8, 1.1e-12,
  1.2e-20, 9.8e-37, 1.1e-66, 9.6e-129, 8.8e-252, 2.9e-362).
- Distance from the raw point (with START/END set) to the solution set: 1.3e-5 (483) and 1.1e-5 (2315) (largest
  entry). The largest entry difference between the raw point and the stored refined method is 2.1e-5 and 1.1e-5.
- Raw 2249: this point has d_2 = 0.125. Setting START/END only (c_1 = 0, c_9 = 1, b_9 = 0; distance 6.1e-7) and
  refining gives residuals 1.9e-7, 9.6e-13, 5.6e-21, 1.5e-36, 1.5e-67, 2.0e-129, 3.4e-253, 5.8e-362. The raw point is
  5.1e-6 from the solution set.
- The 2249 solution:
  - nodes 0, 0.30019043, 0.60038087, 0.081554261, 0.86388796, 0.30019043, 0.69983908, 0.30019043, 1 (c_2 = c_6 = c_8
    exactly; c_3 = 2 c_2);
  - B, S0 and D hold; Ac = c^3/6 fails at stages 2, 6, 8;
  - all d_i are nonzero; b_9 = 0; max |entry| 2.02.
- Forcing d_2 = 0 at this point instead leads Gauss-Newton to a degenerate limit where J_r loses rank
  (`ref_raw2249_SE.log`). It is not a valid refinement and was not stored.

## 4. Structure H (`structH.py`, exact rational arithmetic on the stored values)

Literature methods of order >= 8 in `../../rkn/methods_known/` [X on the stored values]:
- Hairer 1977 (8,8) and DEP 1987b (8,8), stored as rationals: every item of H holds exactly (defect 0).
- Filippi-Graf 1986 (9,11), 28 digits: largest defect 6e-26. Hairer 1982 (10,11), 20 digits: largest defect 5e-20.
  Both are consistent with H at the stored precision.

All of these have c_1 = 0, c_s = 1, d_2 = 0, c_3 = 2 c_2 and b_s = 0. The claim of NOTES Section 4 holds. Notes:
- The order-7 method of Hairer 1977 (Table 6) fails S1 (Ac^2 - c^4/12 = 2.4e-3) and has c_3 != 2 c_2. So the
  restriction to order >= 8 matters.
- All 12 `s10_p10_*` and both `s9_p9_*` files satisfy H to 1e-60 or better, including D, which was not imposed for
  the (9, 9) pair.
- The new (9, 9) method from point 2249 does not satisfy H (Z2 and S1 fail). The claim is about known methods; it
  should not be read as "every (9, 9) method has H".
- The file `order10/methods/ref_hairer1982_o10_s11_table2.txt` (refined in the full variables) is off the H/START/END
  structure by about 1e-39 (c_11 - 1 = 7.9e-40). This is harmless, but its "1e-74" describes the residual, not a point
  with exact START/END. `methods/ref_hairer1982_o10_s11_chkB.txt` is refined with START/END exact (residual of the
  stored 80 digits 1e-80, 4.7e-20 from the printed table).

Quote checked [Q]: Hairer 1982, p. 84 (`literature/2-1-83.pdf`) calls a tenth-order method with s = 11 (10
evaluations) an open question and says order 10 with 9 evaluations is very likely impossible. This agrees with NOTES.

## 5. Success-rate table (spot check of the logs, not rerun)

From the logs of the checked runs, I counted SUCCESS and NEAR lines and read starts and times. All agree with the
table in NOTES Section 6 [N]:
- (8, 8) H: 8995 starts, 900 s, 1363 successes.
- (9, 9) H: 2306 starts, 692 successes, 226 candidates.
- (9, 9) square: 3052 starts, 26 successes.
- (10, 11) L: 926 starts, 42 successes, 119 candidates.
- (10, 11) H: 0 successes, 461 candidates.
- (10, 10) H: stopped after start 4200 at 5552 s; 4 successes (1250, 1639, 1659, 2883) and 4 candidates (2033,
  2051, 2624, 3586), of which 6 became method files.
- (10, 10) H + c_9 = c_6: 2731 starts with 3 + 3, plus about 210 starts with 0 + 1.
- (10, 10) La: 2829 starts, best 1.0e-5.
- (10, 10) Lb: about 210 starts.

## 6. Files (this folder)

- `rknlib.py`: reader, SN-trees from the stage equations, residuals.
- `order_resid.py`: residuals by order.
- `ode_orders.py`: ODE tests.
- `refine.py`: Gauss-Newton, rank, kernel, distance, shifts.
- `structH.py`: structure H defects.
- `store_method.py`: writes method files.
- `logs/`: all outputs (ODE, residuals, every refinement run).
- `methods/` (80 digits, headers give source and residual):
  - `s9_p9_full_91_2249_refined.txt`: the new non-H (9, 9) method.
  - `s9_p9_chkB_2249_shift1e-3.txt`: another point of the 2249 family.
  - `s9_p9_chkB_raw483.txt`, `s9_p9_chkB_raw2315.txt`: other points of the 483 and 2315 families.
  - `s10_p10_chkB_1250_shift{1e-3,m1e-3,3e-3}.txt`: three points of the 1250 family.
  - `s10_p10_chkB_2883_shift1e-3.txt`: a point of the 2883 family.
  - `ref_hairer1982_o10_s11_chkB.txt`: Hairer's method refined with START/END exact.

Workstation folder `~/rk_chk_rkn10_b` (cores 40 and 42; every job capped at 16 GB of virtual memory; all jobs
finished). Reproduce, e.g.:

    python3 ode_orders.py M.txt
    python3 refine.py M.txt 10 1200 file --fix c1=0,c10=1,b10=0,d2=0,b2=0 [--shift 1e-3 --seed 1] [--rank 67]

This needs gmpy2 + numpy.

## 7. Open

- Not checked here: the dimension of the other nine (10, 10) families.
- Not checked here: whether c_8 = 2 c_9 - 1 follows from the conditions when c_9 equals an earlier node. It is a
  conjectured mirror of c_3 = 2 c_2 [H].
- Not explained: why 1639 and 2883 share their first four stages.
- Certification is still open, as NOTES says. Note for that step: the families are smooth after START/END are fixed
  (quadratic convergence, constant rank), so an interval Newton certificate on a square subsystem would have to
  impose START/END exactly.
