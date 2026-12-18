# Order 20 with 46 stages: the hybrid both-ends design (S'' + 5 middle + special right end), join and rank count

Date: 2026-12-18. One AI agent, brief `../../prompts/2026-12-18_upper_orders20_22.md`. Not checked by anyone else.
Labels: [P] proved (here: arithmetic on quoted lemmas); [X] exact; [M] modulo a prime; [N] numerical; [Q] quoted (place
given); [C] count; [H] heuristic or hypothesis.
Notation of `../explicit18two/NOTES.md` (N18) Section 2 and `../explicit19two/NOTES.md` (N19): d_k = dim F_k (column
defects, start end), dh_k the same for rows (finish end); U_j, u_j = dim U_j; J = integral from 0; B(g,f) =
int_0^1 g(1-t)f(t)dt. E20 = `../explicit20to22/NOTES.md`. "Special second part": the 20 stages before the chain in the
two-part records of orders 20-22 (E20 Sections 3, 4): one of six isolated openings of type A (11 stages), stages 12'-15'
of orders 7, 8, 8, 8 with a free row of order 9, then 16' (order 8) and 17'-20' (order 9).

**Results.** No method was found. For the *hybrid* design at order 20 with 46 stages (left end S'' of the order-19
record, five middle stages, the special second part of the two-part records as right end; Section 3.2) the join was
derived in a form tested on the 43-stage record (3.3, 3.4), and the parameter count by numerical ranks is
**15 + 8 - 20 = +3** (3.5) [N for the ranks, H for transversality and for sufficiency of the join conditions].
A numerical search for zeros of the 20 join equations found none in about 40 minutes on 16 cores; the best points
have principal-angle cosines of 0.03 (3.6), so it is inconclusive. Orders 21, 22: Section 4.

## 1. Profiles of the records [N]

`../explicit19two/dims.py FILE STAGES KMAX` (110 digits, rank tolerance 1e-60; logs `logs/dims_*.log`). In brackets:
the smallest accepted and the largest rejected pivot.

| record | file | d_1, d_2, ... | dh_1, dh_2, ... | zero weights | gap |
|---|---|---|---|---|---|
| 18, 39 | `s39_p18_realization_first` | 0,1,2,3,5,7,9,13,17,21 | 0,1,2,3,5,7,9,12,16,21 | 2..14 | 3.8e-9 / 1.2e-96 |
| 19, 43 | `s43_p19_realization_first` | 0,1,2,3,5,7,9,12,16,20,25 | 0,1,2,3,5,7,9,12,16,21,25 | 2..16 | 6.6e-19 / 9.4e-83 |
| 20, 47 | `s47_p20_cgpt` | 0,1,2,4,6,8,11,13,17,22,26 | 0,1,2,3,5,7,9,11,14,19,24 | 2,3,4 | 2.7e-13 / 2.8e-65 |
| 21, 52 | `s52_p21_realization_a` | 0,1,2,4,6,8,10,13,16 (then unclear) | 0,1,2,3,5,7,9,11,14 (then unclear) | 2..8 | 1.5e-59 / 6.7e-61: no gap |
| 22, 56 | `s56_p22_realization_a` | 0,1,2,3,5,7,10,12,15,19,23,29 | 0,1,2,3,5,7,9,11,14,19,25,30 | 2,3,4,6 | 5.2e-8 / 2.3e-64 |

The values agree with `../../end_profiles/NOTES.md` (130 digits, checked twice) wherever both exist. The order-21 file
has 80 digits and shows no gap at tolerance 1e-60 from k = 10 on; for it I use the end_profiles values
(d_10 = 21, dh_10 = 19). All five files have bA = b(1-C) to 1e-74 or better.

## 2. Cuts [P, from quoted lemmas; profiles N]

`cuts.py` (log `logs/cuts.log`) pairs every known start end with every known finish end and evaluates the cut bounds
n >= dim E_k + dim hat-F_l, k + l <= p-1 (`writeup/proof/short_proofs.tex`, eq. cut-E with lem:sep; at even p the second
cut uses D(1) and the reflection lemma, as in `../../end_profiles/NOTES.md`; at odd p the extra column of thm:higher):
p = 2q: n >= q+1+d_q+dh_(q-1) and q+1+d_(q-1)+dh_q; p = 2q+1: n >= q+2+d_q+dh_q (and q+2+d_(q+1)+dh_(q-1), quoted from
N19 Section 3). Every record meets one of its cuts with equality (39, 43, 47, 52, 56); the order-22 record has the
pair 54/56, i.e. its finish end (dh_11 = 25) costs two stages at one cut.

**The cuts are not what limits the records.** Pairings of known ends give 36, 41, 44, 49, 53 at orders 18-22 (for
example the start end of the order-22 first part with the finish end of the order-23/24 second parts). These ends
were built for other orders and other K, e, so the cut values say only that the profiles do not exclude fewer stages.
The limiting constraint in every documented case is the parameter count (N18 Section 5, E20 Section 6,
`../../recipe_enum/NOTES.md`, which enumerated all two-part recipes and found 47, 52, 56 as the best [Q]).

## 3. Order 20 with 46 stages

**3.1 S'' + 5 + I alpha (20 stages) [Q].** This is the explicit analog of the DIRK record of order 22 with 47 stages
(`../../dirk/order22b/NOTES.md`: d, dh shifted by one degree are exactly 0,1,2,3,5,7,9,12,16,20 and
0,1,2,3,5,7,9,12,15,19, as N19 Section 5 requires). N19 Section 6: overdetermined by one in the branch where 17'
annihilates J om and s J om (count with a numerical check of the independence of E8, E9 at two points), five tree
equations. Not examined there: 17' or 18' alone with the node of 15' or 16'; g = J^2 om; right ends other than
I alpha. `../../recipe_enum/NOTES.md` Section 5 lists this as the only open both-ends recipe below a record, with count
-1 or 0 [Q]. I did not reexamine these branches.

**3.2 Hybrid: S'' (21) + 5 middle + special second part (20).** Profiles: d_9, d_10 = 16, 20 (S'', Section 1),
dh_9, dh_10 = 14, 19 (special second part, Section 1). Cuts: 11+d_10+dh_9 = 45 and 11+d_9+dh_10 = 46 [P]. The tree
lemma of N18 Section 2 / N19 Section 6 uses only the left end; if it applies here as in 3.1, the nonlinear conditions
are the same five tree equations (sums b t x over the live stages) [H]. The rough counts of the first version of this
note (-3 to +7) are replaced by Sections 3.3-3.5.

**3.3 The join, tested on the 43-stage record [N].** Notation: U^L_j(m) = polynomials (degree <= j, in t) of the
columns of E_j that vanish on the stages 1..m; U^R_j(m) = row polynomials (in s = 1-t) of the rows in hat-E_j that vanish
on the last m stages (`ends.py`, from the tableau alone; Lemma A of `../../growth_measure/NOTES.md`). For a column x in
E_k and a row y in hat-E_l with k+l <= p-1, y.x = B(w_y, P_x), B(w, P) = int_0^1 w(1-t)P(t)dt. So if the left part
(stages 1..m) and the right part (last m' stages) cover all stages, **B(U^R_l(m'), U^L_k(m)) = 0 for k+l <= p-1** is
necessary (supports disjoint). Checks on `search/solutions/s43_p19_realization_first.txt` (`orth.py`, `pc43*.py`):
- u^L_j(21) = 0 for j <= 8, u^L_9(21) = 5, u^L_10(21) = 10; u^R_8(17) = 4. After the middle: u^L_9(26) = 0,
  u^L_10(26) = 5.
- B(U^R_8(17), U^L_10(26)) = 0 to 1.4e-98; without the middle stages (m = 21) it fails (6.7e-3).
- L = U^L_9(21) computed from the header parameters by the Python port of `leftS.jl` (`left.py`) equals the one from the
  tableau (largest principal angle 1.2e-55).
- The node of stage 22 is a zero of det(J L + (t-y) L) (0.622551368171; the other zeros -0.6338, 0, 0.0770, 0.2687).
- Stages 22..26 are moves of order 10 from the left: W = J U^L_9(m-1) + (t-c_m) U^L_9(m-1) lies in U^L_10(m) to 1e-94,
  and u^L_9, u^L_10 drop by one at each stage (4, 3, 2, 1, 0 and 9, 8, 7, 6, 5).
So at order 19 the join is: five middle moves of order 10 (the first at a zero of the determinant, then 1, 2, 3, 4
parameters: 10) and U^L_10(26) B-orthogonal to R = U^R_8(17) (4 x 5 = 20 equations). With the 10 visible parameters of
the I alpha end [Q, N18 Section 5] and the 5 of S'': 5 + 10 + 10 - 20 = 5, **the count of N19 Section 3**.
For the special right end of the 47-stage record (`search/solutions/s47_p20_cgpt.txt`, last 20 stages): u^R_8(20) = 1,
u^R_9(20) = 4 from the tableau (the extra 1 at levels 3-8 appears on both ends of this file and was not examined) and
u^R_8 = 0, u^R_9 = 4 from the construction (`right20.py`).

**3.4 The hybrid join.** After S'': U^L_8 = 0, U^L_9 = L (dimension 5), U^L_10 = V_10. After the special right end:
U^R_8 = 0, R = U^R_9 (dimension 4), U^R_10 = V_10. Five middle moves of order 10 from the left as in 3.3 (10
parameters). Conditions for k+l <= 19: (9,10) gives U^L_9(26) = 0 (automatic after five cuts); (10,9) gives
**U^L_10(26) B-orthogonal to R: 20 equations**; all other pairs are void because U^L_8 = U^R_8 = 0. That these
conditions are also sufficient for order 20 for linear problems is not shown [H]; at order 19 they give N19's count.

**3.5 Counts by rank [N].**
- *Left family* (`rank_left.py`): the map (k, x3, x4, x5, d) -> L has rank 5 (three random points; smallest
  singular value 2.8e-3 to 0.13).
- *Right family* (`rank_right2.py`, two generic points; `rank_right.py` at the record's own stages): the map from all
  parameters of 16'-20' (nodes, functionals in their admissible spaces), the five hidden parameters of the opening and
  the unit dR to U^R_9(20') has rank **8** (gap from 1e-4 to 4e-46). The admissible spaces have dimensions 5, 3, 4, 6, 8;
  all five nodes are free (a free node for 18' also gives u^R_8 = 0, u^R_9 = 4; `chk18b.py`), so the repeated node of
  E20 Section 4 is a condition of the chain of the two-part method, not of the end.
- *Left end and middle* (`rank_mid.py`, two points): the map from (k, x3, x4, x5, d) and the middle parameters to
  U^L_10(26) has rank **15** = 5 + 10 (gap from 3e-3 to 1e-27).
- *All parameters to the join residual* (`hybrid.jac_resid`, one random point, both residuals): rank **23** = 5 + 8 + 10
  (gap from 5e-9 to 9e-22, and from 2e-4 to 2e-20 in the residual of Legendre coordinates).
- The condition is R = Ann_B(U^L_10(26)), a point condition in Gr(4, V_9) (dimension 20): the left side gives a family
  of dimension 15, the right side one of dimension 8. **Expected dimension of the set of joins: 15 + 8 - 20 = +3**
  [N for the three ranks; that the two families meet, and transversally, is H]. For comparison, the same scheme at
  order 19 with 43 stages gives 15 + 10 - 20 = 5 (3.3).
- Hierarchical form [P, short]: after the first two middle stages U^L_10 = V8' is fixed (8-dimensional), and
  Z = V8' cap Ann(R) must have dimension 5 (codimension 5 in the parameters), then the nodes y3, y4, y5 must satisfy
  dim(W_i cap Z) >= 4, 3, 2 (codimensions 4, 3, 2, one node each): 5+8+1+3 - (5+4+3+2) = 3, the same count.

**3.6 Search for zeros [N, negative so far].** `solve.py` (Levenberg-Marquardt) and `solve_tr.py` (trust region),
97 parameters (the middle hyperplanes and the right functionals in ambient coordinates, so that the parametrization
is smooth), split one-sided Jacobian, 50-70 digits, from random starts (left near the 43-stage record, right near
the 47-stage record).
- Positive control (`pc_planted.py`): a planted R (a 4-dimensional subspace of Ann(U) at a random point) is recovered
  from a perturbation of 1e-6 with quadratic convergence (2.9e-13, 1.9e-14, 2.5e-21, 2.5e-30, 2.6e-49 in five steps,
  once the damping starts at 1e-16); from a perturbation of 2% it converges only slowly (1.2e-7 after five steps).
- First residual (entries of P_R G P_U in monomial coordinates): the runs reduced it from about 1e-4 to 2e-8 in 50
  iterations, **but only by sending middle and right nodes to infinity** (nodes 1e6 to 6e8 at the checkpoints of three
  runs); the cosines of the principal angles between B(R, .) and U^L_10(26), the meaningful measure, were still
  (0.999, 0.91, 0.27, 0.03), (0.56, 0.19, 0.01, 0.004), (1.0, 0.89, 0.51, 0.09) (`ckcheck.py`). These runs are
  discarded; the monomial residual is badly scaled and has spurious minima at infinity.
- Second residual (orthonormal shifted Legendre coordinates, `joinres2`): 16 trust-region runs
  (`solve_tr.py`, seeds 61-78, 60 digits, about 40 minutes each, 60-70 iterations) and one Levenberg-Marquardt run
  continued from the best checkpoint. **No zero.** The residual (Frobenius norm of the product of the two projectors,
  at most 2) fell from about 1 to 0.03-0.1 in the best runs and was still falling slowly when the runs were stopped
  (02:41). Largest cosine of the principal angles at the best checkpoints (`ws/ckpt_*_2.txt`): 0.030 (seed 72; left
  k = -0.363, d = 0.176, left end real: e1^2 - 4e2 = 0.21, two real x8; middle nodes -0.377, 0.175, 0.618, 1.762,
  0.0086; right nodes 0.36-0.63), 0.031 (LM from seed 64; one middle node at 45.6, so this run drifts to infinity),
  0.038 (seed 64), 0.071 (seed 70). Three runs stopped with a failure of mpmath's SVD to converge, two at starts with
  too few real zeros of the determinant. So the search is **inconclusive**: it neither found a zero nor shows that
  there is none, and the convergence is linear at best.

## 4. Orders 21 and 22 [H]

No both-ends structure has been studied at these orders [Q, recipe_enum Section 5]. Cuts: the hybrid pairing S'' +
special second part gives 51 at order 21 (12+d_10+dh_10 = 12+20+19, equality) provided d_11 <= 25 for the quoted second
odd cut; at order 22 S'' would need d_11 and the finish end dh_11, and a left end of the S'' type has more tree
equations at order 21 (products of two live defects of degree 10 enter at order 21) [H, not counted]. The two-part
recipes are enumerated (`../../recipe_enum/NOTES.md`): best 52 and 56 [Q]. I see nothing at these orders that is
cheaper to try than the order-20 hybrid.

## 5. What a successor must do

1. Find zeros of the 20 join equations (Section 3.6 gives the state of the search; the best checkpoints are in `ws/`).
   A better solver should use the hierarchical form of 3.5 (first dim(V8' cap Ann R) = 5, then one node per stage)
   instead of one least-squares problem in 97 parameters. Check at a zero that the join
   Jacobian has rank 20 and the visible map rank 23 (`analyze.py`), and that the left end is real (`left_checks`:
   e1^2 - 4e2 > 0, a real x8) and the nodes are separated.
2. Prove or test that the conditions of 3.4 are sufficient: build the tableau. The left end is `halfS.jl` (rows of
   1..21 from k, d, x3, x4, x5 and the hidden w12, w13); the right end is `right20.py` (rows of the reflected 20
   stages); the middle stages and the coupling block follow from the functionals as in `whole` of
   `../explicit19two/build43b.jl` (each right stage's left functional on V_10 must be eta delta_y + sum rho delta_x on
   the live nodes; the left rows must annihilate the live defect t = (1, s2..s5)). Test order 20 for linear problems
   with `linear_series.py` / `forest_random.py` restricted to linear trees.
3. Solve the five tree equations (sums b t x over the live stages, x in F_10) for hidden parameters: r2, r3, x8, x10
   of the opening and the hidden parameters of 16'-20' (the functional components that do not change U^R_9: the
   admissible spaces have 5+3+4+6+8 = 26 dimensions and nodes, of which 8 are visible), w12, w13, c_10 of the left end.
   Then both all-tree tests in 120 digits, and fail at order 21.
4. The same scheme gives counts for other pairings at once: replace `right20.py` by another end (for example the
   right ends of the 52- and 56-stage records for orders 21, 22, with S''-type left ends that reach d_10 = 20), and
   recount 3.4 with the levels of those orders.

## 6. Not done

No method was built. Sufficiency of the join conditions (3.4) is not shown. The tree equations were not treated. The
open branches of 3.1 were not reexamined.

## 7. Files

Laptop (this folder): `NOTES.md`; `cuts.py`, `logs/cuts.log` (Section 2); `logs/dims_*.log` (Section 1); `ends.py`,
`orth.py`, `pc43.py`, `pc43moves.py` (Section 3.3, tableau-based kernels and the join test); `left.py` (port of
`leftS.jl`, L, the order-10 moves, reality checks); `right20.py`, `rank_right.py`, `rank_right2.py`, `chk18.py`,
`chk18b.py` (right end); `rank_left.py`; `hybrid.py` (join residual, Jacobian, LM and trust-region solvers);
`solve.py`, `solve_tr.py`, `cont.py` (searches), `analyze.py` (ranks at zeros), `pc_planted.py` (planted control);
`launch_*.sh` (workstation launchers); `homp.py` (Section 9); `ckcheck.py` (cosines at a checkpoint), `rank_mid.py`; `ws/ckpt_*.txt`
(checkpoints of searches, parameter vectors of `hybrid.py`, one number per line).
Workstation: `~/rk_explicit20both/explicit20both/` (copies of the programs, `out/*.log`, `snap/` checkpoints, PID files;
no `zeros.jsonl`, since no zero was found). No job is running.

## 9. Continued search from the best checkpoints (02:42-03:17) [N]

- Trust-region and LM restarts from the four best checkpoints (8 runs, about 60 iterations): the residual went from
  0.030 to 0.024 (seed 72), 0.031 to 0.032, 0.039 and 0.050; largest principal-angle cosine at the best point
  (`ws/ckpt_2072_0_2.txt`) 0.023 (before 0.030), left end real, nodes finite. Still slowly decreasing; no zero.
- Homotopy r(p) = (1-tau) r(p0) from the same checkpoints (`cont.py`, initial steps 0.05 and 0.01): the Newton
  corrector failed at every step down to 1e-4, so these points are close to stationary points of |r| with r not in
  the range of the Jacobian (near nonzero local minima).
- Homotopy from planted zeros to the real problem (`homp.py`: right kernel R_tau = blend of a planted R* in
  Ann(U^L_10) and the real R, 8 runs): stalled at tau = 0 (the corrector did not converge for steps down to 1e-4).
  This program was not checked further; the failure may be its own.
- So: no zero, and the evidence (stagnation, stationary points) leans against zeros near these starts, but it is not
  a proof of the contrary. All jobs are stopped.

## 8. Incident

At 01:20 a launch script of another session (it had the same name in the shared scratch folder, and my overwrite failed
under noclobber) was copied and started in my workstation folder. It reran `verify_game.py play10_s3.json k9/k10` in
that session's folder (about 20 s, exit status 0) and overwrote its two logs `k9_flint.log`, `k10_flint.log` with the
output of the same command. Reported to the supervisor at once. Launch scripts are now written only inside this folder.
