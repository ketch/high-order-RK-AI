# Diagonally implicit methods with fewer stages than the best known ones, orders 10 to 20

Date: 2026-12-08. Status: one improved count (order 19), numerical in high precision. The coefficients passed a separate series test (`../../checks/moderate_dirk/series_test.py`); the construction was not checked independently, not peer reviewed. Work was stopped in the middle; Section 6 says how to continue.

**Update 2026-12-11:** superseded: DIRK methods of order 19 with 36 stages (FINDINGS 104, `../../dirk/order20/`) and of order 20 with 41 (FINDINGS 64, `../dirk2/`), 40 (FINDINGS 111) and 39 stages (FINDINGS 125, `../../dirk/order20c/`) were found later, all numerical. Of the next steps in Section 6, the order-20 method with 41 stages was built in `../dirk2/`; order 19 was not certified (an existence proof for the 36-stage method is a Medium item of `../../../FUTURE_TASKS.md`).

Labels: [P] argument given here, not checked by anyone else; [N] numerical, multiple precision; [X] computed exactly modulo a prime; [F] floating point; [Q] quoted from D. K. Zhang, `dzhang314/RKResearch` (AI-generated, not peer reviewed; read 2026-12-08 at revision d78e242d); [C] conjecture or count of parameters.
Credit: the seeds, the end blocks, the cross block and the replacement of copied stages are Zhang's. His programs were read and re-implemented, not run. Linearization about a dense predictor: M. Moenius, doi:10.5281/zenodo.24887326. Useful orders and adding a stage: `../../dirk/upper/NOTES.md` (below UPPER).

## 1. Results

1. **[N] A real DIRK method of order 19 with 37 stages** (Zhang [Q]: 38; lower bound 33). File `methods/order19_37.txt`, 65 digits. It is his end block with 15 stages [Q, rebuilt] and a new first block with 22 stages instead of 23. The first block starts from his later 11-stage method of order 10, which his order 19 method (from a 14-stage method of order 11) did not use.
2. [C] **The same count gives 41 stages at order 20** (Zhang: 42): first block with 23 stages and six marks, with his end block of 18 stages. *Not built.* No first block of this kind was found in the short runs so far, and the end block is not yet implemented in multiple precision.
3. Nothing else is beaten. SDIRK: only read, no new construction.

Verification of 1 (`check_file.py`, from the file only, 60 digits): power series in h for two random nonlinear systems in dimension 2, whose vertices have any number of children: defects at most 2e-41 (relative) through order 19, 1.4e-8 and 3.3e-5 at order 20. All rooted trees through order 12: at most 8e-44. Changing one entry by 1e-6 with the row sum kept gives visible defects from order 3 on.
**Not certified:** (a) not all trees of orders 13 to 19 were tested one by one; the series test uses one random combination per order and system. (b) The coefficients are roots of polynomial systems found by Newton's method. The 20 equations for the first block have a nonsingular Jacobian in 20 unknowns (norm of the inverse 5.6e8, residual 6e-76 [N]); the one equation for the grid has derivative -0.0012 there. An interval Newton step would prove existence of a real algebraic solution; it was not done. (c) The order proof of the join is Zhang's (`rk_first_overlap_primal_dual_gluing_20261123.md`), read but not checked line by line.

DIRK at p = 10: 11 stages over the reals, 12 over the rationals [Q]. His page `upper-bounds/README.md` still lists 12; `upper-bounds/real-algebraic/README.md` and `research/causal-profile-reduction/dirk-order10-eleven-real-algebraic.md` give 11. I rebuilt this method from his exact coefficients: all 1205 trees through order 10 hold to 2e-54, order 11 fails [N, `seed10.py`].

## 2. Structure of Zhang's DIRK methods in our terms

Notation: P_j polynomials of degree <= j; a row has order j as in UPPER; E_x: f -> f(x); I_x: f -> integral over [0,x]; *front k*: all functionals on P_k belong to rows of order k. A stage is *useful* at order j if it adds a functional of order j.

A method of order p = k1+k2+3 consists of a **first block** (nonlinear sense, front k1) and a reversed **end block** (linear sense, front k2).
- First block: a method of classical order P on [0,a] (*seed*); its result as a stage (so E_0, E_a and int t^i, i <= P-1-j, are rows of order j); *steers* (rows delta_s - m, m on the added stages only); *targets* = evaluation stages of order k1+1. The stages with an evaluation of order k1+1 are the m1 *marks* (a is one of them if P > k1).
- End block: the same with linear seeds. For m2 nodes u the mean of the stages at u is an evaluation row of order k2+1.
- All K = m1+m2 inner nodes are the inner nodes of a quadrature rule with nodes 0 and 1: t(1-t)Pi_K orthogonal to P_D, D = k1+k2-K. This leaves **2K+2-p free parameters** (K = (p-2)/2: Lobatto, none). Every stage of the end block has its node in the grid. The stages of the first block that are not marks have weight 0 and free nodes.
- Cross block (E J - T E)Pi_f; copies of the marks in the second part have the same rows as the marks and are removed.

| p | k1, k2 | K | first + end block [Q] | end block seed |
|---|---|---|---|---|
| 16 | 7, 6 | 7 | 15 + 12 | order 6, 5 stages, symmetric nodes on [0,1] |
| 17 | 7, 7 | 8 | 15 + 15 | linear order 8, 8 stages |
| 18 | 8, 7 | 9 | 19 + 15 | same |
| 19 | 9, 7 | 9 | 23 + 15 (**here 22 + 15**) | same |
| 20 | 9, 8 | 10 | 24 + 18 | linear order 9, 10 stages |

The files with his first blocks for p = 17 to 20 are not in the archive; the counts are from `lower-bounds/conditional/dirk_raw_null_reciprocity_sharp_fixed_two_ended_frontiers_p16_to_p20_20261124.md`. The splits for p = 14, 15 ((6,5) and (6,6) or (7,5)) are my guess from the counts.

**Useful orders [X, `profile.py`]** of the end block with front 7 (stage 1 has all orders): stages 2 to 7 implicit, [1,2] [2,3] [3,4] [3,4] [4,5] [5,6]; stages 8, 9 explicit at the end of the seed interval, [4..7] and [5..8]; stages 10 to 15 implicit, [5,6] [6,7] [6,7] [7,8] [7,8] [7,8]. An implicit stage has at most two useful orders (UPPER, Lemma 1), and here each has exactly two. So the savings come only from the two explicit stages at the end of the seed.

**Counting rule [C]** (necessary if all added stages are doubles; attained in all cases seen). From a seed of order P the functionals missing at order j are miss_j = j+1 - (2+P-j) for j <= P. The m-1 targets are useful at [k,k+1]; steers: x_k = miss_k-(m-1), x_{j} = max(0, miss_j - x_{j+1}) for j < k. Stages: (seed) + 1 + sum x_j + (m-1). Results n(k,m), seed in brackets:
n(6,3) = 12; n(6,4) = 13; n(7,4) = 15 [8 in 8]; n(8,4) = 18, n(8,5) = 19 [10 in 11]; **n(9,5) = 22, n(9,6) = 23 [10 in 11]** (with 11 in 14: 23, 24 [Q]); n(10,5) = 26 [12 in 15].

## 3. The first block with 22 stages

Seed order 10, then added stages of orders 7, 8, 8, 9, 9, 9 (steers) and 10, 10, 10, 10 (targets). Conditions for an added stage s of order o with node x, diagonal kappa, r = delta_s - m, F(f) = f(x) - sum m_i f(x_i):
 (S1) m(C-x) is a combination of rows of added stages of order >= o-1; (S2) F((J-kappa)f), f in P_{o-1}, is a combination of the available functionals of order o-1.
Then A_s = g + mA + kappa(delta_s - m), g the row of (S2) (UPPER, Lemma 2'; all supports have stage errors of valuation >= 8, so the nonlinear sense needs orders <= 15).
Equations after elimination: 1+2+1+3+2+1 for the steers, 4+3+2+1 for the targets, 20 in all; 28 unknowns (6 nodes, 10 kappas, 12 coefficients). **Only the functionals of the seed enter, so parameters of the seed do not help.**
`prefred.py` solves (S2) of the steers exactly by small eigenvalue problems. 14 parameters and 6 equations are left. One solution in 112 random starts (50 s) [F]. The coefficients are large (max |a_ij| = 8.8e4); no optimization.

## 4. What was tried and failed

- **Order 18 with 33 and order 20 with 40 stages** would follow from end blocks on the exact Lobatto grid (K = 8, front 7, 15 stages; K = 9, front 8, 18 stages). The grid has no free parameter there.
  - [X, one random point modulo 2003, `tangent.py`] At his type of end block with front 7, the nodes satisfy exactly one condition, also if all entries may vary; at fixed nodes there remain 5 trivial parameters (mixing stages with equal nodes) and 1 true one.
  - [F] The 10-stage linear seed of order 9: two conditions on the nodes (9 parameters, rank 7 on 9 nodes).
  - [F] The seed condition for front 7 does not vanish for any assignment of the 8-point grid to the seed (`tmp/t8.py`, all choices with distinct nodes, real square roots and |a_ij| < 1000; smallest value 1.8e-12, an exact zero would be near 1e-17).
  - [F] A different first part (9-stage linear seed of order 8 with one more row of order 6): about 13,400 random starts with free nodes, 15,600 on the Lobatto grid, and 1,052 starts near his seed gave nothing (`block.py`, `tmp/t11.py`). Evidence only.
  - If the end block starts with an explicit stage and has exactly 5 rows of order k2+1, these must be evaluations at 5 nodes: for such a row delta_1 = rho q(C) with deg q <= 4. So nodes off the grid are not possible with these dimensions. [P, sketch]
- Order 19 as (8,8) with 19+18: K = 9 has one parameter, the end block needs two conditions.
- Using the rows int t^i of the seed of the first block as functionals of order k1+1: this forces marks to be Lobatto nodes of [0,a], which is overdetermined by 2 or more.
- Random starts on a whole end block: ill-conditioned, no success (`core.py`).
- [N] Family of 11-stage methods of order 10 at Zhang's method: dimension 6, rank 6 on the 11 nodes (`seedfamily.py`).

## 5. SDIRK (read only)

Zhang's p = 16 and 17 methods (38 = 16+16+8-2, 43 = 20+16+9-2) have the same two-block form: a nonlinear first block with the minimal number floor((k+2)^2/4) of stages of a linear system with front k (16 at k = 6, 20 at k = 7), an end block with front 6 (16 stages), one copy per remaining node, and two copies removed. Here both ends start with an implicit stage, and the last degree is matched by a triangular correction among the copies (a bilinear condition), not by a Lobatto grid. His counts equal our *linear* counts (UPPER) for p = 10..18 and are larger by one at p = 19, 20 (54, 59 against 53, 58). So **p = 19, 20 are the places to look**: a nonlinear first block with front 8 (25 stages; his p = 18 count of 48 suggests that he has one; I did not see it) joined to a linear end block as in our matched joins. Not tried.

## 6. Next steps

1. **Order 20, 41 stages.** (a) First block: `prefred.py 20`, steers of orders 7, 8, 8, 8, 9, 9, five targets, marks 1-Y_i, i = 0, 3, 4, 5, 6, 7 of his K = 10 grid (`zseeds.Z33[2:12]`). Equations for the targets 4+3+2+1 = 10; parameters left by the steers: 6 nodes plus coefficients (printed as `Red.N`). (b) End block with 18 stages in multiple precision: the seed is `zseeds.word9` (tested [F]: linear order 9). It must be refined with the 33 equations `total33` in his replay file, then 11: second endpoint stage, 12: helper at y = 1, 13 to 15: steers at Y3, Y5, Y0 (the first explicit), 16 to 18: targets Y2, Y1, Y8. Then `assemble.join` as in `build19.py`.
2. Certify order 19: interval Newton for the 20 equations and the grid equation; all trees through order 19 in a compiled program; a solution with smaller coefficients.
3. Explicit stages with three useful orders among the added stages. [C] Order 20 with 40 stages (first block with 22 stages and 6 marks): one explicit target useful at [8,9,10], steers [6,7], [7,8], [7,8], [8,9], [8,9]. I count 5+3+2+1 = 11 equations and 9 parameters, so two are missing. Order 19 with 36: 7 equations, 4 parameters. These would need another source of good rows, for example rows b(C-x)^{-1} of a seed whose stages with nonzero weight have small errors (Zhang uses such rows for seeds of odd order).
4. An end block on the Lobatto grid with a chronology other than his, see Section 4.
5. SDIRK at p = 19, 20, see Section 5.

## 7. Files, commands, jobs

Run in this directory, one core, under a minute and 1 GB each:

    python3 seed10.py                                              # Zhang's order 10 method, all trees
    python3 zseeds.py                                              # his linear seed of order 8 on both grids
    (cd tmp && python3 ../prefred.py 19 0 50)                      # first block for order 19 (random starts)
    python3 build19.py methods/prefix19.json 80 NEWFILE            # builds the method; NEWFILE must not exist
    python3 check_file.py methods/order19_37.txt 19 12 60          # check from the file only
    python3 seedfamily.py                                          # dimension of the order 10 family
    (cd tmp && python3 t6.py 1 && python3 ../profile.py core8_mod.npz 9 && python3 ../tangent.py core8_mod.npz 7 8,12,13,14)

`endblock.py`, `assemble.py`, `refine.py`, `prefix.py`, `mpla.py`: construction. `trees.py`, `series.py`: tests. `coremod.py`, `fp.py`: end blocks modulo a prime. `extend.py`: the same in floating point. `data/zhang_dirk10_11.json`: his exact coefficients. `tmp/`: scratch, with copies of the pages read in `tmp/zh/`.

**Workstation**, folder `rk_moderate_dirk` in the home directory, cores 60 to 63, started 2026-12-08, each stops by itself after 1500 s: `prefred.py 19` (PIDs 2590393, 2590395; logs `pre19_60.log`, `pre19_61.log`) and `prefred.py 20` (PIDs 2590398, 2592843; logs `pre20_62.log`, `pre20b_63.log`). Solutions are written to `prefix19_*.json` and `prefix20_*.json` there. The `block.py` runs (`b98*.log`) are finished without success.
