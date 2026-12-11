# S_eff(7): can 7 explicit stages give effective order 7? Working notes (2026-12-11)

**Status: checked twice (checks/seff7_a, checks/seff7_b); corrections applied** (Section 8).
Research agent, 2026-12-11. Workstation folder `rk_seff7` (cores 60, 62, 63).
Continues `../lower7/NOTES.md` (FINDINGS 185) and `../NOTES2.md`; those files were not edited.

Labels: [P] proved here; [X] exact computation; [M] exact modulo one prime; [N] numerical; [Q] quoted;
[H] heuristic or conjecture. A failed search proves nothing: every negative statement below is a search result with
positive controls, not a proof.

Notation (as in `../NOTES.md`): alpha = character of the method (alpha(t) = b^T Phi(t)), e = exact flow, beta =
conjugating character (beta(.) = 0), effective order p: (alpha*beta)(t) = (beta*e)(t) for |t| <= p. g = beta^(-1)
(g-form g*alpha = e*g, linear in b; `../NOTES2.md` 3.1). "(7, 7)" = 7 stages, effective order 7.
rho_k = 1/(k+1)!. pi_k = c_2 a_32 ... a_(k+1,k) (k = 1..6). A *family* is a set of rooted trees closed under the cuts
of the Butcher product (trunks and pruned pieces stay in the set); the effective-order equations at the trees of a
family involve alpha and beta on the family only, so they are necessary conditions (`famcount.py`). leaves(t) =
number of leaves of t. "VP" = the variable-projection search of `../eosearch2.jl` (beta eliminated, NonlinearSolve
Levenberg-Marquardt, 3000 iterations per start); "ok" = Float64 residual < 1e-10. Check B's terms (its own residual
measure, comparable with ours only in order of magnitude): "candidate" = end point with Float64 residual < 1e-10;
"genuine" = its 256-bit refinement converges quadratically to below 1e-60; "spurious" = the refinement stalls or
cycles near 1e-11.

## 0. Summary

**No proof of S_eff(7) >= 8 and no 7-stage method.** What was learned:

1. **The (7, 7) searches end near a confluent limit with c_2 -> 0 = c_1** [N]. In a chart of explicit methods that
   allows coinciding nodes as finite points (the Newton chart, Section 3), the (7, 7) equations are solved easily,
   but every solution found has c_2 = c_1 = 0 to search precision (52 of 52 solutions; after high-precision
   refinement by check A, 49 of the 52 have |c_2| < 1e-35 and the other three lie near a triple node
   c_1 = c_2 = c_3 = 0, see Section 3), i.e. stage 2 has become a derivative stage f'(y_0) f(y_0). The control
   (6, 6) in the same chart gives both kinds (21 of 64 solutions with distinct nodes). With c_2 held fixed at 0.25 no
   start comes below residual 5.5e-4 (91 starts), against 1e-9..1e-13 for free c_2; check B finds no candidate in
   2,150 starts with c_2 fixed at -0.5, 0.1, 0.25, 0.5 or 1, while the same code finds genuine (8, 7) methods at
   c_2 = 0.25 and 0.5. The earlier near-misses (coefficients growing as the residual falls) look like
   finite-difference approximations of a derivative stage. But the drift to a confluent limit is not special to
   (7, 7): free (8, 7) searches also end near-confluent (check B: median end point |c_2| about 1e-3; 6 candidates in 190
   starts, the 3 refined ones with |c_2| <= 8.3e-4 and all spurious), and with c_2 = 0.1 fixed the best (7, 7) near-misses have another pair of nodes within
   3e-6 of each other. What distinguishes (7, 7) in these data is that fixing c_2 removes all candidates. [H] A
   statement to prove would be "c_2 = 0 on the solution set of the Newton chart", the effective-order analog of the
   conclusion of Butcher's s = p argument; the data do not exclude other confluences (c_i = c_j with i, j >= 2).
2. **Complex solutions** [N]. No complex solution of the full (7, 7) system was found (396 starts of a complex VP
   search, Section 2; check B: 0 in 150 more), while the subsystem on trees with at most 3 leaves has isolated complex
   solutions with distinct nodes (one refined to residual 1.7e-95; Jacobian of full rank; check B found two more). So
   a Groebner basis of that subsystem cannot be [1]. The complex search has low power, though: on the full (8, 7)
   system, where solutions exist, check B's complex search finds 1 genuine solution in 80 starts, and no such control
   was run here. That a Groebner proof can work on the full (7, 7) system is a hope [H], not a consequence of the
   complex search.
3. **Small tree families** [N]. Restricted to the family of trees with at most 3 leaves (29 conditions, 59 trees),
   7 real stages already seem impossible (323 VP starts, no solution; near-misses with growing coefficients; check B:
   300 more starts, 4 candidates, all spurious, with a control at s = 8 that gives candidates in 93 of 100 starts, 3 of 3 refined
   genuine), while
   every smaller family tried has 7-stage solutions easily, including all trees of height <= 3 (30 conditions) and
   the two halves of the order-7 three-leaf trees (22 and 26 conditions). Table in Section 1.
4. **Exact computations** [M]: none decided (Section 4).
5. **Strength of the negative results.** Items 1-3 are searches with positive controls, not a proof. The (8, 7)
   control with c_2 fixed (check B) succeeds at about 1 genuine method per 150 starts, so a rare (7, 7) solution at a
   given c_2 could be missed in 300-450 starts (Section 6, item 6).

## 1. Cut-closed families: which trees already make 7 stages impossible (real searches)

`famcount.py` (counts by the rank of L_n restricted to the family, exact over Q), `export_fam.py` (tree tables),
VP searches with `../eosearch2.jl` (or `eosearch2r.jl` where L_n restricted is rank deficient). All at s = 7, p = 7,
real, initial scale 1. "conds" = number of effective-order conditions through order 7 on the family (per order 1..7).

| family | conds (per order) | starts | ok | smallest max|A, b| among ok |
|---|---|---|---|---|
| all trees (earlier runs, `../NOTES.md` 4) | 49 (1,1,1,2,5,11,28) | 6373 | 0 | - |
| leaves <= 4 | 43 (1,1,1,2,5,10,23) | 122 | 0 | - |
| at most 2 vertices with >= 2 children | 47 (1,1,1,2,5,11,26) | 112 | 0 | - |
| **leaves <= 3** | **29 (1,1,1,2,4,7,13)** | 323 | 1 (max|A,b| = 153, iteration limit: near-miss) | - |
| leaves <= 3, without the order-7 tall tree | 28 | 169 | 8 | 0.76 |
| leaves <= 3 at orders <= 6, leaves <= 2 at order 7 | 19 | 1000 | 960 | 0.78 |
| same plus order-7 three-leaf trees with a vertex of 3 children | 22 | 917 | 839 | 0.70 |
| same plus order-7 three-leaf trees with two branch vertices | 26 | 160 | 69 | 1.41 |
| leaves <= 3 at orders <= 6, tall tree at order 7 | 17 | 660 | 639 | 0.97 |
| height <= 3 | 30 (1,1,1,2,4,7,14) | 375 | 51 | 1.02 |
| branching only at depths 0 and 1 | 30 | 362 | 27 | 1.63 |
| at most one vertex with >= 2 children | 25 | 162 | 64 | 1.37 |
| every vertex has <= 2 children | 24 | 145 | 122 | 1.41 |
| leaves <= 3 and <= 2 children per vertex | 22 | 426 | 405 | 0.84 |
| leaves <= 3 and height <= 4 | 23 | 1061 | 1004 | 0.86 |
| leaves <= 3 and at most one branch vertex | 18 | 1500 | 1422 | 0.95 |
| leaves <= 3 with branching only at depths 0, 1 | 16 | 1178 | 1141 | 1.00 |

Control: the family "branching only at depths 0 and 1" with s = 8 gives 178 ok of 511 (every (8, 7) method solves
every family). The "ok" points with moderate coefficients converge in a few hundred LM steps; they were not refined
in high precision (they are not effective-order-7 methods, only solutions of the subsystem), so they are [N] at
Float64 level only. Check B (own code, joint unknowns A, b, beta) reproduced the condition counts [X] of the rows
"all trees", "leaves <= 4", "leaves <= 3", "height <= 3", and [N]: leaves <= 3 at s = 7, 300 starts, 4 candidates,
all spurious (|c_2| 6e-5..5e-4, max|A, b| 350-1900); height <= 3 at s = 7, 300 starts, 20 candidates, 2 of the 6
refined genuine; leaves <= 3 at s = 8 (control), 93 of 100 candidates, 3 of 3 refined genuine. The negative rows
of the table are search results, not proofs.

Remarks. (a) Counting does not decide: "height <= 3" (30 conditions on 27 parameters) is solvable, "leaves <= 3"
(29) apparently not. (b) The order-7 stability condition (tall tree) is essential: without it, leaves <= 3 is
solvable. (c) Neither half of the order-7 three-leaf trees suffices; both are needed (with the rest of the family).
(d) In Krylov coordinates (basis v_k = A^k 1, in which A is the shift and b^T v_k = rho_k), the elementary weight of a
tree with m leaves is a polynomial of degree m - 1 in the structure constants of the stage algebra, so "leaves <= 3"
is the part of the conditions that is at most quadratic in them [P, elementary]. [H] This may be the right setting for
a hand argument.

## 2. Complex solutions

`cvp.jl` / `cvp_lib.jl`: the VP residual of `../eosearch2.jl` at complex tableaux, LM on real and imaginary parts.
(Bug found and fixed on the way: `../eosearch2.jl` computes alpha(t) = dot(b, Phi(t)), which conjugates b for complex
arguments; `cvp_lib.jl` overrides it with b^T Phi(t). The first complex runs used the conjugated form; for the full
(non-D(1)) mode this is only the substitution b -> conj(b), so their solutions were converted and kept; the D(1) runs
were discarded and redone. Check B confirmed the bug and this reasoning [P], and found the same conjugating
`dot(b, view(Phi, :, t))` in `../eosearch.jl` (`resid!`, line 65) and in this folder's `eosearch2r.jl` (line 110).
No result here is affected: the complex runs used neither (`cvp.jl` goes through the override in `cvp_lib.jl`,
`cref.jl` has its own residual), and for real input `dot` does not conjugate. Do not use `../eosearch.jl`,
`../eosearch2.jl` (line 109) or `eosearch2r.jl` with complex input as they stand.)

| system | starts | complex solutions | remarks |
|---|---|---|---|
| (7, 7), all trees, general | 396 | 0 | best residual 3e-9, max |z| about 500: the same escape to infinity |
| (7, 7), all trees, D(1) | 31 | 0 | |
| (7, 7), leaves <= 3 | 111 + 30 | 2 clean (plus 7 near-infinity) | refined (`cref.jl`, 320 bits): residual 4e-13 -> 1.7e-95 in 4 steps |

The refined complex solution of the leaves <= 3 system (`data/complex_L3_s7_candidates.sol`, first entry; refined by
`cref.jl` in the (A, b, beta) formulation of `../eosearch.jl`, 58 unknowns, 59 equations): Jacobian singular values
bounded below by 6e-5, so the point is isolated [N]; nodes
c = 0, -0.129 - 0.037i, 0.205 + 0.027i, 0.223 + 0.091i, 0.308 + 0.128i, 0.151 + 0.175i, 0.483 + 0.119i (distinct);
max |Im| of A, b = 1.37. So **a Groebner basis of the leaves <= 3 system is not [1]**, and if that subsystem has no
real solution, the reason is real-algebraic [N, H]. Check A refined this point independently to 5.9e-120 (and entry 4
of the file to 1.2e-30, also with distinct nodes and full rank); check B found two further clean complex solutions of
the same subsystem with distinct nodes (refined to about 1e-76), so the subsystem has several [N].

**Power of the complex search** (check B, C3). The full-system rows above have no positive control at s = 8. Check B's
complex search (its own code) on the full (8, 7) system, where real and hence complex solutions exist, gives 3
candidates in 80 starts, 1 of them genuine; most starts end near-confluent. So a complex search of a few hundred starts
finds full-system solutions only rarely even where they exist, and "0 of 396" (check B: 0 of 150) is weak evidence
that the full (7, 7) system has no complex solution. Whether a Groebner basis of the full system is [1] is open [H].

## 3. The Newton chart and the confluent limit

**Chart** [P]. For an explicit s-stage method with distinct nodes (c_1 = 0), let N_k(t) = prod_{l <= k} (t - c_l),
k = 0..s-1 (Newton basis of C[t]/(f), f = prod (t - c_i)), and G_ik = N_k(c_i) (lower triangular, invertible iff the
nodes are distinct). The stage vectors form the algebra C^s = C[t]/(f) (componentwise product = product of
polynomials, Lagrange interpolation). In the Newton basis, multiplication by t is the bidiagonal matrix T with
diagonal c and subdiagonal 1; A becomes Ahat = G^(-1) A G, strictly lower triangular (A maps the ideal of
polynomials vanishing at c_1..c_k into the one vanishing at c_1..c_(k+1)), with first column e_2 (A1 = c = t = N_1);
b becomes bhat = G^T b with bhat_1 = 1. Conversely every (c, Ahat, bhat) with distinct nodes is a method. Elementary
weights: alpha(t) = bhat^T Phihat(t), Phihat(.) = e_1, Phihat([t_1, ..., t_m]) = product in C[t]/(f) of the
Ahat Phihat(t_i), all polynomial in (c, Ahat, bhat); for coinciding nodes they define confluent "methods" (stages that
evaluate derivatives). Same number of unknowns as (A, b) (27 at s = 7). Checked [N]: `test_newton.py` compares the
weights of all 85 trees of order <= 7 with those of A = G Ahat G^(-1), b^T = bhat^T G^(-1) for random data (relative
difference 1e-12; A strictly lower triangular to 2e-16, A1 = c).

**Searches** (`nvp.jl`, VP in this chart; log column "gap" = min |c_i - c_j|):

| case | starts | ok | ok with gap > 1e-6 (distinct nodes) | remarks |
|---|---|---|---|---|
| (6, 6) control | 96 | 64 | 21 | the confluent ones have c_2 = c_1 = 0 |
| (7, 7) | 107 | 52 | **0** | all have c_2 = c_1 = 0 to search precision (48 with |c_2| < 1e-11; 3 with 1.9e-11..8.3e-11; start 107: c_2 = -1.8e-7, near c_3); some also c_3 = 0 or c_6 = c_7 = 1 |
| (7, 7), c_2 fixed to 0.25 | 91 | 0 | - | best residual 5.5e-4 (max |z| = 4.2); no escape to infinity with small residual |
| (7, 7), c_2 fixed, scan | see 3.1 | | | |

Correction from check A (`scan_confluent.py`, stored data `data/newton_s7p7_confluent.sol`): four of the 52 stored
points have |c_2| >= 1e-11 (entries 15, 25, 38 in file order: 8.3e-11, 2.6e-11, 1.9e-11; entry 52 = start 107:
c_2 = -1.83e-7, node gap 1.8e-7 between c_2 and c_3). The header of that file ("All have c_2 = 0") should be read
with this caveat. After high-precision refinement with c_2 free (check A, 50 digits) [N], 49 of the 52 points have
|c_2| < 1e-35 (the first three of the four above refine to |c_2| < 1e-44). The other three (entries 6, 42, 52 =
starts 9, 84, 107) lie near a triple node c_1 = c_2 = c_3 = 0, where the refinement is slow: entries 6 and 52 refine
with c_2 = 0 fixed (to 9.5e-31 and 5.5e-31, with c_3 -> 0), entry 42 (start 84) is undecided. So none of the 52
points is evidence of a solution with c_2 != 0.

[N] (check A, three entries refined to residual about 1e-90 with c_1 = c_2 = 0 exactly, nullity 3) and [H] (in
general): the (7, 7) equations have a positive-dimensional real set of confluent solutions with a double node at 0.
These are not RK methods [P, check A]: each is a scheme with six f-evaluations and one product h f'(y_0) f(y_0) (check A
converted three of them and confirmed their weights with an independent recursion [N]). No solution with c_2 != 0 was
found. The near-misses look like approximations of these confluent solutions with c_2 -> 0 and coefficients of size
1/c_2; along the path that check A tested (c_2 = eps, a_i2 and b_2 scaled by 1/eps, other entries fixed), the
residual is of order eps [N]. Caveat (check B, C1): free (8, 7) searches also drift to small c_2, and with c_2 = 0.1
fixed the best (7, 7) near-misses have another pair of nodes within 3e-6 of each other, so attraction to confluent
limits is a general feature of these searches, and other confluences (c_i = c_j, i, j >= 2) are not excluded.

**Partial chart and where c_2 enters** [P; X for the chart equations; both confirmed by check A with its own
derivation and code]. Only the pair (stage 1, stage 2) needs to be
resolved: write stage vectors as (u_0, u_1, x_3, ..., x_s) with x_1 = u_0, x_2 = u_0 + c_2 u_1 (Newton basis
{1, t} of C[t]/(t (t - c_2))), and use the unknowns ã_i2 = c_2 a_i2 (i >= 3), b̃_2 = c_2 b_2, b_1 + b_2 = 1 - sum_{j>=3} b_j
(`qsys.py` option pn). Then A acts by (u_0, u_1, x) -> (0, u_0, ((c_i - sum_{j>=3} a_ij) u_0 + ã_i2 u_1 + sum_{j>=3} a_ij x_j)_i),
which does not contain c_2, and the product on the pair is (u_0 + u_1 t)(v_0 + v_1 t) = u_0 v_0 + (u_0 v_1 + u_1 v_0 + c_2 u_1 v_1) t.
`test_pn.py` checks in exact rational arithmetic that each of the 92 equations of the (7, 7) g-form system in this
chart equals the corresponding equation of the (A, b) chart at the converted point (difference 0), and the same for
the full Newton chart. Since A maps everything to vectors with u_0 = 0, the pair coordinates of a stage vector Phi(t)
are (0, c_2^(m-1)) for the bushy tree t = [., ..., .] with m >= 1 leaves, (1, 0) for t = ., and (0, 0) otherwise. So
**c_2 enters the equations only through the products ã_i2 c_2^(m-1) = a_i2 c_2^m and b̃_2 c_2^(m-1) = b_2 c_2^m with
m >= 2**, i.e. through the contributions of stage 2 to (A c^m)_i and to b^T c^m. At c_2 = 0 these vanish while the
contributions a_i2 c_2 = ã_i2, b_2 c_2 = b̃_2 stay: stage 2 becomes a derivative stage (it supplies f'(y_0) f(y_0)).
The (7, 7) solutions found all lie in this limit; a genuine method needs c_2 != 0 and ã_32 = c_2 a_32 != 0 (stability
function, `../lower7/NOTES.md` 1.1).

**Local structure at the confluent solutions** [N] (`ndim.jl`, singular values of the 48 x 27 VP Jacobian in the
Newton chart, `data/ndim_s7p7.txt`; Float64 points, unrefined; numerical nullity = number of singular values below
1e-7 times the largest). Counts read from that file: nullity 3 at 11 of the 52 points, 4 to 12 at the other 41
(3: 11, 4: 5, 5: 11, 6: 8, 7: 3, 8: 8, 9: 4, 11: 1, 12: 1). The null space has a c_2 component below 1e-10 at 23 points
(all 11 of nullity 3, 9 of nullity 5, 3 of nullity 6), so there the solution set looks locally like a family inside
{c_2 = 0}, 3-dimensional at the nullity-3 points. At the other 29 points the c_2 component is larger: entry 15 has
2.8e-9 and entry 52 (start 107, the near-triple-node point above) has nullity 9 and c_2 component 1.00 (check A,
correction 2); the remaining 27 have 9e-7 to 8e-2. Larger null spaces are consistent with singular points or with unrefined Float64 data; a
tangent direction there does not imply nearby solutions with c_2 != 0. Check A refined three nullity-3 points
(entries 2, 5, 8) to about 1e-90 and found nullity 3 with c_2 component 0.0 in the full chart [N]. (The earlier text
said "at most of the 52 solutions ... dimension 3" and "c_2 component of 1e-4 to 1e-2"; the stored file does not
support either.) For the (6, 6) control (`data/ndim_s6p6.txt`) the confluent solutions have null
space dimension 6 without c_2 component, and the genuine ones 3 (D(1) type) or 1, as in `../NOTES.md` Section 2.

**3.1 Residual as a function of c_2** [N] (c_2 fixed, Newton chart, `nvp.jl` with fixed c_2; best VP residual over the
starts): c_2 = 0.001: 1.0e-8 (60 starts); 0.003: 9.2e-8 (60); 0.01: 3.0e-6 (25 starts, stopped); 0.25: 5.5e-4 (91).
The best residual falls as c_2 -> 0. The rate is not determined by these data: best-of-search values are only upper
bounds on the minimal residual, and the ratio between c_2 = 0.01 and 0.001 is 300 here but 26 in check B's
partial-chart runs (2.6e-6 and 1.0e-7, 150 starts each, its own residual measure), i.e. between c_2 and c_2^2.
The earlier statement "consistent with a minimal residual of order c_2^2" is kept only as a guess [H]. Two related
data points [N]: at the near-triple-node entry 52 with c_2 fixed at -1e-3 and -1e-5, check A's refinement stalls at
6.0e-7 and 6.1e-11 (about 0.6 c_2^2); along check A's scaling path from three confluent points the residual is of
order c_2. The planned values -0.5, -0.1, 0.03, 0.1, 0.5, 1 were not reached here (scan stopped when the session
ended); check B ran -0.5, 0.1, 0.25, 0.5, 1 (no candidate in 2,150 starts, best residuals 5.5e-5 to 4.6e-4; Section 8).

**Consequence for an exact proof** [H]. In the (A, b) chart the solution set is empty but approached at infinity,
which is the worst case for Groebner bases (and is consistent with every msolve run so far running out of memory).
In the Newton chart the limit points are finite. A proof could be: (i) the ideal I of the (7, 7) equations in the
Newton chart satisfies I + (w c_2 - 1) = (1), with w a new variable (equivalently c_2 is nilpotent modulo I; this is
the hypothesis of item 1 of Section 0 and is untested beyond the searches), which excludes methods with
distinct nodes (they have c_2 = pi_1 != 0 by the stability function); (ii) a separate argument for methods with
repeated nodes (outside the chart). But the chart's equations are dense (up to 4185 terms, degree 16, g-form), so
msolve is unlikely to handle them as they stand. A cheaper variant is the partial chart that only resolves the
pair (stage 1, stage 2): replace a_i2 and b_2 by ã_i2 = c_2 a_i2, b̃_2 = c_2 b_2 and use the divided difference
(x_2 - x_1)/c_2 as the second coordinate of every stage vector; products stay of low degree
((u_0 + u_1 t)(v_0 + v_1 t) = u_0 v_0 + (u_0 v_1 + u_1 v_0 + c_2 u_1 v_1) t modulo t(t - c_2)). Not built.

## 4. Exact computations (msolve and Groebner.jl, modulo P = 2147483629)

Generator `gen_msq.py` (g-form from `qsys.py`, options d1, stab, newton, fam=, fix=var:value, slice=k, rab=, P=);
coefficients reduced modulo P, no parentheses (asserted). `qsys.py` checked [N] by `test_qsys.py`: at the stored
method `../methods/s8_p7_eff_p7s8A_1.txt` with g = beta^(-1) computed independently, all 92 equations of the
(8 stages, p = 7) system vanish to 2.6e-60 and the 66 of the leaves <= 3 family to 1.1e-60; the order-8 system
does not (0.0014).

| input | unknowns / equations | tool | result |
|---|---|---|---|
| (5, 6) negative control (`c56.ms`) | 31 / 43 | msolve -g 1; Groebner.jl | [1] in < 1 s; [1] in 3 s [M] |
| (5, 5) D(1), c_2 = 1/5 fixed, 2 random slices (positive control, `c55d1.ms`) | 16 / 28 | msolve -g 1 | not finished: 5 GB after about 6.5 min, stopped at the end of the session; on the laptop it passed 1.1 GB in 25 s |
| leaves <= 3 family, g-form (`L3s7p.ms`) | 58 / 66 | msolve -g 1, 64 GB cap | stopped by me at 29.8 GB after 9 min CPU (no result; the system has complex solutions anyway, Section 2) |
| (7, 7) D(1), c_2 = 3/7 fixed (`s7p7d1_c2fix.ms`) | 45 / 98 | msolve -g 1, 32 GB cap | stopped at the end of the session at 9.6 GB after 2.5 min, no result |

A first launch of the last row used an outdated copy of `gen_msq.py` on the workstation that ignored `fix=`, so it ran
the plain D(1) system; it was stopped after 1 minute and the inputs were regenerated (the wrong files are kept as
`*.WRONG_unfixed.ms`). So **no formulation tried here lets even the small positive control finish**; by the rule of
the brief, the g-form (with or without c_2 fixed) is not usable for msolve. The fixed-c_2 idea was motivated by 3.1:
with c_2 fixed at 0.25 the system seemed to have no near-solutions at infinity, which should help a Groebner
computation, but the controls show the g-form is too expensive regardless. (Check B qualifies the motivation: with
c_2 fixed at -0.5 its best near-misses do escape, max|A, b| up to 3.7e3, and at c_2 = 0.1 they have another pair
of nodes within 3e-6 [N].)

## 5. Files

In this folder: `qsys.py` (g-form system over Q; families; Newton chart), `gen_msq.py` (msolve input), `famcount.py`
(families, counts, closure test), `export_fam.py` (tree tables for the Julia searches), `eosearch2r.jl` (copy of
`../eosearch2.jl` allowing rank-deficient L_n), `cvp_lib.jl`, `cvp.jl` (complex VP), `cref.jl` (complex refinement),
`nvp.jl` (Newton-chart VP, optional fixed c_2), `nearmiss.jl` (dump near-miss tableaux; not used), `gb.jl`
(Groebner.jl driver), `invariants.py` (conditions in terms of alpha on a family, beta eliminated), `csearch.py`
(first complex LM in Python; too weak, superseded by `cvp.jl`), `test_qsys.py`, `test_newton.py`,
`data/complex_L3_s7_candidates.sol`.
Workstation `rk_seff7/runs/`: all logs (`vp_*.log`, `cvp_*.log`, `nvp*.log`, `c2scan_*.log`), `ms/` (msolve inputs,
outputs, logs), `pids.txt`.
Methods stored by check B (not by this session), in `../../checks/seff7_b/methods/`: four (8, 7) methods with c_2
fixed (`s8_p7_eff_chkB_c2q_36.txt`, c_2 = 1/4; `s8_p7_eff_chkB_c2half_s35.txt`, c_2 = 1/2;
`s8_p7_eff_chkB_c2A9_s53a.txt` and `s8_p7_eff_chkB_c2A9_s53b.txt`, c_2 = 0.3213), four (6, 6) methods with c_2 = 1/4
(`s6_p6_eff_chkB_c2q_s21_{2,4,6,8}.txt`), each rechecked by check B in 150 digits (residuals 5e-66 to 1e-76) [N];
`methods/subsystems/` there holds solutions of subsystems only, not effective-order methods.

## 6. What is open, and suggested next steps [H]

1. **Target statement**: on the solution set of the (7, 7) equations in the partial chart (Section 3), c_2 = 0.
   Equivalently, the effective-order conditions force a_i2 c_2^m = 0 and b_2 c_2^m = 0 for m >= 2 while
   a_32 c_2 != 0. This is the same kind of conclusion as Butcher's s = p argument (c_2 = 0 contradicts the
   stability function), but it must come from trees whose first branching is at the root or its child
   (`../NOTES2.md` 3.2) and, over the reals, may already come from the trees with at most 3 leaves (Section 1).
   This target is a hypothesis drawn from searches that are attracted to confluent limits in general (check B, C1);
   it would not exclude solutions with other coinciding nodes (c_i = c_j, i, j >= 2), which need their own argument.
2. A hand or computer-assisted argument could expand the equations in eps = c_2 around the 3-dimensional
   confluent family. The data do not fix how the minimal residual scales with c_2 (Section 3.1), so they do not say
   at which order in eps the obstruction appears. This would be a local statement only.
3. For Groebner bases: the g-form is too expensive even on controls. Before more memory, find a formulation with
   fewer unknowns in which (5, 5) and (6, 6) controls finish (e.g. b eliminated through the stability equations in
   Krylov coordinates, or the conditions restricted to leaves <= 4 if that family has no complex solutions; its
   complex search was started and stopped after 32 starts without a solution).
4. The confluent (7, 7) "methods" (6 stages plus f'(y_0) f(y_0)) are a side result [N]; check A refined three of them
   to about 1e-90 and confirmed their weights in the derivative form (Section 3). They are not RK methods.
5. Not done here: complex search of the D(1) case beyond 31 starts; a complex search with a positive control at
   s = 8 (check B did one, Section 2). Real searches in the partial chart were done only by check B (Section 8).
6. The negative search results (Sections 0, 1, 3) are searches with positive controls, not a proof. Check B's (8, 7)
   control with c_2 fixed succeeds at about 1 genuine method per 150 starts, so a rare (7, 7) solution at a given
   c_2 could be missed in 300-450 starts, and only a few values of c_2 were tried.

## 7. Jobs

All jobs of this session on the workstation were stopped by their recorded PIDs at the end (`rk_seff7/runs/pids.txt`);
cores 60, 62, 63 are free. Three Julia searches had survived SIGTERM and were stopped with SIGKILL. The (5, 5) D(1)
control of the earlier session (msolve PID 710736, not mine) was still running at about 26 GB after 10 h; not touched.

## 8. Checks

- **Check A** (`../../checks/seff7_a/CHECK.md`, 2026-12-11; own code, focus on the exact and proved parts): holds
  with corrections. Confirmed: the Newton chart is an exact change of variables for distinct nodes [P, X]; c_2 enters
  the partial chart only through a_i2 c_2^m and b_2 c_2^m, m >= 2 [P, X]; the complex solution of the leaves <= 3
  subsystem refines to 5.9e-120, distinct nodes, full-rank Jacobian [N]; three stored confluent points refine to about
  1e-90 with c_1 = c_2 = 0, nullity 3, and are schemes with one derivative evaluation, not RK methods [N, P].
  Corrections applied: (1) four stored points have |c_2| >= 1e-11, one of them (start 107) 1.8e-7; after refinement
  49 of 52 have |c_2| < 1e-35, three lie near a triple node (Sections 0 and 3); (2) the null-space remark omitted
  entry 52 (c_2 component 1.00) and entry 15 (2.8e-9) (Section 3; while applying this I also found that the stored
  file does not support "nullity 3 at most points" or "c_2 component 1e-4 to 1e-2", and rewrote the paragraph from
  the file's counts); (3) the refined complex point was computed in the (A, b, beta) formulation, not the g-form
  (Section 2).
- **Check B** (`../../checks/seff7_b/CHECK.md` and `NOTES.md` there, 2026-12-11; own code with joint unknowns
  (A, b, beta), about 2.5 core-hours of searches): holds with corrections. Reproduced [N]: (7, 7) with c_2 fixed at
  -0.5, 0.1, 0.25, 0.5, 1 gives no candidate in 2,150 starts, while the same code finds genuine (8, 7) methods at
  c_2 = 0.25, 0.5, 0.3213; free (7, 7) near-misses with c_2 -> 0 and large coefficients; complex solutions of the
  leaves <= 3 subsystem (two more), none for the full (7, 7) system in 150 starts; family counts [X]. Corrections
  applied: C1, the drift to a confluent limit is not special to (7, 7), so "c_2 = 0 on the solution set" stays [H]
  and other confluences are not excluded (Sections 0, 3, 6); C2, "minimal residual of order c_2^2" is not determined
  by best-of-search values (Sections 3.1, 6); C3, the complex search has low power (1 genuine in 80 starts on the
  full (8, 7) system), so a Groebner proof on the full system is a hope [H] (Sections 0, 2); C4, the conjugating
  `dot` is also in `../eosearch.jl` (line 65) and `eosearch2r.jl` (line 110), no result affected (Section 2); and the
  negative results are searches with positive controls, not a proof (Sections 0, 6). New methods stored by check B:
  Section 5.
