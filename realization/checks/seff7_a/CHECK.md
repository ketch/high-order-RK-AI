# Check A of `effective_order/seff7/NOTES.md` (S_eff(7): Newton chart, confluent solutions, complex solutions)

Checker A, 2026-12-11. Focus (from the brief): the exact and proved parts, and the chart. I did not edit the checked
file. All code here is my own (`chk_lib.py`, written from the checked definitions in `../../effective_order/seff6/NOTES.md`,
Section 1); no code from the seff7 folder is imported. I ran the author's `test_pn.py` once only to reproduce its output.

Labels: [P] proved here (argument given); [X] exact computation; [N] numerical; [Q] quoted; [H] heuristic.

## Verdict

**Holds with corrections.** Parts (a), (b), (d) hold as stated. Part (c) holds for the entries I examined in
detail, but two statements about the stored data are wrong as written (see Corrections): not all 52 stored solutions have
|c_2| < 1e-11 (four do not; one has |c_2| = 1.8e-7 and does not refine with c_2 free), and the remark that the null
space at singular points has a c_2 component "of 1e-4 to 1e-2" omits that entry (component 1.00 in the author's own
`data/ndim_s7p7.txt`). Neither correction changes a conclusion of NOTES.md.
For the three entries examined in detail the confluent points refine to residual about 1e-90 with c_1 = c_2 = 0 exactly,
and they are methods with one derivative stage h f'(y_0) f(y_0), not RK methods; RK methods approaching them have
coefficients of size 1/c_2 and, along the path I tested, residual of order c_2 (Section (c)).

## Setting and conventions used

- Trees as canonical nested tuples; product of characters (a·b)(t) = a(t) + sum over nonempty parent-closed S of
  b(t|S) prod_C a(C) (seff6/NOTES.md eq. (1), "a first, then b"); effective order p: E(t) = (d·alpha)(t) - (e·d)(t) = 0
  for |t| <= p with d(.) = 0 [Q, seff6/NOTES.md Section 1, checked twice; Butcher and Sanz-Serna 1996, eqs. (7), (8), (14)].
  By NOTES.md's definition (g = beta^(-1), g·alpha = e·g) this is the author's "g-form" with g = d; I did not use their
  equations.
- Library tests (`test_chart.py`) [X]: tree counts 1, 1, 2, 4, 9, 20, 48; the product formula equals the composition of
  RK tableaux (3 random rational pairs, all trees of order <= 6); E(t), |t| <= 7, does not depend on d on order-7 trees.
- Positive and negative controls of the effective-order evaluation (`check_d.py control`) [N]: at the stored 480-bit
  method `effective_order/methods/s8_p7_eff_p7s8A_1.txt` my residual max |gamma(t) E(t)| over |t| <= 7, with d found
  by my own order-by-order least squares, is 2.1e-118 (all 85 trees) and 3.3e-118 (leaves <= 3); after changing one
  coefficient by 1e-3 it is 4.2e-3. Positive control of the Newton-chart code (`check_c.py control66`) [N]: five (6, 6)
  solutions with distinct nodes from `data/newton_s6p6.sol` refine to 1e-42..1e-47 with c_2 = -0.176, -0.119, 0.663,
  0.843, 0.058, and the same points converted to (A, b) give the same residual in the (A, b) code.
- Refinement (`refine.py`): unknowns (method coordinates, d on trees of order 2..6 of the family), equations gamma(t) E(t)
  for trees of order 2..7 of the family; Levenberg-Marquardt with mu = ||r||^2 in mpmath, central-difference Jacobian at
  the working precision (error about 10^(-2 dps/3)).

## (a) The Newton chart is an exact change of variables for distinct nodes: holds

[P] Let nodes c_1 = 0, c_2, ..., c_s be distinct, f = prod (t - c_i), N_k = prod_{l <= k} (t - c_l), G_ik = N_(k-1)(c_i).
Evaluation at the nodes, P -> (P(c_1), ..., P(c_s)), is an algebra isomorphism C[t]/(f) -> C^s (componentwise product;
Chinese remainder theorem), and in the Newton basis its matrix is G. G is lower triangular (N_(k-1)(c_i) = 0 for i < k)
with diagonal entries N_(i-1)(c_i) = prod_{l < i} (c_i - c_l) != 0. Put Ahat = G^(-1) A G, bhat^T = b^T G. Since G e_1 = 1
(N_0 = 1), induction over trees gives Phi(t) = G Phihat(t), with Phihat(.) = e_1 and Phihat([t_1..t_m]) the algebra
product of the Ahat Phihat(t_i); hence b^T Phi(t) = bhat^T Phihat(t) for every tree. Structure: if v vanishes at
c_1..c_k, then (A v)_i = 0 for i <= k + 1 (A is strictly lower triangular), so Ahat maps span(e_(k+1), ...) into
span(e_(k+2), ...): Ahat is strictly lower triangular; A 1 = c = (N_1(c_i))_i gives Ahat e_1 = e_2; bhat_1 = b^T 1 = 1.
Conversely, for any strictly lower triangular Ahat with first column e_2 and any bhat with bhat_1 = 1, A = G Ahat G^(-1)
is strictly lower triangular (product of lower, strictly lower, lower triangular matrices), A 1 = G Ahat e_1 = G e_2 = c,
and b^T 1 = bhat^T e_1 = 1. Unknown count 6 + 15 + 6 = 27 = 21 + 6. So the chart is a bijection between explicit
7-stage methods with distinct nodes (c_1 = 0) and the chart points with distinct nodes, and the elementary weights,
hence all effective-order equations, agree.

[X] `test_chart.py`: 8 random rational points at s = 7 (4 in each direction), weights of all 85 trees of order <= 7 equal
exactly; all structural claims above hold exactly. My Newton-chart weights are computed by multiplying polynomials in
the monomial basis and reducing modulo f (valid also for coinciding nodes), independently of the author's code.
Reproduction of the author's check: `test_pn.py` prints difference 0 for both the partial and the full Newton chart
(92 equations each).

## (b) How c_2 enters the partial chart: holds

[P] My derivation. Write stage vectors as (u0, u1, x_3, ..., x_7) with x_1 = u0, x_2 = u0 + c_2 u1, and use
at_i = c_2 a_i2, bt = c_2 b_2, b_1 + b_2 = 1 - sum_{j>=3} b_j. Then A(u0, u1, x) = (0, u0, y) with
y_i = (c_i - sum_{j>=3} a_ij) u0 + at_i u1 + sum_{3<=j<i} a_ij x_j (because a_i1 + a_i2 = c_i - sum_{j>=3} a_ij), and
b^T(u0, u1, x) = (1 - sum_{j>=3} b_j) u0 + bt u1 + sum b_j x_j; neither contains c_2. Every A Phi(t) has u0 = 0 and
u1 = u0(Phi(t)) = [t = .]. The pair part of a componentwise product is the product modulo t(t - c_2) in the basis {1, t},
so the pair part of Phi([t_1..t_m]) is (0, c_2^(m-1)) if all t_i = . (bushy tree with m leaves) and (0, 0) otherwise;
Phi(.) has pair part (1, 0). Hence c_2 enters alpha(t) only through at_i c_2^(m-1) = a_i2 c_2^m (in stage i >= 3) and
bt c_2^(m-1) = b_2 c_2^m, m >= 2, as claimed; the effective-order equations depend on the method only through alpha.

[X] `test_partial.py` (sympy sparse polynomials over Q, 85 trees, s = 7): the weights of the (A, b) tableau with
a_i2 = at_i / c_2, b_2 = bt / c_2, a_i1 = c_i - a_i2 - sum a_ij, b_1 = 1 - b_2 - sum b_j, reduced modulo c_2 w - 1
(w = 1/c_2), contain no w (they are polynomials in the chart unknowns); they equal, for all 85 trees and for all
stage entries (A Phi(t))_i, i >= 3, the closed form above with symbols S_m substituted by c_2^(m-1); the closed form
contains no c_2, and every monomial with some S_m also contains an at_i or bt. Negative control: substituting
S_m = c_2^m instead makes 38 weights differ.

## (c) Stored confluent (7, 7) solutions

Data: `data/newton_s7p7_confluent.sol` (52 entries, layout z = [c_2..c_7, Ahat rows 3..7 cols 2..i-1, bhat_2..bhat_7],
c_1 = 0, Ahat e_1 = e_2, bhat_1 = 1). All evaluation with my Newton-chart code (polynomial algebra modulo f, valid for
coinciding nodes) and my effective-order residual; d is not stored, I fit it myself.

**Three entries in detail** (`check_c.py detail 2 5 8`, 90 digits; entries numbered in file order; entry 2 = start 2,
entry 5 = start 5, entry 8 = start 15; chosen because c_3..c_7 are distinct and away from 0) [N]:

| entry | stored c_2 | residual at stored point (d fitted) | c_2 free: refined residual, c_2 | c_2 = 0 fixed: refined residual | min gap among 0, c_3..c_7 |
|---|---|---|---|---|---|
| 2 | 1.8e-13 | 7.5e-14 | 3.6e-90, c_2 = -1.3e-90 | 7.7e-90 | 0.144 |
| 5 | -8.9e-15 | 9.0e-14 | 1.4e-88, c_2 = -1.1e-89 | 2.2e-88 | 0.040 |
| 8 | -3.8e-14 | 9.2e-14 | 1.9e-87, c_2 = 1.3e-87 | 5.2e-87 | 0.086 |

Each refinement converges quadratically in 3 Levenberg-Marquardt steps. So these three points are (numerically) solutions
of the (7, 7) effective-order equations in the Newton chart with c_1 = c_2 = 0 exactly, and with c_2 free the refinement
drives c_2 to 0 together with the residual. At the c_2 = 0 points the 84 x 63 Jacobian of the full chart has exactly
3 singular values at the noise level (6.4e-13) and the next is 2.5e-3 to 6.2e-3: nullity 3, and the null space has no
c_2 component (0.0), as stated in NOTES.md Section 3 ("locally a 3-dimensional family inside {c_2 = 0}") [N]. The tall
tree of order 7 has weight 1/7! at all three (stability function), as it must.

**All 52 entries** (`check_c.py scan`, 50 digits, c_2 free, at most 25 steps) [N]: 49 entries refine to 1e-41..1e-53
in 2 to 5 steps (entry 10: 8.7e-27 in 24 steps), and after refinement |c_2| <= 4e-36 in all 49. The remaining three
(entries 6, 42, 52 = starts 9, 84, 107) have also c_3 within 4e-7 of 0 (two other entries with c_3 near 0,
23 and 29, refine normally, with c_3 -> 0); they stall at 1.1e-16, 1.1e-14,
6.3e-14 with c_2 = 8.8e-16, 5.2e-13, -1.7e-7. With c_2 = 0 fixed (40 digits): entries 6 and 52 converge slowly (29 and
31 steps) to 9.5e-31 and 5.5e-31 with c_3 -> 7e-16 and -1.4e-16 (a triple node c_1 = c_2 = c_3 = 0, a singular
solution, hence the slow convergence); entry 42 stays at 1.3e-14 after 59 steps with c_3 = -1.9e-7 (undecided).
For entry 52 with c_2 fixed at -1e-3 and -1e-5 the residual stalls at 6.0e-7 and 6.1e-11 (about 0.6 c_2^2), consistent
with the [H] statement of NOTES.md 3.1. So none of the 52 points gives evidence of a solution with c_2 != 0.

**Is a confluent point a Runge-Kutta method?** No; it is a method with one derivative evaluation, and a limit of RK
methods only in a degenerate sense.

- [P] At c_1 = c_2 = 0 the algebra C[t]/(f) has a double root at 0; a polynomial P is described there by (P(0), P'(0))
  = (Newton coordinates 1 and 2), and by P(c_j), j >= 3, elsewhere (c_3..c_7 distinct and nonzero). Writing the
  functionals b and "row i of A" in this nodal form gives b(P) = beta_1 P(0) + beta_2 P'(0) + sum_{j>=3} b_j P(c_j)
  and (A P)(c_i) = alpha_i P(0) + at_i P'(0) + sum_{3<=j<i} a_ij P(c_j) (explicitness is what makes the row
  functional depend only on earlier nodes), and A maps P to a polynomial with derivative P(0) at 0. In B-series terms
  this is the scheme Y_i = y_0 + h (alpha_i f(y_0) + at_i h f'(y_0) f(y_0) + sum_{3<=j<i} a_ij f(Y_j)),
  y_1 = y_0 + h (beta_1 f(y_0) + beta_2 h f'(y_0) f(y_0) + sum b_j f(Y_j)): six f-evaluations and one Jacobian-vector
  product f'(y_0) f(y_0), not an RK method.
- [N] I converted the three refined c_2 = 0 points to this form (`deriv_form` in `check_c.py`; the explicitness
  conditions hold exactly, row sums alpha_i + sum a_ij = c_i to working precision) and computed the weights of the
  derivative scheme with an independent recursion: they agree with the Newton-chart weights on all 85 trees to
  1.5e-91, 6.6e-90, 2.9e-90. The derivative term is used: beta_2 = -0.0066, -0.330, 0.058 and max |at_i| = 0.67,
  2.58, 2.13 for entries 2, 5, 8.
- [P] It is the limit of the RK methods with c_2 = eps, a_21 = eps, a_i2 = at_i/eps, a_i1 = alpha_i - at_i/eps,
  b_2 = beta_2/eps, b_1 = beta_1 - beta_2/eps (other entries fixed): by part (b), their weights are polynomials in eps
  and differ from the limit only through at_i eps^(m-1), beta_2 eps^(m-1), m >= 2, i.e. by O(eps), while
  max |A, b| grows like 1/eps. [N] Measured: max |alpha_RK - alpha_confluent| = 7.7e-2 eps, 0.33 eps, 0.058 eps and
  min over d of the effective-order residual about 1.1 eps, 3.5 eps, 0.19 eps for eps = 1e-2..1e-8 (entries 2, 5, 8).
  So along this path the RK methods are never solutions for eps != 0.
- [P] No RK method with c_2 = 0 solves the (7, 7) system: then a_21 = c_2 = 0, Y_2 = y_0, the method is equivalent to
  a 6-stage method, whose tall-tree weight b^T A^6 1 vanishes; but effective order 7 forces alpha(tall tree of
  order 7) = 1/7!, because on tall trees the product of characters is the (commutative) product of power series, so
  d·alpha = e·d gives alpha = e there. (This is the S_eff(p) >= p argument, [Q] FINDINGS 171.)
- Whether a 7-stage RK method with other coefficients has the same truncated character as a confluent point is the
  open question S_eff(7) >= 8 itself; nothing here decides it.

## (d) Complex solution of the leaves <= 3 subsystem: holds

`check_d.py refine 1 120 100` (my (A, b, d) formulation; family "trees with at most 3 leaves", which I checked is closed
under trunks and hanging subtrees; 59 trees, per order 1, 1, 2, 4, 8, 15, 28; unknowns 27 (A, b_2..b_7; b_1 = 1 - sum)
+ 30 (d on orders 2..6) = 57; equations 58 for orders 2..7, E(.) = 0 by construction). This is the author's 58 unknowns,
59 equations with b_1 and E(.) eliminated. [N]:

- Starting from the first entry of `data/complex_L3_s7_candidates.sol` (stored residual 4.3e-13; mine with d fitted:
  2.8e-13), Levenberg-Marquardt at 120 digits: 2.8e-13, 5.7e-21, 8.3e-41, 9.6e-79, 5.9e-120 (quadratic convergence).
  The refined point is 4.8e-11 from the stored one.
- Nodes c = 0, -0.12902 - 0.03729i, 0.20543 + 0.02735i, 0.22279 + 0.09048i, 0.30747 + 0.12746i, 0.15060 + 0.17458i,
  0.48322 + 0.11919i (same as in NOTES.md), minimal node gap 0.065, so the nodes are distinct; max |A, b| = 3.13,
  max |Im(A, b)| = 1.365 (NOTES: 1.37); max |d| = 0.020.
- Complex Jacobian 58 x 57 at the refined point: singular values from 7.35e3 down to 6.64e-5 (next 3.4e-4); full column
  rank, so the point is an isolated solution [N]. (NOTES: "bounded below by 6e-5" in their 59 x 58 formulation; same
  conclusion; rank is the same in both formulations because b_1 and E(.) are eliminated linearly.)
- The other entries of the file (`runs/d_all.log`, 30 digits): entry 4 also refines quadratically (to 1.2e-30, nodes
  distinct, min gap 0.089, max |Im(A, b)| = 1.09, smallest singular value 3.4e-6: full rank); entries 2, 3, 5, 6, ...
  stall at 1e-11..1e-12 with |A, b| of 75 to 390 and singular values down to 1e-12 (near-infinity). This matches
  "2 clean (plus 7 near-infinity)".

Note on wording: NOTES.md Section 2 calls this point "g-form, 58 unknowns, 59 equations", while the author's
refinement code `cref.jl` uses the (A, b, beta) formulation of `eosearch.jl`; the counts are the same, the statement
is unaffected.

## Corrections

1. NOTES.md Section 0 item 1 and the table of Section 3 ("all have c_2 = c_1 = 0 (|c_2| < 1e-11)", "node gap below
   1e-11"): as stored, four of the 52 entries have |c_2| >= 1e-11 (entries 15, 25, 38: 8.3e-11, 2.6e-11, 1.9e-11, and
   entry 52 = start 107: c_2 = -1.83e-7, gap 1.8e-7 between c_2 and c_3; `scan_confluent.py`). The first three refine
   to |c_2| < 1e-44. Entry 52 does not refine with c_2 free (stalls at 6.3e-14, c_2 = -1.7e-7, c_3 = -3.3e-7); with
   c_2 = 0 fixed it converges to 5.5e-31 with c_3 -> 0. Suggested wording: "after high-precision refinement, 49 of the
   52 points have |c_2| < 1e-35; the other three lie near a triple node c_1 = c_2 = c_3 = 0, where the refinement is
   slow; two of them refine with c_2 = 0 fixed, one (start 84) is undecided." The conclusion (no evidence of a
   solution with c_2 != 0) stands.
2. NOTES.md Section 3, "Local structure": "At some points the null space is larger (5 to 12) and has a c_2 component of
   1e-4 to 1e-2". In the author's own `data/ndim_s7p7.txt`, entry 52 has nullity 9 and c_2 component 1.00, and entry 15
   has 2.8e-9. Add these; entry 52 is the stalled near-triple-node point of item 1.
3. Minor: Section 2 calls the refined complex point "g-form", but `cref.jl` refines in the (A, b, beta) formulation of
   `eosearch.jl`. The counts (58 unknowns, 59 equations) and the conclusions are the same.

## Files

In `realization/checks/seff7_a/`: `chk_lib.py` (trees, product, RK and Newton-chart weights, E), `test_chart.py`
(library tests, part (a)), `test_partial.py` (part (b)), `refine.py` (high-precision refinement), `check_c.py`
(part (c): scan, detail, (6, 6) control, fixed-c_2 runs), `check_d.py` (part (d) and the s8_p7 controls),
`scan_confluent.py` (c_2 and node gaps of the stored data), `runs/` (logs copied from the workstation).
Reproduce: `python3 test_chart.py; python3 test_partial.py` (each under 1 s);
`python3 check_d.py control; python3 check_d.py refine 1 120 100` (about 1 min);
`python3 check_c.py detail 2 5 8` (about 10 min); `python3 check_c.py scan 1 ... 52` (15-40 s per entry, about
4 min for entries 6, 10, 42, 52); `python3 check_c.py fixscan 52 0` (and 6, 42; a few minutes each).
The runs were made on the workstation (one core each, single-threaded, 16 GB cap); `runs/c_scan_b.log` is a run that
stopped at entry 29 on a singular linear system (fixed in `refine.py`, rerun as `runs/c_scan_b2.log`).
