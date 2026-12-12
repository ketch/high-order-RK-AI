# Check of two existence proofs: order 24 with 65 stages, order 25 with 71 stages

Date: 2026-12-08. One independent checker (an AI agent); nobody else has checked this file. Not peer reviewed, not formalized.
Checked: `cgpt/certify-24/README.md` (written by ChatGPT, version of 2026-12-08, 20:08) with `certificate.py`, `predict25.py`, `open24.py`, `build.py`.
Labels: [P] proved by hand (here or rederived here); [X] exact; [I] interval or ball arithmetic; [N] numerical; [Q] quoted, not rechecked.

## 1. Verdicts

**(A) Correct.** There is an explicit Runge-Kutta method with 65 stages and real algebraic coefficients that satisfies the order conditions of all rooted trees of orders 1 to 24. Its order is exactly 24.

**(B) Correct.** The same for order 25 with 71 stages; the order is exactly 25.

No gap was found in the arguments, and no repair is needed. The gap of the earlier proofs (approximate solution of systems without a proof of their rank; `../orders20_23_exact/CHECK.md`, Section 6) does not occur: every system is a regular square system, and every choice is made once and then repeated. One sentence of the text is wrong (Section 7); no number depends on it.

| | (A) | (B) |
|---|---|---|
| my tableau against the authors' text file (`search/solutions/s65_p24_cgpt.txt`, `search/solutions/s71_p25_cgpt.txt`) | 4.4e-125 | 2.9e-120 |
| against the stored numerical method (`erk24_65_a.txt` (removed 2026-12-12; kept copy `search/solutions/s65_p24_cgpt.txt`; see realization/cleanup/METHODS.md), `erk25_71_a.txt` (removed 2026-12-12; kept copy `search/solutions/s71_p25_cgpt.txt`; see realization/cleanup/METHODS.md)) | 4.8e-80 | 5.4e-68 |
| (p+1) b c^p - 1 [I] | 1.71049993910e-9 | 2.16668143000e-10 |

Distances are largest differences divided by max(1, abs value).

Both proofs use Theorem E and Lemmas A, B of `../../nonlinear/build/NOTES.md` (BUILD), the seed of order 12 (`../one_more_order12_nonlinear/CHECK.md`, C12; with the parameters of `../order22_exact/CHECK.md`, C22), and the openings of `../orders20_23_exact/CHECK.md` (C23).

## 2. Notation

J: integral from 0. P_j: polynomials of degree <= j; V_j = s P_(j-1). E_x f = f(x), I_x f = integral of f over [0,x]. h: step size; f: vector field. Rows, their functionals and orders, k-rows, (R1), (R2), stage errors e_s: as in BUILD, Section 1.
U(j): polynomials of degree <= j killed by the functionals of all rows of order >= j. A row of order j with functional nu and node y can be added if nu is 0 on J U(j-1) and on (s-y) U(j-1); its two predecessors are the rows for nu(J .) and nu((s-y) .).
Seed: A, b, c, C = diag(c). Dead stages: 2, 3, 4, 6 (weight 0); the others are live. Products of columns are entrywise.
t = Ac^4 - c^5/5, t6 = Ac^5 - c^6/6 (columns on all stages; ct is the product of c and t).
A new stage has the row r = z delta_new - m, r(C-y) = -m', with m' a combination of rows of order >= j-1.
(B), first part: stages 1 to 19 seed, 20 endpoint, 21 to 31 new stages of orders 8, 9, 9, 10, 10, 10, 11, 11, 11, 11, 11, 32 to 35 marks.
Second part (primes), variable s: 15 stages of the opening, 16' to 29' new stages of orders 8, 9, 9, 9, 10, 10, 10, 10 and six times 11, then I chain stages. psi_0..psi_I: chain functionals, psi_(i-1) = psi_i((s-x_i) .). T_k = <psi_0..psi_(k-1), psi_1 J..psi_k J>. d, a: scales of the opening and the predictor. N, D, W, g, F, S, R, S6, E3, rho (a number), the spaces S4, S3, S2 and W_0..W_5: as in the text. "rho" in (H1) to (H3) is the last row.
Theorem E: n = dense order, e = order of the second part, g marks, I = n+1-g, p = n+e+2.

## 3. The predictor of dense order 12: thirteen quadratic conditions [P]

**Lemma A''.** *Suppose that on the support of the rows in use*
 e_s = h^5 t_s D + h^6 (t_s D1 + c_s t_s D2 + t6_s D3) + O(h^7),
*with vectors D, D1, D2, D3 that do not depend on s. Let a new stage of order j, 8 <= j <= 11, have predecessors g (a k-row of order j-1) and m' (with (R1), (R2) at order j-1), both sums over rows that are 0 on the dead stages, and let m' t = 0. Then the new stage has the same form of error, with t_new = (m t)/z and t6_new = (m t6)/z, and r satisfies (R1), (R2) at order j. It is a k-row of order j*
- *for j = 8, 9: always;*
- *for j = 10: if r t^2 = 0;*
- *for j = 11: if r t^2 = 0, r(t t6) = 0 and m' t^2 = 0.*

*Proof.* (R1), (R2) and r e = O(h^(j+1)) are proved in Lemma A without (R3). Since j+1 >= 9, z e_new = m e in the degrees 5 to 8. This gives t_new, t6_new, and the coefficient (m(ct))/z of D2. It is y t_new if r(ct) = 0, and r(ct) = y r t - m' t = 0.
k_s = h f(y(c_s)+e_s). The parts of degree 0 and 1 in e_s give nu(y') + O(h^(j+2)) by (R1), (R2). The part of degree 2 is (h/2) f''(y(c_s))(e_s,e_s). With f''(y(c_s)) = f''(y0) + h c_s f'''(y0)(f(y0), ., .) + O(h^2) its sum with the weights r_s is
 (h^11/2) (r t^2) f''(D,D) + h^12 [ (1/2) (r c t^2) f'''(f,D,D) + (r t^2) f''(D,D1) + (r c t^2) f''(D,D2) + (r t t6) f''(D,D3) ] + O(h^13).
The part of degree 3 starts at h^16. A k-row of order j needs the result modulo h^(j+2). For j = 11, r(c t^2) = y r t^2 - m' t^2 = 0. QED

*The hypotheses.*
- Seed, degrees 1 to 5: C12 and C22: zero in the degrees 1 to 4, multiples of t in degree 5, on the live stages.
- Seed, degree 6: the stage vector of a forest with 6 vertices is kappa c^6 plus an element of F_6 (C12, Section 5, H_k = F_k for k <= 9). F_6 is in G = K^Z + <t', ct', v>, of dimension 7, and K^Z is the space of the dead stages. So the restrictions to the live stages have dimension <= 3. t, ct and t6 are in F_6, and they are independent there [I]. So they span the whole space. The determinant on stages 5, 7, 8 that C12 needs for G is certified for the present seed too (`refine.py`, rerun).
- m' t = 0: t is in F_5 and b C^i t = 0 for i+5 <= 11, so the seed rows of order >= 5 kill it. New rows kill it by definition, stage 1 and the endpoint have t = 0.
- m' t^2 = 0 for j = 11: m' uses rows of order >= 10. These are E_0, E_1, b, bC (b t^2 = b c t^2 = 0 by the order 12 of the seed), and the new rows of orders 10 and 11, for which r t^2 = 0 is imposed.
- The seed rows b C^i are k-rows of order 11-i directly from the order 12 of the seed.
- Dead stages: b C^i is exactly 0 there; all other rows are combinations of rows with this property and entries at new stages.

So the conditions are r t^2 = 0 for the three rows of order 10 and r t^2 = r(t t6) = 0 for the five rows of order 11: 3 + 10 = 13, as claimed. The marks need only an integral as a k-row of order 11; then their error is O(h^13) = O(h^(n+1)). The endpoint has error O(h^13). Twelve independent rows of order >= 11 on P_11 give dense order 12 (Lemma B).

*Tests* (`pred25own.py`): every rooted forest is computed separately, not through samples or spans.
- [I] All 48 forests with 6 vertices (20 with 5 vertices) have defects in <t, ct, t6> (in <t>) on the 31 live stages among 1 to 35; all balls contain 0, <= 2.2e-238. The balls of the defects of 1 to 4 vertices contain 0 too, <= 2.6e-238.
- [I] Dense rows and marks on all 7813 forests with at most 11 vertices: all balls contain 0, <= 8.3e-231. With 12 vertices all 12,486 forests fail.
- [N] *Each of the 13 conditions is needed.* One of them set to 1e-20, the 100 other equations of my system solved again: all words of length <= 11 still hold (<= 1e-251) and all forests with at most 9 vertices; the dense rows or marks then fail at 11 vertices (1e-12 to 2e-9), and for r t^2 at a row of order 11 already at 10 vertices (9e-14 to 1.2e-12).

## 4. The other statements on the predictors

| statement | how it is established | result |
|---|---|---|
| (A): predictor of the 56-stage method, 17 equations, `p23.py` with line 1 | C22, Sections 3, 4 [P]; Krawczyk boxes 1e-100 and 1e-200 rerun [I] | right |
| (A): T has the node of S (stages 22, 21), the entry is dropped | C22: 0 by proof | right |
| (A): y3 = x1, so stages 26 and 27 share a node | C22: a mark has no multiplication row | right |
| (B): dim U(h) = 2h-13, 7 <= h <= 11 | [P] the 14-h seed rows of order >= h; independent by a regular minor [I] | right |
| (B): older rows of order >= h satisfy the two predecessor conditions at every node y | [P]: an older row kills U(h-1), so the node in (s-v) may be changed; for b C^i: int t^i Jq = (int q - int t^(i+1) q)/(i+1) | right |
| (B): 1, 1, 2, 1, 2, 3, 1, 2 coordinates | [P]: one node and dim U(h) - 2 dim U(h-1) - 1 coefficients, with the dimensions before each stage (U(h-1), U(h)): (1,3), (2,5), (1,4), (3,7), (2,6), (1,5), (4,9), (3,8) | right |
| (B): last three rows I_x3 + .., I_x2 + .., I_x1 with 4, 2, 0 equations | [P]: dim U(10) = 2, 1, 0; afterwards I_x1, E_x1, I_x2, E_x2, I_x3 become available in this order | right |
| 13 + 3 + 3 = 19 parameters, six fixed | [P]; the six are rational: nodes of stages 22, 26, 28, 30 and the marks x2, x3 | right |
| Krawczyk, 13 equations: box 1e-185, contraction 8.7e-103 | [I], uniform in the enclosure of the seed | right |
| fourth mark: (Jv)(x4) = 0, v spans U(11) | [P]: I_x4 is available exactly if it kills v; v(x4) is not 0 [I] | right |
| centered enclosure of Jv | [P]: coefficients at the midpoint plus (interval Jacobian over the whole box of all 19 coordinates) times (box - midpoint), each for the whole enclosure of the seed. The same chart is used at the midpoint and on the box, since the choices are replayed. This is the mean value form. Then one interval Newton step with the derivative over the whole interval of radius 1e-125 | right |
| no repeated node in a multiplication row | [I]: every new node minus every earlier node, including the dead stages | right |

## 5. The second part [P], with [I] where stated

**Triple of orders h-1, h, h.** F = U(h-2), S = U(h-1), dim F = 2, and F, sF, JF in S. N, D kill JS, and D(p) = N(sp) on S.

| statement | how it is established | result |
|---|---|---|
| the equation for B = beta+gamma, P = beta gamma is g((s-alpha)f) = 0 | both are D(s^2 f) - (alpha+beta+gamma) N(s^2 f) + (alpha beta + alpha gamma + beta gamma) N(sf) - alpha beta gamma N(f); uses D(p) = N(sp) for p = f, sf | right |
| g J = 0 on F | sJf = J(sf) + J^2 f with sf, Jf, f in S | right |
| W, W' J = 0 on S; W((s-beta) .) = g; W'((s-gamma) .) = g + (beta-r) W on S | expanded, with N(sp) = D(p) | right |
| kernels afterwards | U(h) is cut by N, D because r - gamma is not 0 [I]; U(h-1) = S cut by N, D, Ds, contains JF; U(h-2) = 0 by certified cuts [I] | right |
| real nodes | discriminants 0.975, 0.866, 0.231 (A) and 2.83, 0.0384, 0.106 (B), positive [I] | right |

**Stages and chain.**

| statement | how it is established | result |
|---|---|---|
| opening: kernels of dimension 2, 5, 8; sJb in G, J U(8) in G; sb - 2Jb in <u,su,Ju>; s U(7), J U(7) in U(8); s U(8), J U(8) in U(9) | [X] `exact_opening.py` for both openings | right |
| first triple: N, D kill S6; the relation is imposed on u, su, b | on Ju, Jb both sides are 0, because Ju, Jb, sJu, sJb are in G. 3 equations for 4 coefficients | right |
| afterwards U(8) = <Ju,Jb>, U(9) = S6 | inclusion and dimensions 5-3, 8-2 [I] | right |
| second triple: N, D in the annihilator of J S6 (dimension 4); 4 x 8 matrix of rank 4 | on J<Ju,Jb> the relation holds by the integral identity. F, sF, JF are in S6. No inverse on S6/JF is used (the singular matrix of `explicit7/NOTES.md`) | right |
| stage 22': 6 conditions and 2 normalizations in dimension 10, so g0 + lambda g1 | afterwards dim F = 2, dim S = 7 [I]; f, sf, Jf in S for f in F by the definition of E3 and the conditions on g | right |
| third triple with N in T_5, D = W_4 + rho N | W_4: 7 equations, 7 coefficients. N: four coefficients for five equations, one is kept; on JF both sides are 0. N in T_5: one equation, the ten functionals are independent [I]. W' = D - rho N = W_4 | right |
| W_3, W_2: 8 - 5 = 3 and 6 - 3 = 3 equations | U(10) has dimensions 4, 3; the cuts are certified [I] | right |
| W_1 = psi_1 J: two equations; W_0 = psi_0: one; y1, y0 by division | psi_1 J(s f1) = psi_0(J f1) + x1 psi_1(J f1) - psi_1(J^2 f1) = 0 | right |
| 1+1+3+3+2+1 = 11 equations | counted in the program too | right |
| psi_1 J .. psi_4 J are available | unit coefficients in W_1..W_4, one after the other | right |
| psi_5 J is available | if N had coefficient 0 on psi_5 J, then W_5 = W_4 + (rho-gamma) N would be in <E_0, W_0..W_4, psi_1..psi_4>, against the rank 12 of E_0, W_0..W_5, psi_1..psi_5 on P_11 [I]. A change of representatives is triangular with nonzero diagonal [I] and keeps the rank | right |
| psi_6 J, psi_7 J | the twelve rows give all functionals on P_11 | right |
| other representatives of the functionals (`build.py`) | older rows of order >= o kill U(o-1), J U(o-1) and (s-v) U(o-1); for the opening by the inclusions above. Coefficient of the new functional nonzero [I] | right |
| (H1), (H2) | r_i (C-x_i) = r_(i-1) exactly. The products of (s-x_l), l > i, have the degrees I-i. So rho p(C) is a combination of r_1..r_I (order 12) for deg p <= I-1, and r_0 (order 11) enters for deg p = I | right |
| (H3) | [I]: no entry of rho is 0, no node is a mark; the six marks are different | right |
| count | (A) n = 11, e = 11, g = 6, I = 6, p = 24, 30 + (15+14+6) = 65; (B) n = 12, e = 11, g = 6, I = 7, p = 25, 35 + (15+14+7) = 71; e <= n | right |
| Krawczyk, 11 equations: box 1e-135 (A), 1e-120 (B) | [I], uniform in the enclosed marks, which enter through the weight polynomial in F(x0) and F' | right |
| order not higher | [I]: the enclosure of (p+1) b c^p - 1 excludes 0 | right |
| real algebraic coefficients | regular isolated zeros of rational systems over the previous field, with rational fixed numbers; roots of positive numbers; one simple zero of a polynomial (x4) | right |

## 6. What the programs certify

- **The same function at every evaluation.** `choose` records a choice at the first evaluation and replays it. `audit.py` counts: no new choice in Newton's or Krawczyk's steps, in all three systems (37, 24, 24 recorded choices; `audit_*.log`). `build.py` compares all choices and all rational constants with the stored ones. `chart.cursor` is reset correctly in the nested evaluations for x4.
- **Floating point** chooses only indices: columns of minors, a complement, the order of two roots, an index for a division. Each chosen minor is then solved in ball arithmetic, and the solver fails if a pivot contains 0. In a square system the order of the pivots does not change the function.
- **Midpoints** occur in the rational constants (`rational_gauge`, `fixed`; any number is allowed), in the centers and in the preconditioner Y. I found no place where a midpoint replaces an enclosure.
- **Krawczyk.** -Y F(x0) + (1 - Y F'(X))(X-x0) is strictly inside X-x0; F(x0) and F'(X) contain the uncertainty of the parameters. This proves one zero for each value of the parameters. `libtest.py`: 224,244 values and derivatives of random expressions and linear solves agree with rational arithmetic, also for wide balls; three false zeros are rejected.
- **`has0()`**: in `build.py` the residuals of the stage conditions (consistency only; the proof is Section 5) and the export ("0" for a ball that contains 0, with the asserted error 1e-88). No entry is set to 0 in the construction because its ball contains 0.
- **Equal nodes.** (A), first part: (21,22) and (26,27), see Section 4. Both parts contain equal nodes in the seed ((4,5), (6,7), (3,8), (15,16), (19,20)) and in the opening ((4,5), (6,7), (12,15), (13,14)); they do not occur as divisors. All 14 new stages and the chain stages divide by the differences to all earlier nodes.

## 7. Errors in the text

- "The square Jacobian uses all these twelve coordinates except x_3 at order 24 and x_2 at order 25": at order 25 the program fixes **y_2** (the node of stage 27'), not x_2 (`tail25.log`: active variables 0 to 10; `audit_25.log`). The value is the stored decimal, hence rational. The proof is not affected.

No other wrong statement was found.

## 8. Own programs

No program of `cgpt/certify-24` is imported by `pred25own.py` and `second.py`. They read the free rational constants and the authors' enclosures as data (`dump.py`), so that both formulations have the same zero.

- `pred25own.py`: **101 equations in 101 unknowns** (authors: 13). The stage conditions themselves: the functionals f(J .) and f((t-y) .) are combinations of the available rows. No kernel is computed. The fourth mark is an unknown of the same system. The quadratic conditions are conditions for trees of the full tableau, r (Ac^4)^2 = nu(t^10)/25 and r (Ac^4)(Ac^5) = nu(t^11)/30; with (R2) for t and t6 these are r t^2 = 0 and r(t t6) = 0 [P].
- `second.py`: **109 equations in 109 unknowns** (authors: 11), all nodes and free moments of the 14 stages, d, a and the chain nodes. No triples, no T_k: 92 stage conditions, and 5+5+4+3+2+1 conditions that psi_0, psi_1 J, ..., psi_5 J become available. Own stages; own version of the join, written from the text of Theorem E.

*Three of the 92 conditions depend on the others* [P]. At the stages 17', 20', 24' (order o, functional W, node beta) U(o-2) has one generator f. Jf, sf and f are in U(o-1), because every earlier row has its predecessors. So W((s-beta)Jf) = W(J(sf)) + W(J(Jf)) - beta W(Jf) = 0 follows from W J = 0 on U(o-1). The program leaves out the multiplication condition for one monomial s^i at each of the three stages. It follows if the coefficient of s^i in Jf is not 0 [I]: at least 0.14 in absolute value.

| test | (A) | (B) |
|---|---|---|
| first part, Krawczyk | 17 equations (`p23.py`), boxes 1e-100, 1e-200 | 101 equations, box 1e-90, norm 9.0e-59; box 1e-185, norm 9.0e-154 |
| first part against the authors' balls | same program as the authors | 958 of 1019 numbers inside their balls, none disjoint; marks agree to 2.6e-261 |
| second part, 109 equations, Krawczyk | box 1e-135, norm 5.1e-101; box 1e-180 passed | box 1e-120, norm 6.7e-90; box 1e-170 passed |
| nodes, moments, d, a, x_i against the authors' balls | none of 118 disjoint, distance <= 9.2e-151 | none of 118 disjoint, distance <= 1.0e-140 |
| tableau against the authors' balls | 2139 of 2145 inside, none disjoint | 2549 of 2556 inside, none disjoint |
| largest radius of my coefficients | 5.1e-197 | 2.4e-191 |
| smallest abs rho; node to mark; two marks | 5.2e-10; 0.0030; 0.0383 | 7.2e-9; 0.0102; 0.0111 |
| (H1), (H2), 200 random words [N]; control with one letter more | 1.8e-217; 6.9e-11 | 2.4e-219; 4.1e-11 |
| full tableau, all rooted trees by spans [N] | orders 1 to 24 <= 1.1e-197; order 25 fails | orders 1 to 25 <= 5.1e-171; order 26 fails |
| `certificate.py`, `build.py`, `predict25.py`, `open24.py` rerun in a scratch copy | openings and tableau byte for byte | the same, and the predictor |

The span test samples products of basis elements by random integer combinations. It is a numerical test.

**Negative controls**, changes of 1e-40: Krawczyk's test fails for every shifted center (5 for each system), for a number added to one equation (8 of the 101, 12 of the 109 in each case), for each changed mark, and if a mark is known only to 1e-75. The controls of the 13 quadratic conditions are in Section 3.

## 9. Versions, files, what was not checked

SHA-1 (first 12 digits). In `cgpt/certify-24/`: README.md cb9c4ce93b50, certificate.py f3f5d9354a7a, predict25.py d154f925a2fb, open24.py f04488703dc4, build.py 14b9e271f0d8, run.sh f9e0fbf45b33, verify_logs.py 7d849b1572ba, s65-p24.txt (moved 2026-12-12 to `search/solutions/s65_p24_cgpt.txt`, with a header added; see realization/cleanup/METHODS.md) 53f038bc0b51, s71-p25.txt (moved 2026-12-12 to `search/solutions/s71_p25_cgpt.txt`, with a header added; see realization/cleanup/METHODS.md) 54c682c50658. In `cgpt/priority-work/`: seed22.py 9ae721583165, opening5.py 7d1afd01e4ee (both as in C22, C23). In `../orders20_23_exact/`: ballc.c df9d4c8b7045, ballc.py 1e5e97ac7829, p23.py 90bf6566fa9c, adj23.py 29d1be737a47, opening.py 260b639b84a6, exact_opening.py 275eaa9742ad. `cgpt/certify-24` did not change during the check.

*Needed by the proofs and not in the repository* (from a log of the files that the programs open): the programs and the text in `cgpt/certify-24/`, and **`realization/moderate/explicit7/data/k11_C1b.json`** (starting values and fixed numbers of the predictor of (B)). The `.pkl` and `.json` files in `cgpt/certify-24/` are written by `run.sh`.

Not checked:
- the proofs of C12, C22, C23 and of Theorem E beyond the steps named above [Q]; the seed was only rerun;
- a second formulation of the first part of (A) in this check; C22 compared two formulations for the same zero;
- FLINT and sympy. The ball arithmetic `ballc.c`, `ballc.py` (written by an earlier checker) is used by the authors' programs and by mine. I read it and tested it (`libtest.py`), but the two confirmations share it. They also share the starting values, the free constants, the enclosure of the seed and the exact openings;
- lower bounds on the number of stages.

## 10. Commands

`sh run.sh COPY WORK LOGS` runs everything on one core. COPY is a scratch copy of the repository, because the authors' programs write files. Each run takes less than 3 minutes. Logs: `logs/`.
`dump.py`: free constants and enclosures of the authors. `audit.py`: choices and opened files. `libtest.py`: arithmetic. `pred25own.py`: Section 3. `second.py`: second parts and tableaux.
