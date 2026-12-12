# Check of two existence proofs: order 26 with 76 stages, order 27 with 83 stages

Date: 2026-12-08. One independent checker (an AI agent); nobody else has checked this file. Not peer reviewed, not formalized.
Checked: `cgpt/certify-26-27/README.md` (written by ChatGPT, version of 2026-12-08, 20:38) with `seed27.py`, `identities.py`, `predict27.py`, `linear.py`, `make_open.py`, `certificate.py`, `build.py`.
Labels: [P] proved by hand (here or rederived here); [X] exact; [I] interval or ball arithmetic; [N] numerical; [Q] quoted, not rechecked.

## 1. Verdicts

**(A) Correct.** There is an explicit Runge-Kutta method with 76 stages and real algebraic coefficients that satisfies the order conditions of all rooted trees of orders 1 to 26. Its order is exactly 26.

**(B) Correct.** The same for order 27 with 83 stages; the order is exactly 27. This includes a new existence proof for the 25-stage seed of order 14 (`search/solutions/s25_p14_realization_minerr.txt`, type F2), which is also correct.

No gap was found in the arguments, and no repair is needed. Section 7 lists three remarks on the text and the programs; no statement of the proofs depends on them.

| | (A) | (B) |
|---|---|---|
| my tableau against the authors' text file: largest absolute difference | 5.9e-99 | 2.7e-108 |
| against the stored numerical method, divided by max(1, abs value) | 3.8e-66 | 6.5e-69 |
| (p+1) b c^p - 1 [I] | -1.01871158244e-11 | -2.13375996467e-12 |

Sources: BUILD = `../../nonlinear/build/NOTES.md` (Theorem E, Lemmas A, B), C14 = `../order14_nonlinear/CHECK.md` (Lemmas A, B, C and the order-14 method with another right half), C23 = `../orders20_23_exact/CHECK.md` (openings, arithmetic), C25 = `../orders24_25_exact/CHECK.md` (predictor of (A), triples of stages, chain).

## 2. Notation

J: integral from 0. P_j: polynomials of degree <= j; V_j = s P_(j-1). E_x f = f(x), I_x f = (Jf)(x). Rows, functionals, orders, k-rows, (R1), (R2), stage errors e_s: BUILD, Section 1. U(j): polynomials in V_j killed by the functionals of all available rows of order >= j. A row of order j with functional nu and node y can be added if nu is 0 on J U(j-1) and on (s-y) U(j-1) (its two *predecessors* exist), the multiplication predecessor is 0 at earlier stages with node y, and the entry z of the new stage is not 0.
Seed of (B): A, b, c, C = diag(c), 25 stages; the left half has 12 stages, the right half 13 stages, in the reflected variable, scaled so that the node of its stages 4 and 5 is s = 1. K, B(g,f) = int g(1-t) f(t) dt, K^Z, F_j: C14, Section 1. Dead stages: 2 to 7 (weight 0); the others are live. t_1, t_2: the two profiles of degree 6 on the live stages. m, b, a, v, h, om, D, Z, g, n_7 to n_11, n_w: as in the text (om is the omega of the text).
Second part (primes): stages 1' to 15' opening, 16' to 34' new stages of orders 8, 9, 9, 9, 10, 10, 10, 10, 11 (five times), 12 (six times), then seven chain stages. psi_0..psi_7, T_i, N, D, W, W_0..W_5, F, S, rho, d, a, x_i, y_i: as in the text. In this part D is a functional.

## 3. The seed of (B): order 14 with 25 stages

### 3.1 Right half

| statement | how it is established | result |
|---|---|---|
| n_7, n_9 and f''(1) kill v and h | n_7, n_9 by the definition of D, Z; v''(1) = 0 [X]; h has a triple zero at 0 and h'(1) = h''(1) = 0 [P] | right |
| stages 6, 7 | the conditions in C14 use only (1-x)(1-y) + Dxy = 0, for any D [P]; n_7((s-x6)qq') is not 0 [I]. So U(4) = <q^2> | right |
| stage 8: n_8 = f''(1) - x9 n_9 at the partner of x9 | n_8((s-x8)q^2) = 2[(1-x8)(1-x9) + D x8 x9] = 0, n_8(Jq^2) = 0; the new term f'(0) is 0 on both [P]; n_8(q^2) is not 0 [I]. So U(4) = 0 | right |
| stage 9 | n_9 J = n_7 + Z E_0 and n_9((s-x9) .) = 2 n_7 + n_8 + Z E_0 [P] | right |
| U(5) = <v,h> | n_7, n_8, n_9 have rank 3 on V_5 [I], dimension 5-3 = 2 | right |
| stage 10 at g | n_10 kills om = Jv, Jh, (s-g)v, (s-g)h by definition | right |
| **stage 11, again at g** | identities over Q(m) on s, ..., s^6 [X]: n_11((s-g) .) is a multiple of n_9, n_11(J .) is in <n_9, n_10>. So the multiplication row is (multiple of row 9) + (multiple of E_0). Row 9 was made before stage 10, so its entry at stage 10 is exactly 0. The program uses this row and does not divide there | right |
| specialization of the identities to the exact m | every square system is regular at m [I] (also n_9(s), and the minor of n_9, n_10 on s, s^2), so its solution is the value of the rational function (Cramer's rule) | right |
| U(6) = <v, sv, om> after stage 11 | killed by the three rows [X], ranks 3 and 3 [I] | right |
| stages 12, 13 at w, w' | J(sv) = s om - J om; together with the equation n_w((s-w)sv) = 0 both predecessors vanish on <v, sv, om>. Only the rows E_0, 9, 10, 11 are used. n_w(v) = 1, n_w(sv) = w, w different from w' [I], so U(6) = <om>; om has degree 6 (a not 0 [I]), so U(5) = 0 | right |
| U(7) = <om, J om, s om, K(cs)> | n_11, n_w, n_w' kill the four; rank 3 on V_7 from their values on v, sv; the four are independent [I] | right |
| phi(W_6) is the whole space K^13 | seven independent elements of F_6 [I]; the six functionals of order >= 6 are independent on P_6 [I]; 7 + 6 = 13 | right |

### 3.2 "The structural argument in Sections 3-5 of the cited proof now applies": true

I went through C14, Sections 3 to 5, and marked every use of the right half. The right half enters only through
1. Lemma A for each stage, phi(W_6) = K^13, U(j) = 0 for j <= 5, U(6) = <om>, U(7) = <om, J om, s om, K> (Section 3.1 above);
2. the left stage 12 with functional B(om, .), so the new om must be used in the left equations (it is);
3. no common node of the two halves, and eta_i not 0 [I].

With these, the rest does not depend on the form of om:
- *Compatibility.* (7,6): U_7 of the left half is killed by B(om, .). (6,7): for f in the left U_6 the row 12 and its predecessors give B(om,f) = B(om,Jf) = B(om,tf) = 0, so f is orthogonal to om, J om, s om; B(K,f) = f(0)/56 = 0. (j,l) with j or l <= 5: the spaces are 0.
- *Supports.* The left rows of order >= 6 are 0 on the stages 2 to 7. So rho_i and b_1 are 0 there, F_2 = <e_2>, F_5 is in K^Z, F_6 = K^Z + <t_1,t_2>, and F_7 = K^Z + <t_1,t_2,ct_1,ct_2> by dimension 10 and the 4 x 4 minor on stages 8 to 11 [I]. F_2 to F_7 of the joined method are the left spaces continued by -rho_i, and this continuation is 0 on K^Z.
- *Products.* The defect of a product of forests with i >= j vertices, i+j <= 13: j = 1 is multiplication by c; j = 2 a multiple of e_2; j = 3, 4, 5 in K^Z, which is in F_6; (6,6) in K^Z + T; (7,6) in K^Z + T + cT, T = <t_i t_j>. The only other new columns are AT. bA = b(1-C) holds (row sums of the right half). So **b(t_i t_j) = bC(t_i t_j) = 0, six equations, suffice.**
- *Mixings.* Right 10-11 and 4-5: S fixes 1 and commutes with C (the nodes of a pair are the same number in the program), so the words and the kernels keep their functionals. Left 4-5 and 6-7 at the end: S maps K^Z to itself, fixes e_2, t_1, t_2 and b.
- The equations for the error of stage 25 follow (C14, Lemma D) and are not needed.

Counts: 9 + 3 equations for m, c, w3, w0, w0', w1, w2, d, k, s0, w, w'; then 6 for c_2, c_3, x6, x9 and the two mixings. Both Krawczyk tests pass (1e-220; 1e-187, uniform in the first enclosure) [I].

### 3.3 Tests of the seed

- [I] **All 53,272 rooted trees of orders 1 to 14, each separately:** all residuals contain 0; bound 4.1e-343 with my enclosure, 4.8e-328 with the authors'. **Order 15 fails:** 2097 of 2097 tested trees exclude 0.
- [I] All forests with 1 to 5 vertices have defects that contain 0 on the 19 live stages (<= 9.4e-332); the 48 forests with 6 vertices have defects in <t_1,t_2> there; with 2 vertices only stage 2 has a defect.
- [N] *The six equations are needed, and only for the trees named in the proof.* One of them violated, the other 59 equations of my system solved again: 0 of 8192 caterpillars fail, 0 of 43,490 other trees, and 1122 or 1356 of the 1590 trees whose root has subtrees with {6,6}, {6,6,1} or {6,7} vertices or one subtree of class {6,6}. After a change of the mixing of the right stages 4, 5: all 1590, and no others.
- [X] `ident27.py` repeats the identities of Section 3.1 with fractions at 300 rational values of m (all hold), with two controls that fail. The proof over Q(m) is `identities.py`, which I read and reran.

## 4. The predictor of (B): dense order 13 in 42 stages

**Lemma A for this predictor [P].** *Suppose that on the support of the rows in use e_s = h^6 (t_1s D_1 + t_2s D_2) + O(h^7). Let a new stage of order j, 9 <= j <= 12, have predecessors g (a k-row of order j-1) and m' ((R1), (R2) at order j-1), m' supported on live stages. Then the new stage has an error of the same form with entries (m t_i)/z, and r satisfies (R1), (R2) at order j. It is a k-row of order j for j <= 11 always, and for j = 12 if r(t_1^2) = r(t_1 t_2) = r(t_2^2) = 0.*
*Proof.* (R1), (R2) are proved in BUILD, Lemma A, without (R3). They give r e = O(h^(j+1)), j+1 >= 10, so z e_new = m e in degree 6. In r k the parts of degree 0 and 1 in e are right by (R1), (R2). The part of degree 2 is (h/2) sum r_s f''(y(c_s))(e_s,e_s) = (h^13/2) sum over i, l of r(t_i t_l) f''(y0)(D_i,D_l) + O(h^14). The part of degree 3 starts at h^19. A k-row of order j is needed modulo h^(j+2), that is modulo h^14 for j = 12 and h^13 for j = 11. QED

So three conditions at each of the four rows of order 12: **twelve equations suffice.** The marks need an integral as a k-row of order 12 and then have errors O(h^14).

| statement | how it is established | result |
|---|---|---|
| form of the error on the seed | F_5 in K^Z, F_6 = K^Z + <t_1,t_2> (Section 3) | right |
| b C^i is a k-row of order 13-i with (R1), (R2); endpoint error O(h^15) | from order 14 [P] | right |
| dead stages never enter m' | b C^i is exactly 0 there; new rows are combinations | right |
| dim U(j) = 2j-15, 8 <= j <= 12 | (j+1) - 2 - (14-j) [P], regular minors [I] | right |
| 1, 1, 2, 1, 2, 3, 4 coordinates (14 in all) | dimensions (U(j-1), U(j)) before each stage: (1,3), (2,5), (1,4), (3,7), (2,6), (1,5), (0,4); one node and dim U(j) - 2 dim U(j-1) - 1 coefficients | right |
| last four stages: 6, 4, 2, 0 coefficients | dim U(11) = 3, 2, 1, 0 before them; square systems, regular [I] | right |
| I_x1, ..., I_x4 become available | triangular form | right |
| adding older rows to a functional | older rows of order >= j kill J U(j-1) and (t-y) U(j-1) for every y [P]. (This changes the rows of A, not the marks or the dense rows) | right |
| ten fixed coordinates | all are nodes or marks, given as decimals, so rational: new stages 1, 4, 5, 6, 8, 9, 11 and x1, x3, x4 | right |
| fifth mark | (Ju)(x5) = 0 and u(x5) not 0. The coefficients of Ju are enclosed by the mean value form with the Jacobian over the whole box of all 22 coordinates, at the same chart; then one interval Newton step on radius 1e-125 [I] | right |
| dense order 13 | 4 + 4 + 5 = 13 independent rows of order >= 12 on P_12 [I]; BUILD, Lemma B | right |
| equal nodes | in the seed, and the endpoint with stage 25 (node 1); every new node is certified different from all earlier ones | right |

Tests with my own zero (Section 8): [I] the 13 coefficient rows and the six marks with a node other than 0 hold for **all 20,299 forests with at most 12 vertices, each separately** (bound 1.1e-297); 611 of 611 forests with 13 vertices fail. [N] Each of the twelve conditions is needed: one set to 1e-20, the others solved again, all words of length <= 12 still hold, and the 210 forests of two trees with 6 vertices fail; for two of the twelve all 20,089 other forests were tested too, and hold.

*Predictor of (A).* I wrote `predictor25.pkl` again from its sources; its SHA-256 is the one in `run.sh`, so it is the predictor of C25: 35 stages, dense order 12, stages of the marks 1, 20, 32 to 35 (the list in `build.py`). Its use here needs e = 12 <= n = 12, six marks, I = 13-6 = 7.

## 5. The second part, e = 12 [P], with [I] where stated

The triple of stages of orders h-1, h, h (the equation for beta+gamma and beta gamma, the three functionals, the kernels afterwards) was expanded again; it is as in C25, Section 5, for every h.

| statement | how it is established | result |
|---|---|---|
| stages 16' to 22' | as in C25; both openings have kernels of dimension 2, 5, 8 and the inclusions needed [X, `exact_opening.py`] | right |
| after 22': F = U(9), S = U(10), dimensions 2, 7, and F, sF, JF in S | N(sf) = D(f) = 0, D(sf) = Ds(f) = 0, g(sf) = y g(f) = 0; the rows kill J of the previous lower kernel | right |
| triple 23' to 25' (h = 11) | annihilator of JS in V_11: 11-7 = 4; five equations on S/JF for 2*4 coefficients, rank 5 [I], a rational point of the 3-dimensional kernel; on JF both sides are 0 by sJf = J(sf) + J^2 f | right |
| kernels after it: 4 and 9 | U(10) = JF + (complement killed by N, D, Ds); Ds(Jf) = D(J(sf) + J^2 f) = 0 | right |
| stage 26' | 2*4 conditions and 2 normalizations in V_11*: 11-10 = 1 generator, rank [I] | right |
| stage 27' | 2*3 + 3 = 9, so two generators, (1, lambda) | right |
| after 27': F = U(10), S = U(11), dimensions 2, 7, F, sF, JF in S | as after 22' | right |
| W_4: 7 equations, 7 coefficients | T_4 without psi_4 J has 7 generators; regular [I] | right |
| N from a 5 x 5 system | annihilator of JS in V_12: 12-7 = 5; N((s-rho)p) = W_4(p) is D(p) = N(sp) for D = W_4 + rho N; on JF both sides are 0 | right |
| **N in T_5: two equations** | T_5 has 10 independent generators in V_12* of dimension 12 [I] | right |
| **psi_6 J in T_5 + <psi_5>: one equation** | rank 11 [I] | right |
| last triple with r = rho | W' = D - rho N = W_4; U(11) is then S_4 of dimension 4, which depends only on N, D, not on alpha, beta, gamma | right |
| W_3, W_2: 8-5 = 3 and 6-3 = 3 equations; W_1: 2; W_0: 1 | dimensions 4, 3, 2, 1. psi_1 J(s f1) = psi_0(J f1) + x1 psi_1(J f1) - psi_1(J^2 f1) = 0, so the node y1 exists | right |
| 2+1+3+3+2+1 = 12 equations, 14-2 unknowns | fixed: rho, y3 (A); x3, rho (B) | right |
| psi_1 J to psi_4 J available | unit coefficients in W_1 to W_4, one after the other | right |
| **psi_5 J available** | shorter than in the text: before chain stage 5, W_0..W_5, psi_1..psi_4 are ten independent functionals [I] in T_5, which has dimension 10, so they span T_5 | right |
| **psi_6 J available** | before chain stage 6, these and psi_5 span T_5 + <psi_5> | right |
| psi_7 J available | 7 + 6 = 13 independent rows on P_12 [I] | right |
| (H1), (H2) | r_i (C-x_i) = r_(i-1); r_0 has order 12, r_1 to r_7 have order 13; rho p(C) uses r_0 only if deg p = 7 | right |
| (H3) | no entry of the last row is 0, no reflected node is a mark, the marks are different [I] | right |
| count | (A) n = 12, e = 12, g = 6, I = 7, p = 26: 35 + (15+19+7) = 76. (B) n = 13, e = 12, g = 7, I = 7, p = 27: 42 + 41 = 83. e <= n | right |
| order not higher | (p+1) b c^p - 1 excludes 0 [I] | right |
| real algebraic | regular zeros of systems that are rational over the previous field, roots of positive discriminants, one simple root (x5) | right |

## 6. What the programs certify

- **The same function at every evaluation** [I, `dump.py`]. 34 choices are recorded in the predictor, 29 in each second part; Newton's and Krawczyk's steps make no new choice. In `seed27.py` there are no charts: the sets of monomials are fixed in the source, and every solve is square, so the order of the pivots does not change the function.
- **The initial rho.** It is not rational. `initial()` computes it once, from decimals (exact rationals), the exact opening and regular minors, so it is one algebraic number. Its ball (radius 2.0e-1145 and 1.8e-1150) enters the value and the derivative in Krawczyk's test, so the zero exists for this number. The ball is stored with the zero, and `build.py` uses the stored ball. The same holds for the number lambda at stage 22', which is computed when the module is loaded. The starting value of the other lambda (stage 27') may refer to another basis than in `top`; that is harmless, since this lambda is an unknown.
- **Midpoints** occur in the rational constants, centers, preconditioner and starting values. I found no place where a midpoint replaces an enclosure.
- **The enclosed marks** enter psi, and so the value at the center and the derivative. The enclosed seed enters every evaluation of the predictor.
- **`has0()`** decides nothing in the construction. It is used for "not zero", for a consistency test in `build.py` (the conditions are proved in Section 5) and for the export of "0".
- **Equal nodes:** seed (4,5), (6,7), (15,16), (21,22) and stage 25 with the endpoint; opening (4,5), (6,7), (12,15), (13,14). The multiplication rows at equal nodes are formulas with an exact 0 (left 7, right 11, right 5 as part of the classical opening), never a division.

## 7. Remarks on the text and the programs

1. `build.py` compares its choices with `chart26.json`, `chart27.json`. The choice of the complement of JF at stage 22' (`complement`, a floating-point rank) is made when the module is loaded and is not in these files. *Harmless:* each chosen set is certified independent, and in both cases the first five polynomials were taken. I also ran system, test and `build.py` in one process, with the same result.
2. "Changing representatives by older rows" keeps the predecessor conditions, as stated. It does change the tableau (multiples of b C^i, i >= 1, change new rows of A). So these rational multiples are further free parameters.
3. `run.sh` needs `cgpt/certify-24/predictor25.pkl`, which is not in the repository; `cgpt/certify-24/run.sh` writes it. The test compares a hash of the file, so another version of FLINT could give a valid file that is refused.

No wrong statement was found. The numbers in the text agree with the logs and with my results, also the error bounds of the exported decimals.

## 8. Own programs

No program of `cgpt/certify-26-27` is imported by them. They read the free constants and the authors' enclosures as data (`dump.py`), so that both formulations have the same zero.

- `seedown.py`: **60 equations in 60 unknowns** (authors: 12, then 6), one system for both halves and the join, with another arithmetic (FLINT) than `seed27.py`. The stage conditions themselves; om is computed from the right rows; no identity in m, no v, h, g. The quadratic equations are tree conditions of the joined tableau. There are 64 equations; four depend on the others (found by a pivoted QR) and are left out; on the enclosure they contain 0 (<= 5.4e-386). I did not prove their dependence, so this run confirms the zero, but it is not a second proof.
- `pred27own.py`: **45 equations in 45 unknowns** (authors: 12, then 1). No kernels; the fifth mark is an unknown; tree conditions r(u_i u_l), u_1 = Ac^5, u_2 = AAc^4. It starts from my seed.
- `second.py`: **155 equations in 155 unknowns** (authors: 12). No triples, no T_i: 128 stage conditions and 6+6+5+4+3+2+1 = 27 conditions that psi_0, psi_1 J, ..., psi_6 J become available. Own stages and own join. For (A) it uses the predictor from the 101 equations of C25. The authors' rho is not an unknown there; instead d is fixed at the midpoint of their enclosure, so my zero may differ from theirs by about their radius.
 *Four of 132 stage conditions depend on the others* [P]: at 17', 20', 24', 29' (order o, functional W, node beta) U(o-2) has one generator f, and W((s-beta)Jf) = W(J(sf)) + W(J(Jf)) - beta W(Jf) = 0 follows from W J = 0 on U(o-1). One monomial is left out at each; its coefficient in Jf is not 0 [I].

| test | (A) | (B) |
|---|---|---|
| seed, Krawczyk | C25 | 60 equations, boxes 1e-100, 1e-200 (norm 6.5e-165) |
| seed against the authors' intervals | | none of 325 disjoint, distance <= 9.5e-357 |
| predictor, Krawczyk | 101 equations (C25), rerun | 45 equations, boxes 1e-100, 1e-200 (norm 5.8e-161) |
| predictor against the authors' balls | none disjoint | none of 1412 disjoint; marks to 7.0e-321 |
| second part, 155 equations, box 1e-120; 1e-170 | norm 1.3e-65; passed | norm 4.2e-73; passed |
| nodes, moments, d, a, x_i against the authors' balls | none of 170 disjoint | none of 170 disjoint |
| tableau against the authors' balls | 2916 of 2926 inside, none disjoint | 3445 of 3486 inside, none disjoint |
| largest radius of my coefficients | 5.3e-169 | 3.2e-248 |
| printed decimals: absolute error; relative error of the nonzero ones | 5.9e-99; 4.5e-109 | 2.7e-108; 4.8e-125 |
| smallest abs entry of the last row; node to mark; two marks | 5.80e-7; 0.000599; 0.0128 | 1.67e-12; 0.00701; 0.0285 |
| (H1), (H2), 200 random words [N]; one letter more | 3.1e-199; 1.9e-11 | 2.9e-278; 3.9e-13 |
| full tableau, all rooted trees by spans [N] | orders 1 to 26 <= 3.6e-155; order 27 fails | orders 1 to 27 <= 2.6e-247; order 28 fails |
| the authors' programs rerun in a scratch copy | byte for byte | byte for byte |

**Negative controls** (changes of 1e-40): Krawczyk's test fails for every shifted center (5 for the seed, 4 for each other system), for a number added to one equation (10 of 60, 8 of 45, 13 of 155 in each case), for each changed mark, and if a mark is known only to 1e-75.

## 9. Versions, files, what was not checked

SHA-1 (first 12 digits) in `cgpt/certify-26-27/`: README.md 1909775b27fa, seed27.py ada72307bf66, identities.py 3c3a9ceeff95, predict27.py d91c5a34d9e6, linear.py ae0646f7d19f, make_open.py cf62932906ca, certificate.py dc9d39baa5bf, build.py 2f8dd8870537, verify.py eab8497e16f4, run.sh 39c7685f0658, s76-p26.txt (moved 2026-12-12 to `search/solutions/s76_p26_cgpt.txt`, with a header added; see realization/cleanup/METHODS.md) ac60599dfb15, s83-p27.txt (moved 2026-12-12 to `search/solutions/s83_p27_cgpt.txt`, with a header added; see realization/cleanup/METHODS.md) 585d50e41e87. `cgpt/certify-24/predictor25.pkl` 7189626669bf. In `../orders20_23_exact/`: ballc.c df9d4c8b7045, ballc.py 1e5e97ac7829, p23.py 90bf6566fa9c, adj23.py 29d1be737a47, opening.py 260b639b84a6, exact_opening.py 275eaa9742ad. In `../order14_nonlinear/`: ball.py 3feda91cc5eb, halves.py ac83f58f591b. `cgpt/priority-work/opening5.py` 7d1afd01e4ee.

*Needed by the proofs and not in the repository at the time of the check:* the folder `cgpt/certify-26-27/`, **`realization/moderate/explicit7/data/s25_p14_minerr.txt`** (removed 2026-12-12; kept copy `search/solutions/s25_p14_realization_minerr.txt`; see realization/cleanup/METHODS.md) and **`realization/moderate/explicit7/data/k12_B1.json`** (starting values and fixed numbers of (B)).

Not checked:
- the proofs of Theorem E, of Lemmas A, B in C14, and of C23, C25 beyond the steps named above [Q]; the left half of the seed is the one of C14, and I rechecked only the conditions that involve om and the certified numbers;
- the uniqueness or dimension of the families, and the statements on how the numerical methods were found;
- FLINT and sympy. `ballc.c`, `ballc.py` (an earlier checker's) are used by the authors' programs for the predictor and the second parts and by mine; `libtest.py` of C25 tests them and was not rerun. The two formulations also share the starting values, the free constants and the exact openings;
- `verify.py`, and the programs in `../tools/` that the authors use for numerical tests;
- lower bounds on the number of stages.

## 10. Commands

`sh run.sh COPY WORK LOGS` runs everything on one core. COPY is a scratch copy of the repository, because the authors' programs write files. Logs: `logs/`.
`dump.py`: audit of the authors' programs and their data. `ident27.py`, `seedown.py`, `seedtrees.py`: Section 3. `pred27own.py`: Section 4. `second.py`, `compare.py`: second parts and tableaux.
