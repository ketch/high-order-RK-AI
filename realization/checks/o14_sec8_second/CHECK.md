# Check: lem:v2f4 and the finite shapes of sec4 (order 14, 24 stages, A1 with a central endpoint)

Date: 2026-12-14. AI agent (Claude), for the realization supervisor. Not peer reviewed.
Object: `writeup/order14/sections/sec4_aa_ranks.tex`, the two steps of review finding 5 (a), (b)
(`writeup/order14/drafting/review/REVIEW.md`). Method, notation and reproduction: `NOTES.md`.
Labels: [P] proved by hand here; [X] my own exact computation (over Q, or full column rank modulo a prime
at a degree-one place with the lifting argument of Sec. 3); [N] numerical; [Q] quoted, with location.
Independence: own derivation and own code (`code/`), written before I read the code or notes of
`../o14_section8_b/` and `../o14_section8_v2f4_exact/`; no ChatGPT code read, run or imported
(`cgpt/order14-24/checks.log` used as data, see Sec. 4).

## 1. Verdicts

**(a) lem:v2f4: confirmed [P, X], by a route different from the note's and from
`o14_section8_v2f4_exact`.** Every solution with lambda != 0 has beta in {6, 7, 8, 10, 11, 12} or
17 beta^3 - 199 beta^2 + 96 beta + 3312 = 0. This is a second independent exact computation of the lemma.

**(b) m = 1 F2 rows of tab:shapes, P_21, and the 43 finite-shape orbits: confirmed [X].**
- F2 I-alpha: 181 beta^3 - 3797 beta^2 + 26652 beta - 62496; F2 I-beta: one new factor of degree 15
  (with beta - 4, ..., beta - 7); F2 II-alpha: gcd of the two eliminants has one new factor of degree 12
  (with beta - 5, beta - 6, 17b^3 - 148b^2 - 251b + 3226, 17b^3 - 199b^2 + 96b + 3312); F2 II-beta with
  fbar(xi) = 0: new factor of degree 42 (with beta - 4, beta - 6, beta - 7 and the quintic of the shape
  tests). Exactly the note's degrees 3; 15; 12; 42 [X].
- P_21: the cubic D has content xi^3 (beta - 9); Res_zeta(D, E) = 4608 Q_4^3 P_21 with Q_4 = 120 fbar(xi)/xi
  and P_21 irreducible over Q of bidegree (21, 21), 253 terms; P_21 equals the polynomial W of
  `realization/one_more/order14_24_branches/b1/b1_polys.txt` (c = xi) exactly [X].
- Orbits: 43 orbits (m = 1: 23, total degree 1129, largest 420; m = 2: 20, total degree 242), each
  Res_beta(a, P_m) factor of multiplicity one [X]; all 43 fail all eight opening tests at the right end,
  at two independent sets of degree-one places (primes 2003-2017 and 5003-5039) [X]. Of the 43, 25 come
  from my own derivation of the case split (16 factors for m = 1, 9 for m = 2); the other 18 are the
  extra candidates of ChatGPT's list (Sec. 4), excluded as well.

So both steps now have two independent exact computations, as the note's definition of "checked twice"
requires (with the quoted inputs listed in Sec. 5).

## 2. Step (a) in detail

| item | statement | label | where |
|---|---|---|---|
| a1 | Content of the signed 4x4 cofactors of the rows (1,1),(0,2),(1,2),(0,3) (m = 2) is const lambda^4 (beta-11)(beta-10)^2, as in the note | X | `logs/v2f4.log` |
| a2 | The lex Groebner basis over Q of the five reduced cofactors (quartics) contains lambda^4: for lambda != 0 they never vanish together, so for beta not in {10, 11} these four rows have rank 4 and the partner is a multiple of gamma. No exceptional (cofactor-vanishing) points, so ChatGPT's degree-14 factor is not needed in this case | X | same |
| a3 | gamma satisfies the rows (1,1),(2,1),(0,2),(1,2),(0,3) identically; row (0,1) gives const lambda^2 P_2 | X | same |
| a4 | nu_k = <J^2 gamma, t^k> = c lambda^(k-2) w_k(beta) for k = 2..6, w as in NOTES.md | X | same |
| a5 | N_9 = <J^2 g, .> on V_6, nonzero: the column A'^2 y' vanishes through reflected stage 15 (A'y' at 13: a_{13,12} = 0; A'^2 y' at 15: a_{11,10} (A'y')_14 = 0), so `lem:set-cuts`(a) gives a row of R_6(9); J^2 g has no linear term, so it is not a multiple of K | P (from Q) | the note's proof of `lem:v2f4`, re-derived |
| a6 | Scaling: with xi = lambda xh, zeta = lambda zh, X = lambda Xh the II-beta relations for j = 2..5 and N_9(J^2 q) = 0 become equations in beta, xh, zh, Xh, rho' only | P | NOTES.md (a) 3 |
| a7 | Rank condition (4x3, minors) and resultants against S2: pair (rows 2,3,4 / rows 3,4,5) gives const (beta-6)^12 (beta-7)^4 (beta-8)^10 (beta-10)^2 (beta-11)^13 (beta-12)^25 (cubic); all six pairs and their gcd give the same set | X | `logs/v2f4.log` |
| a8 | Controls: planted (Xh, zh, rho', w_2) with xh a root of S2 make all minors vanish (max 4e-53 at 50 digits); genuine solutions at beta = 7 (zh = 1, Xh = 1, 10xh^2 - 15xh + 6 = 0) and at the three roots of the cubic (S1 residuals <= 8e-47); at beta = 6 all minors vanish identically | X, N | `logs/v2f4_controls.log` |

The lemma's proof uses: the middle rows `eq:A1moments` [Q, lem:central(a)], eq:stage9 in state beta with
the opening-II form of N_7 [Q, sec3 and lem:set-opening], xi != 0 and zeta not in {0, xi} [Q,
lem:set-opening(a)]. It does not use P_2, the j = 1 relation, N_7(f) = 0 or J h in S_f.

## 3. Step (b) in detail

| item | statement | label | where |
|---|---|---|---|
| b1 | fbar_5 = (beta-9)...(beta-12)/120 (m = 1), (beta-10)(beta-11)(beta-12)/60 (m = 2); det of the five rows = const lambda^6 (beta-9)^2 (beta-10) P_1 resp. lambda^6 (beta-10)^2 (beta-11) P_2; P_m irreducible, total and lambda-degree 10 resp. 5, leading lambda-coefficients 37102665600 and 240240 | X | `logs/orbits.log` |
| b2 | F2 rows for m = 1 as in Sec. 1 (all other factors force fbar_5 = 0) | X | `logs/shapes_m1_f2.log`, `logs/factors_m1_f2_all.json` |
| b3 | I-beta: the remainder of M = L_xi/t^2 modulo (t - xi)^2 is M'(xi)(t - xi); the two sequences give N_9((t-X)t^i) = rho N_7(t^i) (asserted in the code) | X | same |
| b4 | II-beta with fbar(xi) = 0: phi_2((t-X)p) = (xi-X)(zeta-X) xi^5 N_7(p) (asserted) | X | same |
| b5 | II-alpha: each of the two eliminants has extra factors (degrees 3 and 69, resp. 5 and 77); only their gcd is a necessary condition, as the note says ("have a gcd in beta") | X | same |
| b6 | P_21 as in Sec. 1; equals branch 1's W | X | `logs/shapes_m1_f2.log`, `logs/P21_own.txt` |
| b7 | Other rows (not in the finding): m = 1 shape tests, common root and two-root elimination give exactly beta-4..beta-8 and degrees 2,3,3,3,5,6,10, as in tab:shapes | X | `logs/shapes_other.log` |
| b8 | For every candidate a, every factor H != lambda, lambda-1 of Res_beta(a, P_m) has multiplicity one; 43 orbits with the degrees of ChatGPT's list (m = 1: 23, sum 1129; m = 2: 20, sum 242; the degree-14 factor gives two orbits, degrees 14 and 56) | X | `logs/orbits.log`, `logs/orbits.json` |
| b9 | Every orbit: a place (p, beta0, lambda0) with lambda0 a simple root of H mod p, lambda0 != 0, 1, lc(a) a unit, gcd(a, P_m(beta, lambda0)) of degree one; the six rows have rank 4 mod p at every place; all eight tests have a Macaulay matrix of full column rank. Multidegrees (xi, zeta, X): Ia F4 (2,0,0) (once (3,0,0)), Ia F2 (4,0,0), Ib F4 (3,0,2), Ib F2 (5,0,3), IIa F4 (3,2,0), IIa F2 (5,3,0), IIb F4 (6,4,2), IIb F2 (6,5,3) | X | `logs/exclude_2003.log`, `logs/exclude_5003.log`, `logs/exclusions_*.json` |
| b10 | Rows (1,1),(2,1),(0,2),(1,2),(0,3) are dependent identically for m = 1, 2 (minor zero on a 21 x 21 grid, degree <= 20 in each variable) | X | `logs/rank_rows.log` |
| b11 | Planted-zero controls: for each of the eight tests, with v the opening quintic at random nodes (and psi adjusted in F2), every generator vanishes at the planted point and no multidegree up to 10 gives full rank; random v, psi are certified. Done at p = 1009 and 2003 | X | `logs/tests_controls_1009.log`, `logs/tests_controls_2003.log` |
| b12 | Genuine pre-elimination solutions at the roots of the new F2 factors, 60 digits: I-alpha cubic (all 3 roots) 1e-58; I-beta degree 15 (3 roots) 3e-54 or less; II-alpha degree 12 (3 roots) 1e-39 or less; II-beta degree 42 (3 roots) 7e-66 or less, against 3e-9 at beta = 3 | N | `logs/shape_controls.log` |

**Lifting argument [P]** (as `lem:place` and `lem:macaulay`). Let L = Q(lambda) with H(lambda) = 0.
Since H has multiplicity one in Res_beta(a, P_m), exactly one root beta of a has P_m(beta, lambda) = 0, so
beta lies in L. A simple root lambda0 of H mod p gives (Hensel) an embedding L -> Q_p, a place of degree one;
beta is integral there (lc(a) is a unit) and reduces to the unique common root beta0 of a and
P_m(., lambda0) mod p. fbar(beta), f, J f and the pairing constants (denominators divide (14!)^2 and
small integers) are integral. If the six rows have rank 5 over L there is no partner; otherwise (rank 4)
the partner is the cofactor vector of four rows whose 4x4 minor is a unit, and its reduction is what the
code uses. The pivot minor that defines the coordinates of V_6/S_v is a unit, so the reduced test equations
are the reductions of the test equations over L, as multihomogeneous forms in (xi0:xi1), (zeta0:zeta1),
(X0:X1). A full-column-rank Macaulay matrix mod p has a maximal minor that is a unit, so over L the ideal
contains all monomials of that multidegree and the test has no zero in (P^1)^k over any extension of L.
Conjugate fields are isomorphic, so the whole orbit is excluded.

## 4. Differences from the note and from earlier checks

1. **m = 2 row of tab:shapes (not part of the finding).** Following the note's m = 2 argument (shape tests on
   fbar; two-root elimination with (t-1) fbar'; lem:v2f4) I get beta - 6, ..., beta - 9 and the factors of
   degrees 2, 3, 3, 3, 10, i.e. two factors fewer than the table's "degrees 2,2,3,3,3,3,10". The two missing
   ones, 2b^2 - 17b + 41 and 17b^3 - 400b^2 + 3097b - 7862, are in ChatGPT's list and, according to
   `../o14_section8_b/CHECK.md` Sec. 3, come from a two-root elimination with t fbar' at m = 2, which the
   note's m = 2 argument does not use. Harmless: both orbits are excluded here (and in section8_b).
   Suggestion: either list them as "also excluded" or drop them from the m = 2 row.
2. **ChatGPT's degree-14 factor.** My gcd of the norms Res_lambda(gamma_j, P_2) of the reduced cofactors of
   the rows (1,1),(0,2),(1,2),(0,3) is (beta-9)(beta-10)^2(beta-11)^3(beta-12)^4, without a degree-14
   factor; together with item a2 this confirms the note's remark that the degree-14 factor is not needed
   (it comes from a different choice of rows, as `../o14_section8_v2f4_exact/` also notes). Both of its
   orbits are excluded here anyway.
3. **lem:v2f4 needs less than its proof uses.** Only the II-beta relations for j = 2..5 and N_9(J^2 q) = 0
   are needed, and the partner enters only through nu_2..nu_6, which are lambda^(k-2) times polynomials in
   beta (item a4); this is why the note's forms become binary forms in (xi, lambda) and why P_2 is not
   needed. Optional simplification for the note: state that nu_k = c lambda^(k-2) w_k(beta) and eliminate
   in units of lambda.
4. **Extra candidates.** The 43 orbits of the note's count include beta in {-5,-4,-3,-1,0,1,2} (both m), the
   two m = 2 factors of item 1 and the degree-14 factor (two orbits): 18 orbits that my derivation of the
   case split does not produce. I excluded all 43. My own 25 orbits are a subset of the 43 (the factor
   polynomials agree exactly with ChatGPT's candidate lines).
5. **Multidegrees.** My certificates use the smallest multidegree found by search, e.g. (6,4,2) and
   (6,5,3) for II-beta, smaller than ChatGPT's prescribed (7,4,4); any multidegree with full column rank
   proves the test.
6. No error found in the note's statements of these two steps. The content
   const lambda^4 (beta-11)(beta-10)^2 in the proof of lem:v2f4 is confirmed (a1); the note's final
   resultant (beta-12)^6 (beta-11)^8 ... in that proof was not recomputed (different route).

## 5. Quoted inputs (not rechecked here)

The setting of sections 2-3 of the note (tight cuts, `lem:set-cuts`, the opening classification and the
form of N_7 on V_5, eq:stage9, `lem:central`, `lem:fourcols`, the endpoint relation and its recurrence),
and the hand derivations of the case split of `prop:endpointcases` that produce each equation; I
implemented the equations as stated there and re-derived by hand the ones in items a5, a6, b3, b4 and:
the I-alpha pair condition 4(t1+t2)^2 = 15 t1 t2 (roots of 6t^2 - 15 xi t + 10 xi^2) [P]; the I-beta
sequences sigma^(1), sigma^(2) and the 2x2 determinant on fbar, J^2 q [P]; the cross-product form of
(t - G)h and the two allowed N_9 in II-beta with fbar(xi) = 0 [P]; the opening tests T1-T4 at the right end
(N_9 kills U_6(9), which contains S_v, h, th, Jh and J^2 q; Jp in S_v in F4; (t - G)p in S_v and
<J^2 h, J f> = 0 in genuine F2, since A'^2 x_h vanishes through reflected stage 11 and A x through 13) [P].

## 6. Files

`code/`: `common.py`, `flintutil.py`, `v2f4.py`, `v2f4_controls.py`, `shapes_m1_f2.py`, `shapes_other.py`,
`shape_controls.py`, `orbits.py`, `opening_tests.py`, `exclude_orbits.py`, `tests_controls.py`,
`rank_rows.py`, `run_exclusions.sh`. `logs/`: one log per script, `factors_*.json`, `orbits.json`
(0.3 MB, regenerable in about 2 minutes), `exclusions_2003.json`, `exclusions_5003.json`, `P1.txt`, `P2.txt`,
`P21_own.txt`.
