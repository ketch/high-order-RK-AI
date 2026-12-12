# Check A of the order-30 method with 100 stages (`realization/certify30/`)

Date: 2026-12-11. Independent checker A (an AI agent), for the realization supervisor. Not checked by anyone else. Another checker
works in parallel; we did not coordinate.
Checked: `../../certify30/NOTES.md` (all of it), `run.sh`, the copied programs, `logs/`, `data/opening30.json`,
`data/out30/box.json`, `search/solutions/s100_p30_certify30.txt`; against `../../certify28/NOTES.md` (Sections 2-4), BUILD =
`../../nonlinear/build/NOTES.md` (Sections 1, 3, 4) and `../nonlinear/CHECK.md` (Theorem E rows).
Labels: [P] proved or rederived by hand here; [X] exact computation; [I] interval (ball) arithmetic; [N] numerical; [Q] quoted.

## Verdict

**Holds with corrections.** The one correction concerns how a test is described (Section 5.3 of NOTES), not the claim.

There is an explicit Runge-Kutta method with 100 stages and real algebraic coefficients of classical order exactly 30, given the
47-stage first part checked at order 28 (`../certify28_a/`, `../certify28_b/`, FINDINGS 174). My own formulation of the second part
(820 equations in 820 unknowns, with fit coefficients as unknowns, own Lemma-D choices and own code) passes a Krawczyk test on cert2's
slice. Its enclosure overlaps cert2's certified box in all 425 coordinates, so it is the same point. My own Lemma-A build of the
linear system gives (H3), front e = 14 and the chain closure on that box [I]. Lemma D's hypothesis on the opening is verified
exactly with my own field arithmetic [X]. Theorem E applies with n = e = 14 [P]. The exported tableau passes all 1,011,311 rooted
trees with at most 17 vertices one by one, and fails at order 31 [N, and I for the bushy tree].

## Corrections

1. **NOTES, Section 5.3 (wording; no effect on the claim).** The table is headed "`search/solutions/s100_p30_certify30.txt`, midpoints, 150 digits". Its
   first row ("all rooted trees by spans, `ballc.trees`, in `c30.log`, largest defect 9.0e-174") was not computed on that file.
   `cert2.py` calls `trees(AA, bb, ...)` on the midpoints of the in-memory 2000-bit enclosure. On the 150-digit file the defects
   are limited by the printing: about 5e-125 absolute for every tree with at most 16 vertices (Section 7). That is 1e-150 relative
   rounding times max|a_ij| = 1.46e28. Only the rows `forest_random.py` and `series_test_own.py` are tests of the file. Suggested
   wording: "all rooted trees by spans, on the midpoints of the enclosure (2000 bits), in `c30.log`".

Remarks (no correction needed):
- NOTES Section 0 item 1 and Section 5.2 give 31 b c^30 - 1 = 5.18606580102e-12 "radius 1.5e-24". That radius belongs to the
  12-digit printed ball (`arb.str(12)`). The computed enclosure is narrower. The stated ball is still a valid enclosure.
- NOTES Section 4.1 item 3 says "every residual of every such combination is tested to contain 0" for the chain combination with
  15 functionals. That combination is square, so it has no residual outside the minor. Its regularity is what matters, and it is
  certified there (and here, Section 4).

## 1. Programs identical; nothing specific to order 28 (NOTES 5.5 item 1) [X, P]

- SHA-1 of `cert2.py` 564fbd39a505, `pred28.py` 1371d73a0f04, `cgpt_pred_dump.py` 9938891a0408, `make_opening.py` c76ea317e479,
  `marks_from_json.py` f56118bc5ab6. They are identical to the working-tree files in `../../certify28/` and to the files in commit
  c977745 ("Order 28 ... checked twice"), read with `git show`. Note: these are the versions **after** the repairs of
  certify28 NOTES 5.7. Checker B of order 28 read an earlier `cert2.py` (e9885df...). The supervisor checked that the corrected run
  passes, and the repairs only concern input loading and added tests. I read the current `cert2.py` in full.
- `cert2.py` read line by line for constants tied to order 28. `e`, `I`, `K` and the stage orders come from the json. `BASE[j]` is
  set for j = 10..e+2 (here 10..16; the lists used need j <= e = 14). The chain loop stops when the list reaches e+1 functionals,
  here after psi_7 (log: chain 2..7). The join uses n0 = K+1 = 14, P = K+e+3 = 30, `Tn[:e+1]`, and the mark stages from
  `pred28_exact.json`. The asserts are generic: opening layout, `min(ORD) >= 8`, equal nodes only inside the 15-stage opening.
  `grep` for 12, 13, 19, 28, 29, 42, 89, 155 in `cert2.py`, `make_opening.py` and `marks_from_json.py` finds only a print format and
  a docstring. `pred28.py` and `cgpt_pred_dump.py` concern only the first part, which is the same 47-stage predictor here.
- `run.sh` steps match NOTES Section 6. `pred28_exact.json`: SHA-1 1df1e1c1c63b... for the committed file, the working-tree file
  and the regenerated file (`logs/pred28_exact.log` of certify30).
- `opening30.json` regenerated here with `make_opening.py` from `u30P_1.json`: byte-identical (SHA-1 46bc1f3f35b4;
  `logs/make_opening_rerun.log`). `exact_opening.py` rerun on it gives the same output as `logs/exact_opening30.log`
  (`logs/exact_opening_rerun.log`).

## 2. Lemma D for m = 2; the minors (item 2) [P, X, I]

- **The proof is valid for any m [P].** I rederived certify28 NOTES Section 3: for g in U(o-2), Jg, sg and g lie in U(o-1), by the
  inclusions with o-2 >= 7. Then f((s-y)Jg) = fJ(sg) + fJ(Jg) - y fJ(g) = 0 by (A_J). The equations at the monomials of S follow
  from the others iff g -> ((Jg)_i)_{i in S} is injective on U(o-2). Nothing uses m = 1.
- **Equivalent test without kernels (my form).** That map is injective iff no nonzero g in P_(o-2) has L(o-2)(g) = 0 and
  g_(i-1) = 0 for all i in S, since (Jg)_i = g_(i-1)/i. In other words, the square matrix [functionals of L(o-2) on P_(o-2); unit
  rows e_(i-1), i in S] is regular. This test also proves that L(o-2) is independent, so dim U(o-2) = |S|.
- **Hypothesis (a), exact, own code (`exact_open_own.py`, pure Python fractions in Q(k)(sqrt disc), [X], `logs/exact_open_own.log`).**
  The quintic is irreducible, and the norm of disc is not a square, so the field representation is unique. Over all opening
  functionals of order >= j, the ranks are 6, 4, 2 for j = 7, 8, 9, so dim U0(7), U0(8), U0(9) = 2, 5, 8. **J U0(7), s U0(7)
  lie in U0(8), and J U0(8), s U0(8) lie in U0(9)**, exactly. For j = 10 only E_0 has order >= 10, and E_0 is evaluation at 0
  (checked). Control: with the last moment of the order-9 functional changed by 1/1000, the second inclusion fails.
- **The minors on the certified box [I]** (`logs/own_theirs.log`). The test above is regular at all 8 Lemma-D stages, both for my
  own drop sets {2: s^7, 5: s^7, 9: s^8, 13: s^7, s^8, 14: s^8, 18: s^8, s^10, 19: s^8, 24: s^9} and for cert2's sets
  {2: s^6, 5: s^7, 9: s^7, **13: s^7, s^9**, 14: s^7, **18: s^8, s^10**, 19: s^8, 24: s^8}. The determinants for cert2's two
  2x2 cases are 9.3345e-17 +/- 2.3e-22 (stage 13) and -7.9310e-29 +/- 2.0e-34 (stage 18). The other dims of U(o-2) are 1, as in
  NOTES. The tiny values come from the normalization of the functionals; each is certified nonzero. A run with cert2's drop sets
  in my formulation also passes (`logs/own_cert2drop.log`).

## 3. Frozen choices, Section 4.1 of NOTES (item 3) [P, I]

- I agree with the argument. (1) Fit minors: a regular minor proves the list independent, and then the off-minor residuals are the
  equations on a basis of U(o-1) (two-line identity, checked). (2) The Lemma-D minors: Section 2 above. (3) The order-9 opening row
  is left out of BASE[7] and BASE[8]. This changes no span: the exact ranks 6 and 4 of all opening rows of order >= 7 and >= 8
  equal |BASE[7]| and |BASE[8]|, and these lists are certified independent by cert2's solves. psi_0 is not in the chain lists, and
  adding it would not change the span, by the chain-0 equations.
- **The 8th chain stage.** In `cert2.py` the chain system stops when L(14) + psi_1..psi_7 has 15 = e+1 elements. In the join,
  chain stage 8 is added by `add(e+1, x_8, psi_8, Tn[:e+1], rho)`, whose integration combination is a square 15x15 certified solve.
  Regularity of this matrix proves that the 15 functionals span P_14^*, so psi_8 J (restricted to P_14) is in their span. This is
  exactly the condition of Lemma A for chain stage 8. Its multiplication predecessor is rho_7, exact by the definition of psi. In
  my formulation the same holds: the 15x15 matrix has det 8.2864e-119 +/- 8.1e-126 on my box [I]. My own build of the linear
  system adds chain stage 8 with a certified 15x15 solve.
- My formulation needs no frozen fit minors at all, because fit coefficients are unknowns. It certifies the same point, which is
  independent evidence that the frozen choices do no harm.

## 4. Sufficiency and Theorem E with n = e = 14 (item 4) [P, Q, I]

- **e = n is allowed.** BUILD Theorem E assumes "admissible at e <= n". In its proof, the linearization remainder is
  O(h^(2n+3)), which is negligible iff p + 1 <= 2n + 3, that is, e <= n. Here p = n + e + 2 = 30 = 2n + 2 and 2n+3 = 31 = p+1, so
  this holds with equality. The same reading is in `../nonlinear/CHECK.md` (row "Theorem E, F and M": "negligible iff
  p <= 2n+2, that is, e <= n"), and its grid test covered e <= n, including e = n [Q]. The other uses of e: the last bracket needs
  i <= I-1+a with a <= e+1, and xi needs words of length <= e+1 (H2) or <= e (H1). These are the chain's (H1), (H2) with this e.
- g = 7 marks 0, a, a r_1..a r_5. I = n+1-g = 8 chain stages. Mark stages [0, 31, 42..46] are stage 1, the endpoint of the seed
  and the five evaluation stages. Their v >= 15 is the first-part fact checked in `../certify28_a/` (53,272 trees, stage
  conditions at the seven mark stages) [Q]. g' = 0 new marks. Count 47 + 0 + 53 = 100.
- **Second part (my own build on my certified box, `logs/own_theirs.log`) [I].** I implemented Lemma A for linear systems myself:
  A-row g + mA, m = p/(y - c), z = f(1) + m z. g and p are the combinations given by my certified fit coefficients. For chain
  stage i the multiplication predecessor is rho_(i-1). Every division by (node - earlier node) is certified. A z - C z contains 0
  at all 53 stages. Equal nodes occur only in the four opening pairs (5,4), (7,6), (14,13), (15,12). New and chain nodes are at
  least 4.49e-5 (physical 3.55e-5) from all earlier nodes. **(H3):** all 53 entries of rho are nonzero (smallest 5.17e-14), no
  physical node 1 - d c_s is a mark (smallest distance 0.00155), and the marks are distinct (0.0565). **Front e = 14:** the 15 rows
  of order >= 14 are independent on P_14 (det above). **(H1), (H2), consistency [I]:** all 65,535 words of length <= 15 were
  tested, for every new row (|w| <= its order), every chain row (|w| <= 15) and rho C^i (|w| <= 15 for i < 8, |w| <= 14 for
  i = 8). In each case r w(A,C) z - functional(w(J,t)1) contains 0 (largest 2.8e-242). Control: rho C^8 on words of length 15,
  which (H1) does not require, has a certified defect >= 3.9e-11. The smallest |z| of a new stage is 1.14e-15; there is no
  division by z (agreed with `../certify28_b/CHECK.md`, Problem 6).
- All of these numbers agree with `c30.log` (smallest |rho| 5.17e-14, node to mark 1.55e-3, two marks 0.0565, physical node
  distance 3.55e-5, |z| 1.14e-15).

## 5. First part (item 5) [Q]

It is the 47-stage predictor checked for 28/89. `pred28_exact.json` has the same SHA-1 as the committed file used there. The stored
marks of `u30P_1.json` divided by a differ from its ratios by at most 1.11e-123 (own computation). I did not recheck the first
part.

## 6. Own formulation and own interval test (item 6) [I]

`own30.py` uses python-flint 0.9.0 (arb, arb_mat) only, with nothing from `ballc`, `cert2.py` or `opening.py`. k is enclosed by an
exact rational sign change on an interval of width 2^-1069 inside [0.149, 0.150], where p' != 0. The working precision is 1100 bits.
- **Unknowns:** cert2's 425 coordinates (d, a, x_1..x_8, node and moments of the 30 new stages, with the same normalization), plus
  **all fit coefficients** (wJ, wS for every new stage; c_0..c_7 for the chain): 974 in all.
- **Equations (bilinear; no kernels and no fit minors):** f J = sum wJ L and f((s-y)·) = sum wS L on P_(o-1), minus the Lemma-D
  set S_k (my own choice by complete pivoting). Chain: psi_0 = sum c_0 L(14), psi_1 J = sum c_1 L(14), and psi_i J = sum c_i
  (L(14) + psi_1..psi_(i-1)) for i = 2..7. psi_I(p) = int_0^1 prod_marks (1-t-m) p(t/d) dt, which is BUILD's psi in the unit of
  the second part (rederived), and psi_(i-1) = psi_i((s-x_i)·). For the opening part of each list I use my own independent subsets
  (greedy from the highest order: {E_0, order 9, 8, 8, 7, 7} for j = 7 and {E_0, 9, 8, 8} for j = 8, unlike cert2's BASE). Their
  spans equal those of all opening rows by the exact ranks of Section 2 and certified regular minors. **820 equations.** The
  Jacobian is hand-coded; it agrees with central differences to 3.3e-198 [N, a test of the program].
- **Slice "theirs":** cert2's 154 fixed coordinates, with the exact decimal values of `box.json`, entered as balls. The marks are
  the balls of `pred28_exact.json` (radius 3.4e-332 at 1100 bits, which contains the published radii). There are 820 active
  unknowns.
- **Result (`logs/own_theirs.log`):** the residual at the stored zero with least-squares fit coefficients is 9.7e-125. Chord
  Newton converges to 2.5e-318. The zero is 1.06e-120 from the stored zero (as in `c30.log`). **Krawczyk passes for radius
  1e-150 and 1e-200 times max(1,|x|):** max_i |K_i - x0_i|/r_i <= 4.96e-84 in both. Y is the inverse at the start point, which
  dominates this ratio. The bound uses the actual radii of the box. Enclosure radius <= 3.2e-280. **All 425 coordinates overlap
  cert2's `box.json`; the largest midpoint distance is 8.2e-309.** My box lies inside cert2's Krawczyk box (radius 1e-150), so by
  cert2's uniqueness the two zeros are the same point.
- **Variants:** with cert2's Lemma-D sets, the test passes with the same numbers and the same overlap (`logs/own_cert2drop.log`).
  With the fixed values rounded to 60 digits it also passes (`logs/own_round60.log`): this is another point of the family,
  4.3e-60 away, with (H3) and all words again verified.
- **Negative controls (`logs/own_controls.log`, box 1e-150):** the unchanged test passes. It is rejected when 1e-40 is added to
  equation 262, 368, 638, 760, 815 or 820 (820 is the last chain equation), to any of the 5 mark ratios, or to the center coordinate
  wJ28_4, wS29_10 or c2_6 (6/6, 5/5, 3/3). This run used the Krawczyk bound with the nominal radii r_j instead of the box radii
  (a difference of 1e-331 relative). The later runs use the box radii.

## 7. Tree tests on `search/solutions/s100_p30_certify30.txt` (item 7)

`trees_own.py` is my own code (own tree generator; arb at 800 bits). The tableau entries are the exact decimals of the file.
- **All rooted trees with at most 17 vertices, one by one [N; each defect is enclosed in a ball for the decimal tableau, and the
  numbers are upper bounds of |defect|, radius included]:** 1,011,311 trees, with counts equal to A000081 for every n. The upper
  bound of |b Phi(t) - 1/gamma(t)| is between 3.1e-140 (n = 1) and 6.2e-125 (n = 16), and 3.7e-120 at n = 17 (at 800 bits the
  ball radii grow for the deepest trees). The largest relative defect |gamma b Phi - 1| is 1.2e-122 through n = 16 and 2.0e-111 at
  n = 17 (`logs/trees_own16.log`, `logs/trees_own17.log`, 12 minutes, 7.4 GB).
- **Random trees [N]:** 200 per order for orders 17..32 (and 100 per order for 18..32 in the second run). Orders 17..30: largest
  relative defect 6e-109 (absolute defects are smaller by gamma). **Order 31: every tree fails** (certified lower bounds of the
  relative defect at least 6.5e-14 and 2.9e-13 in the two runs; largest 6.4e10). Order 32: every tree fails.
- **Order 31 in balls [I]:** I gave every entry a radius of 1e-149 max(1,|v|) + 1e-260. This covers the 150-digit printing of
  cert2's enclosure midpoints (enclosure radius 4.37e-264), so the balls contain the certified tableau. Then **31 b c^30 - 1 =
  5.18606580102e-12 (ball excludes 0)** and 31! b A^30 1 - 1 = -1.59e14 (excludes 0). For orders 1..30 both the bushy and the
  tall conditions contain 0. Distance of the file to `erk30_100_a.txt` (removed 2026-12-12; kept copy `search/solutions/s100_p30_certify30.txt`; see realization/cleanup/METHODS.md), relative to max(1,|a|): 4.95e-80.

## 8. Files

Here: `exact_open_own.py` (exact check of the opening hypotheses), `own30.py` (own formulation, Krawczyk, Lemma D, Lemma-A build,
(H3), words), `trees_own.py` (trees), `launch.sh` (pinned, memory-capped, detached job), `seq34.sh`, `run.sh` (all commands),
`logs/` (all logs; `pids.txt`). Workstation: one process per run, `ulimit -v` 32 GB. Peak memory 0.73 GB for
`own30.py` (about 2 minutes per run), 2.8 GB for the trees through 16 vertices (3.7 minutes) and 7.4 GB through 17 (12 minutes). Superseded: the first three
launches of `own_theirs` (two stopped at once on program errors; the third passed with the nominal-radius bound and was overwritten
by the final run).
