# A general certifier for second parts, and an explicit method of order 28 with 89 stages

Date: 2026-12-11. Research agent for the realization supervisor. **Checked by two checkers, `../checks/certify28_a/CHECK.md` (first part) and `../checks/certify28_b/CHECK.md` (second part): "holds with corrections"; the corrections are made in Section 5.7. The supervisor checked (2026-12-11) that the corrected first-part balls of `data/pred28_exact.json` contain the first-checker's own certified first part (all 1744 entries; the 47 exact entries 0 and 1 agree), and that `logs/c28.log` of the corrected run passes.** Plan: `../certify_strategy/STRATEGY.md`, Section 4.2, item 1.
Labels: [P] proved here by hand; [X] exact computation; [I] interval (ball) arithmetic, FLINT arb through `../checks/orders20_23_exact/ballc.py`; [N] numerical; [Q] quoted from a file of the project (path given); [H] my judgment.

## 0. Status

1. **Order 28 with 89 stages [I + P].** There is an explicit Runge-Kutta method with 89 stages and real algebraic coefficients that satisfies the order conditions of all rooted trees of orders 1 to 28; 29 b c^28 - 1 = -1.83340889000e-11 (radius 2.5e-23), so its order is exactly 28. It lies within 4.8e-80 (relative to max(1, |a_ij|)) of the stored numerical method `../moderate/explicit8/methods/erk28_89_a.txt` (removed 2026-12-12; see realization/cleanup/METHODS.md) (FINDINGS 134). The best exact method at order 28 so far has 94 stages (FINDINGS 123). The proof is a Krawczyk test on the full Lemma-A system of the second part (155 equations in 155 unknowns, 2000 bits), uniformly over the enclosed marks of the first part (radius 8.7e-603 to 2.6e-602 for the first four, 1.02e-587 for the fifth), plus Lemma D (Section 3, proved here), Lemma A and Theorem E of BUILD. It uses ChatGPT's certificate of the 47-stage first part (`cgpt/certify-28-30/predict.py 29`), which the first-part checker found correct and reproduced with its own 310-equation formulation (`../checks/certify28_a/CHECK.md`, quoted from the coordinator's summary; I did not reread that file in full).
2. **Control [I]:** the same program at order 26 with 76 stages (FINDINGS 158, proved and checked) passes, and it leaves out exactly the four equations that the earlier checker proved dependent by hand (at stages 17', 20', 24', 29'), with the same minor values (-0.200813, 0.166667, 0.142857, -0.174814; `../checks/orders26_27_exact/logs/second26.log`).
3. **28/88, word TEp, e = 13 [I, trial only]:** the same program, with the marks of the stored zero taken as exact numbers, passes Krawczyk's test on 210 equations; Lemma D removes exactly the 9 predicted equations; all new nodes are certified distinct, which excludes the second branch of TEp (`../moderate/explicit13/NOTES.md`, Section 2). This is **not** a certificate: the marks of the 41-stage first part `k12_W4a4` are enclosed by ChatGPT only to about 1e-49, which is too wide (Section 5.5).
4. A correction to STRATEGY.md, Section 5.2, item 1: the stored zero `t28b_1` was built with the marks of `../moderate/explicit5/data/k13_A1.json`, not of the older file `marks13_A1.txt`; these marks agree with ChatGPT's certified ones to better than 1e-109 (ChatGPT's Newton steps from the json data are at most 4.3e-110, `pred_dump.log`). The Newton zero on the slice with ChatGPT's marks is 2.5e-121 from the stored zero [I].

## 1. Notation

Same as BUILD = `../nonlinear/build/NOTES.md` and `../checks/orders26_27_exact/CHECK.md`, Section 2.
- P_j: polynomials of degree <= j in s; J: integration from 0, (Jp)(s) = int_0^s p; s: multiplication by s. A functional nu on P_j is stored as its moments nu(1), nu(s), ..., nu(s^j). E_x: evaluation at x; I_x = E_x J.
- (nu J)(p) = nu(Jp) and nu((s-y) .) are the *integration* and *multiplication predecessors* of nu.
- Second part: a linear system (At, Ct, zt), the 15-stage exact opening (opening 5 of `../moderate/explicit9/data/openings.json`, family IIa) followed by the new stages 1..N (N = 19 at orders 26-28 with e = 12) and the I chain stages. Each stage has a *row* r (a vector over the stages), an order, a node and a functional (BUILD, Section 3; CONSTRUCT).
- L(j) = the list of functionals of the rows of order >= j available at a given moment; for the opening, the fixed independent lists BASE[j] of `second.py` (j = 7, 8, 9: E_0 and the opening rows of orders 7-9; j >= 10: E_0 only). U(j) = {p in P_j : nu(p) = 0 for all nu in L(j)}. Because E_0 is in every L(j), U(j) lies in s P_(j-1).
- e: order of the linear second part (12 here); I: number of chain stages; marks 0, a, a r_1, ..., a r_(g-2) (g = n+1-I marks, n = dense order of the first part); d: time scale of the second part (physical node 1 - d c); psi_I(p) = int_0^1 prod_marks (1-t-m) p(t/d) dt, psi_(i-1) = psi_i((s-x_i) .) (x_i: chain nodes). This is the functional psi of Theorem E in the variable of the second part.

## 2. The equations (what `cert2.py` imposes)

For new stage k of order o, node y, functional f (all moments f(1), ..., f(s^o) are unknowns):
- (A_J) f J kills U(o-1): one equation per basis vector of U(o-1);
- (A_s) f((s-y) .) kills U(o-1): one equation per basis vector of U(o-1), **except dim U(o-2) of them, left out by Lemma D** (only at stages with o-2 >= 7; at the order-8 stage none is left out);
then the chain: psi_0 kills U(e); for i = 1, 2, ...: psi_i J kills the annihilator of L(e) + <psi_1, ..., psi_(i-1)> on P_e, until these functionals span P_e^*.

Implementation: the conditions "f J in span L(o-1)" are written as the residuals of a fit of f J by L(o-1) on a square minor (a set of o monomials chosen once from midpoints and then frozen); the residual on a monomial s^i outside the minor equals -f J(p_i), where p_i is the basis vector of U(o-1) with coefficient 1 at s^i and 0 at the other monomials outside the minor. So the residuals are exactly the equations (A_J), (A_s) on this basis [P, two lines: if W solves M_I W = t_I then M_i W - t_i = -t(p_i) for p_i = e_i - M_i M_I^(-1) e_I].

## 3. Lemma D [P]

**Inclusions.** Write U_0(j) for the annihilator of BASE[j] alone (the opening). Suppose (a) J U_0(j-1) and s U_0(j-1) lie in U_0(j) for j-1 >= 7, and (b) every new row added so far, of order o with node y and functional nu, satisfies (A_J) and (A_s), i.e. nu J and nu((s-y) .), restricted to P_(o-1), lie in span L(o-1) at the moment the row was added. Then at every moment of the construction **J U(j-1) and s U(j-1) lie in U(j)** for j-1 >= 7.

*Proof.* Let g be in U(j-1) (current lists) and nu in L(j); we show nu(Jg) = nu(sg) = 0. Jg and sg lie in P_j.
- nu in BASE[j]: U(j-1) is contained in U_0(j-1) (more functionals kill less), so Jg, sg lie in U_0(j) by (a), and nu kills them.
- nu a new row of order o >= j with node y: nu is also in L(j-1) (o >= j-1), so nu(g) = 0. The list L(o-1) at the time nu was added is contained in the current L(j-1) (o-1 >= j-1, and lists only grow), and a functional in span L(o-1) restricted to P_(j-1) is in span L(j-1) restricted to P_(j-1). So by (A_J), nu(Jg) = (nu J)(g) = 0, and by (A_s), nu(sg) = nu((s-y)g) + y nu(g) = 0. QED
Hypothesis (a) consists of exact facts [X] (`exact_opening.py` of `../checks/orders20_23_exact`, rerun on our openings, logs `exact_opening26.log`, `exact_opening28.log`): U(7) = <u, b>, U(8) = <u, su, Ju, b, Jb> with sb = 2Jb + L0 u + L1 su + L2 Ju, U(9) = span of B8, J B8, s B8 (B8 = the list of U(8)), and U(j) = s P_(j-1) for j >= 10 (only E_0 has order >= 10). So J U(7), s U(7) lie in U(8), and J U(8), s U(8) lie in U(9); for j-1 >= 9, U_0(j) = s P_(j-1) and the inclusions are trivial. Hypothesis (b) holds at a zero of the reduced system by induction over the stages: at stage k, (A_J) is imposed in full, and the left-out part of (A_s) follows from Lemma D below, which uses (b) only for the rows of the stages before k.

**Lemma D.** *Let a new stage of order o >= 9 with node y and functional f satisfy (A_J). Then f((s-y)Jg) = 0 for every g in U(o-2).*

*Proof.* g is in U(o-2), so sg and Jg are in U(o-1) by the inclusions, and g itself is in U(o-1) (L(o-1) is contained in L(o-2), and P_(o-2) in P_(o-1)). The identity s Jg = J(sg) + J(Jg) holds (both sides vanish at 0 and have the derivative Jg + sg). So f((s-y)Jg) = f(J(sg)) + f(J(Jg)) - y f(Jg), and each term is f J applied to an element of U(o-1), which is 0 by (A_J). QED

**Which equations can be left out.** Let p_i (i outside the minor) be the basis of U(o-1) of Section 2 and g_1, ..., g_m a basis of U(o-2). An element q of U(o-1) is q = sum over i outside the minor of q_i p_i (q_i its coefficient of s^i). With q = J g_l: sum_i (J g_l)_i f((s-y)p_i) = 0, l = 1..m. If the m x m matrix of the coefficients (J g_l)_i, i in a set S of m monomials outside the minor, is regular, then the equations f((s-y)p_i), i in S, are linear combinations of the others, and the others imply them. `cert2.py` chooses S once (pivoting on midpoints) and certifies the regularity of this minor on the final box [I]. This is the argument of `../checks/orders26_27_exact/CHECK.md`, Section 8, for m = 1, now for any m.

## 4. Sufficiency: what a zero of the reduced system gives, and what else is checked

At a zero of the reduced square system (certified by Krawczyk's test, uniformly in the marks of the first part):
1. All (A_J), (A_s) hold at every new stage (kept ones by the zero, left-out ones by Lemma D, stage by stage in order).
2. *Each new stage exists* by Lemma A for linear systems (LOWER Lemma 1 = BUILD Lemma A without (R3); BUILD, Section 1, remark after Lemma A): its integration predecessor is a combination of rows of order >= o-1 (by (A_J)), its multiplication predecessor m' likewise (by (A_s)); the new row is m = m'(C - y)^(-1), z = f(1) + m z, A-row g + mA. Hypotheses checked on the box [I]: the node y differs from every earlier node where m' is nonzero (here: from all earlier nodes; every division by (c_i - y) in `cert2.py` is a certified ball division); the minors of all fits regular (certified solves).
   In the convention of the linear system (rows r = delta_s - m, zt_s = f(1) + m zt) no division by zt_s occurs: neither the proof of LOWER Lemma 1 nor the proof of Theorem E (BUILD, Section 3) divides by an entry of zt (Theorem E divides by z_s = rho_s / pi(X2_s), which (H3) makes nonzero); zt_s != 0 would be used only for a final rescaling of the stage, which is not done here. (Confirmed by the second-part checker, `../checks/certify28_b/CHECK.md`.) The smallest |zt| of the new stages is reported anyway.
3. *Chain* (BUILD, Lemma D of Section 4 and Theorem E, (H1), (H2)): psi_0 in span L(e) gives the row rho_0 of order e; chain stage i (node x_i, order e+1) has the multiplication predecessor psi_i((s-x_i) .) = psi_(i-1) (exact by the definition of psi), which is the row rho_(i-1) (used as m' with prev = rho), and its integration predecessor psi_i J in span L(e) + <psi_1..psi_(i-1)>, which is the equation of the chain block. So rho_i (C - x_i) = rho_(i-1); rho_I C^i has order e+1 for i <= I-1 and order e for i = I: (H1), (H2) (BUILD, Section 4, Lemma D proof, last two sentences).
4. Front e: at the end, e+1 rows of order >= e are independent on P_e [I] (the coefficient rows H_k), so the second system is admissible at e.
5. (H3): every entry of rho nonzero [I]; no physical node 1 - d c_s equals a mark [I]; the marks distinct [I].
6. Theorem E (BUILD, Section 3, [Q], checked in `../checks/nonlinear/CHECK.md`) then gives classical order p = n + e + 2 = 14 + 12 + 2 = 28 with s0 + g' + n2 = 47 + 0 + 42 = 89 stages: the first part has dense order n = 14 with g = 7 marks 0, a, a r_1..a r_5 at existing stages with stage error valuation >= 15 (the stage 1, the endpoint of the seed and the five evaluation stages); e = 12 <= n.
7. Real algebraic coefficients: every coordinate is a regular isolated zero of polynomial equations with real algebraic data (the opening in Q(k)(sqrt disc), the marks real algebraic by ChatGPT's predictor certificate, fixed coordinates dyadic rationals), so it is real algebraic; the tableau is rational in these numbers.

What is **not** proved here and is used: the first part (the 47-stage predictor with dense order 14 and its marks) is ChatGPT's certificate `cgpt/certify-28-30/predict.py 29` (log `predict29.log`). When this note was first written no checker of ours had checked it; the first-part checker has since found it correct (`../checks/certify28_a/CHECK.md`). I reran it unchanged (`cgpt_pred_dump.py`; same numbers as ChatGPT's log) and used its certified enclosures; my `pred28.py` rebuilds the first part's tableau from them but does not re-prove its dense order.

## 5. Results

All on the workstation, one core per run, logs in `logs/`.

### 5.1 First part [I, using ChatGPT's certificate]

- `pred_dump.log`: ChatGPT's predictor certificate rerun unchanged gives the numbers of `cgpt/certify-28-30/predict29.log` (Krawczyk n = 137, radius 1e-85, image 7.59e-135, contraction 7.59e-50). A second Krawczyk test on radius 1e-400 around the same center passes (contraction 7.6e-365, image 7.6e-765); its box lies inside the first, so it encloses the same zero. The input files have the git blob hashes of the index.
- `pred28_exact.log`: seed = the checker's enclosure of the order-16 seed (`a16.log`, `b16.log`: Krawczyk boxes 1e-390 and 1e-330, tableau radius 7.4e-607, within 4.4e-109 of the stored decimals, 17 b c^16 - 1 = -4.249e-7), written to 320 digits and read back as balls of radius 1e-318 max(1, |value|). Ten stages: smallest |z| 0.0262, new nodes at least 6.6e-4 from all earlier nodes, except the first evaluation stage at the node x_1 of the stage before it (a pure evaluation, m = 0, no division). Fifth mark = simple root of J u: 0.09566752899951963585884085983..., radius 1.02e-587, u(x5) = 2.66e-9 (so the root is simple). 47 stages, max|a| 1.8e7, radius of the tableau 5.8e-293, of the dense rows 4.7e-292. The combinations whose consistency is guaranteed by ChatGPT's certificate have residuals <= 3.9e-566, and every residual ball is tested to contain 0 (the program stops otherwise). The output `data/pred28_exact.json` writes 700-digit midpoints with radii that cover the printing error (Section 5.7).

### 5.2 Second part and join [I] (`c28.log`)

| quantity | value |
|---|---|
| coordinates (d, a, x_1..x_8, nodes and all moments of 19 new stages) | 250 |
| equations: stage conditions 132 - 4 (Lemma D, new stages 2, 5, 9, 14, monomials s^4, s^5, s^7, s^8) + chain 6+6+5+4+3+2+1 | 155 |
| fixed coordinates (slice and gauge, pivoted QR of the row-normalized Jacobian at 60 digits; values = the stored values rounded to 120 significant digits, exact decimal rationals, recorded in `box.json` under "fixed") | 95 |
| last QR pivot kept; largest remaining column norm | 1.9e-17; 2.6e-61 |
| Newton (marks at their midpoints): distance from the stored zero | 2.9e-120 (the fixed values are the stored ones rounded to 120 digits) |
| Krawczyk, marks as balls (radius 8.7e-603 to 2.6e-602 for x_1..x_4, the parse radius at 2000 bits; 1.02e-587 for x_5): radius 1e-200 / 1e-250 | passed; image 9.9e-347 / 9.9e-447; norm(1 - Y F') 9.9e-147 / 9.9e-197 |
| Lemma D minors (coefficient of J g on the left-out monomial) | -0.164169, 0.200000, -0.166111, 0.125000, all certified nonzero |
| equal nodes | only the four pairs inside the opening; other physical nodes at least 3.1e-4 apart |
| smallest |zt| of the new stages; smallest |rho|; node to mark; two marks | 9.0e-7; 1.17e-11; 8.3e-4; 0.041 |
| tableau (47 + 42 = 89 stages): largest radius; max|a|; max|b| | 4.76e-272; 3.75e25; 1.02e6 |
| (j+1) b c^j - 1, j = 0..27 (0 by the proof): every ball tested to contain 0 | yes, largest 2.1e-275 |
| **29 b c^28 - 1** | **-1.83340889000e-11 +/- 2.5e-23** |
| distance to `erk28_89_a.txt` (removed 2026-12-12; see realization/cleanup/METHODS.md) relative to max(1,|a|) | 4.8e-80 |
| run time; peak memory | 57 s; 101 MB |

Real algebraic: the opening is exact over Q(k)(sqrt disc) [X]; the seed and the first part are regular zeros of rational systems (checked certificate of FINDINGS 137; ChatGPT's predictor certificate); the second part is a regular zero of a polynomial system with real algebraic coefficients and dyadic fixed values; the tableau is rational in all of these.

### 5.3 Tests of the tableau [N] (`out28/tableau.txt` (removed 2026-12-12; see realization/cleanup/METHODS.md), midpoints, 150 digits)

| test | orders 1-28 | order 29 |
|---|---|---|
| all rooted trees by spans (`ballc.trees`, in `c28.log`) | largest defect 6.3e-223 | 1.0e6 (fails) |
| `forest_random.py`, seed 1, 150 digits (`forest28.log`) | largest relative defect 1.5e-119 | 1.9e-8 (fails) |
| `series_test_own.py`, three random nonlinear systems, 100 digits (`series28.log`) | relative defects <= 1.9e-74, 2.6e-73, 2.0e-65 | 0.019, 0.017, 1.9e4 (fails) |

### 5.4 Controls

- **Order 26, 76 stages** (`c26.log`, Section 0, item 2): 155 equations, 94 fixed coordinates, Krawczyk radius 1e-70 and 1e-75 passed (image 1.2e-82, norm 2.3e-16, 2.3e-21) with the marks blown to radius 1e-120. Opening: `open26.log` reproduces ChatGPT's `opening26.json` exactly (the hidden parameters come out as their tuple 1.281388, ..., 0.596434), which validates `make_opening.py`. The first attempt with marks of radius 1e-100 and box 1e-80 failed (image 1.2e-62 > 1e-80), see 5.5; the log of that attempt was overwritten by the rerun.
- **Negative controls** (`ctl28.log`, box 1e-200): Krawczyk's test is rejected when 1e-40 is added to one of four unknowns at the center (4 of 4), to one equation (equations 4, 17, 95, 122, 149 and 155, the last one tried twice; 149 and 155 are chain equations), or to one mark ratio (5 of 5); unchanged, it passes.
- **Exact openings** (`exact_opening28.log`, `exact_opening88.log`): all 1023 words through length 9 exact, U(7), U(8), U(9) of dimensions 2, 5, 8 spanned by the listed polynomials, the identity s b - 2 J b = L0 u + L1 s u + L2 J u.
- **Superseded first runs** (`logs/superseded_*`): with the 115-digit seed and its proved bound 2.81e-49 the enclosure of the first part had radius 1.6e-23 and that of the tableau 0.013 (29 b c^28 - 1 not certified); the Krawczyk tests themselves passed there too. The checker's seed enclosure (radius 7.4e-607) removed this problem.

### 5.5 What limits the method; 28/88 [I, H]

- **Sensitivity to the marks.** In ball arithmetic the image radius of Krawczyk's operator is about 1e37-1e38 times the radius of the marks (26: 1e-100 -> 1.2e-62, 1e-120 -> 1.2e-82; 28: 4e-117 -> 5e-80). [H] Most of this is probably overestimation (the marks enter psi through a product of 7-8 linear factors and then many fits), not true sensitivity; a mean-value form in the marks would reduce it. With tight marks (the predictor at 28/89 re-enclosed at radius 1e-400) this does not matter.
- **28/88** (`t88.log`): with the marks of the stored zero `b28w_1` taken as exact, Krawczyk's test passes on 210 equations (radius 1e-90 and 1e-100; image 4.9e-141, 4.9e-161; 118 fixed coordinates; last QR pivot 8.2e-13). Lemma D removes 9 equations (new stages 2, 5, 9, 13 (two), 14, 18 (two), 19). New nodes certified distinct from all earlier ones (smallest physical distance 1.3e-3), smallest |rho| 6.2e-9, (H3) holds. To make this a certificate, the marks of the first part `k12_W4a4` must be enclosed much more tightly than ChatGPT's 2.7e-49 for the last mark (`cgpt/certify-28-30/predict28.log`): with the factor 1e37 above, the image would be about 1e-12. Their predictor box is uniform in a box of radius 1e-72 around printed seed data, and the 41-stage first part has product conditions that depend on the seed. Needed: the seed enclosure of FINDINGS 159 (radius 1e-187 or better) as input to their predictor equations, a Krawczyk test on a smaller box, then this certifier and the join. [H] A few hours of work, not attempted here.

### 5.6 What a checker must verify

1. Lemma D and the inclusions (Section 3), and that the residuals of the fits are the equations on a basis of U(o-1) (Section 2).
2. That `cert2.py` imposes exactly (A_J), (A_s) minus the left-out equations, and the chain conditions; that all pivots and the left-out monomials are chosen once (from midpoints) and then frozen; that no midpoint replaces an enclosure in the equations, the Krawczyk test, the minors or the join; that the marks enter as balls in Krawczyk's test and afterwards.
3. Sufficiency (Section 4): Lemma A for linear systems (no division by zt; Section 4, item 2), the chain rows and (H1), (H2), front e, (H3); Theorem E with n = 14, e = 12, g = 7, I = 8 and the mark stages [0, 31, 42..46] of the first part (first stage, endpoint of the seed, five evaluation stages); e <= n.
4. **The first part**: ChatGPT's certificate `cgpt/certify-28-30/predict.py 29` (dense order 14 of the 47-stage predictor for all rooted trees; their text in `order29.md`) was checked in `../checks/certify28_a/` after this note was first written; `pred28.py` only rebuilds the tableau from its enclosures (Lemma-A formulas, as `../moderate/explicit9/real.py`, class Sys). 
5. The join code, copied from `../checks/orders26_27_exact/second.py` (checked there) with 13 replaced by e+1 and the mark stages of this first part.
6. Independently: a second formulation (another program, for example Julia/Arblib, or ChatGPT's reduced equations) of the second part, and the trees/series tests on `out28/tableau.txt` (removed 2026-12-12; see realization/cleanup/METHODS.md).

### 5.7 Repairs after the two checks (2026-12-11)

The first-part checker (`../checks/certify28_a/CHECK.md`) and the second-part checker (`../checks/certify28_b/CHECK.md`) both gave "holds with corrections". Both checkers found that the input files of the first certificate run did not enclose what they described. Each reran `cert2.py` on corrected inputs, and it passed with the same numbers. The repairs here, and the final runs (v3), are:
1. (P1) `pred28.py` wrote 420-digit midpoints with radii down to 1e-768. So 4 marks, 10 tableau entries and 65 dense-row entries of `pred28_exact.json` were not enclosed. Now every json written by the programs (`pred28_exact.json`, `pred_dump.json`, `box.json`) has 700-digit midpoints (1250 in `pred_dump.json`), with a radius >= |printed midpoint - midpoint| + radius, rounded up by 1e-3.
2. (P2) `loadx` dropped the rounding error of parsing a decimal at 2000 bits. It now keeps it (`blow(m, 1.0001 r + rad(m))`), and so does the reading of the seed in `pred28.py`. The mark radii became 8.7e-603 to 2.6e-602 (x_1..x_4) and 1.02e-587 (x_5). ChatGPT's dumped balls lie inside the new mark balls (checked in exact rational arithmetic).
3. `box.json` recorded the fixed coordinates as 400-digit renderings of 2000-bit dyadic numbers. The fixed values are now the stored values rounded to 120 significant digits, which are exact decimal rationals. They enter as balls, so the certificate is uniform in them, and `box.json` records the exact strings.
4. "All balls contain 0" was printed without a test. Now `cert2.py` and `pred28.py` stop with an error if a residual of an overdetermined combination, or (j+1) b c^j - 1 for j < p, excludes 0.
5. The statement on zt in Section 4, item 2 is no longer [H]; the reason is given there.

After these changes every number of Sections 5.2-5.4 is reproduced. The only differences: the distance of the Newton zero from the stored zero (2.9e-120 instead of 2.5e-121, because of the 120-digit fixed values) and the tableau radius (4.76e-272). Logs of the earlier runs: `logs/superseded_v1_*` (before P1, P2), `logs/superseded_v2_*` (after P1, P2, before items 3, 4). SHA-1 of the programs of the final runs: cert2.py 564fbd39a505, pred28.py 1371d73a0f04, cgpt_pred_dump.py 9938891a0408, make_opening.py c76ea317e479, marks_from_json.py f56118bc5ab6.

## 6. Commands

All steps run with `sh run.sh REPO WORK STEP` (REPO: a copy of the repository; WORK: a folder containing `ballc.so`, built from `../checks/orders20_23_exact/ballc.c` with FLINT 3; on the workstation FLINT 3.6.0 of the conda environment `~/rk_msolve/env`). One single-threaded process per step; Python 3 with mpmath 1.2.1, numpy, scipy, sympy 1.12. No random choice enters a certificate (the random words of the [N] tests use fixed seeds). Steps:

| step | programs | what it does | time (workstation, one core) |
|---|---|---|---|
| `seed16` | `../checks/orders16_21_exact/a16.py`, `b16.py` (the checker's own programs of FINDINGS 137, unchanged; need python-flint, installed into `~/rk_certify28/pylib`) | the order-16 seed enclosed with radius 7.4e-607, written to 320 digits (`s31_320.txt`, not kept: 3 s to regenerate) | 3 s |
| `pred` | `cgpt_pred_dump.py`, `pred28.py` | reruns ChatGPT's predictor certificate unchanged (box 1e-85), then a second Krawczyk test on a box of radius 1e-400 inside it; dumps the enclosures; rebuilds the 47-stage first part from `s31_320.txt` (each entry a ball of radius 1e-318 max(1,|value|)) and computes the fifth mark | 12 s + 1 s |
| `open26`, `open28` | `make_opening.py`, `../checks/orders20_23_exact/exact_opening.py` | exact openings with the hidden parameters of the build; exact check of the opening rows and of U(7), U(8), U(9) | 20 s each |
| `c26` | `marks_from_json.py`, `cert2.py` | control: order 26, 76 stages (marks of the stored zero as rationals, blown to radius 1e-120; no join) | 63 s |
| `c28` | `cert2.py` | **the certificate at order 28**, join, enclosure of the tableau, 29 b c^28 - 1, tableau `out28/tableau.txt` (removed 2026-12-12; see realization/cleanup/METHODS.md) | 57 s |
| `ctl28` | `cert2.py ... controls` | negative controls | 158 s |
| `t28`, `t88` | `cert2.py` | trials with the marks of the stored zeros taken as exact (no join); `t88` = 28/88 (also makes and checks `opening88.json`) | 39 s, 89 s |
| `trees28` | `../checks/tools/forest_random.py` (seed 1, 150 digits), `series_test_own.py` | all rooted trees through order 29 on random elements of their spans; power series on three nonlinear systems through h^29 | 65 s, 7 s |

Order used: `seed16`, `pred`, `open28`, `c28`, `trees28`, `ctl28`; `open26`, `c26` (control). Peak memory of every run below 170 MB.

Files here: the programs above, `run.sh`; `logs/` (all logs of the final runs; `superseded_*seed115`: first runs with the 115-digit seed, whose proved bound 2.81e-49 gave a useless tableau enclosure, Section 5.4; `superseded_v1_*`, `superseded_v2_*`: runs before the repairs of Section 5.7; `workstation_pids.txt`); `data/`: `opening28.json`, `opening88.json` (exact openings; `opening26.json` is identical to `cgpt/certify-26-27/opening26.json` and not copied), `pred_dump.json` (ChatGPT's enclosures), `pred28_exact.json` (first part: A, dense rows, marks), `out28/box.json` (certified box: all coordinates, active ones as balls, fixed ones as dyadic rationals; the slice; the left-out monomials), `out28/tableau.txt` (removed 2026-12-12; see realization/cleanup/METHODS.md) (89 stages, midpoints, 150 digits), `out26/`, `out28_trial/`, `out88_trial/` (boxes of the control and the trials), `marks26.json`.
