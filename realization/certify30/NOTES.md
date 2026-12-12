# An explicit Runge-Kutta method of order 30 with 100 stages, by certified numerics

Date: 2026-12-11. Research agent for the realization supervisor. **Checked twice** (`../checks/certify30_a/`, `../checks/certify30_b/`; both hold, one wording correction from check A applied, marked [corrected]). Model: `../certify28/NOTES.md` (FINDINGS 174, checked twice: `../checks/certify28_a/`, `../checks/certify28_b/`); plan: `../certify_strategy/STRATEGY.md`, Sections 4.2 and 5.3 (FINDINGS 186, checked twice).
Labels: [P] proved by hand (here or in the note cited); [X] exact computation; [I] interval (ball) arithmetic, FLINT arb through `../checks/orders20_23_exact/ballc.py`; [N] numerical; [Q] quoted from a file of the project (path given); [H] my judgment.

## 0. Status

1. **Order 30 with 100 stages [I + P].** There is an explicit Runge-Kutta method with 100 stages and real algebraic coefficients that satisfies the order conditions of all rooted trees of orders 1 to 30; 31 b c^30 - 1 = 5.18606580102e-12 (radius 1.5e-24; this is the radius of the printed 12-digit ball, a valid enclosure, the computed one is narrower [check A]), so its order is exactly 30. It lies within 4.95e-80 (relative to max(1, |a_ij|)) of the stored numerical method `../moderate/explicit12/methods/erk30_100_a.txt` (removed 2026-12-12; kept copy `search/solutions/s100_p30_certify30.txt`; see realization/cleanup/METHODS.md) (FINDINGS 152). The proof is the one of `../certify28/` applied to the second part `u30P_1` (word TEPt, e = 14): a Krawczyk test on the full Lemma-A system of the second part minus the equations of Lemma D (271 equations in 271 unknowns, 2000 bits), uniformly over the enclosed marks of the first part, plus Lemma D, Lemma A and Theorem E of BUILD. The first part is the same 47-stage predictor as at order 28 with 89 stages (ChatGPT's certificate `cgpt/certify-28-30/predict.py 29`, checked in `../checks/certify28_a/`); its enclosure `pred28_exact.json` was regenerated here and is byte-identical to `../certify28/data/pred28_exact.json`.
2. No program of `../certify28/` was changed: `cert2.py`, `pred28.py`, `cgpt_pred_dump.py`, `make_opening.py`, `marks_from_json.py` are copies with the same SHA-1 as there (Section 6). Only `run.sh` is new (the steps for 30/100).
3. No word-specific theory is used. The letters E, P of TEPt, which stopped ChatGPT's reductions (`../certify_strategy/STRATEGY.md`, Section 3), enter only as stages with given orders and nodes; Lemma A needs only that each new node differs from all earlier nodes, which is certified (smallest physical distance 3.55e-5).
4. The frozen choices of the program (minors, kernel bases, the monomials left out by Lemma D, and the rows left out of the fits) are justified at the certified point in Section 4.1; this is the point of `STRATEGY.md`, Section 4.2, step 1, "Frozen pivots".

## 1. Notation

As in `../certify28/NOTES.md`, Section 1, and BUILD = `../nonlinear/build/NOTES.md`. In short: P_j: polynomials of degree <= j; J: integration from 0; a functional nu on P_j is stored by its moments nu(1), ..., nu(s^j). A *row* of order j with functional nu reproduces nu applied to the exact solution through degree j. L(j): the functionals of the rows of order >= j available at a given moment; U(j) = {p in P_j : nu(p) = 0 for all nu in L(j)}. BASE[j]: the fixed lists of opening rows of `cert2.py` (j = 7, 8, 9: E_0 and opening rows of orders 7-9; j >= 10: E_0 only). e: order of the linear second part; I: number of chain stages; K + 1 = n: dense order of the first part; marks 0, a, a r_1, ..., a r_5 (g = n + 1 - I = 7 marks); d: time scale of the second part; psi_I(p) = int_0^1 prod_marks (1 - t - m) p(t/d) dt, psi_(i-1) = psi_i((s - x_i) .) (x_i: chain nodes). (A_J), (A_s): for a new stage with node y and functional f of order o, f J and f((s-y) .) restricted to P_(o-1) lie in span L(o-1).

## 2. The second part `u30P_1` and the value of e [Q, I]

- File: `../moderate/explicit12/data/u30P_1.json` (fields op = 5, e = 14, K = 13, I = 8, d, 6 marks, 8 chain nodes, 30 new stages). Word TEPt [Q: `../moderate/explicit12/NOTES.md`, table row of order 30, and `../certify_strategy/STRATEGY.md`, Section 2]. Stages of the second part: 15 (opening 5, family IIa) + 30 new + 8 chain = **53** (counted in `logs/c30.log`: "second part: 53 stages"). With the 47-stage first part: 100.
- Orders of the 30 new stages: 8, 9 (3), 10 (4), 11 (4), 12 (5), 13 (6), 14 (7).
- **e = 14.** The json says e = 14 and K = 13, so p = K + e + 3 = n + e + 2 = 14 + 14 + 2 = 30 (Theorem E). Checks of this value: Theorem E needs e <= n = 14 (holds with equality); at the end, 15 = e + 1 rows of order >= 14 are independent on P_14 [I] (front e); the chain block with e = 14 has 7 + 7 + 6 + 5 + 4 + 3 + 2 + 1 = 35 equations and the system closes after the 7th chain stage (L(14) + psi_1..psi_7 has e + 1 = 15 elements); the joined tableau satisfies (j+1) b c^j = 1 for j < 30 [I] and all rooted trees of orders <= 30 [N], and fails at order 31 (31 b c^30 - 1 != 0 [I]). The marks of `u30P_1` divided by a agree with the certified mark ratios of `pred28_exact.json` to 1.1e-123 or better (computed on the laptop at 200 digits; the stored zero was built from `../moderate/explicit5/data/k13_A1.json`, `../certify28/NOTES.md`, Section 0, item 4).

## 3. The equations and Lemma D [P, Q]

Exactly as `../certify28/NOTES.md`, Sections 2 and 3 (checked in `../checks/certify28_b/`): for each new stage, (A_J) in full and (A_s) minus dim U(o-2) equations (Lemma D), written as residuals of fits on frozen square minors; then psi_0 in span L(e), and psi_i J in span(L(e) + <psi_1..psi_(i-1)>) for i = 1, 2, ... until the list has e + 1 elements. Lemma D was proved there for any dim U(o-2) = m (one m x m minor of coefficients of J g, g in U(o-2)); here m = 2 occurs for the first time (new stages 13 and 18), and m = 1 at six stages.

Lemma D leaves out 10 equations (`logs/c30.log`):

| new stage | order | left-out monomials | minor of the coefficients of J g (certified regular on the box [I]) |
|---|---:|---|---|
| 2 | 9 | s^6 | -0.241608 |
| 5 | 10 | s^7 | 0.142857 |
| 9 | 11 | s^7 | 0.142857 |
| 13 | 12 | s^7, s^9 | 2 x 2, regular |
| 14 | 12 | s^7 | -0.112489 |
| 18 | 13 | s^8, s^10 | 2 x 2, regular |
| 19 | 13 | s^8 | 0.125 |
| 24 | 14 | s^8 | -0.105118 |

This is the count predicted by `STRATEGY.md`, Section 5 (281 equations, 10 by Lemma D, rank 271) [Q], now on the certified box.

The hypotheses (a) of Lemma D for the new opening (the hidden parameters of `u30P_1` differ from those of 28/89: 0.433175, -0.156439, 0.132537, 0.456831, 0.543718): `make_opening.py` builds it exactly, and `exact_opening.py` checks all 1023 words through length 9, U(7), U(8), U(9) of dimensions 2, 5, 8 spanned by the listed polynomials, and s b - 2 J b = L0 u + L1 s u + L2 J u [X] (`logs/open30.log`, `logs/exact_opening30.log`).

## 4. Sufficiency

As `../certify28/NOTES.md`, Section 4, items 1-7, with e = 14, I = 8, n = 14, g = 7: a zero of the reduced square system gives all (A_J), (A_s) (Lemma D, stage by stage), each new stage by Lemma A for linear systems (node different from every earlier node: every division by (c_i - y) is a certified ball division; no division by zt), the chain rows with (H1), (H2), front e = 14, (H3) [I], and Theorem E gives classical order p = n + e + 2 = 30 with 47 + 0 + 53 = 100 stages; e = 14 <= n = 14. Mark stages of the first part: [0, 31, 42, 43, 44, 45, 46] (first stage, endpoint of the seed, five evaluation stages), as at 28/89.

### 4.1 Frozen choices, justified at the certified point (STRATEGY.md, Section 4.2, step 1) [I, X, P]

`STRATEGY.md` warns that `fullsys.py` decides at the stored zero which rows of a list count as dependent, and that a certifier must justify every row left out at the certified point. `cert2.py` does not use `fullsys.py`'s rank decisions; its choices are:

1. *Minors of the fits* (`ids`, chosen once by `pick` at the midpoints) and *kernel bases* for Lemma D (`KER`). Each is used through `solve`, which fails unless every pivot excludes 0 (ballc.c, `x_solve`). The Krawczyk test evaluates F and its Jacobian on the whole box, so it would have stopped if a minor were singular somewhere in the box. So on the box each fit's minor is regular [I]. A regular square minor of a list of functionals proves the list linearly independent on P_j, and then the residuals off the minor are exactly (A_J), (A_s) on a basis of U(o-1) (`../certify28/NOTES.md`, Section 2). **No row of any list L(j) is left out by a rank decision**: every list used is certified independent. The choice of minor affects only which basis of U(o-1) the equations are written in.
2. *Monomials left out by Lemma D* (`DROP`): the minors of the coefficients of J g are certified regular on the box (table of Section 3), which is what Lemma D needs.
3. *Rows left out of the lists by construction*; there are exactly two kinds:
   - The opening row of order 9 is not in BASE[7] and BASE[8]. By `exact_opening.py` [X], the annihilator in P_7 (P_8) of **all** opening rows of order >= 7 (>= 8), the order-9 row included, has dimension 2 (5) = 8 - |BASE[7]| (9 - |BASE[8]|); BASE[7], BASE[8] are certified independent (item 1). So their annihilators coincide: the order-9 row restricted to P_7 (P_8) is in the span of BASE[7] (BASE[8]), an exact identity of the opening. Opening rows of order <= 6 are not in L(j) for j >= 7 (all new stages have order >= 8, so only L(j), j >= 7, occurs), and there is no opening row of order >= 10 except E_0.
   - psi_0 is not added to the chain lists. The chain-0 equations, which are in the system, say psi_0 is in span L(e) on P_e; so adding it would change no span.
   - The chain lists stop at e + 1 = 15 functionals (L(14) of 8 rows and psi_1..psi_7); the last chain stage (i = 8) has no equation in the system. Its condition (psi_8 J in the span) holds because these 15 functionals span P_14^*: in the join, the combination for the chain stages uses the first 15 rows of order >= 14 (the same functionals: E_0, the 7 new stages of order 14, rho_1..rho_7) with a certified regular 15 x 15 minor, and every residual of every such combination is tested to contain 0 (the program stops otherwise).
4. *Slice*: the 154 fixed coordinates are chosen by a pivoted QR at the stored zero; any choice is valid, because the certificate holds for the fixed values (exact decimal rationals of 120 digits, recorded in `box.json`). The QR gap: last kept pivot 8.8e-21, largest remaining column norm 7.5e-61.

## 5. Results

All on the workstation, one core per run, logs in `logs/`.

### 5.1 First part [I, using ChatGPT's certificate]

Steps `seed16` and `pred` rerun here: `a16.log`, `b16.log` (the checker's seed enclosure), `pred_dump.log` (ChatGPT's predictor certificate rerun unchanged; inputs have the git blob hashes of the index), `pred28_exact.log`: marks to radius 1.02e-587, tableau radius 5.78e-293, dense rows 4.74e-292; the output `pred28_exact.json` has the same SHA-1 (1df1e1c1c63b) as `../certify28/data/pred28_exact.json`, so it is not copied here.

### 5.2 Second part and join [I] (`c30.log`)

| quantity | value |
|---|---|
| coordinates (d, a, x_1..x_8, nodes and all moments of 30 new stages) | 425 |
| equations: stage conditions 246 - 10 (Lemma D) + chain 7+7+6+5+4+3+2+1 | 271 |
| residual of the system at the stored zero | 1.9e-124 |
| fixed coordinates (slice; stored values rounded to 120 significant digits) | 154 |
| last QR pivot kept; largest remaining column norm | 8.8e-21; 7.5e-61 |
| Newton (marks at their midpoints): distance from the stored zero | 1.06e-120 |
| Krawczyk, marks as balls (radius 8.7e-603 to 2.6e-602 for x_1..x_4, 1.02e-587 for x_5): radius 1e-150 / 1e-200 | **passed**; image 1.99e-236 / 1.99e-336; norm(1 - Y F') 1.99e-86 / 1.99e-136 |
| Lemma D minors | Section 3, all certified regular |
| equal nodes | only the four pairs inside the opening, (5,4), (7,6), (14,13), (15,12); other physical nodes at least 3.55e-5 apart |
| smallest |zt| of the new stages (not divided by); smallest |rho|; node to mark; two marks | 1.14e-15; 5.17e-14; 1.55e-3; 0.0565 |
| [N] 200 random words: (H1), (H2); coefficient rows; one letter more (control) | 2.8e-314; 2.4e-274; 1.1e-13 |
| tableau (47 + 53 = 100 stages): largest radius; max|a|; max|b| | 4.37e-264; 1.46e28; 1.82e10 |
| (j+1) b c^j - 1, j = 0..29 (0 by the proof): every ball tested to contain 0 | yes, largest 7.1e-268 |
| **31 b c^30 - 1** | **5.18606580102e-12 +/- 1.49e-24** |
| distance to `erk30_100_a.txt` (removed 2026-12-12; kept copy `search/solutions/s100_p30_certify30.txt`; see realization/cleanup/METHODS.md) relative to max(1,|a|) | 4.95e-80 |
| run time; peak memory | 221 s; 177 MB |

The image radius (1.99e-336) is far above the marks' radius (1e-587): the marks' width does not limit the test here (compare `../certify28/NOTES.md`, Section 5.5, factor about 1e37).

Real algebraic: as `../certify28/NOTES.md`, Section 5.2 (opening exact over Q(k)(sqrt disc) [X], seed and first part regular zeros of rational systems, second part a regular zero of a polynomial system with real algebraic coefficients and decimal-rational fixed values; the tableau is rational in all of these).

### 5.3 Tests of the tableau [N] (`search/solutions/s100_p30_certify30.txt`, midpoints, 150 digits)

| test | orders 1-30 | order 31 |
|---|---|---|
| all rooted trees by spans (`ballc.trees`, in `c30.log`) | largest defect 9.0e-174 [corrected, check A: computed on the 2000-bit midpoints in memory, not on the 150-digit `search/solutions/s100_p30_certify30.txt`; on the file the defects are about 5e-125, limited by printing (1e-150 relative times max|a| = 1.46e28)] | 1.8e10 (fails) |
| `forest_random.py`, seed 1, 150 digits (`forest30.log`) | largest relative defect 2.8e-122 | 1.9e-9 (fails) |
| `series_test_own.py`, three random nonlinear systems, 100 digits (`series30.log`) | relative defects <= 1.6e-69, 9.5e-69, 6.9e-62 | 5.0e7, 2.8e8, 2.7e17 (fails) |

### 5.4 Controls

- **Negative controls** (`ctl30.log`, box 1e-150, 448 s): Krawczyk's test is rejected when 1e-40 is added to one of four unknowns at the center (4 of 4), to one equation (equations 7, 34, 99, 120, 133, 241, 271; 241 and 271 are chain equations, 271 the last one), or to one mark ratio (5 of 5); unchanged, it passes.
- **Trial `t30`** (`t30.log`): the marks of the stored zero taken as exact numbers (parse radius 8.7e-603): the same Newton distance (1.06e-120) and the same Krawczyk numbers.
- **The control at order 26 with 76 stages** of `../certify28/` (`c26`) was not rerun: the programs are unchanged (same SHA-1).
- **Exact opening** (`exact_opening30.log`): all 1023 words through length 9 exact; U(7), U(8), U(9) of dimensions 2, 5, 8; the identity s b - 2 J b = L0 u + L1 s u + L2 J u.

### 5.5 What a checker must verify

1. That the programs are those checked for 28/89 (SHA-1 in Section 6), and that nothing in them assumes e = 12 or 19 new stages (BASE[j] for j = 10..e+2; the chain loop; the join with n0 = K + 1 = 14 and P = K + e + 3).
2. Lemma D for m = 2 (new stages 13 and 18; `../certify28/NOTES.md`, Section 3, is written for any m) and the regularity of the 2 x 2 minors.
3. Section 4.1: the justification of the frozen choices, in particular that the chain lists stop at e + 1 functionals and that the 8th chain condition follows from the certified 15 x 15 combination in the join.
4. Sufficiency (Section 4): Theorem E with n = 14, e = 14 (e = n is allowed: BUILD, Theorem E, needs e <= n), g = 7, I = 8, mark stages [0, 31, 42..46].
5. The first part, as for 28/89 (already checked: `../checks/certify28_a/`).
6. Independently: a second formulation of the second part, and the trees/series tests on `search/solutions/s100_p30_certify30.txt`.

## 6. Commands and files

All steps run with `sh run.sh REPO WORK STEP` (as `../certify28/NOTES.md`, Section 6; FLINT 3.6.0, Python 3 with mpmath 1.2.1, numpy, scipy, sympy 1.12; `ballc.so` built from `../checks/orders20_23_exact/ballc.c`, identical to the build used for 28/89). Order: `seed16` (3 s), `pred` (13 s), `open30` (17 s), `c30` (221 s), `trees30` (93 s + 9 s), `ctl30` (448 s); trial `t30` (marks of the stored zero taken as exact numbers: same Newton distance and Krawczyk numbers, 191 s). Peak memory below 220 MB in every run (`c30`: 177 MB). Steps run on the workstation in `~/rk_certify30/` (a copy of `realization/` and of `cgpt/priority-work`, `cgpt/certify-28-30`, `cgpt/certify-26-27`); PIDs in `logs/workstation_pids.txt`.

SHA-1 of the programs (identical to `../certify28/`): cert2.py 564fbd39a505, pred28.py 1371d73a0f04, cgpt_pred_dump.py 9938891a0408, make_opening.py c76ea317e479, marks_from_json.py f56118bc5ab6.

Files here: the programs, `run.sh`; `logs/` (all logs); `data/`: `opening30.json` (exact opening), `out30/box.json` (certified box: all coordinates, active as balls, fixed as decimal rationals; slice; left-out monomials), `search/solutions/s100_p30_certify30.txt` (100 stages, midpoints, 150 digits). Not copied (regenerate with the steps above in seconds): `pred28_exact.json`, `pred_dump.json` (identical to `../certify28/data/`), `s31_320.txt`, `a16.pkl`, the boxes of `t30` and `ctl30`.
