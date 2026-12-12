# An explicit method of order 29 with 94 stages (word TEt), certified

Date: 2026-12-11. Research agent for the realization supervisor. **Checked twice** (`../checks/certify29_a/`: holds, no corrections; `../checks/certify29_b/`: holds, two corrections on records and reproducibility, applied and marked [corrected, check B]). Model: `../certify28/NOTES.md` (FINDINGS 174, checked twice, `../checks/certify28_a/`, `certify28_b/`); plan: `../certify_strategy/STRATEGY.md`, Sections 4.2 and 5.3.
Labels: [P] proved here by hand; [X] exact computation; [I] interval (ball) arithmetic, FLINT arb through `../checks/orders20_23_exact/ballc.py`; [N] numerical; [Q] quoted from a file of the project (path given); [H] my judgment.

## 0. Status

1. **Order 29 with 94 stages [I + P + Q].** There is an explicit Runge-Kutta method with 94 stages and real algebraic coefficients that satisfies the order conditions of all rooted trees of orders 1 to 29; 30 b c^29 - 1 = -2.33945342165e-11 (radius 2.0e-23), so its order is exactly 29. The best exact method at order 29 so far had 100 stages (README, table of exact methods; `cgpt/exact-stage-gaps/`); 94 is the number of stages of the best numerical method, `search/solutions/s94_p29_certify29_c29s.txt` (FINDINGS 140).
2. Two tableaux are certified, which differ only in the opening tableau (ChatGPT's `opening5.run(h, swap)` with swap = False or True; both pass the same exact checks, Section 5.4):
   - `c29` (swap = False, the convention of `certify28`): within 4.8e-80 (relative to max(1, |a_ij|)) of a numerical build of the same zero with the same opening (`numbuild.py`, 80 printed digits);
   - `c29s` (swap = True): within **4.8e-80 of the stored method `erk29_94_a.txt` (removed 2026-12-12; kept copy `search/solutions/s94_p29_certify29_c29s.txt`; see realization/cleanup/METHODS.md)** (the build of `erk29_94_a.txt` (removed 2026-12-12; kept copy `search/solutions/s94_p29_certify29_c29s.txt`; see realization/cleanup/METHODS.md) chose swap = True because it gave the smaller max|a| of the second part, `../moderate/explicit9/build12.py`).
   The two runs give the same printed certified quantities (Krawczyk image and norm, Lemma-D minors, inequalities, 30 b c^29 - 1 to 12 digits) [corrected, check B: this holds for the certified quantities only; the numerical tree-span defects differ between the two logs]; the midpoints of their boxes agree to 1.7e-573 (box radius 1.8e-445) [I, `data/out29/box.json`, `data/out29s/box.json`].
3. The proof is `../certify28/cert2.py`, copied unchanged: a Krawczyk test on the full Lemma-A system of the second part, **210 equations in 210 unknowns** (217 stage and chain conditions minus the 7 of Lemma D), 2000 bits, uniformly over the enclosed marks of the first part; then the join of Theorem E (BUILD = `../nonlinear/build/NOTES.md`, Section 3). The first part is the same 47-stage predictor as at 28/89 (`../certify28/data/pred28_exact.json`, ChatGPT's certificate `cgpt/certify-28-30/predict.py 29`, checked in `../checks/certify28_a/`), used unchanged.
4. The letters E of the word TEt needed nothing new: the dependencies are exactly those of Lemma D (as `STRATEGY.md`, Section 5.1 found numerically), and all inequalities hold on the box (Section 4).
5. The frozen-pivot issue of `STRATEGY.md`, Section 4.2, step 1 does not arise in the form described there: `cert2.py` never leaves a row out of a fit except (i) the order-9 row of the opening in L(7), L(8), by an exact identity, and (ii) psi_0 in the chain lists, by the chain-0 equations; every frozen minor is certified regular on the box (Section 3).

## 1. Notation

As in `../certify28/NOTES.md`, Section 1 (BUILD, `../checks/orders26_27_exact/CHECK.md`, Section 2): P_j, J, s, E_x, I_x; L(j) = functionals of the rows of order >= j available at a given moment; BASE[j] = the fixed opening lists of `cert2.py`; U(j) = {p in P_j : nu(p) = 0 for nu in L(j)}; e = order of the linear second part; I = number of chain stages; marks 0, a, a r_1, ..., a r_5 (g = 7 marks); d = time scale of the second part; psi_I(p) = int_0^1 prod_marks (1-t-m) p(t/d) dt, psi_(i-1) = psi_i((s-x_i) .); n = dense order of the first part; K = n - 1; p = classical order.

Here: K = 13, n = 14, e = 13, I = 8, g = n + 1 - I = 7, p = K + e + 3 = n + e + 2 = 29. Second part: the 15-stage exact opening (opening 5, family IIa), 24 new stages of orders 8, 9 (3), 10 (4), 11 (4), 12 (6), 13 (6), and 8 chain stages: 15 + 24 + 8 = 47 stages. First part: 47 stages. Total 94.

## 2. The equations

Exactly those of `../certify28/NOTES.md`, Section 2 (A_J and A_s at every new stage, written as residuals of fits on frozen square minors, minus the Lemma-D equations; then psi_0 kills U(e) and psi_i J kills the annihilator of L(e) + <psi_1..psi_(i-1)>, until these span P_e^*). Counts at 29/94 (`logs/c29.log`):

| quantity | value |
|---|---|
| coordinates: d, a, x_1..x_8, node and moments f(1)..f(s^o) of the 24 new stages | 327 |
| stage conditions 182, minus Lemma D 7 (new stages 2, 5, 9, 13 (two), 14, 19) | 175 |
| chain conditions: chain 0 and 1 (dim U(13) = 7 each), then 6, 5, 4, 3, 2, 1 | 35 |
| equations | **210** |
| fixed coordinates (slice and gauge, pivoted QR of the row-normalized Jacobian at 60 digits) | 117 |

This agrees with the numerical rank profile of `../certify_strategy/STRATEGY.md`, Section 5.1 (P29E_fit_1: 217 equations, rank 210, the 7 dependencies in the stage blocks at the stages predicted by Lemma D) [N there; here the rank 210 is certified by Krawczyk's test].

The choice e = 13 is not free: it is the e of the stored zero (`P29E_fit_1.json`, fields K = 13, e = 13), the order of the rows the chain is built from. It is confirmed on the box by the front: at the end, 14 = e + 1 rows of order >= 13 are independent on P_13 (certified square solve), so the linear system is admissible at e = 13 <= n = 14, as Theorem E requires; and 30 b c^29 - 1 != 0 together with (j+1) b c^j - 1 containing 0 for j <= 28 is consistent with p = n + e + 2 = 29 [I].

## 3. Lemma D, the inclusions, and the frozen choices [P, Q]

Lemma D and the inclusions are proved in `../certify28/NOTES.md`, Section 3 [Q, checked in `../checks/certify28_b/`], for any e: hypothesis (a) is the exact structure of the opening (U(7), U(8), U(9) and U(j) = s P_(j-1) for j >= 10), checked here for our opening by `exact_opening.py` [X] (`logs/exact_opening29.log`, `exact_opening29s.log`: all 1023 words through length 9 exact; U(7), U(8), U(9) of dimensions 2, 5, 8; the identity s b - 2 J b = L0 u + L1 s u + L2 J u). Nothing in that proof depends on e or on the word.

The 7 left-out equations and their certified minors (coefficient of J g on the left-out monomial, g in U(o-2); all certified nonzero, or regular for the 2 x 2 minor) [I]:

| new stage | order | left-out monomial(s) of (A_s) | minor |
|---|---|---|---|
| 2 | 9 | s^6 | -0.211029 |
| 5 | 10 | s^5 | -0.186655 |
| 9 | 11 | s^5 | 0.162606 |
| 13 | 12 | s^6, s^8 | 2 x 2, regular |
| 14 | 12 | s^7 | -0.126826 |
| 19 | 13 | s^8 | -0.160284 |

**Frozen choices (STRATEGY.md, Section 4.2, step 1) [P + I].** `cert2.py` freezes three kinds of integer choices, all made once from midpoints at the stored zero: (1) the square minors `ids` of the fits (`weights`), (2) the pivot sets `KER` of the bases of U(o-2) used by Lemma D (`kerbasis`), (3) the left-out monomials `DROP`. The minors (1) enter every evaluation of the equations through a ball solve, which raises an error (ZeroDivisionError, a subclass of ArithmeticError, so the Krawczyk test fails) if a pivot ball contains 0; the Krawczyk test evaluates the system on the whole box, so every minor (1) is certified regular on the whole box. The choices (2) and (3) do not enter the equations after the first evaluation; they decide which equations are left out, and after the test the program redoes, on the certified box, the ball solve of `kerbasis` with the frozen pivots and the solve with the m x m minor of the coefficients of J g on the left-out monomials (both certified regular, table above), which is what Lemma D needs. A regular m x m minor of the (j+1) x m matrix of a list of m functionals proves that the m functionals are independent on P_j, so U(j) has dimension exactly j+1-m and the residuals on the j+1-m other monomials are exactly the conditions on a basis of U(j) (`../certify28/NOTES.md`, Section 2). So no frozen choice needs to be justified beyond this test, provided that no functional is left out of the lists. The lists are (`cert2.py`, `Lrows`, the chain block of `system`, and `add`/`combo` in the join):
- **new stages:** L(j) = BASE[j] + every earlier new stage of order >= j. No new row is left out.
- **opening:** the opening rows of order >= 7 are E_0, two rows of order 7, three of order 8 and the row of order 9. BASE[7] and BASE[8] leave out the row of order 9. This is an exact identity: `exact_opening.py` finds, with all opening rows of order >= j (its line `use = [f for o, f, r in rows if o >= j]`), kernel dimensions 2 on P_7 and 5 on P_8, i.e. ranks 6 and 4 [X]; BASE[7] (6 functionals) and BASE[8] (4 functionals) are independent on P_7, P_8 (certified minors, [I]); so they span the same spaces as all opening rows, and U(7), U(8) are the same with or without the row of order 9. BASE[9] = E_0 and the row of order 9 (all opening rows of order >= 9); BASE[j] = E_0 for j >= 10 (no other opening row has order >= 10). Rows of order < 7 never enter (the smallest new order is 8, so the lists used are L(j) with j >= 7).
- **chain:** chain 0 and 1 fit psi_0 and psi_1 J by L(13); chain i >= 2 fits psi_i J by L(13) + <psi_1, ..., psi_(i-1)>. The functional psi_0 of rho_0 is left out of these lists; this is a consequence of the equations themselves: chain 0 says psi_0 is in span L(13) on P_13, so adding it changes no span. Chain i has the list L(13) (7 functionals) + psi_1..psi_(i-1), so 6, 5, ..., 1 equations for i = 2..7; at i = 8 the list L(13) + psi_1..psi_7 has e+1 = 14 functionals and the loop stops (the conditions of chain stage 8 are then empty if these 14 span P_13^*). Their independence on P_13 is not tested inside the system; it is certified in the join, where the 14 rows of order >= 13 (the 7 of L(13) and the chain rows rho_1..rho_7 with functionals psi_1..psi_7) give a regular square solve (`H = combo(Tn[:e+1], ...)`, "14 independent rows of order >= 13 on P_13" in the log).
- **join:** every new stage is built from all rows of order >= o-1 (`rows[o-1]`); the chain stages use the first e+1 = 14 rows of order >= e (`Tn[:e+1]`): 7 before the chain plus at most 7 chain rows, i.e. all of them for chain stages 1..8 (chain stage i sees 7 + i - 1 <= 14 rows). Overdetermined combinations are tested: every residual ball must contain 0, else the program stops.

The left-out rows of `../certify_strategy/fullsys.py` that STRATEGY.md lists ((i) one dependency among the opening rows of orders >= 7 and >= 8, (ii) psi_0 in every chain kernel) are exactly the two cases above.

## 4. Sufficiency

As `../certify28/NOTES.md`, Section 4, items 1-7, with these values at the certified point [I] (`logs/c29.log`, `c29s.log`):
1. (A_J), (A_s) at every new stage: kept ones by the zero, left-out ones by Lemma D, stage by stage.
2. Lemma A for linear systems: every division by y - c_i is a certified ball division; the new nodes differ from all earlier nodes (physical distance >= 1.95e-3; the only equal pairs are the four inside the opening, (5,4), (7,6), (14,13), (15,12)); no division by zt (smallest |zt| of the new stages 9.87e-6, reported only).
3. Chain: rho_i (C - x_i) = rho_(i-1), (H1), (H2) [BUILD, Section 4, Lemma D, Q]; a random-word control [N]: (H1), (H2) defects 5.7e-429, one letter more 3.0e-10.
4. Front e: 14 independent rows of order >= 13 on P_13.
5. (H3): smallest |rho_s| 5.49e-6 (all nonzero); smallest |1 - d c_s - mark| 2.72e-4; smallest distance of two marks 0.0512.
6. Theorem E [Q, BUILD Section 3, checked in `../checks/nonlinear/CHECK.md`] with n = 14, e = 13 <= n, g = 7, I = n + 1 - g = 8, the mark stages [0, 31, 42, 43, 44, 45, 46] of the first part (first stage, endpoint of the seed, five evaluation stages, each with stage error valuation >= n+1 = 15), g' = 0 new mark stages: classical order p = n + e + 2 = 29 with s0 + g' + n2 = 47 + 0 + 47 = 94 stages. The proof of Theorem E needs 2n+3 >= p+1 (31 >= 30) and uses (H1) for i <= I + e; both hold.
7. Real algebraic: the opening is exact over Q(k)(sqrt disc) [X]; the seed and the first part are regular zeros of rational systems (FINDINGS 137; ChatGPT's predictor certificate, checked in `../checks/certify28_a/`); the second part is a regular isolated zero of a polynomial system with real algebraic coefficients and fixed coordinates that are exact decimal rationals (recorded in `box.json` under "fixed"); the tableau is rational in all of these.

What is used and not proved here: the first part (ChatGPT's `predict.py 29`, its enclosures as rebuilt in `../certify28/data/pred28_exact.json`, with the repairs of `../certify28/NOTES.md`, Section 5.7); Lemma D and its inclusions (`../certify28/NOTES.md`, Section 3); Theorem E and Lemma A (BUILD).

## 5. Results

All on the workstation, one core per run, 2000 bits; logs in `logs/`.

### 5.1 Second part and join [I] (`c29.log`; `c29s.log` identical except where noted)

| quantity | value |
|---|---|
| marks of the first part (from `pred28_exact.json`) | radius 8.7e-603 to 2.6e-602 (r_1..r_4), 1.02e-587 (r_5); the mark ratios of the stored zero agree with them to 1.1e-123 |
| residual at the stored zero (fixed coordinates as stored) | 9.4e-126 |
| last QR pivot kept; largest remaining column norm | 9.45e-18; 2.7e-61 |
| Newton (marks at their midpoints): distance from the stored zero | 2.6e-120 (the fixed values are the stored ones rounded to 120 digits) |
| **Krawczyk, marks as balls, radius 1e-200 / 1e-250** | **passed; image radius max|K(X) - x0| 1.8e-345 / 1.8e-445; norm(1 - Y F'(X)) 1.8e-145 / 1.8e-195** |
| certified box (`out29/box.json`): largest radius | 1.8e-445 |
| Lemma D minors | Section 3, all regular |
| tableau (47 + 47 = 94 stages): largest radius; max|a|; max|b| | 2.70e-276; 1.59e18; 1.37e10 |
| (j+1) b c^j - 1, j = 0..28: every ball tested to contain 0 | yes, largest 1.4e-275 |
| **30 b c^29 - 1** | **-2.33945342165e-11 +/- 2.01e-23** |
| distance (relative to max(1,|a|)) to the 80-digit numerical build with the same opening: `c29` vs `num29_wppw0.txt` (`num29_wppw0.log`); `c29s` vs `erk29_94_a.txt` (removed 2026-12-12; kept copy `search/solutions/s94_p29_certify29_c29s.txt`; see realization/cleanup/METHODS.md) | 4.81e-80; 4.81e-80 |
| run time; peak memory (`c29`, `c29s`) | 115 s; 125 MB |

`c29` compared with `erk29_94_a.txt` (removed 2026-12-12; kept copy `search/solutions/s94_p29_certify29_c29s.txt`; see realization/cleanup/METHODS.md) directly gives 8.3e3: the two have different opening tableaux (Section 0, item 2). `numbuild.py` with swap = True reproduces `erk29_94_a.txt` (removed 2026-12-12; kept copy `search/solutions/s94_p29_certify29_c29s.txt`; see realization/cleanup/METHODS.md) exactly at its 80 digits (`num29_wppw1.log`), and with swap = False gives the build matching `c29`.

### 5.2 Tests of the tableaux [N] (midpoints, 150 digits)

| test | orders 1-29 | order 30 |
|---|---|---|
| all rooted trees by spans (`ballc.trees`, in `c29.log`; `c29s.log`) | largest defect 2.4e-201; 8.3e-204 | 1.4e10 (fails) |
| `forest_random.py`, seed 1, 150 digits (`forest29.log`; `forest29s.log` for `c29s`) | largest relative defect 8.9e-128; 4.2e-128 | 5.8e-9; 5.8e-9 (fails) |
| `series_test_own.py`, three random nonlinear systems, 100 digits (`series29.log`; `series29s.log`) | relative defects <= 2.2e-80, 5.1e-80, 2.7e-72; 2.2e-80, 5.0e-80, 1.8e-72 | 8.7e-6, 1.3e-5, 1.2 (fail; same for both) |

### 5.3 Controls

- **Trial** (`t29.log`): the marks of the stored zero taken as exact numbers (radius 1e-1200): Krawczyk passes at radius 1e-90 and 1e-100 (image 1.8e-125, 1.8e-145). Same equations, same Lemma-D removals, same inequalities.
- **Negative controls** (`ctl29.log`, box 1e-200): the test is rejected when 1e-40 is added to one of four unknowns at the center (4 of 4: f5[3], f8[8], f17[5], f19[2]), to one equation (equations 17, 95, 122, 149, 155, 161 and 210; 210 is a chain equation, the chain equations are 176-210), or to one mark ratio (5 of 5). Unchanged, it passes.
- **Exact openings** (`exact_opening29.log`, `exact_opening29s.log`): Section 3.

### 5.4 The two openings

`make_opening.py` (copied from `../certify28/`, with one addition: an optional argument SWAP passed to ChatGPT's `opening5.run(h, swap)`, recorded in the json as "swap") computes the hidden parameters (0.433175, -0.156439, 0.132537, 0.456831, 0.543718) by `build12.py`'s routine `hidden` from the nodes of the stored zero, as the build did. swap exchanges the two zeros of the quadratic g that give the nodes w and p of the opening stages 12'..15' (docstring of `build15` in `../moderate/explicit20to22/openings.py`); both openings pass `exact_opening.py` with the same kernel dimensions and identities, and the same pairs of equal nodes. The two openings have different tableaux and different representatives of the opening functionals of orders 7 and 8 (`data/opening29.json`, `opening29s.json`). The certified second-part zeros agree to 1.7e-573 in the midpoints, and all printed certified quantities agree; the joined tableaux differ.

## 6. What a checker must verify

1. That `cert2.py` here is byte-identical to `../certify28/cert2.py` (checked there), and that nothing in it or in Lemma D depends on e = 12 (it reads e, K, I from the json; BASE[j] for j up to e + 2).
2. Section 3: the frozen-choice argument (every frozen minor is certified regular on the box because a failed ball solve fails the Krawczyk test; the only rows left out of lists are the order-9 opening row at j = 7, 8 and psi_0 in the chain), against the code of `cert2.py` (`Lrows`, `system`, `add`, `combo`).
3. Theorem E with n = 14, e = 13 (the first use of e = n - 1 with this first part; at 28/89 e = 12), g = 7, I = 8, mark stages [0, 31, 42..46].
4. `make_opening.py`: the only change from `../certify28/` is the swap argument; the stored method's header says "node order wppw True".
5. The inputs: `P29E_fit_1.json` is the stored zero; `pred28_exact.json` is the corrected first part of `../certify28/` (git blob as committed there).
6. Independently: a second formulation of the second part (another program), and the tree and series tests on `search/solutions/s94_p29_certify29_c29.txt` and `search/solutions/s94_p29_certify29_c29s.txt`.

## 7. Commands

All steps run with `sh run.sh REPO WORK STEP` (REPO: a copy of the repository; WORK: a folder containing `ballc.so`, built from `../checks/orders20_23_exact/ballc.c` with FLINT 3, as in `../certify28/run.sh`). Python 3 with mpmath 1.2.1, sympy 1.12. No random choice enters a certificate (random words of the [N] tests use fixed seeds). [corrected, check B] The steps `open29`, `open29s` and `num29` (and `make_opening.py` of `../certify28/`) import `../moderate/explicit9/build12.py`, which with its imports (`fbuild.py`, `build4.py`, `parts.py`, `info.py`, and further modules they import) and `../moderate/explicit9/data/openings.json` is not in the repository, so these steps cannot be rerun from a clone. This is not a gap in the proof: the opening files `data/opening29.json`, `data/opening29s.json` are committed and checked exactly (`exact_opening.py`).

| step | programs | what it does | time (one core) |
|---|---|---|---|
| `open29`, `open29s` | `make_opening.py`, `../checks/orders20_23_exact/exact_opening.py` | exact openings (swap = 0, 1) and their exact checks | 14 s + 3 s each |
| `t29` | `marks_from_json.py`, `cert2.py` | trial, marks of the stored zero as exact numbers, no join | 91 s |
| `c29`, `c29s` | `cert2.py` | **the certificate**, join, tableau, 30 b c^29 - 1 | 115 s each |
| `trees29`, `trees29s` | `../checks/tools/forest_random.py`, `series_test_own.py` | tree and series tests of the tableaux | 78 s + 8 s |
| `num29` | `numbuild.py` | numerical builds (115 digits) with the opening node order fixed, compared with `search/solutions/s94_p29_certify29_c29.txt` and `erk29_94_a.txt` (removed 2026-12-12; see realization/cleanup/METHODS.md) | 7 s each |
| `ctl29` | `cert2.py ... controls` | negative controls | 224 s |

Order used: `open29`, `t29`, `c29`, `trees29`, `num29`; `open29s`, `c29s`, `trees29s`, `ctl29`. Peak memory of every run below 190 MB. These final runs repeat a first round with the same programs except `make_opening.py` before the swap argument was added; apart from the line "swap False" in `open29.log`, the logs of the two rounds agree except for times. `logs/workstation_pids.txt`: PIDs and cores of all runs (all finished).

Files here: `cert2.py` (copy of `../certify28/cert2.py`, unchanged), `make_opening.py` (copy with the swap argument), `marks_from_json.py` (copy, unchanged), `numbuild.py` (new), `run.sh`; `logs/` (all logs of the final runs; paths shortened to REPO/ and WORK/); `data/`: `opening29.json`, `opening29s.json` (exact openings), `out29/box.json`, `out29s/box.json` (certified boxes: all coordinates, active ones as balls, fixed ones as exact decimals; the left-out monomials), `search/solutions/s94_p29_certify29_c29.txt`, `search/solutions/s94_p29_certify29_c29s.txt` (94 stages, midpoints of the certified enclosures, 150 digits), `out29_trial/box.json`. Not kept (regenerated in seconds by `num29`): `num29_wppw0.txt`, `num29_wppw1.txt`. The first part is read from `../certify28/data/pred28_exact.json`.
