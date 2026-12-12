# Check of the order-29 method with 94 stages (`realization/certify29/`), checker A

Date: 2026-12-11. Independent checker A (an AI agent) for the realization supervisor. Not checked by anyone else.
Labels: [P] proved or checked by hand here; [X] exact computation; [I] interval (ball) arithmetic; [N] numerical; [Q] quoted, not rechecked.

**Version checked.** `realization/certify29/` as of 14:12 on 2026-12-11 (untracked): `cert2.py` SHA-1 `564fbd39...`, `make_opening.py`
`12ca37fe...`, `marks_from_json.py` `f56118bc...`, `numbuild.py` `302df72e...`, `NOTES.md`, `run.sh`, `data/`, `logs/`. Inputs:
`realization/certify28/data/pred28_exact.json` (SHA-1 `1df1e1c1...`, git blob `339ccd44`, unchanged since commit c977745, FINDINGS 174),
`realization/moderate/explicit12/data/P29E_fit_1.json` (SHA-1 `e678b3e7...`, committed, unchanged). The workstation copy that the
certify29 agent ran has the same hashes for all of these and for `ballc.c`, `ballc.py`, `opening.py` of `../orders20_23_exact/`.

## Verdict

**Holds.** No correction is needed. Under the assumptions that the proof quotes (the checked 47-stage first part of FINDINGS 174,
the exact facts about the opening from `exact_opening.py`, Lemma D and its inclusions as checked for `certify28`, and Lemma A and
Theorem E of BUILD), there is an explicit Runge-Kutta method with 94 stages, real algebraic coefficients and classical order
exactly 29.

What I checked:
1. `cert2.py` is the checked program. Nothing in it depends on e = 12 (Section 1).
2. The frozen-choice argument of NOTES Section 3 is correct against the code (Section 2).
3. Theorem E holds with n = 14, e = 13 = n - 1, g = 7, I = 8 (Section 3).
4. `make_opening.py` changes only the swap argument, and both openings are valid exact openings (Section 4).
5. The inputs are the checked first part and the stored zero, and the marks enter as balls (Section 5).
6. **My own certificate passes** [I]. It uses a reformulated system (fit coefficients as unknowns, 643 equations in 643 unknowns),
   its own opening lists, its own Lemma-D monomials and its own code (python-flint only). It passes on cert2's slice, where its box
   overlaps cert2's box in all 327 coordinates, and on a slice of its own. On the box it builds the 47-stage linear system and
   verifies the front, (H1), (H2) and (H3). It also tests all 32,767 words of length <= 14 for every row (Section 6).
7. **Tree tests with my own code** on the 94-stage tableau. On the midpoints of `search/solutions/s94_p29_certify29_c29s.txt` (and `search/solutions/s94_p29_certify29_c29.txt`),
   all 20,299 rooted trees with at most 13 vertices hold to 1.8e-132 (relative), and random trees of 14 to 29 vertices hold to
   3.8e-123 [N]. On the **certified enclosure** of the tableau (exported from an unchanged rerun of `cert2.py`), every one of the
   20,299 trees gives a defect ball containing 0, and so do 3,191 random trees of 14 to 29 vertices [I, consistency]. At 30
   vertices, all 200 random trees fail with certified nonzero defects, and so does 30 b c^29 - 1 = -2.33945342165e-11 +/- 2e-23
   (Section 7).
8. The certificate is reproduced: rerunning `run.sh ... open29s` and `c29s` on the workstation gives byte-identical
   `opening29s.json`, `out29s/box.json` and `search/solutions/s94_p29_certify29_c29s.txt`. The logs are identical to the committed ones apart from times and
   one path.

Remarks (no correction needed):
- R1. Every tree test, ball or not, is a consistency test. The existence proof is the Krawczyk test plus Lemma A, Lemma D and
  Theorem E.
- R2. Two facts are used exactly as quoted: the ranks 6 and 4 of all opening rows of order >= 7 on P_7 and of order >= 8 on P_8,
  and the structure of U(7), U(8), U(9) [X, `exact_opening.py`]. I reran `exact_opening.py`, and its output is identical, but I did
  not reread its code (it was checked in `../orders20_23_exact/` and used in `../certify28_b/`). My own certificate needs the same
  two ranks, because it uses other independent subsets of the opening rows (Section 6).
- R3. The first part is taken as checked (FINDINGS 174: `../certify28_a/`, `../certify28_b/`, and the supervisor's containment check
  of the corrected `pred28_exact.json`). It is used here unchanged. At 29 the same first part needs nothing new: dense order n = 14
  and mark stages with v >= 15, exactly as at 28.

## 1. `cert2.py`: identity and independence of e [P, X]

- `cert2.py` here and `../../certify28/cert2.py` have the same SHA-1, `564fbd39a505c9b8aa5b13f2247fc8fbd83bb896`, which equals the
  committed blob of FINDINGS 174 (`f53e63cd`; no working-tree change). `marks_from_json.py` is identical too.
- This is the version after the repairs of `certify28/NOTES.md`, Section 5.7. The second-part checker of 28 (`../certify28_b/`) read
  the earlier version `e9885dfa`. I diffed the two (`/usr/bin/diff`), and there are four changes. (i) `loadx` adds the parsing
  radius `m.rad()`. (ii) The fixed coordinates are 120-digit decimals `R(Fr(s))`, recorded exactly in `box.json`. (iii) `enc` writes
  a radius that covers the printing. (iv) `combo` and the test of (j+1) b c^j - 1 raise an error when a ball excludes 0. All four are
  repairs that make the program more rigorous, and they are what certify28_b asked for (its Problems 1-4).
- Dependence on e: e, K, I are read from the json (`P29E_fit_1.json`: e = 13, K = 13, I = 8). They give n0 = K+1 = 14,
  P_ = K+e+3 = 29, NG = n0+1-I = 7, the opening lists `BASE[j]` for j = 7..e+2, `psis` with N = e+I+4 = 25 moments (enough: the
  largest index used is e+1+I = 22), the chain loop (stops when the list has e+1 functionals), the join (`Tn = rows[e]`,
  `Tn[:e+1]`, `H` on P_e, `JL` for i <= e) and the test of 30 b c^29 - 1. The hard-coded constants concern the opening only
  (`orow[-6:]` of orders 7, 7, 8, 8, 8, 9; `zb[15:]`; equal nodes only inside the 15 opening stages). Lemma D
  (`certify28/NOTES.md`, Section 3) is proved for every new stage with o-2 >= 7, for any e. **Nothing depends on e = 12.**
- Counts at 29/94 (`logs/c29s.log`, rerun identical): 327 coordinates = 2 + 8 + sum(o_k + 2), with sum o_k = 269. Stage conditions
  182 = 2 x 91 (the sum of dim U(o_k - 1)), minus 7 by Lemma D. Chain conditions 7 + 7 + 6 + 5 + 4 + 3 + 2 + 1 = 35. That gives 210
  equations, and 327 - 210 = 117 fixed coordinates. All agree with NOTES Section 2.

## 2. The frozen choices (NOTES Section 3) [P, by reading]

- **Fit minors `ids`.** `weights` chooses the minor once (`pick` on midpoints, first evaluation) and replays it through the counter
  `Ctr.n` in the same deterministic order. It always solves with `solve` (`x_solve` in `ballc.c`), which raises ZeroDivisionError,
  a subclass of ArithmeticError, when a pivot ball contains 0. `krawczyk` calls `jac(F, BX)` on the whole box with the marks as
  balls, and outside `controls` mode nothing catches the exception, so the program would stop. A completed run therefore certifies
  every minor as regular on the whole box. `assert len(ids) == nid` excludes new minors after the slice. With M_I regular, the
  residuals at the other monomials are exactly the conditions on a basis of U(o-1). This was checked in `../certify28_b/`,
  Section 1, and I rechecked it by reading.
- **`KER`, `DROP`.** `kerbasis` and the choice of `DROP` run only in the first call of `system` (the guard `if k not in DROP`). After
  that, `DROP` only removes equations. After the test the program recomputes, on the certified box (`Z = expand(Vb)`, marks
  `RATB`), the kernel basis of U(o-2) with the frozen pivots (a certified solve). It then certifies the m x m minor of the
  coefficients of J g on the monomials `DROP[k]`, which are a subset of the free monomials `rest`, with `solve`. This is what Lemma D
  needs. In `logs/c29.log` and `c29s.log` all six stages pass, including the 2 x 2 minor at stage 13.
- **Lists.** `Lrows(st, k, j) = BASE[j] + [earlier new stages of order >= j]`: no new row is left out. `BASE[7]` and `BASE[8]` leave
  out the opening row of order 9. This is harmless because the spans are equal: all 7 (resp. 5) opening rows of order >= 7 (>= 8)
  have rank 6 (4) on P_7 (P_8) [X, `exact_opening.py`, kernel dimensions 2 and 5], and BASE[7] (6 rows) and BASE[8] (4 rows) are
  independent (certified minors inside `weights`). The chain lists are L(13) + psi_1..psi_(i-1). Leaving out psi_0 is justified by
  chain equation 0, as NOTES says. In the join, `add`/`combo` use `rows[o-1]` (all rows of order >= o-1) and `Tn[:e+1]`. At chain
  stage i this is the 7 rows of L(13) plus rho_1..rho_(i-1), so all available rows (at most 14). `combo` tests every residual of
  an overdetermined combination for containment of 0. The NOTES statement is correct.

## 3. Theorem E with e = 13 = n - 1 [P]

From BUILD (`realization/nonlinear/build/NOTES.md`, Section 3; checked for I > 0 by reading in `../nonlinear/CHECK.md`, line 40) I read
off the hypotheses and where e enters:
- The linearization remainder is O(h Z^2) = O(h^(2n+3)). It is negligible iff 2n+3 >= p+1 = n+e+3, i.e. **e <= n**. Here 13 <= 14,
  so 31 >= 30. `../nonlinear/CHECK.md` line 35 states the same.
- In (i), a word has length <= p-m-1 <= e because m >= n+1. This holds for any e <= n.
- In (ii), Q_m has degree <= I-1+a with a = m-n-1 <= p-n-1 = e+1. The last bracket needs b2 X2^i rho = <pi t^i> for i <= I+e,
  which follows from (H1) with Ct^i = Ct^I Ct^(i-I), i-I <= e. The xi terms need (H2) for i <= I-1 and (H1) for I <= i <= I-1+a.
  Nothing in the proof requires e < n. With e = n-1 it is an ordinary case. `grid.py` tested Theorem E with I = 0 for all
  e <= n <= 12 ([X] in `../nonlinear/CHECK.md`, line 113).
- The hypotheses here are as follows. The first part has dense order n = 14 (14 dense rows; the predictor Y has degree <= n, as
  `../nonlinear/CHECK.md` item 1 requires). There are g = 7 distinct marks 0, a, a r_1..a r_5 at stages [0, 31, 42..46] (zero
  based) with v >= n+1 = 15: stage 1 is exact, the endpoint of the order-16 seed has v >= 17, and the five evaluation stages of
  order 14 have v >= 15 [Q, FINDINGS 174, unchanged from 28]. I = n+1-g = 8, and g' = 0. The second system is admissible at e = 13,
  and (H1)-(H3) hold [I, `cert2.py` and my program, Section 6].
- Conclusion: p = n + e + 2 = 29 with s0 + g' + n2 = 47 + 0 + 47 = 94 stages, where n2 = 15 (opening) + 24 + 8 (chain).
  30 b c^29 - 1 != 0 [I] shows that the order is exactly 29.

## 4. The openings (swap False/True) [P, X]

- `/usr/bin/diff ../../certify28/make_opening.py make_opening.py` shows that the only changes are the docstring, `SWAP = ...`, the
  call `op.run(tuple(h), SWAP)` and the field `swap` in the json.
- `openings.py` (`build15`, docstring and line `if swap: p,w=w,p`) shows that swap exchanges the two zeros p, w of g. `opening5.run`
  passes it through. `build12.py` tries both values and keeps the one with the smaller max|a|. The header of
  `search/solutions/s94_p29_certify29_c29s.txt` says "node order wppw True", with the same hidden parameters.
- I reran `run.sh ... open29s` (`logs/rerun_open29s.log`, `rerun_exact_opening29s.log`). The regenerated `opening29s.json` is
  byte-identical to `data/opening29s.json` (SHA-1 `6d260e4e...`), and the `exact_opening.py` output is identical. Both committed
  logs (`exact_opening29.log`, `exact_opening29s.log`) report the following [X]: the quintic is irreducible, disc is not a square,
  the tableau is strictly lower triangular, A z = C z, and the pairs of equal nodes are (5,4), (7,6), (14,13), (15,12). All 1023
  words through length 9 are exact for every row of order >= length, and the order-9 row is not of order 10. The kernel
  dimensions of U(7), U(8), U(9) are 2, 5, 8, and s b - 2 J b = L0 u + L1 s u + L2 J u. So both openings are valid exact openings.
  My own word test (Section 6) confirms, in balls, every opening row up to its order (at most 14), with my own enclosure of k and
  sqrt(disc).
- The two certified second-part zeros have the same slice, the same fixed values and the same left-out monomials. Their midpoints
  agree to 1.65e-573, and the box radius is 1.8e-445 (I recomputed this from the two `box.json` files). This agrees with NOTES.
  The joined tableaux differ: `search/solutions/s94_p29_certify29_c29s.txt` is 4.81e-80 from `erk29_94_a.txt` (removed 2026-12-12; see realization/cleanup/METHODS.md) (relative to max(1,|a|), my own comparison),
  while `search/solutions/s94_p29_certify29_c29.txt` is 8.3e3 from it, as NOTES says.

## 5. Inputs [X, Q]

- First part: `cert2.py` reads `../certify28/data/pred28_exact.json` (the committed, corrected file of FINDINGS 174). Its five mark
  ratios have radii 8.7e-603, 1.7e-602, 6.5e-603, 2.6e-602 and 1.02e-587.
- The marks enter as balls. `loadx` keeps the parsing radius, and `ratios[:] = RATB` precedes the Krawczyk test. The marks in
  `psis` during and after the test, in (H3) and in the join (`marks = [0, a] + [a*t for t in ratios]`) are all balls. Only the
  slice choice and Newton use midpoints. My program uses balls everywhere (Section 6).
- `P29E_fit_1.json` is the stored zero (committed, fields e = K = 13, I = 8, op = 5). It supplies only the starting point and the
  fixed slice values (rounded to 120 digits, exact decimals).

## 6. Own certificate of the second part (`own29.py`) [I]

Own code, python-flint 0.9.0 only. Nothing from `ballc`, `cert2.py`, `opening.py` or certify28_b's `own2.py` is used. The
derivatives are my own sparse forward mode, the Krawczyk test is my own, and k is enclosed by my own interval Newton step.

**Formulation (lifted).** The unknowns are cert2's 327 coordinates (with cert2's normalization of the stored functionals, so that the
boxes can be compared) plus the fit coefficients as unknowns: wJ_k, wS_k (one per functional of L(o_k - 1)), c0, c1, and
c2..c7 (on L(13) + psi_1..psi_(i-1)). That makes 433 more, 760 coordinates in all. The equations are
f_k(J s^m) = sum wJ_k[l] L_l(s^m) for m = 0..o_k-1, and f_k((s-y_k) s^m) = sum wS_k[l] L_l(s^m) for m outside the left-out set S_k.
The chain gives psi_0 = sum c0 L on P_13, psi_1 J = sum c1 L, and psi_i J = sum ci L + sum ci' psi_j (j < i), i = 2..7. In all
there are 643 equations, and the 117 fixed coordinates leave 643 unknowns. No fit minor is frozen.

**Own choices.**
- Opening lists: a greedy rank selection that takes the order-9 row first. BASE[7] = {E_0, row 9, two rows of order 8, two of order 7}
  and BASE[8] = {E_0, row 9, two rows of order 8}: an order-8 row is left out, not the order-9 row. Both are certified independent
  (minor determinants 0.239 and -8.47 for swap True), and the left-out row lies in the span (residuals contain 0, <= 1.8e-472).
- Lemma-D monomials by complete pivoting on the coefficients of J g: {2: s^6, 5: s^5, **9: s^6**, 13: s^6, s^8, 14: s^7, 19: s^8}.
  cert2 uses s^5 at stage 9.
- Own slice: greedy column pivoting after projecting out the fit-coefficient columns (last pivot 9.4e-21, largest remaining
  column 5.9e-138). 23 of its 117 fixed coordinates differ from cert2's, among them a, x2, x3, x5, x6.

**Results** (`logs/own_theirs_s.log`, `own_theirs_ns.log`, `own_own_s2.log`; 1600 bits; boxes of radius r max(1,|x_i|)):

| run | slice, values | Krawczyk r = 1e-200 / 1e-250: max\|K - x0\|/r; row-sum norm of 1 - Y J(X) | comparison with cert2's box |
|---|---|---|---|
| `own_theirs_s` (opening29s) | cert2's 117 coordinates, its exact decimals | 2.7e-69; 3.9e-67 / same: PASSED | all 327 coordinates overlap; midpoints 7.8e-461 apart |
| `own_theirs_ns` (opening29, swap False) | same | 3.4e-69; 3.9e-67: PASSED | all 327 overlap (`out29/box.json`); 1.8e-460 |
| `own_own_s2` (opening29s) | own 117 coordinates, previous zero rounded to 60 digits | 2.8e-68; 5.5e-67: PASSED | another point of the family, 6.3e-59 away |

The enclosure radius is at most 1.5e-316. The marks are balls (radius 2.3e-482 at 1600 bits, which covers the file radii). The
fixed values are balls around exact decimals, so the statement holds for every parameter in these balls.

**On each certified box** [I]:
- Lemma D: the minors are regular at all six stages (stage 13 is a 2 x 2 determinant, 0.0247). As consistency checks, the left-out
  residuals contain 0 (<= 2.1e-320), and every functional of L(o-1) applied to J g, g in U(o-2), contains 0 (<= 6e-313). The second
  check is the inclusion that Lemma D uses.
- Linear system by Lemma A, built by my own code from the certified fit coefficients: 47 stages. Every division by y - c_i is
  certified; the smallest distance is 0.00315 in the unit s, i.e. 0.00195 physical. Chain stage 8 has its integration predecessor
  from a certified 14 x 14 solve.
- Front: the 14 rows of order >= 13 (L(13) and rho_1..rho_7) have independent functionals on P_13 (det 1.05e-98 +/- 4e-103).
- (H3): all 47 entries of rho are nonzero (smallest 5.49e-6), 1 - d c_s is never a mark (0.000272), and the marks are distinct
  (0.0512). These values are the same as cert2's.
- **All 32,767 words w of length <= 14** applied to z, for 59 rows: the 17 opening rows (up to min(order, 14)), the 24 new stages,
  rho_0..rho_8, and rho C^i for i = 0..8 (order e+1 for i <= 7 by (H2), order e for i = 8 by (H1); the functional is psi(s^i .)).
  Every defect r w(A,C) z - nu(w(J,s)1) with |w| <= order contains 0 (largest 2.8e-287). Control: rho C^8 on words of length 14,
  which (H1) does not require, fails with a certified lower bound of 2.9e-8. The check is in the unit s. Scaling A, C by d
  multiplies a word of length l by d^l, and psi_phys(t^l) = d^l psi(s^l), so this is Theorem E's statement for (dA, dC).

**Negative controls** (`logs/own_controls.log`, box 1e-200): adding 1e-40 to equations 78, 355, 562, 613 or 643 (the last chain
equation) is rejected, 5 of 5. So is adding it to center coordinates f11[8], wJ8[1], c6[2] (3 of 3) and to each mark ratio
(5 of 5). The unchanged test passes.

`own_theirs_s` ran with an earlier version of `own29.py`. That version differs from the final one only in the own-slice code
(not used in mode "theirs") and in the format of one printed line. `superseded_own_own_s.log` is a first own-slice run whose slice
selection renormalized projected columns and so amplified noise. Its slice was singular (no pivot gap), Newton diverged, and the
run stopped. I fixed the bug by normalizing the columns before the projection, which gives `own_own_s2`.

## 7. Tree tests (`trees29.py`, own code) [N, I]

Own generator of rooted trees (canonical sorted tuples; counts equal A000081 through 13 vertices). Each tree is tested on its own:
gamma(t) b.Phi(t) - 1 with Phi(t) = product over the children of A Phi(child), at 1200 bits.

| tableau | all 20,299 trees with <= 13 vertices | random trees, 14-29 vertices (about 200 per order) | 30 vertices |
|---|---|---|---|
| `search/solutions/s94_p29_certify29_c29s.txt`, midpoints as exact [N] | <= 1.84e-132 | <= 3.2e-123 | random: 1.65e-3; bushy -2.34e-11; tall -1.18e12 |
| `search/solutions/s94_p29_certify29_c29.txt`, midpoints as exact [N] | <= 2.5e-132 | <= 3.8e-123 | random 1.65e-3; bushy -2.34e-11 |
| certified enclosure of the c29s tableau (balls, exported from an unchanged rerun of `cert2.py`) [I] | every ball contains 0 (<= 9.6e-272) | every ball contains 0 (<= 3.2e-264) | **all 200 random trees certified nonzero** (>= 1.65e-3 for the largest); 30 b c^29 - 1 = -2.33945342165e-11 +/- 2e-23 |

Control (`logs/trees_ctl.log`): with a_70,50 + 1e-200 in the ball tableau, the trees fail from 2 vertices on (all 1,204 trees with
2 to 10 vertices certified nonzero). Note that in ball mode the printed "largest certified lower bound" is negative when every ball
contains 0. That is the lower end of |x| as arb gives it and has no meaning; it only matters when it is positive.

## 8. Files and commands

Here: `own29.py` (own certificate), `trees29.py` (tree tests), `export_cert2.py` (runs `cert2.py` unchanged through runpy and
writes its certified tableau enclosure), `launch.sh` (pinning, `MemoryMax`, `nohup setsid`, PID record), `run.sh` (every command in
order), and `logs/` (paths shortened to WORK/, plus `workstation_pids.txt`). Workstation: one process per run.
Peak memory was at most 0.9 GB for `own29.py`, 184 MB for `trees29.py` and 126 MB for `cert2.py`. Each run took under 3 minutes. Data that
was not copied and can be regenerated in a few minutes with `run.sh`: `own_*.json` (my certified zeros, 700-digit midpoints) and
`exp/tab29s_balls.json` (tableau enclosure).
