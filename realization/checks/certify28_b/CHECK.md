# Check of the order-28 method with 89 stages (`realization/certify28/`): second part, join, independent formulation

Date: 2026-12-11. Checker B (independent checker for the realization supervisor). Not checked by anyone else.
Labels: [P] proved or checked by hand here; [X] exact computation; [I] interval (ball) arithmetic; [N] numerical; [Q] quoted.

**Scope.** Everything in the claim of `realization/certify28/NOTES.md` except the 47-stage first part (ChatGPT's predictor
certificate `cgpt/certify-28-30/predict.py 29`), which a separate checker handles (`../certify28_a/`). I take the first part's
enclosure as given, **after the input repair described in Problems 1 and 2**.

**Version checked.** `cert2.py` with SHA-1 `e9885dfa622cd68f1bc25f537fc6111cf8c34778`, `pred28.py` `31574f90422b...`, and the data
and logs in `realization/certify28/` as of 05:20 on 2026-12-11 (workstation copy `~/rk_certify28/repo`, identical hashes). During my
work the certify28 agent began changing `cert2.py` and `pred28.py` to fix Problems 1 and 2 (the working-tree `cert2.py` now has
SHA-1 `e2d5774...`). **I have not checked the changed versions;** my verdict is about the version above, run on inputs that I repaired.

## Verdict

**Holds with corrections**, conditional on the first part. The certificate as executed by the certify28 agent had two rigor gaps in
the loading of its inputs (Problems 1 and 2; the first-part checker found the same two independently). With the inputs repaired,
`cert2.py` (unchanged) passes every step, with the same results to the printed digits. My own program, which shares no code with
`cert2.py` or `ballc`, certifies the second part by a Krawczyk test on its own formulation, both on cert2's slice (its box overlaps
cert2's box in all 250 coordinates) and on a slice of its own choice; it builds the linear system of the second part itself and
verifies (H1)-(H3), the front e and all linear words. A ball-arithmetic test of all order conditions on the certified tableau
enclosure agrees (orders 1-28 consistent, order 29 fails). The mathematics (Lemma D and its inclusions, Lemma A for linear systems,
Theorem E with n = 14, e = 12, g = 7, I = 8) is correct and its hypotheses are met.

So: **there is an explicit Runge-Kutta method with 89 stages, real algebraic coefficients and order exactly 28, provided ChatGPT's
certificate of the 47-stage first part (dense order 14, marks at stages 1, 32, 43-47) is correct.**

## Problems found

1. **[rigor gap, repaired here] `pred28.py` writes `data/pred28_exact.json` with midpoints of 420 significant digits but the radius
   of the ball,** without the rounding of the midpoint (`enc(t) = [t.mid().str(420, False), t.rad().str(5, False)]`). For 80 balls
   the radius is smaller than this rounding (about 1e-420 |value|): the five mark ratios (radii 4.1e-588, 2.6e-768, 1.5e-767,
   1.9e-1205, 1.7e-767), 10 entries of A (rows 44-47, columns 43-46) and 65 entries of the dense rows B (columns 43-47). `cert2.py`
   loads these as balls that very probably do **not** contain the values of the first part, so the Krawczyk test "uniformly over the
   marks (radius 4.1e-588)" and the join did not cover the true marks. Repair: `fix_radii.py` adds 1e-418 |midpoint| to every radius
   (exact rational arithmetic). With this, `cert2.py` passes unchanged: marks radius 7.90e-419, Krawczyk images 9.91e-347 (box
   1e-200) and **3.06e-381** (box 1e-250; was 9.91e-447), everything after it identical to the printed digits (`logs/c28_fixed.log`).
2. **[rigor gap, repaired here] `loadx` (in `pred28.py` and `cert2.py`) drops the conversion error of the decimal midpoint:**
   `blow(R(mid), rad*1.0001 + 1e-1240 |mid|)` keeps only the midpoint of `R(mid)`, the 2000-bit rounding of the decimal, so an
   error of up to 2^-1999 |mid| = 1.7e-602 |mid| is lost whenever the radius is smaller. This affects all 144 balls of
   `pred_dump.json` (ChatGPT's enclosures, radii <= 7.6e-765) read by `pred28.py`. Repair: `fix_dump.py` adds 1e-600 |midpoint| to
   every radius of `pred_dump.json`; then `pred28.py` (unchanged) gives the fifth mark with radius 5.02e-586 instead of 4.11e-588,
   everything else as before (`logs/p2_pred28.log`); after `fix_radii.py`, `cert2.py` (unchanged) passes with the same numbers as in
   Problem 1 (`logs/p2_cert2.log`). In `cert2.py`, after the repair of Problem 1 all loaded radii exceed 1e-418 |mid|, so the lost
   1.7e-602 |mid| is covered.
   **Other inputs of `cert2.py`, audited for the same kind of problem:** the opening (`q_` uses `R(Fraction)`, which keeps the
   conversion radius), the root k (Krawczyk), the rationals 1/(i+j+1) and i!k!/(i+k+1)! (converted by `R`, radius kept), the slice
   values and the Newton start (midpoints, which only need to be exact numbers: fine), `blow` in `krawczyk` (applied to exact
   midpoints: fine). `loadx` is the only lossy loader; it is used for `MK['ratios']`, `MK['A']`, `MK['B']`. The seed in `pred28.py`
   (`seedval`) uses `blow` too, but adds 1e-318 max(1, |v|), far above the lost 1.7e-602 |v|: fine. `marks_from_json.py` (controls
   only): 1250 digits, radius 1e-120: fine.
3. **[records] `out28/box.json` is not an enclosure as written:** its midpoints have 420 digits, its radii about 1e-447; and the
   field `fixed` gives the dyadic slice values to 400 digits, not exactly. Nothing downstream reads this file, but it should not be
   called "certified box". (My `rerun_cert2.py` writes the slice values and the box with exact midpoints, checked by
   `R(Fraction(s)) - x == 0`.)
4. **[wording] `cert2.py` prints "overdetermined combinations consistent (all balls contain 0, <= ...)" but does not test
   containment** (`combo` records only the largest magnitude; `second.py` had `assert all(t.has0() ...)`). This is not a gap (the
   combinations exist by the proof, and the weights come from a certified square solve), but the printed claim is not checked by the
   code. My program checks it: all contain 0 (largest 1.45e-339).
5. **[statement] NOTES Section 0 item 1, Section 5.2 and Section 6** must be restated: "uniformly over the marks of radius 4.1e-588"
   is not what was proved; after the repair the marks radius is 7.90e-419 (Krawczyk passes with a wide margin).
6. **[minor] NOTES Section 4, item 2, "[H: no division by zt]"** can be upgraded: I read LOWER Lemma 1
   (`realization/quadratic/lower/NOTES.md`, Section 1) and BUILD Theorem E; neither proof divides by zt_s. LOWER's standing assumption
   "all z_s != 0" is used only for the final rescaling DAD^(-1) there, which Theorem E does not need. Neither `cert2.py` nor my code
   divides by zt.

No problem found in the mathematics, the equations, the Krawczyk implementation, Lemma D, the chain, the join, or the conclusions
beyond the above.

## 1. Lemma D, the inclusions, and the fit residuals [P]

Notation as in NOTES Section 1: P_j polynomials of degree <= j in s; J integration from 0; L(j) the functionals of the available rows
of order >= j; U(j) their annihilator in P_j; U_0(j) the annihilator of the opening lists BASE[j].

- **Fit residuals = equations on a basis of U(o-1).** With M the (j+1) x m matrix of the functionals (columns) on the monomials, a
  certified regular minor M_I (rows I), W = M_I^(-1) t_I, the residual at a monomial i outside I is M_i W - t_i. The basis vector p_i
  of U(j) with coefficient 1 at s^i and 0 at the other monomials outside I has p_I = -(M_I^T)^(-1) M_i^T, so
  t(p_i) = t_i - M_i M_I^(-1) t_I = -(M_i W - t_i). The p_i (i outside I) form a basis of U(j) because M has full column rank m
  (certified minor). Correct; sign irrelevant.
- **Inclusions J U(j-1), s U(j-1) in U(j), j-1 >= 7.** Read line by line; correct. For nu in BASE[j]: U(j-1) is contained in
  U_0(j-1), and hypothesis (a) gives Jg, sg in U_0(j). For a new row of order o >= j, node y: nu kills g (it is in L(j-1));
  nu J and nu((s-y).) restricted to P_(o-1) lie in span L(o-1) at the time of the row, which restricted to P_(j-1) lies in
  span L(j-1) now (lists only grow, o-1 >= j-1); so nu(Jg) = 0 and nu(sg) = nu((s-y)g) + y nu(g) = 0. The induction over the stages
  (hypothesis (b) for the earlier rows, including their left-out equations, which hold by Lemma D at their own stage) is sound.
- **Hypothesis (a) [X, quoted and rechecked against the files].** `exact_opening.py` (`logs/exact_opening28.log` of certify28)
  computes U(7), U(8), U(9) from **all** opening rows of order >= j: dimensions 2, 5, 8, spanned by <u, b>, B8 = <u, su, Ju, b, Jb>,
  B8 + J B8 + s B8, and s b = 2 Jb + L0 u + L1 su + L2 Ju exactly. BASE[j] has 6, 4, 2 functionals, independent (certified solves),
  so its annihilator has the same dimension and equals U(j). Then J U(7) = <Ju, Jb>, s U(7) = <su, sb> lie in U(8); J U(8), s U(8)
  lie in U(9) by its description; for j-1 >= 9, U_0(j) = s P_(j-1) (only E_0) contains J P_(j-1) and s P_(j-1). My program chooses
  its own independent subsets of the opening rows and checks the sizes 6, 4, 2, 1 (`logs/p2_own_theirs.log`).
- **Lemma D.** s Jg = J(sg) + J(Jg) (both vanish at 0, same derivative Jg + sg). g in U(o-2) implies g, sg, Jg in U(o-1) (the
  inclusions, o-2 >= 7; and L(o-1) restricted to P_(o-2) lies in L(o-2)). So f((s-y)Jg) = (fJ)(sg) + (fJ)(Jg) - y (fJ)(g) = 0
  by (A_J). Correct.
- **Which equations may be left out.** Any q in U(o-1) is q = sum over free monomials i of q_i p_i. With q = J g_l:
  sum_i (J g_l)_i f((s-y) p_i) = 0; if the m x m matrix of (J g_l)_i, i in S, is regular, the equations at S follow from the others.
  Correct. The regularity is certified on the box (`cert2.py`, four minors; my program, its own minors, Section 5).
  [I] Consistency of the inclusion on the box (my program): every functional of L(o-1) applied to J g gives a ball containing 0,
  largest 3.5e-377, at all four stages.

## 2. `cert2.py`: the equations, frozen choices, enclosures, Krawczyk [P, by reading; X by rerun]

- **Equations.** For each new stage, `weights(Lrows(st, k, o-1), o-1, [nJ(f), ns(f, y)])`: (A_J) and (A_s) as fit residuals on
  L(o-1) = BASE[o-1] + earlier new stages of order >= o-1; Lemma D removes dim U(o-2) multiplication residuals at monomials DROP[k]
  chosen with a regular minor (only for o-2 >= 7; at o = 8 none). Chain: psi_0 and psi_1 J against L(e); then psi_i J against
  L(e) + <psi_1..psi_(i-1)> until 13 = e+1 functionals (no equations for chain stages 7, 8, whose predecessors are automatic once the
  13 functionals span P_12^*, certified by the solves). `psis`: psi_I(p) = int_0^1 prod_marks (1-t-m) p(t/d) dt, i.e. Theorem E's
  psi(f) = int pi(1-t) f(t) dt written in the unit s = t/d of the second part; psi_(i-1)[k] = psi_i[k+1] - x_i psi_i[k]. Counts:
  132 - 4 + 27 = 155. All correct.
- **Frozen choices.** `ids` (fit minors), `KER` (kernel bases), `DROP` are chosen at the first evaluation (stored zero, midpoints) and
  replayed; `assert len(ids) == nid` after the test. `x_solve` pivots by lower bounds, which changes no value (unique solution).
- **No midpoint for an enclosure.** Midpoints are used only for the starting point, the slice values (exact dyadic numbers, which
  is all a slice needs), the Newton iterates, the Krawczyk center and the preconditioner Y. During and after Krawczyk the marks are the
  balls `RATB`; everything after uses the enclosure `x0 + K`. Exception: Problems 1 and 2 (inputs).
- **Krawczyk (`ballc.krawczyk`).** Y = midpoint of the inverse of the midpoint Jacobian; f0 = F(x0) with marks as balls; J(X) =
  forward-mode gradients in balls on the whole box with marks as balls (so it contains F'(x) for every x in X and every mark value in
  the mark balls); K = -Y f0 + (I - Y J(X))[-r, r]; test: every |K_i| < r certainly (`mag() < r`, `arb_lt`). This is the standard
  test; success gives, for every mark value in the balls, a unique zero in X, inside x0 + K. Gradient rules in `ballc.c` (`x_div`:
  (a' - q b')/b, `addmul`) checked by reading.
- **Reproduction.** Rerun of `cert2.py` on the original inputs: log identical to `logs/c28.log` of certify28 apart from the output
  folder (`logs/c28_orig.log`).

## 3. Sufficiency: Lemma A, Theorem E [P]

- **Lemma A for linear systems** = LOWER Lemma 1 (`realization/quadratic/lower/NOTES.md`, Section 1; BUILD Lemma A without (R3)).
  Hypotheses at each new stage: predecessors g (functional nu J) and m' (functional -nu((t-x).)) of order j-1 among the available
  rows: given by (A_J), (A_s); new node different from all earlier nodes: every division by (c_i - y) in `cert2.py` and in my program
  is a certified ball division (smallest |c_i - y| = 4.5e-4 in the unit s; physical 3.1e-4). Row r = delta_s - m, A-row g + mA,
  zt_s = nu(1) + m zt; no division by zt (Problem 6). The rows obtained (`add` in `cert2.py`) are exactly these.
- **Chain** (BUILD Section 4, Lemma D (I > 0)): chain stage i has node x_i, order e+1, functional psi_i, integration predecessor
  psi_i J in span L(e) + <psi_1..psi_(i-1)> (the chain equations), multiplication predecessor psi_(i-1) = row rho_(i-1) (order e for
  i = 1, e+1 for i >= 2; e is what Lemma A needs). Then rho_i (C - x_i) = rho_(i-1); rho = rho_I; rho C^i is a combination of
  rho_I..rho_(I-i), of order e+1 for i <= I-1 and e for i = I, with functional psi(t^i .): (H1), (H2). Correct.
- **Theorem E** (BUILD Section 3; checked for I > 0 by reading in `../nonlinear/CHECK.md`, line 40). Hypotheses:
  first part of dense order n = 14 (ChatGPT's certificate; Y of degree <= n as required by `../nonlinear/CHECK.md`, item 1: the
  dense output is J sum_{d<14} t^d B_d k, plus the Lagrange correction of degree < g = 7 that vanishes at 0);
  g = 7 distinct marks x_1 = 0, a, a r_1..a r_5 at existing stages [0, 31, 42..46] (0-based) with v >= n+1 = 15: stage 1 (exact),
  the endpoint of the order-16 seed (v >= 17), five evaluation stages of order 14 (v >= 15) [Q, first part];
  I = n+1-g = 8 chain stages; second system admissible at e = 12 <= n (13 independent rows of order >= 12 on P_12, certified);
  (H1), (H2) above; (H3): all 42 entries of rho nonzero (smallest 1.17e-11), no physical node 1 - d c_s is a mark (smallest distance
  8.3e-4; stage 1 of the opening gives node 1, not a mark), marks distinct (0.041), all certified on the box.
  Conclusion p = n + e + 2 = 28 with s0 + g' + n2 = 47 + 0 + 42 = 89 stages. 29 b c^28 - 1 = -1.83340889000e-11 +/- 2.5e-23 shows the
  order is exactly 28.
  [I] `check_marks.py`: in the (repaired) first-part enclosure, the node of stage 32 is 1 and the nodes of stages 43-47 are the five
  mark ratios (differences contain 0, radii <= 6e-301), so the mark stages are evaluations at the marks, as the join assumes
  (`logs/p2_check_marks.log`).
- **Real algebraic coefficients.** The coordinates form a regular (Krawczyk) hence isolated zero of a rational system with real
  algebraic coefficients (opening in Q(k)(sqrt disc), marks real algebraic by the first part, dyadic slice values), so they are real
  algebraic; the tableau is rational in them. Correct.

## 4. The join [P by reading, X by diff]

`/usr/bin/diff` of the join block of `cert2.py` against `realization/checks/orders26_27_exact/second.py` (checked there, and its
tableau compared with ChatGPT's balls): the only changes are 13 -> e+1 (twice), the mark stages read from the first-part file
(`[0, 31, 42..46]`, consistent with `pred28.py`: endpoint stage 32, then the four marks of ChatGPT's dump and the fifth mark in the
order of `ratios`), variable names (`A, z` -> `Ab, zb`), the (H3) block moved before the join, and the final check printing
"NOT certified nonzero" instead of raising (it printed "nonzero"). The final tableau is tested independently in Section 5.3.

## 5. Independent second formulation (my own programs)

All runs on the workstation (cores 9 and 34, one process each, memory cap 6-12 GB, peak 560 MB), python-flint 0.9.0, 2000 bits.

### 5.1 `own2.py`: own certificate of the second part [I]

Own code throughout (no `ballc`, no `cert2.py`): own forward-mode derivatives (class D), own Gauss-Jordan in balls, own Krawczyk
with `arb_mat`; k enclosed by FLINT's `complex_roots` and a certified rational sign change; the opening rows read from
`opening28.json` with an own choice of independent subsets. Equations written differently: explicit kernel bases of U(o-1) (pivot
monomials by complete pivoting, frozen), equations f(J p), f((s-y) p) on that basis; Lemma D drop monomials chosen by complete
pivoting (at new stage 14 it drops s^7, `cert2.py` drops s^8); same unknowns.

| run (`logs/`) | slice | Krawczyk 1e-200 / 1e-250: image, norm of 1 - Y F'(X) | result |
|---|---|---|---|
| `p2_own_theirs.log` | cert2's 95 fixed coordinates, same exact dyadic values (exported by `rerun_cert2.py`) | 7.59e-351, 7.59e-151 / **3.38e-385**, 7.59e-201 | PASSED; my box and cert2's box overlap in all 250 coordinates, midpoints 2.5e-400 apart |
| `p2_own_own.log` | own 95 coordinates (complete pivoting of the row-normalized Jacobian, 100 digits; 9 differ from cert2's), values = cert2's midpoints rounded to 60 digits | 9.39e-351 / 3.38e-385 | PASSED; another point of the family, 4.6e-60 from cert2's zero |

Marks: the repaired enclosure `pred28_fixed2.json` (radius 7.9e-419). On each certified box (both slices) [I]: the four Lemma-D
minors regular (values -0.164169, -0.205466, 0.142857, -0.121639 in my bases); J g in U(o-1) (Section 1); the linear system of the
second part built by my own implementation of LOWER Lemma 1 (42 stages; all divisions certified; A zt = C zt at every new stage
contains 0; all overdetermined combinations contain 0, <= 1.45e-339); new nodes distinct from all earlier nodes (4.5e-4); 13
independent rows of order >= 12 on P_12; (H3) as in Section 3. **[I, consistency]** All 16383 words w of length <= 13: for every new
row, every chain row and rho C^i (i = 0..8), r w(A, C) zt - functional(w(J, t)1) contains 0 whenever |w| <= order (largest 9.5e-349).
Control: rho C^8 on words of length 13 (not required by (H2)): some defect certainly nonzero (lower bound 1.4e-9).

### 5.2 Order 28 on the final tableau: all trees directly? [answer: not feasible; what was done]

Checking all rooted trees through order 28 one by one is not feasible (about 1e10 trees at order 28 alone). In any case a ball test
of an equality can only show that the ball contains 0 (consistency); the existence proof is the Krawczyk test plus the theory.

`own_trees.py` (own code), on the **certified tableau enclosure** of the repaired `cert2.py` run (radius 4.76e-272; exported with
`rerun_cert2.py`, 1e-698 |mid| added for the 700-digit midpoints), 1500 bits (`logs/p2_trees.log`):
- **[I] all 20299 rooted trees with at most 13 vertices, one by one:** every b.Phi(t) - 1/gamma(t) contains 0 (largest 7.9e-277).
- **[I per vector, N for completeness] spans through order 29:** generators of S_k (A-images and products, all pairs or N+10 random
  integer combinations), the defect of **every** generator tested in balls: all contain 0 for orders 2-28 (largest 3.0e-268); at
  order 29 defects certainly nonzero (lower bound 5.9e-4). Dimensions of S_k equal those of `ballc.trees` through order 25; at orders
  26-28 my rank test accepted one more direction (86, 88, 89 vs 85, 87, 88; accepted residuals 2^-363..2^-400, near my threshold
  2^-400). Accepting too many directions only adds genuine elements of S_k (every selected vector is a ball enclosure of an element
  of S_k), so it does not weaken the test; too few would, and none are fewer.

## 6. Negative controls [I]

- `own2.py`, theirs slice, box 1e-200, 1e-40 added after Newton: to equations 1, 40, 77, 128, 140, 155 (155 = last chain equation)
  — all rejected (images 2.6e-34 .. 1.0e-26); to mark ratios 1, 3, 5 — all rejected (1.5e-40 .. 8.0e-40); to one center
  coordinate — rejected (`logs/own_controls2.log`, `logs/own_controls.log`; the first run of the equation controls perturbed the
  equations before Newton as well, so Newton found the perturbed zero and the test passed, as it should; superseded).
- `own_trees.py`: one tableau entry changed: a_70,50 + 1e-100, a_89,88 + 1e-200, a_47,30 + 1e-200, a_60,59 + 1e-200 (order 2),
  b_60 + 1e-150, b_5 + 1e-200 (order 1), a_20,10 + 1e-200 (an internal seed entry; detected at order 16) — all detected
  (`logs/tree_controls.log`, `logs/tree_controls2.log`).
- The certify28 agent's own controls (`ctl28.log`, NOTES Section 5.4) were not rerun by me.

## 7. Other items

- FINDINGS 123 [Q]: the best previously proved method of order 28 has 94 stages (ChatGPT, constructed). 89 would improve it by 5.
- STRATEGY.md read; Section 4.1's sketch of Lemma D agrees with NOTES Section 3; its list of inequalities (distinct nodes, z != 0,
  (H3), U(e) = 0) — "z != 0" is not needed for linear systems (Problem 6).
- The control at order 26 (`c26.log`) and the 28/88 trial: summaries in NOTES read, not rerun or checked.
- Seed: I regenerated `s31_320.txt` with the checker's `a16.py`, `b16.py` (FINDINGS 137): identical to the file used.
- No paper was needed.

## 8. Files

Here (`realization/checks/certify28_b/`): `CHECK.md`; `fix_radii.py`, `fix_dump.py` (input repairs); `rerun_cert2.py` (runs
`cert2.py` unchanged through `runpy` and exports exact data); `own2.py` (own certificate); `own_trees.py` (own tree test);
`check_marks.py`; `launch.sh` (pinning, memory cap, detached), `pipeline2.sh` (the repaired pipeline, in order), `controls.sh`,
`controls2.sh`, `tree_controls.sh`, `tree_controls2.sh`; `logs/` (all logs; `workstation_pids.txt`). The first repaired run
(`c28_fixed.log`, `own_theirs.log`, `own_own.log`, `trees28.log`) used only the repair of Problem 1; the final runs `p2_*.log` use both
repairs, with the same results. Data (not copied, regenerable in about 4 minutes with `pipeline2.sh`): `~/rk_check28b/work/` on the
workstation (`pred28_fixed2.json`, `fixed28b.json` with the exact slice and box of `cert2.py`, `own_*2.json`, `tableau28_fixed2.json`).

Commands (workstation, in `~/rk_check28b/work`, `BALLC` and `PYTHONPATH` to python-flint as in `launch.sh`):

    python3 -B fix_dump.py pred_dump.json pred_dump_fixed.json
    sh pipeline2.sh        # seed, pred28.py, fix_radii.py, cert2.py via rerun_cert2.py, own2.py (both slices), own_trees.py, check_marks.py
    sh controls2.sh; sh controls.sh; sh tree_controls.sh; sh tree_controls2.sh
