# Check of the order-29 method with 94 stages (`realization/certify29/`): independent formulation, join, first part, swap

Date: 2026-12-11. Checker B (independent checker for the realization supervisor). Not checked by anyone else.
Labels: [P] proved or checked by hand here; [X] exact computation; [I] interval (ball) arithmetic; [N] numerical; [Q] quoted.

**Version checked** (SHA-1, first 12 digits; the workstation copy had the same hashes): `cert2.py` 564fbd39a505 (byte-identical to
`../../certify28/cert2.py`, and the SHA-1 that `../../certify28/NOTES.md`, Section 5.7, gives for its final runs), `make_opening.py`
12ca37fe9e99, `run.sh` 7ecbac0ba23f, `NOTES.md` aeb356f05b49, `data/opening29.json` bf8a0ad9ae7b, `data/opening29s.json` 6d260e4e6b1d,
`data/out29/box.json` c787dab4397e, `data/out29s/box.json` 0a2195a6ee20, `search/solutions/s94_p29_certify29_c29.txt` 996011459bc5,
`search/solutions/s94_p29_certify29_c29s.txt` 4a9c7a6c8abd. Inputs: `../../certify28/data/pred28_exact.json` (git blob 339ccd4, the committed file of
certify28) and `../../moderate/explicit12/data/P29E_fit_1.json` (git blob 5092c29, committed).

Notation as in `../../certify28/NOTES.md`, Section 1: P_j polynomials of degree <= j in s; J integration from 0; L(j) the functionals
of the available rows of order >= j; U(j) their annihilator in P_j; e the order of the linear second part; I the number of chain
stages; n the dense order of the first part; psi_i the chain functionals; (H1)-(H3) the hypotheses of Theorem E (BUILD =
`../../nonlinear/build/NOTES.md`, Section 3).

## Verdict

**Holds with corrections.** The corrections concern records and reproducibility only; no error was found in the mathematics, the
equations, the certificate or the stated numbers.

There is an explicit Runge-Kutta method with 94 stages, real algebraic coefficients and classical order exactly 29, under the same
proviso as at order 28: the 47-stage first part is ChatGPT's predictor certificate (`cgpt/certify-28-30/predict.py 29`), checked in
`../certify28_a/` and used here unchanged.

My own program (`own29.py`, a formulation with the fit weights as unknowns, sharing no code with `cert2.py`, `ballc` or
`../certify28_b/own2.py`) certifies the second part by its own Krawczyk test on a 643 x 643 system, uniformly over the mark balls of
`pred28_exact.json`, on cert2's slice; its box overlaps the author's box `data/out29s/box.json` in all 210 active coordinates (and
`data/out29/box.json` with the other opening). On the certified box it checks Lemma D's minors, the linear system of the second part
(built by LOWER Lemma 1 from the certified weights), the front e = 13, (H1)-(H3) and all 32767 words through length 14. A series test
of my own on the exported tableaux (three random nonlinear systems, 150 digits) agrees: coefficients of h^1..h^29 exact to the
precision of the decimals, h^30 wrong by O(1). `search/solutions/s94_p29_certify29_c29s.txt` was built with swap = True, and the certified tableau `c29s` is the
one within 4.8e-80 of it.

## Corrections

1. **[records, reproducibility] Steps `open29`, `open29s` and `num29` of `run.sh` need files that are not in git.** `make_opening.py`
   (here and in `../../certify28/`) does `from build12 import hidden`, and `numbuild.py` does `from build12 import *`;
   `realization/moderate/explicit9/build12.py` is untracked (`git status`: `??`), and so are the modules it imports from the same
   folder (`fbuild.py`, `build4.py`, `parts.py`, `info.py`) and `explicit9/data/openings.json`, which `make_opening.py` reads.
   With these files from the working tree, `make_opening.py` reproduces both opening files byte for byte (`cmp`: identical;
   `logs/opening.log`). This is not a gap in the proof: the openings `data/opening29.json`, `opening29s.json` are committed inputs, and
   their exact structure is what the proof uses (Section 3 below); any opening with that structure would do. But the run as described
   in NOTES Section 7 ("All steps run with `sh run.sh REPO WORK STEP`, REPO: a copy of the repository") cannot be repeated from a
   clone. **Repair:** commit `build12.py` and its imports and `data/openings.json` of `moderate/explicit9/` (or record in NOTES
   Section 7 that these files are needed and where they come from). The same applies to `../../certify28/make_opening.py`.
2. **[wording, minor] NOTES Section 0, item 2:** "the two runs give the same printed certified quantities" is right for every [I]
   quantity, but the [N] tree-span defects of the two logs differ (orders 15 and 23-30, for example 2.39e-201 vs 8.32e-204 at order
   29; `diff` of `logs/c29.log` and `logs/c29s.log`). NOTES Section 5.2 does report the two values, so this is only a matter of
   reading item 2 as "certified quantities". No change needed if so intended.

Nothing else needs correcting. Items of NOTES Section 6 ("What a checker must verify") are answered in Sections 1-6 below.

## 1. Independent certificate of the second part (`own29.py`) [I]

**Formulation (differs from cert2.py and from own2.py).** cert2.py writes (A_J), (A_s) as residuals of fits on frozen square minors;
`../certify28_b/own2.py` writes them on frozen kernel bases of U(o-1). Here the fit weights are unknowns and nothing is eliminated:
for new stage k (order o, node y, moments f[0..o]) with list L = L(o-1) (the opening subset and the earlier new stages of order >= o-1),

    (A_J)  f[i+1]/(i+1)    - sum_l WJ_l nu_l[i] = 0,   (A_s)  f[i+1] - y f[i] - sum_l WS_l nu_l[i] = 0,    i = 0..o-1,

and for the chain psi_0 = sum W0 nu, psi_1 J = sum W1 nu on P_13 (nu in L(13)), psi_i J = sum Wi (L(13), psi_1..psi_(i-1)) for
i = 2..7 (at i = 8 the list has e+1 = 14 members). The equations are polynomial, with no division except 1/d in psi; there are no
frozen minors in the equations at all. Lemma D: for g in U(o-2), sum_i (J g)_i (A_s)_i = f((s-y)J g) - sum_l WS_l nu_l(J g), and both
terms vanish on the zero set of the other equations (Lemma D and the inclusion J g in U(o-1), `../../certify28/NOTES.md` Section 3,
checked in `../certify28_b/`); so the (A_s) equations at m = dim U(o-2) monomials S can be left out if the m x m minor of the J g
coefficients at S is regular. I choose S by complete pivoting (my rule; at new stage 9 it drops s^6 where cert2.py drops s^5). The
opening subsets are my own (Gram-Schmidt from the last row backwards; sizes 6, 4, 2, 1 at j = 7, 8, 9, >= 10, i.e. dim U(7), U(8),
U(9) = 2, 5, 8 as in the exact check). If a list were dependent, its weights would not be unique and the Jacobian singular, so the
Krawczyk test also certifies that every list is independent on its P_j.

Counts: 24 stages with 2o equations each minus 7 Lemma-D removals (stages 2, 5, 9, 13 (two), 14, 19), plus 112 chain equations;
unknowns: cert2's 210 active coordinates (names and exact fixed decimals of the other 117 read from the author's box.json) plus 433
weights. **643 equations, 643 unknowns.** Net of the weights: 210, as in cert2.py.

**Own code:** forward-mode derivatives (class V), Gauss-Jordan in balls, the field element k (root of 216k^5 - 738k^4 + 723k^3 +
72k^2 - 346k + 48 in (0.149, 0.150), certified by a rational sign change), the opening in Q(k)(sqrt disc), the marks loaded as
[decimal +- 1.0001 r] with the decimal converted exactly (`arb(fmpq)`, so the conversion error is kept; the issue of
`../certify28_b/` Problem 2 does not arise), Krawczyk K = -Y F(x0) + (1 - Y F'(X))[-r, r] with F'(X) on the whole box and the marks as
balls. python-flint 0.9.0, 2000 bits.

| run (`logs/`) | opening, author box | Krawczyk 1e-200 / 1e-250: max\|K - x0\|; row norm of 1 - Y F'(X) | overlap with the author box |
|---|---|---|---|
| `own_s.log` | `opening29s.json`, `out29s/box.json` | 1.10e-367 / **1.10e-467**; 1.10e-167 / 1.10e-217: PASSED | **210 of 210 active coordinates; midpoints 1.0e-571 apart** |
| `own_0.log` | `opening29.json`, `out29/box.json` | the same: PASSED | 210 of 210; 9.9e-572 |

Marks: radius 1.02e-587 at most (`pred28_exact.json`). Run time 2.7 / 3.5 min on one core, peak memory 410 MB.

**On the certified box** (both runs, identical results except where noted) [I]:
- Lemma-D minors regular at all six stages (my bases: 0.166667, -0.186655, -0.199577, 2 x 2, 0.142857, -0.160284); the left-out
  (A_s) residuals and nu(J g) for nu in L(o-1), g in U(o-2), all contain 0 (largest 1.0e-464): consistent with Lemma D and the inclusion.
- The linear system of the second part built by LOWER Lemma 1 directly from the certified weights (k-row g = sum WJ_l row_l, good row
  m' = -sum WS_l row_l, m = m'/(c - y), A-row g + mA, zt_s = f(1) + m zt; chain: m' = -rho_(i-1)); every division by c_s - y certified
  (smallest |c_s - y| 0.00315 in the unit of the second part, 1.95e-3 physical, as in NOTES); A zt = C zt contains 0 at every new stage.
- Front e = 13: the 7 functionals of L(13) and psi_1..psi_7 are independent on P_13 (certified 14 x 14 solve), so the second part is
  admissible at e = 13; the weights of chain stage 8 come from this solve.
- (H3): all 47 entries of rho nonzero (smallest 5.49e-6); no node 1 - d c_s is a mark (0.000272); marks distinct (0.0512). Same values
  as NOTES Section 4, item 5.
- **All 32767 words of length <= 14** [I, consistency]: for the 17 opening rows (orders capped at 14), the 24 new rows, the 8 chain
  rows, rho_0 and rho C^i, i = 0..8 (orders e+1 = 14 for i <= 7, e = 13 for i = 8: (H1), (H2)), every row gives its functional on
  every word of length <= its order; all balls contain 0 (largest 4.5e-439 / 5.6e-439). Control: rho C^8 on words of length 14
  (not required): some defect certainly nonzero (lower bound 2.9e-8).

## 2. Negative controls [I] (`logs/ctl.log`)

`own29.py` with opening29s, box 1e-200, 1e-40 added after Newton: to equation 1, 150, 400, 531 (the last stage equation),
540 (chain 0) or 643 (the last chain equation): all rejected (Krawczyk images 1.0e-40, 8.3e-31, 1.4e-28, 1.0e-28, 3.4e-18, 3.3e-23);
to mark ratio 1, 2, 3, 4 or 5: all rejected (2.7e-36, 1.4e-35, 2.9e-34, 2.7e-35, 1.9e-34); to one coordinate of the center: rejected
(1.0e-40). 12 of 12 rejected; unchanged, the same run passes (`own_s.log`).

Series test (Section 4), one entry changed: a_70,50 + 1e-100 (detected from order 2: relative defect 1e-95 against a floor of 1e-134),
b_60 + 1e-100 (order 2: 1e-99), a_94,93 + 1e-120 (order 2: 1e-119), a_20,10 + 1e-120 (an internal entry of the order-16 seed; detected
from order 17: 1.5e-117 against 2.3e-127), all detected (`logs/series.log`). A first run with b_60 + 1e-150 was not detected: that
change is below the 150-digit precision of the test (b_60 is about 1e10), so it was not a valid control (`logs/series_try1.log`).
The author's controls (`logs/ctl29.log` of certify29: 4 centers, 7 equations, 5 marks, all rejected) were read, not rerun.

## 3. Lemma D, the opening, the frozen choices [P, X]

- **cert2.py does not depend on e = 12.** Read line by line: e, K, I come from the json; `BASE[j]` is built for j = 10..e+2; the
  chain loop stops when the list has e+1 members; the join uses `Tn[:e+1]`, `range(e+1)` in `JL` and `H`; `psis` has e+I+4 moments.
  No literal 12 or 13 enters. (`cmp`: identical to `certify28/cert2.py`.)
- **Hypothesis (a) of Lemma D (exact structure of the opening) [X].** I regenerated both openings with `make_opening.py` (identical
  bytes) and reran `exact_opening.py` (`../orders20_23_exact/`) on both: all 1023 words through length 9 exact, U(7), U(8), U(9) of
  dimensions 2, 5, 8, s b - 2 J b = L0 u + L1 s u + L2 J u, equal node pairs (5,4), (7,6), (14,13), (15,12) (`logs/opening.log`).
  Lemma D and the inclusions are proved in `../../certify28/NOTES.md`, Section 3 for any e (checked in `../certify28_b/`, Section 1);
  nothing there depends on e or on the word.
- **NOTES Section 3, frozen choices.** I agree with the argument: the fit minors (`ids`) enter every evaluation through ball solves, so
  a passed Krawczyk test certifies them regular on the whole box; `KER` and `DROP` only select equations and are certified after the
  test (Lemma-D minors, log). The only functionals left out of lists are the order-9 opening row in L(7), L(8) (an exact identity:
  ranks 6 and 4 from the exact kernel dimensions) and psi_0 in the chain lists (in span L(13) by the chain-0 equations). My
  formulation has no frozen minors in the equations and chooses its own opening subsets, and it passes on the same slice; this
  confirms independently that the frozen choices do not matter.
- Counts of NOTES Section 2 (327 coordinates, 182 stage conditions, 7 removed, 35 chain equations, 210 equations, 117 fixed) recomputed
  from the stage orders and the dimensions of U in `logs/c29s.log`: correct.

## 4. The join: why order 29, and not 30 [P, I, N]

- **Theorem E** (BUILD, Section 3, checked in `../nonlinear/CHECK.md`) with n = 14, e = 13, g = 7 marks, I = n + 1 - g = 8, g' = 0.
  Hypotheses: (i) first part of dense order n = 14 whose stages 1, 32, 43..47 (mark stages [0, 31, 42..46], 0-based) lie at the marks
  0, a, a r_1..a r_5 with stage error valuation >= n+1 = 15 [Q, `../certify28_a/`, Section 1 and 3.1; `../certify28_b/`, Section 3];
  nothing about the first part depends on e; (ii) a linear system admissible at e = 13 <= n = 14 (front e above); (iii) (H1), (H2)
  (words above) and (H3) (above). Conclusion: classical order p = n + e + 2 = 29 with s0 + g' + n2 = 47 + 0 + 47 = 94 stages.
  I re-read the proof for this e: it needs 2n + 3 >= p + 1 (31 >= 30) for the linearization error; the expansion in part (i) uses
  words with |u| <= p - m - 1 <= p - n - 2 = e (m >= n+1), so e = 13 is exactly what p = 29 needs; part (ii) uses
  b2 X2^i rho = <pi t^i> for i <= I - 1 + a with a <= p - n - 1 = e + 1, i.e. i <= I + e, which follows from (H1); and the xi terms
  use (H2) for i <= I-1 and (H1) after splitting off Ct^I. All hold. With e = 14 the same first part would allow p = 30; with e = 13 it
  gives 29 and no more, and **the order is exactly 29 because 30 b c^29 - 1 = -2.33945342165e-11 +/- 2.0e-23 [I, cert2.py]**
  (the bushy-tree condition of order 30 fails).
- **Scaling.** The second part is written in the unit s = t/d; rho C^i on words is compared with psi_I(s^(i+|w|)) times the word's
  coefficient, and d^(i+|w|) rho C^i w(A, C) zt = psi(t^i w(J, t)1) in the physical unit, so (H1), (H2) in the unit s are (H1), (H2) of
  Theorem E for (d A, d C, zt), whose nodes 1 - d c are the X2 of the join. [P]
- **Join code.** Unchanged from `certify28/cert2.py` (whose join was compared with `../orders26_27_exact/second.py` by `diff` in
  `../certify28_b/`, Section 4); e enters only through `Tn[:e+1]`, `JL`, `H` (above).
- **Mark stages in the tableau** [N, `compare29.py`, `logs/compare29.log`]: in both exported tableaux, rows 1..47 equal a times the
  first-part matrix of `pred28_exact.json` (to 4.8e-144, the printing), and c_1 = 0, c_32 = a, c_(43+i) = a r_i (to 4.0e-147), with
  a = 0.535581573326 from the box.
- **Series test of the tableaux** (`own_series29.py`, own code, mpmath, 150 digits; `logs/series.log`): the one-step map and the exact
  flow as power series in h to h^30, for three random systems y' = f(y) (dimensions 3, 4, 5; f linear + quadratic + exponential, so
  that every elementary differential occurs), y(0) random. For both `search/solutions/s94_p29_certify29_c29s.txt` and `search/solutions/s94_p29_certify29_c29.txt`: the coefficients of
  h^1..h^29 agree to relative 1.1e-124, 1.2e-124, 2.0e-123 (the floor set by the 150-digit decimals and max|a| = 1.6e18); the
  coefficient of h^30 is wrong by 1.98, 0.38, 2.53 (relative). Also (j+1) b c^j - 1: at most 1.3e-132 for j <= 28, and
  -2.33945342165e-11 at j = 29, matching cert2's ball. This is a test, not a proof (a random system can only reveal failing
  conditions); the proof is Section 1 plus Theorem E.

## 5. The first part [Q, I]

`pred28_exact.json` is the committed file of certify28 (blob 339ccd4), the corrected version after `../certify28_a/` (P1) and
`../certify28_b/` (Problems 1, 2): the mark ratios now have midpoints of about 700 digits and radii 8.7e-603 to 2.6e-602 (r_1..r_4) and
1.0e-587 (r_5), so the printed midpoint rounding is inside the radius. `cert2.py` loads them with `loadx`, which now adds the conversion
radius (`blow(m, r*1.0001 + m.rad())`, the repair of `../certify28_b/` Problem 2); my program converts the decimals exactly. The
supervisor's note in `../../certify28/NOTES.md` (status line) records that these balls contain the first-checker's own certified first
part. The first part is used unchanged (same file as at 28/89), and Theorem E asks nothing of it that depends on e (Section 4).
I did not recheck ChatGPT's certificate itself; it is checked in `../certify28_a/` (verdict: holds, with the input correction made).

## 6. The swap issue [X, N]

- `search/solutions/s94_p29_certify29_c29s.txt`, header line 5: "node order wppw True". In `build12.py` this is `''.join(best[2]), best[3]`, i.e. od = (w, p, p, w)
  and sw = True, the argument `swap` of `openings.build15` ("swap exchanges the two zeros of g"). ChatGPT's `opening5.run(hidden, swap,
  order=('w','p','p','w'))` passes `swap` to the same `build15`. So the stored method was built with swap = True.
- `make_opening.py` with SWAP = 1 reproduces `data/opening29s.json` byte for byte (its field "swap" is true), with SWAP = 0
  `opening29.json` (`logs/opening.log`).
- Opening nodes in the tableaux (`opening_nodes.py`, `logs/opening_nodes.log`; the second part enters reversed with nodes 1 - d c, so the
  opening is the last 15 stages): `opening29s.json` matches the last 15 nodes of `search/solutions/s94_p29_certify29_c29s.txt` and of `erk29_94_a.txt` (removed 2026-12-12; see realization/cleanup/METHODS.md) (2.7e-47,
  limited by this script's 60 digits), and differs from those of `search/solutions/s94_p29_certify29_c29.txt` by 0.555; `opening29.json` the other way round.
- Whole tableaux (`logs/compare29.log`, relative to max(1, |a_ij|)): `search/solutions/s94_p29_certify29_c29s.txt` vs `erk29_94_a.txt` (removed 2026-12-12; see realization/cleanup/METHODS.md) 4.81e-80;
  `search/solutions/s94_p29_certify29_c29.txt` vs `erk29_94_a.txt` (removed 2026-12-12; see realization/cleanup/METHODS.md) 8.31e3. So the certified box `out29s` (opening29s, swap = True) is the one near the stored
  method, as NOTES Section 0, item 2 says. Both certificates are valid; they are two different exact methods of order 29 with the same
  second-part coordinates (my two runs: both within 1e-571 of their author boxes).

## 7. Files and commands

Here: `CHECK.md`; `own29.py` (independent certificate), `own_series29.py` (series test), `compare29.py`, `opening_nodes.py` (laptop,
seconds), `launch.sh` (pinned, memory-capped, detached job; PIDs recorded), `pipeline.sh` (steps `own_s`, `own_0`, `ctl`, `opening`,
`series`, `series_ctl`); `logs/` (all logs, paths shortened to REPO/, PY and WORK/; `pids.txt`; `trial_s.log` is a first trial at
1000 bits and box 1e-100, same results at lower precision). Workstation runs: one
process each, memory cap 8-12 GB, peak 410 MB. Data (not copied, regenerated in about 4 minutes): `own29s.json`, `own29.json`
(certified boxes of all 327 coordinates, 700-digit midpoints with covering radii) in the work folder on the workstation.

    sh launch.sh 59 12G own_s sh pipeline.sh REPO PY own_s     # likewise own_0, ctl, opening (system python3 with sympy), series
    python3 -B compare29.py REPO; python3 -B opening_nodes.py REPO
