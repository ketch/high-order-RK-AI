# Check A of `cgpt/exact33-34/`: exact versions of the order-33/122 and order-34/131 tableaux

Date: 2026-12-12. Independent checker A (focus: certificate logic and reproduction), reporting to the realization supervisor.
Checker B works independently; no coordination. `cgpt/` was not edited; everything ran on a scratch copy.
Labels: [P] proved (by hand, here or in the cited note); [X] exact computation; [I] interval (ball) arithmetic;
[N] numerical; [Q] quoted (location given); [H] judgment.

## Verdicts

| tableau (new file in `search/solutions/`) | predictor root | verdict |
|---|---|---|
| `s122_p33_exactA33t_1.txt` (A33t line 1) | k16T1 | **holds** [P, I], with the wording corrections below |
| `s122_p33_exactA33t_2.txt` (A33t line 2) | k16T1 | **holds** [P, I], same |
| `s122_p33_exactA33u_1.txt` (A33u line 1) | k16T2 | **holds** [P, I], same |
| `s131_p34_exactB34a_1.txt` (B34a line 1) | k17T1 | **holds** [P, I], same |
| `s131_p34_exactB34a_59.txt` (B34a line 59) | k17T1 | **holds** [P, I], same |

For each of the five, there is an explicit Runge-Kutta tableau with real algebraic coefficients and classical order exactly p
(33 with 122 stages, 34 with 131 stages). It lies within the stated distance of the archived decimals: 6.8e-84, 1.9e-84,
1.3e-85 (order 33) and 1.9e-66, 1.9e-66 (order 34), relative to max(1, |archived value|) [I in ChatGPT's code; X here,
`code/files_check.py`]. Every printed coefficient of the new files is within 1e-132..1e-149 (relative) of the exact one [I].
None of the corrections below affects a result.

## 1. Reproduction [I]

- Scratch copy of `cgpt/`, `realization/`, `search/solutions/` on the workstation (core 23), FLINT 3.6.0 (an existing
  conda prefix; `pkg-config` does not find FLINT on the workstation by default, so `code/env.sh` sets `PKG_CONFIG_PATH` and
  `LD_LIBRARY_PATH`), Python 3 with numpy 1.26.4, scipy 1.11.4, sympy 1.12.
- `sh cgpt/exact33-34/run.sh` (unmodified, all five tags; `logs/run_unmodified.log`): exit status 0, **"Verified every byte"
  for all five files**. Wall time 2 min 16 s for everything, peak resident memory 275 MB; the slowest single case took
  14.5 s, so the 58 s per-case limit of `run.sh` was **not** raised (it was never approached).
- A second run with the work folder kept (`run_keep.sh` = `run.sh` with two lines changed, `code/make_run_keep.sh`; core 24;
  `logs/run_keep.log`): same result. The regenerated `*-box.json` and `*-chart.json` of all eight systems are byte-identical
  to `cgpt/exact33-34/certificates/`.
- Every number in ChatGPT's `logs/order33.log`, `logs/order34.log` (residuals, Krawczyk norms and displacements, Lemma-D
  minors, (H3) quantities, bush defects, distances) is reproduced exactly (sorted line comparison; only timings and paths
  differ). SHA-256 of the input folder: `cgpt_exact33-34.sha256`.

## 2. What is certified, and whether the equations are the right ones

### 2.1 The Krawczyk test (`common.py` `isolate`, `matrix.c`) [checked by reading; I]

For the active coordinates (indices `ids`, all other coordinates fixed at the decimal strings in `fixed`, read as exact
rationals by `Fraction` and enclosed in 1440-bit balls), with center x0 (dyadic) and B = x0 + [-r, r]^n, r = 1e-190:
- F and its Jacobian are evaluated by forward-mode gradient arithmetic in Arb balls (`ballc.c`: product and quotient rules
  are correct); J(B) encloses F' on all of B; fixed coordinates and (for the corrections) the seven predictor marks enter as
  balls, so the test holds uniformly for every value in those balls, in particular for the exact ones.
- Y = midpoint inverse of the midpoint Jacobian (any Y is valid); L = upper bound of ||I - Y J(B)||_inf
  (`arb_mat_mul`, `arb_mat_bound_inf_norm`, outward); E = upper bound of ||Y F(x0)||_inf (`mag`); the code asserts
  `L < 1` and `E + r L < r` with `arb_lt` (certainly-less). This is the standard Krawczyk condition: K(B) = x0 - Y F(x0) +
  (I - Y J(B))(B - x0) lies in x0 + [-(E + rL), E + rL]^n, strictly inside B, so B contains exactly one zero, and the
  written enclosure x0 +- (E + rL) (then widened for printing: `enc`, `dec`) contains it. Correct.
- The system is square in all eight cases (112 = 112 for the predictors, 271 = 271 for the corrections; checked on the
  JSON files). The code relies on this without asserting it (correction 2).
- Every fit minor, Lemma-D kernel minor and division is computed with `solve`/ball division, which fails if a pivot or
  divisor contains 0. The frozen choices (fit minors, kernel pivots, dropped monomials) come from the chart files, so F is
  one fixed rational function on the whole box; F at the center and J(B) use the same choices.
- Negative controls (mine, `code/controls.sh`, `logs/controls.log`): with 1e-40 added to one equation (k16T1: equations
  0, 57, 111; k17T1: 111; A33t_1 and B34a_59: 0, 150, 270, the last a chain equation), or the center moved by 1e-185 in
  one coordinate, the test is **rejected** in all 17 cases; unchanged it passes, and it also passes with r = 1e-150.
  (ChatGPT's own "control", the first equation shifted by 1e-30 excludes 0 on the box, only shows that the range
  enclosure is narrow; correction 3.)

**Slicing.** The fixed coordinates are exact decimal rationals recorded in the certificate; any choice of fixed values is
admissible for an existence statement, and uniqueness holds only on that slice inside the box, as the README says. For the
predictors the slice also fixes, as rationals, the coefficients of the six top stages T_m in the older rows and gamma_m
(`gauges` in the chart). Sound [P].

### 2.2 The predictor equations (`predict.py`) and the 68/76-stage predictor (`forward.py`) [P, I]

Formalism of BUILD (`realization/nonlinear/build/NOTES.md`, Lemmas 0, A, B; checked in `realization/checks/nonlinear/`) and
of `realization/certify28/NOTES.md` (Lemma D). I checked:
1. Base rows: E_0 (stage 1), E_1 (appended endpoint, order q), and mu_k = b^T C^k with moments 1/(i+k+1), order q-1-k.
   These are good rows: (R1) from sum b c^m = 1/(m+1), (R2) because b C^(k+l) e collects order conditions of trees with
   k+l extra leaves at the root, (R3) from the support valuations (below). `predict.py` (`base`) and `forward.py` (`rows`)
   use the same lists.
2. Free stages (orders K-5..K-1 with multiplicities 1..5): equations = (A_J) in full and (A_s) minus dim U(o-2) residuals,
   written as fit residuals on frozen square minors, exactly as `cert2.py` does for the second part. Lemma D needs hypothesis
   (a), J U_0(j-1), s U_0(j-1) in U_0(j) for the base lists; I verified it by hand [P]: for p in U_0(j-1) (p(0) = p(1) = 0,
   mu_k p = 0 for k <= q-j), Jp(1) = mu_0 p = 0 and mu_k(Jp) = (Jp(1) - mu_(k+1) p)/(k+1) = 0, and mu_k(sp) = mu_(k+1) p.
   This needs mu_0 in the list of degree j-1, i.e. j <= q, which holds (all degrees are <= K+1 < q). The Lemma-D minor is
   certified on the final box (`output` mode, `verify=True`).
3. Top stages T_6..T_1: functional f = (rational combination of the rows of order >= K) + gamma_m I_(x_m) + sum_(j<m)
   (u_mj I_(x_j) + v_mj E_(x_j)). The equations are imposed on f0 = f minus the first part. This is equivalent: for a row
   nu of order >= K, nu J and nu((s-y).) restricted to P_(K-1) are in span L(K-1) by its own (A_J), (A_s) (and
   nu((s-y).) = nu((s-y_nu).) + (y_nu - y) nu); for the base rows directly (E_1 J = mu_0, mu_k J = (mu_0 - mu_(k+1))/(k+1),
   mu_k s = mu_(k+1)). For T_1 (node x_1, no u, v) (A_s) is omitted because I_x((t-x)u) = -I_x(Ju) (integration by parts)
   makes it a consequence of (A_J) [P].
4. Evaluation stages at x_1..x_6 (order K+1, multiplication predecessor 0): their integration predecessors I_(x_m) lie in
   the span by triangular substitution through T_m (exact, since T_m's functional is defined by the formula above); the
   seventh mark: the single residual of I_(x_7) on pool = L(K) + E_(x_1..x_6) is an equation of the system. Then K+1
   functionals of rows of order >= K are certified independent on P_K (square minor), so the front is K and Lemma B gives
   dense order K+1 = 17 (K = 16) or 18 (K = 17) [P, I].
5. `forward.py` builds every stage by Lemma A (row (g + mA)/z, r = z delta_s - m, z certified nonzero, node certified
   different from earlier nodes where m' is nonzero) and checks that every overdetermined combination contains 0 and that
   each row sum equals its node (consistency checks; the identities themselves follow from 1-4).
6. Valuations ((R3) of Lemma A, 2 v >= j+1 on the support of m'): forward.py checks that all multiplication predecessors
   vanish *exactly* (`is0`) on the low-valuation seed stages (2-14 of the order-18 seed; the 17 unmarked predictor stages
   of the order-20 seed). Order-18 seed: valuation >= 9 off stages 2-14 [Q: `realization/checks/orders18_19_exact/CHECK.md`,
   F_8 in K^Z]. Order-20 seed: I checked ChatGPT's argument [P]: the coefficient of an unmarked predictor derivative in
   V = Y' + F_pi is P_i - (interpolant of P_i at the 5 marks) = pi r with deg r <= 3; its output weight is
   int pi r - sum_s b2_s rho_s r(X2_s) = 0 by the chain identities b2 X2^i rho = <pi t^i>, i <= I + e; and all of the
   support (marks and correction stages) has valuation >= 10. New stages have orders >= 11, T's order K, so 2 v >= K+1
   holds throughout.
7. The weights of the seeds at the low-valuation stages: `forward.py` only checks that their enclosures contain 0 and then
   sets them to exact 0. Exactness comes from elsewhere: for the order-18 seed, `cgpt/certify-18-19/certify.py` (`join`,
   `expand`) puts structural zeros there (exported as `0e-180`) [X by code]; for the order-20 seed, item 6; the exported
   values there are below 2e-773 [I] (correction 5).

The archived first parts satisfy these systems to 7.3e-133 (k16T1), and the archived marks agree with the certified ones to
5e-131 or better; the stage orders are those of the recipe (`realization/explicit33/NOTES.md` Sec. 1-2 and
`realization/explicit34/NOTES.md`): 15 free stages of orders 11, 12 (2), ..., 15 (5) (one more for K = 17), 6 T stages,
7 evaluations: 39 + 1 + 15 + 6 + 7 = 68, 47 + 1 + 15 + 6 + 7 = 76. The search used another formulation (`popfp16.jl`,
41 equations of rank 11 in 47 unknowns), so the agreement is at the level of the zero, not of the equations, as for
FINDINGS 174/190/191.

### 2.3 The correction (`correct.py` = `realization/certify30/cert2.py` unchanged) [P, I, X]

- `correct.py` executes the unchanged `cert2.py` (SHA-1 564fbd39a505, the program of FINDINGS 174, 190, 191, checked twice
  each) up to its system, replaces only its Newton/Krawczyk block by `common.isolate` (2.1), then executes the rest of
  `cert2.py` (Lemma-D minors on the box, second-part stages, chain, (H3), the Theorem-E join, (j+1) b c^j and the bush
  defect, the comparison) with one block removed: the 200 random words of the [N] (H1)/(H2) test. Nothing of the proof is
  removed. The chart restores `cert2.py`'s frozen choices (fit minors, DROP, KER); DROP's minors are certified on the box.
- Data: `realization/explicit33/data/A33t_1.json` etc. (op 5, e = 14, K = 16/17, I = 9/10, 30 new stages of orders
  8..14), so p = K + e + 3 = 33/34, 9 marks (0, a, a x_1..a x_7). The 271 equations: 246 stage equations minus 10
  (Lemma D, 8 stages, two with m = 2) = 236, plus 35 chain equations (7+7+6+5+4+3+2+1: the chain lists stop at e + 1 = 15
  functionals, as at 30/100; the later chain conditions follow from the certified 15 x 15 combination in the join,
  `realization/certify30/NOTES.md` Sec. 4.1 item 3); `correct.py` splits the residuals exactly there (236 + 35). Residual at the archived zero 3.1e-124 (stages), 3.1e-131 (chain).
- Opening: built exactly by ChatGPT's `opening5.py` from the hidden parameters, node order and swap flag in each archive
  header (I compared the five headers with the `arguments` lines). Independently, the project's
  `realization/checks/orders20_23_exact/exact_opening.py`, run **in full** on all six openings (five corrections and the
  seed-20 opening; `logs/controls.log`): all 1023 words through length 9 exact, row of order 9 not of order 10, U(7), U(8),
  U(9) of dimensions 2, 5, 8, the identity s b - 2 J b = L0 u + L1 s u + L2 J u [X]. `opening_span.py` checks hypothesis
  (a) of Lemma D on exactly the BASE lists of `cert2.py` [X].
- Theorem E (BUILD, Sec. 3) [P]: dense order n = K+1 (2.2), g = 9 marks at existing stages with v >= n+1 (stage 1; seed
  endpoint, v >= q+1; seven evaluation stages of order n, v >= n+1 by Lemma A with m' = 0), I = n + 1 - g = 9/10 matches
  the data, e = 14 <= n, (H1), (H2) from the chain, (H3) certified, front e (15 independent rows). So p = n + e + 2 = 33/34.
  Also 2n + 3 >= p + 1.
- Exactly p: (p+1) b c^p - 1 = 4.65465792160e-13, 4.62491613518e-13, -1.02749634395e-13 (order 33),
  1.43385671718e-16, -9.13883261618e-16 (order 34), all certified nonzero [I]. This is the bushy tree of order p+1.
- Real algebraic: every root is a regular isolated zero (nonsingular sliced Jacobian) of a polynomial system whose
  coefficients are rational or algebraic numbers already obtained (seeds, opening field Q(k)(sqrt disc), predictor marks),
  and every coefficient is a rational function of these [P].

### 2.4 Independent numerical confirmation [N]

`code/trees_all.sh` (project tool `realization/checks/tools/forest_random.py`, no rank decisions, seed 7, 200 digits),
all rooted trees through order p and p+1, on the five new exports and the five archives: see Section 4.

### 2.5 What the existence claim rests on

1. The eight Krawczyk certificates above [I] (reproduced, controls rejected).
2. BUILD Lemmas 0, A, B and Theorem E [P, checked in `realization/checks/nonlinear/`]; Lemma D [P, `realization/certify28/NOTES.md`
   Sec. 3, checked in `realization/checks/certify28_b/`]; the arguments of 2.2 items 2-4 and 6 [P, checked here].
3. The two seeds: the order-18 39-stage seed (ChatGPT's `cgpt/certify-18-19/certify.py`, checked in
   `realization/checks/orders18_19_exact/`) including its valuation statement off stages 2-14 [Q]; the order-20 47-stage seed
   (`realization/checks/orders20_23_exact/`: `joint20.py`, `pred20.py`, `second20.py`, the project's own exact certificate)
   and the support argument of 2.2 item 6 [P].
4. The exact opening [X] (two programs) and the `cert2.py` second-part proof (checked twice at 28/89, 29/94, 30/100).
5. The interval enclosure of the bush defect [I].

Not used and not needed: uniqueness beyond the slice, the [N] tree tests.

## 3. Corrections (none changes a result)

1. **Reproduction environment.** `run.sh` assumes FLINT 3 is found by `pkg-config`; on the workstation it is not, and one has
   to set `PKG_CONFIG_PATH` and `LD_LIBRARY_PATH` (`code/env.sh`). No wall-time limit had to be raised (largest case 14.5 s
   of 58 s).
2. **`common.py`, `isolate`:** `inverse(J0)` and `inverse_defect` assume a square sliced system (number of equations =
   `len(ids)`), with no assertion; a non-square system would be read with wrong strides. All eight systems are square
   (checked), so nothing is affected; an `assert len(f) == len(ids)` should be added.
3. **README, "For a control it shifts the first equation by 1e-30 and checks that its range excludes zero":** this tests the
   width of the range enclosure, not the contraction test. Real negative controls (equations shifted by 1e-40, center
   moved by 1e-185) are rejected (this check, Section 2.1); the README should not call its test a control of the certificate.
4. **README, "All its required word identities are checked by exact linear algebra. [Opening construction](open.py)":** the
   word identities are checked inside `cgpt/priority-work/opening5.py`, not by `open.py` (which checks only A z = C z).
   Confirmed independently with the project's `exact_opening.py` (Section 2.3).
5. **`forward.py` sets the seed weights at the low-valuation stages to exact 0 after only checking that their enclosures
   contain 0.** The exact zeros are true (structural zeros of `certify.py` for the order-18 seed; the README's support proof
   for the order-20 seed, checked here), but the README should say that the exactness comes from these arguments, not from
   the ball test.
6. **README, predictor paragraph:** "Its hypotheses hold for the initial integral rows by integration by parts and
   multiplication by t" holds for degrees j <= q (it needs mu_0 in the degree-(j-1) list); all degrees used are <= K+1 < q.
   Worth stating.

## 4. Tree tests [N]

`realization/checks/tools/forest_random.py`, seed 7, 200 digits, all rooted trees on random elements of the spans, printed
through order p+2 (`logs/forest_new.log`, `logs/forest_old.log`; about 3.5 min per file, cores 23 and 24):

| tableau | new export: largest relative defect, orders 1..p | archive (110 digits): orders 1..p | order p+1 (both files) |
|---|---|---|---|
| A33t_1 (p = 33) | 1.1e-110 | 4.5e-71 | 7.7e-10 (fails) |
| A33t_2 | 1.1e-110 | 6.0e-71 | 6.5e-10 (fails) |
| A33u_1 | 3.8e-112 | 1.3e-71 | 1.3e-11 (fails) |
| B34a_1 (p = 34) | 2.8e-116 | 1.1e-48 | 5.9e-13 (fails) |
| B34a_59 | 1.1e-113 | 8.5e-46 | 1.3e-13 (fails) |

The new exports satisfy the conditions through order p about 40 (order 33) and 65 (order 34) orders of magnitude better
than the archives, at the level allowed by 150 printed digits and coefficients up to 5.6e34. If the certified systems
were not exactly the order conditions of the construction, the exact points would show defects no smaller than the
archives'. This is supporting evidence only; the proof is Section 2.

## 5. Files

- `code/`: `env.sh` (workstation environment), `make_run_keep.sh`, `controls.sh` + `ctl_patch.py` (negative controls and the
  full `exact_opening.py` runs), `trees_all.sh` (forest tests), `files_check.py` (exact layout and distance check, laptop).
- `logs/`: `run_unmodified.log`, `run_keep.log` (reproduction), `controls.log`, `forest_new.log`, `forest_old.log`,
  `files_check.log`. Paths in the logs are abbreviated (WORK = workstation scratch folder).
- `cgpt_exact33-34.sha256`: hashes of the checked input folder.

Reproduce (workstation, in a folder WORK holding a copy `repo/` of `cgpt/`, `realization/`, `search/solutions/`):
`. code/env.sh; sh repo/cgpt/exact33-34/run.sh`; `sh code/make_run_keep.sh; KEEPDIR=$PWD/keep sh run_keep.sh`;
`sh code/controls.sh`; `sh code/trees_all.sh new`, `sh code/trees_all.sh old`.
