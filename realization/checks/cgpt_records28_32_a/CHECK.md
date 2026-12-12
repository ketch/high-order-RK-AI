# Check A of `cgpt/certify-records-28-32/`: exact versions of the record tableaux at orders 28, 31 and 32

Date: 2026-12-12. Independent checker A (focus: certificate logic and reproduction), reporting to the realization supervisor.
Checker B works independently; no coordination. `cgpt/` was not edited; everything ran on scratch copies.
Labels: [P] proved (by hand, here or in the cited note); [X] exact computation; [I] interval (ball) arithmetic;
[N] numerical; [Q] quoted (location given); [H] judgment.
Notation: p = classical order, K = grade of the top stages of the predictor, n = K+1 = dense order of the predictor,
e = degree of the correction, I = number of chain nodes, g = number of marks, J = integration from 0, P_j = polynomials of
degree <= j, E_x / I_x = evaluation at x / integral over [0, x]. "Live" stages of a seed: those outside the set Z of stages
with weight 0 (the "dead" stages); t_1, t_2: the two error profiles of a seed (lowest-degree stage errors on the live stages).

## Verdicts

| new tableau (`search/solutions/`) | archive | verdict |
|---|---|---|
| `s88_p28_exactb28w_1.txt` (88 stages) | `realization/moderate/explicit13/methods/erk28_88_a.txt` (removed 2026-12-12; see realization/cleanup/METHODS.md) (FINDINGS 156) | **holds** [P, I, Q], with the corrections below |
| `s107_p31_exactj31P_94.txt` (107 stages) | `realization/moderate/explicit13/methods/erk31_107_a.txt` (removed 2026-12-12; see realization/cleanup/METHODS.md) (FINDINGS 162) | **holds** [P, I, Q], same |
| `s115_p32_exactZ32s_120.txt` (115 stages) | `realization/diag32/methods/erk32_115_Z32s_120d.txt` (removed 2026-12-12; see realization/cleanup/METHODS.md) (FINDINGS 193) | **holds** [P, I, Q], same |
| `s115_p32_exactZ32s_231.txt` (115 stages) | `realization/diag32/methods/erk32_115_Z32s_231d.txt` (removed 2026-12-12; see realization/cleanup/METHODS.md) (FINDINGS 193) | **holds** [P, I, Q], same |

For each of the four, there is an explicit Runge-Kutta tableau with real algebraic coefficients and classical order exactly
p (28 with 88 stages, 31 with 107, 32 with 115 twice). Its distance from the archived decimals, max |u - v| / max(1, |v|),
is below 6.2e-68 (order 28), 2.2e-67 (order 31), 2.1e-59 and 5.0e-46 (order 32, lines 120 and 231) [I in ChatGPT's code;
X here on the printed midpoints, `code/files_check.py`]. The printed midpoints are within 1e-131 (order 28) and 1e-88 (the
others) of the exact coefficients, relative to max(1, |midpoint|) [I]. The order-29 and order-30 rows of ChatGPT's table
are the project's earlier certificates (FINDINGS 191, 190), not new claims; I only reran `check_bush.py` on them.
**Reproducibility needs a commit of three untracked inputs outside the new folder** (correction 2); without them `run.sh` fails in a clean checkout.

## 1. Reproduction [I]

- Scratch copy of `cgpt/`, `realization/`, `search/solutions/` on the workstation, FLINT 3 from an existing
  prefix (`code/env.sh`: `PKG_CONFIG_PATH`, `LD_LIBRARY_PATH`, as for the exact33-34 check), Python 3.12, 16 GB
  virtual-memory cap per job. SHA-256 of the checked input folders: `cgpt_inputs.sha256`.
- **Environment change needed:** the first run failed at once (`logs/run_records_unmodified_try1_nogit.log`):
  `cgpt/certify-28-30/predict.py`, which `predictor.py` imports, runs `git ls-files --error-unmatch` on its two data files
  (`realization/moderate/explicit12/data/k12_W4a4.json`, `realization/moderate/explicit4/data/pr_s25_p14_minerr.txt`) and
  stops outside a git checkout. I made the scratch copy a git repository that tracks these two files (`git init; git add`
  of the two paths). No other change. No wall-time limit was raised: the slowest case took 13.8 s of the 58 s allowed by
  `run.sh`, the largest resident set 280 MiB (of 820 MiB allowed).
- `sh cgpt/certify-records-28-32/run.sh` (unmodified, all of 28 31 32; `logs/run_records_unmodified.log`): exit status 0,
  "Verified every coefficient" for all four files, wall time 1 min 33 s, peak resident memory 286 MB.
- All 230 lines of numbers in ChatGPT's `logs/order28.log`, `order31.log`, `order32.log` (Krawczyk radii, defect norms,
  displacements, residuals, fit errors, Lemma-D minors, (H3) quantities, bushes, distances) are reproduced exactly (sorted
  comparison; only one timestamp differs).
- Kept work folder (`run_keep.sh` = `run.sh` with the mktemp/trap lines replaced by `$KEEPDIR`, `code/make_keep.sh`;
  `logs/run_records_keep.log`): the regenerated `*-box.json` and `*-chart.json` of all seven systems are byte-identical to
  `cgpt/certify-records-28-32/certificates/`, and the four exports to `tableaux/`.
- **From scratch** (`code/regen.sh`, `logs/regen.log`): ChatGPT's programs in the modes slice, refine, box, output/join, with
  no stored chart or box (run.sh only replays stored ones). All 14 certificate files and all 4 exports come out
  byte-identical. So the stored certificates are what the programs produce, on this machine too.
- **exact33-34 after ChatGPT's changes of today** (`common.py`: new optional arguments `slice_bits`, `wide_qr`;
  `correct.py`: a branch for the three new archive names, radius 1e-100 for them; `forward.py`, `predict.py`: K = 15 and
  `count = w - 1` for `k15_recovered`; diff read in full): `sh cgpt/exact33-34/run.sh` unmodified
  (`logs/run_exact3334_unmodified.log`): exit status 0, "Verified every byte" for all five files of FINDINGS 219, and all
  309 lines of numbers identical to the log of the first check (`../cgpt_exact33_34_a/logs/run_unmodified.log`). For the old
  names every changed line reduces to the old code (count = w - 1 = 6 there; defaults unchanged). The changes did not affect
  the exact33-34 results.

## 2. What is certified, and whether the equations are the right ones

### 2.1 Krawczyk tests, squareness, slicing, uniformity [I, P]

The test is `common.isolate` (read in full in the first check; unchanged except the two optional arguments): center x0
(decimal strings, exact rationals), box B = x0 + [-r, r]^n, Y = midpoint inverse of the Jacobian at the center (dyadic),
L = upper bound of ||I - Y F'(B)||_inf, E = upper bound of ||Y F(x0)||_inf, accepted iff L < 1 and E + rL < r (certainly
less, `arb_lt`). Then B contains exactly one zero of the sliced system [P, standard]. All seven systems pass:

| system | equations = active coordinates | fixed coordinates | r | L | E |
|---|---|---|---|---|---|
| pred28 (order-28 predictor) | 15 | 4 | 1e-210 | 3.3e-112 | 1.0e-324 |
| pred31 (order-31 predictor) | 15 | 20 | 1e-210 | 1.9e-31 | 3.7e-257 |
| k15_recovered (order-32 predictor) | 70 | 110 | 1e-190 | 2.8e-147 | 4.2e-398 |
| b28w_1 (correction) | 210 | 118 | 1e-100 | 4.9e-61 | 9.7e-280 |
| j31P_94 | 271 | 154 | 1e-100 | 2.9e-36 | 1.0e-161 |
| Z32s_120 | 271 | 155 | 1e-100 | 1.4e-37 | 5.4e-255 |
| Z32s_231 | 271 | 155 | 1e-100 | 7.8e-36 | 1.5e-212 |

- **Squareness** (number of equations = number of active coordinates) is not asserted by `isolate` (correction 3). I
  checked it by an instrumented run (`code/ctl_patch.py`, printed and asserted in every box run of `logs/controls.log`):
  all seven are square (15, 15, 70, 210, 271, 271, 271), as the README table says.
- **Uniformity in the exact inputs.** In mode `box` the input balls are set before F(x0) and F'(B) are evaluated
  (`noise`): for pred28/pred31, the seed nodes, weights and both error profiles as balls (`set_inputs`); for the
  corrections, the predictor mark ratios as balls (`parameter_box`, radii 2.2e-308, 7.9e-206, 8.8e-336). So E and L bound
  the quantities for every choice of inputs in their balls, in particular for the exact ones. The k15_recovered system has
  no inexact input (its base rows are E_0, E_1 and the moments 1/(i+k+1)); the order-18 seed enters only in `forward.py`.
  The opening enters as balls of exact algebraic numbers (number field checked exactly, Section 2.5).
- **Frozen choices.** Pivot columns, gauges (old-row components and one scale per stage, 105- or 145-digit rationals),
  fit minors and Lemma-D monomials come from the chart files, so F is one fixed rational function on the whole box; all
  divisions and solves fail if a pivot contains 0.
- **Slicing.** Fixed coordinates are exact decimal rationals recorded in the certificate. Any values are admissible for an
  existence statement; uniqueness holds only on the slice, as the README says [P].
- **Negative controls** (mine; `code/controls.sh`, `code/ctl_patch.py`, `logs/controls.log`; 57 runs): unchanged, all seven
  pass, and they also pass with larger radii (1e-180, 1e-170, 1e-90; pred31 then has L = 0.19). Rejected, in all 43 cases: 1e-40 added
  to the first, a middle or the last equation (every system); an active center coordinate moved by 5 radii (every system,
  two coordinates for the predictors); 1e-60 added to profile t_1 at one live seed stage (pred28, pred31, two stages each);
  1e-60 added to the first or fourth mark ratio (every correction). Each rejection is the Krawczyk assertion (E + rL >= r
  printed). ChatGPT's own "control" (first equation shifted by 1e-30 excludes 0 on the box) only shows that the range
  enclosure is narrow (correction 4).
- [H] The pred31 test has little margin in L (1.9e-31 at r = 1e-210, 0.19 at r = 1e-180): the sliced Jacobian is badly
  scaled. This does not affect validity.

### 2.2 The order-28 and order-31 predictors (`predictor.py` + `cgpt/certify-28-30/predict.py`) [P, I, Q]

Structure (from the data files, the code and the logs; all agree with the archive headers, FINDINGS 156 and 162):

| | order 28 | order 31 |
|---|---|---|
| seed | 25 stages, order q = 14 (`s25_p14_minerr`, exact version of `cgpt/certify-26-27`, `seed27.json`) | 31 stages, order 16 (`s31_p16_first`, enclosure = first 31 rows of `realization/certify28/data/pred28_exact.json`) |
| dead stages Z (1-based) | 2-7 | 2-8, 11 |
| live error valuation v, profiles | 6; t_1, t_2 from `seed27.json` | 7; two of the columns A^(7-k)(A c^(k-1) - c^k/k), 2 <= k <= 7 |
| predictor data | `realization/moderate/explicit12/data/k12_W4a4.json` (K = 12, w = 4) | `realization/moderate/explicit7/data/k14_E1.json` (K = 14, w = 6) |
| new stage orders | 9, 10, 10, 11, 11, 11, 12, 12; top 12, 12, 12 | 10, 11, 11, 12 x3, 13 x5; top 14 x5 |
| marks (evaluation stages, order K+1) | 3 + 1 (last mark 0.19948817...) | 5 + 1 (last mark 0.48678894...) |
| stages | 25 + 1 + 11 + 4 = 41, dense order 13 | 31 + 1 + 16 + 6 = 54, dense order 15 |
| equations | 3 products x 5 grade-12 rows = 15 | 3 x 5 grade-14 rows = 15 |

What I checked:
1. **Linear conditions are built into the parametrization**, so only the product equations remain [P, by reading]. An
   ordinary stage's functional is f = (fixed rational combination of the older rows of the same order) + (combination of a
   basis of the annihilator of J U + (t - y) U modulo the older rows), U = kernel of the rows of order >= h-1 on P_(h-1);
   then f J and f((t - y) .) lie in that span on P_(h-1) (duality). A top stage is I_x + combinations of I_(x_i), E_(x_i) of
   earlier marks, whose coefficients are fixed by a square solve (`assert len(B)==len(constraints)`). The last integral
   I_(x_last) is in the span exactly when (J u)(x_last) = 0 for the single kernel generator u on P_K; `predictor.py` isolates
   this root by a one-dimensional interval Newton step (N(X) = c - (Ju)(c)/u(X) inside X, X of radius 1e-80, with the
   coefficients of u as balls over the whole certified box), which also certifies u(x_last) != 0, i.e. a simple root.
2. **Product conditions** [P]. Lemma A' (`realization/checks/order22_exact/CHECK.md`, Section 3, one profile) with two
   profiles: if on the support of the rows e_s = h^v (t_(1,s) D_1 + t_(2,s) D_2) + O(h^(v+1)), a row of order j <= 2v-1
   needs nothing beyond (R1), (R2), and a row of order 2v = K is a k-row of order K iff r(t_a t_b) = 0 for 1 <= a <= b <= 2
   (third part of Lemma 0: (h^(K+1)/2) sum_(a,b) r(t_a t_b) f''(D_a, D_b); the next terms have valuation >= K+2).
   New stages extend the profiles by t_new = m t / z (z e_new = m e + r e, r e = O(h^(j+1)), j >= v). The code does exactly
   this: profile extension before the row is formed, the new stage's own entry included, the three products of the five
   grade-K rows as equations (`if h==K and not shared`; `shared` is False here because `sys.argv[1]` is the work folder).
   Rows of order <= K-1 are used as multiplication predecessors only up to order K-1, where 2v >= j+1 holds; grade-K rows
   are never multiplication predecessors (the marks have m' = 0). The seed rows E_0, E_1, b C^k have their orders from the
   seed's classical order q; they never enter the product equations, correctly.
3. **Dead stages** [X by code]. Every multiplication predecessor is exactly zero on the dead stages (`h[i].is0()` asserted,
   exact zeros: the seed weights there are exact zeros, see 4), so dead stages, whose errors have low valuation, never enter
   m'; they may enter integration rows, which is allowed.
4. **Seed hypotheses** [Q]. Order 28: on the exact 25-stage seed the stage errors through degree 5 vanish off stages 2-7,
   the degree-6 errors there are in <t_1, t_2>, and b = 0 on stages 2-7 (`cgpt/certify-26-27/README.md`, "The order-14
   seed"; checked in `realization/checks/orders26_27_exact/`, FINDINGS 159; `seed27.json` holds the certified enclosures, with
   exact zeros). Order 31: on the exact order-16 seed, b = 0 on Z, F_6 is in K^Z and F_7 = K^Z + <t_1, t_2>
   (`realization/checks/orders16_21_exact/CHECK.md`, lines 35-36), and by the all-tree lemma (`realization/one_more/order16_31/NOTES.md`
   Sec. 5, rederived in that check, line 41) the stage vector of every forest with k <= 15 vertices is kappa c^k + d with d
   in H_k = F_k for k <= 13. So every stage error of degree <= 6 vanishes on the live stages and every degree-7 error there
   is in a space of dimension <= 2. Each column A^(7-k)(A c^(k-1) - c^k/k) is in F_7 (its polynomial is
   J^(7-k)(J t^(k-1)) - J^(7-k) t^k / k = 0) [P], and the code certifies a nonzero 2 x 2 minor of the two chosen columns on
   the live stages [I]; so they span that space and the equations r(t_a t_b) = 0 are the right ones (any basis gives the same
   conditions) [P]. The enclosure in `pred28_exact.json` is the checked, corrected one (FINDINGS 174, `realization/certify28/NOTES.md`
   Sec. 5.7).
5. **Dense order** [P, I]. The rows of order >= K are E_0, E_1, b, bC, the five grade-K rows and the 4 (6) marks: 13 = K+1
   (15 = K+1) functionals, and `combo` certifies a square nonsingular minor on P_K, so they span all of P_K^*. All are
   k-rows of order K (E_1: v >= q+1; b, bC: classical order q; grade-K rows: item 2; marks: v >= K+2 by Lemma A with
   m' = 0, then Lemma 0). Lemma B gives dense order n = K+1 (13, 15).
6. **Assembly** (`predictor.py`, mode `output`): moments by the mean-value form F(c) + F'(B)(v - c) (a valid enclosure);
   every tableau row by Lemma A, (g + mA)/z with z certified nonzero and every node difference in m certified nonzero; row
   sums equal the nodes (consistency, all balls contain 0). Overdetermined fits use a regular square minor after exact
   membership is known from items 1 and 5; the remaining residual balls only contain 0, which is a consistency check.

### 2.3 The order-32 predictor `k15_recovered` (`recover32.py`, `predict.py`, `forward.py`) [P, I, Q, N]

**What is recovered, and from what.** The search inputs of FINDINGS 193 (`k15_s39_1.json`, `Z32s_LINE.json`) are not in the
repository. `recover32.py` reconstructs them [N] from the archived 115-stage tableaux (110 digits):
- `first` (from line 231 only): divides the first 61 rows by a = c_40 (the seed endpoint), takes the six marks
  c_56..c_61 / a, and for each of the 15 new predictor stages (40-54, orders 11, 12 x2, 13 x3, 14 x4, 15 x5, hard-coded)
  solves the linear equations A_i = g + mA, 1 = f(1) + sum m_j for the moments f of the stage functional (terminal
  coefficient z = 1, pivots chosen on the scaled equations). Output `k15_recovered.json` in the search layout (K = 15,
  q = 18, w = 6).
- `second` (separately for lines 120 and 231): with the exact opening, d from the second opening node, the reflected tail,
  the generalized weights, the 30 stage orders read from `realization/diag32/logs/Z32s_LINE.buildd.log`, and the same linear
  equations for the correction functionals; output `Z32s_LINE.json` (K = 15, e = 14, I = 9, op = 5).

These are Newton starts and slice values only. **Comparison with the search's own files** (workstation copies in the
`rk_diag32/data/` folder of the diag32 agent, not in the repository): same stage orders, K, q, w, e, I; nodes agree to 2.0e-101 (predictor),
1.4e-80 and 8.3e-78 (corrections); marks to 1.0e-101; d to 4e-90 and 5e-86; chain nodes to 1.2e-82 [N]
(`code/compare_recovered.py`, `logs/compare_recovered.log`). So the certified
system is the search's recipe, and the predictor is the same for both lines (both carry the marks of `k15_s39_1`, as
`realization/diag32/NOTES.md` says). The final result does not depend on the recovery: the certified tableau is compared
with the whole archive file.

**The predictor proof.** `predict.py` (checked in the first exact33-34 check for K = 16, 17, six top stages) with K = 15,
count = w - 1 = 5: ten ordinary stages (orders 11-14), five top stages T_5..T_1 of order 15 (T_1 at node x_1, its
multiplication condition omitted because I_x((t - x)u) = -I_x(Ju) [P]), and one equation for the sixth integral; 70
equations, square [I]. Lemma D hypothesis (a) holds since all degrees are <= K+1 = 16 < q = 18 [P, as in the first check,
item 2.2.2]. `forward.py` (n0 = 39, q = 18, dead stages 2-14, K = 15): 39 + 1 + 15 + 6 = 61 stages; 16 rows of order >= 15
(E_0, E_1, b, bC, bC^2, five T stages, six marks), certified independent on P_15: dense order 16 [P, I]. Valuation: the
order-18 seed has v >= 9 off stages 2-14 [Q: `realization/checks/orders18_19_exact/CHECK.md`], so 2v = 18 >= j+1 for every
order j <= 16 used; no product equations are needed, and the multiplication predecessors vanish exactly on stages 2-14
(asserted). The seed is rebuilt from the order-14 and order-16 enclosures by `cgpt/order33/seed18.py` (the program of the
exact33-34 certificate; its two Krawczyk tests pass again, `logs/run_records_unmodified.log`).

### 2.4 The corrections (`correct.py` = unchanged `realization/certify30/cert2.py` + `common.isolate`) [P, I, X]

`correct.py` runs the unchanged `cert2.py` (the program of FINDINGS 174, 190, 191, checked twice each) for the system and the
join, with only its Krawczyk block replaced by `common.isolate` and the 200-word [N] test removed (as in the first check).
For the new names it reads `realization/moderate/explicit13/data/{b28w_1, j31P_94}.json` (committed search data; source
lines `b28w.zeros.jsonl` line 1 and `zeros.jsonl` line 94) or the recovered `Z32s_LINE.json`, and the predictor from
`pred28`, `pred31` or `pred32` (= `k15_recovered`) of this run.

| | order 28 | order 31 | order 32 |
|---|---|---|---|
| K, n = K+1, e, I, g = n+1-I | 12, 13, 13, 8, 6 | 14, 15, 14, 8, 8 | 15, 16, 14, 9, 8 |
| new stage orders | 8, 9 x3, 10 x4, 11 x4, 12 x5, 13 x7 (24) | 8, ..., 13 x6, 14 x7 (30) | same as order 31 (30) |
| correction stages: opening + new + chain | 15 + 24 + 8 = 47 | 15 + 30 + 8 = 53 | 15 + 30 + 9 = 54 |
| equations (Lemma D left out) | 210 (7) | 271 (8) | 271 (8) |
| total, p = n + e + 2 | 41 + 47 = 88, 28 | 54 + 53 = 107, 31 | 61 + 54 = 115, 32 |

The 210- and 271-equation systems are those of `cert2.py` for the words TEt (e = 13) and TEPt (e = 14), the same as at
29/94 and 30/100 (FINDINGS 191, 190). All Lemma-D minors are certified on the box (logs).

### 2.5 Openings [X]

`open.py` builds each exact opening from the hidden parameters and node order in the archive header (I compared the four
`arguments` lines with the headers: they agree, including swap = True for Z32s_120 only). Independently, the project's
`realization/checks/orders20_23_exact/exact_opening.py` on the four opening files (`logs/exact_opening.log`): quintic
irreducible, field, A z = C z, all 1023 words through length 9 exact, the row of order 9 not of order 10, U(7), U(8), U(9)
of dimensions 2, 5, 8, and the identity s b - 2 J b = L0 u + L1 s u + L2 J u, all True.

### 2.6 Theorem E and the bush [P, I]

Theorem E (`realization/nonlinear/build/NOTES.md` Sec. 3): dense order n (2.2, 2.3); the g marks are stage 1, the seed
endpoint (v >= q+1) and the K+1-order evaluation stages (v >= n+1 by Lemma A with m' = 0), distinct ((H3) line of each
log: smallest distance of two marks 0.0416 (order 28), 0.00997 (31), 0.0163 and 0.0177 (32, lines 120 and 231)); I = n+1-g matches the data (8, 8, 9); e <= n
(13 <= 13, 14 <= 15, 14 <= 16), so 2n+3 >= p+1 (at order 28 with equality, 29 >= 29); (H1), (H2) from the chain, (H3) and
the front from `cert2.py` [I]. So p = n + e + 2 = 28, 31, 32. Exactly p: (p+1) b c^p - 1 = -1.07045680415e-12 (radius 1.6e-24),
+7.07077372872e-11, +1.60754986894e-13, -1.43746704647e-14, certified nonzero [I]. The same values on the printed midpoints in
exact rational arithmetic (`logs/files_check.log`) [X], and `check_bush.py` rerun on a copy gives a log identical to ChatGPT's
`logs/bush.log` (integer intervals with the header error bounds) [I]. The two order-32 bushes have different signs, so the
two tableaux differ even up to a permutation of stages (b c^32 is permutation invariant) [P].

Real algebraic [P]: every root is a regular isolated zero (nonsingular sliced Jacobian) of a polynomial system with
coefficients that are rational or already-obtained real algebraic numbers (seed, opening field, predictor marks), the last
predictor mark is a simple root of a polynomial with such coefficients, and every coefficient is a rational function of these.

### 2.7 What each existence claim rests on

Common to all four: `common.isolate` (Krawczyk, read in the first check; reproduced and controlled here); Lemmas 0, A, B and
Theorem E of BUILD [P, checked in `realization/checks/nonlinear/`]; Lemma D [P, `realization/certify28/NOTES.md` Sec. 3,
checked in `realization/checks/certify28_b/`]; `cert2.py` (checked twice at 28/89, 29/94, 30/100); the exact openings [X, two
programs]; the interval bush [I].
- **Order 28 / 88:** the exact 25-stage order-14 seed and its error structure (valuation 6 on the live stages, two profiles,
  exact zero weights on stages 2-7) [Q: `cgpt/certify-26-27`, checked in `realization/checks/orders26_27_exact/`, FINDINGS 159];
  Lemma A' with two profiles [P, Sec. 2.2 item 2]; the pred28 certificate (15 equations) and the last-mark Newton step [I];
  the b28w_1 certificate (210 equations) [I].
- **Order 31 / 107:** the exact 31-stage order-16 seed (FINDINGS 137, `realization/checks/orders16_21_exact/`), its
  hypotheses b = 0 on Z, F_6 in K^Z, F_7 = K^Z + <t_1, t_2> and the all-tree lemma [Q, rederived in that check]; its
  enclosure in `pred28_exact.json` [Q: FINDINGS 174, corrected and checked]; Lemma A' [P]; the pred31 certificate and Newton
  step [I]; the j31P_94 certificate (271 equations) [I].
- **Order 32 / 115 (both):** the order-18 39-stage seed (`cgpt/certify-18-19`, checked in `realization/checks/orders18_19_exact/`)
  and its valuation statement off stages 2-14 [Q]; the tight-predictor argument of the first exact33-34 check (Sec. 2.2) with
  K = 15 [P]; the k15_recovered certificate (70 equations) [I]; the Z32s_120 and Z32s_231 certificates (271 each) [I]. The
  numerical recovery is not used in the proof.

Not used and not needed: uniqueness beyond the slice, the [N] tree tests, the search data.

## 3. Corrections (none changes a result)

1. **Reproduction environment.** (a) `run.sh` needs FLINT 3 through `pkg-config`; on the workstation one has to set
   `PKG_CONFIG_PATH` and `LD_LIBRARY_PATH` (`code/env.sh`). (b) `cgpt/certify-28-30/predict.py` (imported by `predictor.py`)
   insists, through `git ls-files --error-unmatch`, that its two data files are tracked by git: the replay fails in any copy
   that is not a git checkout (and would fail in the repository if those files were untracked). The README should say so, or
   `predictor.py` should not depend on it. No wall-time limit had to be raised (13.8 s of 58 s).
2. **Untracked inputs.** `run.sh` uses files that are not in git (status of 2026-12-12): `cgpt/certify-28-30/predict.py` (the
   whole folder `cgpt/certify-28-30/` is untracked), `cgpt/certify-26-27/seed27.json` (untracked; it is the output of
   `cgpt/certify-26-27/seed27.py` and was checked in `realization/checks/orders26_27_exact/`), and
   `cgpt/order14-24/interior/end_checks/limited.py` (the whole folder `cgpt/order14-24/` is untracked; the **committed**
   `cgpt/exact33-34/run.sh` uses it too). The commit of this certificate must include them. Complete list: an strace of both
   run.sh scripts (`code/files_read.sh`, `logs/files_read.txt`) shows 126 repository paths read; apart from
   `cgpt/certify-records-28-32/` itself, exactly these three are untracked; all others (data, archives, build logs,
   `cert2.py`, `ballc`, openings, seeds) are tracked.
3. **`common.py`, `isolate`:** no assertion that the sliced system is square (as noted in the first check). All seven systems
   here are square (checked); `assert len(f) == len(ids)` should be added.
4. **README, "Each root test also certifies that shifting the first equation by 1e-30 excludes zero throughout the same
   box":** this tests the width of the range enclosure, not the contraction test, and is not a control of the certificate.
   Real negative controls (43 of 43 rejected, Section 2.1) are in this check.
5. **README, order-32 recovery:** it should say that the search inputs (`k15_s39_1.json`, `Z32s_LINE.json`) are not in the
   repository, that the recovery reproduces them (Section 2.3: same orders and parameters, values to 1e-77 or better), that the
   first-part stage orders are hard-coded in `recover32.py`, and that the correction stage orders are read from the build
   logs `realization/diag32/logs/Z32s_LINE.buildd.log`.
6. **README, citations for the seed hypotheses:** the "Checked seed hypotheses" link points only to the order-16 check
   (`realization/checks/orders16_21_exact/CHECK.md`); the 25-stage seed used at order 28 was checked in
   `realization/checks/orders26_27_exact/`, which should be cited. The "stage lemma with product conditions" is stated in
   `realization/checks/order22_exact/CHECK.md` for one profile; the two-profile form used here (three products per grade-K
   row) is the immediate extension (Section 2.2 item 2), as already used at order 27 in `cgpt/certify-26-27`.
7. **README, order-31 profiles:** "We take two columns from A^(7-k)(A c^(k-1) - c^k/k)" should add why they lie in the defect
   space: each is a word column with zero polynomial, i.e. in F_7 (Section 2.2 item 4).

## 4. Tree tests [N]

`realization/checks/tools/forest_random.py` (seed 7, 200 digits; all rooted trees on random elements of their spans, through
order p+2; `code/trees_all.sh`, `logs/forest_new.log`, `logs/forest_old.log`):

| tableau | new export: largest relative defect, orders 1..p | archive: orders 1..p | order p+1 (both files) |
|---|---|---|---|
| b28w_1 (p = 28) | 1.4e-134 | 1.5e-64 (80 digits) | 2.0 (fails) |
| j31P_94 (p = 31) | 3.1e-104 | 2.7e-66 | 3.6e-9 (fails) |
| Z32s_120 (p = 32) | 2.4e-118 | 3.0e-79 | 1.5e-15 (fails) |
| Z32s_231 (p = 32) | 5.2e-113 | 1.4e-75 | 7.3e-15 (fails) |

The new exports satisfy the conditions through order p 38 to 70 orders of magnitude better than the archives, at the level
allowed by 150 printed digits and the export bounds (coefficients up to 1.9e38 at order 31). If the certified systems were not
exactly the order conditions of the construction, the exact points would show defects no smaller than the archives'.
Supporting evidence only; the proof is Section 2.

## 5. Files

- `code/`: `env.sh` (workstation environment), `launch_repro.sh` (first launches), `files_read.sh` (strace list of files read), `make_keep.sh` (keep variants of both
  run.sh), `regen.sh` (from-scratch regeneration), `ctl_patch.py` + `controls.sh` (squareness, negative controls, radius
  variations), `trees_all.sh` (forest tests), `files_check.py` (exact checks on the exports, laptop), `compare_recovered.py`
  (order-32 recovered inputs against the search's files).
- `logs/`: `run_records_unmodified_try1_nogit.log` (failed first run), `run_records_unmodified.log`, `run_records_keep.log`,
  `regen.log`, `run_exact3334_unmodified.log`, `controls.log`, `exact_opening.log`, `files_check.log`, `check_bush_rerun.log`,
  `forest_new.log`, `forest_old.log`, `files_read.txt`, `compare_recovered.log`. Paths in logs are abbreviated (WORK = workstation scratch folder).
- `cgpt_inputs.sha256`: hashes of `cgpt/certify-records-28-32/` and `cgpt/exact33-34/` as checked.

Reproduce (workstation, folder WORK holding a copy `repo/` of `cgpt/`, `realization/`, `search/solutions/`, made a git
repository tracking the two files of correction 1(b), and `code/`): `export WORK=$PWD; . code/env.sh;
sh repo/cgpt/certify-records-28-32/run.sh; sh repo/cgpt/exact33-34/run.sh; sh code/make_keep.sh;
KEEPDIR=$WORK/keep_rec sh repo/cgpt/certify-records-28-32/run_keep.sh; sh code/regen.sh; sh code/controls.sh;
sh code/trees_all.sh new; sh code/trees_all.sh old; sh code/files_read.sh`.
