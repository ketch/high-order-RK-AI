# Check A: ChatGPT's exact explicit RK methods of orders 39 (172 stages) and 40 (180 stages)

Date: 2026-12-12. Checker A (arguments and reproduction), reporting to the realization supervisor. Another checker (B)
works independently; there was no coordination. Not peer reviewed, not formalized.

Checked: `cgpt/order39-40/` (README.md, build.py, pencil.py, seed.py, audit.py, run.sh, chart39.json, chart40.json,
verify.log), the code they run or import (`cgpt/exact33-34/` common.py, matrix.c, seed20_prep.py, open.py, seed20.py;
`realization/checks/orders20_23_exact/ballc.py`; the join body of `realization/certify30/cert2.py`;
`cgpt/certify-records-28-32/check_bush.py`; `cgpt/order14-24/interior/end_checks/limited.py`), and the tableaux
`search/solutions/s172_p39_exact_1.txt`, `s180_p40_exact_1.txt`. SHA-256 of the inputs: `inputs.sha256`. Nothing in
`cgpt/` was edited; all runs used a scratch copy. The 21 files that `run.sh` runs or reads directly (list traced by hand) are tracked
and unmodified in git at commit 29118e3; the folder `cgpt/order39-40/` and `s172_p39_exact_1.txt` were untracked when checked.
This builds on check A of orders 33-37 (`../cgpt_orders33_37_a/CHECK.md`), of the reduced methods 33-38
(`../cgpt_reduced33_38_a/CHECK.md`) and of `cgpt/exact33-34/` (`../cgpt_exact33_34_a/CHECK.md`), which used the same
formalism, the same `cert2.py` join and the same order-20 seed.

Labels: [P] proved (argument read and rederived here); [X] exact computation (own code, rational arithmetic);
[I] interval/ball arithmetic (the authors' certificate, rerun here); [N] numerical; [Q] quoted (location given);
[H] heuristic.

## 1. Verdicts

| order | stages | file | verdict |
|---:|---:|---|---|
| 39 | 172 = 87 + 85 | `s172_p39_exact_1.txt` | **holds** (remarks 1-5 below do not change the result) |
| 40 | 180 = 86 + 94 | `s180_p40_exact_1.txt` | **holds** (same remarks) |

Statement that holds for (p, s) = (39, 172) and (40, 180): **there is a strictly explicit Runge-Kutta tableau with s
stages and real algebraic coefficients whose classical order (all rooted trees, general nonlinear systems) is exactly p,
and every printed decimal v of a coefficient x satisfies |v - x| < 1e-200 max(1, |v|).**

What the existence claim rests on (details in Sections 2-4):
1. [Q, I] The 47-stage order-20 seed: an isolated regular zero, certified by Krawczyk tests, of the polynomial system of
   `realization/checks/orders20_23_exact/` (verdict (A) of `../orders20_23_exact/CHECK.md`, "correct, with the repair of
   Section 6"); `run.sh` reruns that certificate and exports every seed coefficient with absolute error < 1e-290 [I,
   rerun here].
2. [P] The seed's weights vanish exactly on its 17 unmarked predictor stages and all other stages have stage-error
   valuation >= 10 (support argument in `cgpt/exact33-34/README.md`, checked in `../cgpt_exact33_34_a/CHECK.md`
   item 6; rederived here, Section 3.1). The code only checks that those weight balls contain 0 and then sets them to 0.
3. [P + I] The row identity b^T A = b^T (I - C) of the seed (word argument [P]; 47 independent word columns of length
   <= 18 [I]), hence c_47 = 1 and the reversed generalized system with its word conditions through order 20 [P].
4. [P] The README constructions (predictor, adjoint, pencil, chain) as rederived in Section 3, with
   [I] ball-arithmetic certificates of every finite condition they need: nonsingular minors (so the bases, kernels and
   solves are the exact ones), nonzero inputs z of the predictor stages, separation of each new node from the nodes on
   the support of its multiplication predecessor, exact vanishing of every predictor multiplication predecessor on the
   17 unmarked seed stages, full degree-17 and degree-18 rank of the predictor, the 15 pencil roots (Section 2),
   nonzero F_m coefficients, full degree-(e-1) and degree-e rank of the adjoint, all components of the terminal row
   nonzero, all reflected nodes separated from the marks (H3), distinct marks.
5. [Q] Lemmas 0, A, B and Theorem E of `realization/nonlinear/build/NOTES.md` (checked in
   `realization/checks/nonlinear/CHECK.md`), and the Theorem E assembly in `realization/certify30/cert2.py` (checked
   twice at orders 28-30 and used in `cgpt/exact33-34/`), executed unchanged on the new inputs.
6. [I] Order not p+1: the normalized bush defect (p+1) b^T c^p - 1, c = A1, of the exact tableau lies in
   [-6.707310732474538628892e-11 +/- 2.92e-33] (p = 39) and [2.784301504826974470370e-8 +/- 5.67e-31] (p = 40),
   certified twice: in `build.py` on the exact (ball) tableau, and in `audit.py`/`check_bush.py` from the printed
   decimals and the 1e-200 bound with integer endpoints.

Order >= p is **not** certified by any interval computation: `check_bush.py` only shows that the bush defects of orders
1..p of the printed decimals have enclosures containing 0 (consistency), and the series tests are numerical. Order >= p
is Theorem E applied to the exact tableau, whose hypotheses are items 1-4.

### Numbered corrections and remarks (none changes a result)

1. **Remark: what the replay's audit certifies.** The README's replay paragraph says the integer interval calculation
   "encloses every bush residual through the advertised order and separates the next one from zero". Correct, but only
   the second part is a proof (order not p+1); the enclosures through order p contain 0 and prove nothing about the
   order. The proof of order >= p is Theorem E (item 5 above). Suggest saying so in one sentence.
2. **Remark: parts of the exact specification are only in the code.** The README says the coefficients are specified
   by the seed, rational operations and the pencil roots. The rational data that fix the tableau are written only in
   `build.py`: the nodes (3 + 37i mod 89)/97 and weights (1 + ((17+i)(j+1)^2 + 19j) mod 101)/97 of the generic stages,
   the predictor preparation nodes (7 + 31m mod 83)/101, the base-row node 61/103, and the chain nodes (the README lists
   them). The README's description is correct; a reader who wants the exact tableau needs `build.py` and the charts
   (the README links them).
3. **Remark: the saving claimed for variable preparation nodes is not demonstrated by the replay.** "Allowing the
   preparation nodes to vary saves one stage per method against the same construction with fixed rational preparation
   nodes." The counting argument holds [P]: at preparation m the integration conditions have rank dim U_{e-1} = m on 2m
   options (Section 3.3), so with a fixed node the 2m conditions on the 2m-1 free coefficients would be overdetermined,
   and one more generic row of degree e-1 would be needed (as for the non-`tight` variants of
   `../cgpt_reduced33_38_a/CHECK.md`, Section 3.2). No fixed-node tableau was built here or by the authors.
4. **Remark: abscissae outside [0, 1] and near-coincident nodes.** The README makes no claim about the range of c.
   For order 40 the last pencil (size 1) has the root 89.3866... in reversed generalized coordinates, so the
   corresponding stage has the physical abscissa 1 - (23/25)(89.3866...) = -81.24 (Section 4 gives the range of c of
   both files). For order 39 the size-5 pencil root 0.31958762278... lies 6.1e-9 from the node 31/97 of the last
   generic adjoint stage (my replay; the ball code certifies only that the two differ, which suffices). Such near
   coincidences are a plausible source of the large coefficients (max |a_ij| 1.49e54 and 5.20e89) [H, not tested].
5. **Remark: has0 checks are consistency checks.** In `System.express` the unused equations of the overdetermined
   solves are checked only with ball `has0`. Their exactness follows from the [P] duality argument (a functional that
   vanishes on U_k lies in the span of the available functionals of degree k), and for the predictor I verified every
   one of them exactly in rational arithmetic (Section 3.2, `code/mirror.py`). The README's sentence "A basis computed
   by an invertible minor enforces these as exact linear identities" refers to the predecessor conditions imposed on
   the new functional, which are indeed solved exactly; it is correct as stated.

## 2. Reproduction [I]

Workstation (Python 3.12.3, SymPy 1.12, mpmath 1.2.1, NumPy 1.26.4, SciPy 1.11.4, FLINT 3.6 from an existing prefix
made visible to pkg-config with `PKG_CONFIG_PATH`/`LD_LIBRARY_PATH`), one process per core, 16 GB virtual-memory cap,
scratch copy of `cgpt/`, `realization/`, `search/solutions/` (inputs identical to `inputs.sha256`).

| run | result | longest step | whole run | log |
|---|---|---|---|---|
| `sh cgpt/order39-40/run.sh 39`, unmodified | "Verified every byte of s172_p39_exact_1.txt"; every line of the log equals the first 156 lines of `verify.log` (timing lines excluded) | 13.1 s (seed certificate `joint20.py`); `build.py` 8.7 s | 35 s, 99 MB | `logs/run39_unmodified.log` |
| `sh cgpt/order39-40/run.sh 40`, unmodified | "Verified every byte of s180_p40_exact_1.txt"; seed part and order-40 part of the log equal `verify.log` (timing lines excluded) | 13.1 s; `build.py` 9.6 s | 37 s, 101 MB | `logs/run40_unmodified.log` |

The 58 s per-step limit of `limited.py` did not have to be raised (unlike the order-36, 37 and 38 runs of earlier
checks, which used SymPy matrix inversion; this construction does not). `verify.log` was produced by one run with both
orders; I ran the two orders separately, so the seed steps ran twice, with identical output.

**What the [I] certificates certify** (read in the code; ball arithmetic of `ballc.py`/`ballc.c`: FLINT arb with
outward rounding; `X(...)` raises when a division's divisor ball contains 0; `solve` raises when a pivot ball contains
0; `is0` means the ball is exactly 0 with radius 0):
- *Seed.* `joint20.py`, `pred20.py` (via `seed20_prep.py`), `open.py` (exact opening from `opening5.py`) and
  `second20.py` (via `seed20.py`) rebuild and certify the 47-stage order-20 seed (Krawczyk tests at radii 1e-87,
  1e-400, 1e-72, 1e-300, all passed; order exactly 20 by 21 b c^20 - 1 = 4.274e-9 != 0). `seed20.py` asserts that every
  exported decimal is within 1e-290 of the certified ball. That this zero is an RK method of order 20 is the cited
  check [Q, item 1 of Section 1].
- *Word minor* (`seed.py`): 47 word columns w(A,C)1, |w| <= 18, built in ball arithmetic from the seed balls (each
  printed coefficient widened by 1e-290), reduced by Gaussian elimination with every pivot certified to have absolute
  value > 1e-70. Since the same elimination with the same pivot positions works for the exact seed, the 47 exact
  columns are linearly independent. b_47 is certified nonzero.
- *Construction* (`build.py`): every operation is in ball arithmetic; every selected minor is solved with certified
  pivots; every kernel is computed from a certified nonsingular minor (so kernel dimensions are exact); all index
  choices come from the archived charts, which are consumed completely (`assert not CHART`). Hence one exact real
  algebraic tableau is defined, and the computed balls contain it.
- *Pencil roots* (`pencil.py`): for each preparation, the derivative of det(L - xT) is certified nonzero on the
  interval of radius 1e-19 (+ the center's rounding) around the archived center, so there is at most one root there;
  a scalar interval Newton step on a box of radius 1e-600 maps into that box (existence of a root, for every value of
  the earlier roots and other data within their balls) and stays within 1e-19 of the center. The root ball is then used
  for everything after it, and is certified different from every earlier node.
- *Hypotheses* listed in item 4 of Section 1 (all asserted in `build.py`, `pencil.py` and the `cert2.py` join body).
- *Output.* `build.py`: max scaled export error 1.66e-208 (p = 39) and 6.31e-213 (p = 40), below the stated 1e-200;
  the bush defect of order p+1 excludes 0. `audit.py` (`check_bush.py`): the same defect from the printed decimals
  with the 1e-200 bound, integer endpoints, excludes 0 with the stated sign.
- *Not proofs:* the `has0` checks in `express` (remark 5); the series test in `audit.py` [N].

## 3. The arguments [P]

Notation as in `realization/nonlinear/build/NOTES.md`: P_j polynomials of degree <= j; E_x f = f(x); I_x f =
int_0^x f; J integration from 0; a row of "degree" (order) j represents a functional on P_j; U_j = common kernel in
P_j of the available functionals of degree >= j; n = dense order of the predictor (19), e = degree of the adjoint,
g = number of marks, I = n + 1 - g the chain length, h = number of preparations; c_* = number of interior marks.

### 3.1 The seed in both orientations

- *Forward rows.* E_0 (stage 1, valuation infinite, good of every order), E_1 (the appended output stage, valuation
  >= 21, good of order 20 by Lemma 0), and b^T C^k with functional f -> int_0^1 t^k f, order 19 - k. (R1) is the bushy
  conditions. (R2): b C^m e has valuation >= 20 - m, since its coefficient of h^{|t|} is the defect of the tree
  [tau^m, t] of order |t| + m + 1, which vanishes for |t| + m + 1 <= 20 (gamma([tau^m, t]) = (|t| + m + 1) gamma(t)).
  (R3): the support of b avoids the 17 unmarked predictor stages and every other stage has valuation >= 10, so
  2 v >= 20 >= (19 - k) + 1. [P]
- *Support.* [P, rederived] In the seed's own Theorem E construction the coefficient of an unmarked predictor
  derivative in V = Y' + F_pi is P_j - (interpolant of P_j at the 5 marks) = pi r with deg r <= 3; its output weight
  is int pi r - sum_s b2_s rho_s r(X2_s) = 0 by the chain moments b2 X2^i rho = <pi t^i> (i <= I + e). The 5 marks
  have valuation >= 10 (dense order 9), the 25 correction stages too (w = O(h^10)). Same as
  `../cgpt_exact33_34_a/CHECK.md`, item 6.
- *Row identity.* [P] For |w| <= 18 and u = w(J,t)1: b^T A w(A,C)1 = int_0^1 Ju and b^T C w(A,C)1 = int_0^1 t u
  (trees of order <= 20), and int_0^1 Ju = int_0^1 (1 - t) u by parts. So b^T(A - I + C) annihilates the 47 columns,
  which are independent [I]; hence b^T A = b^T (I - C). Its last entry: 0 = b_47 (1 - c_47) with b_47 != 0 [I], so
  c_47 = 1 (used in `System` as `c[0] = 0` after a `has0` check).
- *Reverse.* [P] A_* = P A^T P, C_* = I - PCP, z_* = Pb (the code's indices agree: `A[n-1-j][n-1-i]`,
  `c = 1 - c[::-1]`, `z = b[::-1]`, output row of ones). A_* z_* = P A^T b = P (I - C) b = C_* z_*.
  1^T w(A_*, C_*) z_* = b^T w^R(A, I - C) 1, which for |w| <= 19 expands into trees of order <= 20, so equals
  int_0^1 w^R(J, 1 - t)1 = int_0^1 w(J,t)1 by the pairing <f, g> = int_0^1 f(t) g(1-t) dt (J self-adjoint, t adjoint
  to 1 - t). So in the reversed system 1^T C_*^k has order 19 - k with functional int t^k (the same list of functionals
  as forward), the appended stage (row of ones, z = 1, c = 1) is E_1 of order 20, and stage 1 (c_* = 0, z_* = b_47 != 0)
  gives E_0 of every order. Only linear word conditions are needed in the adjoint, since Theorem E uses it as a linear
  system.
- [N] `code/reflection20.py` on the exported seed decimals: see Section 4.

### 3.2 The dense-order-19 predictor

- [P] A stage of degree k with functional f and node x is admissible iff f(J.) and f((t-x).) on P_{k-1} lie in the
  span of the available functionals of degree >= k-1, i.e. iff f vanishes on J U_{k-1} and (t-x) U_{k-1} (finite
  dimensional duality). `build.py` represents them by `express` and builds the stage by Lemma A in generalized
  coordinates: z_s = f(1) + m z, row g + m A, signed row delta_s - m, m_i = v_i/(x - c_i). I checked this against
  Lemma A: with ordinary A_ij = A^gen_ij z_j / z_i, z_s U_s = f(1) y0 + g (z k) + m (z U), the ordinary statement.
- [P] Valuations: every multiplication predecessor is a combination of available rows; the code asserts it is exactly
  0 (`is0`) on the 17 unmarked seed stages, so its support has valuation >= 10; signed degrees are 12-18, and
  2 * 10 >= 18 + 1; by Lemma A all new stages keep valuation >= 10; the evaluations (m' = 0, degree 19) have
  valuation >= 20 = n + 1.
- [X] Counts (`code/mirror.py`, own exact rational replay of the functional bookkeeping, consuming the charts in the
  same order as `build.py`; logs `logs/mirror39.log`, `logs/mirror40.log`):
  - seed functionals alone: dim U_j = 2j - 21 for 11 <= j <= 19 (1, 3, ..., 17);
  - generic stages 1, 2, 3, 4, 5, 6 at degrees 12-17 (21 stages; at each, the solution space of the predecessor
    conditions is nonempty); afterwards U_11 = ... = U_16 = 0 and dim U_17 = 7, so h = 8;
  - preparations m = 8, ..., 1 at degree 18: 2 dim U_17 = 14, 12, ..., 2, 0 conditions on 2m - 2 free coefficients
    (coefficient 1 on I_{y_m}), square in every case;
  - all memberships checked in `express` hold **exactly**, including I_{y_i} for i <= 8 (triangular substitution
    through G_i and the earlier E_{y_j}, I_{y_j}), and U_18 = 0 after 8 evaluations, so the 9th and 10th (order 39)
    or 9th (order 40) integrals are available by full rank; the coefficient rows of all t^k, k <= 18, are available
    (Lemma B: dense order 19);
  - stages 48 + 21 + 8 + 10 = 87 (c_* = 10) and 48 + 21 + 8 + 9 = 86 (c_* = 9); marks 0, the seed endpoint, and the
    c_* evaluations at y_i = (2i-1)/(2c_* + 1): 12 and 11.

### 3.3 The adjoint, the pencils and the chain

- [P] psi_I(t^j) = d^{-j} int_0^1 pi(1-s) s^j ds with pi the monic node polynomial of the physical marks 0, a, a y_i
  (a = 17/19, d = 23/25): the code's `W = prod((1-x) - t)` is pi(1-t); this is the same normalization as `psis` in
  `cert2.py` (the join expects it). psi_{i-1} = psi_i((t - x_i).), F_0 = psi_0, F_i = psi_i J, chain nodes the first I
  of (3, 5, 8, 12, 15, 18, 21, 10, 16, ...)/23. Correct.
- [P] Variable-node preparation m: the 2m options F_0..F_m, psi_1..psi_{m-1}; the integration conditions f(Ju) = 0,
  u in U_{e-1}, leave an m-dimensional space spanned by f_1..f_m (certified: kernel dimension = m = dim U_{e-1}). For
  f = sum v_j f_j the multiplication conditions are f((t-x)u_i) = ((L - xT) v)_i. At a root x of det(L - xT) a
  nonsingular (m-1)-minor (certified) forces the kernel to be one-dimensional with a nonzero entry in the omitted
  column, and the vector solving the minor's equations with that entry 1 is the kernel vector (it satisfies all m
  equations because the exact kernel vector satisfies the minor's equations and is unique). Its F_m coefficient is
  certified nonzero, so G_m has coefficient 1 on F_m. Correct.
- [P] Base row F_0 + sum G_m at node 61/103 after U_{e-1} = 0 (asserted); F_0 = (F_0 + sum G_m) - sum G_m.
  Chain stage i (degree e + 1, node x_i): integration predecessor F_i = G_i - (combination of F_0..F_{i-1},
  psi_1..psi_{i-1}), all available, for i <= h, and by full degree-e rank (asserted) for i > h; multiplication
  predecessor r_{i-1} (order >= e), whose functional is psi_{i-1} = psi_i((t - x_i).). Then r_i (C_* - x_i) = r_{i-1},
  so rho C_*^i (rho = r_I) is a combination of r_I, ..., r_{I-i} with the triangular basis prod (t - x_k): order
  e + 1 for i <= I - 1 (H2) and e for i = I (H1). Full degree-e rank at the end gives the coefficient rows
  (admissible at e). Correct.
- [X, N] Counts and roots (`code/mirror.py`):

  | order | e | generic stages (degrees 12..e-1) | dim U_{e-1} before preparation m = h..1 | h | I | adjoint stages |
  |---:|---:|---|---|---:|---:|---|
  | 39 | 18 | 1, 2, 3, 4, 5, 6 | 7, 6, ..., 1 (= m) | 7 | 8 | 48 + 21 + 7 + 1 + 8 = 85 |
  | 40 | 19 | 1, 2, ..., 7 | 8, 7, ..., 1 (= m) | 8 | 9 | 48 + 28 + 8 + 1 + 9 = 94 |

  The first pencil of each order has rational data: its determinant polynomial has degree 7 (order 39) and 8 (order
  40), is squarefree and has only real roots [X, SymPy root isolation]; the archived center is one of them, and the
  nearest other root is 0.0097 and 0.26 away. The later pencils, computed in mpmath with 300 digits [N], also have only
  real roots (degree = size). All 15 roots I computed agree with `CENTERS` to between 2e-29 and 4e-24 (well inside the
  radius 1e-19); the null vectors have residual <= 1e-304 and nonzero F_m coefficients. This recomputation is
  independent of `pencil.py` (own determinant, own polynomial interpolation and root finding).
  Notable: x = 31/97 (order 39) and 23/97 (order 40), the nodes of the last generic adjoint stage, are exact roots of
  the first two or three pencils; the selected roots avoid them (remark 4).
- [P] Theorem E: n = 19 (dense order), marks distinct (certified) at stages with valuation >= 20 (stage 1, the seed
  endpoint, the evaluations), g = 12 / 11, I = 20 - g = 8 / 9 (asserted `len(marks) + I == n + 1`), e = 18 / 19 <= n,
  (H1), (H2) from the chain, (H3) certified (all rho_s nonzero and every 1 - d c_s different from every mark), all
  marks are existing stages (g' = 0). So the classical order is at least n + e + 2 = 39 / 40; the proof's condition
  2n + 3 >= p + 1 holds (41 >= 40, 41 >= 41). Totals 87 + 85 = 172, 86 + 94 = 180 [X]. The joined tableau is strictly
  lower triangular (asserted).
- [P] Real algebraic: the seed is algebraic (isolated regular zero of a polynomial system with algebraic
  coefficients [Q]); every pencil root is a simple root of a polynomial whose coefficients are rational functions of
  earlier algebraic numbers; every coefficient is a rational function of these.

## 4. Independent numerical tests [N]

Own tree test (`code/tableau_check.py`, from the earlier checks, unchanged; reads only the decimal file, exact rational
reading, elementary weights in fixed point with 2^-1600 resolution; all 200 rooted trees through order 8, and at each
order 9..p+1 five fixed shapes and 40 random trees; relative defect |gamma(t) Phi(t) - 1|; about 10-12 minutes per
file on one core; logs `logs/trees172_reflection20.log`, `logs/trees180.log`):

| file | nonzero a_ij, b_i = 0 | max abs a, b | range of c | trees | max defect through order p | min / max defect at order p+1 | (p+1) b.c^p - 1 from the decimals |
|---|---|---|---|---:|---:|---|---|
| s172, p = 39 | 14706, 34 | 1.49e54, 1.73e27 | [-0.498, 1.15] | 1640 | 9.1e-94 | 6.1e-12 / 1.1e65 | -6.70731073247e-11 |
| s180, p = 40 | 16110, 34 | 5.20e89, 2.46e24 | [-81.2, 1.15] | 1685 | 2.8e-88 | 2.0e-10 / 3.4e90 | 2.78430150483e-8 |

Both files list every entry of a strictly lower triangular tableau with the stated number of stages. Every tested tree
through order p holds to the level that the printed digits (scaled error < 1e-200) and the coefficient sizes allow;
every tested tree of order p+1 fails clearly. The bush defects from the decimals agree with the certified intervals and
with the README's table; max |a_ij| agrees with the README (1.49e54, 5.20e89). The node -81.2 is the stage of the
size-1 pencil root of order 40 (remark 4).

The authors' series test (`audit.py`: three quadratic vector fields in two unknowns, 275 digits) ran in each `run.sh`
and printed the same numbers as `verify.log` (largest scaled defect through order p 9.23e-92 and 8.50e-84; at order
p+1 at least 3.97e42 and 1.46e74).

Seed in reverse orientation (`code/reflection20.py`, own code adapted from the order-18 test of
`../cgpt_reduced33_38_a/`; seed decimals `seed20.txt` regenerated by `code/seed_export.sh` = the seed steps of
`run.sh`; fixed point with 2^-1600 resolution; log `logs/trees172_reflection20.log`):
c_47 - 1 = 4.3e-304, b_47 = 1.4356e-2; max |b^T A - b^T (I-C)| = 4.9e-301; the decimals of b are exactly 0 on the 17
unmarked stages 2-13, 15-19 (smallest other |b_j| 4.5e-10); A_* z_* = C_* z_* to 4.9e-301;
1^T C_*^j w(A_*, C_*) z_* = int_0^1 t^j w(J,t)1 for all 16,369 pairs with |w| + j <= 12 (max defect 2.4e-301) and 2,100
random pairs with 13 <= |w| + j <= 19 (6.4e-300); control |w| + j = 20: 200 of 200 random pairs fail (up to 4.2e-7).
So the reversed seed satisfies its word conditions exactly through order 20 and not beyond, as Section 3.1 says.

## 5. Not verified here

- Theorem E and Lemmas 0, A, B themselves, the order-20 seed certificate programs, and the line-by-line algebra of the
  `cert2.py` join (all quoted, item 1 and 5 of Section 1). The tree and series tests test the join and the scaling
  numerically, not with certainty.
- The claim "The project's heuristic enumeration suggests counts as low as 166 and 174" agrees with
  `realization/recipe_enum/NOTES.md` Section 9.3 (rows 39 and 40) [Q, H]; not checked further.
