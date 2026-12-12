# Check A: ChatGPT's 147-stage explicit method of classical order 36 (`cgpt/order36-gap/`)

Date: 2026-12-12. Checker A (arguments and reproduction), reporting to the realization supervisor. Another checker (B)
works independently; there was no coordination. Not peer reviewed, not formalized.

Checked: `cgpt/order36-gap/` (README.md, run.sh, replay.log), the uncommitted change of `cgpt/reduced33-38/reduce.py`
(option `pencil36`, `git diff`), `cgpt/reduced33-38/pencil.py`, `reflect.py`, `dense18.py`, `blocks.py`, `dual.py`,
`audit.py`, `series.py`, the code they import (`cgpt/order33/method.py`, `moments.py`, `seed18.py`,
`cgpt/order27/construct.py`, `export.py`, `realization/checks/order14_nonlinear/ball.py`,
`realization/moderate/explicit2/parts.py` `join`), the uncommitted change of `cgpt/certify-18-19/common.py`, and the
tableau `search/solutions/s147_p36_reduced_1.txt` (untracked). Nothing in `cgpt/` was edited; all runs used a scratch
copy on the workstation.

This builds on check A of the 148-stage method and its siblings (`../cgpt_reduced33_38_a/CHECK.md`, FINDINGS 221).
Its results on the order-18 seed certificate, the seed reflection, the 71-stage dense-order-17 predictor, the
`pencil.py` certificate logic (used there at orders 33-35) and the ball arithmetic are used here as [Q] with locations.
Theorem E and Lemmas A, B: `realization/nonlinear/build/NOTES.md` [Q, checked in `realization/checks/nonlinear/CHECK.md`].

Labels: [P] proved (argument read and rederived here); [X] exact computation (own code, rational or integer
arithmetic); [I] interval/ball arithmetic (the authors' certificate, rerun here); [N] numerical; [Q] quoted.

## 1. Verdict

| claim | verdict |
|---|---|
| 147-stage real algebraic explicit RK method of classical order exactly 36 (`s147_p36_reduced_1.txt`) | **holds** [P, I] |
| reproduction: `sh cgpt/order36-gap/run.sh` regenerates the tableau byte for byte | **holds** [I]; unmodified script, 58 s limit not reached on the workstation (longest step 18.3 s) |
| bush defect 37 b^T c^36 - 1 in (-731062271549426401, -731062271549426399) / 10^24 | **holds** [I]; the printed decimals give a value inside it [X, `audit.py`] |
| every printed coefficient within 4e-100 (scaled) of the exact one | **holds** [I] (log: 3.70e-100); the file header states the weaker 1e-65 |
| stage count 71 + 76 = 147 | **holds** [X] (tableau: 147 stages, strictly lower triangular) |

**Statement that holds.** There is an explicit Runge-Kutta tableau with 147 stages and real algebraic coefficients
whose classical order (all rooted trees, general nonlinear systems) is exactly 36, and every stored decimal x0 of a
coefficient x in `search/solutions/s147_p36_reduced_1.txt` satisfies |x0 - x| / max(1, |x|) < 4e-100 (the header
states < 1e-65). It rests on Theorem E and Lemmas A, B [Q], the order-18 seed certificate and the 71-stage predictor
[Q, previous check], the arguments of Section 3 [P, rederived here], and ball-arithmetic certificates [I] of the
finitely many rank, sign-change and nonvanishing conditions, of the coefficient enclosures and of the nonzero order-37
bush defect.

This lowers the least known number of stages of an exact explicit method of order 36 from 148 (FINDINGS 221) to 147;
the lower bound 92 is unchanged.

### Corrections and remarks

1. **No reproduction problem.** Unlike `cgpt/order38/run.sh` in the previous check, the unmodified script ran within
   its 58 s per-step limit on the workstation (Python 3.12.3, SymPy 1.12, mpmath 1.2.1, no gmpy2): longest step
   18.3 s (the `prepare` step at 5,000 bits), whole script 65 s, 56 MB peak resident memory. No change of the limit
   was needed.
2. **Wording: "recorded" brackets.** The README says the seven isolating computations "and their chosen roots are
   recorded in the replay". The replay records, per level, only the radius exponent (the bracket is
   (y - 10^-r, y + 10^-r) with r = 600, 525, 465, 405, 345, 300, 255 for m = 7..1) and a float of the node; the
   centers y are not printed. They are recomputed deterministically from the mpmath eigenvalue guesses (`pencil.py`),
   so the run is reproducible, but the brackets themselves are not recorded. Minor.
3. **Remark: header bound vs. log bound.** The header certifies 1e-65 (the program writes 65 whenever the bound is
   below 1e-65); the README's "below 4e-100" is the bound printed in the log (3.70e-100) [I]. Both are correct.
   Only these bounds are certified, not all 150 printed digits.
4. **Remark: nodes outside [0, 1] are allowed.** The prepared nodes -0.00235 (m = 2) and 1.0656 (m = 1) are nodes of
   the adjoint linear system. Lemma A takes the node x in the coefficient field without any range condition, and
   Theorem E only needs the marks distinct, (H1)-(H3), and c_s != x on the support of each multiplication
   predecessor; nothing in the argument uses c in [0, 1] (NOTES.md lines 32-37 and 66-68). Their abscissas in the
   tableau are 1 - (23/25) x = 1.00216 and 0.01969. The adjoint's nodes as a whole already lie in [-0.628, 2.086]
   (from the reflected seed and the generic rows), i.e. abscissas in [-0.919, 1.578] [N]; the whole tableau has c in
   [-0.971, 1.58] [N], the same range as the previous 148-stage method. The README makes no claim about the range of
   c.
5. **Remark: the change of `cgpt/certify-18-19/common.py`** only replaces the path of the order-18 seed file by its new
   location after the repository cleanup; the old file (`realization/moderate/explicit18two/methods/s39_p18_first.txt`
   at the commit before its removal) and `search/solutions/s39_p18_realization_first.txt` have the same MD5 [X].

## 2. Reproduction [I]

Workstation, one process on one core, `ulimit -v` 8 GB, scratch copy of `cgpt/`, `realization/`, `search/` (MD5 of
the stored tableau and of `reduce.py` equal to the repository's).

| run | result | log |
|---|---|---|
| `sh cgpt/order36-gap/run.sh`, unmodified | exit 0; "147-stage tableau reproduced byte for byte"; output identical to `replay.log` apart from timings and the temporary folder name (`diff` after removing the `case resources` and `Wrote` lines); steps 2.0, 0.7, 6.0, 18.3, 13.4, 1.6, 7.6 x 3 s | `logs/run_sh_unmodified_workstation.log` |
| same steps with a kept work folder (`code/run_keep.sh`) | byte for byte again; keeps `adj.json` (76-stage adjoint) and `predictor.json` for Section 4 | `logs/run_keep_workstation.log` |

Identical lines include the seven "Root bracket level" and "Prepared m at x" lines, "Certified adjoint with 76 stages",
"Blocks 71 76 n,e 17 17", the bush interval, "Coefficient error bound 3.6987717291301096e-100", and the three
`series.py` defect lines.

## 3. The arguments [P]

Notation as in the previous check (Section 3 there): P_j = polynomials of degree <= j; functionals on P_j are
coefficient vectors; J = integration from 0; U_j = common kernel in P_j of the available functionals of degree >= j;
psi_i, F_i = psi_i J (F_0 = psi_0), chain nodes x_i = (3,5,8,12,15,18,21)/23; e = 17 (adjoint degree), n = 17 (dense
order of the predictor), g = 11 marks, I = n + 1 - g = 7 chain stages, h = 7 preparations.

### 3.1 What changes against the 148-stage method

`reduce.py ... pencil36` (diff): one degree-16 generic row is dropped (`seq.pop()`), and the seven degree-17
preparations use the variable-node routine `pencil.choices` (`short=True`, h = `I` = 7 for e = 17) instead of fixed
nodes (7 + 31m mod 83)/101. The adjoint is built at 5,000 fractional bits and rounded outward to 2,600 bits. Everything
else (seed, reflection, predictor, base row, chain, coefficient rows, join, bush, export) is the code checked before.
The first 71 rows of `s147` and `s148` are identical (same 2,354 lines, same MD5) [X].

### 3.2 Why six generic degree-16 rows leave a 7-dimensional kernel; square pencils of size m

[X] (`code/counts_rounding.py`): the reflected order-18 seed plus endpoint supplies, at degree 16, the functionals
E_0, E_1, int_0^1 and int_0^1 t (rows of order >= 16), so dim U_16 = 17 - 4 = 13; generic rows of degrees 11-15 do
not act on P_16; six generic degree-16 rows (each a new independent functional on P_16) leave dim U_16 = 7. Each
degree-17 preparation adds one functional on P_16, so before level m = 7, 6, ..., 1 the kernel has dimension k = m.
(With seven generic rows, as in the 148-stage method, k = m - 1, and the fixed-node routine needs 2k <= 2m - 1.)
The code certifies these ranks: `MomentSystem.U` -> `nullbasis` -> `pivot_columns` asserts full rank of the
available functionals with certified pivots, so the kernel dimensions are exact [I]; `assert not S.U(e-1)` after the
seven levels.

[P] At level m the options are F_0, ..., F_m, psi_1, ..., psi_{m-1}: 2m functionals on P_17. A degree-17 stage at
node x with functional G is admissible (Lemma A, linear-system form) iff G(J .) and G((t - x) .) restricted to P_16
lie in the span of the available functionals, i.e. (finite-dimensional duality) vanish on U_16. The k = m integration
equations G(J u_i) = 0 (u_1..u_m a basis of U_16) on 2m unknowns have certified rank m (`pivot_columns`), so they
leave an m-dimensional space with basis f_1..f_m (`assert len(basis) == k`). For G = sum v_j f_j the multiplication
equations are G((t - x) u_i) = sum_j v_j (f_j(t u_i) - x f_j(u_i)) = ((L - xR) v)_i with L_ij = f_j(t u_i),
R_ij = f_j(u_i): a square m x m pencil (`left`, `right` in `pencil.py`; `inner(f, [0] + u)` is f(t u)).

### 3.3 Sign change, root, cofactor

[P, with the [I] items named] For each level:
- `assert nonzero(det(right))`: det R != 0, so q(x) = det(L - xR) is a polynomial of exact degree m in x (leading
  coefficient (-1)^m det R). Its coefficients lie in the field generated over Q by the seed coefficients and the
  earlier nodes, so each root is algebraic over that field; all nodes are therefore real algebraic numbers (the seed
  is real algebraic [Q]).
- The determinant routine `det` eliminates with pivots certified nonzero (else `NoRoot`), so the returned ball
  contains the exact determinant for every matrix in the input balls. L and R are balls that contain the exact
  values for the exact earlier choices (see the last item). The test `nonzero(low) and nonzero(high) and
  low.m*high.m < 0` at the exact rationals y - 10^-r and y + 10^-r (`Q` of a Fraction encloses it) therefore shows
  that q changes sign on that interval, and by the intermediate value theorem q has a real root x* in
  (y - 10^-r, y + 10^-r).
- `x = Q(y); x.r += Q(radius).mag()` is a ball containing the closed bracket (checked: `Q(y)` has radius 0 or 1
  unit and covers y; `Q(radius).mag()` >= 10^-r 2^P).
- `any(not nonzero(x - c) for c in system.c)`: the whole bracket is separated from every earlier node of the
  adjoint system.
- At x*, (L - x*R) adj(L - x*R) = det(L - x*R) I = 0, so each adjugate column is in the kernel. The code's column for
  index i is ((-1)^(i+j) det M(i|j))_j = (adj M)_{j i}: correct (and `det([]) = 1` for m = 1). It is evaluated on
  the ball x, so it encloses the exact column at x*. `weights = linear(column, basis)` are the coefficients on the 2m
  options; `nonzero(weights[index])` with index = m (option F_m) certifies a nonzero coefficient on F_m, hence a
  nonzero kernel vector; dividing by it gives the functional G_m with coefficient 1 on F_m.
- Then `S.stage(x, e, G_m)`: the predecessor rows of G_m J and G_m (t - x) are found by `MomentSystem.row`
  (square certified subsystem; the remaining equations are only checked with `has0`). Exactness is the argument above:
  both functionals vanish on U_16 exactly, hence lie in the span, and the square subsystem determines the unique
  coefficients. The divisions by c - x on the support of the multiplication predecessor are certified ball divisions.
- Any root in a bracket may be taken: every later computation is done with the node as the whole bracket ball, so it
  holds for each root in the bracket. Hence the seven levels define (at least one) exact real algebraic adjoint, and
  all later balls contain its values.

### 3.4 From the preparations to the adjoint (unchanged argument, [P], previous check Section 3.2)

- After the seven levels U_16 = 0 (asserted). The base row at 61/103 with functional F_0 + sum G_m makes F_0 available
  at degree 17.
- Chain stage i (degree 18, node x_i): multiplication predecessor r_{i-1} (functional psi_{i-1} =
  psi_i((t - x_i) .), r_0 = row of F_0); integration predecessor F_i = G_i - (combination of F_0..F_{i-1},
  psi_1..psi_{i-1}), all available by then (triangularity; this is where the certified nonzero F_i coefficient is
  used). So h = I = 7 covers every chain stage and the `if i > h` full-rank branch is never needed.
- r_i (C - x_i) = r_{i-1} gives (H1) for rho C^i, i <= 7, at order 17 and (H2) for i <= 6 at order 18, with
  functional psi(t^i .). (H3): `all(nonzero(v) for v in rho)` (full support) and, for every adjoint node including
  the seven prepared ones, |prod_m (1 - d c_s - m)| > 1e-38 certified. Full degree-17 rank at the end gives the 18
  coefficient rows (`coefficient_rows`: `assert len(basis) == degree+1`), i.e. the system is admissible at e = 17.
- [X] counts (`code/counts_rounding.py`): dim U_17 after the base row = 18 - 3 (E_0, E_1, int_0^1) - 7 - 1 = 7, closed
  by the seven chain stages; adjoint stages 40 + 21 + 7 + 1 + 7 = 76; total 71 + 76 = 147.

### 3.5 Theorem E and exact order

[X] n = 17, e = 17 <= n, g = 11 distinct marks (0 and (17/19) y for the predictor's ten marks; the predictor and its
marks with v >= 18 are the 148-stage method's [Q, previous check Section 3.3]), I = 17 + 1 - 11 = 7 (asserted in
`reduce.py`), order n + e + 2 = 36; the proof needs 2n + 3 = 37 >= p + 1 = 37. Theorem E gives classical order >= 36
for general nonlinear systems [P, given the [I] items]. The normalized bush defect 37 b^T c^36 - 1 (c = row sums of
the joined A) lies in the certified interval around -7.3106e-7, which excludes 0, so the order-37 condition for the
bush fails and the order is exactly 36 [I].

### 3.6 Outward rounding from 5,000 to 2,600 bits [P, X]

`rounded(v)`: with factor f = 2^2400, (center, rem) = divmod(v.m, f), radius R = ceil((rem + v.r) / f). Python's
divmod floors, so center f <= v.m < (center + 1) f and 0 <= rem < f also for negative v.m. Then
v.m + v.r = center f + rem + v.r <= (center + R) f, and v.m - v.r >= center f - v.r >= (center - R) f since
R f >= rem + v.r >= v.r. So [v.m - v.r, v.m + v.r] 2^-5000 is contained in [center - R, center + R] 2^-2600: the
rounding is outward [P]. Own test of the same formula on 66,040 cases (random at (12,4), (20,9), (5000,2600) bits and
an exhaustive grid with negative centers) [X]. Every ball that leaves the 5,000-bit phase is rounded: `S.A`, `S.c`,
`S.z`, `rho` and `H`, which are exactly the items `save_adjoint` writes and the join uses (`read_adjoint` asserts that
the file's precision equals the current one, 2,600). `ball.P` and `ball.ONE` are module globals read at each
operation, and nothing computed at 5,000 bits is cached: the seed is reloaded inside `adjoint`, the predictor balls
are read before the switch and not used in the `prepare` step. In the second `reduce.py` call the adjoint is read
from the file, so the 2,600-bit join never sees a 5,000-bit ball.

## 4. Numerical tests [N]

**Adjoint against Theorem E's hypotheses** (`code/adjoint_check.py`, own code; reads the ball midpoints of the kept
`adj.json` and the marks from `predictor.json`; fixed point at 2,600 bits; tests the scaled system (d At, d Ct) and
the row d rho against int_0^1 pi(1 - s) s^i w(J, t)1(s) ds, pi(t) = prod (t - x_i), computed in rationals;
log `logs/adjoint_check_workstation.log`):

- (L) At strictly lower triangular (exact zeros); max |At zt - Ct zt| / max(1, |At zt|) = 1.6e-175.
- (H3) min |rho_s| = 6.2e-12 over the 76 stages; smallest distance of an abscissa 1 - d ct_s to a mark 1.6e-4
  (certified > 0 in `reduce.py`). Adjoint nodes ct in [-0.628, 2.086], abscissas in [-0.919, 1.578].
- Words: all 4,094 words of length <= 11, 300 random words of each length 12..18 and 100 of length 19
  (6,294 words; 588 s on one core, 103 MB).

| test | words | largest scaled defect |
|---|---|---:|
| (H1) rho Ct^i, 0 <= i <= 7, \|w\| <= 17 | all | 5.8e-173 |
| (H2) rho Ct^i, 0 <= i <= 6, \|w\| = 18 | random | 1.7e-172 |
| admissibility: 18 coefficient rows H_k, \|w\| <= 17 | all | 1.9e-173 |
| control: (H1) at \|w\| = 18 for i = 7 | random | 1.3e-9 |
| control: (H2) at \|w\| = 19 for i = 0 | random | 3.4e-12 |
| control: H_k at \|w\| = 18 | random | 5.1e-7 |

So the stored adjoint satisfies Theorem E's (H1)-(H3) and admissibility at e = 17 to about 1e-172 (the level of the
seed widening, 1e-179, times the coefficient growth), and the controls one order beyond fail clearly. This test does
not use the construction code, only the stored balls and the marks.

**Final tableau** (`code/tableau_check.py`, copied from `../cgpt_reduced33_38_a/code/`: exact reading of the
decimals, elementary weights in fixed point at 2^-1600, all 200 trees through order 8, five fixed shapes and 40 random
trees at each order 9..37; log `logs/trees_s147_workstation.log`):

147 stages, 9,612 listed a_ij, 26 b_i exactly 0; max |a_ij| 4.19e33, max |b_i| 7.83e23; c in [-0.971, 1.58] (the
same range as the 148-stage method; the extremes come from the predictor). 1,505 trees: through order 36 the largest
relative defect |gamma Phi - 1| is 1.5e-76 (orders <= 19: <= 1.3e-100); at order 37 all 45 tested trees fail, defects
1.3e-10 to 1.3e42. Bush defects (k+1) b.c^k - 1: <= 4.3e-106 for k <= 35, -7.31062271549e-7 for k = 36 (inside the
certified interval), -1.46e-5 for k = 37. 603 s on one core, 178 MB.

Authors' `series.py` (rerun in `run.sh`, three nonlinear systems in R^3, 185 digits): relative Taylor defects
<= 2.9e-82, 3.6e-82, 5.3e-75 through order 36 and 2.0e30, 2.5e31, 6.7e35 at order 37; max |a_ij| 4.192e33,
max |b_i| 7.835e23 (identical to `replay.log`).

## 5. What the certificate does not cover, and what is not verified here

- Order >= 36 is not an interval computation over trees; it is Theorem E applied to the exact tableau, whose
  hypotheses are the certified items plus the [P] arguments. The tree and series tests are numerical corroboration.
- In `MomentSystem.row` the unused equations of an overdetermined solve, and in `parts.join` the checks against
  `TOL = 1e-38` (marks agree, interpolation corrections vanish, row sums), are consistency checks only (`abs` of a
  ball is its upper bound there). Their exactness follows from the [P] arguments (span membership; the join's algebra),
  as in the previous check.
- Roots coinciding with marks or earlier nodes: excluded for the whole bracket (separation from all earlier adjoint
  nodes in `pencil.py`; certified lower bound 1e-38 on |pi(1 - d c_s)| for every adjoint node in `reduce.py`;
  certified divisions by c - x in `stage`). Later chain and base nodes are rationals; their separation from the
  prepared nodes on the support of their predecessors is certified by the ball divisions in `stage`.
- Not verified here: the line-by-line scaling algebra of `parts.join` (as in the previous checks; the tree and series
  tests test it), the seed certificate programs and Theorem E themselves (quoted), and whether the seven roots in
  each bracket are simple or unique (not needed: any root works).

## 6. Files

- `code/counts_rounding.py` (laptop, seconds): dimension counts, Theorem E arithmetic, stage count, rounding test;
  log `logs/counts_rounding_laptop.log`.
- `code/adjoint_check.py`: Section 4; `code/tableau_check.py`: copied from check A of the 148-stage method.
- `code/run_keep.sh`, `code/trees.sh`, `code/adjck.sh`: workstation launchers (scratch folder under the home
  directory; set CORE). In the logs, workstation paths are replaced by WORKDIR/HOME and core numbers by $CORE.
- `logs/run_sh_unmodified_workstation.log`, `logs/run_keep_workstation.log`, `logs/adjoint_check_workstation.log`,
  `logs/trees_s147_workstation.log`, `logs/counts_rounding_laptop.log`.

Reproduce: copy `cgpt/`, `realization/`, `search/` to a scratch folder, run `sh cgpt/order36-gap/run.sh` there; for
Section 4 run the steps of `code/run_keep.sh` (a kept work folder), then
`python3 -I adjoint_check.py WORK/adj.json WORK/predictor.json 300 1` and
`python3 -I tableau_check.py search/solutions/s147_p36_reduced_1.txt 147 36 40 147`.
