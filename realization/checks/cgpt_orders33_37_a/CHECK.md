# Check A: ChatGPT's exact explicit RK methods of orders 33 to 37 (127, 143, 158, 174, 191 stages)

Date: 2026-12-12. Checker A (arguments and reproduction), reporting to the realization supervisor. Another checker (B)
works independently; there was no coordination. Not peer reviewed, not formalized.

Checked: `cgpt/order33/` (README.md, method.py, moments.py, seed18.py, run.sh, verify127.log, verify128.log),
`cgpt/order34/` ... `cgpt/order37/` (README.md, build.py / method35.py / method36.py / method37.py, run.sh, logs), the
code they import (`cgpt/order27/construct.py`, `cgpt/order27/export.py`, `realization/moderate/explicit2/parts.py`
(`join`), `realization/checks/order14_nonlinear/ball.py`), and the tableaux `search/solutions/s127_p33_dense17_1.txt` (removed 2026-12-12; see realization/cleanup/METHODS.md),
`s128_p33_dense17_1.txt`, `s143_p34_dense18_1.txt`, `s158_p35_dense19_1.txt`, `s174_p36_dense20_1.txt` (removed 2026-12-12; see realization/cleanup/METHODS.md),
`s191_p37_dense21_1.txt` (removed 2026-12-12; see realization/cleanup/METHODS.md). Nothing in `cgpt/` was edited; all runs used scratch copies on the workstation.

Labels: [P] proved (argument read and rederived here); [X] exact computation (own code, rational arithmetic);
[I] interval/ball arithmetic (the authors' certificate, rerun here); [N] numerical; [Q] quoted (location given).

## 1. Verdicts

| order | stages | verdict |
|---:|---:|---|
| 33 | 127 (+ 128-stage control) | **holds** (correction 1 concerns only the reproduction script's time limit, not this order) |
| 34 | 143 | **holds** |
| 35 | 158 | **holds** |
| 36 | 174 | **holds with corrections** (1, 2: reproduction script and stored log; the mathematics and the tableau are unaffected) |
| 37 | 191 | **holds with corrections** (1: reproduction script; the mathematics and the tableau are unaffected) |

Statement that holds for each order p in {33, ..., 37} with s = 127, 143, 158, 174, 191 stages: **there is an explicit
Runge-Kutta tableau with s stages and real algebraic coefficients whose classical order (all rooted trees, general
nonlinear systems) is exactly p, and every stored decimal coefficient lies within the stated bound (1e-103, 1e-136,
1e-149, 1e-149, 1e-149, scaled by max(1,|x|)) of it.** It rests on (Section 5): Theorem E and Lemmas A, B of
`realization/nonlinear/build/NOTES.md` [Q, checked in `realization/checks/nonlinear/CHECK.md`], the two seed
certificates [Q], the argument in each README [P, rederived here], and ball-arithmetic certificates [I] of the
finitely many nonvanishing and rank conditions, of the coefficient enclosures and of the nonzero order-(p+1) bush defect.

### Numbered corrections

1. **Reproduction (orders 36, 37; affects run.sh of all five orders in principle).** Every `run.sh` runs each step under
   `cgpt/order14-24/interior/end_checks/limited.py 58`, a 58-second wall-time limit (and 820 MiB resident). On the
   workstation (Python 3.12.3, SymPy 1.12, mpmath 1.2.1) the constructors of orders 36 and 37 took 61 s and 165 s
   (the authors' logs: 22 s and 28 s), so `sh cgpt/order36/run.sh` and `sh cgpt/order37/run.sh` stop with
   "case budget reached at 58.1s" and do not reproduce anything. The extra time is in the SymPy part (exact moment
   solve and root isolation to 1e-240); orders 33 and 34, which do not use it, ran as fast as in the authors' logs.
   With the limit raised to 600 s (only change, in scratch copies) both runs reproduce the stored tableaux. The READMEs
   should say that the limit may have to be raised, or run.sh should use a larger one.
2. **`cgpt/order36/verify.log` and `build.log` were not produced by the current `method36.py`.** They print the bush
   interval as `(-1.00232389589e-08, -1.00232389589e-08)`; the current script prints exact fractions
   `(-10023238958881/1000000000000000000000, -12529048698601/1250000000000000000000)` (the same numbers, which are also
   the ones in the tableau header). Only this print format differs; every other line of the regenerated log agrees.
   The logs should be regenerated. (The float line as printed is also uninformative: both endpoints round to the same
   12 digits.)
3. **Remark (no change of result).** The READMEs state the [I]-certified hypotheses as checks "of the verifier"; several
   of them are not proofs by themselves but consistency checks (`has0` on the unused equations of overdetermined row
   solves). Their exactness rests on the [P] membership arguments, which the READMEs do give (annihilator, preparation
   and midpoint arguments) and which hold (Section 3). The order-33 README says this; the READMEs of orders 34-37 say
   only "the same preparation identities". Nothing is missing, but a reader should know which checks are proofs.

## 2. Reproduction [I]

Workstation, one process per core (`taskset`), `ulimit -v` 16 GB, scratch copies of the repository
(the six stored tableaux in the copies have the same md5 as in the repository). Each `run.sh` rebuilds the order-14
seed certificate (`realization/checks/order14_nonlinear/certify.py`), the order-18 seed (`cgpt/order33/seed18.py`),
the tableau, compares it with `cmp`, and runs `realization/explicit33/series_test_dps.py`.

| run | result | time of the constructor (authors' log) | log |
|---|---|---|---|
| `order33/run.sh 127` | byte-for-byte identical; log identical apart from timings | 17.4 s (17.5 s) | `logs/workstation/run_sh_cgpt_order33_run.sh_127.log` |
| `order33/run.sh 128` | identical; log identical apart from timings | 17.8 s | `..._128.log` |
| `order34/run.sh` | identical; log identical apart from timings | 16.7 s (20.2 s) | `run_sh_cgpt_order34_run.sh.log` |
| `order35/run.sh` | identical; log identical apart from timings | 32.6 s (18.1 s) | `run_sh_cgpt_order35_run.sh.log` |
| `order36/run.sh` | fails at the 58 s limit; with 600 s: identical; log differs in one print line (correction 2) | 61.2 s (22.1 s) | `run_sh_cgpt_order36_run.sh.log` |
| `order37/run.sh` | fails at the 58 s limit; with 600 s: identical; log identical apart from timings | 164.8 s (27.6 s) | `run_sh_cgpt_order37_run.sh.log` |

The first attempts (logs in the workstation folder only) failed because my first scratch copy lacked parts of the
repository that the seed-18 reconstruction imports (`cgpt/priority-work`, `realization/moderate/explicit20to22/data`);
after copying all of `realization/` and `search/` they ran.

**What the [I] certificates certify** (read in the code):
- *Seeds.* `certify.py` (order 14) and `cgpt/certify-18-19/certify.py` (order 18) prove by Krawczyk tests that each
  seed system has a unique regular zero in a small box; the exported decimals are within 1e-194 and 1e-179 of it, and
  the constructors widen every seed coefficient by that bound. The exact seeds are real algebraic. That these zeros
  are RK methods of orders 14 and 18 with the structural properties used (b A = b(I-C) with c_25 = 1 for order 14;
  b = 0 on stages 2-14 and all stage defects of trees of order <= 8 supported on stages 2-14 for order 18) is [Q]:
  `realization/checks/order14_nonlinear/CHECK.md` (Theorem 1; line 97 for bA = b(1-C); lines 118-121 for stage 25 at
  c = 1) and `realization/checks/orders18_19_exact/CHECK.md` (verdict (A); line 105-106: F_8 = K^Z, b = 0 on Z) with
  `PROOF.md`. The order-18 seed's zero weights on stages 2-14 are only checked to contain 0 in `method.py` (`seed`),
  then set to exactly 0; this is justified by the quoted proof, not by the interval.
- *The construction.* Every rational operation is done in ball arithmetic (`ball.py`, read: outward rounding of
  products and quotients, division raises if the divisor ball contains 0, `solve` raises if a pivot ball contains 0).
  Pivots are chosen by midpoint size, deterministically. Every minor that is solved is certified nonsingular, so the
  exact construction with the same pivot choices is well defined, and its result lies in the computed balls. This
  defines one exact real algebraic tableau per order. Ranks: `pivot_columns` asserts that the number of certified
  pivots equals min(rows, columns), so a computed kernel U_j has the exact dimension.
- *Hypotheses of Lemma A and Theorem E.* Certified: all normalizations z != 0 of the predictor stages (`assert
  all(nonzero(z) ...)`); c_k != x on the support of each multiplication predecessor (division); the kernel of the
  degree-16 functionals has dimension 1 just before the midpoint stage and 0 after the 8th interior evaluation
  (order 33); U_e = 0 for the adjoint (full degree-14 rank); every entry of the terminal row rho nonzero; every
  reflected node 1 - d c_s different from every mark (H3); the Q roots simple, real, in (0,1) (SymPy exact root
  isolation) and separated from all other interpolation nodes (ball division).
- *Not proofs, only consistency:* in the overdetermined row solves (`MomentSystem.row`) the unused equations are
  checked with `has0`. Exactness follows from the [P] arguments of Section 3.
- *Output.* The exported decimal of each coefficient x has |x0 - x| / max(1,|x|) below the bound in the file header
  [I]. The normalized bush defect (p+1) b^T c^p - 1 of the exact tableau lies in the header interval, which excludes 0
  [I]; so the order is not p+1. Order >= p is not certified by intervals; it is Theorem E applied to the exact tableau,
  whose hypotheses are the certified items above plus the [P] arguments.

## 3. The arguments [P]

Notation as in `realization/nonlinear/build/NOTES.md`: P_j = polynomials of degree <= j; E_x f = f(x);
I_x f = int_0^x f; J = integration from 0; a stage of "degree j" is a good row of order j (Lemma A); an evaluation
stage of degree j has stage error valuation v >= j+1; a mark for dense order n needs v >= n+1.

**Lemmas cited.** Lemma A, Lemma 0, Lemma B and Theorem E in `realization/nonlinear/build/NOTES.md` say what is used
(read here; that file's Sections 1-3 were checked independently in `realization/checks/nonlinear/CHECK.md`) [Q].
In particular Theorem E needs: dense order n, distinct marks with x_1 = 0 at stages with v >= n+1, I = n+1-g >= 0,
a linear system admissible at e <= n, a row rho with (H1) for i <= I at order e and (H2) for i <= I-1 at order e+1,
and (H3); it gives order n+e+2, and the proof needs 2n+3 >= p+1, which holds since e <= n.
The reflection that turns the order-14 seed into a generalized linear system (cgpt/order27/README.md, [Q] there) I
tested numerically [N]: with A* = P A^T P, C* = I - PCP, z* = Pb from the certificate decimals, A* z* = C* z* to
1.4e-108, and 1^T C*^j w(A*,C*) z* = int_0^1 t^j w(J,t)1 for all 32,752 pairs (word w, j) with |w| + j <= 13, to
8.0e-109; for |w| + j = 14 the identity fails (4.3e-8). `code/reflection.py`, `logs/reflection_laptop.log`.

**Order 33, predictor (71 stages).** Initial functionals on the 40-stage seed: E_0, E_1 through degree 18, and
I_1(t^i .) through degree 17-i (rows b C^i). The rows b C^i are good rows: (R1) from the bushy conditions, (R2) from
the trees with one branch at the root, (R3) because b vanishes on stages 2-14 and all other stages have v >= 9 [Q,
seed check], and 2*9 >= 17+1. Counting these functionals, dim U_j = 2j-19 for 10 <= j <= 15 and dim U_16 = 13; the
16 signed rows (degrees 11-15, multiplicities 1, 2, 3, 4, 6) reduce U_10..U_15 to 0 except U_15 = 5, and every
preparation of degree 16 then has a square system: 2m-2 free coefficients against 2 dim U_15 = 2(m-1) equations, for
m = 6, ..., 1 (consistent with the code's assertion `len(cols)==len(eqs)`). (R3) for later rows: every good row is
supported off stages 2-14 (the multiplication predecessors are combinations of b C^i, stage 1, the endpoint and
earlier signed rows), so v >= 9 there. The six evaluations at y_m = (2,6,10,13,17,21)/23 need the integration rows
I_{y_m}, isolated from the preparations with the earlier E_{y_j}, I_{y_j} [P].
*Midpoint.* [P] The argument is correct: for u in the common kernel of E_0, E_1, I_1, I_1(t.), E_{y_i}, I_{y_i}
(16 functionals on P_16), Ju has double zeros at the 8 roots of w, int_0^1 Ju = int_0^1 (1-t) u = 0, so Ju =
lambda w^2 (t - xi) with xi = int t w^2 / int w^2 = 1/2 by the reflection symmetry of the nodes; hence I_{1/2} kills the
kernel and lies in the span, and E_{1/2} kills no nonzero kernel element since u(1/2) = lambda w(1/2)^2. [X] (own
rational code): the 16 functionals have rank 16; I_{1/2} is in their span; E_{1/2} raises the rank to 17; xi = 1/2;
u = (w^2(t-1/2))' is killed by all 16 and u(1/2) != 0. Control: I_{4/23} is not in the span, which is why the
128-stage control needs one more preparation [X].
Count: 39 + 1 + 16 + 6 + 9 = 71 [X]; 11 marks (0, the seed endpoint with v >= 19, nine evaluations of degree 17);
I = 17 + 1 - 11 = 7.

**Order 33, adjoint (56 stages).** From the 25+1 reflected seed stages, the degrees counted the same way give
dim U_j = 2j-15 for 8 <= j <= 13; 15 rows of degrees 9-13 (multiplicities 1-5) leave U_13 = 6, and the preparations
G_7, ..., G_1 have 2i-1 free coefficients against 2 dim U_13 = 12, 10, ..., 2, 0 equations, so none is overdetermined
and U_13 = 0 after G_2 ("the degree-13 dual is complete"). The eighth degree-14 row realizes F_0 + sum G_i and hence
F_0. The chain stages r_i (degree 15, node x_i) use F_i (isolated from G_i with F_0..F_{i-1}, psi_1..psi_{i-1}) and
r_{i-1} (functional psi_{i-1} = psi_i((t-x_i).)) as predecessors; r_i (C - x_i) = r_{i-1}, and the triangular basis
gives (H1) at order 14 for i <= 7 and (H2) at order 15 for i <= 6 [P]. psi_7 in the code is
d^{-1} int_0^1 pi(1-s) f(s/d) ds [read in `adjoint`: (-1)^g prod(t-(1-m)) = pi(1-t)]. Count 25+1+15+8+7 = 56 [X].
Theorem E: 17 + 14 + 2 = 33.

**Order 34.** [P, X] The 17 nodes (0, 1, six y_i, 1/2, 8/23, 19/23, (1,3,...,11)/25) are distinct, all with v >= 18
(evaluations of degree 17 or of the dense-order-17 output); the endpoint stage row is a k-row of order 17 for
int_0^1 (order-18 seed). int_0^1 w = -255433138401349423/18739941138657801562500000 [X, agrees], so the 18 functionals
are a basis of P_17^* and Lemma B gives dense order 18. Marks: 0, the endpoint (v >= 19), ten evaluations at k/11
(v >= 19): 12; I = 19 - 12 = 7; 71 + 6 + 10 = 87, 87 + 56 = 143; 18 + 14 + 2 = 34 [X].

**Orders 35-37 (interpolation remainder).** [P] At step i the integration row is int_0^{y_i} of the interpolant of
the derivative on the base nodes, the roots of Q and y_1..y_{i-1}. For f in P_{n-1} (n = 19, 20, 21) the remainder
is W_i Q r with deg r <= 4-i, and on [y_{h-1}, y_h] (h <= i) it equals W_h Q times a polynomial of degree
(i-h) + (4-i) = 4-h < m_h, so every subinterval integral vanishes by the defining moment equations. Hence the row
is a k-row of order n-1 for I_{y_i} and the stage has v >= n+1 (Lemma A with m' = 0); after four steps the n
evaluation rows give dense order n (Lemma B). I rederived each degree count [X, `remainder_degrees`].
Own exact computation [X] (`code/arguments.py`, own rational solver): the moment matrices are nonsingular; Q has
degree 13, 11, 12, is squarefree, has all its roots real in (0,1) (Sturm count), and does not vanish at any base node
or y_i. Numerical confirmation [N, 400 digits]: each of the four integration rows is exact on P_18, P_19, P_20 (error
< 3e-397), and (control) not exact on t^n at steps 2-4 (errors 1e-11 to 1e-19); at step 1 it is also exact on t^n,
as expected from the surplus moments m_1 > 4-1.
Base nodes and marks: order 35: base {0, 1}, 0 and 1 with v >= 19 (1 is the order-18 seed endpoint), Q roots from the
order-18 dense output; marks 0, y_1..y_4 = i/5, eight at odd/17: 13, I = 20 - 13 = 7. Order 36: base
T = {0, 1/5, ..., 4/5} (v >= 20), node 1 correctly dropped; marks 0, y_i = (200i-1)/1000, nine at odd/19: 14, I = 7.
Order 37: base {0, (200i-1)/1000} (v >= 21); marks 0, (200i-2)/1000, ten at odd/23: 15, I = 7. The dense formulas
use only the retained prefixes (77, 94, 109 stages), as the code builds them before the discarded stages exist.
Counts [X]: 77+13+4+8 = 102, 102+56 = 158; 94+11+4+9 = 118, 118+56 = 174; 109+12+4+10 = 135, 135+56 = 191; orders
19+14+2 = 35, 20+14+2 = 36, 21+14+2 = 37.

**Join.** `parts.join` (read) implements the construction of Theorem E with all marks existing (g' = 0): the
predictor is scaled by a = 17/19, the dense output is corrected by Lagrange polynomials vanishing at 0 so that
Y(x_i) = U_i, the second part is reversed and scaled by d = 23/25, z_s = rho_s / pi(X2_s). Its TOL-based assertions
are sanity checks only; the conditions that matter are certified in `adjoint` (above). I did not rederive the
scaling algebra of the join line by line; the tree tests below test it.

## 4. Independent numerical tests of the stored tableaux [N]

`code/tableau_check.py` (own code; reads only the decimal file, exact rational reading, elementary weights in
fixed-point integer arithmetic with 2^-1600 resolution): all 200 rooted trees of orders 1-8, and at each order 9..p+1
five fixed shapes (bush, tall tree, [leaf, tall], [bush], two chains) and 40 random trees (random recursive, deep,
bushy). Relative defect |gamma(t) Phi(t) - 1|.

| file | nonzero a_ij, b_i = 0 | max abs a, b | trees | max defect through order p | min/max defect at order p+1 | (p+1) b.c^p - 1 from the decimals |
|---|---|---|---:|---:|---|---|
| s127, p = 33 | 7136, 19 | 1.37e30, 9.08e19 | 1370 | 2.8e-79 | 5.6e-13 / 4.0e31 | -1.77832605147e-11 |
| s128 (control), p = 33 | 7258, 19 | 6.07e33, 1.57e19 | 1370 | 8.9e-70 | 1.8e-14 / 2.1e35 | 4.25408530616e-12 |
| s143, p = 34 | 7540, 41 | 4.34e18, 2.49e19 | 1414 | 7.2e-88 | 3.2e-14 / 4.5e32 | 1.41560709628e-12 |
| s158, p = 35 | 6488, 81 | 4.34e18, 4.19e21 | 1460 | 9.4e-72 | 9.0e-13 / 5.4e39 | 6.69352298323e-12 |
| s174, p = 36 | 6905, 95 | 4.34e18, 6.36e22 | 1504 | 8.0e-75 | 5.5e-11 / 4.1e43 | -1.00232389589e-8 |
| s191, p = 37 | 7359, 110 | 1.68e19, 1.18e24 | 1548 | 3.4e-80 | 1.3e-11 / 2.9e43 | 6.03190167964e-10 |

All six files are strictly lower triangular with the stated number of stages; every tested tree of order p+1 fails
(smallest defect at least 1e-14), every tested tree through order p holds to the precision the large coefficients
allow. The bush defects computed exactly from the decimals lie in the certified header intervals, and the maxima of
|a_ij|, |b_i| agree with the READMEs. The nodes c lie in [-0.971, 1.46] (not all in [0,1]; the READMEs do not claim
otherwise). Logs: `logs/workstation/trees_*.log` (about 4 minutes each, one core).

The authors' series test (`series_test_dps.py`, three nonlinear systems, 185 digits) was rerun as part of each
run.sh and gave the same numbers as the stored logs.

## 5. What the existence claim rests on, and what is not verified

- [Q] Theorem E, Lemmas A, B, Lemma 0 of `realization/nonlinear/build/NOTES.md` (checked in
  `realization/checks/nonlinear/CHECK.md`).
- [Q] The order-14 seed (25 stages, bA = b(I-C), c_25 = 1) and the order-18 seed (39 stages, b = 0 and stage defects
  through degree 8 on stages 2-14), with their certificate programs, from the two checks cited in Section 2.
- [Q, N] The reflection identities of the adjoint (cgpt/order27/README.md); tested here numerically (Section 3).
- [P] The README arguments (Section 3), rederived; [X] their rational data.
- [I] The ball-arithmetic certificates, rerun here with identical output.
- Not verified by me: the line-by-line algebra of `parts.join` and of the generalized-system code in
  `cgpt/order27/construct.py` beyond the parts listed in Section 2 (they were used in the earlier checked order-27 and
  order-31 results, FINDINGS 92, 112), and the seed certificate programs themselves (quoted). The independent tree tests
  and series tests would detect an error in the join or the scaling only with high probability, not with certainty.
