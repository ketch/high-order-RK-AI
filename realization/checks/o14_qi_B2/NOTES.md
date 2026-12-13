# Notes: task B2 of the quoted-input inventory (Q10, Q11, Q12), order 14 / 24 stages, ordinary II-beta / II-beta

Checker: one agent, 2026-12-13. This is the second, independent check of Q10-Q12 of
`realization/checks/o14_quoted_inputs/INVENTORY.md` (Section 2 and Task B, part B2). Verdicts: `CHECK.md`.

Labels: [X] exact computation over Q or a number field (nothing in this folder is reduced modulo a prime);
[P] argument; [Q] quoted input (location given); [R] rerun of team code. No [M] or [N] statements are made here.

## Notation

k, X: opening parameter and node; D, T: normalized double and simple nodes; c: physical scale; s, beta: local
constants; n_1..n_6: primitive opening moments (our derivation, `setup10.jl`; equal to ChatGPT's `iib` moments up
to the constant 1/120, check B of round 10); E_3: leading D-coefficient of the node cubic; u: cofactor denominator
of T, s, beta; delta = k(6X^2-15X+10) - 4X^3 + 9X^2 - 5X; C(k, X): the moving plane curve of round 8 (degrees 420
in k, 324 in X; our copy from check B of round 8, SHA-256 46ae311d..., identical to ChatGPT's curve, FINDINGS 237);
tau: the reflected trace; h = det[U, M, lU, lM, HU, HM], the round-10 determinant with the raw U_j = c^(j-1) n_j.
For a place of the normalization: v(.) = order in its local parameter; e = ramification over the k-line;
"places" = number of places over all conjugate base points (= absolute degree of the leaf field; each leaf of the
Puiseux tree is a smooth branch, and each embedding of its field is one place); "contribution" = places x v(tau)
(zeros of tau counted with multiplicity). "rows" = the six scalar rows rho_1..rho_6 of round 7
(rho_j = j D r_(j-1) - (j+1) r_j - beta n_j, r_0 = cT Jf(1) + (s-2) theta + (1-cT) f_1/56, theta = sum w0_j c^j n_j;
`code/b2common.jl` `rows6`, own implementation; w0 = (54, -675, 3300, -7425, 7722, -3003) recomputed).

## Code (`code/`)

Reused unchanged (team code, never ChatGPT's): `puiseux.jl` (exact Newton-Puiseux trees), `branchseries.jl`
(source data D, T, s, beta, c along a branch; `tau_ps`, our tau), `ps.jl` (Laurent series with precision
tracking), `core.jl`, `iib7.jl`, `iibtest.jl`, `dual.jl`, `aberth.jl`, `loadC.jl`, `setup10.jl` from checks B of
rounds 8 and 10 (`realization/checks/cgpt_o14_round10_b/code/`; copied to the workstation, not into this folder).
New (this check):

- `qb2branch.jl`: driver for exact branches of C at a point (k*, X*) with X* = x0 + x1 k* (x0, x1 rational). It
  first changes the chart over Q, C'(k, Y) = C(k, Y + x1 k + x0) (a plane automorphism, so places correspond one to
  one; checked at two rational points), then takes the Taylor table of each Y-column at k* by FLINT polynomial
  remainders (p^(l)(k)/l! mod the minimal polynomial). This removes the bottleneck that stopped check B of round 10 at
  the number-field bases (its table evaluated degree-420 polynomials in the number field and shifted X in the field).
  Along each leaf: the ten orders of round 10 (X, E_3, n_6, D, u, T, c, s, beta, delta), v(h), v(tau), the check that
  the local identity residual vanishes to the precision ("identity ok"), and that exactly one source solution exists.
- `b2common.jl`: our polynomials, h, and the six rows `rows6` (generic over rings).
- `scale0.jl`: arcs with parameter c through scale-zero centres from the rows (6x6 Jacobian at c = 0, iteration in
  L[[c]]), then tau, h along the arc. Modes `s0` (the 12-branch group) and `cubic7`, `cubic9` (positive controls).
- `recur.jl`: the initial systems of `recurrence.md` (q, j, pure), exactly over number fields and Q(X), with
  direct cross-checks from the Jacobian of the original rows (A and B for j, A for q, B for pure).
  `recur_dbg.jl`: the comparison that located a wrong coefficient in recurrence.md (Section 4).
- `origin_init.jl`, `origin_local.jl`: the round-8 origin group from the rows with our own scaling (no use of C).
- `launch.sh`, `seq.sh`, `jobs_*.txt`: workstation launchers (single-threaded, `ulimit -v` 32 GB).

## 1. Q10: the 88 infinite-scale contributions of round 7 [X]

Exact Puiseux trees of C at the seven centres of round 7, Laurent series over the leaf fields (relative precision
20), logs `logs/{p35,p45,p46,p36,g,b,bX}.log`. At every centre the leaves account for all sheets of C over X*
("sheets accounted 9 of 9", ..., "132 of 132"), so the list of places over each centre is complete. The round-7
leaf at each centre:

| round-7 group | centre (k*, X*) | leaf | places | e | v(k-k*) | v(c) | v(D), v(T) | v(tau) | contribution | round 7 |
|---|---|---|---:|---:|---:|---:|---|---:|---:|---:|
| (3,5) | 6k^2-7k-6, 5k/3 | 1/1d2m5 3/5d2m1 | 2 | 5 | 5 | -2 | 5, 5 | 1 | 2 | 2 |
| (4,5) | 22k^3-23k^2-11k-13, (11k-1)/7 | 1/1d3m5 2/5d3m1 | 3 | 5 | 5 | -2 | 5, 5 | 2 | 6 | 6 |
| (4,6) | 18k^2-17k-17, (9k-1)/6 | 1/1d2m6 2/3d4m1 | 4 | 3 | 3 | -1 | 3, 3 | 4 | 16 | 16 |
| (3,6) | 5/3, 5/2 | 1/1d1m6 1/1d1m6 2/3d2m1 | 2 | 3 | 3 | -1 | 3, 3 | 4 | 8 | 8 |
| X = 0, k = 5/3 | 5/3, 0 | 1/1d4m6 1/2d12m1 | 12 | 2 | 2 | -1 | 2, 2 | 2 | 24 | 24 |
| X = 0, k = 3/2 | 3/2, 0 | 1/1d4m6 1/2d12m1 | 12 | 2 | 2 | -1 | 2, 2 | 2 | 24 | 24 |
| k = 3/2, X = 2 | 3/2, 2 | 1/1d1m6 x3 1/3d2m1 | 2 | 3 | 3 | -1 | 3, 3 | 4 | 8 | 8 |
| total | | | 37 | | | | | | **88** | 88 |

The round-7 statements match: (3,5) and (4,5): orders of k - k* and of u = 1/c are 5 and 2 (primitive
parametrization; ramification 5); (4,6), (3,6): u of order 1; X = 0 groups: 12 branches over each base, parameter
1/c, (k - k*)/X with a finite nonzero limit (v(k - k*) = v(X) = 2); X = 2: two branches, ramification 3,
parameter 1/c. All other leaves at these centres have v(tau) = 0 (they are round-10 Newton groups, e.g. p35 1-3,
p45 1, 3, 4); their data agree with ChatGPT's round-10 log lines 157-172. On every leaf "identity ok" and one
source solution. The places are places of the normalization of the moving curve S because C is birational to S with
D, c rational on it [Q: round 8, FINDINGS 237]; scale c has a pole, so none is admissible.

## 2. Q11: the round-8 origin group (32 branches, 64 contributions) [X, P]

Computed from the six original rows, without the curve C and without round 8's formulas (`origin_init.jl`,
`origin_local.jl`; logs `logs/origin_init.log`, `logs/origin_local.log`).

- **Scaling and initial system (own derivation).** With k = z^3, X = kY, D = kd, T = kt, c = g z^-2 the six rows
  have exact orders (6, 9, 12, 15, 15, 15) and leading coefficients I_1..I_6 in (Y, d, t, s, beta, G = g^6) (g occurs
  only through g^6). The moments have leading terms proportional to (1+Y-Y^2, Y(1-Y), -Y^2, (18-10Y)Y^2,
  (20-10Y)Y^2, (20-10Y)Y^2) at orders (6, 9, 12, 15, 15, 15), as in round 8. I_5 = 50(Y-2)Y^2(6s+beta-42),
  I_6 = 50(Y-2)Y^2(7s+beta-56) give s = 14, beta = -42; with these, I_1..I_4 coincide with round 8's four central
  equations (checked by hand from the printed polynomials: I_1 = 2(3d-t)H + 20a_1 with H = 30030 Y^2 (Y-2) G =
  -3003 a_6 G, I_2 and I_4/(10Y) equal, I_3 = minus round 8's j = 3 equation).
- **Elimination [X].** t from I_3 (linear), G from I_1 (linear), denominators cleared; the resultant in d of the
  cleared I_2, I_4 has degree 38 with factors of degrees 1 (multiplicity 2), 1 (16), 2 (2) and an irreducible
  degree-16 factor phi16 = 6875Y^16 - 81750Y^15 + ... + 72171 (log). Over Q(Y0), phi16(Y0) = 0, the two cleared
  equations have a linear gcd in d, so d0, t0, G0 are unique; the initial system vanishes there; Y0, Y0 - 1, Y0 - 2,
  d0, t0, d0 - t0, d0 - Y0, t0 - Y0, G0 are nonzero.
- **Arcs [X, P].** Reparametrize by z = ck: k = kappa z^3, c = 1/(kappa z^2), so G = 1/kappa^2; kappa0 = +-G0^(-1/2)
  generates one field L of degree 32 (G0 is not a square in Q(Y0)). The 6x6 Jacobian of the scaled rows in
  (kappa, Y, d, t, s, beta) at z = 0 is invertible over L (dual numbers), so each of the 32 initial points lifts to a
  unique power-series arc (formal implicit function theorem). The arc was computed to order 24 (24 iterations of
  x <- x - J0^(-1) F(x), each exact over L); all six rows vanish to that order and the local identity residual
  vanishes ("identity ok").
- **Result.** On the arc: v(k) = v(X) = v(D) = v(T) = 3, v(c) = -2, v(s - 14) = 3, v(E_3) = 9, v(n_6) = 15,
  v(u) = 12, v(delta) = 3, **v(h) = 36**, **v(tau) = 2**. Since ck = z, z is a function on the curve and the
  parametrization is primitive; the 32 embeddings of L give 32 distinct places (distinguished by the limits
  X/k -> Y0 and k/(ck)^3 -> kappa0). Contribution **32 x 2 = 64**. The round-10 lower bounds at the origin
  (v(E3) >= 9, v(n6) >= 15, v(u) >= 12, v(h) >= 36, FINDINGS 240 / round-10 README "The omitted group ...") are
  attained exactly. Time 24 min single-threaded (degree-32 field).
- The same branches on C (`qb2branch.jl origin`, leaf under the edge 1/1d16m6) did not finish: after the degree-16
  edge, the next extension over Q(Y0) with the large table coefficients ran for over an hour without output and was
  stopped (`logs/origin_C_unfinished.log`). Round 10's check B had the exact tree (96 sheets at the origin node =
  32 places x e = 3), consistent with the 32 places found here.

## 3. Q12: round-10 places not recomputed exactly by check B [X]

**Newton groups** (logs `logs/oneX.log`, `logs/zeroX_part1.log`, `logs/zeroX_d12.log`), exact series:

| group (ChatGPT) | centre | leaf (our tree) | places | e | vals X E3 n6 D u T c s beta delta | v(h) | v(tau) | ChatGPT (checks.log) |
|---|---|---|---:|---:|---|---:|---:|---|
| oneX1 | (1, 1) | 1/1d32m1 | 32 | 1 | 0 2 0 0 0 0 0 0 2 0 | 6 | 0 | same, value 6, tau 0 |
| zeroX1 | (0, 5/4) | 1/1d1m6 x6 1/1d6m1 | 6 | 1 | 0 3 3 0 10 0 0 -1 -1 7 | 26 | 0 | same, value 26, tau 0 |
| zeroX5 | (0, 5/4), (X-5/4)/k -> -5/8 | 1/1d1m24 1/1d4m6 1/2d12m1 | 12 | 2 | 0 6 6 2 8 2 -1 0 0 2 | 11 | 2 | same, value 11, tau 2 |
| zeroX4 (extra) | (0, 5/4), -> -2/5 | same tree string | 12 | 2 | 0 6 6 2 8 2 -1 0 0 2 | 11 | 2 | same |

The edge roots of zeroX1 (1/2, -12/5, -82/15, -258/41, -7538/1075, -140954/18845) are ChatGPT's in its
normalization. oneX1 field of degree 32, precision 12, 620 s. So the round-10 entries hold exactly: b = v(h) and
p_tau = 0 give 3 v(h) - p_tau = 18, 78, 33 = ChatGPT's "cert".

**The 12-branch part of the 122 scale-zero group** (`scale0.jl s0`, `logs/s0_main.log`): centre k* a root of
360k^6-918k^5+585k^4+66k^3-9k^2-6k+1 (irreducible), X = 1 - k*, s = 0, beta = 6, T = 1 - D, and D a root of the
gcd over Q(k*) of the six rows at c = 0, which is the quadratic D^2 - D + (12a^5 - 153/5 a^4 + 39/2 a^3 + 1/5 a^2
+ 9/5 a - 3/10) (a = k*); one field of degree 12. The rows vanish exactly at the centre; n_1, n_6, D, T, D - T, D - X,
T - X, k, k - 1, X are nonzero; the 6x6 Jacobian in (k, X, D, T, s, beta) at c = 0 is invertible, so each centre
lifts to a unique arc with parameter c (formal implicit function theorem) [P]. Along the arc (precision 24):
identity ok, v(k - k*) = 1, v(s) = 1, all other coordinates and E_3, n_6, n_1, u, delta units, **v(h) = 9 (raw),
v(tau) = 2**: 12 places, contribution 24, raw bound 9 of round 10 attained. Positive controls with the same code:
the two rational cubic groups of round 7 (s = 7, 9; checked twice before) give v(tau) = 2 and 3 and v(h) = 10
(round 10: "at least ten") (`logs/s0_cubic7.log`, `logs/s0_cubic9.log`).

**Multiplicities of the groups with positive entries** (`recur.jl`, logs `logs/recur_qj.log`,
`logs/recur_pure.log`): see Section 4.

## 4. The recurrence groups (q, j, pure), exactly

All tests are exact over the number fields (absolute fields built by the norm method of `puiseux.jl` `extend`)
or over Q(X); "unit" means nonzero in the field, "simple roots" means gcd(g, g') = 1 over the field.

- Profiles: L_1 = 1 and j L_(j-1) = (j-S) L_j (j = 2..6) hold exactly at q and j; at pure L_j = 1 identically
  over Q(X). m_1 = 0. For q the first-order xi-variation of N vanishes exactly after r -> k*(1 + rho xi), and the
  second direction is the xi^2 coefficient. P has degree 6, is squarefree, and its roots used are nonzero (for q,
  P = y * (degree 5)); G* + S(1-S) = y P'(y) holds at the roots.
- **A (q, j).** 6x6 determinant in z, columns W, F, B, H, mu, lambda. Degree 5, z = 0 a simple root, the other 4
  roots simple and different from -1; the five-row minor omitting lambda (and, for q, omitting mu) is coprime to
  them. Counts: q 2 x 5 x 4 = **40**, j 3 x 6 x 4 = **72**.
  **Error found in recurrence.md (and profiles.py):** row 1 of A has H-coefficient -2 there ("The Delta correction is
  ((1+z)a - 2(1+w))Delta"). From R_0 = sum_i A_i y^i R_i, whose i = 1 term contains (1+w) N_0 = (1+w)(L_0 + Delta),
  the Delta correction of row 1 is ((1+z)(a + A_1 y (1+w)) - 2(1+w)) Delta, so the H-coefficient in A is
  (1+z) A_1 y - 2 = 54 (1+z) y - 2. Decided by a direct computation that does not use recurrence.md: the 6x6
  Jacobian of the original rows in (T, s, beta, c, k, X) at the centre (k*, X*, D = r(1+z), T = r, s = 2+S,
  beta = 0, c = y/r) (j), and for q the xi^2 coefficient of the original rows along k = k* + xi^2 lambda,
  X = k* + xi, r = k*(1 + rho xi), D = r(1+z), T = r(1 + xi^2 W), ... (xi^0 and xi^1 coefficients vanish
  identically in z). Its determinant is a constant multiple of det A(z) with the corrected coefficient, for q and j
  (all y-root fields), and is **not** proportional with recurrence.md's coefficient. With the corrected row all the
  tests above still pass (as they also do for the uncorrected one), so the counts 40 and 72 stand; only the location
  of the four z-roots in ChatGPT's modular check is wrong. The term is O(epsilon) in system C (Delta = epsilon H) and
  does not enter the solvability argument of B (H is fixed by row 2, W by row 1 with coefficient y P'(y)), so B and
  C are unaffected.
- **B (j).** det in a of rows 3-6 (columns l, B, lambda, mu): degree 2, squarefree, nonzero constant term; it equals
  a constant times the determinant of the Jacobian of the original rows 3-6 in (T, beta, X, k) at
  (k*, 1/2, r, r, 2+S+a, -(1+S)a) (direct check). At each root the 3x3 system of rows 3-5 in (l, B, mu) is
  invertible; y P'(y) is a unit at the 6 roots of P. Count 3 x 2 x 6 = **36**.
- **C (q, j).** Rows 3-6 in (l, B, lambda, mu)/w^2: invertible; lambda, mu coefficients nonzero; J* != 0; S + 2 != 0;
  y P'(y) and J* + y P'(y) units at the roots of P. Counts q 2 x 5 x 2 = **20**, j 3 x 6 = **18**.
- **B (pure).** Over Q(X): the two second differences of V_j(a, 0) are linear in a; their resultant has numerator
  (degree 23) = (6X^2-15X+10)^4 * (2X^2-6X+5)(24X^4-120X^3+225X^2-180X+50)(384X^9-...-5000) up to a constant
  (factor degrees 2 (multiplicity 4), 2, 4, 9). The three simple factors are exactly the README's 15 X-values (they
  divide ChatGPT's product B15); on each, k = K(X) is defined and != 0, 1, X != 0, and a is determined and nonzero
  by both linear forms. The factor 6X^2-15X+10 is excluded (K(X) undefined). Direct cross-check: the two 3x3 minors
  of the Jacobian of the original rows 3-6 in (T, beta, k) at (K(X), X, X, X, 2+a, -a) have a resultant (degree 113)
  that contains the same factors of degrees 2, 4, 9. Count 15 x 6 = **90**.
- **C (pure).** Augmented 4x4 determinant of rows 3-6: numerator (6X^2-15X+10)^2 * (96X^8-1032X^7+...+1000)
  (= ChatGPT's degree-8 polynomial); on the degree-8 factor rows 3-5 solve, row 6 is consistent, lambda != 0, J* != 0,
  J* + y P'(y) a unit. Count 8 x 6 = **48**.

So the seven multiplicities 40, 20, 72, 36, 18, 90, 48 of count.py are confirmed exactly [X], given the
construction of recurrence.md (blown-up coordinates, one place per simple initial solution, and the determinant
savings b), which is quoted [Q: recurrence.md; audited [P] in checks A and B of round 10] apart from the corrected
row.

## 5. Workstation runs and costs

All single-threaded, `ulimit -v` 32 GB; peak resident memory below 7.5 GB per job. Times: p36 32 s, bX 23 s, g 209 s,
p35 490 s, p46 337 s, b 714 s, p45 759 s, oneX 11 min (degree-32 leaf, 620 s of series), zeroX about 5 + 15 min,
scale0 83 s, recur under 1 minute.

## 6. Reproduction

On the workstation, in a work folder with `code/` (this folder's code plus the reused team files listed above),
`data/C.txt` (the round-8 curve of check B, SHA-256 46ae311d...), `data/iib`, `env/` (Julia 1.10, Nemo 0.57,
environment of check B of round 8), `logs/`:

    # Q10 (one line per centre; see jobs_q10a.txt, jobs_q10b.txt)
    PRUNEDEG=16 SCAP=200 SERIES=20,40,80 MAXDEG=16 julia --project=env code/qb2branch.jl p35 -6,-7,6 0,5/3 150
    ... p45 -13,-11,-23,22 -1/7,11/7 150;  p46 -17,-17,18 -1/6,3/2 150;  p36 -5,3 5/2 200;  g -5,3 0 200;
        b -3,2 0 200;  bX -3,2 2 200
    # Q11
    julia --project=env code/origin_local.jl 24
    # Q12
    PRUNEDEG=32 SCAP=40 SERIES=12,20,30 MAXDEG=32 julia --project=env code/qb2branch.jl oneX -1,1 1 421 1/1d32m1
    PRUNEDEG=16 SCAP=120 SERIES=20,40,80 MAXDEG=16 julia --project=env code/qb2branch.jl zeroX 0,1 5/4 421 1/1d1m6
    PRUNEDEG=16 SCAP=120 SERIES=20,40,80 MAXDEG=16 julia --project=env code/qb2branch.jl zeroX 0,1 5/4 421 1/1d1m24
    julia --project=env code/scale0.jl s0      # also: cubic7, cubic9 (controls)
    julia --project=env code/recur.jl qj;  julia --project=env code/recur.jl pure;  julia --project=env code/recur_dbg.jl

(The zeroX line in `jobs_q12.txt` passed a leaf filter containing a space and a semicolon through `bash -c`; only
zeroX1 was expanded, so the degree-12 leaves were run separately with the filter `1/1d1m24`.)
`logs/recur_qj_first_attempt.log` is the first run of recur.jl, which stopped at the failed proportionality test
of Section 4 (recurrence.md's row 1); `logs/recur_dbg.log` is the comparison of the variants.

## 7. Open

- The tree of C at the j centres (cross-check of 72 + 36 + 18 on the curve itself) was started (`jtree`) and
  stopped unfinished after about an hour in the first edge over the cubic field (`logs/jtree_unfinished.log`);
  the j multiplicities rest on Section 4 (exact initial systems) plus the quoted construction of recurrence.md.
- Not part of this task: the other 110 branches of the 122 scale-zero group, the 80 and 24 groups.
