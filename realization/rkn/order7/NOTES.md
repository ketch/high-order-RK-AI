# S_RKN(7): do explicit Runge-Kutta-Nystrom methods of order 7 need 7 stages?

2026-12-11, one research agent (reports to the realization supervisor). Builds on `../NOTES.md` (Sections 2, 3.1-3.3,
3.7, 3.9; checked twice in `../../checks/rkn_a/`, `../../checks/rkn_b/`).

**Checked twice (`../../checks/rkn_order7_a/`, `../../checks/rkn_order7_b/`); corrections applied** for Sections 2 and 4.
Check A covered Section 2 and Section 4(d)-(h) (4(h) as its own Section 6; not 4(i), the branch neither, and not
Sections 5-6); check B covered Sections 2, 4(d)-(g), the
certificates of Section 5 and the inputs and modular runs of Sections 3 and 6. Both: holds (A with minor corrections,
marked **[corrected, check A]** below). See Section 8.

**Labels.** [P] proved by hand here (or in `../NOTES.md`, checked twice); [X] exact computation over Q; [M] computation
modulo a prime; [N] numerical; [Q] quoted; [H] hypothesis.

**Notation** (as in `../NOTES.md` Sections 0 and 3.1). An s-stage explicit RKN method is (A, c, d, b): A = abar strictly
lower triangular, C = diag(c), d = weights of y', b = weights of y (bbar). Words w in the letters A (degree 2) and C
(degree 1); Q_w = w(J^2, t)1 with J = integration from 0; <f> = int_0^1 f. Conditions of linear problems y'' = M(t) y
of order p: d w 1 = <Q_w> (deg w <= p-1) ("d-conditions") and b w 1 = <(1-t) Q_w> (deg w <= p-2). E_l, F_l,
d_l = dim F_l (columns), Ehat_k, Fhat_k, dh_k = dim Fhat_k (rows); nu_m = A C^m - C^(m+2)/((m+1)(m+2)) (so nu_m 1 is a
column), rho_m = d C^m A - d p_m(C) with p_m = (J*)^2 t^m, bhat = b - d(I-C). START: c_1 = 0. END: c_n = 1 and b_n = 0.
v := nu_0 1 = A1 - c^2/2, u := nu_1 1 = Ac - c^3/6. L3, L4: monic shifted Legendre polynomials on [0,1] (orthogonal to
P_2, P_3). K_x: the reproducing kernel of P_3 at x for <.,.> (<K_x q> = q(x) for deg q <= 3); K_1 = 4(35t^3 - 45t^2 +
15t - 1) (roots R1 = the three interior nodes of the 4-point Radau IIA rule), K_0 = -4(35t^3 - 60t^2 + 30t - 4) (roots
R0 = interior nodes of Radau IA). S_RKN(p) = least s for which an explicit RKN method of order p exists.

## 1. Status

**Not fully proved yet; the open part is now one branch.** The reduction of a 6-stage method of order 7 to 25
polynomial systems (E_ij, F_i6, T_i6) is re-derived and confirmed [P] (Section 2). New in this session:
- **The branches "END only" (systems E_ij) and "START only" (systems T_i6) contain no method** [P, with exact
  resultant and root-location checks [X], `check_hand.py`], Section 4, over C (not only over R; the proofs never use
  reality of the unknowns). Hence the 15 systems E_ij and the 5 systems T_i6 have no solution over C (Section 4(h)).
  These hand proofs replace 20 of the 25 systems. Checked twice.
- **Remaining: the branch "neither"** (systems F_16, F_26, F_36, and F_46, F_56 or G_46, G_56). This branch is **[M]
  only**: empty modulo four primes (65521, 1073741789, 2147483629; and 1000000007 for F_16, F_26, F_36, G_46, G_56 in
  check B, own inputs), but no exact certificate and no hand proof yet.
- All 25 systems and G_46, G_56 are empty modulo 65521 (author's run), 1073741789 and 2147483629 [M] (Section 6).
- Exact certificates 1 = sum m_i f_i over Q [X] were obtained only for E_12 and E_23 (now superseded by the hand proof
  of the END-only branch, but kept as an independent check of that branch). For the other systems every exact route
  tried ran out of time or memory (Section 5).

So **S_RKN(7) = 7 holds if the branch "neither" (5 systems) has no real point** (no complex point would suffice too);
S_RKN(7) in {6, 7} remains open until then.

Upper bound: S_RKN(7) <= 7 by Hairer's 7-stage method of order 7 (Hairer 1977, Numer. Math. 27, Table 6 [Q]; order
checked from the printed values rounded to 20 digits [N], `../methods_known/hairer1977_o7_s7_table6.txt`).

**Literature (Fehlberg 1972, NASA TR R-381, `literature/19720012011.pdf`)** [Q]. No statement about the least number
of stages for order 7, and no claim about 6 stages. His seventh-order formula RKN 7(8) uses "nine evaluations per step, a
tenth evaluation being taken over as first evaluation for the next step" (printed p. 24 = PDF p. 32); RKN 6(7) uses
seven evaluations per step plus one taken over (p. 28 = PDF p. 36); the comparison with Nystrom's and Albrecht's
formulas (p. 35 = PDF p. 43) is about evaluations per step with step-size control, not about minimal stage numbers. The
abstract (PDF p. 3) claims only "fewer evaluations per step than other Runge-Kutta-Nystrom formulas" under step-size
control. (Text extracted with pdftotext; the scan's OCR is poor, so I searched for "minim", "least", "fewest",
"impossib", "evaluations per step" and read the hits; a statement phrased otherwise could have been missed.)

## 2. Reduction to 25 systems [P] (step 4 of the task)

Suppose a 6-stage method of order 7 exists (over C; a real one is a complex one). Only the conditions of linear problems
are used. (For autonomous y'' = f(y) the same conditions are necessary: add the component tau'' = 0, tau(0) = t_0,
tau'(0) = 1, whose stage values are t_0 + c_i h exactly.)

**(a) Minimality.** By Theorem 2 of `../NOTES.md` (n >= p-1 = 6), 6 is the fewest stages. Minimality is used only to get
d_6 != 0 (if d_6 = 0 then b_6 = d_6(1-c_6) = 0 once bhat = 0, or b_6 = 0 under END, and stage 6 can be deleted) and in
Lemma 2 / 3(b)-(c) of `../NOTES.md`.

**(b) d_3 = dh_3 = 1 and bhat = 0 in every case** (a shorter proof of Lemma 6 of `../NOTES.md`, without generalized
tableaux). Since 2*3 <= p-1, dim E_3 = 4 + d_3. The cut (I) with k = l = 3 gives 6 >= dim E_3 + dh_3 = 4 + d_3 + dh_3.
Lemma 1 with j = 1 gives d_3 >= d_1 + 1 = 1 and dh_3 >= dh_1 + 1 >= 1. Hence d_3 = dh_3 = 1 and dh_1 = 0; as
Fhat_1 = span{bhat}, bhat = 0, i.e. b = d(I-C). (I rechecked the row half of Lemma 1 for j = 1: z = d(I-C) has
zA - z(I-C)^2/6 = rho_0 - rho_1 in Fhat_3.) With b = d(I-C), the b-condition of w equals the d-condition of w minus that
of Cw (checked exactly, `check_dropb.py`: 20 of 20), so only the 33 d-conditions remain; dropping the b-conditions does
not change the ideal (option `dropb` of `gen7.py`).

**(c) Branches** (with bhat = 0, END is equivalent to c_6 = 1).
- *START and END*: Lemma 3(c) (e_6 not in E_3, since 2*3 = p-1 and START) improves (b) to 6 >= dim E_3 + 1 + dh_3 = 7.
  Impossible.
- *END only* (c_6 = 1, c_1 != 0): Lemma 2 gives d_2 >= 1, so d_2 = d_3 = 1. Lemma 3(c) with l = 2 improves the cut (I)
  with l = 2, k = 4 to 6 >= dim E_2 + 1 + dh_4 = 5 + dh_4, so dh_4 <= 1 and (Lemma 1) dh_2 = 0, dh_3 = dh_4 = 1.
  dh_2 = 0 means rho_0 = 0. Lemma 5 (Fhat_3 = Fhat_4 of dimension 1) gives i < j with c_i = c_j.
  **System E_ij**: d-conditions, b = d(I-C), c_6 = 1, rho_0 = 0, c_j = c_i (c_i = 1 if j = 6). 15 systems.
- *Neither* (c_1 != 0, c_6 != 1): d_2 >= 1, dh_2 >= 1 (Lemma 2), so F_2 = F_3 = span{v} and Fhat_2 = Fhat_3 =
  span{rho_0}. C v and u lie in span{v}; v_1 = -c_1^2/2 != 0 and u_1 = -c_1^3/6 give (c_k - c_1) v_k = 0 and
  u = (c_1/3) v ("FF"). rho_0 C and rho_1 lie in span{rho_0}; the last entries are -d_6(1-c_6)^2/2 != 0 and -d_6 p_1(c_6),
  so (c_j - c_6)(rho_0)_j = 0 and (1-c_6)^2 rho_1 = 2 p_1(c_6) rho_0 ("ROWS"). rho_0 is supported on {j: c_j = c_6} with
  entry sum 0, so c_i = c_6 for some i < 6. **System F_i6**: d-conditions, b = d(I-C), c_6 = c_i, FF, ROWS. 5 systems.
- *START only* (c_1 = 0, c_6 != 1): Fhat_2 = Fhat_3 = span{rho_0} as above (ROWS, repeated node c_i = c_6). Lemma 3(d)
  improves the cut (II) with k = 2, l = 4 to 6 >= d_4 + dim Ehat_2 + 1 = d_4 + 5, so d_4 = 1, d_2 = 0 (A1 = c^2/2) and
  F_3 = F_4 = span{u}. If c_2 = 0 then a_21 = 0 and stages 1, 2 coincide; merging them gives 5 stages, against
  Theorem 2. So c_2 != 0, u_2 = -c_2^3/6 != 0, and (c_k - c_2) u_k = 0, nu_2 1 = (c_2/2) u ("TF").
  **System T_i6**: d-conditions, b = d(I-C), c_1 = 0, c_6 = c_i, A1 = c^2/2, TF, ROWS. 5 systems.

Every 6-stage method of order 7 is a point of one of the 25 systems. The dimension vectors agree with
`../equality_cases.py 7 6` [X] (neither: d, dh = 0 0 1 1 2 ...; END only: dh = 0 0 0 1 1 ...; START only:
d = 0 0 0 1 1 ...; START and END: none).

**About G_i6.** G_i6 = (d-conditions, b = d(I-C), c_6 = c_i) contains F_i6 and T_i6. `../NOTES.md` 3.9 says "G_i6 is
empty iff both F_i6 and T_i6 are". What holds [P]: a point of G_i6 that is a 6-stage method of order 7 lies in F_i6
(neither), in T_i6 (START only; c_2 = 0 excluded as above) or in some E_kl (END only); so G_i6 is empty if F_i6, T_i6
and all E_kl are. (The "iff" of `../NOTES.md` 3.9 misses the END-only points of G_i6 with c_i = c_6 = 1, which lie in
E_i6, not in F_i6 or T_i6; check A.) G_16, G_26, G_36 are not needed. G_46 and G_56 can replace F_46, T_46, F_56, T_56.

## 3. Inputs and logs of the earlier session (step 1)

- Author's logs, `~/rk_rkn/ms/` on the workstation (read 2026-12-11): `batchFT_65521.log`: all 15 E_ij [1]
  (05:34-05:39, at most 1.04 GB); `batchR.log`: G_12, G_13, G_14, G_46, G_56 [1], G_36 stopped at its time limit;
  `batchR_65521.log`: G_26 and G_16 stopped at 3600 s (6.7 and 10.5 GB); `batchB_65521.log`: F_i6 and T_i6, i = 1..5,
  all [1] (finished 06:04-06:26; at most 2.27 GB). [M, one prime]
- **Second prime:** every msolve input or output in `~/rk_rkn/ms/` is modulo 65521. The only runs of these systems
  modulo a second prime before this session were checker A's (G_46 and E_25 modulo 1073741789, own inputs,
  `../../checks/rkn_a/CHECK.md` Section 6). **FINDINGS 180's "17 of 20 ... empty modulo 65521 and a second prime" is not
  supported by the record**: 2 of 20 had a second prime. (This session's runs, Section 6, now cover all of them.)
- Generators: `gen_ms.py` writes expanded polynomials (asserts that no parenthesis is written), reduces every
  coefficient modulo the prime (65521 < 2^31), and the batches call the current-source build `~/rk_msolve/inst/bin/msolve`
  (prints version 0.11.0; `inst` links to the build from source, see project CLAUDE.md). The options encode Section 3.9
  as stated (E: bhat0, rho0, c6=1 and R_ij, or c_i = 1 when j = 6; G: bhat0, R_i6; F: + FF, ROWS; T: + c1=0, TF, ROWS).
- Independent generator `gen7.py` (words instead of trees, own substitutions): its inputs modulo 65521 are **the same
  sets of polynomials up to nonzero scalars** as the author's for all 30 files (15 E, 5 G, 5 F, 5 T) [X], `cmp7.py`,
  `logs/mkinputs.log`.
- `gen7.py` validated on exact methods [X] (`val7.py`): every generated polynomial vanishes at Nystrom's order-5
  method (p = 5), the exact order-6 methods q13, q14 (p = 6, with bhat0 and rho0), Hairer 1977 Table 7 and DEP 1987b
  (order 8; p = 8, and p = 7 with bhat0; DEP also with rho0); a perturbation d_n += 1/1000 violates 12 to 61 of them, and
  the order-8 method violates 55 of 142 order-9 polynomials. `rho_1`, `rho_2` definitions checked on Hairer's order-8
  method (rho_1 c^m = 0 for m <= 4, rho_2 c^m = 0 for m <= 3).

## 4. The branches END only and START only are empty [P + X]; structure of the branch neither

All statements are consequences of the branch dimensions of Section 2(c) and the cuts; "class of x" = the set of stages
with node x. Exact checks: `check_hand.py` [X] (identities p_0 - p_1 = (1-t)^3/6, p_1 - p_2 = (1-t)^3(1+t)/12 with
p_m = (J*)^2 t^m; roots of K_1/4 = 35t^3 - 45t^2 + 15t - 1 and K_0/4 = -35t^3 + 60t^2 - 30t + 4 are real, simple and
in (0,1) (isolating intervals); the resultants below). **[corrected, check A]** All resultants below are computed with
K_1/4 and K_0/4 (for K_1 itself, res(K_1(t), K_1(3t)) = 288096256000 = 4^6 * 70336000). The Radau IIA and IA weights are
positive [P]: for an interior node r_k, the Lagrange polynomial l_k has degree 3 and the rule is exact to degree 6, so
w_k = int_0^1 l_k^2 > 0 (check B); the endpoint weights are 1/16. Only "nonzero" is needed; check A also shows it exactly
[X] (res(K, N) = +-73530625/1728, where N(r) is the weight numerator). (`check_hand.py` evaluates the weights at 30
digits [N].)

**(d) Kernel and Legendre relations.**
- END only: e_6 is orthogonal to Fhat_3 (Lemma 3(c)) and E_3 = ann(Fhat_3) (dimensions 5 and 1), so
  e_6 = P(C)1 + alpha v with deg P <= 3; pairing with d C^a (a <= 3; d C^a v = 0) gives <t^a P> = d_6, so P = d_6 K_1:
  **d_6 K_1(c_k) + alpha v_k = delta_k6** (k = 1..6). Ehat_4 = Ehat_3 = ann(v) gives
  d_k (L4 + beta L3)(c_k) = gamma (rho_1)_k. Fhat_3 = Fhat_4 = span{rho_1} gives rho_1 C = mu rho_1 and
  **rho_2 = lambda' rho_1** (rho_2 lies in Fhat_4).
- Neither: E_4 = E_3 (Fhat_2 = span{rho_0} is orthogonal to E_4, dim E_3 = 5 = dim ann(rho_0)), so c^4 = P(C)1 + alpha v
  with t^4 - P = L4 + beta L3 (pairing with d C^a, a <= 2): **(L4 + beta L3)(c_k) = alpha v_k**; rows likewise:
  **d_k (L4 + beta' L3)(c_k) = gamma (rho_0)_k**.
- START only: e_1^T is orthogonal to F_3 and Ehat_3 = ann(u), so e_1^T = d K_0(C) + gamma rho_0:
  d_k K_0(c_k) + gamma (rho_0)_k = delta_1k; and E_4 = E_3 gives **(L4 + beta L3)(c_k) = alpha u_k**.
(`gen7.py` options XE6, XROWE, XCOLV, XROW0, XE1, XCOLU.)

**(e) Column lemma.** Let j be a stage with d_j != 0, c_j != 1, (rho_0)_j = (rho_1)_j = 0, and suppose all later stages
i > j have the same node x. Then X = sum_{i>j} d_i a_ij satisfies X = d_j p_0(c_j) and x X = d_j p_1(c_j), so
d_j (1-c_j)^2 (3x - 2 - c_j)/6 = 0: **3x = 2 + c_j**. If instead the later stages have nodes in {x, 1}, stage 6 has
node 1 and also (rho_2)_j = 0, then with X (node x) and Y = sum of d_i a_ij over the later stages with node 1
**[corrected, check A]** (in every use below, stage 6 is the only such stage, so Y = d_6 a_6j): X + Y = d_j p_0(c_j), xX + Y = d_j p_1(c_j),
x^2 X + Y = d_j p_2(c_j); subtracting, (1-x) X = d_j (1-c_j)^3/6 and x(1-x) X = d_j (1-c_j)^3(1+c_j)/12, so
**2x = 1 + c_j**; and if only stage 6 follows (j = 5), (1-c_5)^3 d_5/6 = 0, impossible.

**(f) END only is empty.** Here c_6 = 1, rho_0 = 0, F_2 = F_3 = span{v} (c_1 != 0, so FF holds), v is supported on
S1 = class of c_1, and d_6 != 0. For k not in S1: v_k = 0, so (A1)_k = c_k^2/2 and (Ac)_k = c_k^3/6.
- *c_1 = 1.* For k with c_k != 1, (d) gives K_1(c_k) = 0. The first such stage k has all earlier nodes 1, so
  (Ac)_k = (A1)_k, i.e. c_k^3/6 = c_k^2/2, c_k in {0, 3}; but K_1(0), K_1(3) != 0. So all nodes are 1, against d c = 1/2.
- *c_1 != 1.* Then 6 is not in S1, so 16 d_6 = 1 and K_1(c_k) = 0 for every k in T := {2..5} minus S1: these nodes lie in
  R1. If T is empty, there are only the nodes c_1 and 1, too few for exactness 6. For k0 = min T all earlier stages lie in
  S1, so (Ac)_k0 = c_1 (A1)_k0 gives c_k0 = 3c_1 (c_k0 != 0). If c_1 were in R1, then r and 3r would both lie in R1:
  excluded, res(K_1/4(t), K_1/4(3t)) = 70336000 != 0. So the nodes are c_1, R1, 1 (5 points); a rule on 5 points exact to
  degree 6 is unique, so it is Radau IIA with weight 0 at c_1; its weights are positive, so every r in R1 is a node and
  every node class in R1 has nonzero weight. Hence |T| is 3 or 4.
  rho_1 != 0 is supported on one node class (rho_1 C = mu rho_1) and has entry sum 0, so that class has >= 2 stages;
  every stage j outside it has (rho_1)_j = (rho_2)_j = 0 (by (d)) and (rho_0)_j = 0.
  - |T| = 3, S1 = {1, s}, the three stages of T have distinct nodes, the support of rho_1 is in S1. If s != 5, stage 5 is
    alone in its class (d_5 != 0), and only stage 6 follows: impossible by (e). If s = 5: T = {2, 3, 4}, c_2 = 3c_1, and
    the column lemma at j = 4 (later stages 5 (node c_1) and 6) gives 2c_1 = 1 + c_4, i.e. 2c_2 = 3 + 3c_4, impossible
    since c_2 < 1 and c_4 > 0 (both in R1, a subset of (0,1)) **[corrected, check A]**. (Check B confirms this case, and
    every terminal contradiction of (f) and (g), by Groebner bases [1] over Q without inequalities.)
  - |T| = 4, S1 = {1}, one pair {k, l} of T shares a node r, the support of rho_1 is in {k, l}. If 5 is not in the pair,
    j = 5 gives a contradiction as before. If the pair is {k, 5} with k in {2, 3}: the column lemma at j = 4 (stage 4
    alone in its class; later nodes r, 1) gives 2r = 1 + c_4; if the pair is {4, 5}: at j = 3, 2r = 1 + c_3. Both need
    r, r' in R1 with 2r = 1 + r': excluded, res(K_1/4(t), K_1/4((1+t)/2)) = 137375/8 != 0 (8792000 for
    res(K_1/4(t), 8 K_1/4((1+t)/2)), the form computed in `check_hand.py`) **[corrected, check A, B]**.
  So no method lies in the branch END only: **all 15 E_ij are covered** [P + X].

**(g) START only is empty.** Here c_1 = 0, c_2 != 0, c_6 != 1, A1 = c^2/2, u is supported on S2 = class of c_2,
nu_2 1 = (c_2/2) u, rho_0 is supported on S6 = class of c_6 with (rho_0)_6 != 0, rho_1 = lambda rho_0.
- u_1 = 0 gives (L4 + beta L3)(0) = 0, beta = 2/7, and L4 + (2/7) L3 = -t K_0/140 [X]: every stage k not in S2 has a node
  in Z0 = {0} + R0, u_k = 0, so (Ac)_k = c_k^3/6 and (Ac^2)_k = c_k^4/12.
- Let k* be the first stage with node in R0 other than c_2; earlier nodes lie in {0, c_2}, so with
  sigma = sum of a_k*j over the earlier stages with node c_2: c_2 sigma = c_k*^3/6 and c_2^2 sigma = c_k*^4/12, so
  c_k* = 2c_2. Quadrature: the nodes lie in Z0 + {c_2}. If c_2 is in R0, the rule is Radau IA on Z0 (positive weights),
  so k* exists and r = c_2, 2r both lie in R0: excluded, res(K_0/4(t), K_0/4(2t)) = 8792000 != 0. So c_2 is not in Z0, the rule is
  Radau IA with weight 0 at c_2, every node of R0 occurs on a stage >= 3 outside S2, each R0 class has nonzero weight,
  and c_2 = c_k*/2.
- Of the stages 3..6 at least three carry the three R0 nodes; the fourth is in S2, has node 0, or repeats an R0 node.
  S6 has >= 2 stages and every stage j outside S6 has (rho_0)_j = (rho_1)_j = 0.
  (a) fourth stage in S2: S6 must be {2, 6} (otherwise stage 6 is alone in its R0 class); the column lemma at j = 5
  (alone in its class, only stage 6 follows) gives 3c_6 = 2 + c_5 with c_6 = c_2 = c_3/2 < 1/2: impossible.
  (b) fourth stage has node 0: S6 must be {1, 6}, c_6 = 0, and j = 5 gives 3*0 = 2 + c_5: impossible.
  (c) a repeated R0 node: S6 must be the pair {k, 6}; at j = 5 (k != 5) or j = 4 (k = 5) the column lemma gives
  3r = 2 + r' with r, r' in R0: excluded, res(K_0/4(t), K_0/4(3t-2)) = -70336000 != 0.
  So no method lies in the branch START only: **all 5 T_i6 are covered** [P + X].

**(h) From branches to systems [P]** **[corrected, check A: added]**. A point of E_ij over C satisfies all linear
conditions of order 7 (the dropped b-conditions follow from b = d(I-C), Section 2(b)) and has d_6 != 0 (otherwise stage 6
could be deleted, against Theorem 2), so it is a 6-stage method of order 7 for linear problems; it has c_6 = 1, i.e. END;
c_1 = 0 would give START and END, which is impossible; so it lies in the branch END only, which (f) excludes. A point of
T_i6 has c_1 = 0; c_6 = 1 would give START and END; c_2 = 0 is excluded by merging stages 1 and 2 (Theorem 2); so it lies
in the branch START only, which (g) excludes. Hence **the 15 systems E_ij and the 5 systems T_i6 have no solution over C**.

**(i) Neither (open, [M] only).** What is known [P]: every stage k with c_k != c_1 has v_k = 0 and (L4 + beta L3)(c_k) = 0, the
first such stage has node 0 or 3c_1, the rows give d_k (L4 + beta' L3)(c_k) = 0 for stages outside S6, and the column
lemma (first form) applies to every stage outside S6. Unlike (f), (g), beta is free (no stage forces a root), so the nodes
form a family; I did not finish this case. The 32 pattern systems F_S of `gen_pat.py` (S = the stages of 2..6 with node
c_1; for the others (L4 + be L3)(c_k) = 0, v_k = 0; c_k0 (c_k0 - 3c_1) = 0; c_1 != 0, c_6 != 1) cover this branch; all
32 are empty modulo 65521 [M]: 27 in under 1 s on the laptop (`logs/patterns_mod65521_laptop.log`), F_, F_3, F_4, F_5,
F_6 in 132-244 s on the workstation (at most 1.9 GB; `logs/ms_pat.log`). (Pattern systems for the other two branches, `gen_patE.py`,
`gen_pat.py` T_S, are all empty modulo 65521 [M] but are no longer needed.)

## 5. Exact certification over Q (step 3)

**Method.** A certificate is a list of cofactors m_i in Q[x] with sum_i m_i f_i = 1 for the generators f_i of the
system (with the b-conditions dropped, which leaves the ideal unchanged, Section 2(b)). It proves that the system has no
solution over C. It is produced by `cert.jl` (Groebner.jl `groebner_with_change_matrix` over QQ, DegRevLex, variables
ordered d, a, c), checked there in exact arithmetic (AbstractAlgebra over QQ), written to `certs/NAME.cert`, and checked
again by `verify_cert.py` (own parser and dictionary arithmetic with Python Fractions, no algebra library). A corrupted
certificate (one coefficient changed) fails the check.

**Positive control** [X]: PC1 = (6,5) linear conditions with b = d(I-C), rho_0 = 0, nodes 0, 1/4, 1/2, 3/4, 1 (the
structure of the exact method q14): Groebner.jl over QQ returns a basis of 15 linear polynomials whose unique solution
is exactly q14 (a_52 = 3/7, a_53 = -1/14, d = 7/90, 16/45, 2/15, 16/45, 7/90, ...); Singular std over QQ gives 15
elements, dimension 0; msolve modulo 1073741789 and 2147483629 gives a 15-element basis (not [1]).

**Results.**
- E_12: certificate with 1441 cofactor terms (degree <= 7), 10 s; a second certificate from `cert2.jl` (1246 terms).
  Both checked by `cert.jl`/`cert2.jl` and by `verify_cert.py`. [X]
- E_23: certificate with 2952 terms, 15 s; checked twice. [X]
- All others: no certificate. What was tried (logs in `logs/`):
  - Singular 4.4.1 `std` over QQ (E_12: no result in 4.5 min, 2 GB) and `slimgb` over QQ with variables ordered d, a, c
    (E_12: no result in 5 min; modulo 65521 the same `slimgb` takes 5 s, `std` > 40 s with every ordering tried).
  - `cert.jl` (change matrix over QQ): E_13 (20 min, stopped), E_14 (240 s limit, 4.8 GB), with the extra structure FF
    (E_13: 10 min, 9.8 GB), FF + EROW (E_13: 5 min, 7.4 GB), all of Section 4(d) (E_13: 10 min, 10.2 GB; E_12 slower than
    without it); pattern systems Ei_23 (5 min, 3.5 GB stopped), T_3 (300 s, 8.4 GB).
  - `cert2.jl` (change matrix modulo p, then exact solve on its monomial support): works for E_12; for E_13 the change
    matrix modulo p did not finish in 6 min.
  - `cert_h.jl` (homogenize; Groebner.jl `certify=true`, which is guaranteed for homogeneous ideals; h^k in the basis
    would prove emptiness): E_12 and T_3 did not finish in 150 s.
  Diagnosis: Groebner.jl's plain F4 modulo p takes 0.12 s on T_3 (msolve 0.04 s), but with the change matrix it does not
  finish in 170 s; the time goes into tracking cofactors (`basis_changematrix_addmul!`). The certificates appear to be
  large even for small, very constrained systems.

## 6. Table of systems (step 2 and 3)

[1] = reduced Groebner basis {1} (no solution over the algebraic closure of F_p); times and peak memory of msolve
(current-source build, 1 thread). The 65521 column is the author's run (`~/rk_rkn/ms/`); my inputs modulo 65521 are the
same polynomial sets up to scalars, so that run was not repeated. Check B, with its own generator: all 30 inputs agree
with its own at all three primes; modulo a fourth prime, 1000000007 (own inputs), E_12, T_16, G_46, G_56, F_16 (1538 s),
F_26 (435 s), F_36 (1771 s) are all [1] and PC1 gives the 15-element basis of q14 [M] (`../../checks/rkn_order7_b/`).
"Open" in the last column: no exact proof; for G_46, G_56, F_i6 the evidence is [M] only.

| system | variables / polys | mod 65521 (author) | mod 1073741789 | mod 2147483629 | over Q / by hand |
|---|---|---|---|---|---|
| E_12 | 25 / 58 (38 without b-cond.) | [1] | [1] 0 s | [1] 0 s | **[X] certificate**; branch empty by 4(f) [P] |
| E_13 | 25 / 58 | [1] | [1] 0 s | [1] 0 s | branch empty by 4(f) [P] |
| E_14 | 25 / 58 | [1] | [1] 1 s | [1] 1 s | branch empty by 4(f) [P] |
| E_15 | 25 / 58 | [1] | [1] 218 s, 1.1 GB | [1] 230 s, 1.1 GB | branch empty by 4(f) [P] |
| E_16 | 25 / 58 | [1] | [1] 107 s, 0.7 GB | [1] 112 s, 0.7 GB | branch empty by 4(f) [P] |
| E_23 | 25 / 58 | [1] | [1] 0 s | [1] 0 s | **[X] certificate**; branch empty by 4(f) [P] |
| E_24 | 25 / 58 | [1] | [1] 0 s | [1] 0 s | branch empty by 4(f) [P] |
| E_25 | 25 / 58 | [1] | [1] 35 s | [1] 38 s | branch empty by 4(f) [P] |
| E_26 | 25 / 58 | [1] | [1] 25 s | [1] 27 s | branch empty by 4(f) [P] |
| E_34 | 25 / 58 | [1] | [1] 0 s | [1] 0 s | branch empty by 4(f) [P] |
| E_35 | 25 / 58 | [1] | [1] 1 s | [1] 1 s | branch empty by 4(f) [P] |
| E_36 | 25 / 58 | [1] | [1] 0 s | [1] 0 s | branch empty by 4(f) [P] |
| E_45 | 25 / 58 | [1] | [1] 0 s | [1] 0 s | branch empty by 4(f) [P] |
| E_46 | 25 / 58 | [1] | [1] 0 s | [1] 0 s | branch empty by 4(f) [P] |
| E_56 | 25 / 58 | [1] | [1] 0 s | [1] 0 s | branch empty by 4(f) [P] |
| G_46 | 26 / 53 | [1] | [1] 4 s | [1] 4 s | open |
| G_56 | 26 / 53 | [1] | [1] 0 s | [1] 1 s | open |
| T_16 | 25 / 75 | [1] | [1] 1 s | [1] 0 s | branch empty by 4(g) [P] |
| T_26 | 25 / 74 | [1] | [1] 3 s | [1] 4 s | branch empty by 4(g) [P] |
| T_36 | 25 / 75 | [1] | [1] 9 s | [1] 9 s | branch empty by 4(g) [P] |
| T_46 | 25 / 75 | [1] | [1] 9 s | [1] 9 s | branch empty by 4(g) [P] |
| T_56 | 25 / 75 | [1] | [1] 10 s | [1] 11 s | branch empty by 4(g) [P] |
| F_16 | 26 / 71 | [1] | [1] 1756 s, 2.7 GB | [1] 1674 s, 2.7 GB | open |
| F_26 | 26 / 72 | [1] | [1] 429 s, 1.2 GB | [1] 504 s, 1.2 GB | open |
| F_36 | 26 / 72 | [1] | [1] 1815 s, 2.6 GB | [1] 2098 s, 2.6 GB | open |
| F_46 | 26 / 72 | [1] | [1] 2 s | [1] 1 s | open (G_46 suffices) |
| F_56 | 26 / 72 | [1] | [1] 1 s | [1] 2 s | open (G_56 suffices) |
| PC1 (control) | 15 / 36 | - | 15 elements | 15 elements | 15 elements, = q14 [X] |

## 7. Files, reproduction, open items

**Files (this folder).** `gen7.py` (independent generator; options documented in its header), `val7.py` (validation
on exact methods), `cmp7.py` (comparison of msolve inputs), `check_dropb.py`, `systems.txt` (the systems and the author's
file names), `mkinputs.sh`, `runms.sh`, `runcert.sh`, `cert.jl`, `cert2.jl`, `cert_h.jl`, `modp_test.jl`,
`verify_cert.py`, `gen_patE.py`, `gen_pat.py`, `check_hand.py` (exact checks for Section 4), `runsing.sh`,
`runsing2.sh` (Singular attempts). `certs/`: the two certificates. `logs/`: msolve logs per prime, certificate logs, input comparisons.
Workstation: `~/rk_rkn_o7/` (inputs in `ms/`, `sing/`, `singd/` (b-conditions dropped), `singe/`, `singf/`, `singx/`
(extra structure), `singp/`, `singq/`, `ms_pat/` (patterns); outputs in `cert*/`, `logs/`; PIDs in `pids_*.txt`;
Julia environment `jlenv/` = copy of an existing Groebner.jl environment plus Nemo).

**Reproduce.** `python3 gen7.py 7 6 bhat0,rho0,c6=1,R12 ms out.ms 1073741789` then
`msolve -g 2 -f out.ms -o out.out`; `python3 gen7.py 7 6 bhat0,dropb,rho0,c6=1,R12 sing E12.sing`, then
`julia --project=jlenv cert.jl E12.sing E12` and `python3 verify_cert.py E12.sing E12.cert`.

**Open.**
1. The branch "neither" (F_16, F_26, F_36; F_46, F_56 or G_46, G_56): a hand proof continuing Section 4(i), or exact
   certificates. Routes for certificates: (a) a tool that keeps the F4 trace (each new row as a combination of earlier
   rows) and checks it step by step over Q, instead of expanding cofactors (Groebner.jl's change matrix spends its time in
   `basis_changematrix_addmul!`); (b) Magma or Maple (exact GroebnerBasis over Q), if available; (c) the 32 pattern
   systems F_S, which are smaller.
2. The partial results on the branch neither (Section 4(i)) are not checked.
3. An exact or interval certificate of a 7-stage method of order 7 (the upper bound currently rests on Hairer 1977 [Q]
   and a 20-digit numerical check [N]).

**Jobs.** None running. All runs of this note have finished (cores 35, 36 free). The last ones: F_36 modulo
2147483629 [1] (2098 s, 2.6 GB); the F patterns F_, F_2..F_6 modulo 65521 [1] (`logs/ms_pat.log`); Groebner.jl
certificate attempts for F_56, F_46, G_56, G_46 with two variable orders all hit the 300 s limit (3.2-7.9 GB;
`logs/certd8.log`, `logs/certdf.log`).

## 8. Checks

- **Check A** (`../../checks/rkn_order7_a/CHECK.md`): Section 2 and Section 4(d)-(g), every step re-derived; identities,
  kernels, root locations and resultants recomputed with own code; the column lemma confirmed by elimination on a
  generic tableau (with a negative control showing that rho_2 = lambda' rho_1 is needed); lemma mechanisms tested on known
  methods (positive and negative controls). Verdict: holds with minor corrections, all applied above: (1) Y in the second
  form of the column lemma; (2) c_4 > 0 in 4(f), |T| = 3; (3) scalings of the resultants; (4) Radau weights nonzero
  exactly; (5) the link from branches to systems, Section 4(h). Also: the proofs give emptiness over C. Not checked by A:
  4(i), Sections 5, 6.
- **Check B** (`../../checks/rkn_order7_b/CHECK.md`): own derivation of the reduction; 4(d)-(g) line by line, with every
  terminal contradiction confirmed as a Groebner basis [1] over Q; own generator agreeing with all 30 inputs at all three
  primes; the three certificates verified with own code (sympy over QQ), each failing after one coefficient is changed;
  modular runs at a fourth prime (Section 6). Verdict: holds; wording remarks (resultant scaling, F_36 caveat) applied.
