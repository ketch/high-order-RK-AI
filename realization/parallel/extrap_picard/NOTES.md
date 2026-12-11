# Extrapolation and Picard (deferred correction) constructions for parallel methods

Date: 2026-12-11. Research agent for the realization supervisor (user's request: assess whether extrapolation and
Picard iteration, as in Ketcheson and bin Waheed 2014, or variants, improve the project's results on parallel
methods). **Checked twice (`../../checks/extrap_picard_a/CHECK.md`, `../../checks/extrap_picard_b/CHECK.md`);
corrections applied** (marked "[corrected, check A/B]"; see Section 10).

**Labels.** [P] proved here (complete argument in this file, possibly resting on a quoted theorem); [X] exact
computation over Q (or in exact integer arithmetic); [M] exact computation modulo the prime 67108859 (2^26 - 5);
[N] numerical (floating point); [Q] quoted, with location; [H] heuristic, interpretation or conjecture.

**Notation** (as in `../NOTES.md`, `../NOTES2.md`). An explicit RK method (A, b), c = A1, s stages. The *level* of a
stage is the length of the longest dependency chain ending at it (stage 1 has level 0); the *depth* is 1 + the largest
level (the number of sequential f-evaluations). A *schedule in D steps* puts stage 1 at step 0 and every other stage
at a step in 1..D-1 after all stages it depends on; it runs on max (stages per step) processors.
**P(p)** = least number of processors over methods of classical order p with a schedule in p steps (depth p, the least
possible); **P_lin(p)** the same for linear order p (the caterpillar conditions, order p for y' = M(t)y);
**P(p, D)** the same with D steps (D >= p). **S_dep(p)** = least number of stages for order p at depth p.
Ketcheson-bin Waheed's s_seq and P (processes) are our depth and processors: their s_seq is the longest path in the
dependency graph counted in f-evaluations, i.e. our depth [Q, eq. (9), p. 183]; their P is the least number of
processes that attains s_seq [Q, p. 184], i.e. our processor count for a schedule in s_seq steps. So their Table 1
entries with s_seq = p are upper bounds on P(p) in our sense.

A *chain* (kind, H, m): m stages started from stage 1 (y0 at node 0):
- 'mid' (explicit midpoint, Euler start, no smoothing): y_1 = y0 + H f(y0), y_(k+1) = y_(k-1) + 2H f(y_k);
- 'eul' (explicit Euler): y_(k+1) = y_k + H f(y_k).
A *skeleton* is a set of chains sharing stage 1, with weights b free on all stages. The order conditions are then
linear in b. For n steps of size H = 1/n the value y_n needs the chain stages y_1..y_(n-1) (m = n-1 stages), so the
chain has depth n. Chains are independent apart from stage 1, so McNaughton's wrap-around rule schedules any
skeleton whose chains have length <= D-1 in D steps on ceil((s-1)/(D-1)) processors (proof:
`../../checks/literature_a/CHECK.md`, Section 3) [P]. *GBS(n_1, ..., n_r)* = midpoint chains with n_j steps of size
1/n_j, output = Aitken-Neville h^2-extrapolation of the r values y_(n_j).

Paper: D. I. Ketcheson and U. bin Waheed, *A comparison of high-order explicit Runge-Kutta, extrapolation, and
deferred correction methods in serial and parallel*, Commun. Appl. Math. Comput. Sci. 9 (2014), no. 2, 175-200,
doi:10.2140/camcos.2014.9.175 (from the PDF `literature/2014_hork.pdf`) [Q]. Called KbW below.

## 0. Summary

1. **New: odd-step midpoint extrapolation gives P(p) <= ceil(p/4) for every odd p [P, with Q of a theorem in
   Hairer-Norsett-Wanner].** Take GBS with the *odd* step numbers n = 1, 3, 5, ..., p (p = 2r-1; n = 1 is one Euler
   step and costs no stage beyond stage 1). Stages: 1 + sum (n-1) = (p^2 + 3)/4; depth p; order exactly p; schedule
   in p steps on ceil(r/2) = ceil((p+1)/4) = ceil(p/4) processors (p odd). Proof in Section 2 (Gragg's h^2-expansion
   for odd indices, HNW I, Theorem II.9.3). Exact rational tableaux, verified for every tree of order <= p in exact
   arithmetic, for p = 3, 5, 7, 9, 11, 13, 15 (`methods/`) [X]. Consequences:
   - **P(11) <= 3 [X]** (31 stages; record was 4, truncated GBS). P(11) is 2 or 3.
   - **P(15) <= 4 [X]** (57 stages; record was 5, truncated GBS r = 8).
   - **P(7) = 2 exactly [X + P]**: a 13-stage rational method of order 7 at depth 7 on 2 processors, with the proved
     lower bound P(p) >= 2 for p >= 5 (a schedule in p steps on one processor has at most 1 + (p-1) = p stages, and no
     explicit p-stage method has order p >= 5 by Butcher's barrier [Q, HNW I, Section II.5]; `../NOTES.md` Section 4,
     FINDINGS 168) [corrected, check A: source added]. Before, P(7) <= 2 was numerical only (FINDINGS 169).
   - Fewer stages at the same processor count: order 9 with 21 stages (truncated GBS 25; numerical 24), order 13
     with 43 (49), so **S_dep(9) <= 21, S_dep(11) <= 31, S_dep(13) <= 43, S_dep(15) <= 57 [X]**.
   - For odd p, ceil(p/4) = floor(p/4) + 1, the value of the conjecture P(p) = ceil(p/4) of `../NOTES2.md` Section 6.
     With GBS for even p (floor(p/4) + 1), the conjecture's upper side now holds for every p except p = 0 mod 4,
     where extrapolation gives p/4 + 1 (P(8) = 2 is known numerically).
   - The *order* of odd-index midpoint extrapolation is in the literature (HNW I pp. 237-238, dense output for GBS);
     what is new here, if anything, is its use as a parallel method on ceil(p/4) processors [H] (Section 2, Novelty)
     [corrected, check B].
2. **p = 8: no improvement from chain skeletons** [corrected, check B: only p = 8 was searched; for p = 12, 16 and
   p = 0 mod 4 in general this is [H]]. Exhaustive search over the skeletons of midpoint and Euler chains with steps
   1/n (each chain started from y0, no coupling between chains), with free b: order 8 at depth 8 has no feasible
   skeleton with 14 non-root stages (2 processors). For n <= 9 this holds exactly over Q, also when a midpoint and an
   Euler chain with the same H share their first stage (check B: 244,224 skeletons without and 560,124 with such
   shared pairs, none feasible) [X]; for the wider libraries (n <= 12; H = k/n) it is [M], without shared pairs. The
   same for linear order 8 [M]. Adding a final layer of up to 4 stages with free rows to the order-7 odd skeleton did
   not reach order 8 in 8 starts (K = 2: 6 starts, K = 4: 2; check B: 28 more starts, same plateau 0.089), nor linear
   order 8 in 3 starts [N] [corrected, check B]. The only skeletons at the least stage count for p = 5, 6, 7 are the
   odd-step and GBS skeletons themselves (exact over Q by check B, with and without shared pairs) [X].
3. **Picard / deferred correction does not help at depth p.** KbW's DC-Euler with theta = 0 has depth 2(p-1), not p
   [Q, Table 1]; Picard iteration from the constant predictor (depth p) with a fixed node set needs m >= p/2 - 1
   processors even with free b (Section 4) [P], and for equispaced nodes it reaches only the order of the
   underlying quadrature ([M] here; [X] by check B's exact rerun) [corrected, check B: label]. PIRK-type correctors give ceil(p/2) [Q, notes]. Extrapolation beats all of these by a
   factor of about 2.
4. **Where these families cannot help: lower bounds** (Section 5). They are constructions; they give upper bounds
   on P(p) only. The open lower bounds (P(9) >= 3, P(11) >= 3, P(p) growing like p) are unaffected.
5. **Skeel-Tam 1992** (read at the coordinator's request; Section 6): nothing in it bears on P(p) for classical or
   linear (time-dependent) order beyond what the notes have; its Corollary 1 shows that for y' = lambda y
   (constant-coefficient linear problems) more than one processor never helps a one-step method.

## 1. Table: processors, depth and stages of each family

p = order. "P at depth p" = processors of the family with a schedule in p steps (our P). Counting is ours (McNaughton
for independent chains); where KbW give a value it agrees.

| family | orders p | stages s | depth | processors at depth p | status |
|---|---|---|---|---|---|
| Euler extrapolation, steps 1, 2, ..., p (Ex-Euler) | all | (p^2-p+2)/2 | p | ceil(p/2) | [Q] KbW Table 1; [P] McNaughton: chains of n-1 stages, total p(p-1)/2 in p-1 slots |
| midpoint extrapolation GBS(2, 4, ..., p) (Ex-Midpoint) | even | (p^2+4)/4 | p | floor(p/4)+1 = ceil((p+2)/4) | [Q] KbW Table 1; [P] `../../checks/literature_a/CHECK.md` |
| truncated GBS(2, ..., p+1), last stage dropped, b re-solved | odd | (p+1)^2/4 | p | ceil((p+3)/4) = floor((p+1)/4)+1 | [X] r = 2..8, `../truncgbs_check/`; general order [H] |
| **odd-step GBS(1, 3, ..., p)** (this note) | odd | **(p^2+3)/4** | p | **ceil((p+1)/4) = ceil(p/4)** | **[P]** (Section 2); [X] p <= 15 |
| DC-Euler, theta = 0 (discrete Picard, Euler predictor) | all | (p-1)^2+1 | **2(p-1)** | (p-1 processes at depth 2(p-1)) | [Q] KbW Table 1, Fig. 4; not depth p |
| DC-Euler, theta != 0 | all | p(p-1) | p(p-1) | (1) | [Q] KbW Table 1; sequential |
| Picard from y0, m fixed nodes (plus node 0), free b | <= quadrature order of {0, c} | 1 + m(D-1) | D | m, with m >= p/2 - 1 needed | [P] Section 4; equispaced m = 1..4: [M] here, [X] check B |
| PIRK (Gauss / Radau IIA correctors) | even / odd | about p^2/2 | p | ceil(p/2) / floor((p+1)/2) | [Q] `../README.md`, `../truncgbs_check/CHECK.md` Section 4 |

Values of P(p) (best upper bound before this note, and now):

| p | 7 | 8 | 9 | 10 | 11 | 12 | 13 | 14 | 15 | 16 |
|---|---|---|---|---|---|---|---|---|---|---|
| before | 2 [N] (3 [X], trunc.) | 2 [N] (3 [X], GBS) | 3 [X] | 3 [X] | 4 [X] | 4 [P] | 4 [X] | 4 [P] | 5 [X] | 5 [P] |
| now | **2 [X]** | 2 [N] | 3 [X] (21 stages) | 3 [X] | **3 [X]** | 4 [X] | 4 [X] (43 stages) | 4 [X] | **4 [X]** | 5 [X] |
| ceil(p/4) (conjecture) | 2 | 2 | 3 | 3 | 3 | 3 | 4 | 4 | 4 | 4 |

(The "now" entries for p = 10, 12, 14, 16 are GBS(2, ..., p) with a verified schedule, exact by check B's
`table_check.py` [X] [corrected, check B: labels added].)

Lower bounds are unchanged: P(p) >= 2 for p >= 5 [P] (counting argument with Butcher's barrier, `../NOTES.md`
Section 4); P(9) >= 3 numerical evidence only (`../NOTES2.md`).

**Depth/processor trade-off [P].** With D >= p steps, the same chains fit D-1 slots per processor:
P(p, D) <= ceil(r^2/(D-1)) for even p = 2r (GBS) and P(p, D) <= ceil(r(r-1)/(D-1)) for odd p = 2r-1 >= 3, i.e.
r >= 2 (odd-step GBS; p = 1 is trivial) [corrected, check A: r >= 2]. Check A verified both schedules for r = 1..12,
D = p..p+12 [X].
So extrapolation gives about p^2/(4D) processors at depth D, for classical order. For linear order the project has
better: Theta(p^(1/2)) processors already at depth p + O(p^(1/2)) (`../lower/NOTES.md`, Proposition 4). Extrapolation
uses about p^2/4 stages, against S(p) = O(p^(3/2))-type counts for other constructions, so it cannot give
o(p) processors at depth O(p) [H].

## 2. Odd-step midpoint extrapolation

**Construction.** p = 2r-1, step numbers n = 1, 3, ..., 2r-1, H = 1/n (step h = 1 in the tableau). Chain n has the
n-1 stages y_1, ..., y_(n-1) (none for n = 1). Output: y_1 = sum_n w_n y_n^(n) with the h^2-extrapolation weights
w_n = prod_(m != n) n^2/(n^2 - m^2) (so sum_n w_n = 1 and sum_n w_n n^(-2j) = 0 for j = 1..r-1). Because
y_n = y_1 + 2H (f(y_2) + f(y_4) + ... + f(y_(n-1))) for odd n, the tableau weights are b(stage 1) = sum_n w_n/n and
b(y_(2k) of chain n) = 2 w_n/n, all other b = 0 (`verify_odd.py`). Example p = 7: chains n = 3, 5, 7 with 2, 4, 6
stages, 13 stages in all; weights 841/11520 (stage 1), 243/2560 (chain 3), -3125/4608 (chain 5), 16807/23040
(chain 7, on y_2, y_4, y_6).

**Theorem [P, resting on HNW I, Theorem II.9.3, quoted].** The method has classical order exactly 2r-1, depth 2r-1,
and a schedule in 2r-1 steps on ceil(r/2) processors. Hence P(p) <= ceil((p+1)/4) = ceil(p/4) for every odd p.

*Proof.* Order >= 2r-1: [Q, E. Hairer, S. P. Norsett, G. Wanner, Solving Ordinary Differential Equations I, 2nd ed.,
Springer 1993, Section II.9, Theorem 9.3 (Gragg 1964), p. 231]: for x = x0 + (2k+1)h the midpoint values with
Euler start satisfy y(x) - y_h(x) = sum_(j=1..l) bhat_2j(x) h^(2j) + h^(2l+2) Bhat(x, h), with Bhat bounded for x in a
compact interval and 0 <= h <= h0 (f smooth enough), and bhat_2j(x0) != 0 in general. Apply it with step size
h/n for each odd n (so x = x0 + h is reached with 2k+1 = n steps) and l = r-1:
y(x0+h) - y_n = sum_(j=1..r-1) bhat_2j(x0+h) (h/n)^(2j) + (h/n)^(2r) Bhat(x0+h, h/n). Multiply by w_n and sum:
the terms j = 1..r-1 cancel exactly (sum_n w_n n^(-2j) = 0, for every value of bhat_2j(x0+h)), and the rest is
O(h^(2r)). So the local error is O(h^(2r)) for every smooth f, and the method (an explicit RK method) has order
>= 2r-1 (HNW I, Section II.2: order p iff the local error is O(h^(p+1)) for all smooth f). Order <= depth
[Q, Iserles-Norsett 1990, Theorem 1, as in `../LITERATURE.md`]; the depth is 2r-1 (chain n = 2r-1 has 2r-2 stages
in a dependency chain after stage 1). Schedule: chains of n-1 <= 2r-2 stages, total sum_(k=1..r-1) 2k = r(r-1), in
2r-2 slots per processor (r >= 2): McNaughton gives ceil(r(r-1)/(2r-2)) = ceil(r/2) processors. QED.
(The same argument with even n is the usual proof for GBS; there the coefficients vanish at x0, which gives one
order more. For odd n they do not. HNW say the odd-index expansion is "of no practical importance for the numerical
algorithm described above" (p. 231), which uses even n; any link between that remark and the nonvanishing at x0 is
my reading [H] [corrected, check A].)

**What the proof rests on** [corrected, check A]. The statement for all odd p rests on HNW's printed proof of
Theorem II.9.3 (p. 231-232, via Stetter's symmetric one-step form of the Gragg method); Gragg's original (thesis, UCLA,
1964) was not read. Check A read the printed proof and finds it sound. Exact confirmation of the structure [X],
check A (`../../checks/extrap_picard_a/expansion.py`): for all 53,272 trees through order 14, Phi_n(t) - 1/gamma(t)
(Phi_n = elementary weight of y_n) is one polynomial in 1/n^2, of degree <= floor(q/2) (q = order of t) with zero
constant term, for all odd n = 1, 3, ..., 2q+5 (n up to 33), with negative controls (degree bound lowered, mixed
parity) failing as they must.

**Exact verification [X].** `verify_odd.py R` builds the tableau from the closed form and checks
gamma(t) b.Phi(t) = 1 for every rooted tree with |t| <= p in exact integer arithmetic (scaling A by the lcm L of the
step numbers): r = 2..8, i.e. p = 3, 5, ..., 15 (3, 7, 13, 21, 31, 43, 57 stages; 4, 17, 85, 486, 3047, 20299, 141083
trees); all hold. b A^p 1 = 0, so the tall tree of order p+1 fails (order exactly p). Independent code path:
`odd_gbs.py R` solves the order conditions for b exactly (no closed form, Fraction Gauss-Jordan) and gets the same,
unique b (nullity 0) for r = 2..6, with every condition of order p+1 violated (`logs/odd_gbs_R2_6.log`). Negative
control of the integer verifier: with trees of order p+1 included it reports all 115 (p = 7) and all 719 (p = 9)
violated. Project testers (`../check_method.py`, both testers at 100 digits) PASS for p = 5, 7, 9, 11. Schedules
checked by assertion (`skel.check_schedule`); widths for p = 11: 1, 3, 3, ..., 3; p = 15: 1, 4, ..., 4.

**How it was found.** Exhaustive search over chain skeletons with free b (Section 3): at p = 5 and p = 7 the only
skeleton with 2 processors in the library is {n = 3, 5} and {n = 3, 5, 7} midpoint chains [M]; the weights turned out
to be the h^2 weights on y_n.

**Novelty** [corrected, check B]. **The order property is known [Q]:** HNW I, Section II.9, "Dense Output for the GBS
Method", pp. 237-238: for step-number sequences with n_(j+1) - n_j = 0 mod 4 (e.g. 2, 6, 10, 14, ...) the midpoint
values y_(n_j/2) all have odd index and can be extrapolated to an approximation of y(x0 + H/2) of order 2k - 1 (with
the remark that the odd-index coefficients do not vanish at x0, Theorem 9.3). With H/2 as the step, this is the
odd-step GBS method (step numbers 1, 3, 5, ...) as an explicit RK method of order 2k - 1. HNW attribute the
dense-output approach to Hairer and Ostermann (1990), "see also Simonsen 1990". **Possibly new [H]:** its use as a
parallel method at depth p on ceil(p/4) processors. In the parallel literature the project has read, KbW,
Jackson-Norsett 1995, van der Houwen-Sommeijer 1990 and van der Houwen 1993 use even step numbers only
(`../LITERATURE.md`, `../truncgbs_check/CHECK.md` Section 4). Van der Houwen-Sommeijer 1996 (Appl. Numer. Math. 22,
Remark 2.1, as read by the truncgbs checker) state "[1 + p/4]" processors for midpoint extrapolation without a parity
restriction; read literally for odd p that is exactly floor(p/4) + 1 = ceil(p/4), the count of this construction, and
they cite H. H. Simonsen's thesis (Extrapolation methods for ODE's: continuous approximations, a parallel approach,
PhD thesis, University of Trondheim, 1990; also KbW reference [33]). So the parallel use may be in Simonsen's thesis
(no DOI). Also relevant and not in `literature/`: E. Hairer, A. Ostermann, *Dense output for extrapolation methods*,
Numer. Math. 58 (1990) 419-439, doi:10.1007/BF01385634.

**Prior construction in Zhang's archive [Q]** (added 2026-12-11, supervisor, from `realization/zhang_review/GENERAL.md`;
source read by the supervisor): D. Zhang's RKResearch repository, `ai-generated/research/paid-midpoint-extrapolation/
PAID-MIDPOINT-EXTRAPOLATION.md` (first committed 2026-11-26, before this note), gives the same construction: unsmoothed
explicit midpoint with an Euler start, levels n = 1, 3, ..., p for odd p (2, 4, ..., p for even p), Lagrange weights in
1/n^2, an explicit RK tableau over Z[1/p!] of exact order p with 1 + floor(p^2/4) stages ((p^2+3)/4 for odd p). It has
no processor counts or schedules; the depth-p schedule on ceil(p/4) processors is not in that note.

**Also checked [X, q <= 11]** (`poly_claim.py`, `logs/poly_claim_q11.log`): for every tree t of order q <= 11 the
elementary weight of y_n is a polynomial in 1/n^2, of degree <= floor((q-1)/2) on even n >= 2 and <= floor(q/2) on odd
n >= 1, with value 1/gamma(t) at 0 (tested on the first degree+1 values of n and three more). This is the exact
algebraic form of the two expansions, and gives the order of GBS and of the odd-step method directly for p <= 11.

## 3. Searches for other extrapolation-type skeletons

Tools (`skel.py`): trees, chain tableaux, elementary weights modulo the prime, rank tests, exact solves, McNaughton
schedules. Feasibility of a skeleton = consistency of the order conditions in b (rank of [Phi | g] = rank of Phi,
g = 1/gamma). `exhaust.py`: for a library of chain types (kind, H) and a stage budget, all choices of chain lengths
(prefixes) with that many non-root stages and one chain of length p-1 (order p needs depth p); rows reduced exactly
to a row basis, so each test is exact modulo the prime [M]. Positive controls: GBS and truncated GBS are found
feasible, GBS at order 2r+1 infeasible (`ctl1.py`, `logs/ctl1.log`).

Least number of non-root stages of a feasible skeleton, library midpoint + Euler chains with H = 1/n, n <= 8
(`logs/exhaust_p5_p7.log`) [M]:

Library restrictions (they apply to every search in this section): chains start at y0 and are not coupled to each
other; a midpoint and an Euler chain with the same H are never both used in `exhaust.py` (they would share their first
stage). Check B reran p = 5..8 (n <= 8, resp. 9) exactly over Q, with and without such shared pairs: same results [X]
[corrected, check B].

| p | budget tested | feasible skeletons | the skeleton |
|---|---|---|---|
| 5 | 5 / 6 | 0 / 1 | odd-step {3, 5}: 7 stages, 2 processors (S(5) = 6) |
| 6 | 8 / 9 | 0 / 1 | GBS(2, 4, 6): 10 stages, 2 processors |
| 7 | 11 / 12 | 0 / 1 | odd-step {3, 5, 7}: 13 stages, 2 processors |
| 8 | 14 | 0 | none on 2 processors (library n <= 9; see below for wider libraries) |

(The rows p = 5, 6, 7 and the classical p = 8, n <= 9 row are [M] here and [X] by check B, which found the same
skeleton counts: 560, 6832, 48160, 244,224.)

Order 8 at depth 8 on 2 processors (budget 14) [M]: no feasible skeleton with midpoint and Euler chains, H = 1/n,
n <= 9 (`logs/exhaust_p8_cl_n9.log`; [X] by check B, also with shared pairs, 560,124 skeletons); none for linear order
8 either (`logs/exhaust_p8_lin_n9.log`). Wider libraries
(workstation) [M], all with 0 feasible skeletons at budget 14:
- midpoint and Euler chains, H = 1/n, n <= 12: classical order 8 (1 680 360 skeletons, `logs/ex8_mideul12.log`) and
  linear order 8 (1 680 360, `logs/ex8_lin_mideul12.log`);
- midpoint chains with H = 1/n (n <= 11) and H = 2/3, 2/5, 2/7, 2/9, 3/4: classical order 8 (1 860 360 skeletons,
  `logs/ex8_midwide.log`).
[H] So at p = 8 (and, as a guess, for p = 0 mod 4) chain skeletons do not reach the general methods (P(8) = 2 needs 12 stages with a general A,
`../NOTES2.md`). (The laptop runs for p = 8 took 70-80 s each, a little above the 1-minute guideline.)

Other variants tested:
- **Free final layer** (`lastlayer.py`) [N]: the order-(p-1) odd skeleton (depth p-1) plus K stages at step p-1 whose
  rows are free over all earlier stages, b free (variable projection, scipy LM, finite-difference Jacobian).
  p = 8, K = 2: best max relative residual 0.089 in 4 of 6 starts (all starts end at 0.089); K = 4: 0.089 (2 starts);
  linear order 8, K = 2: 0.088 (3 starts); p = 6, K = 1: 0.095. Positive control: truncated GBS(2, 4, 6, 8) + K = 1
  free stage converges to 5e-15 in all 3 starts (it can restore GBS). So deferred-correction-type final sweeps on top
  of odd-step extrapolation did not raise the order by one at no processor cost, for p = 6, 8, in these starts (a weak
  negative: a local least-squares search) [corrected, check B]. Check B's own code: 20 starts (K = 2) and 8 (K = 4)
  all stop at 0.089, 10 starts at p = 6 at 0.095 [N]. This covers any Picard correction sweep whose stages are
  combinations of the existing stages.
- **Greedy prefix deletion and local search** (`greedy.py`, `localsearch.py`) from large pools or from GBS: found only
  worse local minima (22 stages at p = 7) or stayed at GBS (p = 8, 12); not informative beyond the exhaustive runs.
- Step sizes H = k/n with k > 1 (2/3, 2/5, 2/7, 2/9, 3/4) at p = 8: Section 7.
- Not tried here: chains that branch from a shared prefix (an Euler and a midpoint chain with the same H share their
  first stage; `exhaust.py` excludes using both; check B tried them exactly for p <= 8, n <= 9: nothing new), chains
  started from another chain's intermediate value, higher-order
  symmetric multistep base methods (e.g. explicit symmetric 4th-order two-step formulas), smoothing steps (they add a
  stage at the end of each chain and cannot reduce the count).

## 4. Picard iteration and deferred correction

- KbW's DC-Euler with theta = 0 starts with a sequential Euler predictor over the p-1 substeps, so its depth is
  2(p-1) [Q, Table 1, Fig. 4: s_seq = 6 for p = 4]; it does not run in p steps at all, so it gives no bound on P(p).
  With theta != 0 it is sequential.
- Picard from the constant predictor (depth D, m nodes c_1..c_m plus node 0 from stage 1, every level of m stages
  integrating the Lagrange interpolant of the previous level; `picard.py`). [P] With b free on all stages, the bushy
  trees give b.c^k = 1/(k+1) for k <= p-1, and every stage's node lies in {0, c_1, ..., c_m}, so these m+1 points
  carry a quadrature of degree p-1: m+1 >= p/2. So this family needs m >= p/2 - 1 processors at any depth.
  [M] with equispaced nodes m = 1, 2, 3, 4 the order stops at 2, 4, 4, 6 for every depth up to 9,
  and free b gives the same order as the plain Picard output (`logs/picard_small.log`); check B's exact rerun over Q
  gives the same orders 2, 4, 4, 6 [X] [corrected, check B: label]. Gauss or Radau nodes (PIRK)
  give about p/2 processors [Q].
- [H] Variants with different nodes on different levels avoid the quadrature argument, but each level must then carry
  high stage order to feed the next, which costs about as many nodes; and the free final layer above (which contains
  every Picard sweep built on the existing stages) does not help. I see no Picard-type variant that approaches p/4.

## 5. Where these families cannot help

- **Lower bounds.** Extrapolation and Picard constructions produce methods; they bound P(p) from above. The open
  questions P(9) >= 3, P(11) >= 3 (now the only question at p = 11: P(11) is 2 or 3), and whether P(p) grows linearly
  are lower-bound questions; nothing here touches them. The constructions do give targets: a lower-bound argument must
  allow ceil(p/4) for odd p.
- **Stage counts.** Extrapolation uses about p^2/4 stages; S(p) and S_dep(p) are smaller for p >= 7 (S(7) = 9 against
  13). So it cannot settle S_dep(p) or S_2(p), only bound them.
- **Linear order.** P_lin(p) <= P(p); the constructions give the same numbers for linear order and nothing better
  (no extrapolation-type skeleton reaches linear order 8 on 2 processors [M], while general methods do with 11 stages).
- **Constant-coefficient problems.** By Skeel-Tam (Section 6) a one-step method gains nothing from parallelism on
  y' = lambda y; P(p) for that problem class is 1 (a p-stage chain realizes the Taylor polynomial). Our P_lin is for
  y' = M(t)y, where this does not apply.

## 6. Skeel and Tam (1992)

R. D. Skeel, H.-W. Tam, *Limits of parallelism in explicit ODE methods*, Numer. Algorithms 2 (1992) 337-349,
doi:10.1007/BF02139473 (`literature/bf02139473.pdf`; the printed header says 337-350, but the text ends on p. 349 and
Crossref gives 337-349, so `../LITERATURE.md` is right [corrected, check B]). Read in full. What it says [Q]:
- Framework: explicit general linear methods with k saved values, m "stages" each consisting of up to q concurrent
  f-evaluations (q processors); their m is our depth.
- Theorem 1 and Corollary 1 (pp. 342-343): for y' = lambda y, a q-processor m-stage method with rank B = r < q is
  equivalent to an r-processor one; for one-step and straight multistep methods (rank B = 1) more than one processor
  offers no advantage on y' = lambda y. Theorem 2 / Corollary 2 (p. 343): more processors than saved values k never
  help on y' = lambda y.
- Lemma 1 (p. 344): the coefficients of the stability polynomial satisfy deg alpha_j <= min(jm, qm).
- p. 340 (introduction, heuristic): with enough processors, m parallel stages remove every elementary differential
  whose tree has at most m levels; "the number of stages required by a parallel pth order explicit Runge-Kutta method
  is exactly p" (stated, not proved there; Kiehl 1995 credits the depth bound to Norsett-Simonsen or Skeel-Tam); the
  sequential stage count is at most about p^2/4 via GBS with steps h/(2k); hence a speedup of about p/4.
- No bound on the number of processors needed at depth p for classical or for time-dependent linear problems.
[H] New for `../LITERATURE.md`: the constant-coefficient result (processors never help one-step methods on
y' = lambda y), which explains why the project's processor questions live in the non-autonomous linear (caterpillar)
and nonlinear conditions. Nothing in it changes a bound on P(p).

## 7. Workstation runs

Folder `rk_extrap` on the workstation (venv with numba layered on the system Python; launcher `run.sh`, PIDs in
`pids.txt`), cores 40 and 42 only, MemoryMax 4-8 GB, single-threaded.
- `verify_odd.py 7` and `8` (core 40 and 42): done, logs copied to `logs/verify_odd_R7.log`, `_R8.log`; both "all trees
  hold exactly"; a few seconds each, resident memory well under 1 GB.
- Exhaustive p = 8, budget 14 (2 processors), wider libraries (Section 3): `ex8_mideul12` (core 40, 36 min),
  `ex8_midwide` (core 42, 5 min), `ex8_lin_mideul12` (core 42, 33 min); resident memory under 0.3 GB. All finished;
  logs copied to `logs/`; launcher copied as `logs/ws_run.sh`. Two earlier launches of the first two searches without
  the depth pruning were stopped by their recorded PIDs (too slow) and their logs discarded. No jobs running; cores
  40 and 42 are free.

## 8. Files

`skel.py` (library), `ctl1.py` (controls), `exhaust.py` (exhaustive skeleton search, numba), `greedy.py`,
`localsearch.py`, `lastlayer.py`, `picard.py`, `odd_gbs.py` (b solved exactly), `verify_odd.py` (closed form, exact
integer verification, writes method files), `poly_claim.py`; `logs/`; `methods/` (seven exact tableaux:
`s3_p3_d3_oddgbs3`, `s7_p5_d5_oddgbs3_5`, `s13_p7_d7_oddgbs3_5_7`, `s21_p9_d9_oddgbs3_5_7_9`,
`s31_p11_d11_oddgbs3_5_7_9_11`, `s43_p13_d13_oddgbs3_5_7_9_11_13`, `s57_p15_d15_oddgbs3_5_7_9_11_13_15`, each
`_exact.txt`, layout `a i j value` / `b i value`, header with source, residual 0 and the schedule).

Reproduce (laptop, seconds unless noted): `python3 verify_odd.py R methods` (R <= 6; R = 7, 8 on the workstation,
seconds), `python3 odd_gbs.py R`, `python3 ../check_method.py methods/s31_p11_*`, `python3 exhaust.py 7 cl 12 mid,eul
1,2,3,4,5,6,7,8`, `python3 picard.py 9 1 1/2,1 1/3,2/3,1 1/4,1/2,3/4,1`, `python3 lastlayer.py 8 2 6 1` (about 1 min),
`python3 poly_claim.py 11 3`.

## 9. Open

- P(p) for p = 0 mod 4: is P(12) = 3? Extrapolation-type skeletons did not help at p = 8; a structured search for p = 12
  on 3 processors would need general A (the float64 obstacle at order 12 is in `../conjecture/NOTES.md`, Section 4).
- Lower bounds: P(11) >= 3 would make P(11) = 3 exact.
- Simonsen's thesis and Hairer-Ostermann 1990 (priority of the parallel use of odd-step extrapolation).

## 10. Checks

- Check A (`../../checks/extrap_picard_a/CHECK.md`, focus on the proof for all odd p): holds with corrections (wording
  and a missing citation; no mathematical error). Own code rebuilt all seven tableaux (identical), checked every tree of
  order <= p+1 in integers (order exactly p), the schedules, the trade-off for r = 1..12, and the expansion structure
  for all 53,272 trees through order 14 [X]. Corrections applied: the "of no practical importance" remark marked [H];
  source of P(p) >= 2 for p >= 5 cited; r >= 2 in the processor and trade-off formulas; the general proof rests on
  HNW's printed proof of Theorem II.9.3 (Gragg 1964 not read), with check A's exact confirmation added.
- Check B (`../../checks/extrap_picard_b/CHECK.md`, focus on all claims): holds with corrections. Own construction
  (weights from the Vandermonde system) identical to the stored files; every tree through order p+1 checked exactly;
  exact (over Q) reruns of the skeleton searches at p = 5..8 (n <= 9), with and without shared mid/Euler pairs, and of
  the Picard family; numerical rerun of the final-layer test; table of P(p) checked. Corrections applied: novelty
  (HNW pp. 237-238 already give the order of odd-index extrapolation; Hairer-Ostermann 1990 cited); Skeel-Tam pages
  337-349; Picard label [M] (and [X] by check B); scope of the p = 8 negative results and the library restriction;
  "not reached in N starts" for the final layer; labels on the "now" entries for p = 10, 12, 14, 16.
- Not peer reviewed.
