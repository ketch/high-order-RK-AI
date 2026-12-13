# Check A of ChatGPT's round 10: order 14, 24 stages, ordinary II-beta / II-beta

Object: `cgpt/order14-24/bb/round10/` (README.md, recurrence.md, checks.log, scripts), and from round 9 only the
section "A pairing determinant with only one power of the simple node" and the scale-zero table, as used by
round 10. Date 2026-12-13. Labels: [P] proved (argument read and found correct, or rederived), [X] exact
computation, [M] computation modulo primes, [N] numerical, [Q] quoted (location given), [R] rerun of ChatGPT's own
code. How to reproduce: `NOTES.md`.

## Verdict

**The round-10 upper bound deg(tau) <= 14,757 holds, given the quoted inputs listed at the end.** I found no
error. The replay is identical to ChatGPT's log. Six own computations agree with the claims: the divisor sums, the
round-9 identities, the delta-zero argument, the permutation bounds, local intersection numbers at the
recurrence centres (modulo primes), and the exactness of every delta order on the Newton branches. Together with
the 14,757 excluded zeros of rounds 7 and 8 (FINDINGS 232, 237, each checked twice), this excludes the ordinary
II-beta / II-beta pair. The exact upper bound deg(c) <= 72 for I-beta and II-alpha (degree72) is correct.

Three remarks, all minor (none affects the result): see "Problems found".

Notation (as in round 10): U_j = c^(j-1) n_j (j = 1..6), slot 0 of a vector is A.V,
M_j = j w U_(j-1) - j U_j with w = cT, d = cD, V = M + (s-2)U, (lV)_j = j V_(j-1), (HV)_1 = G.V,
(HV)_j = j(j-1)V_(j-2), P = J l, J = diag(1..6); h = det[U, M, lU, lM, HU, HM]; p_tau = max(0, -v(tau));
an entry (b, p) of the count means 3 v(h) - p_tau >= 3b - p at that place.

## 1. Replay of all targets [R, X]

On the workstation (Linux, GCC 13.3, FLINT 3.6.0, Python 3.12.3, SymPy 1.14.0, NumPy 2.3.4), on a copy of
`cgpt/order14-24/`, with curveq and iib from the round-8 build:

- SHA-256 of curveq and iib match the enforced digests (46ae311d..., 2ccc3c90...).
- Targets small, arcs, newton, total all exit 0. After removing timings, version lines and the `run` echo lines,
  the 264 result lines are **identical** to ChatGPT's `checks.log` (`code/compare_logs.py`,
  `logs/rerun_all_targets_workstation.log`). This includes all 78 Newton branch records, the three arc records
  and the s = 11 record, the transverse and chart certificates, "4883 distinct simple pairing zeros",
  "Ib/IIa 97 slices degree 219 fixed 147 residual 72", and the final "sum ... -4883 108 degree <= 14757",
  "raw h degree 18552".
- Cost: 8.2 CPU-minutes in total (newton 6.2), peak resident memory 456 MB.

## 2. The local rules from round 9 [P, X]

**Claim.** p_tau <= 3(v(h_loc) + max(0, -v(w))) with b = 6m - max(0,-v(w)), m = min_j v(U_j); further savings
2(-v(cD)) if w, s are regular and cD has a pole; 3l if m >= 0, w regular and M = lambda U mod t^l.

**Verdict: correct.**

- Adjugate bound [P]. With a primitive kernel basis of the four constraint columns extended to a unimodular basis,
  the stacked determinant is block triangular: (constraint minor, order >= 0) times (restricted derivative
  pairing). The round-6 adjugate argument ([Q] `bb/round6/README.md`, checked twice, FINDINGS 229) gives
  p_tau <= 3 r, r the order of the restricted pairing, for any regular representatives of the derivative and node
  pairings in bases related by a simultaneous column transformation (L = T H^-1 is then unchanged). The
  off-diagonal block (complement rows times pairing columns) may have poles; this does not matter for a block
  triangular determinant, which also covers the C saving below where HU/epsilon is regular only on the kernel.
  Representatives modulo the constraint columns give the same restriction (exact, over the fraction field).
- Identities [X, own code `code/own_round9_identities.py`, symbolic]: M_0 = wG.U + B.U;
  lM = wHU - (J-1)lU + (B.U)e1; JM = wPU - J^2 U; JU = wlU - M; HU = l(lU) with the slot-0 convention
  (G.U = A.lU); with R = d lV - (J+1)V - beta U (the scalar rows), dHV = PV + beta lU + (A.JV)e1 + [A.R, 2R_1,
  ..., 6R_5] and dPV = J^2V + JV + beta JU + JR. Hence modulo the constraints and the rows: wHU = PU - (B.U)e1,
  wPU = J^2 U, dHV = PV + (A.JV)e1, dPV = J^2 V, as stated. h(U,M) = h(U,V) and the w-pole transformed
  determinant equals h/w (random rational point).
- Regularity [P]. w-pole case: the new constraint columns U, -JU, lU, lM/w and the representatives wHU, HM/w,
  wPU, PM/w are regular (lM/w = HU - ((J-1)lU - (B.U)e1)/w). d-pole case: JV, PV + (A.JV)e1, J^2 V are regular
  when w, s are regular; the determinant gains d twice (column lV -> JV, pairing column V -> dV); beta does not
  enter. M = lambda U mod t^l: (M - lambda U)/t^l changes M, lM, HM, so v(h) drops by 3l and p_tau <= 3(v(h) - 3l).
  Scaling both vectors by t^(-m) is scalar and commutes with all three transformations, so 6m + 2(-v(cD)) (used for
  di, xxi, kxi) is a joint justification, not a superposition.

## 3. Inequality (1) and the global count [P]

Summing (1) over all places with b = p = 0 off the list and sum v(h) = 0 gives deg tau <= sum p - 3 sum b. For
the Newton groups and arcs (b, p) = (v(h), p_tau) computed directly (b is a lower bound when only a lower bound is
known; p_tau is exact when negative; unknown numerators only with nonnegative lower bound). Correct.

**Own recomputation [X]** (`code/own_count.py`, `logs/own_count.log`): the Newton rows parsed from the rerun
outputs (78 branches, with cert = 3 value - p_tau checked on each line), all other rows typed in from the README
and recurrence.md statements (not from count.py), b recomputed from the rules. Result: the column sums of
X, E3, n6, D, u, T, c are 0, delta gives -264, sum b = -4883, sum p = 108, bound 14,757; the ramification over
k = infinity of the Newton groups is 87; the pole degree of X is 420 and its listed zeros also sum to 420.
The places with p > 0 are exactly those of the README table (inf1 6, inf7 2x2, z1 8x2, z3 2x2, zero4 6x2,
zeroX2 6x2, arc1 9x2, arc6 18x2).

## 4. Completeness of the special places, item (a) [P, X, M]

**Claim.** Every place with b != 0 or p_tau > 3v(h) is listed.

**Verdict: correct.** The mechanism: for a rational function f whose poles all lie at listed places, if the
listed entries are lower bounds and sum to 0, then all listed bounds are attained and f has order 0 at every
unlisted place. Steps 1-4 apply this in a valid order: k (all 324 sheets over k = infinity listed: 87 + 185 + 52)
and X (pole degree 420 = deg X); then E3, n6 (polynomials in k, X); D (integral over the regular E with unit
E3); u (polynomial in k, X, D); T, s, beta (cofactor/u); c (integral by row j = 2, leading coefficient
2 D T A_6 n_6). Off the list, n_j (polynomials in k, X, checked from the iib layout) and c^(j-1) are regular and
U_6 = c^5 n_6 is a unit, so m = 0 and w is regular: b = p = 0 holds there. I checked each listed lower bound
I could reach: transverse centres (di: E3 >= 1 and u >= -2 from the reversed cubic; ti: u >= 1 since T = Tnum/u
has a pole), the normalized charts (weight bounds of identities.py and the unit checks of checkhigh.py, rerun),
the origin (weights v(k) = v(X) = v(D) = 3; delta order exactly 3 since its linear part is 5k(2 - Y) with Y != 2),
the zero-scale branches (D, T, n6 units and k, X finite there, round 7), the recurrence groups.

What the sums do **not** detect: an overstated multiplicity of a group with positive entries (unlisted places
could then absorb the difference). I therefore checked multiplicities independently where they rest on hand
counts:

- **Intersection numbers [M], own code** (`code/own_intersection.py`, `logs/own_intersection_*.log`). Every place
  centred at a point where E3 vanishes has v(E3) > 0, so the listed E3 orders at that point must add up to the
  local intersection number I_P(C, E3) = order at k0 of Res_X(E3, C) (after checking that gcd(C(k0,X), E3(k0,X))
  is a power of (X - X0)). At q = (k*, k*): I = **98** at both roots, at p = 1,000,159 and 1,000,037; listed:
  Newton q groups 38 + Aq 20 x 2 + Cq 10 x 2 = 98 per root. At j = (k_j, 1/2): I = **48** at every root in F_p at
  three primes; listed: Aj 24 x 1 + Bj 12 x 1 + Cj 6 x 2 = 48. Controls: two transverse simple zeros of E3 (group ed)
  give 1, a random k gives 0, the curve layout is confirmed by C(k*, k*) = C(k_j, 1/2) = 0, and the interpolated
  resultant agrees at 10 extra points.
- **Pure centres [M]** (`code/own_delta_degree.py`, `logs/own_delta_degree.log`): I_P(C, delta) = 6 at two B
  centres and 12 at one C centre (all roots in F_p at p = 1,000,159), as predicted by 6 places with v(delta) = 1
  (B) or 2 (C) and no other place through P.
- **Total delta count [M]**: deg_k Res_X(delta, C) = **1278** at p = 1,000,003 and 1,000,159, equal to the listed
  positive delta orders at finite k (342 + 672) plus 264. This confirms the 264 from the pole side.
- Transverse centres, normalized charts, arcs, Newton groups: multiplicities are degrees of checked squarefree
  algebras (rerun); arcs 9, 9, 18 are irreducible degrees (identities.py); round-7/8 groups [Q].

Distinctness of the listed places: separation.py (rerun) checks pairwise coprimality of 32 projected supports and
the unit guards; within a common base the Newton tree, the ramification and the leading coordinates separate the
families (bXf unramified vs bX ramified; kx slopes avoid 3/2; ki avoids X = 1; onef has v(X) = 1 against the
'one' groups at X = infinity). I accept this [P, R].

## 5. The delta-zero argument (step 5) [P, X]

**Claim.** At an unlisted zero of delta of order l, b = 3l; the remaining orders total 264.

**Verdict: correct.** Own check (`code/own_delta.py`, `logs/own_delta.log`, by substituting k = K(X), a different
method from identities.py's division; delta is irreducible and linear in k, so vanishing on delta = 0 is
divisibility): n_j = X^(j-1) n_1, Tnum = X u, snum = 2u, and even the beta numerator vanishes on delta = 0; u has
the double factor (D - X)^2 there. With e in the ideal (delta) of the local ring, row 3 reduces to
-beta X^2 n_1 = O(e), row 2 gives n_0 = n_1/X + O(e), and then M_1, ..., M_6 = O(e) (symbolic). With U regular and
primitive and w regular this is the rule b = 3l. Using exactly 3 x 264 needs the listed delta orders to be **exact**
(an understated listed order would make the unlisted total smaller than 264). Exactness holds: units checked at
transverse centres, charts (leading coefficients), q and j centres (profiles.py), arcs (identities.py,
separation.py); delta = (6X^2-15X+10)(k - K(X)) gives orders 1 and 2 on the B and C pure branches; and on all 78
Newton branches the delta jet has a visible leading term (own patched rerun, `logs/newton_delta_known.log`, 78 of
78 "dknown 1"). See remark 1.

## 6. Recurrences A, B, C (recurrence.md), item (c) [P, R, M]

**Verdict: correct.**

- The expansion (L_j recurrence, y = cr, the substitutions, row formulas) was rederived for the parts used; the
  determinant degree bounds (6 in z for A, 2 in a for B) used for interpolation hold since the entries are linear in
  the variable.
- Savings: A and B use M + SU = O(t) (b = 3 ord t: 6 in q where t = xi^2, 3 in j and pure). C: own symbolic check
  that M + SU - alpha lU = (n_1 Delta, 0, ..., 0) at N = L with alpha = y w (so O(epsilon) since Delta = epsilon H
  and the N-perturbation is O(epsilon^2)). Replacing M by (M + SU - alpha lU)/epsilon in the constraints and
  dividing the U column of both restricted pairings by epsilon is legitimate: alpha HU and alpha PU restricted to
  the kernel are J(M + SU - alpha lU) and l(M + SU - alpha lU) restricted, plus combinations of JM, JU, lM, lU,
  which vanish on the kernel exactly. Two orders saved, as claimed; the two operations are one simultaneous basis
  change.
- Orders: v(snum) >= 2 (double root at D = r, and at q the vanishing X derivative; pure: snum = 2u mod delta and
  (D - X)^2 | u mod delta), so v(s) = -1 gives v(u) >= 3. E3 >= 2 at q (E_i and their X derivatives vanish),
  E3 >= 1 or 2 at j as stated.
- Counts 40, 20, 72, 36, 18, 90, 48 and the E3 orders at q and j are confirmed by the intersection numbers in
  Section 4 [M]; the pure B and C counts per centre by the delta intersection numbers [M].
- The computational parts (profiles.py, geom.py, identities.py) were rerun with identical output [R]; they are
  modular in the algebras with Hensel lifting [X mod p, P].

## 7. Scale boundaries, the origin, the 87 corrections, item (d) [P, X, Q]

- Scale-zero table of round 9 (122/80/24): own permutation bounds (`code/own_perm_bounds.py`) give raw v(h) >= 9,
  11, 15 and v(h_loc) >= 9, 5, 3 from the o vectors, as claimed; the M bounds follow from the formula. The o vectors
  rest on round 7: at n_1 = 0 the c-derivative of the system vanishes (dn_0/dc = 54 n_1, dr_0/dc = 54 r_1), so all
  coordinates are O(c^2); at n_1 = n_2 = 0 the second derivative also vanishes, giving O(c^3) [P, outline
  rederived]. tau is regular there [Q round 7, FINDINGS 232].
- Six cubic branches: scaling rows by c^(1-j), the l columns by c and the H columns by c^2 gives c^(-9) h with
  integral entries (checked entry by entry) [P]; with the round-7 scaled pairing order 1 [Q], v(h) >= 10.
- Three s = 11 branches (arc0) and the arcs l = 1, 5, 6 at 1/c = 0: arcs.cpp read; U* = v^(q-1) U so the
  subtraction 6(q-1) is right; the arc records are reproduced [R, X].
- Origin: own bound gives v(U_j) >= (6,7,8,9,7,5) and v(h) >= 36 exactly as claimed [P, X]; tau order 2 [Q round 8,
  FINDINGS 237].
- The 87 corrections (xxi 70, kxi 17): v(1/D) = 1 from the homogenized cubic, u bound lowered by 2, b raised by
  2 (d-pole rule, w and s regular in the inverse chart) [P].

## 8. Sharpness, item (e) [R, X mod p, P]

main.py (read and rerun): on the degree-4,883 algebra all guards are units, the six rows hold, the tangent with
dk = 1 is solved with the invertible Jacobian, the constraint pivots are units, det H has value 0 and unit
derivative, and the cleared numerator N = (det H)^4 tau has value 0 and unit derivative. So v(h) = 1 and
v(tau) = 1 - 4 = -3 at each place, after Hensel lifting. The support is coprime to all listed supports
(separation.py). With the 108 directly computed pole orders this gives deg tau >= 14,757, equal to the bound.
The sums sum b = -4883 and sum p = 108 are confirmed independently (Section 3).

## 9. Degree 72 for I-beta and II-alpha, item (f) [P, X, R]

**Verdict: correct, exact.** degree72.cpp asserts the input degrees (c <= 6, 7; D <= 6, 9; a <= 13, 18), so the
D-resultant has degree <= 13*9 + 18*6 = 225 in a and <= 6*9 + 7*6 = 96 in c. At each of 97 integer scales it
computes 226 exact integer resultants at arguments with full D-degree (so specialization commutes with the formal
Sylvester determinant) and interpolates exactly. The Q-span of the 97 slices equals the span of the c-coefficients
(Vandermonde), so the maximal a-degree 219 and the gcd degree 147 are those of the bivariate resultant and its
content; the primitive part has a-degree 72. The corank argument (distinct common roots D give independent kernel
vectors of the Sylvester matrix; corank <= order of the determinant; a generic scale fibre avoids the content roots,
the finitely many non-injective points and points with a or D infinite) gives deg c <= 72. The contents removed by
`prim` in degree72.py are only a^4 and a(a-1) (own instrumented run), constants on the moving source, so P and Q
vanish on it. Quoted: that P and Q are the scale equations of the I-beta / II-alpha sources, irreducibility of
the source and rationality of c in (a, D) [Q rounds 4-6, FINDINGS 229, 236].

## Problems found

1. **Minor (code assertion).** Step 5 needs the listed delta orders to be exact, but the Newton code (visit10.hpp)
   prints the delta order without asserting a visible leading term (it asserts this for c, T, D, u, E3, n6). Own
   patched rerun: all 78 Newton branches have a known delta jet, so the result stands. Suggest adding the assertion
   and saying in step 5 that exactness is needed.
2. **Minor (exposition).** The column-sum argument certifies exactness of lower bounds and completeness, but not
   the multiplicities of groups with positive entries. Those rest on algebra degrees and on the hand counts of
   recurrence.md. They are confirmed here modulo primes (Section 4), but the README does not say that they need a
   separate argument.
3. **Text.** The symbol H means l^2 in "Counting with a principal divisor", the derivative pairing in round 6, and
   recurrence.md uses H for the Delta coefficient. "Row 2" in step 4 means the scalar row j = 2.

## Quoted inputs and their status

- Excluded zeros 13,829 + 555 + 373 = 14,757: FINDINGS 232 and 237, each checked twice.
- Round-6 adjugate pole bound: FINDINGS 229, checked twice.
- Round-7 scale-zero groups, their tau orders and the round-9 o vectors' source statements: FINDINGS 232 (checked
  twice for the tau orders); the O(c^2), O(c^3) statements rederived in outline here.
- Round-8 curve C, its irreducibility, the origin group: FINDINGS 237 (origin rederived symbolically in check A of
  round 8 only).
- Generic rank four and invertibility of the pairing: FINDINGS 236, checked twice.
- First-pivot proof, later-pivot elimination, round-4 coverage of admissible points: quoted as in FINDINGS 232;
  not checked here.
- The separate gamma Gb dependency is outside this argument (README, first paragraph).
