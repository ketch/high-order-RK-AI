# Check Q19 (b): exact characteristic-zero lower bounds for the branch-2 local orders and the rank-loss orbit

Date: 2026-12-13. One checker (AI agent). Not peer reviewed. Item: `realization/checks/o14_quoted_inputs/INVENTORY.md`,
Q19 (Section 2) and Section 4 item 5; source `cgpt/order14-24/interior/last_pair/README.md`, sections "A1" (read
only; no code from `cgpt/` was run or imported). Method, proofs and reproduction: `NOTES.md`. Code: `code/`.
Logs: `logs/` (summary table: `logs/summary.txt`).

Labels: [P] proved here by hand; [X] exact computation over Q or a number field (own code); [M] modulo a prime;
[N] numerical; [Q] quoted; [R] rerun of someone else's program.

## What is claimed and what is needed

The branch-2 count (FINDINGS 231) splits the degree 5,535 = 45 * 123 of the divisor of D_* on the normalized
regular curve into 480 (rank loss) + 1,728 (simple layer) + 2,066 (flag charge) + 1,261 (additional local orders on
the sixteen opening bases and at k = oo). The two Q19 inputs are **lower bounds in characteristic zero**:

- (R) 48 distinct places, at an opening orbit of degree 48, where ord D_* >= 10 (480);
- (L) for each base L, the sum over the geometric places P above L of (ord_P D_* - b(w(P))) is at least the README
  amount A_L (b = flag charge of the place), with sum of A_L = 1,261.

## Verdicts

| Group | Statement proved | Result | Label |
|---|---|---|---|
| R: rank-loss orbit | an irreducible L48 in Q[k] of degree 48; at x = R(kappa) all seven signed cofactors vanish, C = 0, v_1..v_5 nonzero, smooth point | **Confirmed**: 48 places with ord D_* >= 10, total >= 480, at an opening value of degree 48 (not a base) | [X] certificate in Q[k]/(L48), [P] |
| L: k = 0 | sum ord_P D_* = 728, flag 480, additional **248** | confirmed (= README) | [X], [P] |
| L: k = 1 | 146, flag 0, additional **146** (including the 2 x 30, 2 x 30, 8 x 2 and the x = oo place 10) | confirmed | [X], [P] |
| L: k = 3/2 | 195, flag 139, additional **56** | confirmed | [X], [P] |
| L: k = 5/3 | 210, flag 130, additional **80** | confirmed | [X], [P] |
| L: k = 2 | 304, flag 210, additional **94** | confirmed | [X], [P] |
| L: k = oo | 65, flag 36, additional **29** | confirmed | [X], [P] |
| L: factor 8, 6k^2-15k+10 (Newton clusters at x = k; x = 0, oo) | 270, flag 38, additional **232** | confirmed | [X], [P] |
| L: factor 9, 6k^2-9k+1 (quadratic contact) | 320, flag 304, additional **16** | confirmed | [X], [P] |
| L: factor 11, the cubic (Newton cluster) | 120, flag 0, additional **120** | confirmed | [X], [P] |
| L: factor 12, first degree-8 base | targeted (centres with v_1 v_5 = 0): additional **>= 40** | confirmed | [X], [P] (other places: extra >= 0 by the README superadditivity, checked twice) |
| L: factor 14, degree-10 base (tangent gcd) | targeted: additional **>= 200** (10 places, ramification 2, rank loss, ord D_* = 20) | confirmed | [X], [P] (same remark; the quadratic tangent direction was not expanded) |
| L: bases with A_L = 0: 1/2, 5/6, 3k^2-3k-1, 9k^2-23k+15 | full enumeration: additional 0 (flags 243, 0, 486, 0) | agree with the README | [X] |
| L: bases 13 (second degree-8) and 15 (degree 16), A_L = 0 | not computed (not needed for the lower bound) | - | - |
| **Total** | sum of the A_L proved: **1,261**; with the flag charges at the same places: sum of ord D_* over the base places **>= 3,327 = 2,066 + 1,261** | confirmed | [X], [P] |

So both Q19 inputs now have an independent characteristic-zero proof: the lower bounds 480 and 1,261 hold
exactly as quoted. In fact every order computed is exact (not only a lower bound): each was read below the known
series precision.

Additional facts established on the way [X]:

- At every fully enumerated base the per-place flag charges b(w(P)) are exact, and their sums agree with the
  modular per-fibre table of `o14_branch2_b` (k = 0: 480, 1: 0, 3/2: 139, 5/3: 130, 2: 210, oo: 36, factor 8: 38,
  factor 9: 304, factor 11: 0, 1/2: 243, 5/6: 0, 3k^2-3k-1: 486, 9k^2-23k+15: 0; total 2,066).
  This is an exact characteristic-zero recomputation of the per-fibre split of the flag charge.
- The per-place values coincide with ChatGPT's per-place log lines (`interior/checks.log`, the "place" and "branch" lines near the end) where
  those give them (e.g. k = 2: extras 58, 8, 8 and 2 x 10; k = 0: the vertical place 20, eight conjugates of 10).
- Fixed-fibre side remark (README "Fixed opening fibres", first paragraph): at the twelve fully enumerated finite bases
  and at k = oo, every place with v_1, v_5 units is either rank loss, or its sextic has no repeated finite root, or
  (k = 1 only) its only repeated root is c = 0. No place with a possible repeated nonzero scale and rank six exists
  there. This covers the README's fixed-fibre exclusion for those bases; for the bases 12, 13, 14, 15 it was **not**
  done here (only centres with v_1 v_5 = 0 at 12 and 14).

## Controls

- [X] Root count, asserted at every base: the expansions account for exactly 29 deg(L) roots (plus the skipped
  simple centres). Targeted runs: the expanded centres account for their full multiplicity, except the quadratic
  tangent direction at factor 14, whose 20 roots are recorded as skipped.
- [X] **Independent exact control of the place enumeration**: for every fully enumerated base and every i = 1..5,
  sum over the places of ord_P(v_i) = deg(L) * ord_L Res_x(C, v_i), with the norms Res_x(C, v_i) computed exactly
  over Q (`code/norms.jl`, 790-point interpolation, checked at two further points). All 65 equalities hold
  (`logs/summary.txt`); at the targeted bases the place sums are <= the norm orders, with equality for v_5 at
  factor 12.
- [X] The own D_* reproduces the README weights e_I at random rational points (`code/test_universal.jl`), and the
  end polynomial K satisfies B(K, t^j) = 0, j = 1..6, K(1) = K'(0) = 1.
- [X] Number-field routines: toy tests (`code/test_nf.jl`); every adjoined root is checked exactly (the image of the
  old generator satisfies its minimal polynomial, the new root satisfies the edge factor).
- [M -> X] Rank orbit: candidate data (L48, R) found modularly; the certificate is exact, so a reconstruction error
  could only make it fail.
- Totals agree base by base with the modular table of `o14_branch2_b` (T, flag and additional), which I did not use
  as input.

## Problems found

None in the quoted statements. Remarks (no effect on the conclusion):

1. The README's lower bounds are all attained: every place order computed here is exact and equals the README
   charge, so the 1,261 is not merely a lower bound but the exact additional order on these bases.
2. Coverage limits of this check: the bases 13 and 15 (A_L = 0) were not expanded; at factors 12 and 14 only the
   centres with v_1 v_5 = 0 were expanded (enough for the lower bounds, because extra >= 0 at every place by the
   README e_I argument, FINDINGS 231, checked twice in `o14_branch2_a` (F4) and `o14_branch2_b`). The fixed-fibre
   exclusion at the bases 12-15 is therefore not covered here.
3. Reproduction note: a first full run at the degree-8 and degree-10 bases was stopped after about 2.5 hours each:
   generic Euclidean gcds over number fields of degree 8-16 (squarefree decomposition of C(alpha, X), degree 29)
   were too slow. The targeted runs avoid them.

## Files

`NOTES.md` (method, proofs of the lower-bound arguments, reproduction), `code/` (all own code), `data/regular_polys.txt`
(C and v from `o14_branch2_b/jl/regular.jl`), `logs/rank48.log`, `logs/bases/*.log` (final runs, one per base, and
`norms2.log`), `logs/run1/*.log` (first runs, same results without the fixed-fibre classification),
`logs/summary.txt`. Recommendation: commit all of these.
