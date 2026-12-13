# Check o14_qi_Q18_c: the gaps of check D_a in Q18 (branch-2 one-end exclusions, order 14 / 24 stages)

Item: Q18 of `realization/checks/o14_quoted_inputs/INVENTORY.md` (the branch-2 one-end exclusions of
`cgpt/order14-24/interior/end_checks/`). FINDINGS 244: `o14_qi_D_b` covered all of Q18; `o14_qi_D_a` left four gaps.
This check closes them with D_a's branch-2 test (`code/branch2.jl`, copied unchanged), so that D_a together with this
check is a second complete check of Q18. `o14_qi_D_b/` was not read; no code from `cgpt/` was run or imported.
Details, notation and reproduction: `NOTES.md`. Code: `code/`. Logs: `logs/`.

Labels: [P] argument written here, [X] exact computation (number fields, or degree-one places with the lifting
argument of NOTES Section 1), [M] modulo a prime, [N] numerical, [Q] quoted, [R] rerun.

## Verdicts

| Gap (D_a) | Verdict | Label |
|---|---|---|
| 1. Common-quartic component, factor L_42: one simple rank-loss residue point | **Closed.** Exact rank-loss point P* over Q[k]/L_42 (x0 from gcd(E, Res_z(T3, M_1)), z0 from gcd(T3, M_1..M_7), both linear; all seven minors vanish exactly, f_1 f_5 != 0); it is the only rank-loss point of the fibre. At two places every residue point has no repeated scale except one simple rank-loss point, which is the reduction of P*. L_42 excluded. | [X], [P] |
| 1. Factor 18k^2 - 37k + 20: rank-loss residue point | **Closed.** The rank-loss point lies on x = 0 (exact, simple root of E), where f_1 = kxz = 0; at two places every other residue point has no repeated scale. Excluded. | [X], [P]; f_1 != 0 [Q] |
| 2. Points 2k-3 (x = 2), 9k^2-23k+15 (x = 5-3k), cubic (x = 1/2), excluded by D_a only through quoted guards | **Closed without guards: excluded by the branch-2 test.** There the tail vanishes identically in z; exact Disc*(z) over the base field (degrees 45, 45, 40, coprime to rank loss and f_1 f_5); at one place each, every residue root carries repeated scales whose partners fail all eight openings. | [X] |
| 3. Chart 3 F4 at k = -1/2 and the cubic's simple points | **Closed.** k = -1/2: C_ab(-1/2, b) = (cubic)(quartic) over Q, each excluded at a place (no repeated scale). Cubic: C_ab = (b-1/2)^2 (b-r)^2 S(b) exactly; the cubic S excluded at a place; the double points are D_a's exact cases. D_a's run did not finish because of a loop that never ends when the curve drops degree (at a = 1), not because of cost. | [X]; double points [X, D_a] |
| 4. Regular-curve slices and Hankel faces | **Not needed for Q18** [P, reading of `last_pair/README.md` A1 and `remaining.json`]: the regular (48,29) component is excluded only by the A1 pair test (Q19, Q20), whose count runs over all of C with guards k, k-1, x, v_1, v_5 only, and whose prefix polynomials need neither distinct nodes nor a nonzero Hankel determinant. **Done anyway:** x = k, 1, 1/2, k = 1/2 and the three Hankel faces excluded by the branch-2 test at places; x = 0 excluded exactly (h_1 = q_1 = 0, so f_1 = 0); free-pencil points on the slices lie on the common-quartic cubic (excluded in A1). The face degrees 8, 3 and 23, 24 equal the README's. | [P], [X] |

With D_a's results (`o14_qi_D_a/CHECK.md`, Q18 table) this completes D_a's coverage of the Q18 list (19 chart/flag
systems, rational families, exceptional charts, pencils, compact curves and their base points, and the whole
common-quartic component of ordinary II-beta F2 in A1). The remaining dependencies are the same quoted inputs as for
D_a: the chart decompositions of FINDINGS 234, the chart guards (k != 0, 1 in II; d, x guards in I-beta) and the
common open conditions (c f_1 f_5 != 0, rank six), parent README Sections 1-7, and D_a's own exact results cited in
NOTES.

## Problems found

- No error in any statement checked.
- Minor (tooling, no effect on any result): D_a's `cpts2.jl` loops forever when the specialized curve drops degree
  (the first base value of chart 3, a = 1, where C_ab(1, b) = -8 b^2 (b-1)^4 has degree 6), because the loop skips
  such primes before counting them. This is why D_a's chart-3 base-point run was "stopped unfinished".
- Minor (precision of the README): the README presents the regular slices and Hankel faces as needed "in both
  branches"; in branch 2 the A1 argument of `last_pair/README.md` does not use them (Verdicts, gap 4).
- Note: D_a's "one further rank-loss residue point" over 18k^2 - 37k + 20 is the exact rank-loss point on x = 0
  (f_1 = 0), not a separate case.

## Controls

D_a's prefix-test controls rerun in my environment (`logs/test_prefix.log`, identical to D_a's) [M]; the residue
Disc* keeps its exact degree at every place used; the exact rank-loss points satisfy all seven minor equations and
the tail exactly and reduce to the residue rank-loss points; my F2 flag minors give the same pencil parameter as the
stored chart data at a test point; the face degrees agree with the README.

## Jobs

All workstation jobs have finished. Largest run: `cq_exact.jl`, about 2.5 minutes, peak resident memory 2.3 GB.
Recommendation: commit `CHECK.md`, `NOTES.md`, `code/`, `logs/`.
