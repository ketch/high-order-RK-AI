# Check: task B2 of the quoted-input inventory (Q10, Q11, Q12), order 14 / 24 stages

Checker: one agent, 2026-12-13; second, independent check of items Q10-Q12 of
`realization/checks/o14_quoted_inputs/INVENTORY.md` (each checked once before: Q10 by `cgpt_o14_round7_a`
numerically, Q11 by `cgpt_o14_round8_a`, Q12 by `cgpt_o14_round10_a` modulo primes). Method, data and
reproduction: `NOTES.md`. Own code (Julia/Nemo/FLINT) on top of team code from checks B of rounds 8 and 10 (exact
Puiseux trees, Laurent series, our tau); no ChatGPT code was run or imported; ChatGPT's files were read for the
claims and, in one case (the 12-branch scale-zero group), for the shape of a candidate centre that was then derived
and verified exactly. Every computation here is exact over Q or a number field; nothing is modulo a prime.
Labels: [X] exact computation, [P] proof/argument, [Q] quoted (location given), [R] rerun of team code.

## Verdicts

| Item | Claim | Verdict |
|---|---|---|
| Q10 | Round 7: 88 contributions at infinite scale: (3,5) 2, (4,5) 6, (4,6) 16, (3,6) 8, X = 0 at k = 5/3 and 3/2: 24 + 24, k = 3/2, X = 2: 8 (arcs, ramification, orders of tau) | **Confirmed [X]**. Exact Puiseux trees of the curve C at all seven centres (all sheets accounted, so the place lists are complete) and exact Laurent series over the leaf fields: places 2, 3, 4, 2, 12, 12, 2; ramification 5, 5, 3, 3, 2, 2, 3; v(c) = -2, -2, -1, -1, -1, -1, -1; v(tau) = 1, 2, 4, 4, 2, 2, 4; total **88**. Local identity verified along every branch. |
| Q11 | Round 8: origin group at k = 0 over the degree-16 factor: 32 branches, tau of order 2, 64 contributions | **Confirmed [X, P]**, by a route independent of the curve C and of round 8's formulas: own scaling of the six original rows (k = kappa z^3, c k = z, X, D, T of order 3); own initial system (s = 14, beta = -42, four equations equal to round 8's); elimination gives an irreducible degree-16 factor; one field of degree 32 (kappa0 = +-G0^(-1/2)); invertible 6x6 Jacobian, so 32 unique arcs; exact series to order 24 over the degree-32 field: v(c) = -2, **v(tau) = 2** on each, primitive, 32 distinct places, **64**. Also v(h) = 36, v(E3) = 9, v(n6) = 15, v(u) = 12, v(delta) = 3: round 10's lower bounds at the origin are attained. |
| Q12a | Round 10 Newton groups oneX1, zeroX1, zeroX5 | **Confirmed [X]**: oneX1 32 places, v(h) = 6, v(tau) = 0; zeroX1 6 places, v(h) = 26, v(tau) = 0; zeroX5 12 places (e = 2), v(h) = 11, v(tau) = 2; all ten listed orders equal ChatGPT's. (Also zeroX4: same as ChatGPT's.) |
| Q12b | The 12-branch part of the 122 scale-zero group (sextic base, s = 0, two D) | **Confirmed [X, P]**: 12 places (one field of degree 12), smooth arcs with parameter c (invertible 6x6 Jacobian), **v(h) = 9** (the raw bound 9 of round 10, attained), **v(tau) = 2** (contribution 24). Positive controls: the two rational-cubic groups give v(tau) = 2, 3 and v(h) = 10 (known values). |
| Q12c | Multiplicities of the groups with positive entries (recurrence.md): Aq 40, Cq 20, Aj 72, Bj 36, Cj 18, Bpure 90, Cpure 48 | **Confirmed exactly [X]** (the root counts and simplicity/unit tests of every initial system, over number fields and Q(X); the A and B systems also recomputed directly from the original rows). **One error found** in recurrence.md/profiles.py (system A, row 1, coefficient of H), minor: with the corrected coefficient all counts stand (Problem 1). The blown-up construction and the determinant savings b are quoted [Q: recurrence.md; audited in checks A and B of round 10]. |

## Problems found

1. **Minor (error in a formula, no effect on any count).** `cgpt/order14-24/bb/round10/recurrence.md`, section
   "One expansion": "The Delta correction is ((1+z)a - 2(1+w))Delta" (row 1). Since R_0 = sum_i A_i y^i R_i and
   R_1 = (1+w) N_0 + ... with N_0 = L_0 + Delta, the correct correction is ((1+z)(a + A_1 y(1+w)) - 2(1+w))Delta.
   Hence in system A ("A. The double node stays separate") row 1 should read
   ((1+z)G* - 2(1-S))W + z(1-S)F - B + ((1+z)A_1 y - 2)H + (1+z) sum A_i y^i U_i = 0 (A_1 = 54), not "- 2H".
   `profiles.py` (function AA) uses -2. [X] The determinant of the Jacobian of the original six rows (computed
   without recurrence.md, for q and j) is a constant multiple of det A(z) with the corrected coefficient and is not
   proportional to it with ChatGPT's. With the corrected coefficient the determinant still has degree 5, a simple
   root z = 0, and four further simple roots, none equal to -1, at which the required five-row minors are units; so
   Aq = 40 and Aj = 72 stand, but the z-roots that ChatGPT's modular test examined are not the actual ones. The
   extra term is O(epsilon) in system C and does not enter the solvability argument of B, so B and C are unaffected.
   Suggested fix: correct the sentence and row 1 of A, and rerun profiles.py.

No other problem found.

## Not checked / quoted

- That C is birational to the moving curve S with D, c rational on it, and the first-pivot reduction [Q: round 8,
  FINDINGS 237; first-pivot-proof.md, inventory Q8, Q9]; for the scale-zero and origin arcs computed from the rows,
  membership in S rests on the same quoted argument (guards nonzero on the punctured arc; checked: k, k - 1, X, D, T
  nonzero at the centres or along the arcs).
- The construction of recurrence.md (blown-up coordinates, savings b = 3, 6, 2) beyond the initial systems [Q].
- The other 110 branches of the 122 scale-zero group and the 80 and 24 groups (not part of this task).
- Two cross-checks on the curve C did not finish and are not used: the origin branches on C, and the tree at the
  j centres (NOTES Sections 2 and 7).

## Recommendation

Commit this folder (`CHECK.md`, `NOTES.md`, `code/`, `logs/`). Report Problem 1 to ChatGPT with the next round.
