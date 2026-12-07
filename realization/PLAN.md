# Realization theory and stage counts: research plan

Approved by the user on 2026-12-07. Starting point: `rk-realization.md` at the project root.

## Notation

- (p,s) = (order, stages). `A` strictly lower triangular, `c = A 1`, `C = diag(c)`, output row `b^T`.
- Word: a product of letters `A`, `C` applied to the all-ones vector `1`. Exact model: `A` -> `J`
  (integration from 0 to t), `C` -> multiplication by t, `b^T` -> integral over [0,1].
- Caterpillar conditions through order p: `b^T w 1` = exact value for all words of length <= p-1
  (2^{p-1} conditions; other project files call them "spine" conditions). They are the order conditions
  for linear non-autonomous systems y' = M(t) y.
- Cat(p,s): the set of explicit s-stage tableaux satisfying them (elsewhere: Sp(p,s), Sp_0(p,s)).
- `E_k`: span of the word vectors of length <= k. `F_k`: the combinations in `E_k` whose exact polynomial
  is zero (defects), e.g. `z = A c - C c / 2` in `F_2`. `V_j`: the test rows defined in
  `cgpt/caterpillar-three-halves-bound.md`; they annihilate `E_k` when j + k + 2 <= p.

## What is already known (cite, do not redo)

D. K. Zhang's public repository `dzhang314/RKResearch` (AI-generated, not peer reviewed; revision
142293ce was read on 2026-12-07, statements only, proofs not checked here) has:

- s >= p+1 for p >= 5 from at most 16p caterpillar conditions, over every nonzero commutative ring (Lean):
  `ai-generated/research/erk-top-spine-stage-bound-native`.
- Minimum dimension ceil(p/2) of a commutative-algebra completion of the order data, and p with strict
  support; any bound above p must use the coordinatewise product:
  `ai-generated/research/canonical-rk-realization/CONTEXT-MATRIX-COMPLETIONS.md`.
- p explicit stages approximate the order-p conditions arbitrarily closely, and the sharp growth rate of the
  coefficients: `erk-near-order-p-stage-closure`, `erk-near-order-sharp-all-orders`.
- The remark that CA - AC = A^2 with C diagonalizable forces A^2 = 0.
- Real stage bounds using all trees: order 10 >= 15, 11 >= 17, 12 >= 19. In characteristic 0 without an
  ordering: 14, 17, 18.

## The main question

Do the caterpillar conditions alone need as many stages as the full order conditions for p >= 10? They do
for p <= 9. The three-halves note gives lower bounds 14, 16, 17 at orders 10, 11, 12.

- A point of Cat(10,14) would be the first known gap between linear non-autonomous and nonlinear stage counts.
- A proof that Cat(10,14) is empty over every field of characteristic 0 would also give s >= 15 for order 10
  over C, where only 14 is known.

**Answer (2026-12-07): yes at order 10.** Cat(10,14) is empty over every field of characteristic 0 (`cat10_theory/NOTES.md`; independent check in
`checks/cat10/CHECK_CAT10.md`). So order 10 needs 15 stages for both problem classes, over R and C. Orders 11 and above are open.

## Phase 1

| Task | Directory | Content |
|---|---|---|
| 1 | `realization/cat10_search/` | Numerical search for Cat(10,14), real and complex, with calibration |
| 2 | `realization/cat10_theory/` | What equality in the count forces at (10,14); contradiction or constraints for task 1 |
| 3 | `realization/order_five/` | Comparison of three order-five proofs; where diagonal C enters |
| 4 | `realization/connections/` | Connections to other areas; prior art |
| 5 | `realization/checks/` | Independent checks of every result |

## Phase 2 (after a report to the user)

- Orders 8 and 9: a short proof of the last missing stage. In three (9,13) methods, dim E_4 + dim V_3 + 1 = 13
  exactly, with the extra dimension sometimes in E_4 and sometimes in V_3 (numerical, three methods only).
- Stage counts strictly between p and the minimum: how many merged nodes (derivative evaluations) are needed
  to reach order p?
- Orders 11 and 12 for the main question.
