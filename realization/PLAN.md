# Realization theory and stage counts: research plan

Approved by the user on 2026-12-07. Starting point: `cgpt/rk-realization.md`.

**Current status (2026-12-12):** this file is a record of the plan and its results up to 2026-12-08; later results are in FINDINGS 150-222. Current bounds: `../stage_bounds.md`; open tasks: `../FUTURE_TASKS.md`. Two open questions named below have moved on: DIRK methods of order 16 need 25 or 26 stages (FINDINGS 81), and explicit methods of order 16 need 30 or 31 (a 31-stage method exists, FINDINGS 95, 137; lower bound 30, FINDINGS 151).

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

## Phase 2 (approved by the user on 2026-12-07)

Phase 1 is complete; the numerical search (task 1) was stopped at the user's request and is not used.

| Task | Directory | Content |
|---|---|---|
| 6 | `realization/order8/` | Short proof that Cat(8,10) is empty |
| 7 | `realization/order9/` | Short proof that Cat(9,12) is empty |
| 8 | `realization/order11/` | Is Cat(11,16) empty? (Nonlinear order 11 needs 17 stages, by Zhang.) |
| 9 | `realization/checks/` | A fresh checker for each result |

**Why tasks 6 and 7 matter.** Both facts are known (Butcher 1985; `writeup/proof/proof.tex`), with long case analyses for all weights (1-t)^m. With the three-halves
bound, which gives ceil(3p/2)-1 >= p+4 for p >= 10, only the unweighted cases (8,10) and (9,12) are needed to obtain s >= p+3 for p >= 8 and s >= p+4 for p >= 9. Short
proofs of these two cases would therefore replace both long proofs.

**Equality in the count** (supervisor's leads, to be verified by each agent). At (8,10) the count forces D(1), as at (10,14). At odd order, (9,12) and (11,16), there are two cases:
h_1 = 0 (D(1), with e_s as the extra dimension) and h_1 != 0.

No numerical searches unless the theory calls for a specific one. (Replaced on 2026-12-08: searches are fine where a success would improve on the best known result.)

**Results of phase 2 (2026-12-07).** All by hand, from the caterpillar conditions, each checked independently:

| Order | Stages needed | Proof |
|---|---|---|
| 5, 6, 7 | 6, 7, 9 | `writeup/proof/short_proofs.tex` (the count alone) |
| 8 | 11 (and 3q-1 at every even order 2q >= 8) | `order8/PROOF.md` |
| 9 | 13 | `order9/PROOF.md` |
| 10 | 15 | `order10_short/PROOF.md` (replaces the computations of `cat10_theory/`) |
| p >= 11 | at least ceil(3p/2) (improved for p >= 12 in phase 3) | `order11/PROOF.md` |

`writeup/proof/short_proofs.tex` proves all of them in one framework (order 10 over the reals only). In each of orders 8, 9 and 10 the checkers constructed tableaux over finite fields with one stage fewer
(order 8 for weighted conditions), so the last arithmetic step of each proof is needed. Nothing here is formalized in Lean.

**Phase 3: order 12 (2026-12-07).** Order 12 needs at least 19 stages, and for p >= 14 the bound ceil(3p/2) is improved (22 at order 14, ceil(3p/2)+2 for p >= 15). By hand, from the caterpillar conditions, each part checked independently: `order12/README.md`. Order 13 needs at least 21 stages: `order13/PROOF.md`, checked in `checks/order13/`.

**Order 14 and a better general bound (2026-12-07).** Order p needs at least 5q-11 stages for p = 2q >= 12 and 5q-8 for p = 2q+1 >= 11 (22 at order 13, 24 at order 14): `growth/PROOF.md`, checked in `checks/growth/`. One lemma on the growth of F_k replaces the proofs of phase 3.

Not scheduled: stage counts strictly between p and the minimum (how many merged nodes are needed to reach order p?).

**Superlinear growth (2026-12-07).** The number of stages is at least of order p^{3/2}: `superlinear/PROOF.md`, checked in `checks/superlinear/`. Growth by exactly two is excluded twice in a row from degree 14 and once from degree 29, which improves the bounds from order 32 on: `superlinear/step_two/NOTES.md`, checked in `checks/step_two/`. For the caterpillar conditions p^{3/2} is the true rate: `quadratic/lower/NOTES.md`, checked in `checks/quadratic/`. For nonlinear problems the rate is the same (M. Moenius, preprint of 2026-12-06, checked in `checks/moenius/`; comparison in `nonlinear/COMPARISON.md`), with at most (2/3)p^{3/2} + 4p stages: `nonlinear/PROOF.md`, checked in `checks/nonlinear/`. Open: the constants.

**Diagonally implicit methods (2026-12-08).** At least 5q-15 stages for p = 2q >= 12 and 5q-12 for p = 2q+1 >= 13: `dirk/lower/NOTES.md`, checked in `checks/dirk_lower/`. SDIRK methods with at most p^2/8 + 15p/8 stages: `dirk/upper/NOTES.md`, checked in `checks/dirk_upper/`. Numerical methods of orders 19 and 20 with 37 and 41 stages: `moderate/dirk/`, `moderate/dirk2/`. For linear problems 20 stages suffice at order 14: `dirk/order14/`, checked in `checks/dirk_order14/`. **Classical order 14 is also attained with 20 stages, so 20 is the minimum over the reals:** `dirk/order14_nonlinear/`, proof checked in `checks/dirk_order14_nonlinear/`. **Order 15 is attained with 23 stages (the lower bound):** `dirk/order15/`, proof in `checks/dirk_order15/`. Order 16: 25 stages suffice numerically for linear problems (`dirk/order16/`); open for nonlinear problems (25 to 27).

**Explicit methods at orders 15 to 20 (2026-12-08).** Numerical methods with 30, 37, 41, 45, 49 stages at orders 15, 17, 18, 19, 20: `moderate/explicit2/NOTES.md`. At order 15 the existence of an exact method is proved: `moderate/cert15/`, checked in `checks/cert15/`. Open: order 16 with 33 stages.

**One more stage (2026-12-08).** For linear problems, 22 stages suffice at order 13 (the lower bound) and 25 at order 14: `one_more/pattern/NOTES.md`, checked and certified in `checks/one_more_pattern/`. At order 12, 19 stages suffice (the lower bound): `one_more/order12/NOTES.md`, checked in `checks/one_more_order12/`. In progress: order 14 with 24 stages (`one_more/order14/`) (paused). **Classical order 14 is attained with 25 stages, so the minimum is 24 or 25:** `one_more/order14_nonlinear2/`, proof in `checks/order14_nonlinear/`. **Classical order 13 with 22 stages is achieved, so 22 is the minimum at order 13:** `one_more/order13_nonlinear/`, proof in `checks/order13_nonlinear/`. **Classical order 12 with 19 stages is achieved, so 19 is the minimum at order 12:** `one_more/order12_nonlinear/`, proof checked in `checks/one_more_order12_nonlinear/`.

**Nonnegative explicit methods (2026-12-08).** `nonneg/structure/`, `nonneg/construct/`, `nonneg/order6/`, with checks in `checks/nonneg_structure/`, `checks/nonneg_construct/`, `checks/nonneg_order6/`. Minimum 7 at order 5 and 10 at order 6 (`nonneg/order6b/`, checked in `checks/nonneg_order6b/`).
