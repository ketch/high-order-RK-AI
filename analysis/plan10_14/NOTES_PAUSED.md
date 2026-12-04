# (10,14) planner: notes at the pause (2026-12-04)

Notation: (p,s) = (order, stages). Sp_n(p,s) = weighted spine system with weight (1-t)^n (as in
`analysis/proof/NOTES.md`). Status: **paused on the manager's instruction** (a public repository,
dzhang314/RKResearch, claims s_min(10) >= 15 over the reals; not read or checked here). No PLAN.md was
written. No workstation job was launched, and nothing ran on CPUs 0-7.

## What was read
FINDINGS 1-30, stage_bounds.md, FUTURE_TASKS.md, MANAGER_STATE.md, `analysis/proof/NOTES.md` Secs. 0-2 and
11-13, `analysis/STRUCTURE_COMPARISON.md`, `search/SCREEN_LOB13.md`, `search/structured_ns/README.md`,
`search/hi/README.md`, `search/designs.py`, `search/designs_hi.py`, `search/hi/count_design.py`,
`search/structured_ns/export_design.py`, `search/perf/ns_perf_driver.jl`, `search/perf/run_range.sh`.

## Consequences for any (10,14) method from the proved results (my derivations, NOT checked)
Each uses only Sp_1(9,12) = ∅ (FINDINGS 29, for every n) and Lemma 1 / Lemma Red of NOTES.md:
1. **b_14 != 0.** Otherwise stages 1..13 give a point of Sp_0(10,13), and peeling (Lemma 1) gives
   Sp_1(9,12), which is empty.
2. **Irreducible in the spine sense** (the vectors P(wc) span C^13). Otherwise Lemma Red gives a point
   of Sp_0(10,13), which is empty by item 1's argument.
3. **a_{14,13} != 0.** (b^T A)_13 = b_14 a_{14,13}. If it vanishes, b^T A is supported on stages 1..12,
   which gives a point of Sp_1(9,12) = ∅. The same argument one level down gives nothing, since
   Sp_2(8,11) is nonempty.
4. **c_13 = c_14 = 1 is impossible.** b^T(I - C) would vanish on stages 13 and 14. With weight
   (1-t) and words of length <= 7, that gives a point of Sp_1(9,12) = ∅ (Butcher's Lemma 6 in spine
   form, as at the end of NOTES Sec. 13).
5. **Not proved:** c_14 = 1 (that would be F(0,10,14), the c_s conjecture), D(1), or b_2 = 0. Each is a
   heuristic, supported numerically by FINDINGS 5 and 18.

## Design observations (heuristic, unchecked)
- Stepanov's (10,15) design has 15 = 1 (c=0) + 5 opening stages (stage orders 1,2,3,3,3) + 8 interior
  stages (4 Lobatto-6 nodes, each visited twice; the first visits of th4 and th5 are unweighted) + 1
  (c=1). A 14-stage design must drop one of these. Two candidates:
  - **(a) a 4-stage opening 1,2,3,3.** My count: the first stage at stage order 4 then has 3 free
    entries (a_i2 = a_i3 = 0 are forced) for 4 bushy conditions, so it imposes one relation among
    c_4, c_5 and its node.
  - **(b) one interior node visited only once.** At order 10, a weighted singleton probably needs
    stage order 5, by analogy with FINDINGS 25.
  - The order-9 analogue of (a) and (b) is the 1080-design Lobatto-13 screen. It found 0 solutions,
    but with only 30 starts per design, so that is weak evidence (`search/SCREEN_LOB13.md`).
- **Tools.** `designs.build` accepts p = 10, and `export_design.py --module=...` plus
  `search/perf/ns_perf_driver.jl` (kernel fast, SNS_LINSOLVE=cqr) would run such designs unchanged.
  `search/hi/count_design.py` hard-codes p = 11 and q = 5. A p = 10, q = 4 version would use
  U = V_4 + e_s and N_res = sum_{m=0..4} [dim(V_{9-m} + U) - dim U]. That version was not written.
- No timing at (10,14) was measured. For reference: Stepanov (10,15) takes 4.4 CPU-s per start with
  the older driver, and the success rate is 1.5%.
