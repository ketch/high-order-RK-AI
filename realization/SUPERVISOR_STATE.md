# Supervisor state (read first after a context reset)

Current state only (user's instruction, 2026-12-12: keep nothing that is not currently relevant; history is in git).
Updated 2026-12-13 evening.

## Rules to remember
- Standing rules: global and project `CLAUDE.md`, the memory index, and `prompts/agent_common_rules_2026-12-11.md`
  (every agent brief starts by pointing to it). Read `strategy_review/REVIEW.md` and `NEW_APPROACHES.md` before
  choosing an approach for a new task.
- Every new result is checked twice before it is committed; checked results may be pushed without asking.
- Never commit personal data: before each commit grep the staged diff for home paths, account names, e-mail and IP
  addresses. ChatGPT logs that contain a home path stay uncommitted (`cgpt/` is the user's folder: never edit it).
- Current-state documents are overwritten when a result supersedes them (README, `stage_bounds.md`, figures, folder
  READMEs, FUTURE_TASKS); record documents keep history with one "Current status" pointer.
- Do not record cores, PIDs or the history of workstation rules in any prose document.
- Name non-record methods by class and stage count, not only by order.
- Report context size at each further 100k from 500k on; stop at 800k and wait if the user is away.
- Every final message starts with "# Answer".

## Next FINDINGS number: 279

## Records (explicit, classical order; all exact from order 28 to 41)
88, 94, 100, 107, 115, 122, 131, 140, 147, 157, 166, 172, 180, 187 at orders 28-41 (FINDINGS 190, 191, 219, 221, 224,
225, 227, 228).

## Night run 2026-12-18 (user away until after 04:00; "go until the weekly allowance or the 4am reset")
Four background agents, briefs: `lean/notes/short/brief_att11.md` (order-11 minimum in Lean via Zhang's proof),
`lean/notes/superlinear/brief_superlinear.md` (FINDINGS 50 in Lean), `realization/prompts/2026-12-18_upper_orders20_22.md`
(both-ends structure at orders 20-22), `realization/prompts/2026-12-18_order16_30.md` (order 16 with 30 stages).
Added later: `realization/prompts/2026-12-18_order15_27.md`, `lean/notes/growth/brief_growth_bp.md` (blueprint for
5q-9 / 6q-19 / 6q-18), `realization/prompts/2026-12-18_dirk_upper.md` (DIRK orders 18-20). Done: order 11 in Lean
(FINDINGS 277, pushed); superlinear blueprint checked (`lean/notes/superlinear/CHECK-blueprint.md`), statements frozen.
All report by 03:30; then check, record, and write the summary for the user.

## Running agents and what to do when they report
- **Order-14 write-up (2026-12-14, user: "write it with the simplifications").** LaTeX note `writeup/order14/`
  (about 64 pages, compiles clean; draft committed with its drafting records, no PDFs or build folders). ChatGPT's
  folder `cgpt/order14-24/` (cited as \cite{ChatGPTo14}) is public at the user's request. All shortenings checked
  twice (FINDINGS 253-256); finding 5 of the review: 257-262 done; the orders of υ at zeroX12 and inf4 computed a
  second time (FINDINGS 266), so every step is checked twice (the inf4 repeat at precision 160 agrees).
- **Count of the general construction (FINDINGS 268, 2026-12-15):** ChatGPT's floor((2/3)p^{3/2} + 3p) and exact count, with the triangular-front refinement (now step 3' of `realization/nonlinear/PROOF.md`), checked twice; `construction(p)` in `figures/stage_bounds.py` uses the refined count. It beats ChatGPT's methods at orders 42-43, 51 and 88-91.
- **ChatGPT's order 100 / 769 stages:** checked twice, FINDINGS 267 (upper bound 769 for p = 88..100). Stored: recipe + 4000-digit factored form (`search/solutions/s769_p100_README.md`). ChatGPT's decimal file and check A's .pkl files were deleted at the user's request (2026-12-15).
- **ChatGPT's order 50 / 266 stages:** checked twice, FINDINGS 263 (upper bound 266 for p = 42..50). The exact
  tableau of check A (checkpoint 1.47 GB, expansion 3.1 GB) is in check A's workstation folder `out_v2/`; it may be
  deleted (regenerable in about 1.5 h).
- **ChatGPT's order 60 / 348 stages:** checked twice, FINDINGS 264 (upper bound 348 for p = 51..60).
- **Order 14 / 24 stages:** every case excluded and checked twice (FINDINGS 208-240, 243); all quoted inputs Q1-Q24 of
  `realization/checks/o14_quoted_inputs/INVENTORY.md` checked twice (FINDINGS 241, 242, 244-249, 251, 252).
  Corrections for ChatGPT collected in FINDINGS 239-252 (not yet sent; ask the user).

## Committed today (latest)
- FINDINGS 252: fixed-fibre exclusion checked twice; all order-14 quoted inputs now checked twice.
- FINDINGS 251: Q19 lower bounds (480, 1,261) proved independently; fixed-fibre part at four bases still once.
- FINDINGS 250: learned from github.com/Shonanu/rk79-structure (not ours): D(1) at (7,9) in Lean, exact (7,9) methods with b_2 != 0.
- FINDINGS 248-249: Q18 and Q23 now checked twice.
- FINDINGS 241-247: quoted inputs of the order-14 proof (tasks A-E of the inventory); FINDINGS 243: Section 8 sub-case exact.
- FINDINGS 240: round 10, II-beta/II-beta excluded (deg tau = 14,757), deg c <= 72 exact; checked twice.
- FINDINGS 239: gamma Gb excluded in characteristic zero, checked twice.
- FINDINGS 238: cuts I and Q checked twice. Round-10 prompt and follow-up sent to ChatGPT; waiting.
- FINDINGS 237: round 8 (lower bound 14,757 independent of fits), checked twice.
- FINDINGS 236: B-B quoted inputs checked twice; cuts I/Q check A committed (check B running).
- FINDINGS 235: gamma P4 excluded exactly over Q, checked twice.
- FINDINGS 234: A2 one-end reduction checked twice.
- FINDINGS 233: second check of A2 common quartic/common quartic.
- FINDINGS 232: II-beta/II-beta partial count (round 7), checks A and B.
- FINDINGS 231: order 14/24 branch 2, checks A and B.
- FINDINGS 229: order 14/24, five B-B pairs excluded (round 6), checks A and B; round-5 run notes.
- FINDINGS 228: 187-stage order-41 method (ChatGPT, `cgpt/order41/`), checks A and B; README, stage_bounds, figures
  extended to order 41.
- FINDINGS 227: 147-stage order-36 method (ChatGPT, `cgpt/order36-gap/`), checks A and B; README, stage_bounds,
  figures. User decided to keep `s148_p36_reduced_1.txt` (no longer a record).
- seff7_repeated + checks, FINDINGS 226 (both effective-order-7 searches).
- 9c47e2b: per-pair bound note + both checks (no FINDINGS entry; user may want one).
- 3d9c2a3: method dedup (METHODS.md Section 8). Open: figures/structure scripts still cite removed/moved files
  (folder is off limits until the project ends); 6 job-list lines unchanged; F8 scripts not rerun (list in Section 8).
- 421d44f: orders 39 and 40 (FINDINGS 225), README/stage_bounds/figures to order 40. a4ff536: seff7_search.
- Cleanup items 1-7 committed (DELETED.md). Open: 110 untracked tableau files kept inside tmp/ folders, and about
  1,850 tracked logs kept because their folder's notes cite `logs/` generically: ask the user.
- f80dcca: project CLAUDE.md without dated history; storing rule = record ERK methods only, one copy. Global
  CLAUDE.md and memory notes cleaned (not in git).
- 02863b3: documentation rewrite, core/PID history removed, MANAGER_STATE.md deleted, this file rewritten.

## Open questions for the user
- 110 untracked tableau files kept inside tmp/ folders and about 1,850 generically cited logs: delete them too?
