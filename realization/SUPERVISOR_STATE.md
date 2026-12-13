# Supervisor state (read first after a context reset)

Current state only (user's instruction, 2026-12-12: keep nothing that is not currently relevant; history is in git).
Updated 2026-12-12 07:44 +03.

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

## Next FINDINGS number: 239

## Records (explicit, classical order; all exact from order 28 to 38)
88, 94, 100, 107, 115, 122, 131, 140, 148, 157, 166 at orders 28-38 (FINDINGS 190, 191, 219, 221, 224); orders 39, 40: Orders 39, 40:
172 and 180 (ChatGPT, FINDINGS 225, exact, committed 421d44f).

## Running agents and what to do when they report
- **ChatGPT round 5, order 14 / 24 stages** (`realization/one_more/order14_24_round5_runs/`, untracked like the rest
  of the order-14/24 work): user said 2026-12-12 to finish the Ib and IIa exact checks on all free cores. Restarted
  14:13 with 62 workers (Ib indices 1790-3880, IIa 30-3810; ~250 core-hours, so roughly 4-6 hours). A laptop
  watcher exits on `verify/FAIL` or when both queues end. Then: count accepted fibres per source from
  `~/rk_o14_round5_runs/verify/*.out` (need Ib >= 3,864, IIa >= 3,796; run extra ranges if short), update NOTES,
  have the result checked, and report.

- **Order 14/24 (2026-12-13):** ChatGPT works on round 7 (II-beta/II-beta). Running checks, folders under
  `realization/checks/`: `o14_a2_quartic_b2` (second check of FINDINGS 215 (c)), `o14_a2_endcharts_{a,b}` (A2 one-end reduction),
  `o14_section8_b` (second check of README Section 8), `o14_bb_inputs_{a,b}` (B-B quoted inputs, exact.cpp for
  Ib/IIa; check A done, no error); `cgpt_o14_round7_{a,b}` (ChatGPT round 7); and
  `realization/one_more/order14_gamma_p4/` (exact treatment of the gamma family P4). ChatGPT round 8 done
  (all 373 assigned; upper bound open): checks `cgpt_o14_round8_{a,b}`, height calibration of the pencil relations
  `realization/one_more/order14_24_round8_pencil/` (calibration done: heights above about 10,700 bits, no stabilization by 1,024 primes; user: wait for ChatGPT round 9 before the full lift). Round-9 prompt: `realization/prompts/chatgpt_2026-12-13_order14_24_round9.md`. Gamma P4: excluded exactly by `realization/one_more/order14_gamma_p4/` (uncommitted), checks `o14_gamma_p4_{a,b}` running.
  Also running: `o14_bb_inputs_b`.

## Committed today (latest)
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
