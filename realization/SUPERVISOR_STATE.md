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

## Next FINDINGS number: 230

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

- **Order 14/24, overnight 2026-12-12/13 (workstation unreachable until the user returns):**
  - Three I-alpha B-B pairs excluded by `realization/one_more/order14_24_ialpha_pairs/` (uncommitted); checks
    `realization/checks/o14_ialpha_pairs_{a,b}/` running (laptop-only parts tonight). When both pass: FINDINGS entry,
    FUTURE_TASKS, commit.
  - Branch 2: check A holds (`realization/checks/o14_branch2_a/`, uncommitted); check B (`o14_branch2_b/`) stopped for the night,
    all agreeing so far; open: the degree-1,266 simple factor (`simple.jl`, may have finished on the workstation in
    `rk_o14b2_b`), exact d_I (`exact_deg.jl`); next steps in its NOTES.md. Resume it (or a fresh agent) in the
    morning; when it passes: FINDINGS entry, commit both.
  - Round-7 prompt for ChatGPT committed (`realization/prompts/chatgpt_2026-12-12_order14_24_round7.md`, data in
    /tmp/rk7 on the laptop); the user sends it.
  - User asked not to be updated until they say they are back.

## Committed today (latest)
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
