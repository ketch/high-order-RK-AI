# Supervisor state (read first after a context reset)

Current state only (user's instruction, 2026-12-12: keep nothing that is not currently relevant; history is in git).
Updated 2026-12-12 07:44 +03.

## Rules to remember
- Standing rules: global and project `CLAUDE.md`, the memory index, and `prompts/agent_common_rules_2026-12-11.md`
  (every agent brief starts by pointing to it). Read `strategy_review/REVIEW.md` and `NEW_APPROACHES.md` before
  choosing an approach for a new task.
- Every new result is checked twice before it is committed; checked results may be pushed without asking.
- Never commit personal data: before each commit grep the staged diff for home paths, account names, e-mail and IP
  addresses. ChatGPT logs that contain a home path stay uncommitted (`cgpt/` is the user's folder: never edit it, except
  the method dedup, which the user allowed).
- Current-state documents are overwritten when a result supersedes them (README, `stage_bounds.md`, figures, folder
  READMEs, FUTURE_TASKS); record documents keep history with one "Current status" pointer.
- Do not record cores, PIDs or the history of workstation rules in any prose document.
- Name non-record methods by class and stage count, not only by order.
- Report context size at each further 100k from 500k on; stop at 800k and wait if the user is away.
- Every final message starts with "# Answer".

## Next FINDINGS number: 226

## Records (explicit, classical order; all exact from order 28 to 38)
88, 94, 100, 107, 115, 122, 131, 140, 148, 157, 166 at orders 28-38 (FINDINGS 190, 191, 219, 221, 224); orders 39, 40: Orders 39, 40:
172 and 180 (ChatGPT, FINDINGS 225, exact, committed 421d44f).

## Running agents and what to do when they report
- **ERK method deduplication, phase 2** (fresh agent; plan `realization/cleanup/METHODS.md`). User's decisions
  2026-12-12: delete seed copies and repoint scripts (F8); delete non-record methods incl. the exact 18-stage order-11
  method and fix README (F9); edit every citation incl. FINDINGS/CHECK.md (not raw logs); cgpt/ may be changed for
  this task. F7 released (agent applies it).
  When it reports: review git status/diff, then commit.
- **Per-pair bound** (`realization/pair_bound/`): reported (no bound; persistence lemma; no gain below order 38).
  Checks A and B running (`checks/pair_bound_a/`, `pair_bound_b/`). Commit note + checks after both.
- **7-stage effective order 7 with a repeated node** (`realization/effective_order/seff7_repeated/`): reported, none
  found in 101,698 starts. Checks A and B running (`checks/seff7_repeated_a/`, `_b/`). Then commit it with a FINDINGS
  entry covering both seff7_search (committed a4ff536, no FINDINGS entry yet) and seff7_repeated.
- **ChatGPT round 5, order 14 / 24 stages** (`realization/one_more/order14_24_round5_runs/`): the II-beta/II-beta
  line fit was stopped as infeasible; the exact verification queue of the I-beta identity was still running.
  Await its final report; then decide whether to propose a round-6 prompt to the user.

## Committed today (latest)
- 421d44f: orders 39 and 40 (FINDINGS 225), README/stage_bounds/figures to order 40. a4ff536: seff7_search.
- Cleanup items 1-7 committed (DELETED.md). Open: 110 untracked tableau files kept inside tmp/ folders, and about
  1,850 tracked logs kept because their folder's notes cite `logs/` generically: ask the user.
- f80dcca: project CLAUDE.md without dated history; storing rule = record ERK methods only, one copy. Global
  CLAUDE.md and memory notes cleaned (not in git).
- 02863b3: documentation rewrite, core/PID history removed, MANAGER_STATE.md deleted, this file rewritten.

## Open questions for the user
- 110 untracked tableau files kept inside tmp/ folders and about 1,850 generically cited logs: delete them too?
