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

## Next FINDINGS number: 225

## Records (explicit, classical order; all exact from order 28 to 38)
88, 94, 100, 107, 115, 122, 131, 140, 148, 157, 166 at orders 28-38 (FINDINGS 190, 191, 219, 221, 224). Orders 39, 40:
ChatGPT's 172 and 180 stages (`cgpt/order39-40/`), under check.

## Running agents and what to do when they report
- **Cleanup of useless data, items 1-7** (user's instruction): agent deletes from disk and lists everything in
  `realization/cleanup/DELETED.md`. Then: review, `git add -A` the deletions, commit.
- **ERK method deduplication** (user: one copy of each method, only record-count methods; not parallel): phase 1
  writes `realization/cleanup/METHODS.md` and waits for "go". Review, send "go", then commit with the citation edits.
- **Orders 39 and 40** (ChatGPT): check A (arguments, reproduction) and check B (own tree tests; asked to finish).
  If both pass: FINDINGS 225, README table and `stage_bounds.md` to order 40, regenerate figures.
- **Per-pair bound** (`realization/pair_bound/`): how many levels one equal-node pair can lengthen a block
  (follow-up of FINDINGS 223). Two checks when it reports.
- **7-stage effective order 7 with a repeated node** (`realization/effective_order/seff7_repeated/`): asked to
  finish and report. Then commit it together with `seff7_search/` (checked twice, corrections applied) and its checks.
- **ChatGPT round 5, order 14 / 24 stages** (`realization/one_more/order14_24_round5_runs/`): the II-beta/II-beta
  line fit was stopped as infeasible; the exact verification queue of the I-beta identity was still running.
  Await its final report; then decide whether to propose a round-6 prompt to the user.

## Uncommitted work ready to commit (after review of the diff)
- Documentation rewrite: `stale_audit/REWRITE.md` (first and second pass), checks `checks/stale_rewrite/`,
  `checks/stale_rewrite2/` (all their errors fixed); removal of core/PID and workstation-rule history from about
  166 prose files; `MANAGER_STATE.md` deleted (README line updated). Commit as one documentation commit; exclude
  unrelated uncommitted changes in `cgpt/`, `writeup/`, `search/hi/`, and untracked notes that were never committed.
- Core/PID mentions still left in files the rewrite agent was editing: `recipe_enum/NOTES.md`, `lift_play7/NOTES.md`,
  `relaxed_games/NOTES.md`, `relaxed_games/NOTES2.md`, `certified_numerics/NOTES.md`, `FUTURE_TASKS.md` (one line),
  `stale_audit/REWRITE.md`; also `search/hi/STATE.md` and `lean/` notes (other sessions' files: leave).

## Open questions for the user
- History in `CLAUDE.md` files and memory notes (dated origins of the laptop and load rules, the 32-core memory note):
  ask whether to remove.
