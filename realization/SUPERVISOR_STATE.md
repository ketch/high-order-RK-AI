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

## Records (explicit, classical order; all exact from order 28 to 41)
88, 94, 100, 107, 115, 122, 131, 140, 147, 157, 166, 172, 180, 187 at orders 28-41 (FINDINGS 190, 191, 219, 221, 224,
225, 227, 228).

## Running agents and what to do when they report
- **Nothing runs** (2026-12-13 afternoon). Weekly plan usage was at 97%; the user will use a weekly reset at 100%.
- **Order 14 / 24 stages:** every case of ChatGPT's split except the B-B pair II-beta/II-beta is excluded and checked
  twice, given quoted inputs (FINDINGS 208, 213, 215, 229-231, 233-236, 238; reduction checked in
  `realization/checks/o14_casesplit_{a,b}/`). Weaker points: README Section 8 sub-case (valuation two, II-beta F4,
  a_{11,10} = 0) only [M] in the second check; gamma family Gb tests [M]; deg c <= 72 rests on ChatGPT's exact
  computation rerun once; some hand steps quoted. II-beta/II-beta: 14,757 <= deg tau (FINDINGS 232, 237) and
  deg tau <= 76,200 (ChatGPT round 9, `cgpt/order14-24/bb/round9/`, NOT checked). Pencil lift impractical (heights
  > 10,700 bits; round-9 height test negative; `realization/one_more/order14_24_round8_pencil/`).
- **Waiting for ChatGPT round 10** (prompt `realization/prompts/chatgpt_2026-12-13_order14_24_round10.md` and
  `..._round10_followup.md`, both sent): close the pole count (upper bound 14,757). When it arrives: read
  `cgpt/order14-24/bb/round10/`, report to the user, propose two checks (of round 9 and round 10 together); mind the
  user's plan usage.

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
