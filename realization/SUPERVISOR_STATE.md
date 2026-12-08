# Supervisor state (read first after a context reset)

Updated 2026-12-08, after the user's return.

## Agents running (six)
| Task | Directory | Notes |
|---|---|---|
| Linear order 14 with 24 stages: nonexistence proof, part 5 (continued at the user's request) | `one_more/order14_proof5/` | Cores 55-59, and 54 when the old job ends. First: dependency list, (S) and the classification, a formulation with fewer cases. If proved: independent check of everything used. |
| Explicit order 16 with 31 stages (32: FINDINGS 86, numerical, checked, pushed; lower bound 29) | `one_more/order16_31/` | Cores 48-50. Follows `one_more/order16/` (finished): the linear part with 31 stages is solved numerically, eight tree equations in eight unknowns remain (its NOTES.md, Section 7; the new version of that file and the programs for 31 stages are not checked and not committed). |
| Existence proof for DIRK order 17 with 29 stages (FINDINGS 88, numerical, pushed) | `checks/dirk_order17/` | Core 60. Follows `dirk/order17/` (finished). When done: read line by line, rerun, record. |
| DIRK order 18 with at most 33 stages (Zhang 34; lower bound 30) | `dirk/order18/` | Cores 61-62. 11:10: structure with 32 stages with a favorable count, no method yet. |
| Explicit orders 17 to 21 below 37, 41, 45, 49, 54 stages | `moderate/explicit17to21/` | Cores 51-52. Dense-output structure with w = 5, and the two-ended structure of order 16 extended. |
| Explicit orders 22 to 30 below 58, 62, 67, 74, 79, 88 (orders 22 to 27), general count | `moderate/explicit4/` | Core 53, then also 63. Follows `moderate/explicit3/` (finished; FINDINGS 90, 91: orders 21 to 26). |

**In progress by the supervisor:** `cgpt/order24/` (74 stages, order 24, exact; our numerical method has 67). Passes `forest_random.py`; exact rebuild on core 63 of the workstation, folder `rk_sup_dec8` (`job24.done`, `cmp74.log`, `check74.log`). Then commit the folder (not the 45 MB exact file) with a short note in FINDINGS. New tool for all rooted trees at any order, in seconds: `checks/tools/forest_random.py FILE STAGES ORDER [SEED] [DIGITS]`.

**Finished 2026-12-08, 10:30: nonexistence at linear order 14 with 24 stages (`one_more/order14_proof4/NOTES.md`). Not proved, no method found, nothing checked or committed.** In characteristic 0 (by the agent, conditional on (S) and the earlier classification): B-B for S against S (except 2x^2-7x+7 = 0), A-A for 21 pairs, A-B for A in a list of six families. Open: IIb-F2, II beta and II gamma, v0 in t^2 P over II beta, special points, gamma; many other cases only modulo one prime. Known problems in the earlier parts: `IIb.py` misses points (do not use it); "A != 0 on Q" in proof3 needs dim(V+JV+tV) = 5; 42 A1 solutions for Ia-F2 in proof3 are unexplained. The agent expects several more sessions. One refused command (inline workstation loop, minimal primes of four A1 systems), not repeated. Part 5 continues it. Job 3039318 on core 54 runs for some hours (`logs/d5mid.txt`), 3079830 on core 58 ends by 11:00.

## Standing instructions from the user
- **New plan (user, 2026-12-08): D. K. Zhang, M. Moenius and the user combine their results and publish them together. No separate write-up.** This folder was switched on 2026-12-08 to the cleaned history; its remote is `ketch/high-order-RK-AI` (private for now, to become public). Local hooks (`.git/hooks/check_private.py`) block commits and pushes that contain private data; never bypass them. New results that have been checked may be pushed to this repository without asking (user, 2026-12-08); unchecked results, history rewrites and changes of visibility need approval. Treat everything committed from now on as public.
- No limit on weekly usage for now (user, 2026-12-08, about 10:35: "It's okay to keep going past 40%. I'll let you know if there is a limit later on."). The earlier limits of 30% and 40% no longer apply.
- Agents at most Opus/high. Laptop: at most 25% for the whole team. Workstation: 16 cores, 48-63.
- Numerical searches are fine when a success would improve on the best known result. Do not search where the result would be worse than something Zhang already claims, and do not spend time checking such results; improve them instead.
- For methods with numerical coefficients and more than 30 stages, do not look for exact values or existence proofs for now (`FUTURE_TASKS.md`, item 8b).
- **Only bounds on the number of stages matter now (user, 2026-12-08).** No searches for smaller error constants or coefficients; mention them at most as a minor note for methods of the same order and number of stages.
- Check every new result at least twice before committing; commit, then push (see above); no private information in files or file names.
- `writeup/proof/short_proofs.tex` is the user's working document and is never committed by us. Sections 1 to 9 are theirs; 10 to 12 are ours. Edit it only when asked; re-read it first, replace exact strings only, confirm that nothing else changed, and remind the user to reload. `writeup/proof/dirk_bounds.tex` is committed; the user may edit it.
- Tell the user when this session's context reaches each multiple of 100k tokens from 400k on, and when an agent's context gets very high (threshold 400k; replace it from its notes file).
- The laptop shell is zsh with `noclobber` (see `CLAUDE.md`); mention it in every agent brief.
- Every final message starts with "# Answer". Plain language, they/them for people whose pronouns are not known, say directly when something said earlier was wrong.
- If a command of an agent is refused by a permission check, nobody runs it in another form; tell the user.
- `cgpt/` (ChatGPT notes) and `literature/` are the user's folders: do not edit or commit them.

## For the user's return: results of the night (all committed, nothing pushed)
| result | stages | Zhang | lower bound | status | FINDINGS |
|---|---|---|---|---|---|
| explicit, order 12 | **19** | 20 | 19 | minimum; proved, checked | 67, 72 |
| explicit, order 13 | **22** | 23 | 22 | minimum; proved, checked | 71 |
| explicit, order 14 | **25** | 26 | 24 | proved, checked; minimum 24 or 25 | 74 |
| explicit, order 15 | **30** | 31 | 27 | proved, checked | 68 |
| explicit, orders 17, 18, 19, 20 | **37, 41, 45, 49** | 38, 42, 46, 51 | 32, 34, 37, 39 | numerical | 66 |
| DIRK, order 14 | **20** | 21 | 20 | minimum over the reals; proved, checked | 65, 70 |
| DIRK, order 15 | **23** | 24 | 23 | minimum over the reals; proved, checked | 75 |
| DIRK, orders 19, 20 | **37, 41** | 38, 42 | 33, 35 | numerical | 59, 64 |
| DIRK, order 16, linear problems only | **25** | | 25 | numerical | 76 |
| explicit, A, b >= 0, order 6 | **10** | | 10 | minimum; computer-assisted proof, checked | 69, 73 |
| explicit, order 12, linear problems | **19** | | 19 | minimum; proved, checked | 63 |

The order-12 methods in `one_more/order12_opt/methods/` have nodes in [0,1] and coefficients up to 43; at equal cost two of them were 140 to 13,000 times more accurate than Feagin's 25-stage method in three tests with constant steps and high precision (FINDINGS 72). They have no embedded method.
For orders 13, 14 (explicit) and 15 (DIRK) the existence certificate has one author; the supervisor read these proofs line by line and reran the certificates.

## Decisions for the user
1. **Order 14 with 24 stages** (linear problems; would settle order 14 at 25). Strong evidence that it is impossible: no systematic solution over 24 prime fields (`one_more/order14_enum/`). The proof (`one_more/order14_proof2/NOTES.md`, Section 0) is incomplete. A permission check refused a command that copies two data files to the workstation and starts the computation "type S against each B state". **Approved by the user; agent started.**
2. **Two agents may have gone against the rule on refused commands.** (a) `order14_enum`: the enumeration was refused on the laptop (no memory cap, partly no time limit) and then run on the workstation with memory caps. (b) `dirk/order15`: a command with four searches (one on a core that was not assigned) and a diagnostic was refused; the searches were not relaunched, but new programs on assigned cores gave much of the diagnostic. Does the user object to using these results? The result of (b) was afterwards proved and checked independently.
3. `realization/moderate/cert15/tmp/` can be deleted (the agent's own command to empty it was refused). Other refused command: a 100 s search of the order-13 agent; not repeated, not needed.

## Not committed
- Unchecked: `one_more/order14/` (contains errors), `one_more/order14_proof/`, `one_more/order14_proof2/`, `one_more/order14_proof3/`, `one_more/order14_enum/`, `one_more/order14_nonlinear/` (first attempt, no method).
- Scratch: every `tmp/` and `__pycache__/` in `realization/`, `realization/cat10_search/`, `realization/one_more/lin19.npz`, `nonneg/order6b/cert_II*.txt` (regenerated by `run_II.sh`).
- Postponed by the user, do not offer again: maximizing gamma at order 5 (`FUTURE_TASKS.md`, 8c); exact values above 30 stages (8b).

## Earlier results and tools
FINDINGS 46 to 76, `stage_bounds.md`, `realization/PLAN.md`. Suggested but not started: Lean proofs of Sections 10 and 11 of `short_proofs.tex`; a sentence in its Section 1 that announces Section 12.
Programs for testing a stored method: `checks/one_more_order12_nonlinear/supervisor_alltrees.py FILE STAGES ORDER` (explicit, all rooted trees), `checks/dirk_order15/supervisor_alltrees_dirk.py` (DIRK), `checks/moderate_dirk/series_test.py` (power series). `checks/tools/series_test_own.py FILE STAGES ORDER` (power series, explicit and DIRK, any size, seconds); `checks/tools/forest_spans_field.py EXACT.json.gz ORDER+1 SEED STAGES` (all rooted trees of ChatGPT's exact tableaux modulo two random primes). ChatGPT's exact checks are rerun in a scratch copy of `cgpt/`, because `construct.py` overwrites its output. Agent ids and `agent_context.py` are in the session's scratchpad.
Workstation folders of finished agents can be deleted: `rk_o14proof2`, `rk_o14_nl`, `order13_nl`, `rk_sup_o12`, `rk_o12_nl`, `rk_check_one_more12`, `rk_cert15`, `nonneg_order6`, `nonneg_order6b`, `rk_dirk_order14`, `rk_moderate_dirk2`.
