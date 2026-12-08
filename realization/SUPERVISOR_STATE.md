# Supervisor state (read first after a context reset)

Updated 2026-12-08, after the user's return.

## Agents running (five)
| Task | Directory | Notes |
|---|---|---|
| Linear order 14 with 24 stages: nonexistence proof, part 6 (continued at the user's request) | `one_more/order14_proof6/` | Cores 55-59, and 54 when the old job ends. Follows `order14_proof5/` (finished): (S) derived at both ends, gamma excluded, most of type A settled in characteristic 0, all unchecked; main obstacle B-B. The computation `N1.py` with saturations (proof5, Section 11) was refused by a permission check; the user allowed it on 2026-12-08 (this computation only, on the workstation), and the agent was told. If proved: independent check of everything used. |
| Explicit order 17 with at most 36 stages (now 37; lower bound 32) | `one_more/order17/` (second agent in the same folder) | Two-ended structure, opening (10,0). Order 16 with 31 stages is finished (FINDINGS 95; `one_more/order16/`, `one_more/order16_31/`, pushed). |
| DIRK order 20 with 40, then 39 stages (now 41; lower bound 35), then counts for orders 21, 22 | `dirk/order20/` (second agent in the same folder) | Order 19 with 36 stages is finished (FINDINGS 104, pushed). The live part needs an explicit form; the old solver was not good enough. |
| Explicit orders 20 and 22 with 48 and 57 stages (now 49 and 58); then one stage fewer at 18 to 21 (40, 44, 49, 53: FINDINGS 97, 99, 66, 100) | `moderate/explicit17to21/` (second agent in the same folder) | New second part for e = 9. |
| Explicit orders 23 to 32 below 62, 67, 74, 79, 86, 91, 97, 103 (orders 23 to 30) | `moderate/explicit5/` | Follows `moderate/explicit4/` (finished; FINDINGS 98, 101 to 103, pushed). |

**Finished 2026-12-08, 11:50:** existence proof for DIRK order 17 with 29 stages (`checks/dirk_order17/`, FINDINGS 93, checked, pushed). Core 60 is free.
`cgpt/order21` to `order24`, `order27` are checked, recorded and pushed. Tool for all rooted trees at any order, in seconds: `checks/tools/forest_random.py FILE STAGES ORDER [SEED] [DIGITS]`.

Not committed: `one_more/order14_proof3/` to `order14_proof6/` (unchecked).

## Standing instructions from the user
- Zenodo: `.zenodo.json` and `CITATION.cff` are prepared for release v1.0. **The user wants to finish cleaning up `writeup/proof/short_proofs.tex` before getting a DOI (2026-12-08); do not ask about the release again until they bring it up.** Then: the user enables the repository in Zenodo, update version and date in both files, create the GitHub release.
- **New plan (user, 2026-12-08): D. K. Zhang, M. Moenius and the user combine their results and publish them together. No separate write-up.** This folder was switched on 2026-12-08 to the cleaned history; its remote is `ketch/high-order-RK-AI` (**public since 2026-12-08**; every push is visible at once). Local hooks (`.git/hooks/check_private.py`) block commits and pushes that contain private data; never bypass them. New results that have been checked may be pushed to this repository without asking (user, 2026-12-08); unchecked results, history rewrites and changes of visibility need approval. Treat everything committed from now on as public.
- No limit on weekly usage for now (user, 2026-12-08, about 10:35: "It's okay to keep going past 40%. I'll let you know if there is a limit later on."). The earlier limits of 30% and 40% no longer apply.
- Agents at most Opus/high. Laptop: at most 25% for the whole team. Workstation: all 64 cores (user, 2026-12-08: no other teams use it now; before: 16). Allocation: order 17: 0-11, 48-50; explicit 18-21: 12-23, 51, 52, 60; explicit 22-30: 24-31, 53, 63; order-14 proof: 32-39, 54-59; DIRK 19, 20: 40-47, 61, 62. Memory limits per agent 30 to 70 GB (251 GB in all).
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
