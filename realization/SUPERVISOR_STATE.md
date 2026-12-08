# Supervisor state (read first after a context reset)

Updated 2026-12-08, 12:27. FINDINGS go up to 114; the next number is 115.

## Agents running
| Task | Directory | Notes |
|---|---|---|
| Linear order 14 with 24 stages: nonexistence proof, part 7 (continued at the user's request) | `one_more/order14_proof7/` | Cores 34-39, 54, 56, 57, 59. Follows `order14_proof6/` (finished; its Section 0 lists all cases with status; unchecked, not committed). Closed equations for B-B; I alpha against itself nearly settled; other B-B pairs and parts of type A open. If proved: independent check of everything used. |
| Check of the closed system of this proof (parts 5 and 6) | `checks/order14_lower_closed/` | Cores 32, 33, 55, 58. Pass errors on to the agent of part 7. |
| Explicit order 17 with at most 36 stages (now 37; lower bound 32) | `one_more/order17/` (second agent in the same folder) | Two-ended structure, opening (10,0). Order 16 with 31 stages is finished (FINDINGS 95; `one_more/order16/`, `one_more/order16_31/`, pushed). |
| DIRK order 20 with 39 stages (now 40, FINDINGS 111; lower bound 35), order 21 with 44 | `dirk/order20c/` (new agent) | Cores 40-47, 61, 62. Follows `dirk/order20/` (finished, pushed; Sections 6d, 6e). Everything except four tree equations is solved for 39 stages; jobs of the old folder `rk_dirk20` still run. |
| Explicit orders 20, 21, 22 with 47, 52, 56 stages (now 48, 53, 57: FINDINGS 108, 100, 109) | `moderate/explicit20to22/` (new agent) | Follows `moderate/explicit17to21/` (finished, pushed), Section 7, item 1. Cores 12-23, 51, 52, 60. |
| Explicit order 23 with 61, orders 26, 27 with 77, 84, orders 28 to 30 with 90, 96, 102 stages, then 31, 32 (now 62, 78, 85, 91, 97, 103) | `moderate/explicit6/` (new agent) | Cores 24-31, 53, 63. Follows `moderate/explicit5/` (finished: FINDINGS 105, 106, 107, 110; its searches still run, see its NOTES.md). |

**Finished 2026-12-08, 11:50:** existence proof for DIRK order 17 with 29 stages (`checks/dirk_order17/`, FINDINGS 93, checked, pushed).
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
- `cgpt/` (ChatGPT's work) is the user's folder: do not edit it; its methods and notes are committed once checked, without the large exact tableaux. The two deleted scripts there (`order15-extension-test.py`, `order15-stage-replacement.py`) are the user's matter; leave them. `literature/` is never committed.
- The order-17 agent finished a turn and waits for its jobs on the workstation: read `out/pfl8.log` to `pfl11.log`, `gP48.log`, `gR49.log` there, then resume it or start a successor from its notes (333k tokens).
- `cgpt/order31/` is checked and recorded (FINDINGS 112, 113). `cgpt/certified-gaps/` is new (exact methods: 73, 76, 81, 94 stages at orders 24, 25, 26, 28; 29, 30 to come); ChatGPT is still writing there. Check it when it has a README or the user says it is finished; then the exact counts in README, plots and `stage_bounds.md` change.

## Results: where they are
README (tables with the best counts), `stage_bounds.md`, `FINDINGS.md` (items 61 to 114 are from 2026-12-08). Best counts now: explicit, orders 12 to 31: 19, 22, 25, 28, 31, 37, 40, 44, 48, 53, 57, 62, 66, 72, 78, 85, 91, 97, 103, 113 (orders 12 to 15 proved, the others numerical); DIRK, orders 14 to 20: 20, 23, 26, 29, 32, 36, 40 (orders 14 to 17 proved).
**Procedure for a new numerical method:** `python3 realization/checks/tools/forest_random.py FILE STAGES ORDER SEED 110` and `realization/checks/tools/series_test_own.py FILE STAGES ORDER`; both must hold through the order and fail at the next. Then FINDINGS, README (table and list of locations), `stage_bounds.md`, rerun `python3 figures/stage_bounds.py` and `python3 figures/stage_bounds_large.py` (they read the README table; exact counts for orders 16 to 31 are typed in the script), commit, push. Commit notes and programs when the agent has finished (its NOTES.md lists the files).
**Permissions given by the user on 2026-12-08:** `N1.py` (order-14 agent), `typeA.py` (order-14 agent) and the precision test `k1.jl` (order-17 agent), all on the workstation only. Also `bb5.py` with the edits of `st7.py` and `aux7.py`, the copy to the workstation and the two jobs (order-14 agent, part 7): one job per core, assigned cores only. Any other refused command: nobody repeats it in another form; ask the user.

## Not committed
- Unchecked: `one_more/order14/` (contains errors), `one_more/order14_proof/`, `order14_proof2/` to `order14_proof6/`, `one_more/order17/` (no method yet), `one_more/order14_enum/`, `one_more/order14_nonlinear/` (first attempt, no method).
- Scratch: every `tmp/` and `__pycache__/` in `realization/`, `realization/cat10_search/`, `realization/one_more/lin19.npz`, `nonneg/order6b/cert_II*.txt` (regenerated by `run_II.sh`).
- Postponed by the user, do not offer again: maximizing gamma at order 5 (`FUTURE_TASKS.md`, 8c); exact values above 30 stages (8b).

## Earlier results and tools
FINDINGS 46 to 76, `stage_bounds.md`, `realization/PLAN.md`. Suggested but not started: Lean proofs of Sections 10 and 11 of `short_proofs.tex`; a sentence in its Section 1 that announces Section 12.
Programs for testing a stored method: `checks/one_more_order12_nonlinear/supervisor_alltrees.py FILE STAGES ORDER` (explicit, all rooted trees), `checks/dirk_order15/supervisor_alltrees_dirk.py` (DIRK), `checks/moderate_dirk/series_test.py` (power series). `checks/tools/series_test_own.py FILE STAGES ORDER` (power series, explicit and DIRK, any size, seconds); `checks/tools/forest_spans_field.py EXACT.json.gz ORDER+1 SEED STAGES` (all rooted trees of ChatGPT's exact tableaux modulo two random primes). ChatGPT's exact checks are rerun in a scratch copy of `cgpt/`, because `construct.py` overwrites its output. Agent ids and `agent_context.py` are in the session's scratchpad.
Workstation folders of finished agents can be deleted: `rk_o14proof2`, `rk_o14_nl`, `order13_nl`, `rk_sup_o12`, `rk_o12_nl`, `rk_check_one_more12`, `rk_cert15`, `nonneg_order6`, `nonneg_order6b`, `rk_dirk_order14`, `rk_moderate_dirk2`.
