# Supervisor state (read first after a context reset)

Updated 2026-12-08, 14:40. FINDINGS go up to 136; the next number is 137.

## Agents running
| Task | Directory | Notes |
|---|---|---|
| Linear order 14 with 24 stages: nonexistence proof, part 10 | `one_more/order14_proof10/` (new agent) | Cores 0-7, 32-39, 54-59. Follows `order14_proof9/` (not committed; Section 0 lists all cases). Type A nearly settled except with II beta F2; B-B: II beta - II beta and degenerate strata open. **Refused command** (`order14_proof9/NOTES.md`, Section 9a: `el4.py`, extension of `gfix.py`, `qG2.txt`): the user was asked at 14:40; the agent may not do it before I tell it that they allowed it. If proved: independent check of all computations. |
| (finished) Check of the closed system of this proof (parts 5 and 6): correct after small repairs | `checks/order14_lower_closed/` | Not committed, as the proof is not complete. |
| (finished 2026-12-08, 14:43) Order 16 with 30 stages (now 31; lower bound 29): the special (9,11) ends are accidents of a few primes, no solution over Q for both kinds that occur; no method, nonexistence not proved | `one_more/order16_30b/` | Not committed (unchecked, no result). Not continued. Open: ends without an end column; check the family in `order16_30/NOTES.md`, Section 6, before using it. Cores 0-7 went to the order-14 proof. |
| DIRK order 22 with 47 stages (lower bound 40; order 21 with 43 is found, FINDINGS 135) | `dirk/order22b/` (new agent) | Cores 40-47, 61, 62. Follows `dirk/order22/` (pushed: 47-stage tableau of order 22 for linear problems and order 20 for all trees, checked with `checks/tools/linear_series.py`; five tree equations left). |
| (finished) Explicit order 20 with 47 stages (FINDINGS 127); one stage fewer at orders 18, 19, 21, 22: counts negative or not realistic, not searched | `moderate/explicit20b/` (pushed) | Cores 12-23, 51, 52, 60 are free. |
| Explicit order 23 with 60 is found (FINDINGS 136); orders 28 to 32 with 88, 94, 100, 107, 114 by count, or 95, 101, 108 at orders 29 to 31 (now 89, 96, 102, 109, none) | `moderate/explicit9/` (new agent) | Cores 8-31, 48-53, 60, 63. Follows `moderate/explicit8/` (pushed), takes over its 20 pipelines in `rk_explicit8`. |
| A dozen proposed graphics of the structure of high-order methods (user's request, 2026-12-08) | `figures/structure/` | Laptop only, small jobs. Show the drafts to the user; commit only what they choose. |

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
- `cgpt/rk-research-techniques.md` (read, not committed; links to the untracked `writeup/proof/short_proofs_revised.tex`): the only idea not in use, continuation between first parts with the reduced systems, was sent to the agent of `moderate/explicit9/`.
- `cgpt/order31/` and `cgpt/exact-stage-gaps/` are checked and recorded (FINDINGS 112, 113, 122, 123).

## Results: where they are
README (tables with the best counts), `stage_bounds.md`, `FINDINGS.md` (items 61 to 136 are from 2026-12-08). Best counts now: explicit, orders 12 to 31: 19, 22, 25, 28, 31, 35, 40, 44, 47, 52, 56, 60, 65, 71, 76, 83, 89, 96, 102, 109 (orders 12 to 15, 18, 19 proved, the others numerical; exact at orders 20 to 31: 49, 56, 60, 68, 73, 76, 81, 88, 94, 100, 106, 116); DIRK, orders 14 to 21: 20, 23, 26, 29, 32, 36, 39, 43 (orders 14 to 17 proved).
**Procedure for a new numerical method:** `python3 realization/checks/tools/forest_random.py FILE STAGES ORDER SEED 110` and `realization/checks/tools/series_test_own.py FILE STAGES ORDER`; both must hold through the order and fail at the next. Use both: a degenerate tableau with entries of size 1e156 passed `forest_random.py` (and "held" at the next order too), while `series_test_own.py` rejected it. Then FINDINGS, README (table and list of locations), `stage_bounds.md`, rerun `python3 figures/stage_bounds.py` and `python3 figures/stage_bounds_large.py` (they read the two README tables for explicit methods, best and exact), commit, push. Commit notes and programs when the agent has finished (its NOTES.md lists the files).
**Permissions given by the user on 2026-12-08:** `N1.py` (order-14 agent), `typeA.py` (order-14 agent) and the precision test `k1.jl` (order-17 agent), all on the workstation only. Also `bb5.py` with the edits of `st7.py` and `aux7.py`, the copy to the workstation and the two jobs (order-14 agent, part 7): one job per core, assigned cores only. On 2026-12-08, 14:15, "Yes, allow all three": `amin.py` with three jobs (order 14, part 9); `red7.jl`, `rs7.jl`, copy and search (order 23 with 60); four runs of `halves8` (order 16); all on the workstation. Any other refused command: nobody repeats it in another form; ask the user.

## Not committed
- Unchecked: `one_more/order14/` (contains errors), `one_more/order14_proof/`, `order14_proof2/` to `order14_proof6/`, `one_more/order17/` (no method yet), `one_more/order14_enum/`, `one_more/order14_nonlinear/` (first attempt, no method).
- Scratch: every `tmp/` and `__pycache__/` in `realization/`, `realization/cat10_search/`, `realization/one_more/lin19.npz`, `nonneg/order6b/cert_II*.txt` (regenerated by `run_II.sh`).
- Postponed by the user, do not offer again: maximizing gamma at order 5 (`FUTURE_TASKS.md`, 8c); exact values above 30 stages (8b).

## Earlier results and tools
FINDINGS 46 to 76, `stage_bounds.md`, `realization/PLAN.md`. Suggested but not started: Lean proofs of Sections 10 and 11 of `short_proofs.tex`; a sentence in its Section 1 that announces Section 12.
Programs for testing a stored method: `checks/one_more_order12_nonlinear/supervisor_alltrees.py FILE STAGES ORDER` (explicit, all rooted trees), `checks/dirk_order15/supervisor_alltrees_dirk.py` (DIRK), `checks/moderate_dirk/series_test.py` (power series). `checks/tools/series_test_own.py FILE STAGES ORDER` (power series, explicit and DIRK, any size, seconds); `checks/tools/forest_spans_field.py EXACT.json.gz ORDER+1 SEED STAGES` (all rooted trees of ChatGPT's exact tableaux modulo two random primes). ChatGPT's exact checks are rerun in a scratch copy of `cgpt/`, because `construct.py` overwrites its output. Agent ids and `agent_context.py` are in the session's scratchpad.
Workstation folders of finished agents can be deleted: `rk_o14proof2`, `rk_o14_nl`, `order13_nl`, `rk_sup_o12`, `rk_o12_nl`, `rk_check_one_more12`, `rk_cert15`, `nonneg_order6`, `nonneg_order6b`, `rk_dirk_order14`, `rk_moderate_dirk2`.
