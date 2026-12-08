# Supervisor state (read first after a context reset)

Updated 2026-12-08, about 03:50.

## Standing instructions from the user
- Agents at most Opus/high. Laptop: at most 25% for the whole team. Workstation: 16 cores, 48-63.
- **Numerical searches are fine when a success would improve on the best known result** (user, 2026-12-08). Do not search where the result would be worse than something Zhang already claims. This replaces the supervisor's earlier, too strict rule "no blind numerical searches".
- **For methods with numerical coefficients and more than 30 stages, do not look for exact values or existence proofs for now** (user, 2026-12-08; `FUTURE_TASKS.md`, item 8b). High precision and two separate numerical tests are enough; label them numerical.
- **Stop all work if weekly usage reaches 40%** (21% on 2026-12-08 at 03:20; check with the usage tool before starting agents and when one finishes).
- Check every new result at least twice before committing; commit locally, never push; no private information in files.
- **Do not spend time checking results that are worse than known ones (D. K. Zhang's tables); improve them instead.**
- `writeup/proof/short_proofs.tex` is the user's working document and is never committed by us. Sections 1 to 9 are theirs. Sections 10 (growth), 11 (superlinear), 12 (methods with few stages) are ours. Edit it only when asked; re-read it first, replace exact strings only, then confirm that nothing else changed, and remind the user to reload.
- **Tell the user when this session's context reaches 400k tokens, and again at each further multiple of 100k** (500k, 600k, ...). Read it with the usage tool (`context`, session "self") at least once per turn.
- **If an agent's context gets very high, tell the user and consider replacing it.** Supervisor's threshold: 400k tokens. Read the sizes from the `usage` fields in the agents' transcripts (`agent_context.py` in the scratchpad). To replace an agent: have it write its results, failed approaches and next steps in its notes file, stop it, and start a new agent from those notes.
- The laptop shell is zsh with `noclobber`: see the section in the project's `CLAUDE.md`, and mention it in every agent brief.
- Every final message starts with "# Answer". Plain language, they/them for people whose pronouns are not known, say directly when something said earlier was wrong.

## Done (FINDINGS.md items 46 to 62, `stage_bounds.md`, `realization/PLAN.md`; all committed, nothing pushed)
- *Explicit:* lower bounds 5q-11, 5q-8 (19, 22, 24, ... at p = 12, 13, 14, ...); growth p^{3/2}; better bounds from p = 32; methods with (2/3)p^{3/2} + 3p + O(sqrt p) stages (`nonlinear/PROOF.md`); exact methods of orders 8, 10 to 14 with 11, 16, 19, 22, 26, 29 stages. Priority for the p^{3/2} theorem is M. Moenius's (preprint of 2026-12-06, checked).
- *Linear problems (FINDINGS 60):* order 13 needs exactly 22 stages, order 14 needs 24 or 25 (existence certified).
- *DIRK (FINDINGS 57 to 59):* lower bounds 15, 18, 20, 23, 25, 28, 30, 33, 35 at p = 12..20, written up in `writeup/proof/dirk_bounds.tex` (checked, committed; it reads references from `short_proofs.aux`; the user may edit it, so re-read it before any change). A method of order 19 with 37 stages (Zhang: 38), numerical. SDIRK: at most p^2/8 + 15p/8 stages; the lower bound p(p+2)/8 is Zhang's.
- *Nonnegative explicit methods, A, b >= 0 (FINDINGS 61, 62):* order 5 needs exactly 7 stages; methods with 10, 14, 20, 32 stages at orders 6 to 9; lower bounds 8 at order 6 and 2p-4 for p >= 7; growth p^3 log p, upper bound (2/3)p^3 log p (sharper form from a ChatGPT note). Positivity coefficient gamma > 0 only for p <= 5; a 7-stage method of order 5 has 0.385 < gamma < 0.495. No overlap found with Ruuth and Spiteri 2002, 2004 or arXiv:2611.07981. The user thinks that the citation of [18] in the 2018 paper is a mistake.

## Agents running (six), and what to do with their results
| Task | Directory | Notes |
|---|---|---|
| Check: linear order 12 with 19 stages (= lower bound) | `checks/one_more_order12/` | Checks `one_more/order12/` (finished, not committed). The supervisor tested the tableau with separate code (relative errors below 1e-55). If it passes: FINDINGS 63, `stage_bounds.md`, PLAN, commit both. **Theorem confirmed** (`CHECK.md`); only the result of a supplementary nonlinear search is still to be filled in. |
| Explicit: order 17 with 37 stages, then 18 to 20 (41, 45, 50), then 15 (30) | `moderate/explicit2/` | Zhang: 38, 42, 46, 51, 31. Approved by the user after a permission check had refused an earlier build command. `moderate/explicit/` has the candidates and the recipe (not committed; commit it together with the first success, or as unverified notes if the user wants). **Found: 37, 41, 45, 50 stages at orders 17 to 20** (`methods/`); all pass the supervisor's series test; all-trees test done through order 19, running for order 20. Now working on order 15. Test every method from its file with `checks/moderate_dirk/series_test.py` before reporting it. |
| Nonlinear order 12 with 19 stages: exclude or construct | `one_more/order12_nonlinear/` | Started 03:45, cores 52-53. Zhang: 20. Uses the Proposition in Section 5 of `checks/one_more_order12/CHECK.md`. |
| DIRK: order 20 with 41 stages, then p = 14 to 18, SDIRK at 19, 20 | `moderate/dirk2/` | Zhang: 42 at order 20. **Found** (`methods/order20_41.txt`), also order 19 with 37 stages and small coefficients; both pass the supervisor's series test. Context 383k tokens: told to finish its notes and stop. A new agent may continue with Section 4 of its notes. |
| Nonnegative: exclude 8 and 9 stages at order 6 | `nonneg/order6/` | 10 stages are known; conjecture: 10 is the minimum. |
| Linear order 14 with 24 stages | `one_more/order14/` | Uses the one-sided conditions from `cgpt/new-results-dec08.md`. The supervisor checked that U_7 = U_6 + JU_6 + tU_6 in examples, which makes the second orthogonality condition redundant. Also given `cgpt/recursive-stage-cuts.md` (middle-block identity, cut 11+2+11), whose arguments the supervisor read and found correct. |

For each: read the notes, verify the key steps, then an independent check if the result is new or better than known ones, then record and commit, then report to the user. Say it if a command of an agent was refused; never run a refused command for an agent.

**Declined or postponed by the user:** maximizing gamma at order 5 (`FUTURE_TASKS.md`, 8c); exact values above 30 stages (8b). Do not offer them again.

Scratchpad: `agents.txt` (agent ids), `agent_context.py` (context sizes), `cat_own.py FILE STAGES ORDER` (own test of the linear conditions), `series_own.py FILE STAGES ORDER` (same as `checks/moderate_dirk/series_test.py`), `nn_files.py FILES` (signs and all trees).

## Small open points
- Scratch folders not to be committed: every `tmp/` and `__pycache__/` in `realization/`, and `realization/cat10_search/`. The user may delete them.
- The user could add a sentence in Section 1 of `short_proofs.tex` that announces Section 12.
- Suggested but not started: Lean proofs of Sections 10 and 11.
- `cgpt/` is the user's folder (ChatGPT notes) and `literature/` holds papers: do not edit or commit them. When the user says that there are new suggestions, read the newest files in `cgpt/`.
- `realization/one_more/lin19.npz` is a stray scratch file of the order-12 agent; do not commit it.
