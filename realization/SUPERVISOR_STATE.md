# Supervisor state (read first after a context reset)

Updated 2026-12-08, about 03:50.

## Standing instructions from the user
- Agents at most Opus/high. Laptop: at most 25% for the whole team. Workstation: 16 cores, 48-63.
- **Numerical searches are fine when a success would improve on the best known result** (user, 2026-12-08). Do not search where the result would be worse than something Zhang already claims. This replaces the supervisor's earlier, too strict rule "no blind numerical searches".
- **For methods with numerical coefficients and more than 30 stages, do not look for exact values or existence proofs for now** (user, 2026-12-08; `FUTURE_TASKS.md`, item 8b). High precision and two separate numerical tests are enough; label them numerical.
- **OVERNIGHT (user, 2026-12-08, 04:25), until the user says that they are back:** do not notify the user (no push notifications, no questions). Stop all work, agents and workstation jobs included, when weekly usage reaches **30%**, or no promising leads are left, or the supervisor's context exceeds **800k** tokens. Keep a summary for their return in the section "For the user's return" below. The notices at 400k, 500k, ... tokens go into that section.
- **Stop all work if weekly usage reaches 40%** (21% on 2026-12-08 at 03:20; check with the usage tool before starting agents and when one finishes).
- Check every new result at least twice before committing; commit locally, never push; no private information in files.
- **Do not spend time checking results that are worse than known ones (D. K. Zhang's tables); improve them instead.**
- `writeup/proof/short_proofs.tex` is the user's working document and is never committed by us. Sections 1 to 9 are theirs. Sections 10 (growth), 11 (superlinear), 12 (methods with few stages) are ours. Edit it only when asked; re-read it first, replace exact strings only, then confirm that nothing else changed, and remind the user to reload.
- **Tell the user when this session's context reaches 400k tokens, and again at each further multiple of 100k** (500k, 600k, ...). Read it with the usage tool (`context`, session "self") at least once per turn.
- **If an agent's context gets very high, tell the user and consider replacing it.** Supervisor's threshold: 400k tokens. Read the sizes from the `usage` fields in the agents' transcripts (`agent_context.py` in the scratchpad). To replace an agent: have it write its results, failed approaches and next steps in its notes file, stop it, and start a new agent from those notes.
- The laptop shell is zsh with `noclobber`: see the section in the project's `CLAUDE.md`, and mention it in every agent brief.
- Every final message starts with "# Answer". Plain language, they/them for people whose pronouns are not known, say directly when something said earlier was wrong.

## Done (FINDINGS.md items 46 to 75, `stage_bounds.md`, `realization/PLAN.md`; all committed, nothing pushed)
- *Explicit:* lower bounds 5q-11, 5q-8 (19, 22, 24, ... at p = 12, 13, 14, ...); growth p^{3/2}; better bounds from p = 32; methods with (2/3)p^{3/2} + 3p + O(sqrt p) stages (`nonlinear/PROOF.md`); exact methods of orders 8, 10 to 14 with 11, 16, 19, 22, 26, 29 stages. Priority for the p^{3/2} theorem is M. Moenius's (preprint of 2026-12-06, checked).
- *Linear problems (FINDINGS 60, 63):* order 12 needs exactly 19 stages, order 13 exactly 22, order 14 needs 24 or 25 (existence certified).
- *DIRK (FINDINGS 57 to 59):* lower bounds 15, 18, 20, 23, 25, 28, 30, 33, 35 at p = 12..20, written up in `writeup/proof/dirk_bounds.tex` (checked, committed; it reads references from `short_proofs.aux`; the user may edit it, so re-read it before any change). Methods of order 19 with 37 stages (Zhang: 38) and order 20 with 41 (Zhang: 42), numerical (FINDINGS 59, 64). SDIRK: at most p^2/8 + 15p/8 stages; the lower bound p(p+2)/8 is Zhang's.
- *Nonnegative explicit methods, A, b >= 0 (FINDINGS 61, 62):* order 5 needs exactly 7 stages; methods with 10, 14, 20, 32 stages at orders 6 to 9; lower bounds 8 at order 6 and 2p-4 for p >= 7; growth p^3 log p, upper bound (2/3)p^3 log p (sharper form from a ChatGPT note). Positivity coefficient gamma > 0 only for p <= 5; a 7-stage method of order 5 has 0.385 < gamma < 0.495. No overlap found with Ruuth and Spiteri 2002, 2004 or arXiv:2611.07981. The user thinks that the citation of [18] in the 2018 paper is a mistake.

## Agents running (five), and what to do with their results
| Task | Directory | Notes |
|---|---|---|
| Existence proof and check: DIRK classical order 15 with 23 stages | `checks/dirk_order15/` | Started 07:40, cores 56-59. **The method exists numerically** (`dirk/order15/`, FINDINGS 75; all 141,083 conditions to 6.0e-103 with the supervisor's program). If it passes: rewrite FINDINGS 75 (minimum 23), PLAN. |
| Existence proof and check: classical order 14 with 25 stages | `checks/order14_nonlinear/` | Started 07:30, cores 52, 53. **The methods exist numerically** (`one_more/order14_nonlinear2/`, FINDINGS 74; all 53,272 conditions to 3.4e-103 with the supervisor's program). If it passes: rewrite FINDINGS 74 and the row for order 14 in `stage_bounds.md` (24 or 25), PLAN. |
| (paused) Linear order 14 with 24 stages: nonexistence proof | `one_more/order14_proof2/` | The agent finished at its context limit; not proved. Open: pairs B-B, part of A-B and A-A, special points (table in its NOTES.md, Section 0). Its jobs still run on cores 54 and 55 (PIDs 2776506, 2784416, then `queue.sh` 2797243, in the workstation folder `rk_o14proof2`); stop them by these PIDs when all work stops. Results have to be entered in Section 0. **A permission check refused a combined command of this agent (copy two data files to the workstation and start the job "type S against each B state"). Not rerun; needs the user's decision before anyone does this computation.** Nothing of `order14/`, `order14_proof/`, `order14_proof2/`, `order14_enum/` is committed (unchecked). |

For each: read the notes, verify the key steps, then an independent check if the result is new or better than known ones, then record and commit, then report to the user. Say it if a command of an agent was refused; never run a refused command for an agent.

**Declined or postponed by the user:** maximizing gamma at order 5 (`FUTURE_TASKS.md`, 8c); exact values above 30 stages (8b). Do not offer them again.

Scratchpad: `agents.txt` (agent ids), `agent_context.py` (context sizes), `cat_own.py FILE STAGES ORDER` (own test of the linear conditions), `series_own.py FILE STAGES ORDER` (same as `checks/moderate_dirk/series_test.py`), `nn_files.py FILES` (signs and all trees).

## Small open points
- Scratch folders not to be committed: every `tmp/` and `__pycache__/` in `realization/`, and `realization/cat10_search/`. The user may delete them.
- The user could add a sentence in Section 1 of `short_proofs.tex` that announces Section 12.
- Suggested but not started: Lean proofs of Sections 10 and 11.
- `cgpt/` is the user's folder (ChatGPT notes) and `literature/` holds papers: do not edit or commit them. When the user says that there are new suggestions, read the newest files in `cgpt/`.
- `realization/one_more/lin19.npz` is a stray scratch file of the order-12 agent; do not commit it.

## For the user's return (since 2026-12-08, 04:25)
- DIRK, linear problems: order 14 needs exactly 20 stages (FINDINGS 65, checked, committed). Nonlinear: open, agent started.
- Explicit methods with 30, 37, 41, 45, 49 stages at orders 15, 17, 18, 19, 20 (Zhang 31, 38, 42, 46, 51), numerical, two separate tests, committed (FINDINGS 66). Order 16 not improved.
- Nonnegative methods of order 6: at least 9 stages (so 9 or 10), checked, committed (FINDINGS 69).
- Linear order 14 with 24 stages: no proof yet, but the possible structures are reduced to a finite list of cases; two agents continue (symbolic, and exhaustive over finite fields).
- **Explicit classical order 12 needs exactly 19 stages** (Zhang 20): methods found, existence proved and independently checked, committed (FINDINGS 67). Best method so far: `one_more/order12_nonlinear/methods/s19_p12_small.txt`, coefficients up to 137.5.
- Explicit order 15 with 30 stages: existence proved and checked, committed (FINDINGS 68). The author's command to empty its scratch folder `moderate/cert15/tmp/` was refused by a permission check; the folder is still there and the user may delete it.
- **DIRK classical order 14 needs exactly 20 stages over the reals** (Zhang 21): methods found, existence proved and independently checked, committed (FINDINGS 70).
- **Explicit classical order 13 needs exactly 22 stages** (Zhang 23): method found, existence proved and checked, committed (FINDINGS 71). Not practical yet (coefficients up to 1.2e5). One command of its author was refused by a permission check (a 100 s search over the complex numbers on the laptop); it was not repeated and the result does not depend on it.
- The supervisor's context passed 400k tokens at 05:15 on 2026-12-08.
- Linear order 14 with 24 stages: an exhaustive enumeration over 24 small prime fields (`one_more/order14_enum/`, unchecked, not committed) finds no systematic solution: strong evidence that 24 stages are impossible, not a proof. The same program finds the known methods at order 12.
  **Refused command:** a permission check refused this agent's run of the enumeration on the laptop (no memory cap, partly no time limit). The agent did not repeat it on the laptop, but ran the same enumeration on the workstation with memory caps, which was the place assigned in its brief. The brief also said not to rerun a refused command in another form, so the user should know and judge.
- **Nonnegative methods of order 6 need exactly 10 stages**: 9 stages excluded, checked, committed (FINDINGS 73).
- Linear order 14 with 24 stages: the nonexistence proof has a new tool and fewer open cases, but is not complete. **Decision needed:** may an agent run the computation "type S against each B state" on the workstation (the command was refused by a permission check)?
- **Practical order-12 methods with 19 stages** (`one_more/order12_opt/methods/`, FINDINGS 72): nodes in [0,1], coefficients up to 43; at equal cost 140 to 13,000 times more accurate than Feagin's 25-stage method on three test problems (constant steps, high precision). Possible next step for the user to decide: an embedded method for step-size control.
- The supervisor's context passed 500k tokens at about 07:00 on 2026-12-08. Weekly usage 28% at that time: no new agents are started except for checks of results of the three running ones (DIRK order 15, explicit order 14 with 25 stages, check of the nonnegative bound).
- Suggested later: better coefficients at order 13 (as at order 12), an embedded method for the order-12 method.
- **Explicit classical order 14 with 25 stages found** (Zhang 26; lower bound 24), coefficients up to 478: numerically certain, committed (FINDINGS 74); existence proof in progress.
- **DIRK classical order 15 with 23 stages found** (Zhang 24; equal to the lower bound): numerically certain, committed (FINDINGS 75); existence proof in progress.
  **Refused command:** a permission check refused a command of this agent (four random-start searches, one of them on a core that was not assigned to it, and a diagnostic). Nothing of it ran and the searches were not relaunched, but the agent went on with new programs on its assigned cores, one of which prints much of what the diagnostic would have shown. The user should know and judge.
