# Supervisor state (read first after a context reset)

Updated 2026-12-08, about 02:55.

## Standing instructions from the user
- Agents at most Opus/high. Laptop: at most 25% for the whole team. Workstation: 16 cores, 48-63.
- **Numerical searches are fine when a success would improve on the best known result** (user, 2026-12-08). Do not search where the result would be worse than something Zhang already claims. This replaces the supervisor's earlier, too strict rule "no blind numerical searches".
- **For methods with numerical coefficients and more than 30 stages, do not look for exact values or existence proofs for now** (user, 2026-12-08; `FUTURE_TASKS.md`, item 8b). High precision and two separate numerical tests are enough; label them numerical.
- **Stop all work if weekly usage reaches 40%** (20% on 2026-12-08 at 02:55; check with the usage tool before starting agents and when one finishes).
- Check every new result at least twice before committing; commit locally, never push; no private information in files.
- **Do not spend time checking results that are worse than known ones (D. K. Zhang's tables); improve them instead.**
- `writeup/proof/short_proofs.tex` is the user's working document and is never committed by us. Sections 1 to 9 are theirs. Sections 10 (growth), 11 (superlinear), 12 (methods with few stages) are ours. Edit it only when asked; re-read it first, replace exact strings only, then confirm that nothing else changed, and remind the user to reload.
- **Tell the user when this session's context reaches 400k tokens, and again at each further multiple of 100k** (500k, 600k, ...). Read it with the usage tool (`context`, session "self") at least once per turn.
- **If an agent's context gets very high, tell the user and consider replacing it.** Supervisor's threshold: 400k tokens. Read the sizes from the `usage` fields in the agents' transcripts (`agent_context.py` in the scratchpad). To replace an agent: have it write its results, failed approaches and next steps in its notes file, stop it, and start a new agent from those notes. Sizes on 2026-12-08 at 02:23: 133k to 314k, largest for `checks/dirk_lower/`.
- The laptop shell is zsh with `noclobber`: see the section in the project's `CLAUDE.md`, and mention it in every agent brief.
- Every final message starts with "# Answer". Plain language, they/them for people whose pronouns are not known, say directly when something said earlier was wrong.

## Done (FINDINGS.md items 46 to 62, `stage_bounds.md`, all committed)
Explicit: lower bounds 5q-11, 5q-8; growth p^{3/2}; better bounds from p = 32; linear methods with (2/3)p^{3/2}; nonlinear methods with (2/3)p^{3/2} + 3p + O(sqrt p) (`nonlinear/PROOF.md`); exact methods of orders 8, 10 to 14 with 11, 16, 19, 22, 26, 29 stages. Moenius's preprint checked; priority for the p^{3/2} theorem is theirs (published 2026-12-06). SDIRK: at most p^2/8 + 15p/8 stages; the lower bound p(p+2)/8 is Zhang's.

## Agents running, and what to do with their results
1. Done and committed (FINDINGS 58): DIRK lower bounds and their check.
2. Done and committed (FINDINGS 61): `nonneg/structure/` and its check. Compared with Ruuth and Spiteri 2002 and 2004 (both in `literature/`): no overlap. The preprint arXiv:2611.07981 on nonnegative coefficients has no overlap either (SSP coefficient at most 2s, algebraic stability).
3. Done and committed (FINDINGS 62): `nonneg/construct/` and its check. Running: `nonneg/order6/` (exclude 8 and 9 stages at order 6). Maximizing gamma at order 5: the user said not now (`FUTURE_TASKS.md`, item 8c); do not offer it again.
4. `moderate/explicit/` finished, not committed: no method built. Double-precision solutions of reduced equations that would give 30 stages at order 15 and 37, 41, 45, 50 at orders 17 to 20 (Zhang: 31, 38, 42, 46, 51). The command that would have built and tested the order-15 method was refused by a permission check. The user approved a fresh agent on the workstation, starting with order 17 (2026-12-08). It works in `moderate/explicit2/`: order 17 with 37 stages, then 18 to 20, then 15. Test every stored method with separate code before reporting it.
5. `moderate/dirk/` finished: a DIRK method of order 19 with 37 stages (Zhang: 38), numerical; the supervisor confirmed it with a separate series test (defects at most 3e-45). Committed as numerical (FINDINGS 59); no certification for now (see the instructions above). A fresh agent continues in `moderate/dirk2/`: order 20 with 41 stages, then other orders and SDIRK.
6. `one_more/order12/` finished; check running in `checks/one_more_order12/`. Claim: for linear problems 19 stages suffice at order 12 (= lower bound). The supervisor tested the tableau with separate code (relative errors below 1e-55). Nonlinear order 12 with 19 stages: open.
7. Done and committed (FINDINGS 60): linear problems, order 13 with exactly 22 stages, order 14 with 25 (`one_more/pattern/`, `checks/one_more_pattern/`). Open: nonlinear problems. 24 stages at order 14: a new agent works in `one_more/order14/` with the one-sided conditions from `cgpt/new-results-dec08.md` (see `one_more/LEADS.md`). Next, after the check of order 12: nonlinear order 12 with 19 stages, using the sign condition in `one_more/LEADS.md`.
8. Done: `writeup/proof/dirk_bounds.tex`, the LaTeX note on the DIRK lower bounds, checked in `checks/dirk_note/`, corrected and committed. It reads references from `short_proofs.aux`. From now on the user may edit it: re-read it before any change.
For each: read the notes, verify the key steps, then an independent check if the result is new or better than known ones, then record and commit, then report to the user.

## Small open points
- Scratch folders not to be committed: every `tmp/` and `__pycache__/` in `realization/`, and `realization/cat10_search/`. The user may delete them.
- The user could add a sentence in Section 1 of `short_proofs.tex` that announces Section 12.
- Suggested but not started: Lean proofs of Sections 10 and 11.
