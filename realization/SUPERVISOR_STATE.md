# Supervisor state (read first after a context reset)

Updated 2026-12-08, about 03:20.

## Standing instructions from the user
- Agents at most Opus/high. Laptop: at most 25% for the whole team. Workstation: 16 cores, 48-63.
- **Numerical searches are fine when a success would improve on the best known result** (user, 2026-12-08). Do not search where the result would be worse than something Zhang already claims. This replaces the supervisor's earlier, too strict rule "no blind numerical searches".
- **Stop all work if weekly usage reaches 40%** (18% now; check with the usage tool before starting agents and when one finishes).
- Check every new result at least twice before committing; commit locally, never push; no private information in files.
- **Do not spend time checking results that are worse than known ones (D. K. Zhang's tables); improve them instead.**
- `writeup/proof/short_proofs.tex` is the user's working document and is never committed by us. Sections 1 to 9 are theirs. Sections 10 (growth), 11 (superlinear), 12 (methods with few stages) are ours. Edit it only when asked; re-read it first, replace exact strings only, then confirm that nothing else changed, and remind the user to reload.
- **Tell the user when this session's context reaches 400k tokens, and again at each further multiple of 100k** (500k, 600k, ...). Read it with the usage tool (`context`, session "self") at least once per turn.
- **If an agent's context gets very high, tell the user and consider replacing it.** Supervisor's threshold: 400k tokens. Read the sizes from the `usage` fields in the agents' transcripts (`agent_context.py` in the scratchpad). To replace an agent: have it write its results, failed approaches and next steps in its notes file, stop it, and start a new agent from those notes. Sizes on 2026-12-08 at 02:23: 133k to 314k, largest for `checks/dirk_lower/`.
- The laptop shell is zsh with `noclobber`: see the section in the project's `CLAUDE.md`, and mention it in every agent brief.
- Every final message starts with "# Answer". Plain language, they/them for people whose pronouns are not known, say directly when something said earlier was wrong.

## Done (FINDINGS.md items 46 to 57, `stage_bounds.md`, all committed)
Explicit: lower bounds 5q-11, 5q-8; growth p^{3/2}; better bounds from p = 32; linear methods with (2/3)p^{3/2}; nonlinear methods with (2/3)p^{3/2} + 3p + O(sqrt p) (`nonlinear/PROOF.md`); exact methods of orders 8, 10 to 14 with 11, 16, 19, 22, 26, 29 stages. Moenius's preprint checked; priority for the p^{3/2} theorem is theirs (published 2026-12-06). SDIRK: at most p^2/8 + 15p/8 stages; the lower bound p(p+2)/8 is Zhang's.

## Agents running, and what to do with their results
1. `checks/dirk_lower/`: check of `dirk/lower/NOTES.md` (DIRK lower bounds 5q-15 and 5q-12 from p = 12 on: 15, 18, 20, 23, 25, 28, 30, 33, 35 at p = 12..20; better than Zhang's from p = 14 on). If it passes: FINDINGS, `stage_bounds.md`, PLAN, commit `dirk/lower/` and the check.
2. `nonneg/structure/`: explicit methods with A, b >= 0: forced structure, lower bounds, and the positivity step-size coefficient gamma of Fekete, Ketcheson and Loczi (2018). The supervisor's argument (lead 8 in `nonneg/LEADS.md`): gamma > 0 implies p <= 5; open at p = 5. Needs an independent check.
3. `nonneg/construct/`: constructions with A, b >= 0; s_+(5) <= 7 is known.
4. `moderate/explicit/`: try to beat Zhang's explicit counts 20, 23, 26, 31, 34, 38, 42, 46, 51 at p = 12..20.
5. `moderate/dirk/`: try to beat Zhang's DIRK counts 15, 18, 21, 24, 27, 30, 34, 38, 42 at p = 12..20 and his SDIRK counts.
6. `one_more/order12/`: order 12 with 19 stages (no spare dimension): construct or exclude; why the 18-stage proof fails.
7. `one_more/pattern/`: how known minimal methods at orders 8 to 11 use the extra stage; a recipe; then 22 stages at order 13 and 24 at order 14.
For each: read the notes, verify the key steps, then an independent check if the result is new or better than known ones, then record and commit, then report to the user.

## Small open points
- Scratch folders not to be committed: every `tmp/` and `__pycache__/` in `realization/`, and `realization/cat10_search/`. The user may delete them.
- The user could add a sentence in Section 1 of `short_proofs.tex` that announces Section 12.
- Suggested but not started: Lean proofs of Sections 10 and 11.
