# Supervisor state (read first after a context reset)

Updated 2026-12-08, 01:30. **Stop all work if weekly usage reaches 40%** (16% at the start of the DIRK work; check with the usage tool before starting agents and whenever one finishes).

- Rules: `TEAM_RULES.md`; commits by the supervisor only, only checked results (checked at least twice), never `writeup/proof/short_proofs.tex` (it contains the user's own edits) unless they ask, never push, no private information. Agents at most Opus/high.
- Explicit methods: results and files are in FINDINGS.md, items 46 to 55, and `stage_bounds.md`.
- `short_proofs.tex`: Sections 10 (growth), 11 (superlinear) and 12 (methods with few stages) are the supervisor's; Sections 1 to 9 are the user's. Section 12 was inserted on 2026-12-08 01:14 at the user's request; its text is being checked (`checks/short_proofs_upper/`).
- Open on the explicit side: `nonlinear/build/` (tables of optimized nonlinear methods, agent finishing), then an independent check of its Sections 4 to 6 and of `methods/`, then commit. Zhang's explicit methods up to order 20 have fewer stages than ours; say so in all tables.
- 2026-12-08 01:45: the user is back (the 40% usage limit still holds). DIRK lower bounds written (`dirk/lower/NOTES.md`), being checked in `checks/dirk_lower/`.
- Current task: DIRK methods, `dirk/LEADS.md` (questions, Zhang's results, leads). Agents: `dirk/lower/`, `dirk/upper/`. Then independent checks in `checks/dirk_*`, then FINDINGS, `stage_bounds.md`, PLAN, commit. Then a report to the user when they are back.

- 2026-12-08 02:20: DIRK constructions written (`dirk/upper/NOTES.md`), being checked in `checks/dirk_upper/`. DIRK lower bounds being checked in `checks/dirk_lower/`. After both: FINDINGS, `stage_bounds.md`, PLAN, commit, report.
- 2026-12-08 02:20: new task from the user: explicit methods with all coefficients nonnegative (structure, minimal stages at each order): `nonneg/LEADS.md`; agents in `nonneg/structure/` and `nonneg/construct/`; then independent checks.
- The remark on (2/3)p^{3/2} + 3p was added to Section 12 of `short_proofs.tex` on 2026-12-08 at the user's request.
