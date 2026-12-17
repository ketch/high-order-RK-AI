# Brief: fewer stages for DIRK methods at orders 18-20

Date: 2026-12-18. Assigned by the realization supervisor (user's request: find methods with fewer stages).

First read `realization/prompts/agent_common_rules_2026-12-11.md` and follow it. Then read
`realization/strategy_review/REVIEW.md` (T7, T8, Section 5) and `NEW_APPROACHES.md`.

## Situation

DIRK = A lower triangular, any diagonal (`stage_bounds.md`, section "Diagonally implicit methods"). Lower bounds / best
methods: order 18: 30 / 32 (FINDINGS 94, `realization/dirk/order18/`, `order18b/`), order 19: 33 / 36 (FINDINGS 104,
`realization/dirk/order20/`), order 20: 35 / 39 (FINDINGS 125, `order20c/`), all numerical. The T7 constructions
("one stage beyond nonexistence") reached the DIRK minimum at orders 14, 15 and gave 26, 29 at 16, 17. Earlier work
at the edge: `realization/dirk/order17_28/` (28 stages at order 17: linear tableaux exist, all trees open, counts
negative for the known structures), `realization/dirk/order18_30/` (30 stages at order 18: not excluded, end structures
described). `realization/explicit18_38/NOTES.md` notes that the DIRK structure has about +4 parameters where the
explicit analog has -2: DIRK methods have more room.

## Goal

A DIRK method of order 18 with 31 stages (or of order 19 with 35, or order 20 with 38), all rooted-tree conditions,
residuals at rounding level in high precision (at least 60 digits), order exactly p. Steps: (1) the structure of the
32-stage order-18 methods (profiles d_k, dh_k, implicit stages) and of the order-17 constructions; (2) a design with
one stage fewer, with the parameter count by numerical rank of the Jacobian (not by hand); (3) solve with the fast
tools (CLAUDE.md "Fast evaluation"; reduce to few equations as in T7), with a **positive control** first (rebuild a
known 32-stage order-18 method with the same code). If every design you find has a negative count, stop and record it.

## Rules

* Folder: `realization/dirk/order18_31/` (NOTES.md with labels). Workstation folder `~/rk_dirk18_31/`.
  The cores the supervisor assigned, one single-threaded process per core, memory cap 32 GB in total
  (`systemd-run --user --scope -p MemoryMax=32G -p MemorySwapMax=0`), `nohup setsid`, PID file, stop only by PID.
* A new method: tell the supervisor at once (SendMessage to "main") with its path and residuals.
* Do not stage or commit anything.
* Deadline: run `date` now and then. By 03:30 (+03 local time) stop all jobs, write the notes, report in under 300 words.
