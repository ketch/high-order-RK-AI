# Methods for linear problems y' = M(t)y

Folder created 2026-12-09 (user's request) to collect work on the order conditions for linear time-dependent
problems: b w 1 = (exact value) for all words w in A and C = diag(c) of length <= p-1. These are the conditions of
the caterpillar trees. New work on linear problems goes here; earlier results stay where they are.

**Results so far** (all in `../../FINDINGS.md`; most lower bounds there hold already for linear problems):
| item | result |
|---|---|
| 52, 53 | Explicit methods for linear problems with about (2/3) p^{3/2} stages |
| 63 | Order 12 needs exactly 19 stages |
| 60 | Order 13 needs exactly 22 stages; order 14 needs 24 or 25 |
| 49, 151, 153, 160, 161, 163, 164, 166 | Lower bounds for explicit methods, proved for linear problems (so also for all problems) |
| 65, 76 | DIRK: order 14 needs exactly 20 stages; order 16 with 25 stages (numerical) |
| 157, 165 | DIRK lower bounds, proved for linear problems |
| 167 | DIRK order 17: 28-stage tableaux for linear problems (numerical) |
| 168 | Connections: linear problems as a quotient of the Butcher group, realization theory |

**Open:** order 14 with 24 stages (ChatGPT, `../../cgpt/order14-24/`, partial); order 15 with 27 stages (agent
finished 2026-12-09, `../one_more/order15_27c/`; corrected 2026-12-11, the line said "agent running": a 27-stage tableau exists modulo 31 but none of 32 lifts modulo 31^2, unchecked; next a decision between an exclusion proof and a search, `../../FUTURE_TASKS.md`, High).

**Update 2026-12-11:** order 14 with 24 stages is also worked on in `../one_more/order14_24_branches/` and `../one_more/order14_24_finish/`; next a fourth ChatGPT round (`../prompts/chatgpt_2026-12-11_order14_24_round4.md`; `../../FUTURE_TASKS.md`, High). Later items on lower bounds: FINDINGS 150 (order 16 with 29 stages: one of two main types excluded, already for linear problems) and 173 (bounds raised at 44 orders from order 48 on).
