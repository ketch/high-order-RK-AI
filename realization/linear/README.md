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
| 150, 173, 205 | Later lower-bound results from the same conditions: order 16 with 29 stages, one of two main types excluded; bounds raised from order 46 on |
| 208, 213, 215 | Order 14 with 24 stages: parts of ChatGPT's case split excluded |
| 65, 76 | DIRK: order 14 needs exactly 20 stages; order 16 with 25 stages (numerical) |
| 157, 165 | DIRK lower bounds, proved for linear problems |
| 167 | DIRK order 17: 28-stage tableaux for linear problems (numerical) |
| 168 | Connections: linear problems as a quotient of the Butcher group, realization theory |

**Open:** order 14 with 24 stages. Of ChatGPT's case split (`../../cgpt/order14-24/`), branch 1 is excluded over Q (FINDINGS 208), the A2 cases are excluded given quoted inputs (FINDINGS 215) and one of the seven B-B state pairs is excluded (FINDINGS 213); six B-B pairs remain, and branch 2 is claimed by ChatGPT but unchecked (`../one_more/order14_24_branches/`, `../one_more/order14_24_finish/`; `../../FUTURE_TASKS.md`, High). Order 15 with 27 stages: a 27-stage tableau exists modulo 31, but none of the 32 found lifts modulo 31^2 (`../one_more/order15_27c/`, unchecked); next a decision between an exclusion proof and a search (`../../FUTURE_TASKS.md`, High).
