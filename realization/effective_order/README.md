# Explicit Runge-Kutta methods of high effective order

Folder created 2026-12-09 (user's request). First results and proofs: `NOTES.md` (2026-12-09/10), checked twice, `../checks/effective_order_a/CHECK.md` and `../checks/effective_order_b/CHECK.md` (FINDINGS 171). Later work is in the notes listed under "Files".

**Current results.** S_eff(6) = 6, with existence proved by interval arithmetic (FINDINGS 194); S_eff(7) <= 8, S_eff(8) <= 10, S_eff(9) <= 12 numerically (FINDINGS 171); S_eff(7) >= 8 is not proved (FINDINGS 185, 200). For linear problems: S_eff^lin(7) = 7 and S_eff^lin(8) <= 9 (FINDINGS 194), S_eff^lin(9) <= 11 numerically (FINDINGS 175). The only general lower bound proved is S_eff(p) >= p (Butcher and Sanz-Serna 1996; FINDINGS 171).

**Question.** S_eff(p) = the least number of stages of an explicit RK method of effective order p (Butcher 1969;
Butcher 2016, Subsection 388), that is, of a method conjugate in the Butcher group to one of order p. In group
language: the shortest element in the conjugacy class of the exact flow, truncated at order p.

**Starting point** (`../connections/NOTES.md`, Sections 1.4 and 5.2, checked twice; FINDINGS item 168):
- p <= S_eff(p) <= S(p), S(p) the least number of stages for classical order p. The lower bound comes from the
  stability function, which conjugation does not change.
- S_eff(5) = 5 (Butcher 2016, (388e)).
- Open: does S_eff(p) grow like p or like p^{3/2}? A first step: find the conjugation-invariant conditions among the
  linear (caterpillar) conditions that our lower-bound proofs use.

**Papers not yet read:** later work on minimal stages for effective order. (Butcher-Sanz-Serna 1996 was read on 2026-12-11; it contains the lower bound p <= S_eff(p), see `LITERATURE.md`.)

**Literature:** `LITERATURE.md` (Butcher 1969; checked in `../checks/literature_a/CHECK.md`).

**Files.**
- `NOTES.md`: results, proofs (subgroup H of D(1)-type characters, condition counts), search data.
- `trees.py`, `effcheck.py`, `count_conditions.py`: trees, Butcher product, exact effective-order check, counts.
- `export_trees.py`: tree tables (JSON) for the Julia programs; `eosearch.jl`, `eosearch2.jl`: random-start
  searches; `refine.jl`: BigFloat refinement; `removestage.jl`: stage-removal continuation; `dimcheck.jl`,
  `rankd1.jl`: Jacobian ranks; `check_indep.py`: independent check of a method file; `psi_check.py`: the
  first-order-perturbation invariant of NOTES Section 3.
- `methods/`: refined methods `s{s}_p{p}_eff_{run}_{k}.txt` (files with `cat` in the name satisfy the conditions for
  linear problems only).

- `NOTES2.md`, `eff2/`: the conditions in the form g alpha = e g, chain trees, and 54 more methods of effective order 9 (FINDINGS 175; checked twice, `../checks/effective_order2_a/`, `../checks/effective_order2_b/`).
- `subgroup_BD/`: the D(1..n) subgroups S_n (FINDINGS 172; checked twice, `../checks/subgroup_BD_a/`, `../checks/subgroup_BD_b/`).
- `lower7/`: setup for S_eff(7) >= 8 with Groebner bases modulo a prime; the msolve runs exceeded their memory caps, so no result (FINDINGS 185; checked twice, `../checks/eff_lower7_a/`, `../checks/eff_lower7_b/`).
- `seff6/`: S_eff(6) = 6 and the linear results at orders 7 and 8 (FINDINGS 194; checked twice, `../checks/seff6_a/`, `../checks/seff6_b/`).
- `hankel/`: Hankel rank profiles for linear problems (FINDINGS 195; checked twice, `../checks/hankel_a/`, `../checks/hankel_b/`).
- `seff7/`: searches for 7 stages at effective order 7 find only confluent limits (FINDINGS 200; checked twice, `../checks/seff7_a/`, `../checks/seff7_b/`).
- `seff7_search/`: a larger search with node gaps bounded below: no candidate in 130,683 real and 24,676 complex starts (checked twice, `../checks/seff7_search_a/`, `../checks/seff7_search_b/`; not yet in FINDINGS).
- `seff7_repeated/`: the same with a prescribed repeated node (in progress on 2026-12-12, not checked).
