# Explicit Runge-Kutta methods of high effective order

Folder created 2026-12-09 (user's request). Results and proofs: `NOTES.md` (2026-12-09/10; not yet checked by a second agent when this was written; corrected 2026-12-11: checked twice, `../checks/effective_order_a/CHECK.md` and `../checks/effective_order_b/CHECK.md`, FINDINGS 171).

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

**Files (2026-12-10).**
- `NOTES.md`: results, proofs (subgroup H of D(1)-type characters, condition counts), search data.
- `trees.py`, `effcheck.py`, `count_conditions.py`: trees, Butcher product, exact effective-order check, counts.
- `export_trees.py`: tree tables (JSON) for the Julia programs; `eosearch.jl`, `eosearch2.jl`: random-start
  searches; `refine.jl`: BigFloat refinement; `removestage.jl`: stage-removal continuation; `dimcheck.jl`,
  `rankd1.jl`: Jacobian ranks; `check_indep.py`: independent check of a method file; `psi_check.py`: the
  first-order-perturbation invariant of NOTES Section 3.
- `methods/`: refined methods `s{s}_p{p}_eff_{run}_{k}.txt` (files with `cat` in the name satisfy the conditions for
  linear problems only).

- (Added 2026-12-11.) `subgroup_BD/`: the D(1..n) subgroups S_n (FINDINGS 172; checked twice, `../checks/subgroup_BD_a/`, `../checks/subgroup_BD_b/`). `lower7/`: attempt at S_eff(7) >= 8 with Groebner bases modulo a prime (2026-12-11, unchecked).
