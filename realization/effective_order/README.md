# Explicit Runge-Kutta methods of high effective order

Folder created 2026-12-09 (user's request). Nothing is computed here yet.

**Question.** S_eff(p) = the least number of stages of an explicit RK method of effective order p (Butcher 1969;
Butcher 2016, Subsection 388), that is, of a method conjugate in the Butcher group to one of order p. In group
language: the shortest element in the conjugacy class of the exact flow, truncated at order p.

**Starting point** (`../connections/NOTES.md`, Sections 1.4 and 5.2, checked twice; FINDINGS item 168):
- p <= S_eff(p) <= S(p), S(p) the least number of stages for classical order p. The lower bound comes from the
  stability function, which conjugation does not change.
- S_eff(5) = 5 (Butcher 2016, (388e)).
- Open: does S_eff(p) grow like p or like p^{3/2}? A first step: find the conjugation-invariant conditions among the
  linear (caterpillar) conditions that our lower-bound proofs use.

**Papers not yet read:** later work on minimal stages for effective order (e.g. Butcher-Sanz-Serna 1996).

**Literature:** `LITERATURE.md` (Butcher 1969; checked in `../checks/literature_a/CHECK.md`).
