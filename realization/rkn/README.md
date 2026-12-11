# Explicit Runge-Kutta-Nystrom methods

Folder created 2026-12-09 (user's request). Nothing is computed here yet.

**Question.** The least number of stages of an explicit Runge-Kutta-Nystrom (RKN) method of order p for y'' = f(t, y).

**Starting point** (`../connections/NOTES.md`, Section 5.3, checked twice): the word and cut framework of our lower
bounds carries over, with the stage matrix acting on polynomials as a double integral J^2 and the relation
t J^2 - J^2 t = 2 J^3. The survey found no published nontrivial lower bound on stage counts (one search only, so
this needs a literature check first).

**Literature:** `LITERATURE.md` (Sommeijer 1993; checked in `../checks/literature_a/CHECK.md`). Known: order <= 2 x (number of sequential stages); methods of order 4 with 3 stages, 5 with 4, 8 with 8, 10 with 11.

2026-12-11: first results in `NOTES.md` (literature table, order conditions and checker, lower bounds S_RKN(p) >= p-1 and ~0.118 p^{3/2}, numerical searches, table); new literature in `LITERATURE2.md`. Checked twice (`../checks/rkn_a/`, `../checks/rkn_b/`; FINDINGS 180).
