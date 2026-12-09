# Parallel explicit Runge-Kutta methods

Folder created 2026-12-09 (user's request). Nothing is computed here yet.

**Question.** P(p) = the least number of processors with which an explicit RK method of classical order p can be
evaluated in p sequential steps (depth p, the least possible). The question whether p stages per step suffice goes
back to Norsett and Simonsen (LNM 1386, 1989) and is restated by van der Houwen and Sommeijer (J. Comput. Appl. Math.
29, 1990).

**Starting point** (`../connections/NOTES.md`, Section 5.1, checked twice; FINDINGS item 168):
- (S(p)-1)/(p-1) <= P(p) <= ceil(p/2), where S(p) is the least number of stages for order p; the upper bound is from
  van der Houwen and Sommeijer. With our lower bounds: P(p) >= 2 for p >= 5, >= 3 for 18 <= p <= 100, >= 4 for
  61 <= p <= 100.
- P(5) = 2 is known; P(6) = 2 numerically: 7-stage tableaux of classical order 6 with depth 6
  (`../checks/connections_b/classical_p6_s7_depth6_1_1_1_2_1.txt`). Not checked against the literature.
- Open: does P(p) grow like p^{1/2} or like p?

**Papers not yet read** (needed to know what is known): Norsett-Simonsen 1989, Iserles-Norsett 1990, Jackson-Norsett
1995, Kiehl 1995 (DOIs in `../connections/NOTES.md`, Section 9).
