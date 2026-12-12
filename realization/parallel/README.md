# Parallel explicit Runge-Kutta methods

Folder created 2026-12-09 (user's request). Results: `NOTES.md` (FINDINGS 169), `PREFIX_LEMMA.md` and `DEPTH_OF_CONSTRUCTION.md` (FINDINGS 184), `NOTES2.md` (FINDINGS 179), `lower/` (FINDINGS 197), `truncgbs_check/` and `conjecture/` (FINDINGS 201, 207), `extrap_picard/` (FINDINGS 204), `p9/` (FINDINGS 206), `high_order/` (FINDINGS 214).

**Current results.** P(7) = 2 exactly (FINDINGS 204) and P(8) = 2 numerically (FINDINGS 169). S_dep(8) = 11, the least number of stages at depth 8, with numerical 11-stage methods (FINDINGS 179). P(9) <= 3 with an exact rational tableau from truncated GBS extrapolation (FINDINGS 201), and P(p) <= ceil(p/4) for every odd p, so P(11) <= 3 (FINDINGS 204). P(9) >= 3 is not proved (FINDINGS 206); the conjecture P(p) = ceil(p/4) is undecided at p = 12 (FINDINGS 207). At depth p + O(p^(1/2)), O(p^(1/2)) processors suffice, for linear problems (FINDINGS 197) and for classical order (FINDINGS 214).

**Question.** P(p) = the least number of processors with which an explicit RK method of classical order p can be
evaluated in p sequential steps (depth p, the least possible). The question whether p stages per step suffice goes
back to Norsett and Simonsen (LNM 1386, 1989) and is restated by van der Houwen and Sommeijer (J. Comput. Appl. Math.
29, 1990).

**Starting point** (`../connections/NOTES.md`, Section 5.1, checked twice; FINDINGS item 168):
- (S(p)-1)/(p-1) <= P(p), where S(p) is the least number of stages for order p; no lower bound on processors was
  found in the literature read (`LITERATURE.md`). With our lower bounds: P(p) >= 2 for p >= 5, >= 3 for
  18 <= p <= 100, >= 4 for 61 <= p <= 100.
- Upper bounds: ceil(p/2) (van der Houwen and Sommeijer, Gauss correctors) and, better, ceil((p+2)/4) for even p by
  extrapolation of the explicit midpoint rule (Ketcheson-bin Waheed 2014, Table 1; schedule proved in
  `../checks/literature_a/CHECK.md`).
- P(5) = 2 is known; P(6) = 2 follows from midpoint extrapolation (10 stages). Found here (numerical): 7-stage tableaux of
  classical order 6 with depth 6 on two processors, so S(6) = 7 is reached at depth 6
  (`../checks/connections_b/classical_p6_s7_depth6_1_1_1_2_1.txt`). Not in the four papers read; whether it is known elsewhere is not checked.
- Open: does P(p) grow like p^{1/2} or linearly (the upper bound is about p/4)?

**Literature:** `LITERATURE.md` (Norsett-Simonsen 1989, Iserles-Norsett 1990, Jackson-Norsett 1995, Kiehl 1995;
checked in `../checks/literature_a/CHECK.md`).
