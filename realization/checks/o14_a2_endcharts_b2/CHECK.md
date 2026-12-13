# Check B2 (independent): the open items of the A2 one-end reduction, order 14 on 24 stages

Claim checked (`cgpt/order14-24/README.md` Section 10.3; `interior/end_checks/README.md`, "The three compact
curves in branch 3" and "Ordinary II-beta F2"; checklist `bb/round7/a2.md`): the three compact curves (ordinary
I-beta F2, II-alpha F2, II-beta F4) carry no admissible A2 one-end solution over characteristic zero; the free pencil
of II-alpha F2 over its cubic point set and the isolated pencil bases (degrees 2, 10, 3) of ordinary II-beta F2 are
excluded. These were the items the previous check B (`realization/checks/o14_a2_endcharts_b/CHECK.md`) left with
modular evidence or unchecked. Method, details and reproduction: `NOTES.md`. Logs: `logs/`.

No code from `cgpt/` was run or imported. I reused the previous checker's opening construction (`a2lib.py`), its
modular fiber engine (`jl/engine.jl`, copied unchanged), its chart curves and its earlier point sets (the latter
rederived here with my own Singular run). Checker A was not read.

## Verdict

**Confirmed for all items, characteristic zero ([P] arguments with [X] exact computations and degree-one place
tests), on the stated inputs [Q].** No discrepancy with the README was found.

| Item | Verdict | Method |
|---|---|---|
| Ordinary I-beta F2, (27,7) curve | excluded [P, X] | compact (11,7) curve; R of degree 7164 exact over Z; 13 irreducible factors of positive degree, all excluded at degree-one places (main factor degree 1263) |
| Ordinary II-alpha F2, (48,7) curve | excluded [P, X] | R of degree 7374; all factors excluded at places (main 1275) except k - 1, a chart guard [Q] |
| Ordinary II-beta F4, (11,7) curve | excluded [P, X] | R of degree 7914; all factors excluded (main 1257; 6k^2-15k+10 needed the exact root c = 0 of Phi, M_1 = 0) |
| Base points of the compact shapes (finitely many k per chart) | excluded [X] | all chart points over those k tested in the original coordinates (guards, f_1 = 0 lines, exact single points, places) |
| II-alpha F2 free pencil over the cubic point set | excluded [X] | S(lam) exact over the cubic field (degree 165); three exact degenerate roots (multiplicities 15, 30, 30); all other residue roots excluded at one place |
| II-beta F2 isolated pencil base, degree 2 | excluded [X] | gcd(S, tail) = (lam - lam_1)^2 with f_1(lam_1) = 0 |
| II-beta F2 isolated pencil base, degree 10 | excluded [X] | as the cubic pencil (degree-10 base field) |
| II-beta F2 isolated pencil base, degree 3 | excluded [X] | as the cubic pencil |
| List of isolated pencil bases of II-beta F2 | confirmed [X] | my Singular decomposition: exactly these three plus three guard points |
| Controls | passed [M] | planted solutions; README deletion points; deletion controls at the main places |

Together with the 16 one-end charts the previous check excluded in characteristic zero, this completes the
19 one-end exclusions of Section 10.3 over characteristic zero (on the quoted reduction and chart decomposition).

## Method in one paragraph

[P, X] Each of the three charts has compact coordinates (k, u), u the ratio of the two coefficients in the flag
identity ((t - G) h = t f + u J f in F2; h = (theta + u) f in F4), in which the shape is an integer vector f(k,u) of
bidegree (4,2) and the curve is an irreducible C(k,u) of bidegree (11,7), checked exactly to be birational to the
previous checker's chart curve. Through the normalization every chart solution is either over a point of C where
f(k,u) != 0 (shape f(k,u)), or a pencil point, or over a base point of f (finitely many k-values, tested exactly in
the original chart coordinates). For the first kind, S(k,u) = Res_c(Phi~, H~) vanishes at every solution, and
R(k) = Res_u(C, S) was computed exactly over Z (multimodular, with a proven Hadamard bound for the coefficients),
factored over Q, and every irreducible factor was excluded at a degree-one place: all residue fibre points are
excluded by the residue fiber check (scale, 21 node minors, division), or are residue roots all of whose lifts are
exact degenerate points (rank below six, base point, f_1 f_5 = 0, or M_1 = 0 with c = 0 removed), shown by exact gcds
over Q(k)/g and equal multiplicities. Pencils: the node
eliminant S(lam) exactly over the base field, exact degenerate roots with their exact multiplicities, and a place at
which every other residue root is excluded. This is ChatGPT's route in outline (README "Compact curves"), with my
own coordinates, code and degenerate-point handling.

## Degenerate points of the previous check

The previous checker's degenerate residue points (zero shape, rank loss, b = oo, singular points of the (a,b) curves)
came mostly from base points of its chart shape f*(a,b) (bidegrees (8,2) to (13,5)) on the chart curves, which give
the huge multiplicities of its gcd (up to 7698). In the compact model the shape has bidegree (4,2) and its base
points lie over a few explicit k-values (gcd_j Res_u(C, f_j)), all settled in the original chart coordinates
(NOTES Section 5). Points at b = oo do not occur in characteristic zero (b is a finite chart coordinate); the
compact u = oo is covered by the formal u-degree. The remaining degenerate residue points are the reductions of exact
degenerate points: every residue root that the fiber check does not exclude was shown, by an exact gcd over
Q(k)/g and equality of multiplicities, to lift only to points with rank < 6, f_1 f_5 = 0, a base point, or (one
case) M_1 = 0, where the exact root c = 0 of Phi was removed before the residue test. [P, X]

## Controls

- Planted A2 central solutions modulo 31 (previous checker's construction): my node eliminant S vanishes at all six
  planted shapes and the fiber check finds the planted (c,w) [M].
- The README's three deletion-control residue points (p,k,u,c,w) lie on my compact curves and satisfy S = 0, Phi = 0
  and all 21 node minors, with nonzero division value [M, Q]: the coordinates coincide with the README's.
- At each main place exactly one residue node solution exists without the division and the division kills it [M].
- The exact R agrees with separate modular runs at two unused primes per chart; the compact shapes agree
  numerically with the previous checker's chart shapes [N]; the compact curves are exactly birational to its chart
  curves [X].

## Limits

- [Q] Inputs used as stated: the A2 reduction (README Sections 6-7, 10.3), the opening charts with their guards, the
  previous checker's decomposition of the chart flag/tail loci into components (and its exclusions of the other 16
  charts and components), and its q = 0 result at the pencil points of chart 3 F4.
- The residue fiber check is the previous checker's code (unchanged), controlled by planted solutions but not
  reimplemented.
- The degree-one place arguments are characteristic-zero proofs given the exact factorization; individual residue
  computations are modulo one prime by design (Section 4 of NOTES gives the lifting argument).
- Not done: the remaining chart (II-beta F2 regular and common-quartic components) and the join, which are outside
  this task.
