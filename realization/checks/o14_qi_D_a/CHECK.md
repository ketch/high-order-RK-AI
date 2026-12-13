# Check D_a: quoted inputs Q18-Q22 of the order-14 / 24-stage exclusion (branch 2, A2 central curve)

Items: `realization/checks/o14_quoted_inputs/INVENTORY.md`, Section 2 (Q18-Q22), Section 3 "Task D", Section 4
items 1, 4, 5. Sources (read-only): `cgpt/order14-24/interior/README.md`, `interior/end_checks/README.md`,
`interior/last_pair/README.md`, parent `README.md` Section 6. Method, details and reproduction: `NOTES.md`,
`q20_hand.md`. Code: `code/`. Logs: `logs/`.

Independence: no code from `cgpt/` was run or imported (`prefix.py` was read once for the A1 extra row of the F2
opening test). Data reused, as the task allows: the chart data and decompositions confirmed in FINDINGS 234
(`o14_a2_endcharts_b/data`, `specs`, `exact_sets.json`; `o14_a2_endcharts_b2/specs`). `o14_qi_D_b/` was not read.

Labels: [P] proved here by hand, [X] exact computation (number fields, or degree-one places with the lifting
argument of NOTES 4.2), [M] modulo a prime, [N] numerical, [Q] quoted, [R] rerun.

## Verdicts

| Item | Verdict | Label |
|---|---|---|
| Q21: d_f, d_g <= 125 | **Confirmed.** Own construction of M(w,h); exact kernel chains (9,8,6,4,2,1) at w = 0 and (7,6,4,2,1) at w = 1 (identical to the README), so w^30 (w-1)^20 divides det M(w,h) for every h; degree <= 175; det not identically zero; the 175 - 30 - 20 argument re-derived. | [X], [P] |
| Q22: finite fibres over w != 0, 1 | **Confirmed** with my own ninth forms: exact w^50 (w-1)^50 divisibility of both 126 x 126 determinants by kernel chains, both of degree 350 with gcd x^50 (x-1)^50 modulo two primes, hence gcd = w^50 (w-1)^50 over Q. | [X], [P] |
| Q22: ten constant sections, multiplicities 1,1,2,2,...,5,5 | **Confirmed.** Lower bounds by exact jets over Q(w) (new method); upper bounds and the irreducible degree-40 residual factor from det D(w0, s) at w0 = 3/7 and 2/3 exactly over Q. | [X], [P] |
| Q22: moving degree 40, at most 40 admissible pairs over w0 | **Confirmed** (degree 40 exactly, irreducible over Q(w)); the finite-free argument read and correct. | [X], [P] |
| Q20: necessity of the degree-7 and degree-12 prefix polynomials; A1 join row; generic-valuation identity for d_I; Sylvester corank | **Confirmed by hand** (`q20_hand.md`), given the quoted row facts of parent README Sections 1-7. The identity u_1 = -56 (6 Phi - c Phi') checked exactly. | [P], [X] |
| Q18 (see the table below) | **Confirmed for all 19 one-end chart/flag systems, the rational families, the exceptional charts, the pencils and the isolated pencil bases.** Common-quartic component in A1: main factor L_518 excluded, k^2-3k+1 excluded; L_42 and 18k^2-37k+20 not finished; three special points rest on quoted guards. Regular-curve slices and Hankel faces not done. | [X], [P], [Q] |
| Q19: degree-48 rank-loss orbit | **Not completed**: my exact computation (`code/jl/rank48.jl`) was stopped after about 50 minutes without output. | - |
| Q19: characteristic-zero lower bounds behind the 1,261 | **Not checked** (not attempted in this run). | - |

## Q18 in detail (branch 2, one end; my own test: repeated scale, partner g = du/dx', eight openings)

| Component (chart decomposition of FINDINGS 234) | Result | Label |
|---|---|---|
| I-beta F2 compact curve (11,7): R2 of degree 2,585 exact over Q, factors incl. degree 15 (mult. 10) and **345** (mult. 1), as in the README | 345 excluded at a degree-one place; all other factors exactly degenerate (rank loss, zero shape = base points, or f_1 f_5 = 0) | [X] |
| II-alpha F2 compact curve: R2 degree 2,585, factors incl. degree 12 (mult. 10) and **345** | 345 excluded at a place; others exactly degenerate; k = 1 is the II chart guard [Q] | [X] |
| II-beta F4 compact curve: R2 degree 2,765, factors incl. degree 10 (mult. 10) and **343** | 343 excluded at a place; others exactly degenerate | [X] |
| Base points of the compact shapes, in chart coordinates | chart 1: (1/2,-1): only q (q_5 = 0); k = 0, 1 guards; chart 2: cubic 18k^3-39k^2+25k-3: every residue point simple, no repeated scale at a place; 6k^2-15k+10: f_1 = 0 identically [X]; chart 3: cubic double points x = 1/2 (free F4 pencil, scale discriminant a nonzero constant) and x = (36k^2-63k+45)/17 (rank below six) [X]; **chart 3 k = -1/2 and the cubic's simple points: not finished** (job stopped) | [X] / open |
| Rational families: I-alpha F4 (b = 0), I-alpha F2 (7,4), I-beta F4 x = 1/2 and (3,1), II-alpha F4 (7,1) | exact scale discriminant over Q[x]; main factors of degrees 7, 42, 8, 34, 40 (the README's first entries (7,21), (42,174), (34,123), (40,171), (8,45)) excluded at places; every other factor exact rank loss, f_1 f_5 = 0, or a chart guard (a = 0, k = 1) | [X] |
| Leftover rational points (-1/2,-3/5) chart 1 F4, (-1/3,-320/1701) chart 2 F4 | gcd(Phi, Phi') = 1 over Q | [X] |
| Exceptional charts 4-9, all 34 finite sets (flag and pencil) | exact over the number fields (degrees up to 28): no repeated scale, f_1 f_5 = 0, only q (q_5 = 0), or a pencil whose candidates are exactly f_1 f_5 = 0 | [X] |
| Pencils: II-alpha F2 cubic point set; II-beta F2 isolated bases of degrees 2 (tail), 3, 10 | exact over the base field: every root of the scale discriminant (with the tail) is rank loss or f_1 f_5 = 0 | [X] |
| II-beta F2 common-quartic component (3,3), A1 | own projection exact over Q, degree 3,150, with the README's L_518, L_42^10, k^2-3k+1 and cubic; L_518 excluded at a place (one residue repeated scale, all eight openings fail), k^2-3k+1 excluded exactly; L_42: every residue point free of repeated scales except one simple rank-loss point at six places, exact identification not finished; 18k^2-37k+20: x = 0 points are f_1 = 0, one rank-loss residue point not identified exactly; 2k-3 (x = 2), 9k^2-23k+15 (x = 5-3k), cubic (x = 1/2): tail identically zero in z there, excluded only by the quoted e = p = 0 / coincident-node guards [Q] | [X] partly, [Q] |
| II-beta F2 regular component: slices x = k, 1, 1/2, 0, k = 1/2; Hankel faces | **not done** | - |

Controls: planted openings are never excluded and random partners are excluded by all eight tests (also over
F_(p^2)) [M]; the u_1 = 0 identity is asserted at every residue repeated scale; the projection R2 interpolants
agree with six further exact values; the three main factor degrees and the intermediate degrees 15, 12, 10 with
multiplicity 10 coincide with the README's; for the central determinant, the constant-section partners agree with
`o14_a2_quartic_b2` and the ten jet values s0 are exactly the ten rational roots of det D(w0, s).

## Problems found

No error found in any statement checked. Open items (severity: incomplete coverage, not errors): the L_42 and
18k^2-37k+20 rank-loss points of the common-quartic component, chart 3 F4 k = -1/2 and cubic simple points, the
regular-curve slices, the Q19 rank-loss orbit and local lower bounds. Minor: the README's main-factor sentence for the ordinary families gives pairs
(branch 2, branch 3) without saying so; the first entries are the branch-2 degrees found here.

## Not checked / limits

- Q19 local lower bounds (jets, blow-ups, Newton clusters, quadratic contact, tangent gcd on the degree-10 factor,
  fixed fibres at the 16 bases and at k = infinity): not attempted. The inventory's count for these stays at 1.
- Q18: the regular-curve slices and the Hankel faces of ordinary II-beta F2 (README "On the regular component the
  slices ... are excluded in both branches", `coincident.py`, `hankel_faces.py`) were not redone.
- Quoted [Q]: the chart guards (k != 0, 1; a = d != 0; x != 0, 1/2, 1 in I-beta), the components with f_1 = 0 or
  f_5 = 0, the pencil point sets with q = 0, and the decomposition of the 20 charts into components (FINDINGS 234);
  the parent README Sections 1-7 (cuts, rows, opening classification).
- The A2 equality d_f = d_g = 125 (needs the degree-250 sections) was not redone; only the bound is used downstream.

## Jobs and reproduction

All workstation jobs have finished or were stopped by me (the Q19 rank-loss run, the chart-3 base-point run and the
exact L_42 run were stopped unfinished). Reproduction: NOTES.md (scripts in `code/`, `code/jl/`, run with Julia 1.10
and Nemo; each listed log is the output of the script of the same name). Recommendation: commit `CHECK.md`,
`NOTES.md`, `q20_hand.md`, `code/`, `logs/`, `data/` (the data files are copies from the two A2 checks, small).
