# Check B (independent recomputation): A2 one-end charts, order 14 on 24 stages

Claim checked (`cgpt/order14-24/README.md` Section 10.3; `interior/README.md`, Branch 3;
`interior/end_checks/README.md`): in case A2 (independent central columns) the one-end systems of 19 of the 20
charts (ten openings x flags F2, F4) have no admissible solution, and the 20th chart is ordinary II-beta F2 with its
regular and common-quartic components.

No code from `cgpt/` was run or imported; its JSON files were used as data after comparison with the README
definitions. Method, reproduction and details: `NOTES.md`. Logs: `logs/`.

## Verdict

**Partly confirmed.** Sixteen of the 19 charts are excluded by my own computations, with characteristic-zero
validity ([X], or residue checks of exact finite sets with a stated lifting argument). For the remaining three charts
(ordinary I-beta F2, II-alpha F2, II-beta F4) my computation is [M]: on their main curves the eliminants modulo two
primes leave only degenerate residue points (rank below six or zero shape), which I did not resolve over
characteristic zero. The 20th chart and its two components are confirmed [X]. No discrepancy with the claim was
found.

| Chart | F4 | F2 |
|---|---|---|
| 0 ordinary I-alpha | excluded [X] (b = 0 family, exact gcd) | excluded [X] ((7,4) curve parametrized, exact gcd; (2,1): f_5 = 0) |
| 1 ordinary I-beta | excluded [X] (x = 1/2 and (3,1) families exact; x = 1: f_1 = 0) | **[M] only**: (27,7) curve; other components [X] |
| 2 ordinary II-alpha | excluded [X] ((7,1) family exact; boundary line and point: f_1 = 0, q = 0) | **[M] only**: (48,7) curve and the free pencil over the cubic point set; other components [X] |
| 3 ordinary II-beta | **[M] only**: (11,7) curve; pencil points [X] (q = 0) | the remaining chart: regular (48,29) and common-quartic (3,3) components [X] |
| 4-9 exceptional II-beta | excluded (all finite sets: Groebner basis {1} over Q, or all residue points excluded at two primes) | excluded (same; pencil points: f_1 = 0 factor [X], other factor all residue points excluded) |

## What was checked independently

1. **Systems** [X at three random rational points per generator]: openings (h, q, cofactor content), flag minors,
   tail, scale, the 21 node minors (the quadratic with constant term 1/f_1 and the linear node equation, both kept),
   all nonzero groups and the join (8 central moments, coupling) agree with `openings.json` and `branch3.json`.
   The division test u~(1-w) = 0 was rebuilt from the README text (not in the JSON). The 20 branch-3 witnesses of
   `sample_points.json` satisfy my system minus the linear node equation [M], as recorded.
2. **Chart decomposition** [X] (Singular over Q or the chart field): all components of the flag/tail locus of the 20
   charts; they match the README's curve list, its boundary remarks (h_1 = q_1 = 0 on x = 1 in I-beta and on
   6k^2-15k+10 = 0 in II-alpha), and `remaining.json` (regular curve and common-quartic cubic equal up to constants).
   Seven components have f_1 or f_5 identically zero.
3. **Exclusions**: rational families by exact eliminants over Q (every root of the exact gcd is a rank-loss point);
   finite base sets by exact Groebner bases over Q ({1}) or by testing all residue points modulo 2^61-1 and 2^62+135;
   free pencils of chart 3 F4 and the chart 2 F4 point by q = 0 [X]; leftover rational points individually.
4. **Remaining chart** [X]: ordinary II-beta F2 consists of the regular (48,29) curve, the common-quartic pencil
   curve (3,3), components with f_1 = 0 or f_5 = 0, guard lines and isolated pencil bases of degrees 2, 10 and 3.

## Controls

- Positive, one opening test dropped: without the tail determinant, charts 0 and 2 F2 have A2 one-end solutions
  modulo 101 (7 and 2 base points), with the omitted determinant nonzero there.
- Positive, all opening tests dropped: six planted central solutions modulo 31 (README Section 6 parametrization of
  the node identity, division imposed) are all found by the fiber check.
- ChatGPT's four branch-3 witnesses that satisfy the division modulo 17/23 are found by my fiber check.
- Negative: moving the node by one removes every planted solution; witnesses with nonzero division value are
  excluded.

## Not checked / open

- [M] The three main curves (27,7), (48,7), (11,7): gcd degrees 16752, 18930, 29709 agree at two primes; every
  nondegenerate residue base point over the gcd is excluded (no residue candidate survives), but solutions whose
  reduction is a degenerate point (rank loss or zero shape, partly at singular points of the curve or at infinity)
  are not excluded by my computation. The README excludes these curves by exact factorization of Res(Phi, H) and one
  place per irreducible factor; I did not reproduce that.
- The free pencil over the cubic point set of chart 2 F2 (II-alpha): modulo 2^61-1 the gcd of the lambda-eliminants
  has three roots, all rank-loss points; a first-order local analysis excludes one of them and lambda = oo, the other
  two have rank loss of order at least two. An exact computation over the cubic field was started and had not
  finished (NOTES.md).
- The isolated pencil bases of the remaining chart (README "settled") were not rechecked.
- Inputs [Q]: the A2 reduction itself (Sections 6-7 of the parent README: the four central columns, the node
  equations, the division by x' - (1-w)), the opening classification and the stage identities are used as stated.
