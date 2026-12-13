# Check B of the quoted inputs of the B-B part of order 14 with 24 stages

Checker B (independent recomputation), 2026-12-13. Scope: the inputs that FINDINGS 213, 229 and 230 list as quoted
and unchecked for the B-B pairs of ChatGPT's case split (`cgpt/order14-24/`): (1) generic rank four of the B-B
plane, invertibility of the reflected pairing H at physical points, and the guard exclusions of `bb/README.md`;
(2) the degrees deg(a, D, c) = (54, 90, 72) of the I-beta and II-alpha sources and the I-alpha source degrees used
in round 5; (3) the exact fibre verification of the I-beta and II-alpha identities tau U = H C_D, independently of
`round5/exact.cpp`. Another checker (A) works independently; we did not coordinate.

Approach: own code only (Julia/Nemo 0.57 with Antic number-field arithmetic, SymPy); no code of ChatGPT run or
imported. ChatGPT data used: the first form C(a, D) of the round-5 integer source tables and the identity files of
the round-5 runs (built by our CRT script). Labels: [P] re-derived by hand, [X] exact computation, [M] modulo a prime,
[Q] quoted (location given). Notation, method and reproduction: `NOTES.md`.

## Verdicts

| Item | Verdict |
|---|---|
| 1a. Generic rank four, generic invertible H | **Confirmed [X]** for I-beta and II-alpha: on every accepted fibre of item 3, Delta and det H are units at all 54 points (exact unit certificates). For I-alpha: exact witnesses on the fibres D = -5/2 and 7/3 (all 18 points). |
| 1b. H invertible at physical points | **Argument re-derived [P], identities checked [X]**: the integration-by-parts identities, the four-entry formula and the node-basis determinant (l1-l2)(m1-m2)/prod(1-lam_i-mu_j) with own SymPy code. It rests on quoted hand steps of README Sections 5 and 9 (disjoint spectra, distinct nodes, nonzero endpoint derivatives via the stage-column monomial argument, the annihilator identity) [Q]. A universal statement; no computation can replace these steps. |
| 1c. Guard exclusions | **Confirmed [X] for all computational guards, both states**: the chart guards are exactly a, a-1, the opening quadratic, the vertical, D, t, u (own factorization). Every candidate on D = 0 (degree-2 base), T = 0 (degree-5 base), the vertical (degree-33 node field) and u = 0 with rank two (quartic base, degree-18 relative scale resultant) was found exactly, and at each one tau != 0 with Delta det H a unit, so none is physical for any opposite state. The degrees and quartics agree with ChatGPT's. The opening factors (a = 0, 1, the quadratics) rest on hand arguments; their polynomial steps were checked [X], the remaining appeals to the rank-three opening and to the adjacent-node condition of Section 9 are quoted [Q]. |
| 2. Degrees | **deg a = 54, deg D = 90 confirmed exactly [X]** (C irreducible over Q by own certificate, exact bidegree (90, 54), source birational to C). **deg c = 72 confirmed modulo two primes [M]** by counting the points of the guarded source on 8 random level sets c = c0 per state (own source equations; also 54 and 90 on level sets of a and D, and the non-guard part always equal to the table curve C). I-alpha: (D, T, c) = (18, 36, 18) modulo two primes [M], with 18 and 36 exact from the checked I-alpha curve. The step from the modular count to characteristic zero is stated in NOTES; good reduction at our primes is not certified, so deg c rests on [M] evidence. |
| 3. Exact fibre verification | **Confirmed on a sample [X]** with an own exact verifier (own source equations, own division-free trace, exact arithmetic in Q[D]/C(a0, D), unit certificates): I-beta 58 of 59 fibres verified (3,132 points of Sigma), II-alpha 59 of 60 (3,186 points), spread over the whole index range and including the 12 / 13 largest indices (I-beta 3868-3879, II-alpha 3797-3809); the only rejected fibre in each source is index 0 (a0 = 2/1, C(2, D) not squarefree), which `exact.cpp` also skips. No residual was nonzero. Negative controls: a corrupted U (I-beta) and a corrupted H (II-alpha) are rejected. This supports, but does not replace, the full counts of FINDINGS 229 (3,876 / 3,806 fibres by `exact.cpp`). |

## Not checked

- An exact (characteristic-zero) proof of deg c <= 72 (I-beta, II-alpha) and deg c <= 18 (I-alpha).
- The hand steps of README Sections 3, 5 and 9 quoted above (opening classification, rank-three opening, disjoint
  spectra, adjacent-node condition, nonzero endpoint derivatives, annihilator identity).
- The guard exclusions of the I-alpha source and of the II-beta charts (not in the scope of this check; round 3
  and the round-5 checks cover I-alpha).
- The rest of the round-5/6 arguments (pole bounds, C_D != 0, header factorizations, place exclusions): checked
  elsewhere (FINDINGS 213, 229).

Recommendation: commit this folder (`CHECK.md`, `NOTES.md`, `code/`, `logs/`, `data/sample_plan.txt`).
