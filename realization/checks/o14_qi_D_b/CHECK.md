# Check D_b: quoted inputs Q18 and Q21 of the order-14 / 24-stage exclusion

Date: 2026-12-13. Independent check (the other checker's folder `o14_qi_D_a/` was not read; no ChatGPT code was run or
imported; ChatGPT's `prefix.py` was read once after my test was written, to compare equation sets). Items from
`realization/checks/o14_quoted_inputs/INVENTORY.md`, Section 2 (Q18, Q21), Section 3 (Task D), Section 4 (items 1, 4).
Details, derivations and reproduction: `NOTES.md`. Code: `code/` (Julia 1.10, Nemo, Groebner.jl; different software
from ChatGPT's SymPy/FLINT-C programs). Logs: `logs/`. Exact factor lists: `data/`.

Labels: [P] proved by hand, [X] exact computation (including residue computations at degree-one places with a stated
lifting argument), [M] modulo a prime only, [N] numerical, [Q] quoted (location given), [R] rerun.

## Verdicts

| Item | Verdict |
|---|---|
| **Q21**: hyperplane degrees d_f = d_g <= 125 of the residual A2 central curve (`interior/last_pair/README.md`, "A2. The two hyperplane degrees") | **Confirmed** [P, X]. Own 70 x 70 hyperplane matrices from the definitions; w-degree <= 175 [P, X]; own kernel chains over Q valid for every hyperplane: dimensions (9,8,6,4,2,1) at w = 0 and (7,6,4,2,1) at w = 1, so w^30 (w-1)^20 divides the determinant for all h [X] (planted control passes); exact determinants for two hyperplanes have degree exactly 175 and orders exactly 30, 20 [X]; the hand argument (general hyperplane, distinct w-values, finite fibres) re-derived [P], with the finiteness of the central fibres for w != 0, 1 re-proved from the coprime determinant quotients [X]. Hence d_g <= 125 and by reflection d_f <= 125; equality with the modular data of `o14_round4_b` [M]. The degree bounds 11,885 and 20,010 of FINDINGS 215 (a), (b) are therefore justified; their modular computations need not be redone. |
| Q21, route 2 of the inventory ("redo with bound 175 removes the dependence") | **Not correct as stated** [P]: the single-prime upper bound on the rational gcd needs the characteristic-0 degree of the norm to equal its modular degree, which itself needs d_f + d_g <= 250. Route 1 (above) is what removes the dependence. (NOTES 3.5) |
| **Q18**: branch-2 (A1, neither endpoint) one-end exclusions of `interior/end_checks/README.md` | **Confirmed** [P, X] on the quoted inputs below. |
| Q18: the test itself (repeated scale, opposite quintic from the derivative of the reflected sextic, eight opposite prefixes) | Derived independently [P] (NOTES 2.2-2.5); agrees with ChatGPT's equations (F2 pairing with J of the partner, stage-seven division, node degrees (2,1,1)); I also show the pairing is valid in F4. Controls: genuine one-end shapes of three states pass their own prefix (pairing dropped), random quintics fail all eight [M]; the normal reconstruction is asserted at every residue point. |
| Q18: five rational families (I-alpha F4, I-beta F4 x 2, II-alpha F4, I-alpha F2) | Excluded [X]; main discriminant factors of degrees 7, 8, 34, 40, 42, equal to ChatGPT's. |
| Q18: exceptional charts 4-9 and leftover rational points | Excluded [X]: no repeated scale at any point, or f_1 f_5 = 0 exactly (exact gcds over Q or the quadratic field), or all residue points fail the test. |
| Q18: I-beta F2, II-alpha F2, II-beta F4 compact curves ("three further exclusions for branch 2") | Excluded [X]. Own exact eliminants R2 over Z (degrees 2,537, 2,691, 2,889; proven Hadamard bounds; CRT), factored over Q: main factors of degrees **345, 345, 343** and intermediate factors of degrees **15, 12, 10**, as in ChatGPT; each main factor has exactly one residue point at the place, which fails all eight prefixes; every other factor excluded by an exact classification of its degenerate points (rank loss, f_1 f_5 = 0, exact zero outer coefficients) at a degree-one place. Base points of the compact shapes: excluded [X] or guards [Q]. |
| Q18: II-alpha F2 free pencil over the cubic point set; ordinary II-beta F2 isolated pencil bases of degrees 2, 3, 10 | Excluded **exactly** [X]: the scale discriminant on each pencil has no admissible root (all roots have f_1 = 0 or rank < 6). |
| Q18: ordinary II-beta F2 common-quartic component | Excluded [X]. Reduction to f = (t - z) q* checked [X]; own eliminant F(k) of degree 2,493 over Z; main factor of degree **518** and a degree-**42** factor as in ChatGPT; the 518 orbit has one residue point, which fails all eight prefixes; the 42 orbit carries one exact rank-deficient point and nothing else; all other factors excluded exactly or are opening guards (k = 0, 1). |
| Inventory Section 4, item 1 (FINDINGS 231 quotes the branch-2 one-end exclusions) | Resolved by this check (one independent check); FINDINGS 231's supervisor note stands as written. |
| Inventory Section 4, item 4 (A2 degree bound) | Resolved: the bound 125 is proved (above). |

## Problems found

1. Low (planning): the inventory's statement that route 2 "removes the dependence" on the 125 bound is not right
   (see the second verdict row). No effect on any result, since route 1 succeeds.
2. Low (wording, ChatGPT): `interior/end_checks/README.md` says the common-quartic tail "divided by k x z^2 is cubic
   in z". With f = (t - z) q* and the tail det[Q(f), J^2 q*] I get (1/907200) k^2 x^2 times a cubic in z, with no
   factor z. The z-cubic agrees in degree; the extra factors depend on the normalization of the tail column (for
   example J^2 (t q*) = J^2 f + z J^2 q* gives a factor z). No effect on the exclusion.
3. None found in the mathematics of Q18 or Q21.

## Quoted inputs (not rechecked here)
- Parent README Sections 1, 6, 7 and the opening classification of `interior/README.md` (checked twice elsewhere).
- From FINDINGS 234 (`o14_a2_endcharts_b/`, `_b2/`): the chart decompositions, the branch-independent exclusions of
  components (f_1 = 0, f_5 = 0, q = 0, h_1 = q_1 = 0), the compact coordinates and their birationality, the base-point
  lists and the exact multiplicities of the chart-2 and chart-3 base points, the chart guards; the common-quartic curve
  and the vanishing of all flag minors on it.
- From `o14_round4_b`: the modular degree 125 of the hyperplane norm (used only for equality in Q21).

## Not covered
The regular (48,29) component of ordinary II-beta F2 (it passes the one-end test; its exclusion is the A1 pair test,
items Q19/Q20), the regular-component slices, the A2 (branch-3) tests.

## Should it be committed
Yes: CHECK.md, NOTES.md, `code/`, `logs/`, `data/` (text, about 0.5 MB of exact factor lists). The integer eliminants
(SHA-256 in NOTES 5.2, 7.2) stay on the workstation; they are regenerated in about 1.5 hours on one core.
