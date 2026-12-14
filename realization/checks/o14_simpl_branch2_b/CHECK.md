# Check B: ChatGPT's shortening of branch 2 (order 14, 24 stages)

Source: `cgpt/order14-24/simplifications/README.md`, "A1 with neither endpoint (branch 2)", 14 December 2026.
Details, notation and reproduction: `NOTES.md`. Own code only (`code/`); no ChatGPT code run; the jets of
`o14_qi_Q19_b` not used; check A's folder not read.

**Overall verdict.** The shortened argument is correct and complete, given inputs that are all checked twice
(list in NOTES, Claim 4). Every number in the table was reproduced, the boundary rows exactly over Q and number
fields with my own Newton-Puiseux code, the 1728 simple points at two primes with a valid lifting argument. No
error found. Two gaps in the write-up, neither affecting the result: (i) the local bound needs the leading or the
constant scale coefficient to be nonzero on C (true here: all seven cofactors are); (ii) the text should say that
shapes at points where all five coordinates v_i vanish are excluded separately (isolated pencil bases and q = 0),
as item 252 already noted for the old text.

| # | Claim | Verdict | Label |
|---|---|---|---|
| 1 | nu(disc Phi) >= 10 h_6 + 2 sum (6-j) r_j = 2 sum_{i=1}^5 h_i; nu(D_*) >= bound - 10 nu(v_1) - 5 nu(v_5); deg D_* = 45 * 123 = 5535 | Correct. Proof checked including roots of valuation +oo, zero cofactors, ramified roots, h_6 = nu(leading coefficient). **Missing hypothesis**: m_6 (or, by c -> 1/c, m_0) not identically zero on C; otherwise the bound fails. Holds here: all seven m_j are nonzero on C [X]. deg D = 60, D_* = D/(v_1^10 v_5^5) of degree 45 [X]; 123 from `last_pair/README.md` (checked twice, FINDINGS 231) [Q]; D_* not identically zero on C since H_raw is nonzero mod 65537 [P, M]. | [P, X, Q] |
| 2 | Table: 100 / 2711, 26 / 600, 8 / 16, 48 / >= 480, 1728 / >= 1728; total 5535 | **Confirmed.** Own exact expansions: group 1 exactly 100 geometric places with total order 2711, group 2 exactly 26 places with 600, group 3 exactly 8 places with 16; at every place the hull bound equals the exact order of D_*. Per-base totals equal those of `o14_branch2_b` [M] and `o14_qi_Q19_b` [X]. Groups disjoint by construction, every counted place inadmissible, each geometric place counted once with a uniformizer. Orbit of degree 48: reproduced [M] at two primes (rank loss, outer coordinates units); exactness quoted from FINDINGS 251. | [X, P; orbit M + Q] |
| 3 | 1728 simple points: equations, Jacobian, extreme coefficients, C_x, guards, outer units, gcd(Phi, Phi_c) linear, prefix degrees 7, 12 with gcd 1; Hensel lifting | **Confirmed** at p = 65537 and p' = 167772161 with own code: H_raw interpolated by an inverse NTT (all coefficients above degree 47,400 vanish), layers identical at both primes, simple layer 1728; all checks pass at all 1728 points at both primes (the Jacobian also as a full 3 x 3 determinant). Lifting argument checked and written out: p-integrality, unique isolated lifts, algebraicity, distinctness (distinct k), transfer of units, of the gcd bound and of the prefix resultant; each lift is a smooth point of C, a zero of D_* and fails the opposite prefix. Controls: the own-end normal gives a common root of P7, P12 equal to the end's F2 double node (12/12 at each prime); a perturbed S_7 gives gcd 1 (12/12). | [M, X in residue fields, P] |
| 4 | Branch 2 excluded without subset projections, flags, Moebius inversion and fixed-fibre exclusion | **Correct**, given: the branch-2 setup (README Secs. 1-9; FINDINGS 231), the one-end exclusions leaving the (48,29) curve (Q18; FINDINGS 244, 248), the separate exclusion of points with v = 0 (pencil bases, q = 0; FINDINGS 244, 248, 234), the degree 123 (FINDINGS 231), the local orders (Q19; FINDINGS 251, and here), the orbit (FINDINGS 251), the 1728 points (FINDINGS 231, and here), the necessity of the prefix equations and the A1 join (Q20; FINDINGS 244). All checked twice. Not needed any more: d_I, m_I, e_I, the 2,066 and 1,261 bookkeeping, per-fibre accounting, the Sylvester corank bound, the fixed-fibre exclusion (except for v = 0 points, see gap (ii)). | [P, Q] |

## Remarks on the README text

- "Use the Q19 independent branch computations for the orders": this check did not use them; my own exact
  expansions give the same orders at every place compared.
- "The simple points below also witness that the discriminant is not identically zero": correct in the sense that
  they are simple roots of a nonzero reduction of H_raw; at the points themselves D vanishes.
- "The primitive chart normal differs from the raw one by a unit at these points": correct (factor k^2, k a unit);
  not needed if the raw Phi is used, as here.
- "Retain the proof that the local expansions give distinct places and that the computed orders lie within
  precision": my expansions supply both for my own computation (place-count assertion, primitivity check,
  precision tracking; NOTES Claim 2).

## Not covered

- At the bases of degrees 8, 8, 10, 16 only the centres with v_1 v_5 = 0 were expanded (enough for lower bounds).
  At the degree-16 base the run was stopped in the gcd step; no listed place lies there.
- The degree-48 orbit was not certified exactly here (only [M] at two primes); its exact certificate is
  `o14_qi_Q19_b` (FINDINGS 251).
- The quoted inputs of Claim 4 were not rechecked.
