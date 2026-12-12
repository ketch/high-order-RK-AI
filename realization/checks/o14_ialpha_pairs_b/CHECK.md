# Check B: the B-B pairs I-alpha/I-alpha, I-alpha/I-beta, I-alpha/II-alpha (order 14 with 24 stages)

Date: 2026-12-12. Checker B, for the realization supervisor; independent of checker A (no coordination).
Claim: `realization/one_more/order14_24_ialpha_pairs/NOTES.md` (the author's note): these three pairs of ChatGPT's
case split (`cgpt/order14-24/README.md`, Section 10, item 4) are excluded over every field of characteristic 0.
Method, numbers and reproduction: `NOTES.md` in this folder. Labels: [P] proved by hand, [X] exact over Q, [M] modulo
a prime, [Q] quoted (location given).

## Verdict

**Confirmed, with the same quoted inputs as the author.** I found no error. All three focus items agree with the
author's note:

1. The opening tests are necessary at every parameter value, and my independently derived relation spaces equal the
   author's in every degree used [X]. Nothing that matters is missing [M, P].
2. At seven new degree-one places of F (primes 1,000,037 to 1,000,117, none of the author's) and on every Galois orbit
   of F modulo 1,000,037, 1,000,081 and 1,000,003, the admissible I-alpha source point fails the I-alpha, I-beta and
   II-alpha opening tests on both eigenline assignments [M]. The source point was found with my own equations and
   code, not from the round-5 certificate. The lifting argument to characteristic 0 holds at my place [P, given Q].
3. tau = 0 is necessary for every opposite state [P, reading of README Sections 1, 5, 9, given the quoted pivot data].

## 1. Opening tests (focus 1)

- [X] Starting from the opening data of README Section 3 [Q], I derived the normalized moment families with sympy (solving the linear
  conditions, not using the closed forms). I-alpha: v_j = lam j(j-1) (j = 3..6), v_2 = 2 lam (1+d). II-alpha:
  v_j = lam j(k^{j-1} - a). I-beta: for every x the conditions have rank 5 (the gcd of the 5 x 5 minors over Q[x] is 1),
  so (v_2..v_6, lam) is a multiple of one explicit cofactor vector. This includes lam = 0 and every degenerate x.
  v_1 is free in all three states.
- [X] I computed the complete relation spaces in m_2..m_6 by degree and index sum: 3, 13, 35 relations (I-alpha) and 0, 1, 6 (I-beta,
  II-alpha) in degrees 2, 3, 4. In each state and degree they have **the same span as the author's 51, 7, 7
  relations**. Each of the author's relations vanishes identically on the physical family mu c'^j v_j. Such a polynomial
  vanishes for all mu, c' and all parameter values, including lam = 0 [P]. So **every relation used is necessary**. The README
  Section 3 identities, the II-alpha Hankel determinant and the three I-alpha Hankel minors also vanish on my families.
- [M] Is anything missing? At random planted points (modulo 1,000,033) the Jacobian of the degree <= 4 relations has
  rank 2, which is the codimension. Degree 5 adds no generators. Since all test values at the place are nonzero, a missing
  necessary condition could not change the verdict.
- [M] Planted openings of all four states, including II-beta, are accepted by their own test and rejected by the other
  three tests. This holds for 20 per state with random parameters and scale, and for degenerate parameter values (lam = 0, d = 0, -1, k = 0, 1,
  x = 0, 1/2 and roots of the minor factors). 50 random vectors are rejected by all three tests. I ran this once with the
  standalone evaluator and once through the ring code used at the places, which maps moments to g and back.

## 2. Different places and all orbits (focus 2)

- [X] I derived the source equations directly from the local identity (D_y+1)(D_z f + s f) = beta f with the I-alpha
  normal form. Rows 6, 5, 4, 3 give s, beta, n_2, n_1. Rows 2 and 1 give the scale polynomials P (degree 6) and
  Q (degree 7). I checked the moment recurrence for D_z and B(K', g) = kappa g'(0).
- [M] At each simple root D0 of F modulo p, I found **all** F_p-roots T of Res_c(P,Q)(D0,T) by evaluating at every
  element of F_p, and tested each one completely. At each of the seven new places
  (1,000,037/442694; 1,000,081/118191; 1,000,099/18567, 274231; 1,000,117/8654, 51632, 601423), exactly one F_p-point
  passes the guards and source equations with tau = 0. It equals t*(D0) of the round-5 certificate (used only as a
  cross-check). At that point:
  - P has unit leading and constant coefficients, and gcd(P,Q) is linear.
  - The source identity holds, the four-row rank is 4, and det H, t, w - Y and both g'(0) are units.
  - The twelve joint moments pass on both assignments. The opposite scalar identity passes for w = b/t and fails for Y.

  **On both assignments, all 51 + 7 + 7 relations, the three I-alpha Hankel minors and the II-alpha Hankel determinant
  are nonzero.** Example (p = 1,000,037): the I-alpha minors are 430656, 233092, 869964 (w) and 261947, 232269, 369690 (Y).
  At the author's place (1,000,003/522782), my independent code reproduces the author's numbers (T, c, t, w, Y, minors,
  II-alpha determinants).
- [M] **All orbits.** I ran the same pipeline over A_p = F_p[D]/(F), with T = t*(D) as a candidate whose source
  equations, scale and tau = 0 are verified in A_p. F is squarefree there, so units of A_p are exactly the elements
  that are nonzero in every residue field. The primes are:
  - 1,000,037, factor degrees 1, 2, 9, 15, 35, 165, 195;
  - 1,000,081, factor degrees 1, 10, 13, 16, 23, 31, 59, 269;
  - 1,000,003, factor degrees 1, 2, 4, 81, 128, 206 (the author's orbits).

  At each prime, every guard and divisor is a unit and tau = 0 in A_p. On both assignments **all opening-test values
  are units**, so they are nonzero at every orbit.
- [P, given Q] The lifting argument (author's Section 4) works at my place 1,000,037/442694:
  - The inputs are F irreducible [Q, FINDINGS 213] and T = t* in Q[D]/(F) [Q, round 5]. The denominator of t* is a unit at
    the place.
  - Every division is asserted to be a unit, so all later quantities are p-integral.
  - P has a unit leading coefficient, and the residue gcd is linear, so every characteristic-0 scale reduces to the same residue.
  - The test values are therefore nonzero elements of K, nonzero at all 422 embeddings.
- Controls [M]:
  - The README Section 9 rational control at p = 17 is reproduced by my operator code: nodes {0, 13}, reflected eigenvalues {6, 9}.
  - The source functional B(Jf,.) passes the I-alpha test (self-control).
  - Deletion control: without the opening tests, the w assignment passes every other test.
  - C(D0,T) of check B's curve divides Res(D0,T) at every place.
  - The algebra results evaluated at D0 equal the place results.

## 3. State independence (focus 3) [P]

Is tau = 0 necessary for every opposite state? **Yes.** I re-read README Section 9 together with Sections 1, 2 and 5.

- The opposite scalar identity is the local identity of the opposite B block at its double eigenline: B = 0 in
  T' = S' + I. Section 9 derives it, and tau = det(tr(L'T') I - tr(T') L') = 0 follows. The derivation uses only:
  - type B at both ends (T_5(11) = 0);
  - the dimension and pivot data of Section 1 (d_4 = 3; pivots of F_5, F_6, F_7 = 2..6, 2..8, 2..10; dim E_5 = 11,
    dim T_5(9) = 2, the cut formulas). The README states these are the same for all four states I-alpha, I-beta,
    II-alpha, II-beta [Q, README Section 1, from `order14_proof5` and `order14_proof` Sections 2-4];
  - T'_4(8) = 0 and dim E'_4 = 8 "in a non-gamma opening", in the boundary lemma. This is true in all four states
    [Q; `order14_proof/NOTES.md` Section 4: U_4(7) is the line of q and gamma is the case nu(q) = 0];
  - Section 5 (three-stage blocks with a double and a simple node, disjoint spectra), which uses only type B at
    both ends and Section 2.
- I found no step that uses the alpha/beta or I/II state of either end. The state enters only through the conditions of
  README Section 3 on the stage-nine functional. So the state enters only through the opening tests, as the author says.
- I did **not** re-verify the round-3 verifier `bb/round3_singular_ia.py`. The author reads it as using only guards, the D+T = 1 section
  (round3.md says sections are excluded "for every opposite opening") and "trace a unit". A short search of the file
  found no opposite-opening test. That statement remains [Q].

## 4. What I checked independently and what I did not

Independent (own code, own derivation):
- the opening relations and their necessity, with controls;
- the source equations;
- the search for the source point at each place (all F_p-roots of the resultant, without the certificate);
- the plane, operator, trace and eigenline computation;
- the tests at seven new places and on every orbit at three primes;
- the lifting at a new place;
- the reading of Section 9 for state independence.

Not checked (quoted, as in the author's note):
- README Sections 1 and 3 (the opening classification and the state identities themselves);
- irreducibility of F and the round-5 results: the identity tau U = H C_T, H and its small fibres, and the claim that
  there is exactly one admissible point above each root, with T = t*;
- round 3 (C_T != 0, the global scale formula, critical fibres and sections).

My independent search for T (unique tau-zero F_p-point above D0, equal to t*) agrees with round 5 but proves it only
within F_p at those places. The lifting step uses t* in K from the certificate.

Not done:
- An exact computation of the test values in Q[D]/(F). It is not needed given the lifting argument.
- Runs at the author's large primes, and any workstation run. The workstation was not needed: everything ran on the laptop in
  about 25 s with a peak of about 175 MB.

## Files

- `code/`:
  - `openings.py`, `opening_controls.py`: focus 1;
  - `explore_source.py`, `source_eqs.py`: the source equations;
  - `ring.py`, `pipeline.py`, `place.py`: places and algebra;
  - `scan_primes.py`, `ddf.py`, `algebra_vs_place.py`, `control_sec9.py`, `control_planted_pipeline.py`;
  - `run_all.sh`: reproduces every log.
- `data/relations_B.json`, `data/source_eqs.json`.
- `logs/`: one log per step; `place_<p>_<D0>.log` and `algebra_<p>.log` are the main results.
