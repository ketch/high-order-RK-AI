# Check of quoted inputs Q23 and Q24 (Task E): branch 1 of order 14 with 24 stages

Date: 2026-12-13. One checker, independent of the author and of checks A and B (`o14_branch1_a/`,
`o14_branch1_b/`): no code of theirs was run or imported; their CHECK.md files were read. Statements checked:
items Q23 and Q24 of `realization/checks/o14_quoted_inputs/INVENTORY.md` (Section 2; Task E in Section 3).
Details, argument and reproduction: `NOTES.md`. Labels: [P] proved here, [X] exact computation, [M] modulo a prime
as evidence, [N] numerical, [Q] quoted, [R] rerun.

## Verdicts

| item | statement | verdict |
|---|---|---|
| Q23 | Branch 1, step (1): S0 lies in I', so dim Q[x]/I' <= 510 and I' = <Gr> (the author proves it through "G is a Groebner basis of J = homog(I')") | **Holds** for what the proof uses: dim Q[x]/I' <= 510 [P, X] by an independent route with no Singular computation over Q and no use of G; with check A's exact results [Q] this gives I' = <Gr>, S0 in I' and e^2 m^6 in I'. The literal intermediate statement "G is a Groebner basis of J" is **not checked** (not needed). |
| Q24 | The seven Galois orbits of roots of e (factors of degrees 1, 1, 3, 10, 12, 22, 48) fail all eight opening tests at the opposite end | **Holds** [X]: third implementation, 14 new degree-one places (two per orbit, primes 20011-20071), all 112 tests have a full-rank Macaulay matrix mod p; one Galois orbit per factor and P_1 re-derived [X]. Uses the README Sec. 6 lifting argument [Q, checked twice before]. |

## Q23 in brief

Fix p = 1073741789. Let r = det Syl_Y(D, R1; 3, 18), u_b = det Syl_c(W, r; 21, 228), u_c = det Syl_b(W, r; 21, 258).
Let Z be the scheme over Z_(p) cut out in P^1_Y x A^2 by W and the Y-homogenized D, E, R1 (NOTES 1.2).

1. [P] u_b, u_c vanish on Z (resultants of binary forms lie in the ideal in both charts). If their leading
   coefficients are prime to p, Z is proper over Z_(p); a finite special fibre then makes Z finite, Z = Spec B, and
   dim_Q B(x)Q <= dim_{F_p} B/pB. Splitting both sides into points with Y finite and Y infinite:
   dim Q[x]/I' + mult_Q(Y = inf) <= dim F_p[x]/<F mod p> + mult_p(Y = inf).
2. [X] Degree bounds from exact supports: deg_c r <= 228, deg_b r <= 258, deg_b u_b <= 5418, deg_c u_c <= 10206.
3. [X] u_b mod p computed by own evaluation and interpolation (no resultant routine): coefficient of b^5418 nonzero.
   So lc(u_b) is prime to p. FLINT agrees.
4. [X, relies on FLINT's resultant mod q] u_c: at 774 primes q > 2^61 with sum log2 q > log2 H + 1
   (H >= every |coefficient of u_c|, log2 H <= 47177.9), u_c mod q has degree 7396; hence the coefficients above
   c^7396 vanish over Z. At p the coefficient of c^7396 is nonzero (own evaluation-interpolation code; FLINT
   agrees). So lc(u_c) is prime to p.
5. [X] Mod-p cofactor certificates (proposed by Singular's `lift`, verified by Nemo against generators rebuilt by an
   own parser): 96 elements of <F mod p> whose leading monomials leave 510 standard monomials; in the chart
   z = 1/Y, 45 elements of <W, Dz, Ez, R1z, z^10> mod p leaving 120 standard monomials, and z^10 in
   <W, Dz, Ez, R1z, z^11> mod p. So dim F_p[x]/<F mod p> <= 510 and mult_p(Y = inf) <= 120.
6. [X] Over K = Q(beta), beta a root of an irreducible degree-12 polynomial (the b-values where W, lc_Y D, lc_Y E
   vanish), power series b(z), c(z) mod z^10 satisfy W = Dz = Ez = R1z = 0 mod z^10 exactly. So
   Q[z,c,b]/(W, Dz, Ez, R1z, z^10) maps onto K[z]/(z^10), and mult_Q(Y = inf) >= 120. (At z^11, R1z has order
   exactly 10: the local structure is K[z]/(z^10), matching the 120 modulo p.)
7. Hence dim Q[x]/I' <= 510 + 120 - 120 = 510 [P, X]. With check A [Q: `o14_branch1_a/CHECK.md` (a), (b): I' in
   <Gr>, Gr a Groebner basis with dim Q[x]/<Gr> = 510, every S0_i in <Gr>, e^2 m^6 in <Gr>], I' = <Gr>, S0 lies in I',
   and e^2 m^6 lies in I'.

Cost: about 2 core-hours (mostly the 774-prime run), peak memory 5.0 GB (Singular `lift`); compared with the
author's 29.4 h `std` over Q.

What still has to be trusted: FLINT/Nemo (polynomial arithmetic mod p in the certificate checks, number-field
arithmetic in 6, and `fmpz_mod_mpoly_resultant` at the 774 primes in 4), Julia's integers, and this checker's code.
Singular and Groebner.jl only propose objects that are then verified.

## Q24 in brief

* [X] e = (b-5)(b-6) e_3 e_10 e_12 e_22 e_48 over Q, multiplicity one; P_1(b,k) rebuilt from the middle-moment
  determinant equals the author's P1 exactly; each Res_b(a, P_1) has one irreducible factor of degree 10 deg a,
  multiplicity one: one Galois orbit per factor.
* [X] At 14 places (p, beta, kappa) with simple roots, p in 20011-20071: middle rows of rank 4, partner g0, and
  all eight tests at the opposite end (generators of README Sec. 6 with the branch-1 F2 row B(J^2 h, J F_phys),
  prescribed multidegrees) have full column rank: (6) I-alpha, (6,3) I-beta and II-alpha, (7,4,3) II-beta F2,
  (7,3,3) II-beta F4.
* Controls: [M] planted zeros make all 112 matrices rank deficient; [M] at an actual F_p-point of the branch-1
  system (degree-10 orbit, p = 20023) all endpoint-end II-beta F2 generators vanish; [M] the endpoint-end F4 tests
  reproduce the author's and check B's split of excluded and not excluded states (b = 6: I-beta, II-beta open;
  degree 3: II-alpha, II-beta open; degree 10: II-beta open; all excluded at b = 5 and degrees 12, 22, 48).

## Problems found (none affects the proof)

1. (Low; wording) INVENTORY Q23 and the branch-1 notes state step (1) as "G is a Groebner basis of J". The proof
   needs only dim Q[x]/I' <= 510 (then I' = <Gr> by check A); that is now proved independently of G. The statement
   about G itself remains checked by nobody.
2. (Low; tooling) Singular 4.4.1's `write(":w file", T)` with a matrix T wrote only part of the entries (a 3 x 1
   test matrix gave one entry; a 4 x 96 matrix gave 96). Any project script that saves a matrix this way and reads
   it back would get incomplete data. I did not search other folders for such uses.
3. (Information) The weighted bound for u_c is not attained (10206 against 7396): c is unbounded on W = 0 over the
   roots 8..12 of lc_c(W) = (b-12)^3 (b-11)^6 (b-10)^7 (b-9)^4 (b-8), and compactifying c gives lines in the special
   fibre. Any later integrality argument for this system needs the Chinese-remainder step (or another exact
   degree proof) for c.

## Files

`NOTES.md`; `code/` (`newton.py`, `polyparse.py`, `parse.jl`, `weights.jl`, `ub_modp.jl`, `uc_crt.jl`, `crt_check.py`,
`uc_modp.jl`, `mk_lift.py`, `verify_modp.jl`, `branch_Q.jl`, `orbits_setup.jl`, `opening_tests.py`, `run_q24.py`,
`control_q24.py`, exploration scripts `explore1-7.jl`); `data/` (`e_factors.txt`, `P1.txt`: outputs of
`orbits_setup.jl` used by the Q24 code); `logs/`. Large certificate files stay on the workstation in
`~/rk_o14_qi_E/lift/`.
