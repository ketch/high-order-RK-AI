# Check B (independent recomputation): order 14, 24 stages, branch 2 (A1, neither endpoint)

Claim checked (`cgpt/order14-24/README.md` Section 10.2, `interior/README.md`, `interior/last_pair/README.md`):
branch 2 is excluded over characteristic zero. On the regular II-beta F2 curve C of bidegree (48,29), the
divisor of D_* = D/(v1^10 v5^5) (degree 45 * 123 = 5,535) is used up by four parts:

- rank loss: 480;
- the 1,728 simple projected triples, which fail the opposite prefix;
- coordinate flags: 2,066;
- further local orders: 1,261.

No code from `cgpt/` was run or imported. Its JSON files were used only as input data, after comparison with the
README formulas. Scripts, the method and how to reproduce: `NOTES.md` and `jl/`. Logs: `logs/` and `task*.log`.

**Verdict.** Everything recomputed here agrees with the claim; no discrepancy was found.

- **Exact [X]:** the hyperplane degree 123, all 26 degrees d_I, the m_I, the flag charge 2,066, and the
  tail-determinant factors.
- **Residue fields:** the opposite-prefix failure of all 1,728 simple-layer points, at two primes.
- **Modulo a prime [M]:** the remaining divisor accounting, at two primes. This includes rank loss 480 and the
  per-fibre additional orders 1,261.
- **Quoted, not checked [Q]:** the characteristic-zero lower bounds behind the 1,261, and the exact degree-48
  rank-loss orbit. See "Limits".

## Results per task

| Item | Result | Label |
|---|---|---|
| Branch-2 equations rebuilt from the README definitions; all 114 generators of `branch2.json` matched (Task 1) | agrees | [X] at three random rational points per generator |
| Regular curve C, shape v and flag pair rebuilt over Q; equal to `remaining.json` up to constants | agrees | [X] |
| Other factors of the tail determinant det[Q_2(v), J^2 q]: x^2, k^5, F(14,8) = const * v5 (= const * n), F(12,7)^2 with F(12,7) dividing v1 | all violate k x f_1 f_5 != 0 | [X] |
| D_* of degree 45; e_I lower bounds (exact expansion; equal to the generic orders) | agrees | [X] |
| Rank-loss second differences | agree with README | [X] |
| Raw cofactor content k^2, so H_raw = k^580 H_prim | agrees | [M] |
| deg H_prim = 41,910 (raw 42,490), at 65537 and at 1,000,003 | agrees | [M] |
| Squarefree layers of H (identical at both primes); simple layer of degree 1,728 | agrees | [M] |
| Opposite prefix at every simple-layer point: unique repeated-scale root x0, simple on C; all guards nonzero; Phi of degree 6 with nonzero constant term; gcd(Phi,Phi') linear with root c0 != 0; P7 and P12 of full degrees 7 and 12 with gcd 1 | **all 1,728 fail the prefix** at 65537 (10 factors) and at 1,000,003 (5 factors), note (a) | [X] in the residue fields |
| Hyperplane degrees d_I over Q, all 26 sets (table below); d_12345 = 123, with k-content of degree 588 and order 79 at infinity | agrees | [X] |
| m_I by Moebius inversion; flag charge sum m_I e_I | 2,066, equal to the README table | [X] (from the exact d_I and e_I) |
| Per-fibre accounting, at 65537 and at 1,000,003; base table below note (a) | agrees, entry by entry, at both primes | [M] |
| 480 + 1,728 + 2,066 + 1,261 = 5,535 = 45 * 123 | holds | [X] |

Note (a): at 1,000,003 the simple layer has five irreducible factors (degrees 6, 10, 374, 511, 827). All five
passed every check, so all 1,728 points fail the opposite prefix at this prime as well.

Per-fibre accounting, details. After removing the 16 bases and k = oo, the rest of H is (layer of multiplicity
10 and degree 48) times (simple layer of degree 1,728). At every factor of the multiplicity-10 layer, all seven
cofactors vanish (rank loss) and v1 v5 != 0. R1 and R5 have no zeros outside the bases. The additional orders
at the bases are:

| Base | 0 | 1 | 1/2 | 3/2 | 5/6 | 5/3 | 2 | oo | factor 8 | factor 9 | factor 11 | factor 12 | factor 14 | others |
|---|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|
| T - flag (both primes) | 248 | 146 | 0 | 56 | 0 | 80 | 94 | 29 | 232 | 16 | 120 | 40 | 200 | 0 |

Exact d_I (equal to the values modulo 65537):

| I | 12 | 13 | 14 | 15 | 23 | 24 | 25 | 34 | 35 | 45 | 123 | 124 | 125 | 134 | 135 | 145 | 234 | 235 | 245 | 345 | 1234 | 1235 | 1245 | 1345 | 2345 | 12345 |
|---|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|
| d_I | 72 | 91 | 91 | 86 | 72 | 76 | 72 | 70 | 70 | 59 | 99 | 103 | 99 | 105 | 105 | 101 | 86 | 86 | 86 | 80 | 113 | 113 | 113 | 115 | 96 | 123 |

Method for the exact d_I. R(k,z) is the resultant over x of C and sum_j z^(j-1) v_{I_j}, at x-degrees 29 and 8.
It was computed exactly over Z at z = 1, ..., 29(r-1)+1. Its content in k is the gcd of these values, because
there are more values than the z-degree. d_I is 790 minus the binary degree of that content. The step from the
content to the hyperplane degree is the README's generic-valuation argument [Q, P].

## Controls

- [M] Opposite-prefix test, positive control: at eight random F_65537 points of C, using the end's own normal,
  the true double node G is a common root of P7 and P12, their gcd is linear, and P_G(G) is proportional to
  (t-1)(t-k)(t-x).
- [M] Opposite-prefix test, negative control: adding 1 to S_7 gives gcd 1.
- [M] Moving-degree method: on C it gives 48 for (1:x) and 29 for (1:k), as it must.
- [M] H interpolation was confirmed at 18,128 (65537) and 15,596 (1,000,003) points beyond those used.
- The exact d_I also act as a control on the modular d_I: all 26 values agree.

## What lifts to characteristic zero, and why

- **Simple layer** [P, given the residue-field computations]. The arguments:
  - H mod p is the reduction of the rational H, because the formal degrees are fixed. A simple root of H mod p
    therefore lifts by Hensel's lemma to an algebraic root in an unramified extension of Q_p.
  - A simple zero of H at k0 forces exactly one zero of D over k0, at a root x0 of C(k0,.) checked to be simple.
    By uniqueness, x0 is rational over F_p(k0).
  - At the lifted point the scale sextic has unit leading and constant coefficients and a linear gcd with its
    derivative, so its unique repeated root c reduces to c0.
  - The prefix polynomials keep their full degrees 7 and 12 and have gcd 1 in the residue field. Their
    homogeneous resultant is therefore a unit, and no lifted point extends to an admissible pair.
  - The 1,728 lifts are distinct points of the characteristic-zero divisor, with unit outer coordinates and
    nonzero opening guards.
- **Exact over Q [X]:** d_I, m_I and the flag charge 2,066 (lower bounds via e_I and superadditivity, README
  [P]), and the tail-determinant factorization.
- **Modulo a prime only [M]:** the rank-loss orbit (multiplicity 10, degree 48, unit outer coordinates) and the
  per-fibre equality T - flag = README additional order. The modular per-fibre equality is consistent with the
  README's characteristic-zero lower bounds but does not prove them. A characteristic-zero point whose reduction
  lies on a base fibre is not excluded by the modular computation alone; the README's exact fixed-fibre tests
  and local orders [Q] cover that case.

## Limits (not checked independently)

- [Q] The characteristic-zero local lower bounds behind 1,261: the jet, blowup and Newton-cluster calculations,
  the quadratic contact, the tangent gcd on the degree-ten factor, and the fixed-fibre tests of all 16 bases
  (`last_pair/README.md`, "Fixed opening fibres" and the sections that follow). At both primes the actual local
  orders equal these bounds base by base.
- [Q] The exact characteristic-zero rank-loss orbit of degree 48 on C (`rank_locus.py`). Here it is [M] at two
  primes.
- [Q] Necessity of the opposite-prefix equations (end_checks README, "One univariate opposite-prefix test") and
  the A1 join row S'_j = B(Jf, t'^j). The prefix polynomials were rebuilt from the README formulas and pass the
  controls.
- [Q, P] The generic-valuation identity used for d_I, and the Sylvester corank argument showing that a candidate
  consumes divisor degree (README A1).
- Task 1 identities between my generators and `branch2.json` were checked at random rational points, not
  symbolically.
