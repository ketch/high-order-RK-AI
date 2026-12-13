# Checker B, order 14 with 24 stages (linear problems), branch 2: notes

Verdict and summary: `CHECK.md`. Logs: `logs/` and `task*.log`.

## Task 1. Branch-2 necessary conditions rebuilt from the README definitions

Scripts: `common.py`, `task1_openings.py`, `task1_exceptional.py`, `task1_circuits.py`, `task1_inverse.py`,
`task1_samples.py`; logs `task1_*.log`. Nothing from `cgpt/` is imported; `openings.json`, `branch2.json` and
`sample_points.json` are read as data only.

- [X] Opening planes. For all ten charts (ordinary I-alpha, I-beta, II-alpha, II-beta; exceptional II-beta
  4-9) I built the three state rows from the definitions in `interior/README.md` ("The opening equations
  common to the branches"), the distinguished quintic h and the quartic q (signed 3x3 cofactors of the first
  four columns, polynomial gcd removed). In every chart h equals the archived h, q is a nonzero rational
  multiple of the archived q (identically in the ordinary charts, modulo the defining polynomial in the
  exceptional ones), and the three rows kill h and q. My cofactor contents: 2, a^2, a^5(a-1)^2,
  a^7 b^2 (a-1)^3 in the ordinary charts (the last two are the archived chart nonzero conditions).
- [X] Exceptional II-beta locus. Res_x(e,p) = const k^16 (k-1)^7 (2k-3)(6k-5)^2 (9k^2-23k+15), and the
  Groebner bases of (e,p,factor) give exactly (3/2,2), (5/6,0) and (k,5-3k) with 9k^2-23k+15=0, as listed.
  In I-beta e = p = 0 has no common zero at all (Groebner basis [1]).
- [X at three random rational points; identity not proved] One-end systems and join. I built the F2 flag
  minors (5x5 of [h,q,th,tq,Jf]), the F4 flag minors (3x3 of [h,q,tf']), the second-integral determinant
  det[Q(f),J^2 q], the seven signed minors M_j, Phi(c) = sum K_j M_j c^(j-1), Phi'(c), the nonvanishing
  groups and the physical quintic, and for the join the six central moments B(x^a J^d f, g), the 21+21
  five-row minors for K in <D f, Jf, xJf, J^2 f> (left) and its reflection (right), Delta, pi, D(1),
  sigma^2 - 4 Delta pi. All 114 generators of `branch2.json` (F2, F4, joint; zero, nonzero and output
  groups) equal my generators with ratio exactly 1 at three random rational points each, and every one of my
  generators is matched. (Polynomial identity tested at random points; not a symbolic proof.)
- [X] u_1 = -56(6 Phi - c Phi'): the first row of the inverse 6x6 pairing matrix is
  (-336, 7560, -50400, 138600, -166320, 72072) = (-56(7-j)K_j), and K pairs to zero with t^1..t^6.
- [M] All 20 branch-2 one-end deletion witnesses of `sample_points.json` satisfy my one-end equations (flag,
  tail, Phi = 0, rank six, all nonzero conditions and the chart conditions), and Phi' vanishes exactly in the
  12 cases recorded as satisfying the deleted equation. (The pencil coordinate refers to the archived scale of
  q; in chart 0 my q is half the archived one, and the script rescales.)

## Task 2. Modular projection, simple layer, fibre accounting (Julia, `jl/`)

Scripts in `jl/` (copies of the workstation work folder): `regular.jl` (exact curve C of bidegree (48,29) and
shape v over Q, compared with `remaining.json`), `hloop.jl` (values H(k0) mod p), `interp.jl`, `simple.jl`,
`prefix_common.jl`, `controls.jl`, `fibres.jl`, `tailfactors.jl`, `content.jl`, `exact_deg.jl`; runner
`run_ws.sh`. H here is the **raw** projection H_raw(k) = Res_x(C, disc_c Phi) with the raw signed cofactors of
Q_2(v), at fixed x-degrees 29 and 480 (binary k-degree bound 47,400 = 29*840 + 480*48). Logs: `logs/` (workstation paths removed).

Results at p = 65537:

- [M] H values at all k0 in F_p: 65,529 good points, 8 skipped (4 with lc_x C = 0, 3 with a drop of the
  discriminant's x-degree, 1 with too few x-points). Interpolation through 47,401 points gives degree 42,490 and
  agrees at all 18,128 further good points.
- [M] The seven raw cofactors have common factor k^2 (gcd on three random lines x = x0 is k^2; on three random
  lines k = k0 it is 1; `content.jl`). Hence H_raw = k^580 H_prim, and deg H_prim mod 65537 = 42,490 - 580 =
  41,910, as in the README (its characteristic-zero bound 46,820 = 47,400 - 580 also matches).
- [M] Squarefree layers of H_raw (multiplicity: degree): 1: 1728, 10: 80, 240: 2, 260: 10, 288: 3, 370: 1,
  424: 1, 1360: 3, 1680: 1, 2655: 2, 3360: 2, 3700: 1, 5686: 1, 8048: 1; sum of multiplicity x degree = 42,490.
  **Simple layer degree 1,728**, ten irreducible factors of degrees 1,1,1,2,3,19,26,29,380 and (by subtraction)
  1,266.
- [X in the residue fields] For the first nine factors (total degree 462) every check of `simple.jl` passed:
  C(k0,.) has full degree 29; exactly one root x0 in F_p(k0) carries a repeated scale and it is simple on C;
  k0, k0-1, x0, v1, v5 nonzero; Phi has degree 6 and nonzero constant term; gcd(Phi,Phi') is linear with root
  c0 != 0; none of the three stage-nine Hankel faces vanishes; the opposite-prefix polynomials P7, P12 built from
  S'_j = B(Jf_phys, t'^j) have full degrees 7 and 12 and gcd 1. The degree-1,266 factor passed as well (below).
- [X] Tail determinant det[Q_2(v), J^2 q] = const * x^2 k^5 * C * F_(14,8) * F_(12,7)^2 (`tailfactors.jl`).
  F_(14,8) is a constant multiple of v5 (and of n), F_(12,7) divides v1. So off C every factor violates
  k x f_1 f_5 != 0 (a chart guard or an outer coefficient, `interior/README.md` common open conditions).
- [M] Hyperplane degrees d_I mod 65537 (three random combinations, fixed part as a binary form of degree 790):
  d_12 72, d_13 91, d_23 72, d_14 91, d_24 76, d_34 70, d_15 86, d_25 72, d_35 70, d_45 59, d_123 99,
  d_124 103, d_134 105, d_234 86, d_125 99, d_135 105, d_235 86, d_145 101, d_245 86, d_345 80, d_1234 113,
  d_1235 113, d_1245 113, d_1345 115, d_2345 96, **d_12345 123**. Controls: the method gives moving degree 48 for
  (1:x) and 29 for (1:k), as it must.
- [M] m_I by Moebius inversion of b_I = 123 - d_I: nonzero with |I| >= 2: m_12 13, m_15 1, m_45 7, m_123 4,
  m_125 4, m_145 4, m_345 8, m_1234 10, m_1235 10, m_1245 10, m_1345 8, m_2345 27 (singletons 59,45,56,49,44).
  These equal the README table (m_15 has e = 0 and is not listed there). Flag charge sum m_I e_I = **2,066**.
- [X] e_I: from `task23_weights.py` (exact lower bounds, equal to the generic order at random points).
- [M] Per-fibre accounting (`fibres.jl`). For each base polynomial of `bases.txt` (the 16 bases of
  `boundary-bases.json`) and for k = oo: T(L) = ord_L H_raw - 10 ord_L R1 - 5 ord_L R5 - 45 ord_L J_12345 (the
  orders of D_* summed over the places above L, using the raw H so that no k^580 correction is needed), the flag
  charge from the per-fibre m_I, and T - flag. The additional amounts are 0 (1/2), 56 (3/2), 80 (5/3), 0 (5/6),
  248 (0), 146 (1), 94 (2), 0 (3k^2-3k-1), 232 (6k^2-15k+10), 16 (6k^2-9k+1), 0 (9k^2-23k+15), 120 (cubic),
  40 and 0 (the two degree-8 bases, in file order), 200 (degree 10), 0 (degree 16), 29 (oo): total **1,261**,
  equal entry by entry to the README table; flag charges total 2,066. After removing all bases, R1 and R5 have
  degree 0 (every zero of v1, v5 lies over a listed base), and H_raw has degree 2,208 = 10*48 + 1,728 with layers
  multiplicity 10 (degree 48) and multiplicity 1 (degree 1,728). Every factor of the multiplicity-10 layer
  (degrees 1,1,2,3,41) has a root x on C, simple on C, with all seven cofactors zero (rank loss) and v1 v5 != 0.
  Budget: 3,327 (bases) + 2,208 = 5,535 = 45*123.
- [M] Controls (`controls.jl`), eight random F_p points of C with guards: with the end's own normal (opening
  units), P7(G) = P12(G) = 0 at the true double node G from the F2 flag, gcd(P7,P12) has degree 1, and the
  cubic P_G at G is proportional to (t-1)(t-k)(t-x) (positive control). Adding 1 to S_7 gives gcd 1 (negative
  control).
- [X] Arithmetic: 480 + 1,728 + 2,066 + 1,261 = 5,535 = 45*123.

Results collected on 2026-12-13 (logs in `logs/`):

- [X in the residue fields] The degree-1,266 factor also passed every check. **All 1,728 points of the simple
  layer fail the opposite prefix** (summary line of `logs/simple.log`; 25 minutes, peak 0.6 GB).
- [X] Exact hyperplane degrees over Q (`exact_deg.jl`, logs `exact_*.log`): see the table in CHECK.md. For every
  set the gcd of the first two sections already equals the content of all 29(r-1)+1 sections, and the order of
  the content at k = oo is 79. All 26 exact values equal the values modulo 65537, so m_I and the flag charge
  2,066 are exact (given the generic-valuation identity d_I = 790 - deg_binary(content), [Q] README A1).
- [M] Second prime 1,000,003: H interpolation (62,997 good points, 3 skipped) has degree 42,490 and agrees at
  15,596 further points; the squarefree layers are identical to those at 65537 (simple layer 1,728, now five
  irreducible factors); the per-fibre table (`fibres_1000003.log`) is identical entry by entry (additional
  orders total 1,261, flag 2,066, rest of H = 10*48 + 1,728, budget 5,535); the rank-loss layer splits as
  1+7+12+28 with rank loss and v1 v5 != 0 at every factor. All 1,728 simple-layer points fail the opposite prefix at this prime too (five factors of degrees 6, 10,
  374, 511, 827; 17 minutes, peak 0.6 GB).

## What is not checked independently here

- [Q] The local lower bounds behind the 1,261 (blowups, Newton clusters, jets, quadratic contact, the tangent
  gcd on the degree-ten factor; `last_pair/README.md`). The modular per-fibre computation shows that at 65537
  the actual local orders equal these bounds base by base, which is consistent with them but is not a
  characteristic-zero proof of the lower bounds.
- [Q] The exact characteristic-zero resultant that puts the degree-48 rank-loss orbit on C (here: [M] at 65537).
- [Q] Necessity of the opposite-prefix equations (end_checks README, "One univariate opposite-prefix test"),
  and the A1 join formula S'_j = B(Jf, t'^j). The prefix polynomials were rebuilt from the README formulas and
  pass the positive and negative controls.

Code changes this session: `fibres.jl` had a bug (`F[]` with a field value instead of a type) that stopped it
at the first control; fixed to `elem_type(F)[]`. New: `content.jl`, `exact_deg.jl`.
