# Check o14_qi_Q18_c: completing check D_a's coverage of Q18 (branch-2 one-end exclusions, order 14 / 24 stages)

Task: inventory item Q18 of `realization/checks/o14_quoted_inputs/INVENTORY.md` (the branch-2 one-end exclusions of
`cgpt/order14-24/interior/end_checks/`). FINDINGS 244: check `o14_qi_D_b` covered all of Q18; check `o14_qi_D_a`
covered most of it and left four gaps (its `CHECK.md`, "Q18 in detail" and "Problems found"). This check closes those
gaps in D_a's spirit, with D_a's branch-2 test, so that Q18 is checked twice. `o14_qi_D_b/` was not read. No code
from `cgpt/` was run or imported (I read `end_checks/README.md`, `last_pair/README.md` (A1 sections),
`interior/README.md` (common open conditions, flag charts), `coincident.py` and `remaining.json`).

Labels: [P] argument written here, [X] exact computation (over Q or a number field; a place test counts as [X] when
every step is exact or justified by the lifting argument of Section 1), [M] modulo a prime only, [N] numerical,
[Q] quoted (location given), [R] rerun of someone else's code.

## 0. Notation

Chart 3 is the ordinary II-beta opening, with normalized nodes 1 (stage 4), 1/2, k (stage 6), x (stage 9); the chart
coordinates (a, b) of the data files are (k, x). h = t(t-1)(t-1/2)(t-k)(t-x) and q (a quartic) span the opening plane;
a shape is f = h + lam q, with lam the pencil parameter. Q(f) = [f, tf, t^2 f, 60Jf, 60tJf, 420J^2 f] (7 x 6),
M_1..M_7 its signed maximal minors, Phi(c) = sum_j K_j M_j c^(j-1) the scale sextic, Disc the homogeneous scale
discriminant Res(dPhi/dc, dPhi/dc0). Common-quartic component of chart 3 F2: E(k,x) = 0 (the (3,3) cubic),
q_* = t(t-1)(t-k)(t-x), shape (t - z) q_*, z the extra root, tail T3(k,x,z) = 0 (the (10,8,3) factor of
det[Q(f), J^2 q]), Disc* = Disc/z^10. Regular component: the (48,29) curve C(k,x) of chart 3 F2. C_ab: the chart
curve of chart 3 F4. A place (p, k0): a prime p and a simple root k0 in F_p of the base polynomial (degree-one place).

## 1. Method

- **Branch-2 test** [Q check D_a, `o14_qi_D_a/NOTES.md` 4.1]: D_a's `branch2.jl`, copied unchanged into `code/`:
  repeated nonzero finite scale of Phi, partner g = du/dx' from the inverse pairing, eight opposite-opening systems
  in projective node coordinates, emptiness by Macaulay matrices of full column rank. Controls rerun here
  (`code/test_prefix.jl`, `logs/test_prefix.log`) [M]: planted openings are never excluded, random partners are
  excluded by all eight, also over F_(p^2); identical to D_a's log.
- **Place test and lifting** [P, D_a NOTES 4.2, re-read]: for an irreducible base polynomial L over Q (or over a number
  field K), conjugation moves any candidate to k = kappa reducing to k0 at a place (p, k0). If the fibre equations
  keep their degrees at the residue (unit leading coefficients), every characteristic-zero point of the fibre is
  integral and reduces to a residue point of the reduced fibre. If at every residue point the residue sextic has no
  repeated root in P^1 (`no_repeated_scale`), or every residue repeated scale is finite, nonzero and its residue
  partner fails all eight openings (`all_excluded`), no characteristic-zero point of the fibre passes the branch-2
  test (repeated roots only merge under reduction; the partner and the opening systems reduce). Testing one residue
  root per F_p-irreducible factor suffices (Frobenius conjugates). Degenerate residue points (rank loss, zero
  shape, repeated root at 0 or infinity) are resolved exactly: a simple residue point that is the reduction of an
  exact inadmissible point has that point as its only characteristic-zero preimage.
- **Inadmissible** means: rank of Q(f) below six, or f_1 f_5 = 0, or a chart guard (k = 0, 1, x = 0 in chart 3)
  [Q interior/README.md "Common open conditions" (c f_1 f_5 != 0, rank six); chart guards: `remaining.json`
  `nonzero` and the chart data of FINDINGS 234].

## 2. Gap 1: the rank-loss points over L_42 and 18k^2 - 37k + 20 (`code/cq_exact.jl`, Part B; `logs/cq_exact.log`)

D_a's projection R(k) of the common-quartic component (`o14_qi_D_a/logs/cq_factor.log` [X, D_a]) has the factors
L_42 (degree 42, multiplicity 10) and 18k^2 - 37k + 20 (multiplicity 50); I reuse D_a's coefficient file
(`cq_factors.txt`, copied to the workstation folder) for L_42.

Exact identification, over K = Q[k]/L [X]: Res_z(T3, M_1) as a polynomial in x over K (degree 55, interpolated at 56
points, checked at 10 more); its gcd with E(kappa, x) is linear; at that x0 the gcd in K[z] of T3(kappa, x0, z) and
M_1..M_7 is linear, with root z0. Every rank-loss point (x, z) of the fibre has x among the roots of the first gcd
(T3 and M_1 vanish at z, so the resultant with formal degrees vanishes at x) and z among the roots of the second, so
P* = (kappa, x0, z0) is the only rank-loss point of the fibre over kappa.

- **L_42** [X]: x0, z0 in K; at P* = (kappa, x0, z0) all seven M_j vanish exactly, T3 = 0, f != 0 and f_1 f_5 != 0;
  z0 is a simple root of T3(kappa, x0, z). So P* is a point of the component with rank of Q(f) below six. Place
  tests at (100003, 8375) and (100043, 8342): E(k0, x) keeps degree 3, T3 keeps z-degree 3 at every residue x, every
  residue point of the fibre has no repeated scale except exactly one rank-loss point, which is simple (linear x-
  and z-factors of multiplicity one) and is the reduction of P*. Hence the only characteristic-zero point over it is
  P*, which is inadmissible, and every other point fails the branch-2 test. **L_42 is excluded** [X, P].
- **18k^2 - 37k + 20** [X]: here the gcd of E(kappa, x) and Res_z(T3, M_1) is linear with root x0 = 0: the rank-loss point lies on
  x = 0, where f_1 = k x z = 0. E(kappa, 0) = 0 exactly and x = 0 is a simple root. Place tests at (100043, 84188)
  and (100049, 75585): the residue x = 0 is the reduction of the exact simple root x = 0 (every point over it has
  f_1 = 0); every other residue point has no repeated scale. **Excluded** [X, P]. (D_a's "one further residue point
  with rank loss" is therefore the rank-loss point on x = 0.)

## 3. Gap 2: the points 2k-3 (x = 2), 9k^2-23k+15 (x = 5-3k), 18k^3-39k^2+25k-3 (x = 1/2) (`cq_exact.jl`, Part A)

D_a excluded these only through quoted chart guards. Here they are **excluded directly by the branch-2 test**, so no
guard is used [X]:

- Over K = Q[k]/L and x0 as given: E(kappa, x0) = 0 and T3(kappa, x0, z) vanishes identically in z (exact), so every
  z is allowed by the tail and the candidates are the roots of Disc*(z).
- Disc*(z) exactly over K: Disc interpolated at 56 integer z (degree <= 55: the five rows of dPhi/dc carry M_7 of
  z-degree 6, the other entries have z-degree <= 5), checked at 5 more points, divided exactly by z^10. Degrees 45,
  45, 40 (as D_a found); gcd with the seven M_j and with f_1 f_5 is 1 in all three cases.
- Places (100003, 50003), (100043, 40055), (100019, 20203): the reduced Disc* keeps its exact degree (unit leading
  coefficient, all z integral); its residue roots (factor degrees 1+7+18+19, 1+1+8+9+9+17, 2+6+8+9+15) all carry
  finite nonzero residue repeated scales whose partners fail all eight openings.

So every shape (t - z) q_* at these (k, x) fails the branch-2 test. Whether these (k, x) belong to the ordinary
chart at all (D_a: they are the exceptional openings e = p = 0 and the coincidence X = c/2) no longer matters: if
they do not, their shapes lie in the exceptional charts 4-9, which D_a excluded exactly (D_a NOTES 4.6 [X]) and which
are part of the chart decomposition [Q FINDINGS 234].

## 4. Gap 3: chart 3 F4 over k = -1/2 and over the cubic (`code/cpts3.jl`, `logs/cpts3.log`)

Every chart point of C_ab over these base values is tested (type (iii) points of `o14_a2_endcharts_b2/NOTES.md`
Section 5 [Q, FINDINGS 234]); spec `basepts_chart3.json` (from `o14_a2_endcharts_b2/specs`, copied by D_a).

- **Why D_a's run did not finish** [X]: at a = 1 (the first base polynomial of the spec, a chart guard) the b-degree of
  C_ab drops from 7 to 6 (C_ab(1, b) = -8 b^2 (b-1)^4). D_a's `cpts2.jl` skips such primes with `continue` before
  counting the attempt, so its loop never ends. The run was stuck, not slow. My script works with the exact
  specialized curve instead.
- **k = -1/2** [X]: C_ab(-1/2, b) has full degree 7 and factors over Q as
  (76b^3 - 65b^2 - 65b + 36)(450b^4 - 2297b^3 + 697b^2 + 1975b + 156), both simple. At a degree-one place of each
  factor (p = 100003) a residue flag minor B_i is nonzero, so lam is determined and integral (the flag is
  consistent), and the residue shape h + lam q has no repeated scale. **Excluded.**
- **18k^3 - 39k^2 + 25k - 3** [X]: over K = Q[k]/(cubic), C_ab(kappa, b) = (b - 1/2)^2 (b - r)^2 S(b) exactly,
  r = (36k^2 - 63k + 45)/17, S cubic, squarefree and coprime to (b - 1/2)(b - r). The two double points are D_a's
  exact cases (x = 1/2: free F4 pencil with constant nonzero scale discriminant; x = r: rank below six) [X, D_a
  NOTES 4.4]. At (100019, 20203) S keeps degree 3, stays coprime to the two double points and is irreducible; its
  residue root (in F_(p^3)) has a determined lam and no repeated scale. **The three simple points are excluded.**

## 5. Gap 4: regular-curve slices and Hankel faces (`code/regslice.jl`, `logs/regslice.log`)

### 5.1 What Q18 needs here [P, from reading]

- The regular (48,29) component C of chart 3 F2 is **not** excluded one-end in branch 2 (end_checks README, table:
  "3, ordinary II-beta: excluded / open"). It is excluded by the A1 pair test of `last_pair/README.md`: the divisor
  count on the normalization of C (5,535 = 480 + 2,066 + 1,728 + 1,261), the simple-layer prefix test and the fixed
  bases. These are inventory items Q19 (local orders, fixed fibres, rank-loss orbit) and Q20 (necessity of the prefix
  polynomials), not Q18.
- The README's slice tests (`coincident.py`: x = k, 1, 1/2, 0 and k = 1/2) and Hankel-face tests (`hankel_faces.py`)
  are one-end tests on subsets of C. In branch 2 they are **not used** by that A1 argument:
  (i) the count runs over all of C; the only points it removes as guards are those listed in `remaining.json`
  `nonzero` for the regular chart, which are k, k - 1, k^7 x^2 (k-1)^3 (i.e. x), v_1 and v_5 (= the flag
  denominator n) — no node coincidence and no Hankel factor (checked by string comparison with `shape` and
  `flag_pair`);
  (ii) the two prefix polynomials (degrees 7, 12) are necessary without any nonvanishing of the stage-nine Hankel
  determinant or distinctness of nodes (if the cubic P_G vanishes identically, both equations hold trivially), and
  A1 uses them only at the 1,728 simple-layer triples, where full degrees and gcd one are checked directly
  (`o14_qi_D_a/q20_hand.md` item 6, re-read and agreed).
  The slices and faces are used in branch 3 (distinct nodes in `three_atoms.py`; the leading coefficient of P_G in
  the degree-69 invariant and the 14,835 bound), outside Q18.
- So **Q18 needs neither the regular slices nor the Hankel faces** [P]. The base k = 1/2 is also one of the 16 fixed
  bases of Q19; the slice k = 1/2 below is an independent exact exclusion of the regular-chart points on that fibre.
- Since the computation is cheap (univariate), I did it anyway, so that the README's statement "excluded in both
  branches" is checked for branch 2.

### 5.2 Method [P, X]

On a slice (k(s), x(s)) over K (Q, or Q[k]/(6k^2-15k+10) for the first face), everything is univariate in s:
h, q, the six F2 flag minors A_i + lam B_i of [h, q, th, tq, Jf] (my own; data control: at (3/7, -5/11) they give the
same lam as the stored A, B of FINDINGS 234, whose rows are mine in reverse order up to nonzero scalars [X]);
A_i B_j - A_j B_i = 0 identically on every slice [X]; f(s) = primitive part of B_i0 h - A_i0 q; tail
T(s) = det[Q(f), J^2 q]. The exact bad part of T (roots with f_1 f_5 = 0, a chart guard k, k - 1, x, a pole of the
parametrization, or rank loss: gcds with f_1 f_5 * guards and with M_1..M_7) is removed with full multiplicity.
Free-pencil roots (all flag minors zero: m = n = 0, q = 0, or the common-quartic cubic E) are separated: at all
other points the primitive f(s) is the shape [P: write (A_i0, B_i0) = g (m', n') with m', n' coprime in K[s]; by the
identical proportionality, at every s0 where some (A_j, B_j) is nonzero the flag gives lam = -m'(s0)/n'(s0) (or
lam = oo, shape q with f_5 = 0); and n' h - m' q vanishes at s0 only if q(s0) = 0 or m' = n' = 0 there, because
h_5 = 1 and q_5 = 0; both cases make all flag minors vanish, i.e. are free-pencil points]. Every remaining root is tested at a degree-one
place where the remaining polynomial keeps its degree.

### 5.3 Results [X]

| Slice | tail degree | bad part | free-pencil roots (all on E) | tested (factors over Q) | result |
|---|---:|---:|---:|---|---|
| x = k | 46 | 27 | 2 | 3, 14 | no repeated scale at p = 100003: **excluded** |
| x = 1 | 65 | 32 | 0 | 33 | **excluded** |
| x = 1/2 | 55 | 28 | 3 | 24 | **excluded** |
| x = 0 | T = 0 identically | | | | h_1 = q_1 = 0 identically: every shape has f_1 = 0: **excluded** (also a chart guard) |
| k = 1/2 | 53 | 33 | 0 | 20 | **excluded** |
| face 6k^2-15k+10 = 0 | 13 | 9 | 0 | 4 over K (8 over Q) | **excluded** (place (100043, 59850)) |
| face 6k^2-4kx-11k+5x+5 = 0 | 22 | 13 | 6 | 3 | **excluded** |
| face 6kx^2-15kx+10k-4x^3+9x^2-5x = 0 | 162 | 85 | 6 | 23, 24 (double) | **excluded** |

The face degrees 8, 3 and 23, 24 equal the README's "regular base degrees surviving earlier open conditions"
([Q] for the identification of the three faces as the stage-nine Hankel factors; I did not recompute the Hankel
determinant, which is not needed for Q18). The free-pencil roots lie on E (exact remainder test), so they belong to
the common-quartic component, which is excluded in A1 entirely (D_a Section 4.8 together with Sections 2 and 3 here):
on E every plane member is (t - z) q_* (h = (t - 1/2) q_*) or q_* itself (f_5 = 0), so every shape there is a
common-quartic candidate. No free-pencil root off E occurred among the tail roots.

## 6. Reproduction

Workstation, Julia 1.10 + Nemo (D_a's environment, `Project.toml`/`Manifest.toml` copied), from `code/`:

    julia --project=ENV test_prefix.jl                                   > logs/test_prefix.log
    julia --project=ENV cq_exact.jl  chart3_F2.json cq_factors.txt       > logs/cq_exact.log
    julia --project=ENV cpts3.jl     basepts_chart3.json                 > logs/cpts3.log
    julia --project=ENV regslice.jl  chart3_F2.json                      > logs/regslice.log

Inputs: `chart3_F2.json` = `o14_qi_D_a/data/charts/chart3_F2.json` (= `o14_a2_endcharts_b/data`), `basepts_chart3.json`
= `o14_qi_D_a/data/basepts_chart3.json` (= `o14_a2_endcharts_b2/specs`), `cq_factors.txt` = `o14_qi_D_a/logs/cq_factors.txt`.
Run times: `cq_exact.jl` about 2.5 minutes (most of it the resultant over the degree-42 field), peak resident memory
2.3 GB (`/usr/bin/time` output at the end of `logs/cq_exact.log`); the other scripts under a minute each.

## 7. Open, quoted

- Quoted [Q]: D_a's branch-2 test and lifting argument (re-read, controls rerun), D_a's exact results cited above
  (projection factors of the common-quartic component, the two double points of the cubic in chart 3 F4, the
  exceptional charts 4-9), the chart data and decompositions (FINDINGS 234), the common open conditions and parent
  README Sections 1-7, the identification of the three Hankel faces.
- Not done (not part of Q18): the regular component itself (Q19, Q20); the A2 (branch 3) slice and face tests.
