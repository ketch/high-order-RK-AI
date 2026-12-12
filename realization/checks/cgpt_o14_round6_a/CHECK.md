# Check A of ChatGPT's round six on order 14 with 24 stages: five B-B pairs from the two inverse identities

Date: 2026-12-12. One checker (AI agent, "checker A": arguments and reproduction); a second checker (B) works
independently. Not peer reviewed, not formalized.

Scope: `cgpt/order14-24/bb/round6/README.md`, `degrees.md`, `checks.log` and the code in that folder (the `iib/`
subfolder on II-beta / II-beta is not checked). Claim: conditionally on the round-five inverse identities
tau U = H(a) C_D for the I-beta and II-alpha sources, the B-B pairs I-beta/I-beta, I-beta/II-alpha, I-beta/II-beta,
II-alpha/II-alpha and II-alpha/II-beta are impossible over every field of characteristic 0.

Version checked: copy of `cgpt/order14-24/` taken 2026-12-12 18:09 (+03); SHA-256 of all 305 files in
`src_manifest.sha256`. Nothing in `cgpt/` was edited. The workstation copy was made from the same files.

Labels: [P] re-derived by hand; [X] exact computation (own or rerun); [M] modulo a prime; [Q] quoted, not checked
here (location given); [H] heuristic.

Notation (as in round6/README.md): Sigma is the smooth projective normalization of the irreducible source curve
C(a, D) = 0 (bidegree (90, 54) in (a, D); a = X or k is the opening parameter, D the normalized double node, c the
scale, T = t/u the normalized simple node, z = 1 - cT); f in V_6 = span(t, ..., t^6) is the polynomial of the
stage-nine row, v = D_z f, W = <f, v>, W' = Ann_{V_6}(W + JW) the opposite plane, H(g, h) = B(g', h) - g'(0)h'(0)/56
and T(g, h) = B(t g', h) on W' x W, L = T H^{-1}, S g = t g' - (Lg)' + (Lg)'(0) K' + g, x = tr S, b = tr(LS),
tau = det(bI - xL). (a)_inf etc. denote pole divisors on Sigma; p0 is the degree of the Pluecker map of W.

## 1. Verdict

**The round-six claim is correct, and with the completed verification counts its condition is met:** the inverse
identities tau U = H(a) C_D hold in Q(C) for both sources (3,876 accepted Ib fibres and 3,806 accepted IIa fibres,
above the thresholds 3,031 and 2,963 of the bound proved in the README itself; even above the round-five thresholds
3,864 and 3,796). Hence, given the quoted inputs listed in Section 7, **the five pairs I-beta/I-beta,
I-beta/II-alpha, I-beta/II-beta, II-alpha/II-alpha and II-alpha/II-beta are impossible over every field of
characteristic 0** [P, X, Q]. No error found; remarks in Section 7.

| Step | Verdict |
|---|---|
| (1) Pole bound 9 p0 = 23,814; residual bounds 163,638 (Ib), 159,966 (IIa); 3,031 and 2,963 accepted fibres suffice | **Correct** [P]; this is the bound I accept. The degree inputs (8, 3) and (5, 2) re-read from the integer export [X]. |
| (1') Pole bound 12,600 (degrees.md); 2,823 and 2,755 fibres suffice | Formal steps and numbers correct [P, X]; one input (the physical curve is a whole one-dimensional component of the relaxed incidence) quoted, not re-derived. **Not needed**: the counts pass the 9 p0 thresholds. |
| Hypotheses: generic rank four, invertible H, membership S g in W' | **Correct** [P, Q, M]: membership re-derived; genericity from the bb/README witnesses [Q] and from the rerun fibre.py place (53 of 54 nodes with unit trace) [M]. |
| (2) Every physical source has C_D != 0 | **Correct** [P, X]: argument re-derived; discriminant CRT, validate, split, critical.py and orbits.py rerun with output identical to checks.log; own random-point cross-check of the factored discriminant modulo a 62-bit prime [M]. |
| (3) Headers H_Ib = (a-1)^2 R_30^2 R_12 F_2335, H_IIa = (a-1)^4 (6a^2-15a+10)^3 R_9^2 R_12 F_2301; F irreducible | **Correct** [X]: own FLINT code on the first lines of the actual workstation identities (FLINT factors F_2335 and F_2301 over Z as irreducible; own subset-sum certificate at other primes agrees); modular.py rerun, identical. |
| (3') Exclusion of R_d (zero scale) and of F (one place, both assignments fail all three openings); "irreducibility transports the contradiction" | **Correct** [P, X, M]: arguments re-derived; opening cubics re-verified [X]; fibre.py rerun, identical. |
| controls.py, collect.py --headers, collect.py (full), collect.py --counts | Rerun, identical to checks.log / consistent with my own count [X]. |
| Accepted fibre counts | Ib 3,876 (indices 0-3879, skipped 2/1, 1/2, 5/2, 7/4); IIa 3,806 (indices 0-3809, skipped 2/1, 1/2, 3/2, 5/3); no failure; own counter and collect.py agree [X]. |

## 2. Step 1: the global pole bounds

### 2.1 The bound 9 p0 (README "A smaller global pole bound") - correct [P]

Re-derived line by line:

- **Membership S g in W'** [P]. The local scalar identity holds at the generic point of the source curve (it is one
  of the defining equations of the backward chart, bb/README "I-beta and II-alpha with nonzero normalized nodes"
  [Q]). From J v = (t - z) f - Jf + z f'(0) K and (t - y)(v + s f) = beta Jf - y (v + s f)'(0) K one gets
  t f, t v in W + JW + <K>. S g vanishes at 0 (K'(0) = 1) and has degree <= 6; B(S g, h) = T(g, h) - H(Lg, h) = 0
  for h in W by the definition of L (using B(K', h) = h'(0)/56); and B(S g, J h) = 0 by
  B(t g', J h) = B(g, (1 - t) h - J h), B(p', J h) = B(p, h) for p(0) = 0, B(K', J h) = B(K, h) = 0 and
  B(g, W + JW + <K>) = 0. So S g is in Ann_{V_6}(W + JW) = W' wherever the four rows f, v, Jf, Jv have rank four.
  The integration-by-parts identities and the formula for J v were also checked symbolically on random polynomials
  (`code/ibp.py`) [X].
- **Generic rank four and invertible H** [X, Q]: the unit witnesses of bb/README [Q]; independently, the rerun of
  `fibre.py` (Section 5) shows, at a = 717269 (Ib) or 180004 (IIa) modulo 1000033, rank four, a unit pairing
  denominator and a unit trace at 53 of the 54 nodes of a squarefree full-degree fibre [M]; by Hensel lifting these
  are points of Sigma, so det H and tau are not identically zero on Sigma.
- **Degrees** [P]: f has a homogeneous representative in L(E_f)^6 with E_f = 8(a)_inf + 3(D)_inf + 5(c)_inf and
  [1 : z] one in L(E_z), E_z = 5(a)_inf + 2(D)_inf + (c)_inf; with deg (a, D, c) = (54, 90, 72) [Q: round4.md
  "Global sizes"] this gives d_f <= 1062, d_z <= 522 (the bidegrees (8, 3) of the moments and (5, 2) of t, u were
  re-read from the integer export, Section 5). Then z_0 v has degree <= d_f + d_z and f ^ v degree <= 2 d_f + d_z,
  so p0 <= 2646.
- **Degree of W'** [P]: its Pluecker coordinates are the 4 x 4 minors of the 4 x 6 matrix of the functionals
  B(f, .), B(v, .), B(Jf, .), B(Jv, .). These minors are bihomogeneous of bidegree (2, 2) in (f, v) and invariant
  under (f, v) -> (f, v) M for M in SL_2 (row operations), hence quadratic in the Pluecker coordinates of W (first
  fundamental theorem for SL_2). Removing common zeros only lowers the degree: deg W' <= 2 p0.
- **Zeros of det H** [P]: H is a constant bilinear form restricted to the two subbundles, so det H is a nonzero
  regular section of (det W')^* (x) (det W)^*, of degree <= 3 p0.
- **Local pole orders** [P]: in local saturated frames L = T adj(H)/det H, adj(L) and det L = det T/det H have poles
  of order <= r = ord(det H); with a regular local projection onto W', S = E - L F with E, F regular. Then x has a
  pole of order <= r, b of order <= 2r, b - tr(L) x = -tr(adj(L) S) = -tr(adj(L) E) + det(L) tr(F) of order <= r,
  and tau = b (b - tr(L) x) + det(L) x^2 of order <= 3r. The three 2 x 2 identities were checked symbolically
  (`code/identities2x2.py`) [X]. tau has no other poles (all other data are regular).
- Hence deg (tau)_inf <= 9 p0 <= 23,814 [P]. (Arithmetic and the II-beta figure 613,899 checked in
  `code/porteous.py`.)
- **Residual** [P]: R = tau U - H(a) C_D has (R)_inf <= (tau)_inf + max(deg_a U, deg H + 90)(a)_inf + 53 (D)_inf
  (deg_a C_D <= 90, deg_D U, deg_D C_D <= 53), of degree <= 23,814 + 54 * 2501 + 90 * 53 = 163,638 (Ib) and
  23,814 + 54 * 2433 + 4,770 = 159,966 (IIa). Every accepted rational fibre gives 54 distinct points of Sigma
  (C(a0, D) squarefree of full degree 54) at which R is regular (unit denominators) and zero, and different fibres
  give disjoint sets. If R were nonzero, zeros <= poles on each geometric component (conjugate components, R defined
  over Q). So **3,031 accepted Ib fibres and 2,963 accepted IIa fibres prove the identities** with this bound.

### 2.2 The bound 12,600 (degrees.md) - formal steps correct, one input quoted

Checked [P, X]:
- The classes A = h_3(a, a, a, b) and B = h_4(b, b, a) are the Porteous classes of the two rank conditions
  (rank <= 3 for columns O(-a)^3 + O(-b) into a trivial rank-6 bundle; rank <= 2 for O(-b)^2 + O(-a) into rank 6),
  and the coefficients of a^3 b^5 in aAB and bAB are 45 and 85 (`code/porteous.py`, own code) [X].
- The two rank conditions are necessary: u = D_z f + s f lies in span(f, t f', f'(0)K' - f'), and
  (t - y) u = beta Jf - y u'(0) K [P].
- deg W <= deg f + deg u, deg W' <= 3 deg f + deg u (rows f, u, tf, Jf span the same space as f, v, Jf, Jv modulo K
  by the formula for J v), so det H has at most 4 deg f + 2 deg u zeros and deg (tau)_inf <= 3(4 * 540 + 2 * 1020)
  = 12,600 [P], given deg f <= 45 d, deg u <= 85 d and d <= 12.
- The five-moment surface: bidegree (3, 4) on P^1 x P^1 gives 24; the base-point contributions 3 (roots of p_1 at
  c = 0), 1 (nonzero root of p_5 at c = infinity) and >= 8 at (q, c) = (0, infinity) (all entries of weighted order
  >= 4 for weights (2, 1); two such germs meet with multiplicity >= 16/2) [P]; `degrees.py` checks the polynomial
  facts used (rerun, Section 5) [X]. The cone over the surface has the same degree [P].
- The bound "isolated points <= intersection number" for sections of globally generated bundles is the positivity
  of distinguished-variety contributions (Fulton, Intersection Theory, Chapter 12) [Q, standard].

Not checked: that after freeing the lowest moment the physical source curve is still, near each physical point, a
whole (one-dimensional) component of the incidence, so that a general hyperplane section of it consists of isolated
points (degrees.md: "The preceding finiteness and component results ensure ..."). This rests on bb/README and
round four [Q]; I did not re-derive it. **I accept the 9 p0 bound as proved and treat 12,600 as plausible but not
independently verified.** The conclusion does not need 12,600 once the counts reach 3,031 (Ib) and 2,963 (IIa);
see Section 6.

## 3. Step 2: every physical source has C_D != 0 - argument correct [P]

- At a physical point (a0, D0, c0) all guards hold (opening factors, D t u != 0, c != 0) [Q: bb/README]. critical.py
  asserts that the scale resultant Res_c(P, Q) is C times factors that all divide a(a-1)(opening quadratic)(vertical)
  D t u, with C occurring once; so C(a0, D0) = 0. If also C_D(a0, D0) = 0, then a0 is a root of Res_D(C, C_D) taken at
  the formal degrees (54, 53) (a common root makes the formal Sylvester determinant vanish, also when the leading
  coefficient drops). So it suffices to treat every irreducible factor of this discriminant.
- The discriminant: CRT with the bound 2 ||C||_1^53 ||C_D||_1^54 (each Sylvester-determinant coefficient is bounded
  by the product of the row l1-norms; ||.||_1 = sum of absolute values of all coefficients in a and D) is exact
  [P]; the evaluation code returns 0 when deg_D C(a0, .) < 54, which is the correct value of the formal
  determinant (both leading entries of the first column vanish) [P]. My own cross-check at a 62-bit prime compares
  the formal resultant (FLINT) at random a0 with the product of the 17 listed factors (Section 5).
- Lifting arguments used by critical.py [P]: a simple root of the base factor A modulo p gives a degree-one place of
  K0 = Q[a]/A (p does not divide disc A); at full D-degree all roots of C(a0, .) are integral, and gcd(C, C_D) over
  K0 has degree <= the residue gcd degree; if G^m | C exactly with G squarefree and the residue gcd has degree
  (m - 1) deg G, then gcd(C, C_D) = G^(m-1), so every repeated root is a root of G. With a unit leading coefficient of
  the first scale row, every common scale is integral and reduces to a common residue scale.
- Factor classes (all 17 factors of degree 9305 = 6044 + 3261 are covered): opening and restored-vertical factors
  [Q: bb/README "I-beta and II-alpha with nonzero normalized nodes", "Vertical fibres"]; G = D or G | t (excluded
  by D T != 0) [Q]; "only zero scale" factors, where G divides the first m coefficients of both scale rows, so
  c^m | P, Q at the node, and P/c^m, Q/c^m are coprime at the residue node with P of full degree, hence coprime upstairs:
  the only common scale is c = 0 [P]; the degree-70 factor, where the leading D-coefficient of C vanishes exactly and
  the degree-53 reduction is squarefree, so C(a0, .) is squarefree and C_D(a0, .) is its derivative [P]; the four
  large factors (degrees 1089, 1033, 1081, 1041), where the residue fibre has a single repeated node, every common
  residue scale gives a unit trace with unit pivots, so tau != 0 at every characteristic-0 critical point above
  them [P] (tau is intrinsic, so the pivot choice in the residue computation does not matter).
- At a remaining physical point C_D != 0: d/dD of the 13 x 13 Sylvester determinant is tr(adj(M) dM/dD) != 0, so
  corank(M) = 1, gcd(P, Q) is linear, the common root is the physical (finite) scale, and the 11 rows of
  multiples of P, Q in degree <= 11 are independent (a syzygy alpha P + beta Q = 0 with deg alpha <= 5 would force
  Q/gcd, of degree 6, to divide alpha). Hence the kernel is spanned by (1, c, ..., c^11) and the cofactor V/common
  used by export.py is nonzero; c = U/V at the point [P]. With tau(P) = 0, tau regular at P (H invertible at a
  physical point, README Section 9 [Q]) and U polynomial, H(a0) C_D = tau U = 0 gives H(a0) = 0 [P].

## 4. Step 3: the headers and their factors - correct [P, X]

- **Factorization** [X, own code `code/hfactor.c`, FLINT]: from the archived first lines (SHA-256 of the decompressed
  line 294a49f7... for Ib and 60ca42e5... for IIa, equal to the digests in collect.py; Section 5 ties them to the
  workstation identities), exact division over Z gives H_Ib = const (a-1)^2 R_30^2 R_12 F_2335 and
  H_IIa = const (a-1)^4 (6a^2-15a+10)^3 R_9^2 R_12 F_2301, each small factor irreducible (FLINT) and of exactly the
  stated multiplicity (no further division). **F_2335 and F_2301 are irreducible over Q**: my own subset-sum
  certificate at six primes from 3,000,017 on (different from ChatGPT's) leaves no proper factor degree, for both
  (`logs/laptop_hfactor_Ib.log`, `logs/laptop_hfactor_IIa.log`). ChatGPT's certificate (four and five primes near
  10^6) is also correct (rerun, Section 5); the logic (a rational factor of a polynomial with leading coefficient
  prime to p reduces to a product of a subset of the squarefree modular factors) is sound [P].
- **Simple place**: at p = 1000033, a0 = 717269 (Ib) and 180004 (IIa) are simple roots of H modulo p with no small
  factor vanishing there (own check `code/simple_root.py`) [M]; F has full degree and is squarefree there, so a0 is
  a degree-one place of Q[a]/F [P].
- **Zero-scale factors R_d** [P]: at a root of R_d the node of the linear G = gcd_D(P(0), Q(0)) has c^e | P, Q
  exactly (e = 2 for d = 12 because G also divides the linear scale coefficients), the residue gcd is exactly c^e
  with P of full degree, so the only common scale upstairs is 0 (excluded). The other 54 - e nodes reduce to the
  squarefree cofactor (G^e | C exactly), where the residue scale gcd is linear and tau is a unit, so tau != 0
  upstairs.
- **Large factors F** [P]: at the place, the 54 nodes are distinct, each has a unique residue common scale, every
  pivot and pairing denominator is a unit and exactly one node has residue tau = 0. A characteristic-0 physical point
  above any root of F reduces (F irreducible, so every root has a place over this one) to that node and scale. There
  the two eigenvalues are distinct, so each characteristic-0 assignment reduces to one of the two residue
  assignments; on both, the I-beta and II-alpha opening cubics (coefficients re-verified from README Section 3 with
  own code `code/cubics.py` [X]) are nonzero, and the II-beta recurrence r has a unit X^3 coefficient and
  gcd(r, AE - BG) = 1, so no opposite opening of any of the three types exists over any extension [P].
  "Irreducibility transports the contradiction" is correct: for every root alpha of F, Q(alpha) = Q[a]/F has a
  degree-one place with alpha = a0 mod p (p does not divide disc F), so the same reduction applies [P].
- (a - 1) and 6a^2 - 15a + 10 are opening factors excluded in bb/README [Q].

## 5. Reproduction (task 3)

Workstation (copy of `cgpt/order14-24/` verified against `src_manifest.sha256`; FLINT 3.6.0, GMP, gcc 13.3, Python 3
with SymPy 1.12, NumPy 1.26.4; one thread per job, `ulimit -v` 4-30 GiB; driver `code/ws_run.sh`; logs in
`logs/ws/`, with `/usr/bin/time -v` resources):

| Job | Wall time | Peak RSS | Result |
|---|---:|---:|---|
| `check.sh w build` (libraries, executables, integer exports, degrees.py) | 58 s | 720 MiB | Exports byte-identical to the round-5 workstation exports `work/Ib`, `work/IIa`; degrees.py output as on the laptop. |
| `check.sh w critical` (discriminant residues and CRT for 876 / 916 primes, validate, split, critical.py, orbits.py, both states) | 3 min 33 s | 240 MiB | Identical to checks.log. |
| `check.sh w main` (modular.py, fibre.py, both states) | 39 s | 95 MiB | Identical to checks.log. |
| `controls.py`, `collect.py --headers .` | < 1 s | 17-28 MiB | Identical to the laptop run. |
| `collect.py <round-5 folder>` (read-only) | 1.7 s | 40 MiB | First lines of the actual identities equal the archived headers; full SHA-256 4720eaeb... (Ib) and 258b52c5... (IIa), equal to the run notes; 3,876 / 3,806 fibres, PASS. |
| `collect.py --counts <round-5 folder>` | < 1 s | 17 MiB | Same counts, PASS (against the 12,600-based thresholds only). |
| Own `hfactor` on the identity first lines | 18 s each | 80-100 MiB | Factorization of H exact; F_2335, F_2301 irreducible by FLINT over Z and by subset sums at 3,000,017-3,000,077. |
| Own `discpoints` (200 random a0 modulo 4611686018427388039) | < 1 s | 6 MiB | Formal Res_D(C, C_D) = lambda * product of the 17 listed factors (degree 9305) at all 200 points, both states [M]; negative control (one multiplicity lowered by 1) fails at 19 of 20 points. |
| Own `bidegrees.py` on the exports | < 1 s | small | C (90, 54); moments (8, 3); t, u (5, 2); d_f <= 1062, d_z <= 522, 9 p0 = 23,814 [X] (given deg (a, D, c) = (54, 90, 72) [Q]). |

Comparison with checks.log: after removing timing lines and the split program's diagnostic stderr lines, the 114
distinct output lines of the critical and main runs are identical to the 114 distinct lines of checks.log (apart from
the two SHA lines, which collect.py reproduces).

Laptop (logs `logs/laptop_*.log`): controls.py, collect.py --headers, degrees.py (identical); own `cubics.py`,
`porteous.py`, `identities2x2.py`, `ibp.py`, `simple_root.py`, `hfactor.c` on the archived headers.

## 6. Accepted fibres (task 4)

After the queue ended (no `*.part`, no `FAIL`), my own counter (`code/count_fibres.py`, read-only; it re-creates the
fraction enumeration of exact.cpp and checks file names, summaries, skipped fractions and disjointness; negative
controls in Section 5 of the laptop part) gives (`logs/ws/count_fibres.log`):

| Source | Indices | Accepted fibres | Distinct zeros | Skipped | Needed: 9 p0 bound | 12,600 bound | round-5 bound |
|---|---|---:|---:|---|---:|---:|---:|
| Ib | 0-3879 (388 ranges, contiguous) | 3,876 | 209,304 | 2/1, 1/2, 5/2, 7/4 | 3,031 (pass, +845) | 2,823 (pass, +1,053) | 3,864 (pass, +12) |
| IIa | 0-3809 (381 ranges, contiguous) | 3,806 | 205,524 | 2/1, 1/2, 3/2, 5/3 | 2,963 (pass, +843) | 2,755 (pass, +1,051) | 3,796 (pass, +10) |

collect.py --counts gives the same totals. Every range ended normally; exact.cpp aborts on a nonzero residual
(negative control in the round-5 run notes), so every accepted fibre satisfies the identity exactly [X, Q: that the
verify runs used the identity files with the SHA-256 above is stated in the run notes]. Worker time 168 core-hours
per source in all. Therefore 54 x 3,876 = 209,304 > 163,638 and 54 x 3,806 = 205,524 > 159,966: **both identities
hold in Q(C)** [P, X].

## 7. Corrections and remarks

1. README "A smaller global pole bound": correct as written. The headline numbers 2,823 / 2,755 (README first
   paragraph, parent README table) depend on degrees.md; with the bound proved in the README itself they are
   3,031 / 2,963. Both are met by the counts, so this does not affect the conclusion; it would be cleaner to state
   the result with 3,031 / 2,963 (or with both).
2. degrees.md: the step "the physical curve is locally an expected-dimensional component of this incidence" after
   freeing the lowest moment is asserted with a reference to earlier finiteness and component results; I did not
   find it re-derived for the relaxed (cone) parameter space. Not an error found, but an input I could not check.
3. collect.py ignores `*.part` files instead of rejecting them (README: "Partial ... outputs are rejected"); its
   counts are then lower bounds, which is harmless. It also compares only with the 12,600-based thresholds.
4. Inputs quoted and not checked here: the guard exclusions (opening factors, restored verticals, D t u != 0,
   zero nodes; bb/README), deg (a, D, c) = (54, 90, 72) (round4.md), invertibility of H at physical points and the
   opening equations of README Sections 3 and 9 (II-beta part checked in the round-5 checks), and the correctness of
   round-5 `exact.cpp` (checked for I-alpha in `realization/checks/o14_round5_a`).
