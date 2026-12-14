# Check A: the uniform treatment of the nine B-B pairs (order 14, 24 stages)

Object: `cgpt/order14-24/simplifications/README.md`, section "Nine B–B pairs" (ChatGPT, 14 December 2026).
Independent check A. Own code only (`code/`); nothing in `cgpt/` was run or imported. Data files read from
`cgpt/`: `bb/systems.json` (the source system and the opening data), `bb/ia.json` (for comparison only),
`bb/round5/ia-inverse.txt.gz` (degrees only). Read on the workstation: the reconstructed I-beta and II-alpha
identities and the exact-verifier output files of `realization/one_more/order14_24_round5_runs/`.
The verdicts are in `CHECK.md`.

**Labels.** [P] proved by hand, [X] exact computation, [M] modulo a prime, [Q] quoted (location given).

**Notation.** As in the source. Sources Iα, Iβ, IIα (I-alpha, I-beta, II-alpha). On a source, D and T are the
normalized double and simple nodes, c the scale, s, β the local scalar parameters, n_1..n_6 the normalized
moments, n_0 = θ. For Iα the curve coordinates are (a,b) = (D,T); for Iβ and IIα they are (a,b) = (a,D) with a
the opening parameter of `systems.json` (X or k in the source text). C(a,b) is the irreducible curve equation,
d_a = deg_b C and d_b = deg_a C are the degrees of the coordinate functions a, b on the normalization.
U = (U_1..U_6), U_j = c^(j-1) n_j, is the moment vector of round 9, w = cT, d = cD, and
h = det[U, M, ℓU, ℓM, HU, HM] the round-9 pairing determinant (H here is the round-9 operator, not the header
polynomial H(a) of the identity τU = H C_b; the source uses H for both, and calligraphic H for the pairing).
τ = det(bI - xL) is the reflected trace of README Section 9. d_f = deg[U] (degree of the map to P^5),
d_cT = deg w. P, Q: two "scale equations", polynomials in (a, b, c) that vanish on the moving curve.

## 1. Own derivation of the source equations [X]

`code/sources.py` takes the six local rows E1..E6 of the `single` system in `systems.json` and the opening
moments n_1..n_6 of each state and eliminates, by the rows that are linear in them,

- Iα: s, β from E4, E5 (n_3..n_6 are constants), the opening parameters from E3 and E2;
- Iβ, IIα: (T, s, β) from E3, E4, E5 (linear, coefficients in Q[a, D]), so T = t/u; the free lowest moment from E2.

The two remaining rows give the scale equations: P from E1 (degree 6 in c) and Q from E6 (degree 7 in c), each
made primitive over Q[a, b]. For Iα the moments and s, β agree exactly with `ia.json`, and P is `ia.json`'s first
scale polynomial divided by 2 (`code/cmp_ia.py`).

Positive controls [M] (`code/fibre_counts.py`, msolve with a saturation variable for the guards, p = 1,000,003,
`logs/fibre_counts.log`): the number of guarded solutions of P = Q = 0 on a random level set of each coordinate is

| source | level set of a | of b | of c |
|---|---:|---:|---:|
| Iα, (a,b) = (D,T) | 18 | 36 | 18 |
| Iβ, (a,b) = (a,D) | 54 | 90 | 72 |
| IIα, (a,b) = (a,D) | 54 | 90 | 72 |

These are the known degrees (18, 36, 18) and (54, 90, 72) of FINDINGS 236 and 240, so the own equations describe
the same curves. Also Res_c(P, Q) is a nonzero integer at (7, 11) for each source, with both leading
coefficients in c nonzero there [X] (`code/res_nonzero.py`).

## 2. Bidegrees (claim 3) [X]

`code/degrees.py`, `code/second_variant.py`, logs `degrees.log`, `second_variant.log`.

| source | P (row E1) | Q (row E6) | round-5/6 second polynomial | moments, cleared | (t, u) |
|---|---|---|---|---|---|
| Iα | (4,3) | (4,3) | (6,4) | (2,2), cleared by D²T² | T is a coordinate |
| Iβ | (13,6) | (13,6) | (18,9) | (8,3) | (5,2), (5,2) |
| IIα | (13,6) | (13,6) | (18,9) | (8,3) | (5,2), (5,2) |

The proposal's second bidegrees (6,4) and (18,9) are those of the second scale polynomial of rounds 5 and 6, in
which θ in the terms (s-2)θ and -2Tθ of E6 is replaced by the value n_0 forced by E1 (valid modulo P). I rebuilt
this variant from the formulas and obtained exactly (6,4) and (18,9). For Iα I also checked the relation to the
archived polynomial: `ia.json`'s second polynomial equals 4DT(D-1)·Q + 4(3D²T - 4D² - 4DT + 6D - T)·P exactly
(`code/cmp_ia2.py`). Row E6 itself is a valid and smaller second equation, so the bounds improve to
deg c <= 4·3 + 3·4 = 24 (Iα) and 13·6 + 6·13 = 156 (Iβ, IIα), against the proposal's 34 and 225. Both are
consistent with the exact degrees 18 and 72.

## 3. The scale-degree bound (claim 2) [P]

Let Γ be the moving curve in X = P^1 × P^1 × A^1_c, and Z = V(P, Q). Fix c0 outside a finite set.

1. *Isolation.* Let S be an irreducible component of Z of dimension 2 (dimension 3 is impossible, P ≠ 0).
   If S maps onto P^1 × P^1, then for a general (a, b) the polynomials P(a,b,·), Q(a,b,·) have a common root, so
   Res_c(P, Q) = 0; it is not (Section 1). Otherwise S maps onto a curve Γ' and is the cylinder Γ' × A^1, so every
   coefficient of P in c vanishes on Γ'. If Γ ⊂ S then Γ' = {C = 0}, but C is irreducible of bidegree (36,18) or
   (90,54) [Q: FINDINGS 236, 242] and cannot divide a nonzero coefficient of P, of bidegree at most (4,3) or (13,6).
   So Γ meets the 2-dimensional components in finitely many points, and only finitely many 1-dimensional
   components of Z lie in planes c = const. For c0 avoiding the corresponding values every point of Γ with
   c = c0 is an isolated point of Z_c0 = V(P_c0, Q_c0) ⊂ P^1 × P^1. Points of Γ at a or b = ∞ are included in
   P^1 × P^1, so no chart restriction is needed; the guards only remove finitely many further values of c0.
2. *Counting.* deg c (the degree of c as a map from the normalization of Γ to P^1, equal to the degree of its
   pole divisor) is the number of points of the normalization over a general c0 (the general fibre is reduced in
   characteristic 0). Distinct normalization points over c0 lie over distinct points (a, b, c0) once c0 avoids the
   images of the finitely many singular points of Γ; since c = c0 is fixed, they also have distinct (a, b). So
   the fibre injects into the isolated points of Z_c0, each of local intersection multiplicity at least 1.
3. *Bound.* On P^1 × P^1, the sum of the local intersection multiplicities of two curves of bidegrees (r,s),
   (u,v) at isolated points is at most rv + su even when they share components: write the two divisors as
   G + D1, G + D2 with D1, D2 without common component; at isolated points not on G the multiplicities are those
   of D1, D2, and D1·D2 <= (G+D1)·(G+D2) since products of effective classes on P^1 × P^1 are nonnegative.

Hence deg c <= rv + su for every pair of scale equations, and the remark that the plane normalization is
generically one-to-one is not needed for the count (the c-coordinate is fixed on the fibre). It is needed
elsewhere: to read τ, U, H, C_b as functions on the normalization of C, Γ must be birational to C, which is the
generic uniqueness of the scale (c = A/B; [Q] FINDINGS 229, 242). A constant c has degree 0, as stated.

## 4. Moment and node degrees, d_f, d_cT (claim 3) [P, X]

For each place, -min_j v(U_j) is at most the largest pole order of the cleared entries. With U_j = c^(j-1)N_j(a,b)
(common factor removed, bidegree at most (m_a, m_b)), the pole divisor is at most m_a(a)_∞ + m_b(b)_∞ + 5(c)_∞,
since j - 1 <= 5 and zeros of c only lower the poles. So d_f <= m_a d_a + m_b d_b + 5 deg c, and
d_cT = deg(cT) <= deg c + deg T with deg T = deg[t : u] <= 5·54 + 2·90 = 450 (Iβ, IIα) or 36 (Iα).
Numbers (`code/bounds.py`, `logs/bounds.log`):

| source | deg c | d_f | d_cT | trace bound 3(6d_f + d_cT) | residual bound | zeros |
|---|---:|---:|---:|---:|---:|---:|
| Iα (proposal) | 34 | 278 | 70 | 5,214 | 14,412 | 18·1,196 = 21,528 |
| Iβ (proposal) | 225 | 1,827 | 675 | 34,911 | 174,735 | 54·3,876 = 209,304 |
| IIα (proposal) | 225 | 1,827 | 675 | 34,911 | 171,063 | 54·3,806 = 205,524 |
| Iα (own E6) | 24 | 228 | 60 | 4,284 | 13,482 | 21,528 |
| Iβ (own E6) | 156 | 1,482 | 606 | 28,494 | 168,318 | 209,304 |
| IIα (own E6) | 156 | 1,482 | 606 | 28,494 | 164,646 | 205,524 |

All proposal numbers are reproduced [X]. Residual bound = trace bound + d_a·max(deg_a U, deg H + d_b) +
d_b(d_a - 1), using deg_a C_b <= deg_a C = d_b and deg_b C_b = d_a - 1. The fibres needed are 801, 3,236, 3,168
(proposal) against 1,196, 3,876, 3,806 accepted.

## 5. The round-nine determinant lemma for all three sources (claim 4)

- [X] The six scalar rows of round 9, d·j·V_(j-1) = (j+1)V_j + βU_j (j = 1..6) with U_0 = A·U, M_0 = wG·U + B·U,
  V = M + (s-2)U, are exactly the rows E1..E6 of the `single` system up to the factors c^(j-1) (`code/rows_r9.py`,
  symbolic n_1..n_6, so independent of the state); also c·U_0 = θ. The opening state enters only through n_j.
  So every identity of the round-9 local rules (which use only these rows and the vectors U, M, V) holds on each
  source. The local rules themselves were checked twice [Q: FINDINGS 240, checks `cgpt_o14_round10_a/b`,
  Section 2 resp. row 2], with the round-6 adjugate argument [Q: FINDINGS 229, 242 (Q16)].
- [M] h is not identically zero on any of the three sources: at three F_p-rational guarded points of each source
  curve (p = 1,000,003; nonzero guards, unique common scale) h is a nonzero residue (`code/h_point.py`,
  `logs/h_point.log`). Control: the three I-alpha points lie on the archived curve C(D,T) of `ia.json`, and a
  perturbed point does not (`code/on_curve_ia.py`). h has degree 1 in w, as round 9 says. [Q] FINDINGS 236 checked
  generic rank four and invertibility of the pairing (equivalent to h ≠ 0 at a generic point) twice.
- [P] Summation: at each place the lemma gives p_τ <= 3(v(h_loc) + max(0, -v(w))), whose right side is >= 0
  (it is 3 times the valuation of a regular determinant). Summing over all places, Σ v(h) = 0 and
  Σ (-min_j v(U_j)) = deg[U] (h is homogeneous of degree 6 in U), so deg τ <= 3(6 deg[U] + deg w). The τ of the
  lemma is intrinsic (invariant under scaling U and under simultaneous changes of basis), and is the τ of the
  identities [Q: FINDINGS 213 (Iα, own τ), 236 (verifier's τ equals an independent τ)].
- [X] Degrees read from the identity files: Iα (`ia-inverse.txt.gz`): deg H = 439, deg_a U = 477, deg_b U = 17;
  Iβ: 2409, 2501, 53; IIα: 2341, 2433, 53 (`code/identity_degrees.py`; workstation files with SHA-256 equal to
  the verified ones in `order14_24_round5_runs/NOTES.md`). So deg_b U = d_a - 1 in all three. The values 2501/2409
  and 2433/2341 first appeared as the fitted numerator and denominator degrees of round 5 [M]; the exact identity
  files attain them. Agrees with `cgpt_o14_round6_b`.

## 6. Zero count and conclusion (claim 5)

- [X] From the verifier outputs on the workstation (`~/rk_o14_round5_runs/verify/`, read only): Iβ 388 ranges,
  contiguous over fibre indices 0-3879, 3,876 accepted, 4 skipped, 209,304 zeros; IIα 381 ranges over 0-3809,
  3,806 accepted, 4 skipped, 205,524 zeros. Iα: 1,196 accepted [Q: FINDINGS 213 and the rerun in
  `order14_24_round5_runs`]. The verifier itself [Q: FINDINGS 236].
- [P] Each accepted rational a0 has C(a0, b) squarefree of full degree d_a with C_b ≠ 0 and unit denominators on
  the fibre, so its d_a points are distinct smooth finite points of C, each one place of the normalization, at
  which the residual τU - H C_b is regular and zero. Distinct a0 give distinct places.
- [P] Since zeros > residual pole bound in all three cases, the residual vanishes identically (C irreducible over
  Q [Q: FINDINGS 236, 242]; geometric components are conjugate, and a residual defined over Q vanishing on one
  vanishes on all). **So the inequality proves that the identity τU = H(a)C_b holds; it does not make it fail.**
  The task text has this backwards. The pair is then excluded by the remaining inputs: at a physical point
  C_b ≠ 0 and τ = 0, so H(a) = 0, and the header factors of H are excluded with both reflected assignments.

## 7. What remains needed (claim 6)

The degree-72 result (FINDINGS 240) and the I-alpha value deg c = 18 enter only through d_f and d_z in the old pole
bounds (round 5: 11,700 = 26(2·198 + 54) with 198 = 2·18 + 2·36 + 5·18; round 6: 9p_0 with p_0 = 2·1062 + 522,
1062 = 8·54 + 3·90 + 5·72). The new argument needs only deg c <= rv + su, so it removes them, and it removes the
alternative bound 12,600 of `round6/degrees.md` and round 5's 11,700. Inputs still needed, all checked twice:

| input | where checked |
|---|---|
| C irreducible over Q, bidegrees (36,18), (90,54) (so d_a, d_b) | FINDINGS 236 (both), 242 (Q14) |
| generic uniqueness of the scale (c = A/B; Γ birational to C) | FINDINGS 242 Q14 (Iα), 229 and 242 Q17 (Iβ, IIα) |
| specialization at physical points: C_b ≠ 0, regular denominators, unique common scale | FINDINGS 242 Q14 (C_T ≠ 0, Iα), 229 and 242 Q17 (C_D ≠ 0, Iβ, IIα) |
| guarded source coverage (every physical source on C) | FINDINGS 236 (guard loci), 242 (Q13 guards, coverage), with README Sections 1, 3, 9 quoted |
| exceptional and critical fibres | round 3 for Iα (FINDINGS 242 Q14), round 6 `critical.py` (FINDINGS 229, 242 Q17) |
| exclusion of the header factors, both reflected assignments | Iα/IIβ: FINDINGS 213; Iα/Iα, Iα/Iβ, Iα/IIα: FINDINGS 230; Iβ, IIα headers (R_d and F_2335, F_2301): FINDINGS 229 |
| generic rank four, pairing invertibility (h ≠ 0) | FINDINGS 236; [M] here |
| round-9 local rules; round-6 adjugate argument | FINDINGS 240; 229 and 242 Q16 |
| the identities' τ equals Section 9's τ; the exact verifier | FINDINGS 213, 236 |
| accepted-fibre counts | FINDINGS 213 (Iα), 229 (Iβ, IIα; recounted here) |
| plane membership (Sg ∈ W') for the trace | round 6 proof (FINDINGS 229, 242 Q16); source-independent |

New in this proposal and checked here only (check B is the second check): the scale bidegrees and the
isolated-intersection bound, the moment and node bidegrees, and the transfer of the round-9 lemma to Iα, Iβ, IIα.

## Reproduce

Laptop (each under 10 s, except `fibre_counts.py` with msolve, about 3 s per call):
`python3 code/degrees.py; python3 code/second_variant.py; python3 code/cmp_ia.py; python3 code/cmp_ia2.py;
python3 code/rows_r9.py; python3 code/res_nonzero.py; python3 code/bounds.py;
python3 code/fibre_counts.py STATE {c,x,y}; python3 code/identity_degrees.py FILE.gz` (the I-beta and
II-alpha identity files, 132 MB gzip each, were read on the workstation).
`python3 code/h_point.py STATE SEED` (under 5 s); `python3 code/on_curve_ia.py`.
