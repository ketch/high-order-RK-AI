# Check A of the A2 one-end chart exclusions (order 14, 24 stages, ChatGPT's case split)

Date: 2026-12-13. One checker (AI agent, "checker A": arguments and reproduction); a second checker (B) works
independently. Not peer reviewed, not formalized.

**Claim checked.** `cgpt/order14-24/README.md`, Section 10.3 and item 3 of Section 10 ("A2. Both ends lie on the
regular or the common-quartic component of ordinary II-beta F2"), resting on `interior/README.md` (Branch 3, the
opening equations, finiteness) and `interior/end_checks/README.md` (certificate table: 19 of 20 one-end charts
excluded in branch 3, the remaining chart ordinary II-beta F2), with the code in `interior/` and
`interior/end_checks/` and the log `interior/checks.log`.

**Version checked.** Copy of `cgpt/order14-24/` taken 2026-12-13 08:21 (+03); SHA-256 of all 313 files in
`src_manifest.sha256` (the folder is not under version control; one file outside the A2 material,
`bb/round7/compare.py`, changed between two snapshots a few seconds apart and the manifest is the second one). The
workstation copy was made from the same files (checksums compared). Nothing in `cgpt/` was edited.

**Labels.** [P] re-derived by hand here; [X] exact computation (own code or rerun); [M] modulo a prime only;
[R] ChatGPT's program rerun by me; [Q] quoted, not checked here (location given); [H] heuristic.

**Notation** (as in the READMEs). One end of a pair is described in normalized time t (opening scale c = c_4 = 1)
by opening parameters (a, b) (I-alpha: a = d, b = N_1; I-beta: a = x, b = d; II-alpha: a = k, b = N_1; II-beta:
a = k, b = x; exceptional II-beta: a = k on a fixed base point, b = the coordinate of [u:v]), the distinguished
quintic h and the cofactor quartic q spanning the opening plane V = U_5(9), the pencil coordinate lambda with
f = h + lambda q, the physical scale c != 0 and the physical common middle node w (w != 0, 1). Q(f) =
[f, tf, t^2 f, Jf, tJf, J^2 f] (7 x 6, coefficient rows t^1..t^7), M_j its signed maximal minors, K = t - 27t^2 +
225t^3 - 825t^4 + 1485t^5 - 1287t^6 + 429t^7 the end polynomial, Phi(c) = sum_j K_j M_j c^(j-1) the scale sextic.
E_0..E_5 are the coefficients of K(ct)/c in the basis Q(f), H = E_0 E_4^2 - E_1 E_3 E_4 + E_2 E_3^2.
B(f, g) = int_0^1 f(t) g(1-t) dt. u = the opposite sextic (B(x^j, u) = psi_j, psi the physical normal of Q(f)).
"Division test": u must be divisible by t' - (1-w); the quotient is the only possible partner g. A "place" is a
prime p with a simple root of the relevant irreducible polynomial modulo p (a degree-one prime of its number field).

## 1. Verdict

**The claim holds, given the quoted inputs of Section 8: in A2 with independent central columns, every chart other
than ordinary II-beta F2 is excluded at one end over every field of characteristic zero, and inside ordinary
II-beta F2 the isolated pencil bases and the listed slices are excluded, so both ends lie on the regular curve of
bidegree (48,29) or on the common-quartic cubic of bidegree (3,3) [P, X, R, Q].** I found no mathematical error.
Every step that turns a modular computation into a characteristic-zero statement is one of eight mechanisms
(Section 3), each valid as used. No chart is settled by a finite-field search alone. Corrections (documentation
only, none affects the conclusion) are in Section 9; the main one: the "one-end checklist" linked from README
Section 10.3 (`bb/round7/a2.md`) does not exist. (Supervisor, 2026-12-13: this is not correct; `bb/round7/a2.md` exists. ChatGPT added it at 08:22, after this check copied the folder. It is an index to `interior/end_checks/`, not a new audit.)

| Step | Verdict |
|---|---|
| (S) The A2 one-end system: variables (a, b, lambda, c, w); flag, tail, scale and node equations; division test for the partner | **Correct** [P], given README Sections 1, 6, 7 [Q, checked twice] and the opening classification [Q] |
| (C1) The 20 charts (10 openings x 2 flags) cover all ends of A2 with independent central columns | **Correct** [P, X] (exceptional points recomputed, Section 5) |
| (E) 19 charts excluded at one end in A2 (table, Section 4) | **Correct** [P] for every case split; certificates rerun [R]; key identities and the compact-curve residue table recomputed with own code [X, M] |
| (C2) Remaining chart = ordinary II-beta F2; its isolated pencil bases and slices excluded in A2; the remaining ends are on the (48,29) regular curve or the (3,3) common-quartic cubic, which are the two components to which round 4 applies its cuts I and Q | **Correct** [P, R]; the necessity of the cuts I and Q is quoted [Q] |
| Independent finite-field sweep of all 20 one-end systems at 48 primes 23-317 (own code from the README definitions), with p-adic lifting of every F_p point that passes the partner test | **Consistent** [M]: all lifted passes in excluded charts have a nonzero characteristic-zero division remainder (Section 6.3) |
| Reproduction: ChatGPT's one-end chart programs rerun | **Reproduced** [R], Section 7 |

## 2. The A2 one-end system (interior/README.md "Branch 3"; README Sections 6-7)

[P] In A2 the two central stages 12, 13 share the node w and the central edge a_{13,12} is nonzero (Section 6
[Q]). With independent central columns at an end, Section 7 gives rank Q(f) = 6, deg f = 5 and f_1 f_5 != 0 [Q].

1. **Scale.** The six columns of Q(f) vanish through stage 11 and dim T_7(11) = 6, so they span U_7(11), which
   contains K. In normalized time this is Phi(c) = 0; Phi is a nonzero polynomial of degree <= 6 because some M_j
   is nonzero and every K_j is nonzero. Correct.
2. **Node identity.** The four columns (t-w)f, t(t-w)f, (t-w)Jf, J^2 f vanish through stage 13 (common node; the
   two-stage strictly lower block has square zero), are independent by hypothesis, and dim T_7(13) = 4, so they
   span U_7(13), which contains K. Writing K(ct)/c = (E_0 + E_1 t + E_2 t^2) f + (E_3 + E_4 t) Jf + E_5 J^2 f
   (unique, rank six) and W = w/c, membership is equivalent to E_0 + E_1 W + E_2 W^2 = 0 and E_3 + E_4 W = 0
   (checked symbolically, `code/identities.py`), and these imply H = 0 whether or not E_4 = 0. The exported
   circuit (`interior/systems.py`, branch A2) uses all five-column minors of [the four columns, K(ct)/c] and the
   open four-column rank condition, which is the same condition. E_0 = 1/f_1 != 0, so at most two nodes per scale.
3. **Partner.** The reflected end has node 1 - w; (t' - (1-w))g spans T'_6(13) (dimension 1 by the Section-1
   formula, since F'_7 has no pivot beyond 10), its physical support (stages 1..11) is disjoint from that of
   T_7(11) (stages 12..24), and the lengths add to 13. Hence v -> B(v, (t'-(1-w))g) kills U_7(11) and is the
   unique normal psi up to scale; the representing u in V_6 is unique (nondegenerate pairing), so u is
   proportional to (t'-(1-w))g. A nonzero remainder of u at t' = 1 - w excludes the end; otherwise g is recovered
   and must satisfy the eight central moments, B(Jf, g) != 0 and g_1 g_5 != 0 (Section 6), and the eight opposite
   opening tests (Section 6, "Excluding the ten orbits"). I checked [X] that B(K, t^j) = 0 for j = 1..6,
   K'(0) = K(1) = 1 and that the first row of the inverse pairing matrix is -56(7-j)K_j; the inverse pairing matrix
   is integral (so the residue computation of u needs no division).
4. **Opening equations** (interior/README "The opening equations"). I re-derived [P]: rank three of the first
   four state columns on a true end (a combination supported on coordinate five would kill h, but h_5 != 0); so
   the raw cofactor vector is nonzero and with h spans V; f = h + lambda q loses only the quartic q (degree <= 4,
   inadmissible); F4 is V = <f, tf'> (the bare-f coefficient vanishes since f_1 != 0; dimension count), giving the
   3 x 3 minors of [h, q, tf']; genuine F2 gives (t-G)q in <f, tf, Jf> for some G, and both alternatives (Jf
   coefficient zero or not) give the 5 x 5 minors of [h, q, th, tq, Jf]; J^2 q lies in U_7(11) in both flags, giving
   det[Q(f), J^2 q] = 0, of degree <= 5 in lambda. I checked symbolically [X] that the three opening rows kill h in
   all four ordinary states (with N = pA - eP in beta).

Thus the A2 one-end system of `branch3.json` (scale, second_integral, opening minors, node_identity; open groups
scale, linear_term, quintic_term, rank_six, quartic_line, independent_four, w, 1-w) is a correct set of necessary
conditions, and the division test is a correct necessary condition on its solutions [P].

## 3. Mechanisms that turn residue computations into characteristic-zero statements

All certificates in the 19 excluded charts are built from the following steps. In each, "place" means a prime
p >= 1009 and a simple root of an irreducible polynomial over Q (or over the number field of the base) modulo p,
which gives an embedding of the number field into an unramified extension of Q_p (Hensel's lemma, no monicity
needed). All constants used (K_j, factorials up to 13!, 1/2, the integral inverse pairing matrix) are p-units.

| # | Mechanism (where used) | Why the characteristic-zero conclusion follows | Verdict |
|---|---|---|---|
| M1 | **Scale test** `fiber.scale_test`, `orbits.check_shape`: at a place of an orbit with rank six, Phi of full degree 6 with unit constant term, gcd(Phi, H) = 1 in F_p[c] (H from a residue-invertible six-row pivot) | The orbit point embeds with integral coordinates; the pivot determinant is a unit, so E_i and H are integral and reduce to the residue ones; Phi made monic has integral roots; Res(Phi, H) = lc^m prod H(c_i) reduces to the residue resultant computed with the formal degree of H, which is nonzero (gcd 1, lc(Phi) a unit). So H(c_i) != 0 for every root, i.e. no scale passes the node identity. The H computed with a different pivot is also a necessary condition, so the choice of pivot is immaterial | valid [P] |
| M2 | **Division residual** `rational.check_place`, `plane_fibres.lift_b`, `good_fibre.scale_fibre`, `vertical_end.orbit`: all residue roots (c, w) of gcd(Phi, H) and the node equations are linear and each fails monic division | Unit leading and constant scale coefficients make every scale root c integral; W is integral because E_4 or E_2 is a unit at the candidate (the code returns "inconclusive" otherwise); the lifted u is integral with the residue u as reduction; a char-0 solution has u(1-w) = 0, whose reduction would vanish. Every characteristic-zero solution over the orbit reduces to one of the tested residue pairs | valid [P] |
| M3 | **Central moments / eight opposite prefixes** (`check_place`; A2 outcomes in the excluded charts are all M1/M2, see Section 7) | As in branch 1 and 2 checks: integral partner with unit outer coefficients, Macaulay matrices of full rank at the place (README Section 6) | valid [P, Q] |
| M4 | **Projection to the base by resultants** (`planes.partition`, `fixed.projection`, `slices.decompose`, `rational.solve_family`, `norms.norm_factors`) | A common finite root forces a resultant with formal degrees to vanish even if leading coefficients drop; pseudo-division identity l^e P = SQ + UR gives Res up to known factors (re-derived from the stated formula) | valid [P] |
| M5 | **Removal of contents and pivots** (`rational.package`, `coupled_projection.coupled`, `scale_projection.project`) | Content of the seven raw minors: rank < 6. Content of the five Cramer numerators: cannot vanish at a solution with nonzero pivot, because K has linear coefficient 1 and J^2 f has none. Factors of the Cramer pivot and of the content of H are restored and tested separately (`pivot.factors()`, `critical = lc(Phi) * content(H)`) | valid [P] |
| M6 | **Exact large projections** (`scale_projection`, `norm_interpolation`, `central_*`): Res_c(Phi, H) of bidegree (312,180) and its u-resultant with the (11,7) curve by integer interpolation at 4165 points with the degree bound 4164 and exact division | Degree bound 11*180 + 7*312 = 4164 [P]; interpolation of an integer polynomial at one more point than its degree is exact; the proposed boundary product is verified to divide every sample over Z | valid [P]; rerun [R] |
| M7 | **One place suffices for an irreducible orbit** | The solution set over the orbit is Galois-stable; a point over one root embeds in Q_p-bar via the place; excluding all residue candidates at one place excludes every conjugate | valid [P] |
| M8 | **Fixed-normal pencils** (`constant_plane.verify`, II-beta F2 bases of degrees 10 and 3) | After removing the common degree-5 factor (rank < 6 there) the physical normal is constant in lambda (exact division over the base field); gcd(Phi, Res_w(remainder, 2 x 2 moment minors)) = 1 at a place with unit Phi ends and unit top coefficient of u; the resultant is computed over Q[c] and then reduced, so a char-0 common root (c, w) would give a residue common root | valid [P] |

Nowhere is emptiness inferred from the absence of F_p-rational points.

## 4. The 20 charts in branch 3 (A2)

Charts are numbered as in `openings.json`. "Rerun" refers to Section 7; all reported outcomes were reproduced.
Every exclusion below is labelled [P, X] in the README; I agree with that label (exact projections and
factorizations over Q or a number field, hand case splits, and places used through M1-M8).

| Chart, flag | System and decomposition | Certificate (A2) | What it proves | Verdict, how checked |
|---|---|---|---|---|
| 0 I-alpha, F4 | Flag + tail on (a, b): one dominant curve linear in b (rational family), plus vertical slice d = -1 and isolated points (`planes.partition`) | Res_c(Phi, H) on the family: one tested irreducible factor of degree 21, place (1009, 793): the only residue (c, w) = (373, 632) fails division (M2, M4, M5); slice d = -1 has no admissible shape | no A2 end in this chart | **Excluded** [P]; rerun [R] |
| 0 I-alpha, F2 | (t-G)h = B(tf - 2Jf) with h = J[t^2(t-1)^2] (I re-derived: lowest two degrees force the bare-f coefficient to 0 and D = -2B); f_j = b(j+1)(h_j - a h_(j+1))/(j-1); tail det[Q(f), J^2 h] = b^3 times one factor, linear in b | Family on (12a^4 - 25a^3 + 11a^2)b - 36a^3 + 54a^2 + 6a - 12 = 0: factor of degree 174 at (1009, 47): residue (111, 78) fails division; degree-1 factor: no residue candidate | no A2 end | **Excluded** [P]; the F2 identity and the tail factorization recomputed [X] (`identities.py`); rerun [R] |
| 1 I-beta, F4 | Dominant family linear in b; extra rational family at x = 1/2; verticals x = 1, 1/2, 2x^2 - 2x - 1 = 0, x = 2; x = 0, 1 forced f_1 = 0 | Main factor 123 at (1009, 470): (454, 793) fails division; family at x = 1/2: factor 45 at (1019, 240): (254, 12) fails division; isolated vertical point: M1 at (1009, 2, 555); degree-1 factors: no candidate | no A2 end | **Excluded** [P]; boundary identities recomputed [X]; rerun [R] |
| 1 I-beta, F2 | x = 0, 1, 1/2 by boundary identities; otherwise the F2 identity (t-G)h = Btf + D_0 Jf with h = t^2(t-1)^2(t-x) (h_1 = 0), d eliminated by F(f) = f'(1) + d f_1 = 0; cases B != 0 nonresonant (compact (11,7) curve in (x, u)), B = 0 and resonances u = -r-1 (`flag_limits`), pivot base and isolated points (verticals) | Exact Res_c(Phi, H) (312,180), outer projection of degree 4164; main factor 1263 at (1013, 448): only residue (u, c, w) = (897, 955, 782) fails division; pivot/content factors 15 and 14 (M1/M2); seven vertical slices (M1/M2 per orbit); flag-limit factors (M1) | no A2 end | **Excluded** [P]; x = 1/2 identities (minor 560(1-s)(1+9s lambda), tail 3z^2(1-z)/560) and x = 0, 1 recomputed [X]; residue row reconstructed with own code, unique residue (c, w), remainder 941 != 0 [M]; rerun [R] |
| 2 II-alpha, F4 | Dominant family linear in b; verticals 6k^2-15k+10, 2k-1, 3k^2-3k-1, 3k-5 | Main factor 171 at (1033, 824): (514, 764) fails division; isolated vertical point M1 at (1009, 338, 220); degree-1 factor: none | no A2 end | **Excluded** [P]; rerun [R] |
| 2 II-alpha, F2 | Boundary 6k^2 - 15k + 10 = 0: F_j = k^j, N(f) = f'(k) + (b-1) f_1 forces b = 1 and rank 2 (recomputed [X]); otherwise (j+1+u) f_j = (j+1)(h_j - G h_(j+1)) (re-derived [P]); B = 0 and resonances r = 1..4 (r = 5 impossible: h_5 != 0) in `flag_limits`; fixed II-alpha cubic 18k^3 - 39k^2 + 25k - 3 with a free pencil | Main factor 1275 at (1009, 58): only residue (387, 55, 49) fails division; factors 14, 12 (M1/M2); the free pencil: norm factor 270 at (1013, 2): (201, 777) fails division, factors 3, 3 (M1); flag-limit factors of degrees 3, 11, 2, 6, 8, 7 (M1, outcomes []) | no A2 end | **Excluded** [P]; residue row reconstructed with own code [M]; rerun [R] |
| 3 II-beta, F4 | F4: h = alpha f + beta theta f. beta = 0: f proportional to h, F(theta h) = 0 gives x = R/D (recomputed [X]); resonance mu = -r: r = 1 gives x = 0, e = 0, N = pA kills f_1; r = 5 impossible; r = 2,3,4: x = q_(r-1)/q_r (recomputed [X]), f_r from F(f) = 0 (`euler.py`); nonresonant: (j+u) f_j = h_j, x from F(f) = 0, then N(f) = N(Jf) = 0: compact (11,7) curve | Euler cases: factors of degrees 4, 7, 7, 8, 7, each M1 (outcomes []); main compact factor 1257 at (1009, 170): only residue (542, 109, 53) fails division; factors 14, 10 (M1/M2); ten vertical slices (M1) | no A2 end | **Excluded** [P]; residue row reconstructed with own code [M]; rerun [R] |
| 3 II-beta, F2 | Flag pairs are d_i (m, n) with m, n coprime; chart n != 0: regular curve (48,29); gcd of the d_i: cubic (3,3) (free pencil, common quartic); isolated pencil bases of degrees 10, 3, 2 in k | Not excluded (the chart that survives); see Section 5 | -- | **Open, as stated** |
| 4, 5 exc. II-beta (3/2, 2), [u:v] = [b:1], [1:b]; F4 | Over the base: flag consistency gcd and tail in b; F4 pencils excluded by the Euler argument | shape orbits of relative degree 2: M1 at (1009, 506, 370) and (1009, 506, 39) | no A2 end | **Excluded** [P]; base points recomputed [X]; rerun [R] |
| 4, 5 F2 | Same; F2 pencil bases linear in b, tail factored in lambda | orbits 12 and 3: M1 at (1009, 506, 139)/(1013, 508, 287) and (1009, 506, 196)/(1013, 508, 53) | no A2 end | **Excluded** [P]; rerun [R] |
| 6, 7 exc. II-beta 9k^2 - 23k + 15 = 0, x = 5 - 3k; F4 | as above, over the quadratic field | orbit 3: M1 at (1013, 878, 291) / (1013, 878, 369) | no A2 end | **Excluded** [P]; rerun [R] |
| 6, 7 F2 | as above | orbits 14 and 3: M1 at (1013, 878, 494)/(1013, 878, 56) and (1013, 878, 162)/(1013, 878, 503) | no A2 end | **Excluded** [P]; rerun [R] |
| 8, 9 exc. II-beta (5/6, 0); F4 | as above | orbit 1: M1 at (1009, 169, 194) / (1009, 169, 983) | no A2 end | **Excluded** [P]; rerun [R] |
| 8, 9 F2 | as above | orbit 7: M1 at (1013, 845, 674) / (1013, 845, 759) | no A2 end | **Excluded** [P]; rerun [R] |

Remarks on the case splits [P].
- *Rational families* (`planes.partition`): the (a, b)-plane is covered by (i) the components of the gcd of the
  consistency/tail relations and of the pivot n, each treated with its own pivot, their pivot zeros projected to
  vertical slices; (ii) isolated common zeros of the residual relations, projected by pairwise resultants. Each
  vertical slice is re-solved from the original equations over Q[a]/L (`slices.decompose`): pivot charts are taken
  in order with all earlier pivots zero, so every b is covered; points where all pivots vanish are inconsistent,
  pencils (F4: excluded by the Euler argument, which I re-derived: an Euler-invariant plane is spanned by two
  monomials and then t^2 f, tJf, J^2 f span at most two powers, rank <= 5), or have f_1 = 0. Factors stripped
  before testing are only opening boundaries, the raw-cofactor content (rank of the state columns < 3), the
  current pivot (handled in the next chart) and f_1 f_5 = 0. The family parametrizations (b linear in the curve,
  numerator and denominator coprime) are valid on the whole curve.
- *Compact curves* (`compact_open`, `flag_limits`, `euler`, `coupled_fibres`): the cases B != 0 / B = 0 / resonant
  / proportional are exhaustive. Each a-value reached by the curve and a scale/node solution is a root of the
  outer projection S = Res_u(C, R), of Res_u(C, lc(Phi) * content(H)), of the pivot base Res(R, D), of the
  residual projection, or of a flag-limit factor; factors of degree <= 4 and all fixed values go to the original
  chart (`vertical_end.vertical`), the rest are tested at a place with C of full u-degree (so every u above the
  place is integral) (M2, M7). In the I-beta F2 chart the slices x = 0, 1, 1/2 are the boundary identities.
- *Exceptional charts* (`orbits`, `slices.decompose` with the exceptional chart): the six charts cover [u:v] in all
  of P^1 at the three base points (I recomputed: Res_x(e, p) in II-beta has, besides k and k - 1, exactly the
  factors 2k - 3, 6k - 5, 9k^2 - 23k + 15, with x = 2, 0, 5 - 3k respectively; in I-beta Res_d(e, p) =
  x^3(2x^2 - 6x + 5)/60 and e, p have no common zero).

## 5. Completeness and the surviving components

**(C1) The 20 charts cover A2 with independent central columns** [P, X, Q]. At each end of A2 the opening is of
type A with one of the states I-alpha, I-beta, II-alpha, II-beta [Q: opening classification, including the
gamma-P4 caveat of README Section 1]. In alpha the rows (F, jF, N) are explicit with N_1 = b free; in beta
N = uA + vP with ue + vp = 0 is either the ordinary [p : -e] or, where e = p = 0, any [u:v] (charts 4-9; I-beta
has no such point [X]). The flag is F4 or genuine F2 (README Section 7 [Q]). The opening plane is spanned by h and
the cofactor quartic q (Section 2, item 4), and the omitted pencil point q is inadmissible. The open conditions
used to cut the charts (k != 0, 1 in II; d != 0 in I; raw cofactor nonzero; c f_1 f_5 != 0; rank six; four
independent central columns; w != 0, 1) are all consequences of the setting. The A2 scalars per end are exactly
(a, b, lambda, c, w); the other end is the same system with w replaced by 1 - w (reflection), and a one-end
exclusion holds for every w, so it excludes every partner, in any chart.

**(C2) Inside ordinary II-beta F2** [P, R, Q]. `exceptional_f2.bases` verifies that every flag pair is d_i (m, n)
with m, n coprime, so off {m = n = 0} and off the common zeros of the d_i the quintic is n h - m q, and the tail
has exactly one admissible factor, the **regular curve** of bidegree (48,29); the gcd of the d_i is the cubic of
bidegree (3,3), on which the opening plane contains q_* = t(t-1)(t-k)(t-x) (I recomputed [X]: the stage-seven row
kills q_* identically and gcd(N(q_*), N(Jq_*)) is k^3 x^2 (k-1) times exactly this cubic), so every admissible
quintic there is (t - z) q_*: the **common-quartic component**. The remaining common zeros project to three
isolated pencil bases, with k of degree 10, 3 and 2 and x rational in k. In A2:
- the degree-2 base has a nonzero tail determinant: finite lambda, factors of degree 6 and 1 tested (M1/M2) [R];
- the degree-10 and degree-3 bases have identically zero tail: the fixed-normal argument M8 excludes them at
  (1009, 358) and (1013, 411) [R];
- regular-curve slices x = k, 1, 1/2, 0 and k = 1/2 (`coincident.py`) and common-quartic slices z = k, x, 1, 1/2
  and the roots of the cubic tail (`free_slices.py`) are excluded [R];
- the stage-nine Hankel faces are excluded on both components (`hankel_faces.py`) [R]; H != 0 for the shifted
  stage-eleven row (`evaluation_normal.py`) [R]; J_4 = 0 forces f proportional to h (excluded by scale tests) or
  the common-quartic component, where the three-point test excludes it in A2 (`distinguished.py`,
  `three_atoms.py`) [R].

So the possible ends are the points of ordinary II-beta F2 on the regular curve or on the common-quartic cubic, with
genuine F2, J_4 != 0 and H != 0. Round 4 (FINDINGS 215) uses at such ends the degree-69 cut I (whose derivation in
end_checks/README "One univariate opposite-prefix test" needs exactly genuine II-beta F2, H != 0 and J_4 != 0) and,
on the common-quartic component, the cut Q of round 3; its three assignments (CQ/CQ, CQ/regular, regular/regular)
cover every pair of such ends. The necessity of I and Q was quoted, not checked, by both round-4 checks
(`o14_round4_a`, `o14_round4_b`) and is quoted here too [Q]. Within that proviso, **the surviving chart is exactly
the two components used in round 4** [P].

## 6. Independent computations

### 6.1 Exact identities [X] (`code/identities.py`, `logs/identities.log`; SymPy 1.14, about 20 s on the laptop)

All written from the README formulas, without cgpt code: B(K, t^j) = 0 and the inverse pairing row; node identity
<=> the two E-equations, which imply H = 0; the opening rows kill h in all four states; I-beta x = 0 (N a multiple
of the first-coefficient functional), x = 1 (N_1 = d, N_j = -j(j-1)/2 up to scale), x = 1/2 (basis h, r, minor
560(1-s)(1+9s lambda), tail 3z^2(1-z)/560); II-alpha boundary; I-alpha F2 identity and tail factorization (b^3 times
the stated linear factor); II-beta F4 proportional x = R/D (R, D coprime) and resonant x = q_(r-1)/q_r; the
common-quartic cubic; the exceptional points of II-beta and the absence of exceptional points in I-beta.

### 6.2 The compact-curve residue table [M] (`code/verify_table.py`, `logs/verify_table.log`)

For the three rows (I-beta F2, II-alpha F2, II-beta F4) of the table in end_checks/README, my own code rebuilds the
shape from (p, k, u) (solving the linear node equation from the stage rows), confirms that the remaining row
equation(s) and the tail determinant vanish modulo p, enumerates **all** residue scales and nodes satisfying the
one-end A2 equations at that (k, u), finds exactly the tabulated (c, w), and finds a nonzero division remainder
(941, 509, 658). This confirms the residue data, not the exact projections.

### 6.3 Finite-field sweep of all 20 one-end systems [M] (`code/fp_sweep.py`, `code/summarize_sweep.py`, `logs/sweep/`)

Own implementation of the one-end A2 system from the definitions (Section 2): for a prime p it enumerates every
opening (a, b) in F_p^2 in each state (beta: ordinary row, and every [u:v] where e = p = 0), both flags, every
lambda solving the flag equations (all lambda on pencils), and every c in F_p^*, w in F_p minus {0, 1}, then applies the
division test, g_1 g_5 != 0, the eight central moments and the coupling. Controls: on ChatGPT's planted F_17 pair
(interior/checks.log) the partner code recovers the planted g exactly; two of my one-end solutions at p = 23 were
converted to ChatGPT's coordinates and satisfy all equations and open groups of the exported `branch3.json`
circuit.

Results (`logs/sweep_summary.log`, primes 101-317, 41 primes; `logs/sweep_small_summary.log`, primes 23-47):

| State, flag (charts) | one-end shapes (flag + tail + rank) | one-end A2 solutions (scale + node) | fail division | other partner failures | pass division, moments and coupling |
|---|---:|---:|---:|---:|---:|
| I-alpha F4 (0) | 8381 | 50 | 49 | 0 | 1 (p = 107) |
| I-alpha F2 (0) | 8179 | 25 | 25 | 0 | 0 |
| I-beta F4 (1) | 16644 | 78 | 76 | 0 | 2 (p = 163, 167) |
| I-beta F2 (1) | 8101 | 41 | 41 | 0 | 0 |
| II-alpha F4 (2) | 8179 | 44 | 43 | 1 central moment | 0 |
| II-alpha F2 (2) | 16295 | 84 | 83 | 1 central moment | 0 |
| II-beta F4 (3, and exceptional 4-9) | 8213 | 25 | 25 | 0 | 0 |
| II-beta F2 (3, and exceptional 4-9; the open chart) | 32507 | 175 | 173 | 1 central moment | 1 (p = 179) |

(Rows count ordinary and exceptional II-beta together; only two one-end solutions over all primes were on
exceptional [u:v] charts, both failing division.) At the small primes 23-47 the passes were: II-alpha F2 at p = 23
(the same quintic also lies in II-beta F2 there) and II-beta F2 at p = 23, 41 (three), 47; everything else fails.
So the sweep exercises every chart (hundreds of one-end solutions), and nearly every one-end A2 solution fails the
division test, in the excluded charts and in the open chart alike, as the README's mechanism predicts.

Interpretation [M, H]. An F_p-point passing the division test can be the reduction of a characteristic-zero point
whose remainder is divisible by p. To decide this for each pass, `code/hensel.py` lifts the F_p one-end point
p-adically (Newton on a square subsystem with nonsingular Jacobian mod p, then all one-end equations evaluated
mod p^6) and computes the p-adic valuation of the division remainder at the lifted point.

Results (`logs/lift_passes.log`, `logs/lift_passes_small.log`): every pass in an excluded chart (I-alpha F4 at
107, I-beta F4 at 163 and 167, II-alpha F2 at 23) lifts to a one-end A2 solution over the p-adic integers (all
one-end equations vanish mod p^6, f_1 f_5 a unit) whose division remainder has p-adic valuation 2, 1, 1 and 1
respectively: the characteristic-zero point fails the division test, and the F_p pass is an accident of reduction,
as the claimed exclusion requires. The passes in the open chart behave the same way (valuation 1 at p = 41, 47,
179; one point at p = 23 is singular for the square subsystem and was not lifted). Controls: ten one-end solutions
that fail division mod p lift with remainder valuation 0 (two more, at small primes, are singular for the square
subsystem), and the lifted points satisfy every one-end equation to
the working precision. This is [M] evidence; no characteristic-zero one-end solution passing the division test
was found in any of the 19 excluded charts.

## 7. Reproduction

**7.1 ChatGPT's one-end programs** [R]. `code/run_endcharts.sh` runs, on a copy, every command of
`interior/run_all.sh` up to and including the comparison of the regenerated factor files (systems, finiteness
certificates, exceptional charts, fixed pencils, deletion controls, tableau controls, all of `end_checks/`), i.e.
everything except `last_pair/run_checks.sh`. Workstation, one core, memory cap 16 GB (systemd scope), Python 3.12.3
with **SymPy 1.14.0** (an existing venv used read-only; the system SymPy 1.12 breaks `curves.py`, as noted by
`o14_branch2_a`), FLINT 3.6.0; the wall-time budgets of `end_checks/limited.py` multiplied by 3 (its 820 MiB
resident cap unchanged).

- All 41 steps passed except the two tableau controls `../tableaux.py` and `stored.py`, which need repository
  files outside `cgpt/` (`realization/one_more/order12/{exact_modp,build_exact,reduced_exact}.py` and the
  stored methods). With those files copied next to the workstation copy they pass (`logs/ws/tableaux_run.log`,
  about 1.5 s); every one of their output lines occurs in `checks.log` after renaming `s25_p14_realization_*` to
  the older names `s25_p14_*` (same residuals).
- Total wall time 30 min (1,796 s summed over steps). Peak resident memory 427 MB (`coupled_fibres.py IIa`; the
  largest values sampled by `limited.py`: 418, 381, 351 MiB for the three compact curves). The three
  `coupled_fibres.py` runs took 333 s (I-beta F2), 424 s (II-alpha F2) and 438 s (II-beta F4), more than their
  unscaled 285 s budgets (ChatGPT's log: 168, 211, 213 s): the unmodified runner would stop there on this machine.
- Comparison with `interior/checks.log` (`code/compare_log.py`, `logs/compare_log.log`): apart from runner lines,
  timing lines and the two tableau-control tracebacks, every line of the rerun occurs in `checks.log` except one
  list of "remaining original verticals" printed in a different order (same set, checked) and the three
  "right-end double-node cubic" lines, which carry the current stored-method file names (same residuals).
  Conversely every line of `checks.log` up to the central-cover step occurs in the rerun, up to the same renaming.
  In particular all branch-3 outcomes of Sections 4-5 (places, residues, "division residual", "both scale gcds
  are units") are reproduced exactly, and the regenerated factor files equal the archived ones.

**7.2 Own computations.** `identities.py` (laptop, 20 s), `verify_table.py` (laptop, 2 s), the sweep at 41 primes
101-317 (workstation, seven single-threaded processes, about 40 min in total, under 100 MB each) and at 23-47
(laptop, under 1 min), `lift_passes.py` (laptop, under 1 s per point).

## 8. Quoted inputs

| Input | Source | Checked elsewhere? |
|---|---|---|
| Tight cuts, dimensions of T_k(s), K, pairing, types A/B | README Section 1 | Yes, twice (`o14_casesplit_a`, `o14_casesplit_b`) |
| A2 structure (common node, nonzero edge, columns (3), eight central moments, coupling), dependent-column exclusion | README Section 6 | Yes, twice (same) |
| Rank six and degree five at an end with independent columns; F2/F4 dichotomy | README Section 7 | Yes, twice (same) |
| Opening classification (states, stage-seven and stage-nine rows, faithfulness; gamma and d_4 = 4 excluded) | README Sections 1, 11; `realization/one_more/order14_proof/NOTES.md` Section 4; `order14_proof5/NOTES.md`; `realization/checks/order16_end/CHECK.md` Section 3 | Yes, except the gamma-P4 caveat (two primes, README Section 1) |
| Eight opposite opening tests at a degree-one place | README Section 6 | Yes (casesplit checks; `o14_branch1_b`) |
| Necessity of the cuts I (degree 69) and Q (common quartic) at the surviving ends | end_checks/README "One univariate opposite-prefix test", `round3.md` | No (quoted by `o14_round4_a/b` as well) |

## 9. Corrections and remarks (documentation; no effect on the conclusion)

1. README Section 10.3 links a "one-end checklist" `bb/round7/a2.md` that does not exist in the folder. The chart
   list is in `interior/end_checks/README.md` (its table). (Supervisor, 2026-12-13: this is not correct; `bb/round7/a2.md` exists. ChatGPT added it at 08:22, after this check copied the folder. It is an index to `interior/end_checks/`, not a new audit.)
2. end_checks/README, first table: the rows are per opening, while "19 charts excluded" counts opening x flag; the
   table is consistent with that count (10 x 2 = 20, one open), but the row "4-9" stands for twelve charts. A
   sentence saying so would help.
3. The README labels of the one-end certificates are [P, X]; that is fair, but the conclusion also rests on the
   quoted opening classification and on README Sections 6-7, and the hand-off to round 4 on the quoted necessity of
   the cuts I and Q. The Section 10 item 3 could say "given the opening classification and the cuts of round 3/4".
4. Reproduction: SymPy >= 1.13 is needed (the README says so); the tableau controls `../tableaux.py` and `stored.py`
   need repository files outside `cgpt/` (`realization/one_more/order12/*.py`, `search/solutions/s25_p14_*`).
5. `rational.check_place` labels any `None` from `partner.opposite` as "division residual"; `opposite` also returns
   `None` when the rank or the scale equation fails at the residue. In the uses here the scale equation holds at the
   residue root and rank six was checked just before, so the label is correct, but the code relies on that.
