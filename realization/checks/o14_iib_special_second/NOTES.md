# Second exact computation for Lemma lem:iib-special (order 14, 24 stages, IIβ source curve)

Date: 2026-12-14. One agent; own code only. Task (from the realization supervisor): referee finding 5(d) of
`writeup/order14/drafting/review/REVIEW.md` says that each group of `tab:iib-special` (sec7_iib.tex) has only one
independent exact computation. Find, for each group, which earlier check computed it exactly, and supply a second
exact computation with own code. Verdicts and the per-group table: `CHECK.md`.

Labels: [X] exact computation over Q or a number field; [XH] computation modulo p = 1,000,003 on a whole residue
algebra with a valid lifting argument (simple point with invertible Jacobian, Hensel's lemma; a unit modulo p lifts to
a unit); [M] modulo a prime without lifting (evidence only); [P] argument; [Q] quoted (location given); [R] rerun of
someone else's code. Nothing in `cgpt/` was run or imported; ChatGPT's data files were read as candidate data
(supports and coordinates), and every property used was verified by our code.

## Summary of results

1. [Q: the CHECK.md and NOTES.md files of cgpt_o14_round10_a, cgpt_o14_round10_b, o14_qi_B2] Before this check, the transverse centres, the moment charts and the four arcs off
   the Newton groups had no exact computation by the team with its own code (only [M] samples in round10_b and [R]
   reruns in round10_a); q1, q6 and the z quartic among the Newton records had only [M]. The other groups had one
   exact team computation each (details in `CHECK.md`). The proof text of lem:iib-special says otherwise.
2. [XH] Transverse centres: all seven groups (4,999 places) recomputed with our own equations: places, orders, b;
   Σℓ = −196, Σk = 0, as in the table.
3. [X + XH] Moment charts: all ten subgroups (1,017 places): exact chart orders, modular simple systems with lifting;
   Σℓ = −9582.
4. [X] The four arcs (39 places) exactly over their number fields: v(h) = −15, −18, −21, 18, v(τ) = −2, 0, −2, 0;
   Σℓ = −621, Σk = 54.
5. [X] Origin group by an own scaling independent of C: 32 places, v(h) ≥ 36 and the other listed orders.
6. [XH + X + P] Zero-scale groups: 110 + 12 + 80 + 24 simple centres, the o-vectors by an exact derivative identity,
   permutation bounds 9, 11, 15; the two cubic groups exactly: v(h) = 10, v(τ) = 2, 3. Σℓ = 2398 (τ on the modular
   groups quoted).
7. [X] Remaining zeros of Δ: Res_k(C, Δ) exactly; its simple part is one irreducible factor of degree 264; Σℓ = 792.
8. [X] Newton groups: 59 of 78 records recomputed exactly with an own Puiseux implementation, own (D, c)
   recovery and own h, τ; all agree with round 10. The 19 records zeroX1-13 and inf1, inf4-8 were not finished.
9. [X] Recurrence families: 12 of the 90 Bpure places directly (v(h) = 3, v(τ) = 0); Aq 40 and Cq 20 place counts by
   our exact q tree. The rest not recomputed (see Open).
10. [X] Completeness inputs made exact: Res_X(C, E3), Res_X(C, n6), Res_k(C, Δ), lc_X(C), lc_k(C) and the top form of C,
    factored over Q; each agrees with the listed orders base by base (previously modulo a prime).
11. [X] Sums: with our own values where computed and the round-10 values elsewhere (marked [Q] in `logs/count_own.log`),
    Σℓ = −4883, Σk = 108 and all column sums of X, E3, n6, D, u, T, c, Δ vanish; our own values cover 6,864 of the 7,276 listed places (Σℓ = −4595 and Σk = 86 among them; the rest, 19 Newton records and most recurrence places, are quoted).

No error found in the lemma, its table or its completeness argument.

## Notation

As in sec6_bb.tex / sec7_iib.tex, with the round-10 names used in the logs: k = ϰ, X = χ, D = Ω₂, T = Ω₁, s = σ,
b or beta = φ, c = ξ, n_j = ν_j (primitive normalized moments), E3 = leading coefficient of the primitive node cubic
𝓔, u = υ (cofactor denominator), Delta = Δ, h = Ξ (the 6 x 6 determinant of `lem:bb-det`), tau = Ψ (reflected trace).
v(·) is the order at a place (normalized valuation of its local parameter). For a place: b = ℓ_P, p = k_P in
inequality (eq:iib-local), 3 v(h) - pol(tau) >= 3b - p. "Places" are geometric places of 𝒮 (conjugates counted).
C = 𝒞_IIβ(k, X), the round-8 plane curve (data file C.txt, SHA-256 46ae311d..., the digest enforced by round 10).

## 1. Own equations and controls (`code/base.jl`, `code/control_eqs.jl`, log `logs/control_eqs.log`)

[X] From sec6/sec7 only: the IIβ moments ν_j = α_j Λ(β) − β_j Λ(α) (sec7; raw content 1, so already primitive up to a
rational constant), the moment matrix (i! j!/(i+j+2)!) of prop:bb-plane(c) and the weights θ, f₁, Jf(1) derived
from it (θ = (54, −675, 3300, −7425, 7722, −3003) recomputed, an assertion), rows j = 2..6 of eq:bb-rows and row 1 of
eq:bb-row1, the cubic 𝓔 = det of rows 3-6 in (T, s, b, 1) (content (1/6) k⁶ X⁶ Δ removed), the cofactors of rows
4-6 (content k⁵X⁵ removed) and the two scale polynomials (rows 2 and 1 times u).

Controls [X]: (1) row 1 of sec6 equals the round-10 README form D r₀ − 2 r₁ − β n₁, and rows 2-6 equal
j D r_{j−1} − (j+1) r_j − β n_j identically; (2) on Δ = 0 (k = (4X³−9X²+5X)/(6X²−15X+10)): n_j = X^{j−1} n₁,
t = X u, s-numerator = 2u, β-numerator = 0, identically; Δ is irreducible; (3) every polynomial of the round-8 input
file `iib` (read as data) equals one of ours times a constant: E₀..E₃ (factor 1/207,360,000), the numerators of T,
s, β and u (−1/1,728,000), n₁..n₆ (1/120), Δ (1). So v(h) and all orders below use the same normalization as round 10
up to constants. (4) The transverse points verified below lie on C (`code/onC.jl`, `logs/onC.log`): C vanishes on
the ed, ns and ti supports for the layout "X-major" (line j·421 + i + 1 = coefficient of k^i X^j) and not for the
other layout. This links C.txt to our equations.

## 2. Transverse centres (`code/transverse.jl`, `logs/transverse.log`) [XH]

Candidates: the supports and coordinates of ChatGPT's `centres.json` (data). For each group, on the whole residue
algebra A = F_p[k]/(h), p = 1,000,003, h squarefree of the stated degree: all six of our rows and the boundary
equation vanish; the 7 x 7 Jacobian (rows + boundary, in k, X, D, T, s, β, c; inverse charts W = 1/D, β/D for di and
V = 1/T, s/T, β/T for ti, the missing coordinates solved from our rows) is a unit; dk along the germ (tangent with
d(boundary) = 1) is a unit; k, k−1 and all guards are units. Hensel's lemma gives one simple characteristic-zero point
per root of h, distinct for distinct roots, each a smooth germ on which the boundary function has a simple zero; the
germ lies on 𝒮 by the first-pivot rule quoted in the README ("k(k−1)XΔDTc nonzero on the punctured germ and the
opening varies") [Q]. Orders: a function that is a unit at the centre has order 0; one that vanishes on the whole
support has order 1 when its derivative along the germ is a unit (checked); pole orders of D, T, u in the inverse
charts from the degrees. dz, tz: rows 2-6 with D = 0 (T = 0) have a unit 6 x 6 Jacobian and do not involve c at the
centre; row 1 is a sextic in c with unit extreme coefficients and unit discriminant (6 distinct finite nonzero
scales), so the full Jacobian is block triangular and invertible [P, XH]. b by rule (i) (o_P = 0 since some n_j is a
unit and c is a unit; −max(0, −v(cT)) = −1 at ti), plus rule (ii) at di (cT and s regular, v(cD) = −1: +2).

| group | places | orders X E3 n6 D u T c Δ | b per place | README |
|---|---:|---|---:|---|
| ed | 1462 | 0 1 0 0 0 0 0 0 | 0 | same |
| uc | 1226 | 0 0 0 0 1 0 0 0 | 0 | same |
| ns | 423 | 0 0 1 0 0 0 0 0 | 0 | same |
| di | 418 | 0 1 0 −1 −2 0 0 0 | 2 | same |
| ti | 1032 | 0 0 0 0 1 −1 0 0 | −1 | same |
| dz | 21·6 = 126 | D order 1, others 0 | 0 | same |
| tz | 52·6 = 312 | T order 1, others 0 | 0 | same |

Contribution: 418·2 − 1032 = −196 [XH]. Separation (`code/sep.jl`, `logs/sep.log`): the seven k-supports are
coprime modulo p to the 17 base polynomials of the Newton, chart, recurrence and arc centres (k, k−1, k−2, 2k−3,
3k−5, 6k−5, the quadratics, cubics and quartics of p35, p45, p46, v, z, q, r, j, the s = 11 cubic, cn, ct), so the
lifted places are not at those centres; within the transverse groups the defining vanishing and the unit tests
separate them. Negative control (`code/control_neg.jl`): shifting one coordinate by 1 makes rows fail.

## 3. Normalized moment charts (`code/charts.jl`, `logs/charts.log`) [X, XH]

Exact part [X]: substitute the chart (k, X) = (5/6 + t, 3t/5 + t²y), (1 + t, −t + t²y), (3/2 + t, 2 + ty),
(k* + t, 5 − 3k* + ty) over Q(k*) with 9k*² − 23k* + 15 = 0, (y, 1/t), (1/t, y), (1/t, y/t) into n_j, E3, n6, u, Δ
and compute exact t-orders and leading coefficients as polynomials in (y, D, ...). Modular part [XH]: on each support
(candidate data from centres.json) the six rows with all moments divided by t^m vanish at t = 0, the 6 x 6 Jacobian in
(y, D or W, T, s, β, c) is a unit (one smooth germ with parameter t per root by the implicit function theorem over
the unramified extension of Z_p), T and c are units, D is a unit (finite subgroups) or W = 1/D = 0 with dW/dt a unit
(v(1/D) = 1 exactly, i-subgroups), and the leading coefficients of the minimal n_j, of E3, n6, Δ and of the u bound
are units (so m and those orders are exact; the Δ orders must be exact for step (5)). b = 6m, plus 2 in the
i-subgroups by rule (ii) (cT, s regular, v(cD) = −1).

| chart | places | m | X E3 n6 D u T c Δ | b | README row |
|---|---:|---:|---|---:|---|
| af | 54 | 2 | 1 2 2 0 1 0 0 0 | 12 | a1 |
| onef | 54 | 2 | 1 2 2 0 1 0 0 0 | 12 | a1 |
| bXf | 126 | 1 | 0 3 1 0 3 0 0 1 | 6 | bXr |
| r0f, r1f | 132 + 132 | 1 | 0 3 1 0 3 0 0 1 | 6 | bXr |
| xxf | 212 | −4 | −1 −6 −4 0 −7 0 0 −3 | −24 | xx |
| xxi | 70 | −4 | −1 −6 −4 −1 −9 0 0 −3 | −22 | xx + correction |
| kif | 185 | −4 | 0 −9 −4 0 −7 0 0 −1 | −24 | ki |
| kxf | 35 | −7 | −1 −12 −7 0 −11 0 0 −3 | −42 | kx |
| kxi | 17 | −7 | −1 −12 −7 −1 −13 0 0 −3 | −40 | kx + correction |

All agree with count.py's rows a1 (108), bXr (390), xx (282), ki (185), kx (52) and the 87 corrections. Sum:
108·12 + 390·6 − 282·24 − 185·24 − 52·42 + 87·2 = −9582 [XH]. In the ki and kx charts v(k) = −1; in xx and kx
v(X) = −1. Separation: xx supports avoid k = 0, 1; ki avoids X = 0, 1; kx avoids the slopes 0 and 3/2 (sep.jl);
bXf (unramified over the k-line) differs from the ramified Newton group bX2 at the same centre.

## 4. Remaining zeros of Δ (`code/deltares.jl`, `logs/deltares.log`; identities in `logs/control_eqs.log`) [X]

[X] Since Δ = kφ(X) − ψ(X) is linear in k, Res_k(C, Δ) = ±φ^420 C(ψ/φ, X), computed exactly: degree 1278 in X.
Squarefree decomposition and factorization over Q: multiplicity 1: one irreducible factor of degree 264;
multiplicity 6: 2X²−6X+5, 24X⁴−120X³+225X²−180X+50 and an irreducible nonic (15 X-values, the Bpure centres);
multiplicity 12: one irreducible octic 96X⁸ − 1032X⁷ + ... + 1000 (8 X-values, the Cpure centres; round10_b reported
degrees 2 and 6 for these modulo p, a splitting of this octic modulo that prime); multiplicity 36: X − 1;
132: X − 2 and 3X² − 7X + 5; 168: 4X − 5; 228: X. Check: 264 + 6·15 + 12·8 + 36 + 132·3 + 168 + 228 = 1278. So the
zeros of Δ at finite (k, X) off the listed centres are exactly 264 simple intersections (one place each, v(Δ) = 1),
which upgrades the modular count of round10_a and round10_b to an exact one, and the Δ column (listed orders −264,
positive listed orders 1014 at finite k) is confirmed exactly at the level of intersection numbers. The identities
modulo Δ (n_j ≡ X^{j−1} n₁, T ≡ X, s ≡ 2, β ≡ 0) are control (2) of Section 1 [X]; with row 2 they give
n₀ ≡ n₁/X and M ≡ 0 modulo Δ in all slots [P], hence b = 3 per order of Δ by rule (iii): 3·264 = 792.

## 5. Zero-scale branches of round 7 (`code/zeroscale.jl`, `logs/zeroscale.log`; cubics in `logs/arcs_zs.log`)

[XH] Candidates: round 7's `boundary.json` (data). With our rows at c = 0, on each residue algebra (110, 80, 12 and
24 points) all six rows vanish and the 6 x 6 Jacobian in (k, X, D, T, s, β) is a unit, so through each point passes
one smooth arc with parameter c (v(c) = 1); k, k−1, X, Δ, D, T, D−T, E3, u are units. Moment patterns: n₁..n₆ units
(110 and 12 groups); n₁ = 0 and n₂..n₆ units (80); n₁ = n₂ = 0 and n₃..n₆ units (24).
[X] Our rows satisfy: ∂/∂c at c = 0 is divisible by n₁; with n₁ = 0 the first c-derivative vanishes identically, and
with n₁ = n₂ = 0 the first and second. [P] Hence on the 80 group dz/dc = 0 at the centre and n₁ = O(c²); on the 24
group n₁, n₂ = O(c³). This gives the o-vectors (0,1,2,3,4,5), (2,1,2,3,4,5), (3,4,2,3,4,5) for v(U_j), U_j = c^{j−1}n_j.
[X] Minimum permutation sums over the rows U, M, ℓU, ℓM, HU, HM (own enumeration of the 720 permutations): raw
v(h) ≥ 9, 11, 15 (local 9, 5, 3), as in round 9/10. The τ orders on these arcs (positive, so p = 0) are quoted from
round 7 [Q: FINDINGS 232, checked twice]; not recomputed here.

Separation of the zero-scale groups (`code/sep2.jl`, `logs/sep2.log`) [XH]: at k, every base polynomial of the other
centres (17 of them) is a unit on the 110, 80 and 12 groups; on the 24 group the s = 11 arc cubic 6k³−9k²+k+1 is not
a unit (the shared base noted in the round-10 README), and there D − T is a unit while the s = 11 arc has
D = T = 1/2, so the places differ. The 110 and 12 groups differ by s (a unit, resp. zero).

## 6. Poles of k and X (`code/poles.jl`, `logs/poles.log`) [X]

Exact factorizations over Q: lc_X(C)(k) = const·(k−1)⁶·F₂₁₂·F₇₀, lc_k(C)(X) = const·(X−1)⁶·F₁₈₅, and the top form of
C (total degree 612) in y = X/k is const·y¹⁹⁴(2y−3)⁷⁸·F₃₅·F₁₇, with F₂₁₂, F₇₀, F₁₈₅, F₃₅, F₁₇ irreducible and reducing
modulo p to the xxf, xxi, kif, kxf, kxi supports of centres.json. So: X has 6 + 282 poles at finite k (k = 1: the
Newton groups one2, one3; the xx chart); over k = ∞ there are 324 sheets: 185 (ki) + 6 (X → 1: infX) + 3 (X/k → 0
with X → ∞: inf1) + 78 (X/k → 3/2: inf4-8) + 52 (kx). This replaces the modular resultant counts of round10_b
(Section 3, items 1-3) by exact ones.

## 7. Arcs at infinite scale off the Newton groups, and the s = 11 arc (`code/arcs.jl`; logs `logs/arcs_cn.log`, `logs/arcs_rest.log`, `logs/arcs_arc0.log`) [X]

Centres: the base polynomials and coordinates of round 10's cn.dat (degree 9) and ct.dat (degree 18) read as exact
data (rational coefficients), and for s = 11 the README's centre (6k³−9k²+k+1 = 0, X = 1−k, D = T = 1/2, β = −24).
Own scaled system: with v = 1/c and T = v^l a (l = 1, 5 on cn, l = 6 on ct), each row times the least power of v that
makes it polynomial (row 1: v^q, row 2: v^{q−l}, rows 3-6: 1), and for q = 5 the extra unknown η with n₆ = vη (and
the equation n₆(k, X) − vη = 0). The initial a (and η) are solved from the v = 0 system (a ≠ 0); we check
G(0, z₀) = 0 and an invertible Jacobian at v = 0 exactly over the number field (unique smooth germ with parameter v),
solve the series coefficient by coefficient to order 36 and verify the residuals, then compute h and τ with our own
code (`code/trace.jl`, from the definitions of sec6: f from its moments, φ = D_{ω₁}f + σf, Ũ = Ann(f, φ, Jf, Jφ),
H̃, T̃, L̃ = T̃H̃⁻¹, S̃, Ψ = det(tr(L̃S̃)I − tr(S̃)L̃)). For s = 11 the parameter is c (T finite).

| arc | places | v(n6) | v(T) | v(c) | other orders | v(h) | v(τ) | b | p | README |
|---|---:|---:|---:|---:|---|---:|---:|---:|---:|---|
| cn, l = 1 | 9 | 1 | 1 | −1 | X, E3, D, u, Δ: 0 | −15 | −2 | −15 | 2 | same |
| cn, l = 5 | 9 | 2 | 5 | −1 | 0 | −18 | 0 | −18 | 0 | same |
| ct, l = 6 | 18 | 0 | 6 | −1 | 0 | −21 | −2 | −21 | 2 | same |
| s = 11 (k = 1/2 and 3k²−3k−1 = 0) | 1 + 2 | 0 | 0 | 1 | 0 | 18 | 0 | 18 | 0 | v(h) = 18, v(τ) = 0 |

(b, p) = (v(h), max(0, −v(τ))) is rule (iv). Contribution of the three pole arcs: −135 − 162 − 378 = −675, p = 18 + 36 = 54.

## 8. Origin group (`code/origin.jl`, `logs/origin.log`) [X]

Own weighted scaling of our rows: k = r z³, X = kY, D = kd, T = kt, c = 1/(r z²) (so ck = z), parameter z. Each
row, cleared of c, divided by its exact power of z, gives at z = 0 the initial system. Rows 5 and 6 give
50(Y−2)r⁵Y²(6s+β−42) and 50(Y−2)r⁵Y²(7s+β−56), so s = 14, β = −42 (Y ≠ 0, 2, r ≠ 0). The other four rows are
r-, Y-power multiples of F₁..F₄ in (Y, d, t, R = r²), with F₁, F₂ affine in R and F₃, F₄ free of R. Exact elimination
over Q (resultants): R from F₁, then t, then d gives Y⁸(11Y²−21Y+9)²φ₁₆(Y) with φ₁₆ irreducible of degree 16. Over
Q(Y)/(11Y²−21Y+9) the unique candidate (d, t) fails F₂-F₄: no solution there. Over K = Q(Y)/(φ₁₆): d is the unique
common root (gcd of degree 1), t from F₄, R = −B₁/A₁ ≠ 0, all four equations hold, and the 6 x 6 Jacobian of the full
initial system in (Y, d, t, r, s, β) has a determinant whose norm from K[r]/(r² − R) to K is nonzero. So there are
exactly 2·16 = 32 simple centres, one smooth arc in z through each (implicit function theorem), with v(k) = v(X) =
v(D) = v(T) = 3 and v(c) = −2 (the arc is primitive since gcd(3, 2) = 1; the two signs of r give distinct places since
c³k² → 1/r). Formal z-orders (exact lower bounds along every arc): v(U_j) ≥ (6, 7, 8, 9, 7, 5); for the 36 entries
of h (columns U, M, ℓU, ℓM, HU, HM, all scaled by (r z²)⁵) the minimum permutation sum is 96, so v(h) ≥ 96 − 60 = 36;
v(E3) ≥ 9, v(n6) ≥ 15, v(u) ≥ 12, and v(Δ) = 3 exactly (leading coefficient −5(Y−2)r ≠ 0). This reproduces the
origin row of count.py (32 places, b = 36, orders 3 9 15 3 12 3 −2 3) by a route independent of the curve C. The order
of τ (2 on each arc, so p = 0) is quoted [Q: FINDINGS 237, 246]; not recomputed here. Our Puiseux run at (0, 0)
(Section 9) confirms that the remaining sheets there are exactly one edge factor of field degree 16 with
multiplicity 6 (96 sheets), which we did not follow.

## 9. Newton-polygon groups (`code/puiseux_own.jl`, `code/newton.jl`, `code/nfext.jl`, `code/series.jl`, `code/trace.jl`; logs `logs/newton/*.log`; comparison `code/compare_newton.py`, `logs/compare_newton.log`) [X]

Own implementation, not derived from the team's round-8/round-10 Puiseux code:
- Local polynomial: C(k* + t, X* + y) (or the reversed polynomials at k* = ∞, X* = ∞) over K = Q(k*), computed by
  Horner shifts truncated at t-order A = v_t(C(k*+t, X*)) + TPREC and y-degree μ₀ + DELTA (μ₀ the fibre multiplicity);
  the omitted y-terms are tracked as a valuation bound ("tail") that caps the precision after each step.
- Newton-Puiseux with Duval's rational substitutions t = ζ^v π^q, y = π^m(ζ^u + y₁) (uq − vm = 1), exact over number
  fields; factorization over number fields by Trager's norm method and adjunction of roots by primitive elements
  (`nfext.jl`: Nemo has no factorization over number fields); simple roots by Newton iteration whose final
  precision is certified by the residual (P(y) = O(π^w) and P'(y) a unit give the root to O(π^w)); every series
  carries an absolute precision, and an order is reported only when the leading coefficient is a known nonzero
  coefficient (otherwise "?>=n", a lower bound).
- On each branch (k(π), X(π)): D = the roots in L((π)) of the primitive cubic 𝓔 (unramified roots only); T, s, β
  = cofactors/u; rows 1 and 2 as polynomials in c with series coefficients; c = the roots in L((π)) of row 2 that
  also annihilate row 1 (D and c are rational functions on C, so on each place they are Laurent series in its
  local parameter over its field). Exactly one pair (D, c) passed on every branch analysed at sufficient precision (at
  too low precision the code reports "no unique (D, c)" or an unknown leading term, and those branches were rerun
  with more precision). All six rows then vanish to the working precision ("rows true", an internal control).
- v(h) by elimination with least-valuation pivots of the 6 x 6 matrix [U, M, ℓU, ℓM, HU, HM]; v(τ) with `trace.jl`.
- "places" = degree over Q of the field of the branch (geometric places, conjugates counted); "sheets accounted"
  = Σ places·e, compared with the fibre multiplicity.
Parameters per centre are in `jobs_parameters.txt` (columns: key, minimal polynomial of k*, X*, TRUNCN, TPREC, DELTA, analysis
precision ATRUNC, SKIPDEG = largest field degree followed). Field factors of larger degree are listed as SKIPPED.

Results [X] (`logs/compare_newton.log`; one line per ChatGPT record with the matching branch of ours): 59 of the
78 records of round 10 agree exactly with our branches (number of places, ramification, the ten orders, v(h), v(τ)),
including q1 (degree-20 field), oneX1 (degree-32 field), the z quartic, q6, zero2 (v(h) = 90) and zero7 (v(h) = 75);
none disagrees. For q4, q5 and zero6 our v(τ) is only a lower bound at the precision used (≥ 6, ≥ 5, ≥ 0), which
already shows τ regular there, as the lemma needs (p = 0, b = v(h)). Not finished in the time available:
the 13 records at (0, 5/4) (zeroX1-13) and the 6 at (∞, ∞) (inf1, inf4-8) (see "Open"). Where a centre was run twice at different precision (zero, oneX, two, bX) the values
agree. At every finished centre all sheets are accounted for: Σ places·e over our branches plus the sheets of the
factors not followed equals [Q(k*):Q] times the fibre multiplicity (b 24, g 24, infX 6, one 3, two 38, twoX 19,
z1, z2, z3 6, p35 2·9, p36 6, p45 3·9, p46 2·6, v 4·3, z 4·4, pure 2X²−6X+5: 2·6; bX: 6 + 126 (the bXf chart, one
factor of field degree 126, unramified, so distinct from the ramified bX2); oneX: 68 + 32; zero: 78 + 96 (origin);
q: 2·98 = 196 = q2/q4/q5 3·4·2 + q6 10·2 + q7 6·2 + q1 20 + Aq 40·2 + Cq 20·2, where Aq and Cq are single factors of
field degrees 40 and 20 with ramification 2, confirming their place counts 40 and 20 exactly).

Recurrence families at the pure centres: at X* a root of 2X²−6X+5 (k* = K(X*)) the fibre has 6 sheets per centre and
one branch over a field of degree 12: 12 places, e = 1, orders X E3 n6 D u T c s β Δ = 0 0 0 0 1 0 0 0 0 1, v(h) = 3,
v(τ) = 0 [X]: exactly the Bpure row (u 1, Δ 1, b = 3) for these 12 of the 90 Bpure places, now by rule (iv) without
the construction of recurrence.md. At the other pure centres (fields of degree 24, 54 and 48) and at the j centre (fields up to degree 72; run with fields up to degree 24) the runs were stopped unfinished after 40-110 min.

## 10. Completeness: exact column resultants (`code/colres.jl`, `logs/colres.log`) [X]

Exact Res_X(C, E3) (degree 4818) = const · k⁹⁶⁰ (k−1)³⁴² (6k−5)¹⁰⁸ (2k−3)³⁹⁶ (9k²−23k+15)³⁹⁶ (6k²−15k+10)⁹⁸
(18k³−39k²+25k−3)⁴⁸ · F₁₈₈₀ with F₁₈₈₀ squarefree and equal modulo p to the product of the ed (1462) and di (418)
supports. Exact Res_X(C, n6) (degree 2844) = const · k¹³⁸⁸ (k−1)¹⁰⁸ (k−2)¹⁵⁷ (6k−5)¹⁰⁸ (2k−3)¹⁸⁰ (3k−5)⁴⁸
(9k²−23k+15)¹³² p35⁹ p45⁹ v¹² z¹² (cn base)³ · G₄₂₃, with G₄₂₃ squarefree and equal modulo p to the ns support (the
cube matches v(n6) = 1 + 2 on the two cn arcs).
These are the intersection numbers of C with E3 = 0 and n6 = 0 at finite k, base by base; they agree with the sums of
the listed positive E3 and n6 orders (round10_b had them modulo 1,000,003). With Section 4 (Δ) and Section 6 (poles of
k and X) all four resultant checks of round10_b are now exact.

## Reproduction (workstation; Julia 1.10, Nemo 0.57.2 environment copied into `env/`; single-threaded, memory capped)

Data folder: `iib`, `centres.json` → `centres.txt` (`code/json2txt.py`), `cn.dat`, `ct.dat`, round 7's
`boundary.json` → `boundary.txt` (`code/bnd2txt.py`), and C.txt (SHA-256 46ae311d...). Then, from the folder:

    julia --project=env code/control_eqs.jl data/iib          # equations and controls
    julia --project=env code/transverse.jl data/centres.txt   # ~1 min
    julia --project=env code/charts.jl data/centres.txt       # ~5 s
    julia --project=env code/control_neg.jl data/centres.txt  # negative control
    julia --project=env code/sep.jl data/centres.txt data/cn.dat data/ct.dat
    julia --project=env code/onC.jl data/centres.txt data/C.txt
    julia --project=env code/zeroscale.jl data/boundary.txt;  julia --project=env code/sep2.jl data/boundary.txt data/cn.dat data/ct.dat
    julia --project=env code/arcs.jl;  julia --project=env code/arcs.jl rest;  julia --project=env code/arcs.jl arc0;  julia --project=env code/arcs.jl zs
    julia --project=env code/origin.jl                        # ~1 min
    julia --project=env code/deltares.jl data/C.txt;  julia --project=env code/poles.jl data/C.txt data/centres.txt
    bash code/lanes2.sh CPU JOBFILE                            # Newton centres (lines as in jobs_parameters.txt), logs/newton/KEY.log
    python3 code/compare_newton.py checks.log logs/newton logs/classification_newton.txt > logs/compare_newton.log
    python3 code/count_own.py logs checks.log logs/classification_newton.txt > logs/count_own.log

Costs: transverse 45 s; charts 3 s; arcs 6-30 min each (degree-9 and -18 fields, 36 orders); origin 1 min;
deltares 1 min; Newton centres from 1 min (z1) to about an hour per centre (zero: 54 min), dominated by exact
arithmetic in number fields of degree 6-16 at series precision 30-160; peak resident memory below 15 GB per job.

## Open, costs, and what was not done

- Newton centres not finished: (0, 5/4), records zeroX1-13: the run with t-precision 312 crashed after 78 min at its 24 GB virtual-memory cap (a memory-limited failure; `logs/newton/zeroX.log`); (∞, ∞), records inf1 and inf4-8: stopped unfinished after 109 min (9 GB resident). Each is a single exact computation of the same kind as the
  finished ones (own Puiseux + own D, c + own h, τ); the cost is exact arithmetic in number fields at series precision
  100-300 (the fibre multiplicities there are 132 and 133): neither branch search finished in 1.3-1.8 hours of one
  core (9 GB resident). Estimated cost: several core-hours each with a memory cap of 48-64 GB. These records keep one
  exact team computation (round10_b, and qi_B2 for zeroX1, zeroX5).
- Recurrence families: our direct computation covers 12 of the 90 Bpure places (field of degree 12, 56 min);
  Aq, Cq (direct h and τ), Aj, Bj, Cj, Cpure and the other 78 Bpure places were not recomputed directly. The other pure centres (fields of degree 24, 54 and 48) and the j centre (fields up to 72) are
  estimated at several hours to days each with this code. At q, following the Cq leaf (field of degree 20,
  ramification 2) together with q1 ran out of memory at the 32 GB cap (`logs/newton/qhi.log`); a second attempt with
  Cq alone was stopped unfinished after 15 min (`logs/newton/qCq.log`); Aq (field of degree 40) was not attempted. Their place counts are now
  confirmed by our exact q tree (third time, after qi_B2 and round10_b); the determinant savings of recurrence.md
  remain checked as arguments [P] by round10_a and round10_b only.
- Memory-limited failures (for the high-memory list): the zeroX centre (segmentation fault in GMP at the 24 GB
  virtual-memory cap, after 78 min), the q centre with fields up to degree 20 followed (std::bad_alloc at 32 GB), and two
  first attempts (oneX with the degree-32 field and bX with the degree-126 chart field followed, 24 GB) that were
  then done by restricting the followed field degrees. No core files were left.
- τ on the modular zero-scale groups (110, 12, 80, 24 branches) and on the origin arcs is quoted (F232, F237, F246).
- The membership of the germs in 𝒮 uses the first-pivot rule of the README [Q] (checked in F232, F237); the curve C
  itself is quoted (lem:src-IIb, F237, F247).
