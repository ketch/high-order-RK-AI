# Third check of lem:iib-special (order 14 / 24 stages, IIβ source curve): independent exact computations

Date: 2026-12-14. One agent, own code only: Python 3.13 with NumPy and SymPy, own exact number-field and
Laurent-series arithmetic (`code/series.py`), msolve (Homebrew build from current source) used only to *find*
candidate solutions modulo p. Nothing in `cgpt/` was run or imported; ChatGPT's data files (`centres.json`,
`cn.dat`, `ct.dat`, the chart table and the arc description in `bb/round10/README.md`) were read as candidate data
and every property used was verified with our code. The code and logs of `o14_iib_special_second`, `o14_qi_B2`,
`cgpt_o14_round10_a/b` were not read; `o14_iib_special_second/CHECK.md` was read only after the results below were
final (comparison in `CHECK.md`).

The workstation was unreachable (ssh timeout) for the whole session; everything here ran on the laptop.

## Labels

[X] exact computation over Q or a number field; [XH] computation modulo p = 1,000,003 on the whole residue algebra
with a lifting argument (below); [M] modulo a prime only (not used as proof); [P] argument; [Q] quoted (location
given).

**Lifting argument for [XH]** (kind (iii) of sec8_verification.tex). The algebra is A = F_p[x]/(h) with h
squarefree. A tuple of elements of A that satisfies a square polynomial system with p-integral coefficients
identically in A, with Jacobian determinant a unit of A, gives one solution modulo p at each of the deg h geometric
points of A; each lifts by Hensel's lemma to a unique solution over an unramified extension of Z_p, which is an
isolated point of the system, hence algebraic over Q. Distinct residues give distinct lifts, and an element that is
a unit of A does not vanish at any lift. All polynomials entering the modular computations have integer
coefficients (`polys.json`, the blow-up systems after removing rational contents) or denominators dividing 30
(chart substitutions), so they are p-integral.

## Notation (write-up → here)

ϰ → k, χ → X, Ω₂ → D, Ω₁ → T, σ → s, φ → b, ξ → c, ν_j → n_j, υ → u, Ξ, Ψ as in the write-up. The local
parameter of a branch is t (or v = 1/c, or ε); v(·) is the order at a place; ℓ, k_p as in lem:iib-local.

## Equations (derived from the write-up, `code/model.py`, `code/eqs.py`)

- [X] θ = (54, −675, 3300, −7425, 7722, −3003) recomputed as v M⁻¹ with M_ij = i! j!/(i+j+2)! and
  v_i = 1/((i+1)(i+2)) (prop. bb-plane(c), eq. bb-theta).
- [X] Moments of sec. 7: ψ_j, 𝖺_j, 𝖻_j, Λ and n_j = 𝖺_jΛ(𝖻) − 𝖻_jΛ(𝖺) (degrees ≤ 4 in k and X); gcd(n_1,…,n_6) = 1;
  n_j ≡ X^{j−1} n_1 mod Δ for j = 2..6.
- Rows: with m_j(f) = c^j n_j and r_j := m_j(φ)/c^j = jT n_{j−1} − (j+2−s) n_j, n_0 = Σθ_j c^j n_j,
  r_0 = Σθ_j c^j r_j, the six rows are j D r_{j−1} − (j+1) r_j − b n_j = 0 (j = 1..6). [X] Rows 2..6 are
  identical to eq. (bb-rows) and row 1 is identical to eq. (bb-row1) (with f₁ and Jf(1) written through M⁻¹).
- [X] Rows 3–6 are linear in (T, s, b, 1); their determinant is a cubic in D with content
  1200 X⁶k⁶·Δ (so the pure factor Δ is part of the content, as sec. 7 states); E_0..E_3 below are the primitive
  coefficients. The 3x3 minor of rows 4–6 in (T, s, b) is u with content 200 X⁵k⁵, removed; T, s, b = Tn/u,
  sn/u, bn/u (polynomial numerators after the same content is removed).
- Ξ and Ψ (`code/xipsi.py`) are computed from their definitions with polynomials in t: B(p,q) = ∫₀¹p(t)q(1−t)dt,
  K as in lem:set-K, f from its moments, φ = (t−ω₁)f′ + ω₁f₁K′ + s f with ω₁ = 1 − cT, φ_* = φ + (2−s)f;
  Ξ = det[B(Jf,·), B(Jφ_*,·), B(f,·), B(φ_*,·), H(·,f), H(·,φ_*)](t¹..t⁶)/c⁶; Ũ = Ann(f, φ, Jf, Jφ);
  L̃ = T̃H̃⁻¹; S̃g = tg′ + g − (L̃g)′ + (L̃g)₁K′; S̃ is read in the basis of Ũ through H (on the curve S̃Ũ ⊂ Ũ);
  Ψ = det(tr(L̃S̃)I − tr(S̃)L̃).

**Controls.** [X] Ξ from the definition equals the moment-coordinate determinant of lem:bb-det (rows y, z, Σy, Σz,
Σ₂y, Σ₂z with the special first entry of Σ₂) at three random rational points (`code/test_xi.py`). [X] Algebra
arithmetic agrees with SymPy (multiplication, inverse, determinant) and a zero divisor is detected
(`code/test_alg.py`). Our rows (with our cofactors) vanish identically at all candidate points of ChatGPT that we
verify (4,634 transverse centres, which carry the 4,999 places, the 1,017 chart centres and the arc centres): this is the control that our
equations cut out ChatGPT's curve (we have no copy of the plane curve C_IIβ itself, so the control is on points,
not a coefficient comparison). Every group has a negative control: the same check with X replaced by X + 1 (or the
coordinate T + 1 in the charts, z + 1 in a blow-up) is rejected (`logs/*perturbed*.log`). On every arc the four
functionals vanish on S̃g to the computed precision (a check of the branch and of L̃).

**Membership in the source curve.** As in the write-up and in round 10, a smooth germ of the six rows on which
k(k−1)XΔ·D·T·c is nonzero off the centre and the opening (k, X) varies lies on the source curve; this coverage
statement is quoted [Q] (first-pivot proof, `cgpt/order14-24/bb/README.md`, sec6 lem:src-IIb; FINDINGS 247). We
check the hypotheses (guards units at the centre or of positive order only at the centre, opening varies).

## A. Transverse centres (`code/transverse.py`, `logs/A_transverse.log`) [XH]

Candidate data: centres.json (h(k) and coordinates in F_p[k]/h). For each group, in A = F_p[k]/(h):
h squarefree of the stated degree; the six rows and the boundary equation vanish (own charts: di uses I = 1/D,
b/D; ti uses J = 1/T, s/T, b/T; missing linear unknowns are solved by us); the 7x7 Jacobian is a unit (dz, tz:
rows 2–6 and the boundary have a unit 6x6 Jacobian and a zero c-column at D = 0 resp. T = 0, and row 1 is a sextic
in c with unit leading and constant coefficients and unit discriminant, so 6 simple scales per centre); the tangent
components dk, dX generate the unit ideal (opening varies; dk is a unit in all five non-zero-scale groups);
k, k−1, X, Δ, c, D, T (off the boundary), E₃, u, n₆ (off the boundary) are units; n_1..n_6 generate the unit ideal
(o_p = 0); the q and j recurrence bases and 2X − 1 are units (separation from Aq, Aj, ...).

| group | places | orders (X, E3, n6, D, u, T, c, Δ) | ℓ per place (rule) | Σℓ |
|---|---:|---|---:|---:|
| ed | 1462 | (0,1,0,0,0,0,0,0) | 0 (i) | 0 |
| uc | 1226 | (0,0,0,0,1,0,0,0) | 0 (i) | 0 |
| ns | 423 | (0,0,1,0,0,0,0,0) | 0 (i) | 0 |
| di | 418 | (0,1,0,−1,−2,0,0,0) | 2 (ii) | 836 |
| ti | 1032 | (0,0,0,0,1,−1,0,0) | −1 (i) | −1032 |
| dz | 21·6 = 126 | (0,0,0,1,0,0,0,0) | 0 (i) | 0 |
| tz | 52·6 = 312 | (0,0,0,0,0,1,0,0) | 0 (i) | 0 |

Total 4,999 places, Σℓ = −196. Orders: the boundary function is a local parameter (unit Jacobian); at di
E₃ = −I(E₂ + E₁I + E₀I²) with E₂ a unit and u = D²(u₂ + u₁I + u₀I²) with u₂ a unit; at ti T = Tn/u with Tn a
unit and u = 0.

## B. Normalized moment charts (`code/charts.py`, `logs/B_charts.log`) [X + XH]

Chart substitutions (k, X)(t, y) from the round-10 table (definitions). [X] For each chart the normalizing power
t^m and the leading normalized moments N_j(y) are computed exactly over Q (over Q(k_*) for r0f, r1f, with
9k_*² − 23k_* + 15 = 0, reduced exactly), and so are the t-orders and leading coefficients of X, E₃, n₆, Δ and u.
[XH] On each candidate support (F_p[y]/h): the six rows with N_j vanish at t = 0, the 6x6 Jacobian in (y, D or
I = 1/D, T, s, b, c) is a unit, T, c (and D) are units, the N_j generate the unit ideal (o_p = m), every leading
coefficient is a unit (so all listed orders are exact), and in xxi, kxi the t-derivative of I along the branch is
a unit (v(1/D) = 1). The two roots of the k_* quadratic modulo p are both used (r0f and r1f), so both conjugates of
Q(k_*) are covered.

| chart | places | m | X | E3 | n6 | Δ | u | D | ℓ = 6m (+2) | Σℓ |
|---|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|
| af | 54 | 2 | 1 | 2 | 2 | 0 | 1 | 0 | 12 | 648 |
| onef | 54 | 2 | 1 | 2 | 2 | 0 | 1 | 0 | 12 | 648 |
| bXf | 126 | 1 | 0 | 3 | 1 | 1 | 3 | 0 | 6 | 756 |
| r0f | 132 | 1 | 0 | 3 | 1 | 1 | 3 | 0 | 6 | 792 |
| r1f | 132 | 1 | 0 | 3 | 1 | 1 | 3 | 0 | 6 | 792 |
| xxf | 212 | −4 | −1 | −6 | −4 | −3 | −7 | 0 | −24 | −5088 |
| xxi | 70 | −4 | −1 | −6 | −4 | −3 | −9 | −1 | −22 | −1540 |
| kif | 185 | −4 | 0 | −9 | −4 | −1 | −7 | 0 | −24 | −4440 |
| kxf | 35 | −7 | −1 | −12 | −7 | −3 | −11 | 0 | −42 | −1470 |
| kxi | 17 | −7 | −1 | −12 | −7 | −3 | −13 | −1 | −40 | −680 |

Total 1,017 places, Σℓ = −9582 (the 87 places of xxi, kxi carry the rule-(ii) correction +2 and u lowered by 2).
All orders are exact (the round-10 table gives the u entries as lower bounds; they are attained).

## C. The four arcs (`code/arcs.py`, `code/arcs_run.py`, `logs/C_arc_*.log`) [X]

Own charts: v = 1/c and T = v^l a (l = 1, 5, 6); for l = 1, 5 also n₆ = vη with the equation n₆(k,X) − vη = 0.
Each row (multiplied by v¹² resp. v⁶) is divided by its exact v-adic order; at the candidate centre (cn.dat for
l = 1, 5, ct.dat for l = 6: k, X, D, s, b in Q[k]/(base)) the missing a and η are solved by us from the leading
equations (a factor a is divided out for solving only). The s = 11 arc: parameter c, centre X = 1 − k, D = T = 1/2,
s = 11, b = −24 over k = 1/2 and over 3k² − 3k − 1 = 0 (6k³−9k²+k+1 = (2k−1)(3k²−3k−1)). [X] Base polynomials
irreducible over Q (degrees 9, 9, 18, 1, 2); the leading system vanishes at the centre and its Jacobian is invertible
over the number field; the branch is solved order by order exactly; Ξ and Ψ as exact Laurent series.

| arc | field degree = places | v(T) | v(n6) | v(c) | other orders | v(Ξ) = ℓ | v(Ψ) → k_p | Σℓ | Σk |
|---|---:|---:|---:|---:|---|---:|---:|---:|---:|
| l = 1 (cn) | 9 | 1 | 1 | −1 | X, E3, D, u, Δ, s, b: 0 | −15 | −2 → 2 | −135 | 18 |
| l = 5 (cn) | 9 | 5 | 2 | −1 | 0 | −18 | 0 → 0 | −162 | 0 |
| l = 6 (ct) | 18 | 6 | 0 | −1 | 0 | −21 | −2 → 2 | −378 | 36 |
| s = 11 | 1 + 2 | 0 | 0 | 1 | 0 (k − k₀ has order 3) | 18 | 0 → 0 | 54 | 0 |

Totals Σℓ = −621, Σk = 54 (rule (iv)). The opening varies on every arc (k − k₀ has order 1, 2, 1, 3).
Precision used: 19 coefficients (l = 1, 5), 21 (l = 6), 30 (s = 11); the S̃g ∈ Ũ residuals vanish to the computed
precision. The l = 6 run took about 10 minutes on one laptop core (0.1 GB).

## D. The other zeros of Δ (`code/pure_system.py`, `code/pure_verify.py`, `logs/D_pure_crossings.log`) [XH, X, P]

A route different from the resultant Res_k(C, Δ). On Δ = 0 the rows hold identically on the surface
Π = {Δ = 0, T = X, s = 2, b = 0, n₀ = n₁/X} (D, X free), so a place of the source curve with Δ = 0 is a point where
the curve leaves Π. Blow-up coordinates: k = (4X³ − 9X² + 5X + t)/(6X² − 15X + 10) (so Δ = t), D = X(1+z),
T = X + tW, s = 2 + tF, b = tB, c = y/X, n₀ := n₁(1+tH)/X together with Yeq: X·Σθ_j c^j n_j − n₁(1+tH) = 0.
[X] With this n₀ every row vanishes at t = 0 identically, so rows = t·G; the system G₁..G₆, Yeq at t = 0
(7 equations in X, z, y, W, F, B, H; Yeq(t=0) = n₁(Σθ_j y^j − 1)) is computed exactly; its contents
(X⁶, X⁹, X¹⁰, X¹¹(X−1)(4X−5), ...) are units at the places counted. msolve (modulo p, discovery only) finds 264
solutions with X separating. [XH] In F_p[X]/(m), deg m = 264, m squarefree: the seven equations vanish, the 7x7
Jacobian is a unit, and X, X−1, X−2, 4X−5, 6X²−15X+10, 3X²−7X+5, z, 1+z, y, k, k−1, n₁, n₆, E₃, u are units. By the
implicit function theorem each of the 264 lifted centres is the origin of exactly one smooth germ of the six rows
with Δ = t as local parameter: 264 distinct places with v(Δ) = 1 and all of X, E₃, n₆, D, u, T, c units (so none
of them is a listed place: no listed group has this order vector). [P] On these germs T − X, s − 2, b, n_j −
X^{j−1}n₁ and Xn₀ − n₁ are O(t), so z ≡ 0 modulo t and rule (iii) gives ℓ = 3 per place: 792.
This agrees with the number 264 obtained from the column sums (the listed Δ orders sum to −264, so the unlisted
zeros of Δ have total order exactly 264; we exhibit 264 distinct simple ones). The same 264 were found a second
time with the generic blow-up code of group F (`blowup_run.py pure A`).

## F. Recurrence families (`code/blowup.py`, `code/blowup2.py`, `code/blowup_run.py`, `code/f_orders.py`, `logs/F_recurrence.log`) [XH, X, P]

Same method as D at the centre sets where the moments satisfy n_j = n₁r^{j−1}L_j, jL_{j−1} = (j−S)L_j: on these
the rows hold with T = r, s = 2+S, b = 0 (D free) and with D = T = r, b = −(1+S)a (a free). [X] At the j centre
(X = 1/2, 18k³−39k²+25k−3 = 0, irreducible) r and S are derived by us from n₂/n₁ and n₃/n₂ and the recurrence holds
for j = 2..6: r = (36k²−63k+45)/17, S = (−252k²+492k−230)/17 (equal to the formulas of recurrence.md). Pure: r = X,
S = 0. Coordinates D = r(1+z), T = r(1+w), s = 2+S+a, b = −(1+S)a + b′, c = y/r, n₀ := n₁(L₀+h)/r with the
equation Yeq; the scalings of the cases A, B, C of recurrence.md are used as an ansatz (A: (w,a,b′,h) = t(W,F,B,H),
λ = 1; B: (z,w,b′,h) = t(Z,W,B,H), λ = 1; C: a = 1/ε, t = ε², z = ε((S+2)w + εl), b′ = εB, h = εH, (λ, μ) unknown).
Each row is divided by its exact order; where its leading term is a multiple of that of Yeq the multiple is
subtracted (an invertible change of the system). The result is a square system in 7 unknowns (8 with k_j); msolve
finds the solutions modulo p (discovery); [XH] in the residue algebra the equations vanish, m is squarefree, the
Jacobian (with the cubic for k_j) is a unit and the guards (y, z, 1+z, a, w, 1+w; X-guards for pure) are units.

| family | places (this check) | table | orders computed here |
|---|---:|---:|---|
| Aj | 72 | 72 | v(E3) = 1 [XH+X] |
| Bj | 36 | 36 | v(E3) = 1, v(u) = 1 [XH+X] |
| Cj | 18 | 18 | v(E3) = 2 [XH+X]; v(u) ≥ 3 [X+P] |
| Bpure | 90 | 90 | v(Δ) = 1, v(u) = 1, E3 unit [XH+X] |
| Cpure | 48 | 48 | v(Δ) = 2, E3 unit [XH]; v(u) ≥ 3 [X+P] |

[X] identities used for the orders: E₃(k_j, 1/2) = 0, u(k_j, 1/2, r) = 0, sn(k_j, 1/2, r) = ∂_D sn(k_j, 1/2, r) = 0
in Q(k_j); u(K(X), X, X) = ∂_D u(K(X), X, X) = sn(K(X), X, X) = ∂_D sn(K(X), X, X) = 0 with K(X) the root of Δ in k.
[P] In the C families s = 2+S+1/ε has order −1 and sn has order ≥ 2 (double root at D = r, opening moved by ε²), so
v(u) = v(sn) − v(s) ≥ 3. The orders of Ξ and Ψ at these places and the savings ℓ = 3, 3, 2, 3, 2 of recurrence.md
were **not** recomputed (fields of degree up to 90; not feasible in pure Python on the laptop).

## E. Newton records zeroX1–zeroX13, inf1, inf4–inf8: not done

Not attempted: these need Newton–Puiseux trees at singular centres of C_IIβ (or an equivalent local analysis of the
six rows with nested weighted blow-ups) and were memory-heavy in the earlier check; the workstation was unreachable.

## Reproduction

From `code/`: `./run_checks.sh` (about 3 minutes on one core; logs in `../logs/`, msolve files in `../work/`).
The l = 6 arc: `python3 arcs_run.py l6 21` (about 10 minutes) and `python3 arcs_run.py l6 8` (coordinate orders).
`blowup_run.py pure A` reproduces the 264 with the generic code but msolve then needs about 2 GB; the main route
`pure_system.py` + `pure_verify.py` needs 0.2 GB. Inputs: `cgpt/order14-24/bb/round10/{centres.json, cn.dat,
ct.dat}`. `code/polys.json` is generated by `eqs.build_polys()` from `model.py`.

## Resources

Laptop only (workstation unreachable). All runs single-threaded. Exceptions to the 1-minute / 1-GB guideline: the
l = 6 arc (about 10 minutes, 0.1 GB, niced); two exploratory msolve runs of the pure-A system with an unfavorable
variable order (2.3 and 4.2 GB peak for about 30 s each). No job failed at a memory cap.
