# Check: attainment round 2 (orders 10 and 9: entries, targets, the order-9 route)

Date: 2026-12-17. Independent statement check following `brief_attcheck2.md`. I wrote no proofs for the project.
Labels: [X] exact computation (Python `Fraction`s, sympy Sturm counts, or `spancheck.py` without a prime),
[I] interval arithmetic (mpmath `iv`), [N] numerical (mpmath, digits stated), [L] Lean, compiled in a scratch copy
on the workstation, [P] argument by hand, [Q] quoted (location given).

Files checked (md5 at the time of the check): `RKShort/Attain/Spec10.lean` (5f438e53…), `Spec9.lean` (99504299…),
`Main10.lean` (ac994bb6…), `Main9.lean` (99256987…), `CertStepanov10.lean` (bfa1ee86…);
`data/stepanov15_order10.txt` (be9e5e3b…), `data/moenius13_order9_tower.json` (54ecdaed…),
`data/moenius13_order9_16_embeddings.json` (131e99e2…); `RKBound/Witness/Data/Tower.lean` (47ddf46f…),
`Data/Tableau.lean` (48b68faf…), and `RKBound/Witness/{Defs,Arith,Tableau,Cover,RealPoint,Main,Final}.lean` read.
Paper: M. Stepanov, ETNA 63 (2025) 609–626 (`literature/stepanov-2025.pdf`), Sec. 5.

Script: `lean/notes/short/attain/check_spec_entries2.py` (mine). It imports none of the project's generators or
converters (`gen_spec.py`, `gen9.py`, `conv_stepanov.py`, `wit_gen.py`); it parses the Lean sources and the data
files itself. Run from the project root: `python3 -I lean/notes/short/attain/check_spec_entries2.py` (all parts,
4.4 s, 110 MB on the laptop; exit 0 = all checks pass; it printed "RESULT: ALL OK"). Parts: `entries10 num10 entries9
num9 witness neg10 neg9 mutate`, and `spaninput=FILE`, which writes the Spec10 tableau, as parsed, as a
`spancheck.py` input.

**Overall verdict.** No problem found. The entries of `Spec10.lean` and `Spec9.lean` are exactly those of the data
files; the real tableaux have the stated orders and fail at the next order; the five targets say what
`ATTAIN_PLAN.md` says and none is vacuous or weakened; the Witness development uses exactly the JSON's tower and
tableau, and `order9`, `point9`, `least9` follow from it as planned. `least10`, `stepanov10_order`, `least9`,
`order9`, `point9` compile and use only the standard axioms (item 6).

## Item 1. Order 10 entries (`Spec10.lean`)

**Verdict: all 225 entries of `stepanov10A` and the 15 of `stepanov10b` equal the data file exactly [X].**

- Parsing: `!![…]` split into 15 rows of 15 at top level (`;` and `,`), `--` comments removed. Each entry is the
  literal `0` or `stepEntry x₁ … x₈ d` with nine integer literals (negative ones in parentheses), d > 0.
- Data file: 135 lines of 9 integers, all denominators positive. Row order as in `rkstruct.py` `read_file` and the
  generator's comments: lines 1–15 the nodes c, 16–30 b, 31–135 the strict lower part of A row by row. [Q] Stepanov,
  Sec. 5, p. 620: every element of ℚ(α, β) is ξ₁ + ξ₂√3 + ξ₃√7 + ξ₄√21 + ξ₅α + ξ₆β + ξ₇√7α + ξ₈√7β; p. 617 (the
  6-point Lobatto rule): α, β = √((7 ± 2√7)/21), θ₂,₅ = (1 ∓ α)/2, θ₃,₄ = (1 ∓ β)/2, w₂ = w₅ = (14 − √7)/60,
  w₃ = w₄ = (14 + √7)/60. So α is the root with "+", as in `stepAlpha`.
- Comparison as elements of ℚ⁸ (x/d): all 105 lower entries and 15 weights equal; in fact all 120 `stepEntry`
  literals are the data lines verbatim. The 120 entries on and above the diagonal are the literal `0`. No lower
  entry is written as a literal `0` (data zeros appear as `stepEntry 0 … 0 1`).
- Definitions compared as text (whitespace normalized): `stepAlpha = Real.sqrt ((7 + 2 * Real.sqrt 7) / 21)`,
  `stepBeta = Real.sqrt ((7 - 2 * Real.sqrt 7) / 21)`, `stepEntry` = the basis sum in Stepanov's order divided by
  `d` (with `√7 α`, `√7 β` as `Real.sqrt 7 * stepAlpha`, `Real.sqrt 7 * stepBeta`), and both targets.
- Weights against the paper [X, P]: b₁ = b₁₅ = 1/30 = w₁; b₁₃ = (14 + √7)/60 = w₄, b₁₄ = (14 − √7)/60 = w₅;
  b₁₀ = (14 − √7)/210 = (2/7)w₂, b₁₂ = (14 + √7)/270 = (2/9)w₃, matching (5.10) (b₁₀ = (2/7)w₂, b₁₂ = (2/9)w₃,
  b₁₃ = w₄, b₁₄ = w₅); b₉ + b₁₀ = w₂, b₁₁ + b₁₂ = w₃.
- Numerics [N], 70-digit arithmetic: αβ = √21/21; c = A𝟙 equals the file's c rows to 4·10⁻⁶⁸ (c = 0, 2/15, 4/15,
  2/5, 4/7, 0.7787…, (1+β)/2, (1+α)/2, (1−α)/2 twice, (1−β)/2 twice, (1+β)/2, (1+α)/2, 1). **All 1205** rooted-tree
  conditions through order 10 hold to 5·10⁻⁶⁹ (my own tree enumeration, counts 1, 1, 2, 4, 9, 20, 48, 115, 286, 719,
  1842 = OEIS A000081). At order 11 all 1842 conditions fail (|residual| > 10⁻³⁰; largest 2.5·10⁻⁶; tall tree
  −2.1·10⁻⁷, bushy tree 1.7·10⁻⁶).
- Exact [X]: the Spec10 tableau as parsed by my script, written with my own conversion (√21 = r3·r7,
  β = r3·r7·al·(7 − 2r7)/21 over r3² = 3, r7² = 7, al² = 1/3 + (2/21)r7) passes `spancheck.py FILE 10` ("all
  rooted-tree conditions through order 10 hold over the tower algebra", 0.09 s) and fails at order 11 (tree
  [[τ],[τ],[[τ]],[[τ]]]). The conversion β = √21/(21α) = √21 α(7 − 2√7)/21 is the identity `att10_beta` of
  `Main10.lean` (αβ = √((49 − 28)/441) = √21/21 [P]); it fixes the sign of β, the positive root.
- `Main10.lean`'s `att10_toTower` agrees with this conversion [P]: x₆β + x₈√7β = al·[r3(7x₈ − 2x₆)/3 +
  r3·r7(x₆ − 2x₈)/3].

## Item 2. Order 9 entries (`Spec9.lean`)

**Verdict: `moeniusF`, `moeniusP0`, `moeniusP1` and all 169 + 13 entries of `moenius9A θ y`, `moenius9b θ y` equal
the JSON exactly [X]; the real tableau has order 9 at each of the 16 real points [N] and the stated point is
embedding 4 [N].**

- Parsing: `moeniusPoly [list] θ` (lists of rational literals); entries `0`, `(5/4)`, `(-4)`, or
  `moeniusPoly [u] θ + moeniusPoly [v] θ * y` (= u(θ) + v(θ)·y by Lean precedence). Shape 13 × 13 and 13 checked.
- JSON: `system.fixed` (14 coordinates: a5,2 … a13,2 except a9,2 are 0, b2, b3, b4, b9 are 0, a2,1 = 5/4,
  a13,9 = −4), `system.free` (77 = keys of `tower.uv`), free and fixed disjoint, together exactly the 78 strictly
  lower a's and 13 b's (no coordinate unlisted). Compared as coefficient lists with trailing zeros removed: all 78
  lower entries, the 91 entries on and above the diagonal (zero), the 13 weights, and F, P₀, P₁ (ascending order;
  F has integer coefficients, degree 8) agree. The Lean lists are the JSON lists verbatim.
- Conventions [X/N]: a3,1 + a3,2 = θ exactly (u = [0, 1, −2/5] and [0, 0, 2/5]), so θ = c₃; the 12th row sum is
  y at every real point (to 10⁻³⁸⁹ at 400 digits), so y = c₁₂; y² = P₁y + P₀ holds at the points built from the
  JSON's P₀, P₁ (the convention y² − P₁y − P₀). The ascending reading of F is confirmed by the match with the
  embeddings file.
- Real points: F is squarefree with exactly 8 real roots (sympy Sturm count and isolating intervals of width
  < 10⁻⁶⁰) [X]; on each isolating interval the discriminant P₁² + 4P₀ is positive (interval evaluation) [I]: 16 real
  points. At each, with entries evaluated at 400 digits and trees at 60: all 486 conditions through order 9 hold to
  < 5·10⁻⁶⁰ [N]. The roots are θ ≈ 0.18900, 0.18920, 0.19006, 0.19115, 0.87581, 0.87696, 0.88184, 0.88819; y takes
  the values 0.918, 0.328, 0.684, 0.421 (four of the roots share one pair, four the other).
- Exactly one root of F lies in [473/2500, 1893/10000] [X]; with the larger root y the point is θ = 0.189202711487…,
  y = 0.683966117595… All 91 coordinate values given in embedding 4 of the embeddings file agree with the tableau
  there to a relative 4·10⁻³⁰ (the file shows 30 digits), and c₃ + c₁₂ (the file's primitive element) lies in
  embedding 4's θ interval [N]. The 16 values c₃ + c₁₂ at the 16 real points agree with the 16 embedding values to
  10 digits [N]. At this point all 719 conditions of order 10 fail [N].

## Item 3. Targets

**Verdict: correct, and none is vacuous or easier than intended.**

- `stepanov10Statement = OrderStatement 10 stepanov10A stepanov10b` (`StrictLower` and `MHasOrder` over ℝ) and
  `Least10Statement = IsLeast (RealStages 10) 15`, with `RealStages`, `OrderStatement` unchanged from round 1
  (`Spec.lean`; reviewed in `CHECK-attain-def.md`, `CHECK-attain-round1.md`). Text compared by the script.
- `Order9Statement`: for all real θ, y with F(θ) = 0 and y² = P₁(θ)y + P₀(θ), `OrderStatement 9 (moenius9A θ y)
  (moenius9b θ y)`. Universal over the 16 real points (all of which do have order 9, item 2), so it is stronger than
  the plan's "at the real point meant", and it is not vacuous because `Point9Statement` supplies a point.
- `Point9Statement`: ∃ θ y, θ ∈ [473/2500, 1893/10000], F(θ) = 0, y² = P₁(θ)y + P₀(θ), P₁(θ) < 2y. [P] The roots
  of the quadratic are (P₁ ± √D)/2 with D = P₁² + 4P₀, so P₁ < 2y holds exactly for y = (P₁ + √D)/2 with D > 0:
  "the larger root", and satisfiable because D > 0 there [I]. The interval contains exactly one root of F [X], so
  the statement pins down embedding 4. (The condition P₁ < 2y is not needed by `least9`, which uses only F(θ) = 0
  and the quadratic; it identifies the point.)
- `Least9Statement = IsLeast (RealStages 9) 13`.
- Positive control of the text comparisons: replacing `<` by `≤` in `Point9Statement`, or `7 - 2 * Real.sqrt 7` by
  `7 + 2 * Real.sqrt 7` in `stepBeta`, or one literal of an entry (a(15,14) denominator 4 → 5; a3,1 constant term 0 → 10⁻³⁰), each in a
  copy of the source text, is reported as the single mismatch [X].

## Item 4. The order-9 route through `RKBound/Witness`

**Verdict: the Witness data are the JSON's, and `Order9Statement` follows from the Witness as planned; `Main9.lean`
now proves it this way.**

- Data [X]: `tw` (F₈ and the descending list `FdL`, so `Tower.Fq = FdL.reverse ++ [F₈]`) equals the JSON F
  coefficient by coefficient (not only up to a factor); `tw.P0`, `tw.P1` equal the JSON P₀, P₁; `Arows` (rows of
  length 0, …, 12, entries `ofI (U, V, d)` = (U/d, V/d)) and `bv` equal all 78 + 13 JSON coordinates. The isolating
  interval [lo, hi] = [872543499214556807/2⁶², 109067937401819601/2⁵⁹] ≈ [0.189202711487, 0.189202711487] lies in
  [473/2500, 1893/10000].
- Statements read: `IsPoint T t y := t⁸ = (reduction of F) ∧ y² = P₁(t)y + P₀(t)`; `hasOrder_of_cert (hc : CertOK D)
  (hp : IsPoint D.T t y) : HasOrder (aR D t y) (bR D t y) 13 9` over any field of characteristic 0;
  `aR D t y i j = ev t y (A[i][j])`, `ev t y (u, v) = u(t) + v(t)y`; `HasOrder` is the natural-index form of the same
  tree conditions (all `RTree`s of order ≤ p), linked to `MHasOrder` by `RK.mHasOrder_iff` (strictly lower M).
  `hmon_of_root` turns F(t) = 0 into the reduced relation (needs F₈ ≠ 0, kernel-checked). `real_point` uses the
  intermediate value theorem on [lo, hi] and a termwise lower bound of D on it.
- Route [P], as implemented in `Main9.lean`: `att9_F/P0/P1` identify the polynomials (coefficient lists equal up to
  trailing zeros, by `decide +kernel`); `att9_matA`, `att9_vecb` identify every entry with `ev θ y` of the Witness
  data; `order9` = `hasOrder_of_cert certOK` + `mHasOrder_iff` + congruence of `HasOrder` in the entries;
  `point9` = `exists_t0` + `D_lb_pos` + `[lo, hi] ⊆ [473/2500, 1893/10000]` (`decide +kernel`), with y = (P₁ + √D)/2
  and P₁ < 2y from √D > 0; `least9` = `point9` + `order9` + `classical_nine`. No step needs more than the Witness
  provides.
- No `sorry`, `native_decide`, `implemented_by`, `unsafe`, `ofReduceBool` or `axiom` in `RKBound/Witness` or
  `RKShort/Attain` (text search).

## Item 5. Negative controls

**Verdict: every perturbation tried is detected.**

- Order 10, numerical [N] (70 digits): adding 10⁻⁶ to a(6,1), a(15,14), a(9,7), a(13,4), a(7,2), b(1) or b(13) makes
  some condition through order 10 fail (largest residuals 1.7·10⁻⁹ to 1.0·10⁻⁶; first failing orders 5, 2, 2, 2, 4,
  1, 1).
- Order 10, exact [X]: `spancheck.py attain/stepanov.txt 10 --perturb i j δ` reports a failure (exit 1, "the
  residual is a unit: nonzero at every point of the tower") for (15,14, 1/1000), (6,1, 10⁻⁶), (9,7, 10⁻⁶),
  (13,4, −1/1000), (7,2, 10⁻¹²), and (12,3, 1/1000) (a zero entry made nonzero); the unperturbed file passes
  (exit 0). My own input from Spec10 (item 1) passes at 10 and fails at 11.
- Order 9, numerical [N] at the `Point9` point: adding 10⁻⁶ to a2,1, a13,9 (the two fixed nonzero values), a9,2,
  a7,4, a12,11, b1 or b13 makes some condition through order 9 fail (residuals 1.1·10⁻⁹ to 1.0·10⁻⁶; a2,1 fails
  first at order 8, as stage 2 enters only through a3,2, a4,2, a9,2 with b2 = 0); multiplying one coefficient (t³ of
  u for a7,4) by 1 + 10⁻¹² gives a residual of 7·10⁻⁴.

## Item 6. Axioms

**Verdict: standard axioms only [L].** In a scratch copy of the project whose `RKShort/Attain/*.lean` and
`RKShort.lean` have the md5 sums of the working tree (the files listed at the top; `RKBound` unchanged, the Witness
modules replayed, not rebuilt), `lake build RKShort.Attain.Main10` and `lake build RKShort.Attain.Main9` succeed
(EXIT=0; `CertStepanov10` 73 s, `Main10` 8 s, `Main9` 16 s; only linter warnings, no `sorry` warning). A scratch
file importing both gives `#print axioms` = `[propext, Classical.choice, Quot.sound]` for `least10`,
`stepanov10_order`, `least9`, `order9` and `point9`, and `#print Least10Statement` = `IsLeast (RealStages 10) 15`,
`#print Least9Statement` = `IsLeast (RealStages 9) 13`. The scratch file was deleted.

## Not checked

- The proofs themselves beyond reading the statements they use (the kernel and the supervisor's build do that).
- The order-10 claim "fewest stages" relies on `classical_ten` (checked in earlier rounds), not rechecked here.
