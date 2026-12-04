# Independent check of `butcher1975_blueprint.md` (Butcher 1975, step I.3)

Date: 2026-12-04. Checked against `butcher1975_restated.tex` ([R]), the Lean files
`RKBound/{Defs,Peel,Caterpillar}.lean`, and one scan page (`literature/1975orderbound.pdf`, p. 312).
The blueprint, the restatement and the `order1975_*` scripts were not edited.

My scripts (exact rationals or sympy unless stated; none imports `order1975_engine.py`; each runs
on the laptop in under 2 minutes, one core):

| script | log | what it checks |
|---|---|---|
| `check1975_trees.py` | `check1975_trees.log` | T' from Butcher's closure definition vs caterpillars (orders 2..11, against a full enumeration of rooted trees); Φ by (3.2)-(3.5) vs b^T(w d) (symbolic, s = 6); 1/γ_{m,n} by (3.6) vs a polynomial-model value computed by direct polynomial arithmetic (r(t) ≤ 10, 1 ≤ m ≤ 5, n ≤ 5, also m = 0); ordinary Φ vs generalized Φ with d = c; γ_{1,0} = γ |
| `check1975_products.py` | `check1975_products.log` | Part 1: Butcher's U_1,V_1,U_2,V_2,U_3 and V_3 built **literally from the printed index formulas** (random exact rationals; c_3 = 0 for pair 3), product compared with the formal product over all stages; pivot positions/values and omitted-stage vanishing. Part 2: formal products under the (m,n)-conditions for every (s,p) with 5 ≤ p ≤ 40, p+2 ≤ 2s ≤ 3p−5, (m,n) ∈ {(1,0),(0,2),(3,1)}: block structure, location of undetermined entries, rank count |
| `check1975_indices.py` | `check1975_indices.log` | all integer facts of §2.3 and §4 (p ≤ 3000; n < 60; general U < 400); which pairs with the extra entry are reached by the induction; D(0) base for 5 ≤ p < 20000 |
| `check1975_hankel.py` | `check1975_hankel.log` | exact LDL^T pivots of hank(a,b,q) > 0 for q ≤ 12, a,b ≤ 8; H1,H2,H3 as multiples of hank; beta integral |
| `check1975_numeric.py` | `check1975_numeric.log` | float64 sanity check (not a proof): random least-squares solves of GOrd for (s,p) = (5,5),(6,6),(7,7),(4,5) |

## Verdict

**Sound, with minor fixes to wording and bookkeeping** (listed at the end). I found no
mathematical error in the blueprint. Both claimed errors in the paper are real, and both repairs are
correct.

## 1. T', the (m,n)-conditions, `GOrd` (blueprint §1.2-1.5)

- **T' = rooted caterpillars with ≥ 2 vertices.** Hand proof: a tree [t τ^l] (t non-leaf) or a bush
  has at most one non-leaf child at the root, and recursively. Conversely, a caterpillar with ≥ 2
  vertices is a bush or [t τ^l] with t a smaller caterpillar with ≥ 2 vertices. The decomposition
  C^l A w ↔ [spine(w) τ^l], C^l ↔ [τ^{1+l}] is unique on both sides, so it is a bijection onto words
  of length r(t)−2. This matches Lean's `spine` (`spine (A::w) = [spine w]`,
  `spine (C::w) = addLeaf (spine w)`). Script: orders 2..11, #T'_k = 2^{k−2}; outside T' at order ≤ 5
  only τ and [[τ]^2]. **Confirmed.**
- **Moment form.** I derived 1/γ_{m,n}(spine w) = lamG(m,w)·catMom(n,|w|+m) by hand from (3.6):
  the bush case gives 1/((l+m+1)m!), the recursion factor (r(t)+l+m) equals |w'|+m+1, and the n-factor
  (|w|+m+1)!/(|w|+m+n+1)! equals catMom(n,k)/catMom(0,k). The script checks it against Butcher's (3.6)
  and against an independent polynomial-model computation. **Confirmed**, including m = 0 (outside
  Butcher's range).
- **`GOrd m n p N c d a b`** (free c, d; word w ranges over |w|+2 ≤ p; value
  lamG m w * catMom n (|w|+m); `lamG m (A::w) = lamG m w / (|w|+m+1)`) encodes Def. 3.1 exactly. Φ
  from (3.2)-(3.5) equals b^T(w d) with the letter C acting by the free c and words applied to d
  (symbolic check, s = 6, r(t) ≤ 7). **Confirmed.**
- **Specialization (Thm 3.3 / §1.4).** I checked by hand that `wvec a w (i+1)` equals the
  generalized action on the shifted data (the dropped term a_{i+1,0}·v_0 is zero by `wvec_zero`) and
  that lamG 1 = lam. The script checks that the ordinary Φ equals the generalized Φ with d = c, and
  that γ_{1,0} = γ (r(t) ≤ 10). So `Cat n p s → GOrd 1 n p (s−1) c' c' a' b'`. The mass condition
  b^T 1 is never used, because τ ∉ T'. **Confirmed.**
- **m ∈ ℕ (m = 0 allowed).** I checked every step for a use of m ≥ 1 and found none: Lemma 3.8
  divides by m+1; for m = 0, H1 is hank(0, n+1), which is positive definite; and lamG(0,[A,A]) ≠ 0 in
  NoGen 2 4. So quantifying over all m ∈ ℕ is consistent, and the final theorem uses only m = 1.
  **Agree.**
- **Lemmas 3.4/3.5/3.7/3.8 in word form.** I rederived the four moment identities by hand: 3.4 from
  `catMom_succ_div`; 3.7 from `catMom_sub`; 3.5 and 3.8 from lamG(m, w++[A]) = lamG(m+1, w) and
  lamG(m, w++[C]) = (m+1) lamG(m+1, w), each by induction on w. I also rederived the four
  annihilation identities (β, γ, δ, ε) by hand, using the adjoint form
  b^T A ↔ (1−x)^{n+1}/(n+1)!. **Confirmed.**

## 2. The claimed error "2s ≤ 3p−5 ⇒ r(t) ≤ p for every t" (blueprint §2.4, item 4(b))

- **The scan says it.** p. 312 (checked): "the restriction 2s ≤ 3p − 5 … implies that every t
  occurring satisfies r(t) ≤ p". It then states U_1V_1, U_2V_2 = diag(H, 0).
- **It is false.** Part 2 of `check1975_products.py`, for all valid pairs with p ≤ 40, finds
  entries containing words with |w|+2 > p **exactly** when p is even and 2s = 3p−6. In each such case
  this is the single entry (q+r−1, q+r−1) (0-based), i.e. (t,t') = (r−1,r−1). At (6,6) that entry of
  U_1V_1 is
  b^T(AAAC − 2AAAA − ACAAC + 2ACAAA − 2AAAAC + 4AAAAA) d. Its words of length 5 are distinct and
  have nonzero coefficients, so it involves Φ of trees of order 7 > p. The characterization "e = 1 ⟺
  p even and 2s = 3p−6" holds for all pairs with p ≤ 3000 (`check1975_indices.py`). The induction
  reaches exactly (s,p) = (6,6) (n = 0) and (9,8) (n = 1).
- **The repair is correct.** Hand argument: the undetermined entries satisfy t+t' ≥ p−4, so they lie
  in the last e = max(0, 2r+3−p) ≤ 1 rows of the lower-right block. Hence rank(UV) ≤ q+e. Butcher's own
  floor estimate is loose by exactly one in these cases: s−q = p−2 is even, so
  2(q+r)−(s−2) = p/2+1 = q+e+1. The inequality (N−1)+q+e < 2(q+r) holds for all pairs with
  5 ≤ p ≤ 3000. Script Part 2 confirms the full block structure: upper-left = H, every determined
  entry outside it = 0, undetermined entries only where claimed, rank count strict. In the dichotomy
  only the first q columns (case U) or first q rows (case V) of UV are used, and their lower-left /
  upper-right blocks are fully determined and zero, so the corner entry is never used. **Agree with
  the blueprint: the paper's sentence is wrong, and the proof survives with the stated repair.**
- **Minor overstatement in the blueprint.** It says this entry "is not fixed by the conditions".
  What is shown is only that substituting the conditions does not determine it. Whether the
  polynomial system forces it (for example, if no (6,6) scheme exists at all) is not shown, and the
  repair does not need it. My float64 search found no (6,6) solutions in 25 random starts, which
  decides nothing either way. Suggest rewording to "is not determined by the conditions of order ≤ p".

## 3. V_3 (blueprint §2.6, item 4(a))

- Part 1 builds U_3 and V_3 literally from [R] with c_3 = 0 (Butcher's indexing). In every tested case,
  the product with the **printed** V_3 differs from the formal product of its own columns. This holds
  under both readings of row k = 1 of the last line: stage 3 as printed, or stage 2. The difference
  is only in column q+2 (the Aδ column), whose stage-3 entry is a_32 c_2 d_2. The one test with no
  difference had a random zero among c_2, d_2, a_32. Pairs 1 and 2 as printed equal their formal
  products exactly.
- With the blueprint's columns C^{j}d (j ≤ q), Cδ, A²δ, …, A^rδ, the literal U_3V_3 equals the formal
  product. The formal product is diag(H3, 0) with H3 = hank(m+1,n)/m!, with the same undetermined-entry
  pattern and rank slack as pairs 1 and 2. The pivots are at effective stages 0, 2, …, r (Butcher
  2, 4, …, r+2), with values c_0²d_0 and c_0 d_0 ∏_{u≤t} a_{u+1,u}, all inside the used stage set.
  **Confirmed.** Any vanishing pivot forces c_0 (A^r d)_r = 0, which gives c_2 = 0, or (via 3.5^r
  and the hypothesis) c_s = 1. **Confirmed.**
- **Observation (suggest adding to §2.6/§6).** The replacement is the printed last line with the
  exponent a^{(j−q−1)} changed to a^{(j−q)}. With that one change, the k = 1 ambiguity also
  disappears: for j ≥ q+2, A^{j−q}δ d vanishes at both stage 2 and stage 3, so "k+2 for every k" and
  "stage 2 for k = 1" give the same matrix. So the printed V_3 is consistent with a one-character
  misprint in the exponent. This is an interpretation, not something the paper states. The
  blueprint's "I do not know what Butcher intended" can stay, but this reading is worth recording.

## 4. Base case D(0) (blueprint §4.4)

- The gap is real. The paper proves only s = p = 5. The step n = 0 → 1 calls Thm 4.3 at
  (s,p) = (p+1,p) for p ≥ 7, and its hypothesis is D(0) at order p−r. This order takes every value
  5, 6, 7, … (script: p ∈ [7,46] needs D(0) at orders 5..16 and beyond).
- The fill is correct. Apply Thm 4.3 at (s,p) = (p,p). The side conditions p+2 ≤ 2p and 2p ≤ 3p−5
  hold for p ≥ 5. The smaller pair is (S, S+1) with S = p−1−r ≥ 3, checked for 5 ≤ p < 20000; by hand,
  r ≤ p−4 since r ≈ p/4. NoGen for (S,S+1) follows from NoGen 2 4 and Thm 3.6, so the hypothesis holds
  vacuously. NoGen 2 4: (AAd) vanishes at effective stages 0, 1, while the right side is nonzero in
  characteristic 0. **Confirmed.**

## 5. Gap fillings marked YOURS

The blueprint's NOTE numbers do not match the order of `\note` markers in [R]. Counting the
markers after the preamble: 5 = products not shown, 6 = alternatives, 7 = cases (i),(ii),
8 = V_3, 9 = U_3V_3, 10 = "n=0.1", 11 = Lemma 5.1 reduction, 12 = hypothesis of Thm 4.3,
13 = s < p+n. The blueprint's "NOTE 10/11/12" are therefore 11/12/13, and its "NOTE 6/7" for
cases (i),(ii) should be 7. Below I check each fill by content.

- **Products and zero blocks (NOTE 5).** Correct. Checked as in §2 above, plus the literal-matrix
  identity for pairs 1 and 2.
- **Three alternatives via staircases (NOTEs 6, 9).** Correct. I rederived every pivot position and
  value in the §2.4 table by hand; Part 1 checks all six families numerically on the used stage
  sets. I also checked by hand each line of the alternatives table. These include Butcher's missing
  step (3.4^r needs the extra deletion of the last stage, whose weight is the vanishing bPow), the
  b_s = 0 branch (contained in the vanishing product), and the hidden contradiction branches for
  V_1, V_2. The lemmas pair1, pair2 and pair3, and the assembly over cases (i)-(iv), are correct.
- **Cases (i), (ii) (NOTE 7).** Correct. For case (i), 3.8 makes d' vanish at stages 0 and 1, and
  dropping the first stage twice leaves N−2 stages of order p−1. For r ≥ 2 this contradicts (H2),
  which is Thm 4.2 iterated with l = r−1 ≥ 1. For r = 1 the hypothesis applies directly. Case (ii)
  is symmetric, using 3.7.
- **V_3 (NOTE 8).** See §3.
- **Lemma 5.1 reduction (NOTE 11; blueprint's "10").** Correct. Both inequalities are monotone in p
  for s = p+n. Script: n < 60, 1500 values of p each.
- **Hypothesis of Thm 4.3 (NOTE 12; blueprint's "11").** Correct. With N = p+n,
  AllDegen(N−1−r, p−r) is D(n) at p−r, because N−1−r = (p−r)+n−1 and p−r ≥ u_n (Lemma 5.2). The
  claim that Lemma 5.2 holds with an arbitrary natural U in place of u_n checks for U < 400, n < 50.
  It also follows from Butcher's computation, which never uses a property of u_n.
- **s < p+n (NOTE 13; blueprint's "12").** Correct. `IsG.pad` exists in `Peel.lean`. The argument is
  pad, specialize, degenerate ⇒ c'_0 = d'_0 = 0, drop the first stage, then contradiction with
  Lemma 4.1.
- **Thm 4.2 and Lemma 4.1 in Lean form (§2.1-2.2).** Correct, including the edge cases N = 0, 1: Degen 1
  is unsatisfiable, so AllDegen 1 p ⟺ NoGen 1 p, and the generic proof also goes through.
- **(H1) and (H2).** Their derivations and uses are correct.

## 6. Hankel (4.1) and positivity

- (4.1) is the left kernel of hank(m, n+1) (×1/m!). Pairs 2 and 3 use hank(m+1, n). Script: exact
  identities. For every q, x^T hank(a,b,q) x = ∫_0^1 P(t)² t^a (1−t)^b/b! dt > 0 for P ≠ 0. This is
  the standard Gram-matrix argument, and the plan in §3 is correct. Exact LDL pivots are positive for
  q ≤ 12, a,b ≤ 8 (sanity only). The transfer is correct: det over ℚ is nonzero because its image in
  ℝ is positive, and ℚ → K is an injective ring homomorphism (char 0), so det over K is nonzero.
- I looked for other uses of ordering or positivity and found none. The other uses are: factorials,
  m+1, n+1 nonzero (char 0); "product = 0 ⇒ factor = 0" (field); Sylvester / rank–nullity (any
  field); 0 ≠ 1; integer index facts. No sign or range assumption on tableau entries appears.
  **Agree with §5 of the blueprint.**
- I did not identify the Mathlib lemma names for strict positivity of the integral. Note that
  `RKBound/Gen/Hankel.lean` already exists (someone has started WP5); I did not read it.

## 7. Work packages

The statements are precise enough to formalize in parallel, with these fixes:

1. **WP10 dependencies** should list WP2 explicitly (`noGen_succ_succ` for `D_zero`, `dropFirst` for
   the final step), not only WP3, WP4, WP9.
2. **WP5/WP6 interface.** WP6's `rank_dichotomy` takes "H with det H ≠ 0". WP5 delivers vecMul/mulVec
   injectivity of the unscaled `hank`, while the blocks are scalar multiples (1/m!, 1/(m+1)!). Fix in
   WP0 one form: either `IsUnit H.det` with H := scalar • hank mapped to K, or kernel triviality,
   plus a scaling lemma.
3. **WP7 item 3** ("lower-right = 0 for t+t'+5 ≤ p") is correct for pairs 1 and 2. For pair 3 the
   t' = 0 column (Cδ) has length t+3, which is not 3+t+t'. The stated sufficient condition still
   implies determinacy, but the WP7 statement for pair 3 should say so explicitly.
4. **WP6** should state its lower-right hypothesis as "entries (q+t, q+t') vanish for t < r−e" with
   e := 2r+3−p (truncated), matching §2.4. As written, "rows q ≤ i < q+r−e" is the same condition.
5. **Pair 3 stage set.** κ = {0} ∪ [2, N) is not an interval. WP6 is stated for an arbitrary finite κ,
   which is good. WP7 needs the pairing lemma over that κ.
6. **NOTE numbering.** Fix it as in §5 above, so that cross-references to [R] are unambiguous.

No missing mathematical dependency was found.

## What I did not check

- I did not run or reread the `order1975_*` scripts beyond their logs. All my checks are independent
  reimplementations.
- General-s statements (pivots, "restricted product = formal product", block structure) were checked
  numerically only for s ≤ 12 (Part 1) and formally for p ≤ 40 (Part 2). For general s I rely on my
  hand derivations, which agree with the blueprint's.
- Hankel nonsingularity for general q is a hand argument (standard), checked exactly only for q ≤ 12.
- I did not check the Lean proofs that exist (e.g. `Gen/Hankel.lean`) or Mathlib lemma names.
- `check1975_numeric.py` is float64 with few random starts (25 per case). It found degenerate (5,5)
  schemes only (11 converged, all with c_0 = 0, c_{N−1} = 1 to 1e-15) and no (4,5), (6,6) or (7,7)
  schemes. This is a weak consistency check, not evidence of nonexistence.
- From the scan I read only p. 312.
