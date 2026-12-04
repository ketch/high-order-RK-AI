# Does the proof of s >= p+4 (p >= 9) hold over every field of characteristic 0?

Characteristic-0 agent, 2026-12-04. Scope: the main theorem of `analysis/proof/NOTES.md` (Secs. 0, 11, 13 and
their inputs), Butcher (1985) and Butcher (1965, Lemma 13). Script: `char0_checks.py` (sympy, exact, about
20 s on the laptop); output: `char0_checks_output.txt`. No workstation jobs were run.

## Notation

- (p,s) = (order, stages). Words w in {A, C}; (w·t) is the exact image (A -> J, Jf = ∫_0^t f; C -> ·t).
- Sp_n(p,s): the spine system b^T w c = ∫_0^1 (1-t)^n/n! (w·t) for |w| <= p-2, n a nonnegative integer.
  F(n,p,s): every point of Sp_n(p,s) has c_s = 1. (B) = F(n,9,12), (A) = F(m,8,11), (A') = F(n,7,9).
- L_m(f) = ∫_0^1 (1-t)^m f (the 1/m! is dropped; it changes no zero set). L_m(t^k) = k!/((m+1)⋯(m+k+1)).
- P_ν(x) = (ν+5)(ν+6)(ν+7)x³ - 12(ν+5)(ν+6)x² + 36(ν+5)x - 24 (the node cubic of NOTES Sec. 2b).
- Hankel(a, k; m) = det[L_m(t^{a+i+j})]_{i,j=0..k-1}, the Gram determinant of the fixed measure t^a(1-t)^m dt
  on polynomials of degree < k.
- K denotes an arbitrary field of characteristic 0. "Over C" and "over every K" are equivalent here: each
  Sp_n(p,s) is a finite polynomial system with coefficients in Q, and a K-point gives a point over the
  algebraic closure of K, which (being of characteristic 0) has an embedding of the finitely generated field
  of the point's coordinates into C. Conversely the proof below is itself algebraic, so it runs over K
  directly.

## Verdict

**The proof holds over every field of characteristic 0, after one step is rewritten.** All but one of the
ordering-dependent steps are positivity statements about fixed rational numbers (Gram/Hankel determinants of
the measures t^a(1-t)^m dt). These are nonzero rationals, and the step becomes plain linear algebra over K.
The one step that applies positivity to a measure that depends on a non-rational quantity is NOTES Sec. 13
Step 2, case a_76 = 0, cubic h. There the node x is a root of the fixed rational cubic P_{m+1}, not a free
unknown. I give two algebraic replacements: exact resultants in m, computed below, and an embedding argument.
So:

- (B) = F(n,9,12), (A) = F(m,8,11), (A') = F(n,7,9), the final step, and hence **Sp_n(9,12) = ∅ and
  s >= p+4 for every p >= 9 hold over every field of characteristic 0** [proved, given the inputs that the
  project's checks have already established; here I only audited uses of ordering]. In particular, no explicit
  RK method of order 9 with 12 stages exists over C.
- **Butcher (1985)** (Sp_n(8,10) = ∅ for integer n >= 0) and **Butcher (1965) Lemma 13** (Sp_n(7,8) = ∅) use
  no ordering of the tableau entries. Their only sign arguments concern the integer parameter n (or
  N, K ∈ {n, n-1}) [source; read for ordering, not re-derived line by line, details below].
- **Zhang's repository has no counterexample.** Its char-0 entry of 12 at order 9 reflects a missing proof:
  his order-9 proof uses ordering, and his notes say explicitly that a real proof "does not claim existence of
  a complex counterexample" (below).

The proof is not characteristic-free: it divides by integers such as n+k, (d+1)(j-k), and factorials. Nothing
here is claimed for positive characteristic.

Relation to Zhang's table: in the characteristic-0 column his ERK entries are 12 (order 9), 14 (order 10),
17 (order 11), 18 (order 12). Our s >= p+4 gives 13, 14, 15, 16. So the only new entry would be **13 at
order 9**. At order 10 it ties with his entry, and at orders 11 and 12 it is weaker.

## The general principle (why fixed-rational positivity transfers)

1. If a step says "a nonzero polynomial q of degree < k cannot be orthogonal to all of P_{k-1} for the
   positive measure t^a(1-t)^m dt", the algebraic content is that the coefficient vector of q lies in the
   kernel of the k×k Hankel matrix [L_m(t^{a+i+j})]. Its determinant Hankel(a,k;m) is a fixed rational number,
   and the real argument (positive definiteness) is a valid proof that it is nonzero. Over K the kernel is
   then 0. The coefficients of q may be unknowns in K; they enter linearly. Check (1) of the script gives
   Hankel(a,k;m) in closed form for a = 0..5, k = 2..4: a positive constant over a product of factors (m+j),
   j >= 1. For example, Hankel(1,3;m) = 24/((m+1)(m+2)²(m+3)³(m+4)³(m+5)²(m+6)).
2. The "complex conjugation" device, "take q = t - c̄ (or (t-c̄)(t-ȳ)) and get ∫ w |t-c|² g > 0", is used only
   when the unknown c (or y) is a root of the polynomial being tested, while the measure g(t)(1-t)^m dt is
   fixed. It is replaced by elimination. From L((t-c)g·1) = L((t-c)g·t) = 0 we get I_1 = cI_0 and
   I_2 = cI_1, where I_j = L(t^j g), so I_0 I_2 - I_1² = 0. This is a 2×2 Hankel determinant of the fixed
   measure, a contradiction. For a monic quadratic (t-c)(t-y), orthogonality to P_2 puts (y c, -(y+c), 1) in
   the kernel of the 3×3 Hankel matrix.
3. Zhang's notes state the same rule and its limit
   (`ai-generated/lower-bounds/characteristic-zero/erk_field_independent_surgery_one_head_and_p12_baselines_20261123.md`).
   Invertibility of a fixed rational Gram matrix transfers, but "positivity at unknown variable endpoints"
   does not: his example is a normalized determinant t⁶(t-1)⁶(15t²-24t+10)/8 in an unknown endpoint t, which vanishes at t = (12 ± i√6)/15. I checked that no step
   of our main proof applies positivity to a measure whose endpoints or factors are free unknowns. The only
   non-rational measure (item 12 below) involves a root of a fixed real-rooted rational cubic.

## Table: every ordering-dependent step on the main path

Status codes: **ALG** = purely algebraic as written (the ordering is applied only to fixed rationals or to the
integer n); **REPL** = needs a short algebraic replacement, given here; **ORD** = genuinely needs ordering
(none found).

| # | Where | What uses ordering | Status | Algebraic content / replacement |
|---|---|---|---|---|
| 1 | NOTES Sec. 1, Lemma Red (and CHECK_RED_RANK "if the tableau is real, a real u exists") | none essential | ALG | u ⊥ M exists in K^{s-1} whenever M ≠ K^{s-1} |
| 2 | Sec. 2, Lemma Rank, Note (a): injectivity of the moment map on (1-t)^n W_g, "positivity: test with t·ḡ" | conjugation | ALG | Hankel(1, g+1; n) ≠ 0 (g <= 3). Used in Sec. 11 step 3 (nonzero moment vector) and Sec. 13 step 3 (four moments fix the cubic p: Hankel(1,4;m)) |
| 3 | Sec. 2b, W_1/W_2 minors "positive rational functions for ν > -1"; discriminant of P_ν > 0 | sign of rational functions of ν | ALG | All 2×2 (W_1) and 3×3 (W_2) minors computed exactly (check (1b)): constants over products of (m+k), k >= 1, nonzero for every integer m >= 0. The point-mass Gröbner basis is over Q. The discriminant 5184(ν+2)(ν+3)²(ν+5)²(ν+6) (real distinct roots) is used only for "exactly five", not for the upper bound the proof needs |
| 4 | Sec. 2c / Lemma W; Sec. 8 items 1-5 (cut relation, all-moments-nonzero, sparse supports) | none | ALG | divisions by integers only (λ_{Aw}/λ_w = 1/(|w|+2), (j+1-λ)) |
| 5 | Sec. 8 item 5, (6,6) cubic list, "Hankel matrix of the positive measure t² dt is nonsingular" | positivity of fixed measure | ALG | support {1}: Hankel(2,4;0) ≠ 0; support {5}: Hankel(1,4;0) ≠ 0; {2} is a sub-case of {1,2}. (The n-general version is row 10.) |
| 6 | Sec. 10 step 3 (five weights at (5,5)), CHECK_RIGHTCUT "singletons impossible by the 3×3 determinants" | none / fixed determinants | ALG | as row 3 |
| 7 | Sec. 10 step 4: H_2H_3 ≠ 0 ("monomials obvious") | positivity of fixed integrals | ALG | for h = t², t³ the H_j are fixed positive rationals. For the cubic, resultants with P_n: 576(n+2)²(n+3)(n+5)(n+6)², 576(n+3)²(n+4)²(n+6)(n+7) (NOTES) |
| 8 | Sec. 10 step 6, h = t², t³: "q = t - conj(c_6) gives ∫(1-t)^n|t-c_6|²h > 0" | conjugation of unknown c_6 | REPL (trivial) | I_1 = c_6 I_0, I_2 = c_6 I_1 ⇒ Hankel(a,2;n) = 0 for a = 2, 3; but Hankel(2,2;n) = 12/((n+1)(n+2)²(n+3)²(n+4)²(n+5)) ≠ 0, and likewise a = 3 |
| 9 | Sec. 10 step 6, cubic: uniqueness of the monic orthogonal cubic (CHECK_RIGHTCUT proves it with q = d̄) | conjugation | REPL (trivial) | difference of two monic cubics orthogonal to P_2 lies in the kernel of the 3×3 Hankel of t(1-t)^n; Hankel(1,3;n) ≠ 0. The rest (x, x/2 both roots of P_n, resultant ∝ 17n³-56n²-619n-942) is algebraic; Descartes' rule is applied to n |
| 10 | Sec. 11 step 3: singleton supports {1}, {5} excluded "by positivity" | positivity of fixed measures | ALG | q ⊥ P_3 for t²(1-t)^n or t(1-t)^n: Hankel(2,4;n), Hankel(1,4;n) ≠ 0 |
| 11 | Sec. 11 steps 4-5: "at most one H_j vanishes", tail ratios | none | ALG | 2×2 determinant (d+1)(j-k) ≠ 0 in characteristic 0 |
| 12 | Sec. 12.1 and Sec. 13 step 2 (injectivity of the row space S): "no nonzero (1-t)^m·quadratic is admissible at (6,6)" (Sec. 8 item 5 + positivity) | positivity of fixed measures | ALG | supports ⊆ {1,2} or {1,5} need m3=m4=m5=0 or m2=m3=m4=0 for a quadratic: Hankel(3,3;m), Hankel(2,3;m) ≠ 0 |
| 13 | Sec. 13 step 1: "h/t ⊥ P_2 for the positive measure t(1-t)^{m+1}, so h = 0"; orthogonal quadratic (2) and 2:1 root test (m+3 = -1) | positivity of fixed measure | ALG | Hankel(1,3;m+1) ≠ 0; the root-ratio computation is algebraic |
| 14 | **Sec. 13 step 2, case a_76 = 0**: "x a real Gaussian node", "Jh >= 0, so G_2G_3 > 0", "z = t - c̄_8 contradicts positivity" | **reality of x, positivity of a measure depending on x, conjugation of c_8** | **REPL** (see below) | monomials h = t², t³: Jh = t³/3, t⁴/4, so H'_2, H'_3 are positive rationals and the minor is Hankel(3,2;m), Hankel(4,2;m) ≠ 0. Cubic h = t(t-x)(t-x/2), P_{m+1}(x) = 0, Jh = t²(t-x)²/4: exact resultants below |
| 15 | Sec. 13 step 3, monomials h = t^d, row 1: "z = (t-c̄_8)(t-ȳ)" | conjugation of unknowns c_8, y | REPL (trivial) | the monic quadratic (t-c_8)(t-y) orthogonal to P_2 for t^d(1-t)^m: its coefficient vector lies in the kernel of the 3×3 Hankel matrix, and Hankel(d,3;m) ≠ 0 (d = 2, 3). Rows 2, 3 use the beta formula (G_j = 0 iff y = (d+1)/(m+d+j+2), distinct values): ALG |
| 16 | Sec. 13 step 3, row 4: F(N,6,7) endpoint and Sp_N(6,6) = ∅ ("weight (1-t)^N has all moments positive", CHECK_A item 5) | positivity of fixed moments | ALG | the moments are nonzero rationals |
| 17 | Sec. 13 step 4: Gröbner bases over Q with ν symbolic; "none vanishes at a nonnegative integer" (real roots of f, g, the 1019-cubic; P_10 has positive coefficients) | signs and real roots of polynomials in ν | ALG | statements about the integer parameter. An elimination polynomial φ ∈ I ∩ Q[ν] with φ(m) ≠ 0 excludes solutions in every K (scripts use `domain=QQ`) |
| 18 | Final step (Sec. 13 last paragraph), Lemma 1 iterated (Sec. 0) | none | ALG | |

**Row 14 in detail** (the only place where reality of a non-rational number is used). Setting: L = L_m,
v' = Av lives on stages 8..11 and has polynomial Jh. The Sec. 10 tail lemma needs H'_2H'_3 ≠ 0 with
H'_j = L(J^j Jh), i.e. L(J³h) L(J⁴h) ≠ 0. It then gives L((t-c_8) Jh z) = 0 for z ∈ P_2, hence (item 2 of the
principle) D := I_0 I_2 - I_1² = 0 with I_j = L(t^j Jh). Replacements:
- (a) **Resultants** [checked exactly, check (2)]. With x a root of P_{m+1} (leading coefficient
  (m+6)(m+7)(m+8) ≠ 0):
  - Res_x(P_{m+1}, num L(J³h)) = 576(m+3)²(m+4)(m+6)(m+7)²,
  - Res_x(P_{m+1}, num L(J⁴h)) = 576(m+4)²(m+5)²(m+7)(m+8),
  - Res_x(P_{m+1}, num D) = 26873856(m+1)³(m+2)²(m+3)⁴(m+6)⁴(m+7)².

  The denominators are products of (m+k), k >= 1. None of these vanishes at an integer m >= 0. So over any K,
  no root x of P_{m+1} makes H'_2, H'_3 or D vanish, and the step goes through without ordering.
- (b) **Embedding.** Let f be the minimal polynomial over Q of x ∈ K. Then f | P_{m+1}, and every root of
  P_{m+1} is real (discriminant 5184(ν+2)(ν+3)²(ν+5)²(ν+6) > 0 at ν = m+1). So there is a field embedding
  σ: Q(x) -> R. For any Δ ∈ Q[X], Δ(x) = 0 implies Δ(σx) = 0. The real argument shows Δ(σx) > 0 for
  Δ = num of L(J³h), L(J⁴h), D. This is the rigorous form of "x is a real Gaussian node".

The NOTES Sec. 13 sentence "in characteristic 0 (the only reality used is that the roots of the orthogonal
cubic are real)" is therefore correct, and with (a) or (b) that use is itself algebraic.

## Butcher (1985), BIT 25, 521-540 (`literature/Butcher-1985-nonexistence.pdf`)

Read: the whole paper as OCR text (pp. 521-540), plus page images of pp. 529-530. I looked for every use of
sign, order, realness or positivity. I did not re-derive the algebra of cases 1-16.

- p. 521: Theorem for "n a non-negative integer". p. 522: reduction of a (10+n)-stage method to a 10-stage
  one with weights b̄^T Ā^n (algebraic). The proof uses only the conditions (1.3), i.e. Sp_n(8,10).
- pp. 522-524: cases A-F and a-c (definitions of B, P, Q, D, R, S) are splits by "= 0 / ≠ 0". The auxiliary
  θ_1, θ_2 (resp. φ_1, φ_2) with θ_1θ_2 ≠ 0 exist in any field with more than two elements. "If any two of
  u_0, u_1, … vanish then P = Q = 0": a nonsingular 2×2 rational system. All of this is algebraic.
- pp. 528-530, case 0. The factorization of det M, (3.4)-(3.5), is a polynomial identity. "c_4 = c_5,
  c_6 = c_7" follows from the nonsingularity of M (linear algebra). In (3.12), the 3×3 block has determinant
  ∝ (n+6)(n+7)(n+8) ≠ 0, and the coefficients of p solve it [checked exactly, check (3)]. So {c_4, c_6, -2S/R}
  are the roots of p as a multiset; this holds over any K. Butcher's remark that the zeros are distinct and
  lie in (0,1) (p. 529) is **not used**. The quintic is obtained by multiplying two equations, without
  division, and I checked that the expanded form equals the product form up to the factor 4(n+8). Euclid's
  algorithm: Res_x(p, quintic) = -13824(n+2)⁴(n+3)²(n+6)³(n+7)⁴(n+8)² g(n), with g(n) = 17n³-5n²-680n-1600
  [checked exactly]. Descartes' rule and g(7) = -774, g(8) = 1344 concern n only. Algebraic.
- pp. 530-532, cases 1-5: pairs of quadratic forms in (u_0, u_1) that "cannot both hold since u_0u_1 ≠ 0"
  (their difference is (6+2n)u_0u_1 or (8+2n)u_0u_1). Algebraic.
- pp. 532-536, cases 6-11: the rank-1 form of M (an integral-domain argument); case 8, "the determinant of
  the matrix is 2(N+3)²(N+4) > 0", used only as ≠ 0 for an integer N >= -1; case 10, linear eliminations giving
  P* = Q* = 0 and "(c_6-1)H_0H_3 ≠ 0"; case 11, inconsistent linear pairs. Algebraic.
- pp. 536-540, cases 12-16: the same patterns ("the matrix is non-singular and the vector is non-zero",
  inconsistent linear pairs, (6.11)). Algebraic.
- **Conclusion** [source, read for ordering]: no step uses an ordering of the field of the tableau entries.
  Sp_n(8,10) = ∅ holds over every field of characteristic 0, for every integer n >= 0. The proof does use
  integrality of n (p. 530), as CHECK_RED_RANK.md already noted.

## Butcher (1965), Math. Comp. 19, 408-417, Lemma 13 (`literature/Butcher-1965-nonexistence.pdf`)

Read: pp. 408-417 (OCR), Lemmas 1-14.
- Lemma 1 (p. 410): if U^T V has zero last row and column and rank 2, then u_33 = 0 or v_33 = 0. It uses
  only singularity of U or V, so it holds over any field.
- Lemmas 2-7 (pp. 411-414): stage reductions, all identities of elementary weights. Lemma 8: S_n(2,1) = ∅
  because b_1c_1 = 1/(n+2)! is impossible with c_1 = 0.
- Lemmas 9-12 (pp. 414-416): products U^T V of left vectors (b, bc, (n+1)b' - (1-c)b, …) and right vectors
  (c, c², 2c' - c², …), evaluated through the order conditions. "W is a nonsingular 3×3 matrix" (p. 415) is a
  fixed rational matrix. "Either U or V has rank less than 5" is Sylvester's rank inequality, which holds over
  any field. The contradictions "0 = 1/(n+6)!" and "0 = 3/(n+6)!" (p. 416) are fixed nonzero rationals.
- Lemma 13 (p. 416): the same tools, with Lemmas 6, 7, 10, 11, 12.
- **Conclusion** [source, read for ordering]: no ordering is used, so Sp_n(7,8) = ∅ over every field of
  characteristic 0, for integer n >= 0. That the pairings are spine-type was checked earlier
  (`analysis/lower_bound/NOTES.md` Sec. 4b), and my reading agrees.

## Zhang, dzhang314/RKResearch (read only, through `gh api`, HEAD 05bf384, 2026-12-04 14:02 UTC)

- `ai-generated/lower-bounds/README.md` (last changed in 700491c, 2026-12-04 06:01 UTC). ERK entries by
  column (rings / char-0 fields / ordered fields): order 8: 11/11/11; order 9: 12/12/13; order 10: 14/14/15.
  The page says: "Neither real nor ordered feasibility implies an unordered characteristic-zero lower bound."
- `ai-generated/lower-bounds/real-proofs/README.md`: "'Real proof' does not claim existence of a complex
  counterexample."
- `ai-generated/lean/ERK-ORDER-NINE-ORDERED.md`: the Lean theorem `explicit_order_nine_at_least_thirteen` is
  for ordered fields. The page says it "does not assert attainment or promote the unordered
  characteristic-zero case", and that order enters "only where needed, including the existing non-one-off
  census and terminal positivity".
- **No counterexample**: I found no claimed 12-stage order-9 point over any characteristic-0 field. The 12 in
  his char-0 column is a lack of proof. (I did not search the whole repository, about 3 MB of AI-generated
  notes; I read the index pages above and two char-0 audit notes.)
- His order-8 result (11 stages over every nonzero commutative ring) concerns the full order conditions with
  n = 0. It does not give the spine statement Sp_n(8,10) = ∅ for n >= 1 that our final step needs. That comes
  from Butcher 1985, which is algebraic (above).

## (A') = F(n,7,9)

It holds over every characteristic-0 field, for every integer n >= 0. Its ordering uses are rows 7-9 of the
table, all algebraic or with a trivial replacement. Its inputs, Butcher 1965 Lemma 13 and Sec. 8 at r = 5,
are algebraic. As before, it is not needed by the main theorem.

## What I checked line by line, and what I skimmed

- **Line by line, for uses of ordering:** NOTES Secs. 0, 1, 2 (Lemma Rank and its notes), 2b, 2c (Lemma W),
  8, 10, 11, 12.1, 13; `cgpt/right-cut-proof.md`, `cgpt/right-cut-proof-A.md`; CHECK_RED_RANK.md,
  CHECK_RIGHTCUT.md, CHECK_B.md, CHECK_A.md; `analysis/lower_bound/NOTES.md` Secs. 1-2 (Lemmas 0, 1) and 4b;
  Butcher 1985 (whole paper, for ordering only); Butcher 1965 pp. 408-417 (for ordering only).
- **Re-derived or computed here:** the algebraic replacements in rows 8, 9, 14, 15; the Hankel determinants
  (check 1); the Sec. 2b minors (check 1b); the row-14 resultants (check 2); Butcher's (3.12) and p. 530
  resultant (check 3).
- **Not re-verified:** the non-ordering mathematics of the proof (done by the CHECK_*.md files); the algebra
  of Butcher's cases 1-16 and of his 1965 Lemmas 9-13.
- **Skimmed (keyword search only):** HAND.md (its Secs. 3-5 are not on the main path; Sec. 1, the orbit
  lemma, is linear algebra), CHECK_HAND.md, `explainers/lowerbound.tex`, NOTES Secs. 3-7 and 9 (not on the
  main path).

## Remaining gaps

1. NOTES Sec. 13 Step 2 should state replacement (a) or (b) for row 14, and Secs. 10, 13 should replace the
   conjugation sentences with the Hankel-determinant form (rows 8, 9, 15). This is wording, not mathematics.
   NOTES.md belongs to another agent, so I did not edit it.
2. Butcher 1985 and 1965 were read for ordering, not re-derived. A line-by-line re-derivation (or a
   formalization) would also confirm that no hidden division by a quantity that is nonzero only over R
   occurs. I saw none: every case split is by "= 0 / ≠ 0".
3. The verdict inherits whatever gaps the project's own checks have. CHECK_A.md recommends an independent
   check of the symbolic Step 4 and the final paragraph, and says that was done in its addendum. I did not
   recheck it.
