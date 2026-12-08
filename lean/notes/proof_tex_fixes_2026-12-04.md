# proof.tex fixes, 2026-12-04 (from the Phase II blueprints p2a, p2d and their checks)

Line numbers refer to writeup/proof/proof.tex after the edits. Not committed.

1. l.1088, eq:evaluation (misprint, p2d remark 1): `\langle tpF\rangle=F(x)` -> `\langle t\psi F\rangle=F(x)`.
2. l.431-433, lem:irr(a) (p2a imprecision 1): "Hence dim V_k >= min(k+1, dim M(A))" -> "Hence the dimensions increase strictly until V_k = M(A): dim V_k >= min(dim V_{k0}+k-k0, dim M(A)) for k >= k0 >= 0. In particular dim V_k >= min(k+1, dim M(A)) ...".
3. l.956, thm:A Step 2(c) (p2d remark 5): "has dim V_1 = 3 and reaches K^6 at length 4" -> "has dim V_1 = 3, hence dim V_k >= min(k+2, 6), and it reaches K^6 at length 4".
4. l.498, proof of lem:rank(b) (p2a imprecision 2): "so Pu_x = 0 by lem:irr(c)." -> "so Pu_x = 0 by lem:irr(c) if s-j >= 2, and trivially if s-j = 1."
5. l.911-913, thm:A Step 1, third bullet (p2d remark 4): "By lem:peel twice," -> "By lem:peel twice (the second time its identity with gamma = 1 for the point (A_{1:10},(A^Tb)_{1:10}) of Sp_{n+1}(7,10), not its last sentence, since c_10 need not be 1),". (The vanishing of A^Tb at stage 10, b_11 a_{11,10} = 0, is already stated two lines above.)
6. l.1009-1010, thm:A Step 3 rows (p2d remark 3): "(R3) G_3=0, a_{11,10}!=0: G_2=G_3=0; (R4) G_3=0, a_{11,10}=0: G_2=0 (covered by (R3)) or c_8=c_9=1. In the latter case ..." -> "(R3) G_3=0, and a_{11,10}!=0 or G_2=0: G_2=G_3=0; (R4) G_3=0, a_{11,10}=0, G_2!=0: c_8=c_9=1. Then ..." (now four disjoint, exhaustive cases, matching lem:T4(b)-(e)).
7. l.1043, after eq:system (p2d remark 3): added "The conditions of a row are its conclusions above; for (R4) they are G_3=0 and y=1."
8. l.1034-1035, after the Step 3 table (p2d remarks 6, 7): added "In each family the normalizing moment (m_1, or m_4 for only m_4) is nonzero, and x != 0: for the geometric family by lem:hforms, and for the sparse families because h is not a monomial."

Not changed:
- p2d check minor point 1 (A3d's "numerator d+1 or 2(d+1)"): proof.tex's "h is not a monomial" paragraph does not contain this phrase (it gives y = (d+1)/(n+d+j+2) and says the values are distinct and differ from 1), so nothing to fix.
- The Gaussian-node paragraph (real embedding), as instructed.

Checks: scratch build (pdflatex + bibtex + 2x pdflatex) has no errors, no undefined references, no overfull boxes. check_proof.py was not rerun: it does not read proof.tex (its checks are independent sympy computations, unaffected by text edits), and its last run took 82 s (log: FAILURES: 0).

## 2026-12-05 (from the part b check)

- E1, proof of prop:cut(c): it used (a) on the block A_{1:r-1}, which for r = 3 has 2 stages, outside
  (a)'s range r ≥ 3. Now cites cor:Wdim with q = r-1 (valid for r-1 ≥ 2).
- E2, proof of lem:T5(a): the coefficients of Ce_i depend on i; written γ^{(i)}_l.
- E5 (applied 2026-12-05 on the user's instruction): the hypotheses of lem:T4(e) and lem:T5(c) are
  contradictory (`lean/notes/p2b_blocks_tails_blueprint_check.md` §3.3; proved in Lean as T4(d′), T5(b′)).
  Changes: lem:T4(d) is now "H_3 = 0 ⇒ H_2 = 0" and lem:T5(b) "H_4 = 0 ⇒ H_3 = 0", with no condition on
  a_{s,s-1} (the old (e)/(c) argument gives c = 1 on the tail, then one eq:pairC step gives the
  contradiction); lem:66 removed; prop:weights(c) (r_0 = 5, deg q ≤ 1), used only by lem:66, removed
  and (d) relabeled (c); Thm A Step 1's third bullet, Step 3's row (R4), the (R4) case of Step 5 and the
  mentions of (R4) in Steps 3-4 removed; Thm B Step 0's a_{12,11} ≠ 0 argument and its use in Step 4
  removed (no longer needed); the overview sentence before the proof of Thm A no longer mentions a
  positivity argument for the geometric family. check_proof.py: the (R4) integration-by-parts check
  removed; rerun 46 s, FAILURES: 0. latexmk build without errors or undefined references.

## 2026-12-05, second round (reviewer's simplifications, adopted on the user's instruction)

- lem:T5(b): proved in one step by lem:T4(d) applied to Av (support s-3..s, right length ≤ k'+1 ≤ p-5,
  polynomial Jh, H'_j = H_{j+1}). Lean: `tail5_b` now applies `tail4_d` to `mulA a v`.
- thm:B: the right cut is taken after stage 7 (lem:rightcut with k' = 3, r = 7, dim E ≥ 1); the two
  conditions ∫rh = ∫rth = 0 give h = t^d(α+βt). Steps 2 and 3 merged; fig:cut updated. Lean already
  used this route (`rightcut_B` with r = 7, `ThmB.moment_conditions`).
- thm:A Step 5 (geometric family): (R1) ψ ∝ S = (t-y)(t-z)(2t-x), overlap becomes L_1 = zL_0;
  Θ = det[B_{i+j}] = 0 and Ω = C_0C_2 - C_1^2 = 0; Res_x gives f²g*²P₁₀ (degrees 6, 10). (R2)/(R3):
  Θ_j = 0 and Δ_j = det[⟨t^{1+i+k}(t-x)(t-Y)⟩] = 0; Res_x(Θ_j, U_j³Δ_j) gives fg* and g*² (degrees
  4, 9). Φ, the elimination in y, and the gcds are gone; appendix rewritten. check_proof.py rewritten for
  the new route (run on the workstation, 174 s, FAILURES: 0).
- Lean geometric family (same day): `P2/ThmA/{GeoInput,GeoCertR1,GeoCertR23,GeoElim,Geo}.lean` follow the
  new route (ψ ∝ S via the homogeneous 4×4 Hankel solve `peN_hankel`; Γ := C_0C_2 − C_1² array `GamA`;
  R2/R3 via the adjugate of the 3×3 matrix and q ≠ 0). Generators `lean/scripts/peN_*.py` (regenerate
  the five files byte-identically; logs `peN_*.log`). The (R2)/(R3) determinant arrays `R2Dl`, `R3Dl`
  coincide with the old `R2Vpsi`, `R3Vpsi` (U_j³ψ(Y)): the cubics p with ⟨t(t−x)pG⟩ = 0 for all G ∈ P₂
  are the multiples of ψ, so Δ_j = 0 exactly when ψ(Y) = 0. Superseded: `p2e_gen_cert.py`, `peG_gen.py`,
  `peG_fill.py`, `p2stub_e_check.py`, `check_p2e_geom.py` read the removed arrays and no longer run
  against the current `GeoInput.lean`; kept as the record of the previous route.
  Integrated build of `RKBound` and `RKBound.Witness` (HEAD d263174 + these files): success, standard
  axioms only for the top results, no `sorry`.
