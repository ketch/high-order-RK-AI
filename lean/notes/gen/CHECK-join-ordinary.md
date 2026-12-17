# Check 3a: the algebraic ORDINARY argument for `gL_join_ordinary` (before the proofs)

Date: 2026-12-17. Independent checker; brief `brief_check3a.md`. Checked: `join_blueprint.md` Sections 1–2 and 4.3, the
frozen statement of `gL_join_ordinary` in `lean/RKGen/Join.lean`, against CONSTRUCT Theorem 2
(`realization/quadratic/construct/NOTES.md` lines 71–87), ORDINARY (`realization/quadratic/construct/ORDINARY.md` lines
21–24) and CHECKQ (`realization/checks/quadratic_construct/CHECK.md`, "Joining", lines 56–58). I read the tests in
`join/` but wrote my own code (`check3a/chk_join.py`) without importing or copying `jlib.py`.

Labels: [P] proved here by hand; [X] exact computation over Q (or exact symbolic computation in sympy); [Q] quoted.

## Verdict

**ORDINARY's joining claim holds as the frozen statement says, and the blueprint's algebraic version of it is correct.
No gap found.** The hypotheses of `gL_join_ordinary` (FrontA of both systems at e, e'; FrontB of the second at e';
`1 ≤ N1, N2`; characteristic 0) are all the argument uses, and its output (a `GTab` on `N1 + N2` stages with
`HasOrder (e+e'+2)` and all `η_s ≠ 0`) is what the argument gives. Two remarks for the provers (not gaps) are at the end.

## Item 1: the closed form, derived independently [P]

Setup (my own derivation from CONSTRUCT 71–82). First block `A1 = h a1`, `C1 = diag(h c_v)` (`h = h1`, `c = A𝟙` of `a1`).
Second block: stage σ is stage `s = N2-1-σ` of `a2s = h2 a2`, `A2[σ][σ'] = a2s[N2-1-σ'][N2-1-σ]`, `C2 = diag(X_σ)`,
`X_σ = 1 - h2 ct_s`. With coefficient rows `B_d` of `a1` at e, the rows `h^-d B_d` are coefficient rows of `h a1` (since
`w(hA,hC)𝟙 = h^|w| w(A,C)𝟙` and `w^ = κ_w t^|w|`), so `φ(x) = Σ_{d≤e} h^-d (B_d·x) t^d`. With coefficient rows `Bt_d`
of `a2s` at e', `y(q)_σ = Σ_{d≤e'} ⟨(1-t)^d q⟩ Bt_d[s]`.

* (1) of CONSTRUCT, `Σ_σ (u(A2,C2) y(q))_σ = ⟨u(J,t) q⟩` for `|u| ≤ e'`: by transposition and reversal
  `Σ_σ (u(A2,C2) P r)_σ = r · ũ(At, I - Ct) 𝟙 = ν(ũ(J, 1-t)1)` for a row r of order e' with functional ν (ũ = reversed
  word; `ũ(At, I-Ct)` is a combination of words of length ≤ |u|); and `⟨u(J,t)q⟩ = ⟨ũ(J*,t)1, q⟩ = ⟨g, q(1-t)⟩` with
  `g = ũ(J,1-t)1`, using `J* = σJσ`, `σf(t) = f(1-t)`. So ν = `f ↦ ⟨f · q(1-t)⟩`, whose values at `t^d` are
  `⟨(1-t)^d q⟩`: this is the blueprint's `y`.
* Sylvester: `T C' T⁻¹` has lower-left block `W C1 + R_C - C2 W`; with C1, C2 diagonal and `X_σ ≠ h c_v` the unique
  solution is `W[σ][v] = R_C[σ][v]/(X_σ - h c_v)`, and `η = T z' = (𝟙, W𝟙)`. Since `C1 e_v = h c_v e_v`,
  `R_C[σ][v] = y_σ((t - h c_v) φ(e_v))`. This is the blueprint's (E).
* (CF): `(t-hc)/(X-hc) = 1 + (t-X)/(X-hc)`; `Σ_v φ(e_v) = φ(𝟙) = 1` (`B_d·𝟙 = δ_{d0}`, empty word);
  `1/(X-hc) = Σ_{j≤e} (hc)^j/X^(j+1) + (hc)^(e+1)/(X^(e+1)(X-hc))` (multiply out: telescoping);
  `Σ_v B_d[v] c_v^j = δ_{dj}` for `j ≤ e` (word `C^j`); `(t-X) Σ_{d≤e} t^d X^(e-d) = t^(e+1) - X^(e+1)`. Together:
  `X^(e+1) η_σ = Y(t^(e+1)) + Σ_{d≤e} h^(e+1-d) Y((t-X)t^d) β_d`, `β_d = Σ_v B_d[v] c_v^(e+1)/(X - h c_v)`,
  identical to the blueprint's (CF).
* Hypotheses used: `h ≠ 0` (for the rows `h^-d B_d`), `h2 ≠ 0` (likewise for a2), `X_σ ≠ h c_v` for all v, σ (Sylvester
  and the geometric identity). `X_σ ≠ 0` is the case v = 0 of the last condition, since `c_0 = 0` for every `RK.Tab`
  (`gP_nodes_zero`) and `N1 ≥ 1`. Nothing else: distinct nodes inside a part, or `N1 ≥ e+1`, are not used.

## Item 2: the polynomial argument [P]

* `P_σ(h) = X^(e+1) Q(h) η_σ` with `Q = ∏_{v<N1}(X - h c_v)` equals `Y(t^(e+1)) Q + Σ_d Σ_v h^(e+1-d) Y((t-X)t^d)
  B_d[v] c_v^(e+1) Q_v` (`Q_v` = product without the factor v): a polynomial in h, and `P_σ(0) = X^N1 Y(t^(e+1))`
  (every term of the double sum has a factor h). Correct.
* Scaled rows of a2: a row of `a2` with functional ν is a row of `h2 a2` with functional `f ↦ ν(f(h2 t))`; so
  `Bt_d = μ^d B''_d` (μ = 1/h2) are coefficient rows of `a2s`, and null rows of a2 are null rows of a2s. Then
  `Y_σ(t^(e+1)) = G_s(μ) = Σ_{d≤e'} κ_d B''_d[s] μ^d + κ_0 Σ_{s'} ε^(s')[s] μ^(e'+1+s')`, `κ_d = ⟨t^(e+1)(1-t)^d⟩`.
  `ε^(s) = r^(s) - Σ_d ν^(s)(t^d) B''_d` is a null row of order e' (its functional vanishes on `P_{e'}`), with
  `ε^(s)[s] = r^(s)[s] ≠ 0` when all `B''_d[s] = 0`. The exponents `d ≤ e'` and `e'+1+s'` are pairwise distinct, so
  `G_s ≠ 0` in both cases. One choice of rows serves all s at once. Correct. (ORDINARY's per-stage phrase "by adding null
  rows" needs such a simultaneous choice; the μ-power device supplies it. A generic constant combination
  `Σ θ_{s'} ε^(s')` would also do.)
* `κ_d = ⟨t^m(1-t)^d⟩ = m! d!/(m+d+1)!` (m = e+1), nonzero in characteristic 0; the recurrence
  `(m+1)B(m,d+1) = (d+1)B(m+1,d)` of blueprint 2.5 follows from `⟨p'⟩ = p(1) - p(0) = 0` for
  `p = t^(m+1)(1-t)^(d+1)`. Correct.
* Order of choices: μ outside `{0} ∪ ⋃_s roots(G_s) ∪ {ct_s}` (finite, `G_s ≠ 0`); this fixes h2, all `X_σ ≠ 0` and
  all `Y_σ(t^(e+1)) ≠ 0`, hence all `P_σ ≠ 0`; then h outside `{0} ∪ ⋃_σ roots(P_σ) ∪ {X_σ/c_v : c_v ≠ 0}`. Then
  `X_σ - h c_v ≠ 0` for all v, σ, `Q(h) ≠ 0`, and `η_σ = P_σ(h)/(X^(e+1)Q(h)) ≠ 0`; first-block `η_v = 1`. μ must come
  first because `P_σ` depends on μ through `X_σ` and `Y_σ`. Characteristic 0 supplies an infinite field and `κ_d ≠ 0`.
  Correct.
* The hypotheses match the frozen statement: FrontA of a1 at e gives `B_d` (`gL_coeffRows`); FrontA of a2 at e' gives
  `B''_d`; FrontB of a2 at e' gives `r^(s)`, ν^(s) for every `s < N2`. `1 ≤ N1` is implied by FrontA anyway (a row with
  empty support cannot have `r·𝟙 = ν(1) = 1`). The output `HasOrder (e+e'+2)` is `b w η = ⟨w(J,t)1⟩ = 1/γ(τ_w)` for
  `|w| ≤ e+e'+1`, which is CONSTRUCT's conclusion (via `gL_ang_wpoly`). No hypothesis is missing.

## Item 3: independent exact tests [X]

`check3a/chk_join.py` (own code: Fractions, own Gaussian elimination; sympy only for the symbolic part). Run on the
laptop: `python3 chk_join.py 1` and `python3 chk_join.py 2`, about 25 s each; outputs `check3a/chk_join_seed{1,2}.out`,
both end with "ALL ASSERTIONS PASSED".

* **(A) literal join at two random rational points (h1, h2) per case**, with coefficient rows computed directly for the
  scaled systems plus random null rows. The Sylvester equation is solved as a general linear system (`N1·N2` unknowns)
  and T is inverted by Gaussian elimination, not by the closed formulas. Asserted: (1) of CONSTRUCT for five
  polynomials q (degrees 0..e+1) and all `|u| ≤ e'`; `T C' T⁻¹` diagonal with nodes `(h1 c, X)`; `T A' T⁻¹` strictly
  lower triangular; `A η = C η`; `b w η = ⟨w(J,t)1⟩` for all `|w| ≤ e+e'+1`. In every case all `2^(e+e'+2)` words of
  length `e+e'+2` fail (so the order is exactly e+e'+2 and the order test is not vacuous).
* **(B) symbolic in h = h1 and μ = 1/h2**, with the rows `h^-d B_d` and the blueprint's null-row choice: η_σ from
  `W = R_C/(X - h c)` equals (CF) at every stage; P has no h in its denominator; `P(0) = X^N1 Y(t^(e+1))`;
  `Y(t^(e+1))` equals the polynomial `G_s(μ)`; `η_σ ≡ 0` iff `Y(t^(e+1)) ≡ 0`. The literal η of (A), built with the
  same rows at (h, μ) = (3/7, 5/3), equals the symbolic η exactly.
* Cases (e, e', N1, N2): random systems with FrontA (0,0,1,2), (1,0,2,1), (0,1,1,3), (1,1,2,3), (2,2,4,5);
  random + classical RK4 (1,2,2,4); Euler extrapolation at 2 + random (2,1,4,3); random + Euler at 2 (3,2,8,4);
  Euler at 3 + Euler at 3 (3,3,7,7). In all of them FrontB holds and no η_σ vanishes identically.
* **Controls.** (i) A 4-stage second system with `c_i^2 = 2(Ac)_i` at stages 2, 3 but not at 1, so
  `c^2 - 2Ac = c_1^2 e_1` and `e_1 ∈ F_2` (FrontB fails at stage 1, found by two independent rank computations): order
  e+e'+2 still holds, and `η ≡ 0` exactly at stage 1, for two random first systems and random null rows.
  (ii) Coefficient rows `B''_d` chosen admissibly to vanish at a stage s where FrontB holds, without the null-row
  term: `η ≡ 0` at s; with the null-row term on the same system: no zero. This confirms that the clause "by adding null
  rows" is needed (as the blueprint says). (iii) A wrong variant of (CF) (exponent e instead of e+1) is rejected by the
  same comparison in every case with some `η_σ ≢ 0`. (It can agree at a single stage with `X = 1` and all `β_d = 0`,
  e.g. `N1 = 1`; the script requires at least one rejection per case.)

## Item 4: remarks for the proofs (no gap)

1. With `N1 = 1` (allowed when e = 0) all `β_d = 0` and `η_σ = Y(t)/X` exactly; the general proof covers this, but a
   test of (CF) with N1 = 1 alone would not detect errors in the h-sum.
2. The frozen statement allows e = 0 or e' = 0; the argument and the tests cover both (Item 3 cases with e = 0, e' = 0).

## Not checked

The Lean details of blueprint Section 4 (bridges, reindexing, line estimates); `gL_rescale`, `gL_join`,
`gL_linear_joined` beyond what `gL_join_ordinary` shares with them; the pipeline counts of Section 3 of the blueprint.
