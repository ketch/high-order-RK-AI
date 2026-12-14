# Consistency edit of writeup/order14 (editor, 2026-12-14)

Files edited: `sections/sec2_setting.tex` ... `sections/sec7_iib.tex`. New: `sections/notation.tex`.
`macros.tex` is unchanged (it already has `\Z` and the breakable `\repo`). Not touched: `order14.tex`,
`sec1_intro.tex`, `sec8_verification.tex`, `appA_cases.tex`. Snapshot before editing: `drafting/editor/before/`;
full diff: `drafting/editor/diff.txt`. No mathematics, number or claim was changed; every rename was applied with
a script that checked the number of matches before writing, and the new macro names were compared with the old
ones afterwards (none appeared except `\Z`).

## Policy used

- **Global symbols** (those of Section 2 and those used with one meaning in several sections) have one meaning in
  the whole note; they are listed in `sections/notation.tex`. Local symbols that collided with a global symbol
  were renamed.
- **Local symbols** are declared in a sentence at the start of their section (sections 3-7 now each have one;
  section 2 has a sentence listing its proof-local symbols).
- Fully letter-unique notation is not possible in a 60-page note with this many objects. Where the same letter
  (with a different decoration or subscript pattern) is used locally in two different sections, I left it and
  list it at the end ("Unresolved").

## Renames (old -> new; files)

Opening nodes and parameters

| old | new | files | note |
|---|---|---|---|
| `\kappa` (opening-II node c6/c4) | `\varkappa` | sec5, sec6, sec7 | = sec2's ϰ; κ is no longer used |
| `\xi` (= c9/c4) | `\chi` | sec5 | = sec2's χ; ξ is now only c4=c5 (the scale) |
| `\lambda` (indeterminate for the scale c4) | `\xi` | sec5 | sec5 now says ξ also serves as the variable of the scale polynomials, as sec6 already did |
| `\zeta`, `\zeta_i` (normalized quintic, shape vector, shape map) | `\hat f`, `\hat f_i` | sec5 | ζ is the unscaled node c6=c7 (sec3, sec4) |
| `\zeta_1,\zeta_2` (Gb nodes) | `\varsigma_1,\varsigma_2` | sec2 | |
| `\zeta_1,\zeta_2` (source coordinates) | `u_1,u_2` | sec6 | incl. `\partial_{u_2}`, `\deg u_1` |
| `\hat\zeta` (= ζ/ξ) | `\varkappa` | sec3, sec4 | same object |
| `x` (= X/ξ, IIa/Ib m=2 case) | `\chi` | sec4 | same object |
| `y`, `Y=\xi y` (P4 proof) | `\chi`, `X=\xi\chi` | sec6 | same objects as sec2's χ and X |
| `Y_2` (root of K/t, test P) | `t_0` | sec6 | |
| `\lambda_0` (Iβ recurrence constant) | `\varrho` | sec6 | same object as sec3's ϱ; λ0 is the A2 node |
| `w` (A2 central node, also the variable of the norms) | `\lambda_0` | sec5 | as in sec4 (label `lem:aac-w` kept) |
| `w_0` (the node of a given pair / a point) | `\lambda_0^*` | sec5 | |
| `\varpi` (opening-I constant d) | `\varepsilon` | sec3, sec4 | same object as sec6's ε (opening I parameter); checked: ν2=2(1+ε), νj=j(j-1) in both |
| `\varpi_2` (α-state constant) | `\vartheta` | sec4 | |
| `\varepsilon` (scalar in Z_{Λ'Λ}=ε ψ'ψ) | `\vartheta` | sec3 | ε is now the opening-I parameter |
| `\epsilon_7,\epsilon_8,\epsilon_9` | `\delta_7,\delta_8,\delta_9` | sec2 | now δ_j is "the coefficient of r_j", as δ5, δ6 already were |
| `\alpha=\kappa^3(6\kappa^2-15\kappa+10)` | `\Upsilon(\varkappa)` | sec5 | Υ of sec3 |
| `\epsilon` (indeterminate, degree-123 norm) | `\sigma` | sec5 | |

The quartic q, ϖ, the end polynomial

| old | new | files |
|---|---|---|
| `q` (quartic member of U5(9), common-quartic component) | `q_9` | sec5 |
| `q` (dummy in "pair{p}{q}") | `\pair{p_1}{p_2}` | sec5 |
| `\varpi,\varpi'` (linear forms on quintics) | `\mathsf w_1,\mathsf w_2` | sec5 |
| `\chi_f,\chi_g` (normalizing norms) | `\mathsf H_f,\mathsf H_g` | sec5 |
| `\varpi(j)` (quadratic in j, Iα proof) | `\mathcal P(j)` | sec6 |
| `\omega` (row polynomial in quoted Lemma (e)) | `P` | sec2 (as in (f) and eq. set-pair) |

Functionals, ω, Z

| old | new | files |
|---|---|---|
| `N` (stage-nine functional) | `N_9` | sec5 (proof of aac-prefix), sec6 |
| `\widetilde N` | `\widetilde N_9` | sec6 |
| `\Xi_1,\Xi_2` (functionals spanning the allowed N9) | `N_9^{(1)},N_9^{(2)}` | sec4 |
| `\Omega` (their determinant) | `\mathcal Y` | sec4 |
| `\omega` (opposite polynomial in the opening tests) | `\psi` | sec4 |
| `\mathcal N` (companion pairing B(ta',g)) | `\mathcal T` | sec6 (ChatGPT's T) |
| `\Psi^{mix}_z,\Psi^{reg}_z` (norms) | `\mathcal N^{mix}_z,\mathcal N^{reg}_z` | sec5 (Ψ is the reflected trace of sec6-7) |
| `\Xi`, `\widetilde\Xi` (central curve) | `\mathcal X`, `\widetilde{\mathcal X}` | sec5 (Ξ is the determinant of sec6-7) |
| `Z` (component of a resultant), `Z_0`, `D_1,D_2,D_i'` (curves) | `\mathcal C_*`, `\mathcal C_0`, `\mathcal C_1,\mathcal C_2,\mathcal C_i'` | sec6, proof of lem:bb-scale-degree |

Dummies and other local symbols that collided with global ones

| old | new | files | collided with |
|---|---|---|---|
| `\gamma,\gamma',\gamma''`, `\gamma_0..\gamma_5` | `\phi_1,\phi_2,\phi_3`, `\phi_0..\phi_5` | sec3, sec4 | γ(τ), state γ |
| `\tau_i` | `\pi_i` | sec4 | trees τ |
| `r` (coefficient in t^m+r t^5) | `\rho` | sec4 | rows r |
| `\varkappa` (rank-six recurrence parameter) | `s` | sec4 | global ϰ |
| `\Psi(i)` | `\Theta(i)` | sec4 | reflected trace Ψ |
| `F`, `F_i` (shape of f in units of λ) | `\bar f`, `\bar f_i` | sec4 (105 uses; `S_F` -> `S_{\bar f}`) | F_5, F_6, F_7 |
| `\bar p,\bar h,\overline{th},...` (images in V6/S_v) | `[p],[h],[th],...` | sec4 | to free the bar for \bar f |
| `\mathcal S` (exponent set) | `I_f` | sec4 | normalization 𝒮 of sec6-7 |
| `L` (number field) | `\mathbb L` | sec4, sec6 (P4 proof) | node operator L of sec6 |
| `\mu`, `\mu_\Q,\mu_p` | removed (`nonzero multiple`), `\operatorname{mult}_\Q,\operatorname{mult}_p` | sec4 | μ_j |
| `\langle\cdot\rangle` for ideals and spans | `(\cdot)`, `\spn\{\cdot\}` | sec4, sec5 | ⟨f⟩=∫f |
| `\chi_j` (IIβ forms) | `\mathsf h_j` | sec3 | χ |
| `\mathcal C(f)` (7x5 matrix) | `\mathcal L(f)` | sec3 | source curve 𝒞 |
| `\mathrm c_1,\mathrm c_2` (nodes) | `c_\Lambda,c_{\Lambda'}` | sec3 | nodes c_1, c_2 |
| `T` (change of basis) | `S` | sec3 | T_k(s) |
| `\widetilde A,\widetilde C` (reflected matrices) | `A',C'` | sec3 | prime convention (as sec5) |
| `h` (dummy in N7(h), stage-nine relations) | `p` | sec3 | opening quintic h |
| `(a,b,c,d,e)=(\nu_2,...,\nu_6)` in table | monomials written in ν2..ν6 | sec3 | weights b, nodes c (index sums checked: 12 and 18) |
| `\nu_i`, `\nu`, `\check\nu` (orders, valuation, hull) | `v_i`, `v`, `\check v` | sec5 | moments ν_j |
| `\mu` (variable of the binary sextic) | `\upsilon` | sec5 | μ_j |
| `n` (degree in the Newton-polygon proof) | `k` | sec5 | n=24 |
| `\tau` (uniformizer) | `\pi` | sec5 (as sec6) | trees τ |
| `d_f,d_g` | `\delta_f,\delta_g` | sec5 | d_ℓ=dim F_ℓ |
| `(a;b_f,b_g)` degrees, `F(w,f,g)`, `\Norm_F` | `(k_0;k_f,k_g)`, `H(\lambda_0,f,g)`, `\Norm_H` | sec5 | a_i, weights b, F_ℓ |
| `a_i` (coefficients of f/t in the cut 𝒬) | `\beta_i` | sec5 | a_i of the Newton proof in the same section |
| `\Upsilon^f_i,\Upsilon^g_i` | `\Lambda^f_i,\Lambda^g_i` | sec5 | Υ of sec3 |
| `X_{\rm d},X_{\rm s}`, generic `X` | `x_{\rm d},x_{\rm s}`, `x`; the pair is `\mathbf x` | sec6 | unscaled node X |
| `G(\zeta_1)`, `G_{\Ia}`,... (header polynomial) | `\mathcal G(u_1)`, `\mathcal G_{\Ia}`,... | sec6 | F2 node G |
| `F_d`, `F_{422}`, ... | `\Phi_d`, `\Phi_{422}`, ... | sec6 | F_ℓ; now as sec4's Φ_k ("irreducible of degree k") |
| `E,F` (regular matrices), `x=\operatorname{tr}\widetilde S` | `M_1,M_2`, `\beta_1` | sec6, adjugate estimate | E_ℓ, F_ℓ, columns x |
| `d_1,d_2`, `d_{\mathbf y}`, `d_\omega` | `\delta_1,\delta_2`, `\delta_{\mathbf y}`, `\delta_\omega` | sec6 | d_ℓ |
| `e_1..e_4` (bidegrees) | `k_1..k_4` | sec6 | e_1 (coordinate vector, kept in the same section) |
| `\delta` (IIβ pure-direction factor) | `\Delta` | sec6, sec7 | frees δ_1, δ_2 |
| `\mu_P` | `o_P` | sec6, sec7 | μ_j |
| `P(\kappa),S(\kappa),d(\kappa)`, prime `\ell` (Gb proof) | `p_2,p_1,p_0`, prime `p` | sec6 | P places, d_ℓ, index ℓ |
| `P_4`, `G_b` | P4, Gb (text) | sec6 | as in sec2 |
| `\widetilde F_6,\widetilde E_5,\widetilde T_5(9),\widetilde E_4,\widetilde T_4(8),\widetilde T_6(12)` | `F'_6,E'_5,T'_5(9),E'_4,T'_4(8),T'_6(12)` | sec6 | prime convention of sec2 for spaces of the reflected tableau |
| `F_j`, `a_j`, `b_j` (IIβ moment recurrences) | `\psi_j`, `\alpha_j`, `\beta_j` | sec7 | F_ℓ, a_ij, weights b |
| `h` (degree-13829 polynomial), `R` (its algebra) | `m`, `\mathcal A` | sec7 | opening quintic h, R_k(m) |
| `\lambda_P,\pi_P` (local charges) | `\ell_P,k_P` | sec7 | λ0..λ2; π (uniformizer in the same section) |
| `z` (substitution ξϰ=z) | `s` | sec7 | bold z |

Convention for tilde and prime: sec6 now says that for the objects introduced there a tilde, not a prime, marks
the copy from the reflected tableau, because primes denote derivatives in that section; spaces of the reflected
tableau (F'_6, E'_5, ...) use sec2's prime.

## Deleted duplicates and their replacements

- **sec3, facts (S1)-(S5)**: all five are stated in sec2 (S1: lem:set-tight, lem:set-pivots; S2: lem:set-pivots,
  lem:set-K; S3: lem:set-cuts(a) and the paragraph "The openings"; S4: lem:set-types; S5: eq:set-B,
  eq:set-pair-rules). Replaced by one paragraph citing these labels and naming the tail, the type-A quintic and the
  stage-nine functional. The five `\ref{S:...}` in sec3 and two in sec4 now point to the sec2 labels. Also removed
  from sec3: the redefinition of V_k and of the prime, and "Folders of checks are named relative to ...".
- **Z**: sec3 Lemma lem:Z no longer redefines Z, and its proof cites lem:set-rows(b) instead of rederiving
  "Zx lies in F_{l+2}"; sec6's "Write Z=... Since J^2=tJ-Jt ..." replaced by a reference to lem:set-rows(b).
- **sec6 Notation paragraph**: the redefinitions of V_k, of K (display) and of ⟨K⟩=1/56 replaced by a reference to
  sec2/lem:set-K; the list of facts "from sec:cuts" now cites lem:set-pivots, lem:set-K, lem:set-tight,
  lem:set-types. The facts dim E'_4=8 and T'_4(8)=0, which sec2 does not state, are kept.
- **sec5 notation paragraph**: the redefinitions of V_k and U_k(s) removed; the coefficient list of K kept (sec5
  uses K_j) with a reference to lem:set-K.
- **sec4**: "check folders are named relative to realization/checks/" removed.
- The one-end reduction lemma (lem:aac-oneend) is used only in sec5; sec4 does not need it.
- The opening-state recall in sec3 ("The opening state of the type-B end") is not a duplicate (unscaled form and
  the stage-nine relations are new there); it now cites lem:set-opening and gives ζ=ξϰ, X=ξχ.

## Cross-references

- sec2 case list: A1 {0,1} -> lem:01, endpoint -> sec:aa-endpoint (both sec4), neither -> ssec:aac-a1; A2
  dependent -> sec:aa-dep, independent -> ssec:aac-a2; nine B-B pairs -> sec:bb-nine; IIβ-IIβ -> sec:iib; gamma ->
  sec:gamma (in sec6). The TikZ leaves point to the same places; "inverse trace" -> "reflected trace" (sec6's name),
  "norm and unit certificates" -> "norms and modular gcds" (what ssec:aac-a2 does), two descriptions shortened.
  The leaf texts are now `\footnotesize` and the level-4 leaves moved left, which removes the old overfull box and
  the overlap of "independent columns" with its description.
- Refined targets: sec5 (eq:set-B, lem:set-K, lem:set-pivots, sec:set-first instead of sec:cases, lem:central(b),
  prop:rank6, lem:depshapes, lem:fourcols(b), lem:flags); sec6 (prop:bbblocks, lem:invline, lem:set-K,
  lem:states, lem:place instead of sec:ab for "in the manner of" the Hensel places); sec4 (sec:set-first instead of
  sec:setting).
- Compile: no undefined references or citations (see below).

## Pointers

- All check folders are now `\repo{realization/checks/...}` with the full path (17 in sec4, 9 in sec5, 9 in sec3;
  every path was checked to exist). `\repo{logs/rank48.log}` -> `\repo{realization/checks/o14_qi_Q19_b/logs/rank48.log}`.
- All 49 pointers into `cgpt/order14-24/` are now `\cite[\repo{<file relative to cgpt/order14-24/>}]{ChatGPTo14}`;
  `cgpt/order14-24/README.md, Section 9` became `\cite[Section~9]{ChatGPTo14}` as in sec4. None added.

## Layout

- `\begingroup\sloppy ... \endgroup` added to sec2-sec5, as sec6 and sec7 already had (the longer `\repo` paths
  otherwise gave overfull lines).
- sec3 Table tab:stateids: p-columns and one math group per monomial, so the rows break.
- sec6: the long list of local symbols is split into separate math groups.

## Compile (drafting/editor/build/, pdflatex, bibtex, pdflatex twice)

`build/order14.tex` is `order14.tex` with `\input{sections/notation}` added after `\appendix`. 63 pages, no
errors, no LaTeX warnings (no undefined references or citations), bibtex clean. Overfull boxes: only the four of
`appA_cases.tex` (1.03pt, alignment, lines 12-84; also present before the edit). The edited sections have none
(before: 6, up to 63pt).

## Unresolved (for the supervisor)

1. **Letters reused locally in different sections** (each declared in its section, different subscript pattern or
   section): Γ (sec3 quadratic, sec4 Γ12, sec5 curve, sec6 2x2 matrix); Δ (sec3 Δ1-3, sec5 Δ0-6, sec6-7 Δ);
   Θ/θ (sec2 θ_j, sec3 Θ_i, sec4 Θ(i) and θN7, sec5 θ_l and Θ_G, sec6-7 θ_j); 𝒟 (sec4 cubic, sec5 discriminant,
   sec6 operator); ℰ (sec4 ℰ(ζ), sec6-7 node cubic); ℛ (sec4, sec5); 𝒩 (sec3 nilpotent operator, sec5 norms);
   𝒢 (sec3 𝒢_i, sec6 header polynomial); Λ (sec3 blocks, sec5 Λ(λ0,Y), sec7 Λ(v)); ψ (sec2, sec3, sec4, sec5 ψ_j,
   sec6, sec7 ψ_j); ν_j (moments of the stage-nine functional in sec3, sec6, sec7 with different normalizations;
   scalar ν in sec4); ρ (sec3 ρ1, ρ2, sec4 ρ, sec6 ρ0); δ (sec2 δ_j, sec3 δ, sec4 δ0, sec5 δ_f, sec6 δ_1);
   φ (scalars φ_i in sec3/sec4 proofs, polynomial φ in sec6-7); y (row in sec3-4, moments y_j in sec6-7);
   z (sec3 z_i, sec5 z, sec6 bold z); s (stage index, sec4 Q[s] and rank-six scalar, sec5 representative, sec7);
   R(·) and R_d (sec6) vs R_k(m); L_7, L_d, L_48 vs the operator L; T (sec4 mass product) vs T_k(s);
   M_1, M_2 (sec6) vs M(t); λ (sec2 generic eigenvalue as in the companion note, sec4 endpoint node λ=λ2).
   Removing all of these needs more letters than the note has; I suggest leaving them.
2. **p** is the order (sec2, quoted lemmas), a prime (sec3-7) and a polynomial variable (sec3-5). Not changed.
3. **𝕂 vs K**: kept (blackboard field, italic end polynomial); the notation table says so.
4. **ξ** is the opening node and, in sec5 and sec6, also the variable of the scale polynomials (stated in both).
5. sec6 points into the drafting folder: `\repo{writeup/order14/drafting/part4/checks.md}` (symbolic check of
   eq:bb-theta to eq:bb-row1). If the drafting folders are not committed, this pointer should go.
6. sec5 still says the simplification checks `o14_simpl_branch2_a/b` "are being checked now"; update when they finish.
7. `appA_cases.tex` (supervisor's file) uses relative `\repo{o14_...}` paths; the note no longer states a "relative
   to realization/checks/" convention, so the appendix needs either full paths or its own sentence.
8. `sec8_verification.tex` and `appA_cases.tex` were not checked for the renamed symbols; they contain none of the
   old names I searched for (κ, ζ_i, ϖ, w, P_4, G_b).
9. In sec3, N7 in opening II is written with Υ(ζ/ξ); this is Υ(ϰ), left as written.
