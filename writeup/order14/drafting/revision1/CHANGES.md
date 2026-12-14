# Revision 1 of writeup/order14 (2026-12-14), keyed by the findings of drafting/review/REVIEW.md

Files edited: `sections/sec2_setting.tex`, `sec3_ab.tex`, `sec4_aa_ranks.tex`, `sec5_aa_curves.tex`, `sec6_bb.tex`,
`sec7_iib.tex`, `sec8_verification.tex`, `appA_cases.tex`, `notation.tex`. Not edited: `sec1_intro.tex`, `macros.tex`,
`order14.tex`. Snapshot before editing: `before/`; full diff: `diff.txt`. Build: `build/` (pdflatex, bibtex, pdflatex
twice): 64 pages, no errors, no LaTeX or BibTeX warnings, 4 overfull boxes (1.03 pt, the appA longtable, as before),
24 underfull boxes (appA and notation tables, and a few paragraphs of running text, as before). Verification
scripts written for this revision: `scripts/check_N7_V5.py` (finding 6) and `scripts/check_controls_residual.py`
(finding 28), with logs.

## Finding 0 (A2 endpoint orders, FINDINGS 257)
- sec5, text after lem:aac-endpoint: the computation is now said to be done at lambda_0 = 0 and, in the second check,
  also at lambda_0 = 1. Added a paragraph on `o14_a2_endorders_b` (F257): own plane model, own Newton-Puiseux
  expansion and own cut orders; 19 branches over 40 sheets, all 57 orders exact, 240 and 833 at lambda_0 = 0; at
  lambda_0 = 1 computed directly, 833 (regular) and 0 (mixed); identification of the plane model through one fiber
  modulo 999983 lifted by Hensel's lemma plus the residual-curve facts of F244; and the clause that four I_L lower
  bounds (of ChatGPT's table and of round4_a) are below the exact orders without changing the totals. Checked
  against F257 and `realization/checks/o14_a2_endorders_b/CHECK.md`, Sections 1-2.
- sec8: TODO removed; the sentence now cites F257 for the A2 endpoint orders.
- appA: 257 added to the "A2, independent central columns" row; the stale TODO removed.

## Errors (findings 1-4)
1. sec8 kind (ii) rewritten: ranks modulo p bound ranks over Q from below (the Macaulay matrices of sec3); gcd degree
   bound when the reductions are nonzero and one leading coefficient is a unit; a dimension of a quotient ring modulo p
   does not bound the dimension over Q in general (Q[x]/(px-1)); such bounds hold for Hilbert functions of homogeneous
   ideals (F178) and for schemes shown finite over Z_(p), which needs excluding points at infinity; the proof uses
   such a bound only in thm:branch1cert, where properness and the multiplicity at zeta = infinity are handled.
2. sec8: "The 60 check folders" replaced by "app:cases lists the 58 check folders of the steps of the proof; a few
   further folders, which check quoted inputs, are cited where those inputs are used". Count by script: 58 distinct
   `\repo` folders in the appA table, all existing under realization/checks/ (57 of the review plus
   `o14_aac_charges_second`, added to the A2 row for finding 5(c) below).
3. sec6 prop:gamma-p4: "degrees 2, 3 and 8 (squarefree parts)" -> "degrees 2, 3 and 6 (squarefree parts; the third is
   the squarefree part of a polynomial of degree 8)". Confirmed in `realization/one_more/order14_gamma_p4/NOTES.md`
   (B2: degree 8 = g h^2, deg g = 4, deg h = 2) and `o14_gamma_p4_b/CHECK.md` item 6; 24*6 = 144.
4. sec6 lem:src-IIb proof: "bidegree (324,420)" -> "of degree 420 in varkappa and 324 in chi". Confirmed in
   `cgpt_o14_round8_a/CHECK.md` 2.1 (k-degree 1068-648 = 420, X-degree 954-630 = 324; 324 roots X for fixed k) and
   consistent with the lemma statement and sec7 (poles of varkappa total 324).

## Finding 5 (status claims)
- As instructed, no claim changed. Added `% TODO(supervisor): finding 5, four steps pending second exact checks` at
  the end of the subsection "How the proof was checked" in sec8.
- 5(c), lem:aac-charges (supervisor's message, from `realization/checks/o14_aac_charges_second/CHECK.md`, read and
  compared): D1 the point is written explicitly as f proportional to lambda_0^2 t - 5 lambda_0 t^2 + 5 t^3, with
  (t - lambda_0)(tf - 2Jf) = 10 J^2 f (also verified by hand here), and the text says lem:depshapes treats degree five
  only; D2 "neither f nor g is a monomial, hence on X" replaced by: smooth point of Z, one component through it,
  f1 f5 g1 g5 not identically zero on it (order one), so by lem:aac-central(b) it is X; D3 the t^5 point: the constant
  section (t^5, f_11) is a component of Z of multiplicity five on which Q_L vanishes identically, and the branch of X
  is smooth, transversal, unramified, with lambda_0 - 1/2 = (5/4)s + O(s^2), s = f_4 in the chart f5 = g1 = 1, so the
  order 8 enters eq:aac-normord as it stands; D4 the lemma now says "exactly two" and "exactly eight" (the text notes
  that the argument uses only the lower bounds). The new folder is cited in the text and added to the appA A2 row
  (no FINDINGS number yet; please add it when recorded).

## Gaps (findings 6-11)
6. sec3, after the stage-seven display: added the extension of N_7 from V_4 to V_5 (r_7 in R'_5(7), r_7(C'-c'_7) in
   R'_4(6) = span{r_5, r_6}; moments of degree 1-3 fix the combination, degree 4 gives N_7(t^5) = 5 in opening I and
   varkappa^5 - Upsilon(varkappa) in opening II, the values of the formulas). Checked with SymPy
   (`scripts/check_N7_V5.py`: the 4 equations in 3 unknowns are consistent with unique solution; II gives
   -5 varkappa^3 (varkappa-1)(varkappa-2) = varkappa^5 - Upsilon(varkappa)).
7. sec2 lem:set-opening(c): added "In state alpha, a_{9,8} = 0 and Ax_q in T_5(9), so Jq in U_5(9); in state beta,
   (C-c_9)x_q in T_5(9), so (t-c_9)q in U_5(9)", with the proof ((r_9 A)_8 = (r_9)_9 a_{9,8} = delta_8 (r_8)_8 = 0 in
   state alpha; c_8 = c_9 in state beta). sec4 now cites lem:set-opening(c) "in the unscaled units of sec:ab" for h.
8. sec4 "The finite shapes": now states that every such H has multiplicity one or the factor is linear, by exact
   factorization over Z in `o14_section8_b` (CHECK.md Section 5, read), and why that gives one Galois orbit.
9. sec4, m = 2 paragraph: added that in Ia, Ib, IIa h lies in t^2 P, so if U_5(9) is not in t^2 P then h spans
   U_5(9) cap t^2 P, which contains fbar; in Ia this is impossible (h = Jq has valuation 3, fbar valuation 2). (The
   original "In Ib, IIa ..." sentence is kept inside this; IIb is not covered by it, since there h has valuation 1.)
10. sec6, change of basis on stages 13-15: now "as in the proof of lem:invline applied in the reflected tableau with
    the admissible line span{z'^*_1} of prop:bbblocks(b)", plus: stages 1-12 unchanged, the new T'_5(11) corresponds
    to W' cap span{z'^*_1} = 0 because z'^*_1(psi') != 0 (prop:bbblocks(c)), so both ends stay of type B. Checked
    against lem:invline's proof (the admissible line is placed at the last reflected stage of the block, original
    stage 13, the chain input).
11. sec3, second check of the certificates: added the projective reduction argument for the IIb charts (a common zero
    over Qbar scaled to be integral with a unit coordinate in each group reduces to a zero on a chart modulo a prime
    above 1,000,003), and that for affine systems a unit ideal modulo p says nothing (1 + px). Matches
    `o14_casesplit_b/CHECK.md` item 6.

## Notation (findings 12-22)
12. Density gamma(tau_w) -> tau_w! (sec2, two places; notation table). gamma now means only the state.
13. Polynomials named p in sec3, sec4, sec5 -> varphi (declared in each section's symbol paragraph); sec5 "p_1, p_2"
    sentence reworded without symbols; sec5 coefficients p_i -> varphi_i; sec6 pole orders p_1, p_2 -> ell_1, ell_2;
    Gb polynomials p_0, p_1, p_2 -> w_0, w_1, w_2. To free varphi in sec3/sec4 the proof-local scalars phi_i became
    theta_i (sec3 prop:mixed; sec4 lem:fourcols, prop:rank6, lem:rank6F2), and sec4's operator notation theta N_7 was
    written out as varphi -> N_7(t varphi'). sec5's rational function phi in the norms paragraph is now unnamed.
    p now means only the order (sec2) or a prime (elsewhere), as notation.tex says.
14. sec5: the variable of the scale sextic and of the related polynomials is now rho (Phi_fhat(rho), disc_rho, the
    1,728 points (varkappa, chi, rho), c_4 = rho, the resultant in (G, rho), lem:aac-local); the roots alpha_j there
    -> rho_j. The section's notation paragraph says c_4 is the scale xi of sec2, written c_4.
15. sec4: the shape parameter beta (and beta') -> omega (omega') throughout (82 occurrences, state lines excluded);
    alpha_0 and delta_0 eliminated by writing their values in eq:endpointrel; u_beta, u_xi -> R_{zeta xi},
    R_{zeta omega} (index = eliminated variables, as R_zeta). sec5 beta_i -> f_{i+1} (beta_i was the coefficient of
    t^i in f/t). sec6: alpha, beta_d, beta_s and alpha, beta reworded without symbols; traces beta_0, beta_1 ->
    sans-serif t_0, t_1. sec7: sequences alpha_j, beta_j -> sans-serif a_j, b_j.
16. sec6 notation paragraph: a prime on a polynomial is a derivative; the tilde marks reflected objects for the
    polynomial objects introduced in sec6; spaces, rows and stages of the reflected tableau keep the prime of
    sec:cuts (F'_6, R'_6(9), E'_5, T'_5(9)), as in notation.tex.
17. notation.tex: x, f, y, g (and lambda's, h, Q_2, F4/F2, G, which follow) moved to a new group "Shared by sec3,
    sec4, sec5 (elsewhere x, f, y, g are generic)"; added a row for branch 1, branch 2.
18. sec6: L_d -> Lambda_d (proof-local in lem:src-IIb; sec7's Lambda is local to sec7); R(Omega_2) removed by writing
    H_IIb = Res_{Omega_2}(E, Res_xi(P_6, P_7)); R_d -> Phi^0_d; Gb R(varkappa) -> calligraphic R(varkappa);
    sigma_1, sigma_2 (Gb) expressed through the global varsigma_1, varsigma_2 ((t-varsigma_1)(t-varsigma_2));
    places P -> fraktur p in sec6 and sec7 (as in sec5), so P_6, P_7 are the only P's there.
19. sec4: shape-test polynomial H -> varphi; lem:place's a in Z[s] -> fraktur a ("irreducible polynomial in one
    variable"), factors a(beta) -> fraktur a(omega); index a in (a,d) -> ell; v_0..v_3 (eq:A2K) -> k_0..k_3 (and the
    Phi_k index removed: "Phi_12, Phi_10, Phi_5, each irreducible of the degree given by its index"); T in lem:01
    eliminated ("this product"); Q_4 and c eliminated by wording ("a rational constant, the cube of a polynomial
    proportional to fbar(xi)/xi, and P_21"); varsigma = f_2 written as f_2; s -> z (also in sec8). Symbol paragraph
    updated.
20. sec2: delta_j removed from the proof-local list; "the coefficients delta_j of lem:set-opening are local to that
    lemma and its proof".
21. sec6: "9p_0" -> 23,814 (F242: "deg(tau)_inf <= 9 p0 = 23,814"); 20898 written 20,898.
22. Reflection convention: sec2 unchanged (earlier state on the left). sec6 now says that sec:cases lists pairs with
    the earlier state on the left, and that in sec6 the reflection lemma is applied once more so that the end with
    the earlier state is on the right, the source. Mathematics unchanged.

## Minor (findings 23-30)
23. See 5(c), D1: the cubic is written explicitly and attributed to ChatGPT's Section 6; lem:depshapes covers degree
    five only.
24. sec7: "64 of the 78 Newton groups" -> "64 of the 78 Newton branch records" (round10_a CHECK.md calls the 78
    "Newton branch records"; round10_b counts them as 78 groups; the table's "34 branch computations" kept).
25. sec2 case list: branch 1 (A1, exactly one endpoint node) and branch 2 (A1, neither) defined, "following
    [ChatGPTo14]". appA rows renamed: "A1 with central nodes {0,1}; branch 1 up to its remaining component",
    "Branch 1 (A1, one endpoint node): the remaining component", "Branch 2 (A1, no endpoint node)".
26. sec3: "(C-rho_1)Ax in T_7(15), whose polynomials form U_7(15) = span{K, J^2 f}".
27. sec7: "row-2 scale polynomial" -> "the scale polynomial P_6 (with nu_0 taken from row 2 of eq:bb-rows, whose
    coefficient 2 Omega_2 Omega_1 of nu_0 is cleared)"; consistent with sec6 (leading coefficient theta_6 nu_6 times
    the cleared factor).
28. sec3 tab:controls caption: residual = coefficient of t^7 in (1+ut+vt^2)f + wJ^2f - K modulo the prime. Recomputed
    all four rows (`scripts/check_controls_residual.py`): relations hold through degree 6 and the t^7 coefficients
    are 10, 6, 22, 10, as listed.
29. sec6 lem:src-Ia proof: the Ia moments are now cited to F242 (item Q13, rederived by hand in both checks).
30. lem:aac-w (sec5) deleted; its three uses now cite lem:fourcols(b) "applied at both ends". sec2 case (2) shortened
    to the statement plus a citation of lem:A1A2; the fuller argument (U_6(13) a line by lem:set-pivots, monomial
    excluded by lem:set-types) moved into lem:A1A2's proof in sec4; Figure 1's leaf now cites lem:A1A2.

## Other changes
- sec5: the display defining b, d and Q(f;S) split into a gather* (it was 11 pt too wide after finding 15).
- sec3: paragraph break after the new N_7 paragraph.

## Unresolved or for the supervisor
- Finding 5 (a), (b), (d): unchanged, TODO in place. 5(c) now has the second exact check `o14_aac_charges_second`
  (no FINDINGS item number yet; add it to the appA A2 row and to sec5 when recorded).
- Letters still reused across sections with different local meanings (allowed by the editor's policy, but listed):
  omega (sec4 shape parameter; sec6 nodes omega_1, omega_2 and D_omega); rho (sec4 dependent-shape coefficient;
  sec3 nodes rho_1, rho_2; sec5 variable of the scale sextic); theta_i (sec3/sec4 proof scalars, sec5 minors, sec6/7
  theta_j); k_i (sec4 eq:A2K) vs k_f, k_g (sec5) and k_1..k_4 (sec6); w_i (sec6 Gb polynomials) vs the word w of sec2;
  Phi (sec4 Phi_12..., sec5 scale sextic, sec6 Phi_d, Phi^0_d). Within each section I found no remaining letter with
  two meanings among the ones the review lists.
- Figure 1: the leaves "one endpoint node" / "no endpoint node" were not relabeled "branch 1" / "branch 2" (the case
  list defines them); easy to add if wanted.
- The extension in finding 6 and the argument in finding 7 are new short arguments in the note (not quoted from a
  check record): finding 6 rests on the SymPy computation above, finding 7 on the hand argument given in the proof.
