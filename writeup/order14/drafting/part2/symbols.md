# Symbols used in part 2 (`sec3_ab.tex`, `sec4_aa_ranks.tex`)

"Assumed" = expected to be defined in `sec2_setting.tex` (README Sec. 1 / `short_proofs.tex`); I restate the facts
I use as (S1)-(S5) at the start of `sec3_ab.tex`, so the supervisor can delete that list if sec2 states them.
"New" = introduced in part 2. README letters are given where I renamed them.

## Assumed from sec2 / the companion note

| symbol | meaning |
|---|---|
| (A, C, eta, b), n = 24, c_i | minimal generalized tableau, nodes |
| E_l, F_l, hat E_k, hat F_k, J, PP_k, \pair{f}{g} | as in DRAFTING.md |
| V_k = t PP_{k-1} | polynomials of degree <= k vanishing at 0 (I define it in the opening paragraph of sec3 in case sec2 does not) |
| T_k(s), U_k(s) | columns of E_k vanishing on stages 1..s, their polynomials |
| R'_6(s) | rows on reflected stages 2'..s' annihilating F'_6 (README R'_6) |
| K | end polynomial |
| prime ' | reflected tableau, stage i' = 25 - i |
| Pi | reversal matrix (from the reflection lemma) |
| N_7, N_9 | stage-seven and stage-nine functionals of an end (README F and N; I avoid README's "F_7" for the stage-seven functional because F_7 is a column space) |
| xi = c_4 = c_5, zeta = c_6 = c_7 (II), X = c_8 = c_9 (beta) | opening nodes of an end (README c, Y, X; short_proofs uses xi for c_4 = c_5) |
| varpi | the constant d != 0 of N_7 in opening I (README d) |
| varrho | proportionality in the stage-nine identities, possibly 0 (README H in Sec. 3, lambda in checks) |
| q | opening quartic t^2(t-xi)^2 (I), t(t-xi)(t-xi/2)(t-zeta) (II) |
| h | opening quintic in U_5(9): Jq (alpha), (t-X)q (beta) (README h; README Sec. 1 also uses h for bA - b(1-C); please keep that one as b\hat\mu_1) |
| theta N_7 | p -> N_7(t p') |
| \Ia, \Ib, \IIa, \IIb; types A, B | as in macros |

## New in sec3 (A-B pairs)

| symbol | meaning | README |
|---|---|---|
| (S1)-(S5) | labels of the recalled facts | - |
| A_I, C_I | principal submatrices on a block I of consecutive stages | A_0, C_0 |
| Z | A^2 - CA + AC | Z |
| x, f = sum f_i t^i | tail column of a type-A end and its quintic (left end) | x, f |
| y^{(14)}, y^{(15)} | the two rows of the type-B end with last entries at 14, 15 | - |
| rho_1, rho_2 | the double and simple node on stages 12-15 of a mixed pair | l, k |
| Gamma, Gamma_2, delta | quadratic, its leading coefficient, scalar in K = Gamma f + delta J^2 f | a+bt+ct^2, d |
| m | valuation of f at 0 (also used in sec4 with the same meaning) | m |
| nu_j | moments <J^2 f, t^j>, j = 1..6 | n_j |
| \mathcal C(f) | 7x5 coefficient matrix of f, tf, t^2 f, J^2 f, K | - |
| Upsilon(z) | z^3 (6z^2 - 15z + 10) | a = k^3(6k^2-15k+10) |
| (X_0 : X_1) | homogeneous coordinates of X | (u : v) |
| chi_j | X_1 nu_{j+1} - X_0 nu_j | h_j |
| Delta_1, Delta_2, Delta_3 | chi_1chi_3 - chi_2^2, chi_1chi_4 - chi_2chi_3, chi_2chi_4 - chi_3^2 | D, S, P |
| Theta_1..Theta_4 | the four auxiliary forms of IIb | A, B, G, E |
| \mathcal G_1..\mathcal G_4 | the four IIb generators | - |
| bold a(X), d(X), l_a, l_d | vectors and linear forms in the Ib proof | P_j, D_j, L(P), L(D) |
| \mathfrak A_sigma | ideal of the mixed system for state sigma | - |
| B_bullet | quotient of F_1009[f] by the minors (proof only) | B_d |
| Lambda = {10,11,12}, Lambda' = {13,14,15} | the three-stage blocks at the two ends | Q, S |
| W, W' | plane of restrictions of T_5(9) to Lambda; plane of right rows on Lambda' | W |
| bold u_1, u_2, u_3 | adapted basis in the invariant-line lemma (proof only) | - |
| z_1, z_2, z_3; z'_i, z'^*_i | normal-form bases of the B blocks, dual covectors | g, e, h |
| c(z) | node of an eigenvector z | lambda, mu |
| psi, psi' | covector annihilating W; column annihilated by W' | ell, u |
| varepsilon | the scalar in Z_{Lambda' Lambda} = varepsilon psi' psi | sigma |
| Y, \mathcal N, c_1 (roman), c_2 (roman) | block of the bridge, the nilpotent operator, the two nodes | H_{mu lambda}, N, Delta |
| gamma, gamma', gamma'' | scalars local to a proof | various |

## New in sec4 (A-A pairs)

| symbol | meaning | README |
|---|---|---|
| y, g | tail row of the right end and its quintic (reflected time) | y, g |
| lambda_1, lambda_2 | central nodes in case A1 | l, k |
| lambda_0 | common central node in case A2 | w |
| Gamma_12 | (t - lambda_1)(t - lambda_2) | G |
| u_0, u_1, u_2 | coefficients in the A1 identity for K | a, b, d |
| v_0..v_3 | coefficients in the A2 identity for K | a, b, d, e |
| S_f, Q_2(f) | span{f, tf, Jf}; span{f, tf, t^2 f, Jf, tJf, J^2 f} | same |
| G | node c_10 = c_11 of genuine F2 | G |
| F4, genuine F2 | the two flags | same |
| \hat g_i | <t^i, g> | L_i |
| \mathcal S | exponent set of f in the width lemma | - |
| varsigma, \tilde f, varkappa, Psi | scale f_2, rescaled quintic, recurrence parameter, quadratic in the rank-six proof | s, F, r |
| tau_i, r | coefficients of the dependent A2 shape (lambda_0 != 0); parameter of t^m + r t^5 | a_i, r |
| Phi_12, Phi_10, Phi_5 | irreducible gcd factors of the dependent A2 partner equations | - |
| v, omega | quintic of the tested end and the opposite column polynomial in the opening tests | v, (t'-(1-a))u or J F_phys |
| \bar p | image in V_6 / S_v | pi(p) |
| (T1)-(T4) | the opening tests | - |
| wp, L = Q[s]/(a) | degree-one place, number field | - |
| lambda | the nonzero central node in the endpoint case | k |
| beta, alpha_0, delta_0 | parameters of t(t-lambda) f = (alpha_0 + beta t) Jf + delta_0 J^2 f | b, a, d |
| F, F_i | shape of f in units of lambda | F |
| P_m(beta, lambda) | middle-moment curve | P_m(b,k) |
| beta', m', T | parameters of the right end and the mass product in the {0,1} lemma | c, -, T |
| \mathcal E(zeta) | divided stage-seven equation of F | E(Y) |
| L_xi | JF(xi) tF - xi F(xi) JF | L |
| sigma^(1), sigma^(2) | the two moment sequences in Ib F2 | u_i, v_i |
| t_1, t_2 | two roots of the Ia cubic | u, v |
| \hat zeta | zeta/xi (sec3 IIb proof, sec4 IIa valuation two) | k, y |
| \mathcal D(t), \mathcal D_zeta(X) | the IIb F2 cubic with roots zeta, X, G; its divided difference | D(t), D_Y(X) |
| P_21, Q_4 | factors of Res_zeta(D, E) | P_21 (W in the branch notes), quartic |
| Xi_1, Xi_2 | the two stage-nine functionals spanning the allowed N_9 | A(u), H(u) |
| Omega | Xi_1(F) Xi_2(J^2 q) - Xi_1(J^2 q) Xi_2(F) | Delta |
| \mathcal R, \mathcal R_zeta | Res_X(D_zeta(X), Omega); Res_zeta(D, R) | R1; r |
| \mathfrak I, \mathfrak u, \mathfrak e | branch-1 ideal I', nonzero divisor m, eliminant e | I', m, e |
| Gr | reduced Groebner basis of \mathfrak I | Gr |
| u_beta, u_xi, mu_Q, mu_p | resultants of the properness argument, multiplicities at zeta = infinity | u_b, u_c, mult |
| varpi_2 | constant in the alpha order-five stage-nine functional | z |

## Clashes to resolve when merging

- gamma, gamma', gamma'' (dummy scalars) clash with the density gamma(tau) of the companion note; tau_i clashes with
  trees tau. Both are local to proofs.
- The letter v is used for the tested quintic in the opening tests (sec4); short_proofs uses v for rows.
- omega (opposite column polynomial in the tests) clashes with the row polynomial omega of short_proofs (similar
  meaning: a polynomial of the other end).
- lambda_0 is README's w (A2 node); sec5 (other drafter) will probably use w or lambda_0; please unify.
- rho_1, rho_2 (mixed nodes, sec3) vs README's l, k; lambda_1, lambda_2 (A1 nodes, sec4).
- kappa is not used here (README Sec. 9 uses kappa = 1/56); I used varkappa only in the rank-six proof.
- \Z: macros.tex has no \Z; I wrote \mathbb Z. Proposed macro: \newcommand{\Z}{\mathbb{Z}}.
