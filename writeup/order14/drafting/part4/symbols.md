# Symbols introduced in sections 6 and 7 (part 4)

ChatGPT's names in parentheses. Every symbol below has one meaning in sections 6-7.

| Symbol | Meaning | ChatGPT |
|---|---|---|
| V_k | t P_{k-1}, polynomials of degree <= k vanishing at 0 (restated; may already be in sec:setting) | V_k |
| K | t - 27t^2 + ... + 429t^7, kernel of B(., V_6) on V_7, K'(0) = K(1) = 1 (restated from sec:cuts) | K |
| x_K | multiple of the last coordinate vector with polynomial K | K (as a column) |
| a_1 | linear coefficient a'(0) of a polynomial a | a'(0), f_1 |
| omega_2, omega_1 | double and simple node of the block on stages 13-15 (left time) | y, z |
| tilde omega_2, tilde omega_1 | the same for the block 10-12, reflected time | (opposite nodes, mu) |
| D_omega | (t - omega) a' + omega a_1 K' | D_z |
| X_d, X_s | basis of T_6(12) with unit entries at stages 13, 14 | W (two components) |
| Gamma, r_d, r_s | 2x2 matrix and scalars in the identities (C - omega)X = Gamma A X + r x_K | M, v |
| Z | A^2 - CA + AC (probably also in sec:ab) | Z |
| f | polynomial of X_s (simple-node eigenvector) | f |
| phi | D_{omega_1} f + sigma f (double-node eigenvector) | u |
| sigma, varphi | scalars: sigma = 1 - Gamma_ss; (D_{omega_2} + 1) phi = varphi f | s, beta |
| U (calligraphic), tilde U | polynomial image of T_6(12), and of the reflected T_6(12) | U, U' (W, W') |
| L, tilde L | node operators on the two planes | L, L' |
| H(a,g) = \dpair | derivative pairing B(a', g) - a_1 g_1/56 (macro \dpair) | H, mathcal H |
| N(a,g) (calligraphic) | companion pairing B(t a', g) | T, mathcal T, T_0 |
| tilde S | t g' + g - (tilde L g)' + (tilde L g)_1 K' (includes the identity) | S' + I, T', S |
| Psi | reflected trace det(tr(L S) I - tr(S) L) | tau |
| xi | opening node of the source end at stages 4,5 = physical scale | c (= c'_4) |
| m_j(f), nu_j | B(Jf, t^j) = xi^j nu_j; nu_0 = m_0(f) | m_j, n_j, theta = n_0 |
| theta_j | (54, -675, 3300, -7425, 7722, -3003) | A |
| Omega_2, Omega_1 | (1 - omega_2)/xi, (1 - omega_1)/xi | D, T |
| P_6, P_7 | the two scale polynomials (degrees 6, 7 in xi) | P, Q |
| epsilon | parameter of opening I | d |
| kappa | normalized opening-II node | k |
| chi | normalized beta node | X, x, a |
| lambda_0 | inhomogeneous coefficient of the I-beta moment recurrence | H, lam |
| upsilon_1..3, upsilon | cofactors of rows 4-6; Omega_1 = upsilon_1/upsilon | (t, s_0, b_0, e), u |
| zeta_1, zeta_2 | source coordinates (base, fibre) | (a, b) |
| d_1, d_2 | degrees of zeta_1, zeta_2 on the normalization | d_a, d_b |
| C (calligraphic), S (calligraphic) | source curve polynomial; normalization of the source curve | C |
| C_IIb | exact plane curve of the II-beta source, bidegree (324, 420) | C(k, X) |
| E (calligraphic), E_3 | II-beta node cubic and its leading coefficient | E, E_3 |
| delta | II-beta pure-direction factor | delta |
| H_IIb, L_d | first-pivot resultant; forced factors | H, L_d |
| e_1..e_4 | bidegrees of P_6, P_7 | (r,s), (u,v) |
| y, z (bold), Xi | round-9 moment vectors and the 6x6 determinant | U, M, h |
| Sigma, Sigma_2, Sigma', J (calligraphic) | shift operators on moment vectors; multiplication by the index | l, H, P, J |
| mu_P, pol_P | min_j ord_P y_j; pole order | m, p_tau |
| Q, G | certificate polynomial and header of Psi Q = G partial C | U, H |
| F_d, R_d | irreducible header factors; zero-scale factors | F, R_d |
| g_0, Q^sharp, mathfrak a | local names in proofs | J, A |
| lambda_P, pi_P | local charges in 3 ord Xi - pol Psi >= 3 lambda - pi | b, p |
| sigma_1, sigma_2 | coefficients of the quadratic factor in G_b | s, p |
| rho_0, psi, psi_0 | local names in the boundary proof | r |

Possible clashes with other sections to check when merging: Z (sec:ab), q (opening quartic; I use q(j) locally in the
I-alpha guard proof), h (defect row of short_proofs; I avoided it), lambda_0 vs lambda_P (distinct subscripts).
