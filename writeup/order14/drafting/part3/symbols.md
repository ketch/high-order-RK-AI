# Symbols introduced in sections/sec5_aa_curves.tex (part 3)

Used from other sections (meaning assumed as in the sources): A, C, b, c_i, J, K (end polynomial), K_1..K_7 (its
coefficients, displayed again in Sec. 5), T_k(s), U_k(s), V_k = tP_{k-1}, \pair, Q_2(f), f, g (left and right
quintics), w (common central node in A2), primes for the right end, F2/F4 flags, \IIb, the stage-seven and
stage-nine rows. Labels I rely on: sec:setting, sec:cuts, sec:cases, sec:aa-ranks.

| Symbol | Meaning | Where |
|---|---|---|
| zeta(t) = sum zeta_i t^i | normalized quintic, f(t) = c_4^5 zeta(t/c_4) | (eq:aac-zeta) |
| zeta(kappa,xi) = (zeta_1..zeta_5)(kappa,xi) | the five shape polynomials of bidegree (14,8) on the regular component; also the shape map Gamma~ -> P^4 | Lemma aac-oneend |
| Delta_0..Delta_6 | signed maximal minors of the 7x6 coefficient matrix of Q_2(zeta) (Delta_i omits the row of t^{i+1}, sign (-1)^i) | Lemma aac-scale |
| lambda | indeterminate for the opening scale c_4 (in Phi and in the resultant R) | (eq:aac-phi) |
| Phi_zeta(lambda) | scale sextic sum K_{i+1} Delta_i lambda^i | (eq:aac-phi) |
| psi_j, u | physical normal Delta_{j-1} c_4^{j-1}; u in V_6 with pair(t^j, u) = psi_j | proof of Lemma aac-double |
| S^L_j, S^R_j | stage-eleven moments of the left/right end in A2 | (eq:aac-SLR) |
| kappa, xi | normalized IIbeta opening parameters c_6/c_4, c_9/c_4 (ChatGPT: k, x) | before Lemma aac-oneend |
| h | the IIbeta member t(t-c_4)(t-c_4/2)(t-c_6)(t-c_9) of U_5(9) | (eq:aac-h) |
| G | double node c_10 = c_11 in genuine F2 (also an indeterminate in F_S, B_S) | before Lemma aac-oneend |
| Gamma, Gamma~ | regular curve Gamma(kappa,xi) = 0, bidegree (48,29); its normalization | Lemma aac-oneend, Sec. 5.2 |
| S, S_j, S^G_j, S^G | stage-eleven moment functional, S_j = S(t^j), S^G_j = S_{j+1} - G S_j, S^G(p) = S((t-G)p) | before Lemma aac-prefix |
| theta_0..theta_3, Theta_G(t) | signed 3x3 minors of the Hankel matrix (S^G_{1+i+l}); Theta_G = sum theta_l t^l | before Lemma aac-prefix |
| sans D, E, U, V | the four moments (eq:aac-DEUV) (ChatGPT: D, E, U, V) | (eq:aac-DEUV) |
| sans F_S, B_S | opposite-prefix polynomials of degrees <= 7, 12 (ChatGPT: F, B) | (eq:aac-FB) |
| frak p, tau, s, m | place of Gamma~, uniformizer, primitive local representative s = tau^{-m} zeta | Sec. 5.2 |
| epsilon | indeterminate in the degree-123 norm | after Lemma aac-123 |
| mathcal D, mathcal D_* | discriminant of Phi_zeta (degree 60 in zeta); D / (zeta_1^10 zeta_5^5) (degree 45) | Lemma aac-div |
| nu_i, check nu, check nu_i, i_0, i_1, r_j | orders of Delta_i(s) at a place; their lower convex hull (+infinity outside [i_0,i_1]); root valuations | Lemma aac-local |
| L_48 | irreducible degree-48 polynomial of the rank-loss orbit | Lemma aac-rank |
| mathcal A | reduced residue algebra of degree 1728 at p = 65537 | proof of Lemma aac-simple |
| mathcal Z | incidence of the eight central equations over w not in {0,1} | Sec. 5.3 |
| Xi, Xi~ | the residual central curve (degree 40 over w) and its normalization | Lemma aac-central |
| d_f, d_g | hyperplane degrees on Xi~ (<= 125) | Lemma aac-central |
| varpi, varpi' | linear forms (1,3,-4,7,13), (5,-2,9,4,-7) on quintic coefficients (ChatGPT: h, y) | Norms paragraph |
| chi_f, chi_g | normalizing norms of varpi(f), varpi(g) (ChatGPT: H_f, H_g) | Norms paragraph |
| Norm_F, a, b_f, b_g | norm of a section F of degrees (a; b_f, b_g) | (eq:aac-norm) |
| a_0..a_4, m_0..m_4, sans b, sans d, mathcal Q | coefficients of f/t, moments S(J^2 t^{i+1}), entries and the 4x4 common-quartic cut (ChatGPT: Q) | Cuts paragraph |
| q_G | quotient of f by t - G, remainder discarded | after Lemma aac-cuts |
| mathcal K_4 | Hankel determinant det(S_{1+i+j})_{0<=i,j<=3} (ChatGPT: J_4; renamed because J is integration) | Cuts paragraph |
| mathcal R, mathcal I | degree-129 multihomogeneous resultant; degree-69 regular cut (ChatGPT: I) | Cuts paragraph |
| Q_L, Q_R, I_L, I_R | the cuts on Z at the left/right end | after Lemma aac-cuts |
| z | parameter in the same-point norms | (eq:aac-psi) |
| Psi^mix_z, Psi^reg_z, mathcal N_L | the three norms | (eq:aac-psi) |
| Lambda(w,Y), Upsilon^f_i, Upsilon^g_i, Y | exact cover of Xi over Q(w) (ChatGPT: P, U_i, V_i), Y = varpi'(f)/varpi(f) | after Lemma aac-endpoint |
| vartheta_4(w) | 66w^4 - 132w^3 + 84w^2 - 18w + 1 (ChatGPT: B) | before Lemma aac-charges |
| mathcal M | quotient N_L / ((2w-1)^10 vartheta_4^2) | proof of Prop aac-a2 |

Possible clashes for the supervisor to check against other parts: h (other parts may use h for the distinguished
opening member, same meaning here); G (double node, as in README Sec. 7); lambda (also used by ChatGPT as pencil
parameter; I do not use the pencil parameter by name); m_i (only inside the definition of the cut Q); alpha
(used once in the proof of Lemma aac-prefix for kappa^3(6kappa^2-15kappa+10), as in the sources; rename if alpha is
taken); N (the stage-nine moment functional, inside the proof of Lemma aac-prefix).
