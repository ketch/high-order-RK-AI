# Checks of part 2 (sections `sec3_ab.tex`, `sec4_aa_ranks.tex`)

Date: 2026-12-14. Drafter of part 2 (AI agent). Every displayed formula and every number in the two sections,
with where it was verified and how. "README" = `cgpt/order14-24/README.md` (read only). Check folders are under
`realization/checks/`. "Own" = recomputed here with the small sympy scripts in `check_code/` (laptop, seconds; output
in `check_code.log`). Labels: [X] exact recomputation here; [S] matched against the source text; [C] matched against
a check record (CHECK.md or log) of a twice-checked item.

## Section 3 (A-B pairs)

| statement in the draft | verified | how |
|---|---|---|
| (S1)-(S5): dims 11,14,17; pivots 2..6, 2..8, 2..10; dim T_7(s)=17-s (s<=16), dim T_6(s)=14-s (s<=14); injectivity s>=10, s>=8; K'(0)=K(1)=1, pairing B(t^i,t^j)=i!j!/(i+j+1)! | S, C, X | README Sec. 1; `order14_24_a` items 3-10; own `chk1.py`: B(K,t^j)=0 (j=1..6), K'(0)=K(1)=1, B symmetric |
| Z acts as J^2 p - tJp + J(tp) = 0; Pi Z^T Pi is the reflected Z | X (hand) | integration by parts; transposition computed by hand in the proof |
| Lemma squarezero (ad C diagonalizable, kernel and image meet in 0) | S, C | README Sec. 2; `order14_24_a` item 15 |
| Prop mixed (a): order of elimination of Z entries 13,12 / 14,13 / 14,12 / 15,14 / 15,13 / 15,12 | X (hand) | redone by hand; README Sec. 2; `order14_24_a` item 14 |
| Prop mixed (b),(c): two node values, c_15 = second node, K = Gamma f + delta J^2 f, Gamma(0) f_1 = 1, 429 = f_5 (lc Gamma + delta/42) | S, C, X | README Sec. 2; `order14_24_a` items 18-19 (429 = f_5(c + d/42)); J^2 t^5 = t^7/42 |
| (2) nu_j = sum f_i i! j!/(i+j+3)! | X | own `chk1.py` (i=3, j=4: 1/25200 both ways) |
| 21 minors of the 7x5 matrix, quartic forms | S, C | README Sec. 2; C(7,5)=21 |
| stage-seven functionals I: h'(xi)+varpi h'(0); II: h(zeta) - Upsilon(zeta/xi) h(xi), Upsilon = z^3(6z^2-15z+10) | S, C, X | README Sec. 3; `order14_proof/NOTES.md` Lemma 2; own `chk1.py`: Upsilon(k) = Jq(k)/Jq(1) for q = t(t-1)(t-1/2)(t-k) |
| (3) alpha: N_9(Jh) = rho N_7(h); beta: N_9((t-X)h) = rho N_7(h), N_9(J^2 q) = 0 | S, C | README Sec. 3 [Q]; `order14_24_a` item 20; FINDINGS 241 ("Levels") |
| Ia: nu_j/(j(j-1)) geometric, j = 3..6 | X (hand) | from (3) with h = t^{j-1} |
| Ib: 60 J^2 q = 2t^6 - 6t^5 + 5t^4; recurrence; gcd(l_a, l_d) = 1 | X | own `chk1.py`, `chk2.py` |
| Table 1 (both identities, both states) | X | own `chk2.py`: both identities vanish identically on the Ib and IIa parametrizations |
| IIb: chi recurrence, 6chi_5 - 15 xi chi_4 + 10 xi^2 chi_3 = 0, Delta_2 = (xi+zeta)Delta_1, Delta_3 = xi zeta Delta_1, Theta_1 + xi Theta_2 = 0, Theta_3 + xi Theta_4 = 120 Delta_1 N_9(J^2 q) | X, C | hand expansion (written out while drafting); own `chk1.py` for 120 J^2 q = 4t^6 - (9c+6Y)t^5 + (5c^2+15cY)t^4 - 10c^2Y t^3; `order14_24_a` item 24 (all four generators vanish on the physical parametrization) |
| bidegrees (3,3),(4,4),(6,5),(8,6) | X (hand), S | from bidegrees (1,0) of nu_j and (1,1) of chi_j |
| Table 2: Ia degree 5, 210x126, rank 126; Ib, IIa degree 9, 2982x715, rank 715; IIb (12,10), 3030x2365, rank 2365; 20,020 columns; quotient dims 1,5,15,35,55,...,215 | S, C | README Sec. 4; `order14_24_a/logs/macaulay.log` (same sizes/ranks, quotient dims, IIb: minor rank 1605, quotient 215, 10795x2365 rank 2365, uncompressed 20020/20020); 210 = 21*5 + 3*35, 2982 = 21*126 + 210 + 126, 11*C(16,4) = 20020 checked by hand |
| check B route: no standard monomial in degrees 5, 9, 9 mod 1000003; IIb ten charts unit ideal; relaxed: 30, 120, 120 standard monomials | C | `o14_casesplit_b/logs/s4_msolve_small.log`, `s4_iib_charts.log` |
| Table 3 (relaxed zeros) | S, C | README Sec. 4 table; `order14_24_a` item 28 (own `controls.py` reproduced all four) |
| Ib planted control uninformative (rank 655 of 715 at 29) | C | `order14_24_a` item 29 |
| Lemma invline, Cor samelines | X (hand), C | README Sec. 5; `order14_24_a` items 30-31 |
| Prop bbblocks (a)-(d) and the bridge formula | X (hand), C | README Sec. 5; `order14_24_a` items 32-36 (bridge formula symbolically); `o14_casesplit_b` item 7 (reading) |

## Section 4 (A-A pairs: ranks and endpoint cases)

| statement | verified | how |
|---|---|---|
| Lemma A1A2: (Zx)_13 = (c_12 - c_13) a_{13,12} x_12 | X (hand) | entrywise |
| (4) six moments t^a J^d f, d >= 1, a + d <= 3; mass determinant (5) | X (hand), C | README Secs. 6, 7; `o14_casesplit_a` items 6.2, 7.2 |
| (6) eight A2 moments; coupling y_13 a_{13,12} x_12 | S, C | README Sec. 6; `o14_casesplit_a` item 6.6 |
| Lemma fourcols; (7) coefficient 1/(lambda_1 lambda_2); (9) v_0 = -1/lambda_0 and the coefficient formula for t^j, j = 2..7 | X, C | own `chk5.py` (formula checked for all j = 2..7 symbolically); README Sec. 6; `o14_casesplit_a` items 6.3, 6.12 |
| lambda_0 not in {0,1} for independent columns | S, C | README Sec. 6; `o14_simpl_misc_a` 3b, `o14_simpl_misc_b` 3b (supervisor's note) |
| Lemma flags: deg h = 5 in every state; deg f = 5 | X (hand), C | README Sec. 7; `o14_casesplit_a` 7.1 |
| Lemma width (rows (i+2)(i+3), i+3, 1, etc.) | X (hand), C | README Sec. 7; `o14_casesplit_a` 7.2; `o14_casesplit_b` 16 |
| Prop rank6: gamma_3 = -2 gamma_1; f = t + nu t^5 gives gcd nu^2; recurrence (5-i)(1+(i-1)kappa)/(2i(i+1)); det -(kappa+1)/5760; shapes kappa = 1/j, varsigma = -2j; table of f; kernels | X, C | own `chk3.py`: recurrence, det -(z+1)/5760, the five f vectors (1,-14,56,-84,42) ... (1,-22,132,-286,1001/5) and K in Q_2(f) at each; `o14_casesplit_a` 7.3-7.6 (gcd nu^2, Groebner basis last element, kernels) ; `o14_casesplit_b` 17-18 |
| identity (t-G)Jp - J^2 p = J((t-G)p) | X | own `chk5.py` |
| opening tests T1-T4, multidegrees (2,1,1), (2,1,0), (5,3,0) | S, C | README Sec. 6; `o14_casesplit_a` 6.10-6.11; `o14_branch1_b` Sec. 4 (lifting re-derived) |
| Lemma depshapes: D = (5-m) 7 = (n-m)(n+2) at n = 5; recurrence | X | own `chk2.py` (residual zero for m = 1..4 at w = 1; m = 1 gives the d = 7 shape) |
| gcd table for n = 5: (lambda_0-1)^3 * deg 12; 10; 5; none; zero node r = -165, -110, none, all | S, C | README Sec. 6 table; `o14_casesplit_a` 6.7 ("(1,5): (w-1)^3 and 12"); `o14_casesplit_b` 10 |
| m = 4, lambda_0 = 0: g-hat_5 = g-hat_6 = g-hat_7 = 0 => B(Jf,g) = 0 | X (hand) | computed in drafting (2x2 determinant r/(m+2) - r/(m+1) != 0) |
| Table 4 (orbits, primes 1009, residues 500, 287, 577, -165 = 844, -110 = 899, ends) | S, C | README Sec. 6 exclusion table (rows with n = 5); `o14_casesplit_b` item 13 at primes 3001-3023 |
| A2 control g = (t - 16t^2 + 72t^3 - 120t^4 + 66t^5)/66 | S | README Sec. 6 [X there]; not recomputed here |
| (10) endpoint relation alpha_0 = -lambda(m+1), delta_0 = 7(6-beta), recurrence, F_5 formulas | X | own `chk4.py` (residual 0 for m = 1, 2; F_5 = (b-9)...(b-12)/120 and (b-10)(b-11)(b-12)/60) |
| P_m: total and lambda-degree 10 (m=1), 5 (m=2); factors lambda^6, F_5 factors; integer leading coefficients 37102665600, 240240 | X | own `chk4.py` (the leading coefficients are no longer printed in the draft) |
| Lemma 01 (cofactor certificate; zeros (1,9), (0,10), (1,10) without T) | S, C | README Sec. 8; `o14_casesplit_a` 8.2, `o14_casesplit_b` 20 |
| G differs from both central nodes ((Zx_0)_12 = a_{12,11} a_{11,10} (x_0)_10) | X (hand), C | README Sec. 8; `o14_section8_b` step 5 |
| m = 1 F4: U_5(9) = span{F, tF'} | X (hand), C | `o14_section8_b` step 6 |
| Ia F2: (tF - 2JF)/t^3 multiple of (t-G)(6t^2 - 15 xi t + 10 xi^2); 4(t1+t2)^2 = 15 t1 t2 | X | own `chk5.py` (J[t^2(t-c)^2]/t^3 = (10c^2 - 15ct + 6t^2)/30; relation verified) |
| Ib F2: sequences sigma^(1), sigma^(2); minor on F, J^2 q (correction) | S, C | README Sec. 8 (current text already says F, J^2 q); `o14_section8_b` correction 1 |
| IIa F2: minors on degrees {2,3,4,5}, {2,3,4,6} | S, C | README Sec. 8; `o14_section8_b` step 10 |
| IIb F2: content xi^3 (beta - 9); Res_zeta(D,E) = c Q_4^3 P_21, P_21 bidegree (21,21) | C | `o14_section8_b` Sec. 6 and `o14_branch1_b` steps 8, 11 |
| quartic component factors 1,1,1,5,42 | C | `o14_section8_b` Sec. 3 table |
| m = 2, Ib: gcd x^2 (x-1)^2; x = 0 and x = 1 values | X | own `chk6.py` (gcd x^2(x-1)^2; at x = 0 moments (1,0,0,0,0); at x = 1 proportional to j(j-1)) |
| m = 2, IIa: rows y^j - a, j(y^j - a), j(y^{j-1} - a); gcd y^7 (y-1)^5 (6y^2-15y+10) | X | own `chk5.py`; matches `o14_section8_b` correction 2 |
| m = 2, IIb: tF' not in S_F; gcd of 4x4 minors (beta-10)^2(beta-11) | X | own `chk7.py` (new in the draft; replaces the README's coefficient argument) ; for m = 1 the gcd is (beta-9)^2(beta-10) (not used) |
| Table 5 factor lists | C | `o14_section8_b` Sec. 3 table and `cands.txt` (m = 1: 16 factors b-4..b-8 and degrees 2,3,3,3,5,6,10,3 (181b^3...),15,12,42; m = 2: 11 factors b-6..b-9 and degrees 2,2,3,3,3,3,10) |
| Lemma v2f4: content lambda^4 (b-11)(b-10)^2; factor lambda^4 (b-12)(b-6); resultant (b-12)^6 (b-11)^8 (b-10)(b-8)^8 (b-7)^4 (17b^3 - 199b^2 + 96b + 3312) | C | `o14_section8_v2f4_exact/CHECK.md` Secs. 3.2-3.4 (FINDINGS 243; rerun by the supervisor) |
| 43 orbits: 23 (sum 1129) and 20 (sum 242), largest 420; integer values -5..2, degree-14 factor | C | `o14_section8_b` CHECK Sec. 5 and `logs/s3_orbits.log` (H-degree sums recomputed by hand: 1084 + 45 = 1129) |
| remaining component: Xi_1, Xi_2 (Xi_2((t-X)p) = xi^5 N_7(p)); D_zeta(X); Omega; R; ideal I; u = xi zeta (zeta - xi) lc(D) | S, C | README Sec. 8; `o14_branch1_b` steps 13-15, Sec. 3 |
| e: degree 97, factors 1,1,3,10,12,22,48 (b-5, b-6), 43 primes | C | branch notes, Results items 2-3; `o14_branch1_b` Sec. 4 item 1 |
| Gr: 96 elements, 510 standard monomials; commuting multiplication matrices; I in <Gr>; e^2 u^6 in <Gr>; controls e u^6, e^2 u^5, (e+1)^2 u^6 not in | C | branch notes "exact chain completed"; `o14_branch1_a` CHECK (FINDINGS 208) |
| (iii): formal degrees 3, 18; (21,228), (21,258); deg u_beta <= 5418, coefficient of b^5418 mod 1073741789 = 254935937; deg u_xi = 7396 with leading coefficient nonzero mod p; special fibre <= 510, mu_p <= 120; mu_Q >= 120 from a degree-12 field | C | `o14_qi_E/NOTES.md` Part 1 (FINDINGS 245); `o14_qi_Q23_b` (FINDINGS 249: 254935937, 7396, 117090861) |
| seven e-orbits, Res_b(a, P_1) irreducible of degree 10 deg a; places (1009,6,723), (1019,5,368), (1019,582,105), (1009,932,620), (1009,424,755), (1009,712,369), (1031,749,401) | C | branch notes Results items 4-5; `o14_branch1_b` Sec. 4 (primes 5003, 5011); FINDINGS 245 (14 new places) |

## Not recomputed here (quoted with their check records)

The Macaulay ranks, the gcd tables, the opening-test exclusions (5 dependent A2 orbits, 43 finite-shape orbits, 7 e-orbits), the cofactor certificate for {0,1},
the branch-1 Groebner data and the properness inputs. Each is checked twice in the folders cited in the table.
