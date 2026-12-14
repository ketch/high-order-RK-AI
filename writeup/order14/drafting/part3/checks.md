# Checks of sections/sec5_aa_curves.tex (part 3)

Each line: statement in the draft, where verified, how. "QC" = `quick_checks.py` in this folder (SymPy, exact,
a few seconds; all assertions pass). "RC" = `recount_places.py` in this folder, run on
`realization/checks/o14_qi_Q19_b/logs/bases` (own parser and own hull routine; output: 66 leaves, 0 mismatches).

| Statement | Verified against | How |
|---|---|---|
| K_1..K_7 = 1, -27, 225, -825, 1485, -1287, 429; K pairs to zero with t^1..t^6; K'(0) = K(1) = 1 | cgpt README Sec. 1 | QC, exact |
| First row of inverse Gram (pair(t^i,t^j))_{1..6} = (-336, 7560, -50400, 138600, -166320, 72072) = (-56(7-j)K_j) | interior/README.md Branch 2; o14_qi_D_a/q20_hand.md Sec. 5 | QC, exact |
| u_1 = -56(6 Phi(c_4) - c_4 Phi'(c_4)) with psi_j = Delta_{j-1} c_4^{j-1} | same | QC, symbolic identity |
| Orders of Delta_0..Delta_6 in zeta_1 >= (0,1,2,2,2,2,2), in zeta_5 >= (1,1,1,1,1,1,0); Delta_i forms of degree 6 | last_pair/README.md "A1. Degree on the curve of shapes"; o14_branch2_a CHECK (F1) | QC: exact orders are (0,1,2,2,2,2,2) and (1,1,1,1,1,1,0) |
| Rows t^2 = (zeta_2, zeta_1, 0, zeta_1/2, 0, 0), t^7 = (0, 0, zeta_5, 0, zeta_5/6, zeta_5/42) of Q_2(zeta) | hand | by hand from J t^i = t^{i+1}/(i+1) |
| Every monomial of the sextic discriminant has sum e_i = 10, sum i e_i = 30 | standard; README | QC, all monomials |
| Hull identity 10 h_6 + 2 sum_{j=1}^5 (6-j) r_j = 2 sum_{i=1}^5 h_i, r_j = h_{6-j} - h_{7-j} | simplifications/README.md; o14_simpl_branch2_a NOTES Claim 1 | QC, symbolic; general n form checked by hand (summation by parts) |
| disc(lambda P) = +-a_1^2 disc P; disc(lambda mu P) = +-a_1^2 a_5^2 disc P (cases of the local bound) | o14_simpl_branch2_a NOTES Claim 1 items 3-4 | by hand (disc of product = product of discs times squared resultants) |
| Jacobian det d(Gamma,Phi,Phi_lambda)/d(kappa,xi,lambda) = (Gamma_k Phi_x - Gamma_x Phi_k) Phi_ll at Phi_lambda = 0 | simplifications/README.md | QC, symbolic |
| Degree 123 = 790 - 588 - 79; 790 = 48*8 + 29*14 | last_pair README; o14_branch2_b CHECK (d_12345 = 123, content 588, order 79 at infinity) | arithmetic; numbers from check B [X] |
| Gamma bidegree (48,29); zeta_i bidegree (14,8); regular-chart guards kappa, kappa-1, kappa^7 xi^2 (kappa-1)^3, zeta_5, zeta_1 | end_checks/remaining.json | read the JSON with SymPy (data only, no cgpt code run) |
| 45*123 = 5535; 2711 + 600 + 16 + 480 + 1728 = 5535; 2711 + 600 + 16 = 3327 = 2066 + 1261 | simplifications/README.md table and check.log | QC arithmetic; RC |
| Groups: 100 places/2711, 26/600, 8/16; per-base table (k=0: 24/728; k=1: 1/10, 4/120, 8/16; 1/2: 9/243; 3/2: 5/195; 5/3: 5/210; 2: 5/304; inf: 7/65; 3k^2-3k-1: 18/486; 6k^2-15k+10: 10/110 and 6/160; 6k^2-9k+1: 8/320; cubic: 6/120; deg-8 base: 8/40; deg-10 base: 10/200) | o14_qi_Q19_b logs; simplifications/check.log ("outer 2711, rank 600, k=1 16") | RC: own hull bound equals the logged ord D_* at all 66 leaves; per-base T sums equal Q19_b summary.txt |
| Base polynomials (deg 8: 108k^8-1053k^6+567k^5+4761k^4-9180k^3+6243k^2-1515k+125) | last_pair/boundary-bases.json, Q19_b tf12.log header | read |
| 74 counted places over points with zeta = 0 (26 + 8 + 40) | o14_simpl_branch2_a NOTES (wpositive.log) | quoted from that check (coordinator's message) |
| H mod 65537: degree 41,910 (primitive normal); 42,490 with raw cofactors (580 more factors kappa); layer of multiplicity one 1,728 with factor degrees 1,1,1,2,3,19,26,29,380,1266 | simplifications/check.log; o14_branch2_a CHECK (F3); coordinator's message on o14_simpl_branch2_a | quoted; 1+1+1+2+3+19+26+29+380+1266 = 1728 checked |
| 1,728 points pass equations, unit Jacobian, guards, opposite gcd at 65537 | simplifications/check.log; o14_branch2_a (residue data, without Jacobian) | quoted (log line) |
| Opposite-prefix degrees 7 and 12; derivation | end_checks README "One univariate opposite-prefix test"; o14_qi_D_a/q20_hand.md | re-derived by hand while drafting (proof in the draft) |
| Rank-loss orbit: L48 degree 48, all seven cofactors vanish, v_i nonzero, smooth | o14_qi_Q19_b NOTES Part 1 | quoted [X] |
| A2: Q (4x4 Gram determinant), definitions of b, d, m_i = S_{i+3}/((i+2)(i+3)) | round3.md "A four-by-four quartic test"; o14_cuts_IQ_b CHECK | compared with source text |
| m_i = S(J^2 t^{i+1}) | J^2 t^{i+1} = t^{i+3}/((i+2)(i+3)) | by hand |
| R degree 129 = 7*3 + 15*4 + 12*4; R = I * K_4^15; 129 - 60 = 69 | end_checks README; FINDINGS 238 | arithmetic |
| Norm degree bounds 11,885 = 40*69+125*73; 20,010 = 40*69+125*138; 910 = 40*4+125*6 | round4.md, quartic-certificate.md | QC arithmetic |
| Degrees (a; b_f, b_g) of Q_L, I_L, I_R = (4;2,4), (69;0,69), (69;69,0) | quartic-certificate.md "(4,2,4)"; round4.md homogenization Q h(f)^67 + z I_R h(g)^4 | consistent with the degree bounds above |
| Endpoint table: 19 rows, sheets sum 40, mixed 240, regular 833, contributions = sheets*min/e | round4.md table | QC recomputes every row's two contributions and the totals |
| varpi = (1,3,-4,7,13), varpi' = (5,-2,9,4,-7) | round4.md (h, y) | read |
| chi_g degree 125, chi_g(0) chi_g(1) != 0, det / (w^30 (w-1)^20) | round4.md; FINDINGS 244 (Q21) | quoted |
| vartheta_4 = 66w^4-132w^3+84w^2-18w+1 irreducible, symmetric; 2(1-w)-1 = -(2w-1); 10 + 2*4 = 18; charges 2 + 8 = 10 at w = 1/2 | quartic-certificate.md; FINDINGS 233 | QC |
| Central-curve numbers: two 126x126 determinants of degree 350, gcd supported at {0,1} (check: gcd w^50 (w-1)^50); ten constant roots, multiplicities 1,1,...,5,5; degree-40 factor; 70x70 determinant degree <= 175, factor w^30 (w-1)^20 | end_checks README; last_pair README; FINDINGS 233, 244 | quoted, compared with check summaries |
| Modular gcds: p = 1000003, nodes 2..20044 (20,043), degrees 11,885 / 20,010, gcds w^240, w^833(w-1)^833; p = 65537, 911 + 4 nodes, degree 910 | round4.md, quartic-certificate.md; FINDINGS 215, 233 | quoted |

Differences between source and check records: none found. The only number not in ChatGPT's text is the H degree
42,490 of check A (raw cofactors), which the draft mentions as 580 more factors kappa; consistent with 41,910 + 580.
