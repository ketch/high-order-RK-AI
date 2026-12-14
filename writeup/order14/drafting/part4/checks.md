# Part 4 (sections 6 and 7): checks made while drafting

Scripts in `scripts/` (SymPy, each under 1 minute on the laptop). "Source" = the cgpt file named; "check" = the
check record named. Labels: [X] exact computation done here, [R] read against source and check record.

| Statement in the draft | Where verified | How |
|---|---|---|
| K pairs to zero with V_6; K'(0) = K(1) = 1; <K> = 1/56 | `scripts/check_rows.py` | [X] SymPy |
| Matrix of f -> B(Jf, .) on V_6 has entries i! j!/(i+j+2)! | `scripts/check_rows.py` | [X] |
| m_0(f) = sum f_i/((i+1)(i+2)); theta = (54, -675, 3300, -7425, 7722, -3003) | `scripts/check_rows.py` | [X]; agrees with bb/README.md and round10/README.md |
| J D_z f = (t-z) f - Jf + z f_1 K; m_j(D_z f) = j(1-z) m_{j-1} - (j+2) m_j, j = 1..6 | `scripts/check_rows.py` | [X] |
| Rows (eq:bb-rows), j = 2..6, and row 1 (eq:bb-row1) from (D_y + 1)(D_z f + s f) = beta f | `scripts/check_rows.py` | [X] residuals zero; matches bb/README.md "Moments of the scalar identity" |
| Integration-by-parts identities (eq:bb-ibp); symmetry of B | `scripts/check_ibp.py` | [X] |
| Four-entry identity: (1-l-m) H(a,g) + a_1 g_1/56 = B(a,g) + B(D_l a, g) + B(a, D_m g) | `scripts/check_ibp.py` | [X] (coefficients 1, 1, 1 found by solving) |
| B(a,(1-t)g) = B(ta,g) (used in the invertibility proof) | by hand | [P] substitution t -> 1-t |
| Round-9 congruence (1-w) Sigma_2 y = Sigma' y + (sum j theta_j y_j) e_1 mod constraints, with B_j = -j theta_j | `scripts/check_round9_congruence.py` | [X] rank test on 5 random rational points (rank 4 unchanged). The second congruence (1-w) Sigma' y = J^2 y fails for random data (rank 5) and needs the scalar rows; the draft says so. |
| Direct invertibility proof (simplifications/README.md) | by hand, every step | [P]; supervisor's wording fixes (a(0) = 0 for B(a', Jg) = B(a, g); mutual moments spelled out) applied; check B `o14_simpl_misc_b` claim 2 finds it correct (supervisor message) |
| Steps of README Section 9 (identities, boundary lemma, M_21 != 0, plane, scalar identity) | by hand | [P] rederived while writing; consistent with source |
| I-alpha guard proof (q(j), leading coefficient (1-D)(1-T), cases (0,1), (1,0)) | by hand | [P]; matches bb/README.md "I-alpha"; FINDINGS 242 Q13 |
| deg c bound: 4*4+3*6 = 34; 13*9+6*18 = 225 | arithmetic, simplifications/check.log | [X] |
| d_y = 2*18+2*36+5*34 = 278; 8*54+3*90+5*225 = 1827; d_omega = 36+34 = 70; 5*54+2*90+225 = 675 | python one-liner | [X]; matches simplifications/check.py formulas |
| deg Psi <= 5214, 34911; residual 14412, 174735, 171063; zeros 21528, 209304, 205524 | python one-liner and simplifications/check.log | [X] |
| deg H / deg_a U / deg_b U = 439/477/17, 2409/2501/53, 2341/2433/53 | round5.md, round6/README.md; supervisor message (check `o14_simpl_bb_a`) | [R] |
| Accepted fibres 1196 (I-alpha), 3876, 3806 | round5.md; FINDINGS 213, 229; `cgpt_o14_round6_b/CHECK.md` | [R]; check A of round 5 has 1,336 fibres (24,048 zeros) |
| Header factorizations G_Ia, G_Ib, G_IIa | round5.md, round6/README.md, FINDINGS 213, 229 | [R] |
| Places: (1000003, D 522782; T 50292, c 667878); (1000033, a 717269; D 923649, c 499181); (1000033, a 180004; D 48245, c 388280) | round5.md, round6/README.md, ialpha_pairs NOTES | [R] |
| 51, 7, 7 opening relations for I-alpha, I-beta, II-alpha | ialpha_pairs NOTES, FINDINGS 230 | [R] |
| First-pivot forced orders 82, 82, 50, 7, 7, 19, 3; degree 612; witness (1009, 7, 463); total degree <= 1641 | first-pivot-proof.md, FINDINGS 247 | [R] |
| Curve C_IIb bidegree (324, 420); deg k = 324, deg X = 420 | round8/README.md, round10/README.md | [R] |
| Sigma lambda = -4883, Sigma pi = 108, by group: Newton 168/54, origin 1152, charts -9582 (1296+2340-6768-4440-2184+174), transverse -196 (836-1032), recurrence 1006, arcs -621/54, zero scale 2398 (1098+880+360+60), pure 792 | round10/checks.log (tail), python one-liner | [X] sums recomputed from the log lines; FINDINGS 240 (both checks recomputed the totals) |
| Pole table of round 10: 12+12+4+6+4+16+18+36 = 108 | round10/README.md | [X] arithmetic |
| Positive Newton contributions 397 from 28 groups | round10/checks.log | [X] awk sum of "count" fields > 0 |
| Round 7 zero scale 220+160+24+6+9 = 419; +48 = 467; infinite scale 32+48+8 = 88 | round7/README.md | [X] arithmetic |
| Round 8: c -> 0 groups 104 + 36 + 2*42 = 224; c -> infinity 9 + 76 = 85 (+64 origin); total 373 | round8/README.md table | [X] arithmetic; matches supervisor's 691 = 467 + 224, 237 = 88 + 85 + 64 |
| 13829 + 691 + 237 = 13829 + (419+48) + 64 + 397 = 3*4883 + 108 = 14757 | python | [X] |
| P4: quartic 8y^4-48y^3+109y^2-105y+35, 7k = -(8y^3-36y^2+49y-21), [L:Q] = 24, 48+72+144 = 264 | order14_gamma_p4/NOTES.md, FINDINGS 235 | [R] |
| Gb: degree 66, place 1000039, root 794614, scale residue 228351 | bb/gb/README.md, FINDINGS 239 | [R] |

Not checked here: the computations themselves (all quoted with their check records).
