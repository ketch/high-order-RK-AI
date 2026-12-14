# Check: exact endpoint orders in case A2 (order 14, 24 stages), second independent check

Date: 2026-12-14. Checker: o14_a2_endorders_b. Subject: the 19-row table of round4.md ("The local contributions at
zero") that gives the lower bounds w^240 (mixed norms) and w^833 (w-1)^833 (regular/regular norms) of FINDINGS 215.
Method and notation: NOTES.md. Labels: [P] proved by hand, [X] exact computation, [M] modulo a prime,
[N] numerical, [Q] quoted. Independence: own definitions, own plane model of the moving curve (a different
coordinate, built from exact integer determinants, no CRT reconstruction and no use of ChatGPT's integer cover),
own Newton-Puiseux code, own series and determinant code; no ChatGPT code read or run; check A
(o14_round4_a) read only after both tables below were complete.

## 1. Verdict

**Confirmed, exactly.** [X] At w = 0 the 40 moving sheets fall into 19 branches; the exact orders give
sum (d/e) min(q,r) = **240** and sum (d/e) min(l,r) = **833**. At w = 1 (computed directly) the regular sum is
**833**. [X] H_g(0) H_g(1) != 0, so H_f, H_g contribute order 0 at both endpoints. Every order in both tables is
exact, not only a lower bound; precision is tracked so that truncation cannot overstate an order. With the modular
upper bound of FINDINGS 215 (checked twice) this gives [P] gcd(Psi^mix_1, Psi^mix_2) = w^240 and
gcd(Psi^reg_1, Psi^reg_2) = w^833 (w-1)^833 exactly over Q, and with w != 0, 1 for a physical middle node (README
Section 6 [Q]; argument rederived in Section 4) both A2 assignments (common quartic / regular and regular /
regular) are excluded, given the quoted inputs listed in Section 4.

**No difference** from ChatGPT's table (every ChatGPT lower bound is at most the exact order and every entry used
in the two contribution columns is equal) or from check A (identical where check A's values are exact; check A's
four remaining lower bounds for I_L are below the exact values). The single-norm totals (244, 1756, 1032 at w = 0;
0, 1032, 1756 at w = 1) equal the modular orders of N_Q, N_(I_L), N_(I_R) found by check B and ChatGPT [M].

One remark on earlier checks (not an error in the claim): the line test used to validate the transcription of I
(divisibility of Res(F,B) by Res(D,E)^3 J_4^15 with a degree-69 quotient) also passes for a circuit with a wrong
constant, so by itself it does not validate the circuit's constants (Section 3).

## 2. The tables (exact; tau-units; w - x0 = tau^e)

q = ord Q~, l = ord I_L~, r = ord I_R~ on the normalized shapes f/h(f), g/h(g); mixed = (d/e) min(q,r),
regular = (d/e) min(l,r) (w-units). f(0), g(0): the limits of the normalized shapes (coefficients of t^1..t^5,
resp. t'^1..t'^5); "algebraic" where the limit is not rational. Branch numbers are those of `logs/puiseux_tree.log`.

### w = 0
| branch | e | d | f(0) | g(0) | Q~ | I_L~ | I_R~ | mixed | regular |
|---|---|---|---|---|---|---|---|---|---|
| 0 | 1 | 1 | (-1/2144, 0, 0, 0, 165/2144) | (-1/222, 10/111, -109/222, 143/148, -91/148) | 0 | 0 | 0 | 0 | 0 |
| 1 | 1 | 1 | (-1/1154, 0, 0, 165/1154, 0) | (-3/766, 57/766, -149/383, 567/766, -351/766) | 0 | 0 | 0 | 0 | 0 |
| 2 | 1 | 1 | (1, 0, 0, 0, 0) | (-1/307, 14/307, -56/307, 84/307, -42/307) | 0 | 12 | 24 | 0 | 12 |
| 3 | 1 | 2 | (1, 0, 0, 0, 0) | algebraic | 0 | 6 | 24 | 0 | 12 |
| 4 | 1 | 2 | (0, 1/3, 0, 0, 0) | (-1/263, 19/263, -99/263, 375/526, -231/526) | 2 | 10 | 24 | 4 | 20 |
| 5 | 1 | 2 | (0, 1/3, 0, 0, 0) | (-1/272, 37/544, -189/544, 705/1088, -429/1088) | 2 | 16 | 24 | 4 | 32 |
| 6 | 1 | 2 | (0, -1/1427, 0, 0, 110/1427) | (-3/356, 63/356, -361/356, 1495/712, -1001/712) | 1 | 3 | 0 | 0 | 0 |
| 7 | 1 | 1 | (5/111, 106/333, 0, 0, 0) | (-1/317, 16/317, -72/317, 120/317, -66/317) | 2 | 34 | 0 | 0 | 0 |
| 8 | 1 | 1 | (0, 1/3, 0, 0, 0) | (-1/317, 16/317, -72/317, 120/317, -66/317) | 4 | 44 | 24 | 4 | 24 |
| 9 | 1 | 2 | (0, 0, 0, 1/7, 0) | (-10/2269, 195/2269, -1045/2269, 2035/2269, -1287/2269) | 6 | 26 | 48 | 12 | 52 |
| 10 | 2 | 2 | (0, 0, 0, 0, 1/13) | (-5/708, 35/236, -50/59, 1235/708, -273/236) | 16 | 72 | 120 | 16 | 72 |
| 11 | 1 | 1 | (0, 0, 0, 0, 1/13) | (-1/67, 43/134, -126/67, 533/134, -182/67) | 4 | 27 | 24 | 4 | 24 |
| 12 | 1 | 2 | (0, 0, 0, 0, 1/13) | (-1/67, 43/134, -126/67, 533/134, -182/67) | 10 | 52 | 48 | 20 | 96 |
| 13 | 1 | 3 | (0, 0, -1/4, 0, 0) | (-4/619, 82/619, -460/619, 935/619, -616/619) | 4 | 19 | 24 | 12 | 57 |
| 14 | 1 | 5 | (0, 0, -1/4, 0, 0) | (-1/281, 18/281, -90/281, 165/281, -99/281) | 6 | 50 | 24 | 30 | 120 |
| 15 | 1 | 4 | (0, 0, 0, 1/7, 0) | (-1/180, 1/9, -11/18, 11/9, -143/180) | 9 | 69 | 24 | 36 | 96 |
| 16 | 2 | 2 | (0, 0, 0, 1/7, 0) | (-1/180, 1/9, -11/18, 11/9, -143/180) | 22 | 158 | 48 | 22 | 48 |
| 17 | 1 | 2 | (0, 0, 0, 0, 1/13) | (5/38, -55/19, 330/19, -715/19, 1001/38) | 14 | 108 | 24 | 28 | 48 |
| 18 | 4 | 4 | (0, 0, 0, 0, 1/13) | (5/38, -55/19, 330/19, -715/19, 1001/38) | 48 | 384 | 120 | 48 | 120 |


Totals: 40 sheets; mixed **240**; regular **833**; sum (d/e) q = 244, sum (d/e) l = 1756, sum (d/e) r = 1032
(all exact). Exact intermediate orders (Res(F,B), Res(D,E), J_4 for I_L and I_R) are in the sheet logs, e.g. on
branch 18: I_L from (1002, 126, 16), I_R from (210, 30, 0).

### w = 1
| branch | e | d | f(0) | g(0) | Q~ | I_L~ | I_R~ | mixed | regular |
|---|---|---|---|---|---|---|---|---|---|
| 0 | 1 | 1 | (-1/222, 10/111, -109/222, 143/148, -91/148) | (-1/2144, 0, 0, 0, 165/2144) | 0 | 0 | 0 | 0 | 0 |
| 1 | 1 | 1 | (-1/317, 16/317, -72/317, 120/317, -66/317) | (5/111, 106/333, 0, 0, 0) | 0 | 0 | 34 | 0 | 0 |
| 2 | 1 | 1 | (-3/766, 57/766, -149/383, 567/766, -351/766) | (-1/1154, 0, 0, 165/1154, 0) | 0 | 0 | 0 | 0 | 0 |
| 3 | 1 | 2 | (-3/356, 63/356, -361/356, 1495/712, -1001/712) | (0, -1/1427, 0, 0, 110/1427) | 0 | 0 | 3 | 0 | 0 |
| 4 | 1 | 1 | (-1/307, 14/307, -56/307, 84/307, -42/307) | (1, 0, 0, 0, 0) | 0 | 24 | 12 | 0 | 12 |
| 5 | 1 | 2 | algebraic | (1, 0, 0, 0, 0) | 0 | 24 | 6 | 0 | 12 |
| 6 | 1 | 1 | (-1/317, 16/317, -72/317, 120/317, -66/317) | (0, 1/3, 0, 0, 0) | 0 | 24 | 44 | 0 | 24 |
| 7 | 1 | 2 | (-1/263, 19/263, -99/263, 375/526, -231/526) | (0, 1/3, 0, 0, 0) | 0 | 24 | 10 | 0 | 20 |
| 8 | 1 | 2 | (-1/272, 37/544, -189/544, 705/1088, -429/1088) | (0, 1/3, 0, 0, 0) | 0 | 24 | 16 | 0 | 32 |
| 9 | 1 | 4 | (-1/180, 1/9, -11/18, 11/9, -143/180) | (0, 0, 0, 1/7, 0) | 0 | 24 | 69 | 0 | 96 |
| 10 | 1 | 2 | (-10/2269, 195/2269, -1045/2269, 2035/2269, -1287/2269) | (0, 0, 0, 1/7, 0) | 0 | 48 | 26 | 0 | 52 |
| 11 | 2 | 2 | (-1/180, 1/9, -11/18, 11/9, -143/180) | (0, 0, 0, 1/7, 0) | 0 | 48 | 158 | 0 | 48 |
| 12 | 1 | 3 | (-4/619, 82/619, -460/619, 935/619, -616/619) | (0, 0, -1/4, 0, 0) | 0 | 24 | 19 | 0 | 57 |
| 13 | 1 | 5 | (-1/281, 18/281, -90/281, 165/281, -99/281) | (0, 0, -1/4, 0, 0) | 0 | 24 | 50 | 0 | 120 |
| 14 | 1 | 1 | (-1/67, 43/134, -126/67, 533/134, -182/67) | (0, 0, 0, 0, 1/13) | 0 | 24 | 27 | 0 | 24 |
| 15 | 1 | 2 | (5/38, -55/19, 330/19, -715/19, 1001/38) | (0, 0, 0, 0, 1/13) | 0 | 24 | 108 | 0 | 48 |
| 16 | 1 | 2 | (-1/67, 43/134, -126/67, 533/134, -182/67) | (0, 0, 0, 0, 1/13) | 0 | 48 | 52 | 0 | 96 |
| 17 | 2 | 2 | (-5/708, 35/236, -50/59, 1235/708, -273/236) | (0, 0, 0, 0, 1/13) | 0 | 120 | 72 | 0 | 72 |
| 18 | 4 | 4 | (5/38, -55/19, 330/19, -715/19, 1001/38) | (0, 0, 0, 0, 1/13) | 0 | 120 | 384 | 0 | 120 |


Totals: 40 sheets; regular **833**; mixed 0 (Q~ has order 0 on every sheet); sum (d/e) q = 0, l = 1032, r = 1756.
The w = 1 table is, branch by branch, the w = 0 table with f and g, and I_L and I_R, exchanged, as the reflection
(w, f, g) -> (1 - w, g, f) predicts; it was computed independently (with Y a coordinate of g, the tree at w = 1 is
different from the tree at w = 0).

Data for each branch (logs/sheets_*.log): tree path (edges, slopes, edge factors), tail precision, precision of f
and g after recovery (at least tau^58), adjugate column and valuation, the four rows used for g, the checks
(eight forms and the hyperplane identity vanish to precision), f(0), g(0), and the three intermediate orders with
exactness flags for each I.

## 3. Controls

| Control | Result | Log |
|---|---|---|
| Forms equal to an independent regeneration (`o14_a2_quartic_b2/central.json`); ten constant sections satisfy all forms identically in w | yes [X] | `logs/forms.log` |
| M rebuilt twice, identical; row w-degrees sum to 175 | yes [X] | `logs/buildM.log` |
| Grid: two extra w-nodes and one extra Y-node agree with the interpolants | yes [X] | `logs/grid_*.log`, `logs/interp_w.log` |
| Synthetic polynomial with known branches (two rational e = 1, a pair with e = 2, a cubic edge, an e = 4 edge over Q(5^(1/4)), a simple root): all 12 sheets found with the right e, d; P vanishes on every computed sheet; ord(Y - 2) = 3 on the e = 2 sheets (weight 1/2 each, total 3 = the w-order of the factor) | yes [X] | `logs/test_puiseux.log` |
| Valuation determinant: [[t^2,1],[t^3,t]] (exactly 0) gives only the lower bound 20 at precision 20; [[t^2,1+t],[t^3,t]] gives order 4 exactly; a matrix with an entry known only mod t^3 gives the lower bound 3, not exact | yes [X] | `logs/test_puiseux.log` |
| Q transcription: Res_(4,3)(F, L) = +- a_4^5 det M (round3.md) in 20 of 20 random rational trials; negative control (a_4 dropped inside M) fails 5 of 5 | yes [X] | `logs/test_Q.log` |
| I transcription: on random lines in moment space Res(F,B) is divisible by Res(D,E)^3 J_4^15 with quotient of degree exactly 69 | yes [X] | `logs/test_I.log` |
| The same line test with U lacking its factor 2 (a wrong circuit) also passes: the divisibility is structural and does not detect wrong constants. Remark below. | (not discriminating) | `logs/test_I.log` |
| Designed moment vector (nodes c, Y, X, double node G with h = t(t - c/2) P_G): the circuit gives F(G) = B(G) = 0 and Res(F,B) = 0 with J_4, Res(D,E) != 0; with the wrong U (no factor 2), F(G) != 0 and Res(F,B) != 0 | yes [X] | `logs/test_I_design.log` |
| Perturbing the sheet at w = 0 through f = t (branch 2): f -> f + tau^k vf, g -> g + tau^k vg. k = 1: (q,l,r) = (0,4,12); k = 2: (0,8,24); k = 3, 10, 20, 40: (0,12,24) as on the true sheet. The computed orders respond to the data that determine them | yes [X] | `logs/perturb_b2_k*.log` |
| Moving fibre at w = 2 modulo 999983 (msolve, chart f_1 = g_1 = 1, u f_5 g_5 = 1): 40 solutions, eliminating polynomial of Yv = yg(g)/h(g) equal to R(2,Y) mod p, squarefree, nonzero at the ten constant values | yes [M] | `logs/fibre_check.log` |
| Per sheet: all eight forms and yg(g) = Y h(g) vanish to the working precision (at least tau^58) | yes [X] | sheet logs |
| Single-norm totals equal the modular orders of N_Q, N_(I_L), N_(I_R) at both endpoints (244, 1756, 1032; 0, 1032, 1756) | yes [X] vs [M] | Section 2 |
| Sheet-by-sheet agreement with check B's numerical orders (o14_round4_b, 40 sheets, w-units) | yes, all rows | Section 5 |

Remark on the I line test. Check B (and ChatGPT) used the divisibility of Res(F,B) by Res(D,E)^3 J_4^15 along lines
as a test of the circuit. It passes also for a circuit with a wrong constant in U, so it confirms the structure,
not the constants. The designed control above does detect that error. Agreement of the per-sheet orders with
ChatGPT's exact lower bounds and check B's numerics (two other implementations of I) is the cross-check of the
constants.

## 4. Why the orders give the exact gcds, and why w = 0, 1 is excluded

All statements for the mixed norms at w = 0; the regular norms are the same at w = 0 and at w = 1.

1. [P] Lower bound. Over the field of Puiseux series in w (or w - 1), Psi_z = H_f^69 H_g^4 prod_k
   (Q~ + z I_R~)(sheet k), the product over the 40 moving sheets, and the sheets are exactly the roots of R
   (NOTES, Method 2). On a branch with data (e, d) each of its d sheets has normalized shapes that are power series
   in tau (h(f(0)), h(g(0)) != 0), so its factor has w-order at least min(q, r)/e for every z. H_f, H_g are
   polynomials (in fact nonzero at the endpoint). Hence ord_0 Psi_z >= sum (d/e) min(q,r) = 240 for every rational
   z; in particular w^240 divides Psi^mix_1 and Psi^mix_2 in Q[w]. Likewise w^833 and (w-1)^833 divide
   Psi^reg_1, Psi^reg_2. This allows arbitrary cancellation in Q~ + z I_R~ at special z. The orders used are exact,
   so the lower bounds cannot be overstated by truncation.
2. [P, Q] Upper bound. FINDINGS 215 (checked twice: ChatGPT at 1,000,003 and 998,244,353; check B at
   2,147,483,629 and 1,073,741,789): at a prime p the reductions of the primitive integer polynomials Psi_1, Psi_2
   have full degree (11,885 resp. 20,010) and gcd w^240 (resp. w^833 (w-1)^833) modulo p. If G is the primitive
   rational gcd, then G divides Psi_1 and Psi_2 in Z[w] (Gauss), its leading coefficient divides theirs and so is
   a unit mod p, hence G mod p has degree deg G and divides the modular gcd: deg G <= 240 (resp. 1,666).
3. [P] From 1, w^240 divides G; from 2, deg G <= 240. So G = w^240 up to a constant. Likewise
   G = w^833 (w-1)^833 for the regular norms. Neither step alone suffices: the modular bound cannot exclude
   characteristic-zero roots that are p-adically close to 0 or 1; the lower bound fixes the multiplicity there.
4. [Q, P] A physical pair in the assignment (common quartic left / regular right, or regular / regular) gives a
   point of the residual curve over its middle node w0 with Q = 0 and I_R = 0 (resp. I_L = I_R = 0) (FINDINGS 238;
   residual curve: FINDINGS 244, Q22). The section Q h(f)^67 + z I_R h(g)^4 (homogenized; also if h(f) or h(g)
   vanishes there) then vanishes at that point for every z, so w0 is a common root of Psi_1, Psi_2, i.e. a root of
   G. Hence w0 = 0 (resp. w0 in {0, 1}).
5. [P, Q] 0 and 1 are not admissible middle nodes. README Section 6 [Q]: in a surviving A2 pair the four columns
   (t-w)f, t(t-w)f, (t-w)Jf, J^2 f lie in T_7(13) (dimension four) and are independent at both ends (the dependent
   cases are excluded there, 80 certificates), so they span the polynomial image of T_7(13), which contains the
   end polynomial K = t - 27t^2 + ... (README Section 1, K'(0) = 1). If w = 0, all four lie in t^2 Q[t] (f has no
   constant term, so (t-0)f, t^2 f in t^2 Q[t]; Jf in t^2 Q[t], so t Jf and J^2 f in t^3 Q[t]); they cannot span a
   space containing K, whose linear coefficient is 1. So w != 0; the same argument at the right end, where the node
   is 1 - w, gives w != 1. [P, given the quoted independence.]
6. Hence neither assignment has a physical pair over any field of characteristic zero (with the quoted inputs).

## 5. Comparison with ChatGPT's table (round4.md, round4.log) and with check B's numerics

Rows are matched by the limits f(0), g(0) printed in round4.log (data file) and by (e, d). ChatGPT's entries are
certified lower bounds (exact where flagged); check B's are numerical orders in w-units, converted here to tau-units
(times e). Mine are exact. Columns: (q, l, r) in tau-units; contributions (mixed, regular) in w-units.

| ChatGPT row | my branch (w = 0) | e, d | ChatGPT (q, l, r) | check B [N] (q, l, r) | mine [X] (q, l, r) | ChatGPT contrib. | mine |
|---:|---:|---|---|---|---|---|---|
| 0 | 0 | 1, 1 | (0, 0, 0) | (0, 0, 0) | (0, 0, 0) | 0, 0 | 0, 0 |
| 1 | 7 | 1, 1 | (>=1, >=0, 0) | (2, 34, 0) | (2, 34, 0) | 0, 0 | 0, 0 |
| 2 | 1 | 1, 1 | (0, 0, 0) | (0, 0, 0) | (0, 0, 0) | 0, 0 | 0, 0 |
| 3 | 6 | 1, 2 | (>=1, >=0, 0) | (1, 3, 0) | (1, 3, 0) | 0, 0 | 0, 0 |
| 4 | 2 | 1, 1 | (0, >=12, >=23) | (0, 12, 24) | (0, 12, 24) | 0, 12 | 0, 12 |
| 5 | 3 | 1, 2 | (0, 6, >=14) | (0, 6, 24) | (0, 6, 24) | 0, 12 | 0, 12 |
| 6 | 8 | 1, 1 | (>=4, >=42, >=24) | (4, 44, 24) | (4, 44, 24) | 4, 24 | 4, 24 |
| 7 | 5 | 1, 2 | (>=2, >=16, >=24) | (2, 16, 24) | (2, 16, 24) | 4, 32 | 4, 32 |
| 8 | 4 | 1, 2 | (>=2, >=10, >=24) | (2, 10, 24) | (2, 10, 24) | 4, 20 | 4, 20 |
| 9 | 13 | 1, 3 | (>=4, >=19, 24) | (4, 19, 24) | (4, 19, 24) | 12, 57 | 12, 57 |
| 10 | 14 | 1, 5 | (>=6, >=34, >=24) | (6, 50, 24) | (6, 50, 24) | 30, 120 | 30, 120 |
| 11 | 16 | 2, 2 | (>=22, >=48, 48) | (22, 158, 48) | (22, 158, 48) | 22, 48 | 22, 48 |
| 12 | 9 | 1, 2 | (>=6, >=26, >=44) | (6, 26, 48) | (6, 26, 48) | 12, 52 | 12, 52 |
| 13 | 15 | 1, 4 | (>=9, >=27, 24) | (9, 69, 24) | (9, 69, 24) | 36, 96 | 36, 96 |
| 14 | 11 | 1, 1 | (>=4, >=25, 24) | (4, 27, 24) | (4, 27, 24) | 4, 24 | 4, 24 |
| 15 | 17 | 1, 2 | (>=14, >=24, 24) | (14, 108, 24) | (14, 108, 24) | 28, 48 | 28, 48 |
| 16 | 10 | 2, 2 | (>=16, >=72, >=108) | (16, 72, 120) | (16, 72, 120) | 16, 72 | 16, 72 |
| 17 | 12 | 1, 2 | (>=10, >=48, 48) | (10, 52, 48) | (10, 52, 48) | 20, 96 | 20, 96 |
| 18 | 18 | 4, 4 | (>=48, >=121, 120) | (48, 384, 120) | (48, 384, 120) | 48, 120 | 48, 120 |
| total | | 40 sheets | | | | 240, 833 | 240, 833 |

ChatGPT's I entries are marked exact (no ">=") where all three flags in the bracket "[Res(F,B) Res(D,E) J4;
exact ...]" of round4.log are 1; its Q entries are printed as lower bounds throughout ("Q>=k"), so the q column of
ChatGPT is a lower bound in every row. **No difference**: every ChatGPT lower bound is at most my
exact order, and every minimum that enters the two contribution columns is equal. ChatGPT's single-cut bounds are
not sharp in rows 1, 3 (q), 4-8, 10-18 (l or r), as check B already noted; this does not affect the totals. The
w = 1 table (Section 2) is the reflection of the w = 0 table (f and g, and I_L and I_R, exchanged), branch by
branch, though it was computed independently (a different tree, since Y is a coordinate of g).

## 6. Comparison with check A (o14_round4_a), read after the tables above were complete

Check A recomputed the table from ChatGPT's reconstructed integer cover (P, U, V, H in ChatGPT's coordinate
y(f)/h(f), verified by exact identities), with its own Newton-Puiseux tree (identical to ChatGPT's) and its own
order program, at ChatGPT's precision and at doubled precision (`o14_round4_a/logs/own_orders_N2.log`). Row by
row against my exact orders:

- Equal in every entry that check A resolved: all q; all r; l in rows 0, 2-10, 12-14, 16, 17; and the intermediate
  orders where both are exact (e.g. row 16: I_R from (180, 20, 0); row 18: I_R from (210, 30, 0)).
- Check A's remaining lower bounds for l are below the exact values: row 1: >= 24 (exact 34), row 11: >= 146 (158),
  row 15: >= 98 (108), row 18: >= 382 (384; Res(F,B) >= 1000 against the exact 1002). These l values do not enter the
  contributions (r is smaller in those rows).
- Totals 240 and 833 agree. No difference.

What this check adds to check A: a plane model independent of ChatGPT's CRT reconstruction and coordinate (check A
used ChatGPT's integer cover after verifying its identities); a second, different Newton-Puiseux tree (in a
g-coordinate); exact values for every order (including the four l values above); a direct computation at w = 1
instead of the reflection identity; and an independent exact computation of H_g at the endpoints from det M(w,h).

## 7. Files and recommendation

`NOTES.md` (method, reproduction), `CHECK.md`, `code/` (forms.py, buildM.py, grid.py, interp_w.py, puiseux.py,
kseries.py, cuts.py, sheets.py, summarize.py, fibre_check.py, test_*.py, run_all.sh), `logs/` (tree, all sheet
logs, tables, controls, msolve fibre check, SHA-256 of the large data files kept on the workstation). Recommended
for commit (text files only; no generated binaries).
