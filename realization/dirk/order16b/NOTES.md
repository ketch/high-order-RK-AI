# DIRK methods of order 16 with 26 stages, all rooted trees

Date: 2026-12-08. One agent. **Methods were found (numerically certain). When this was written there was no existence certificate, and nothing here was checked independently.** (Corrected 2026-12-11: the existence of exact methods is proved, and this note was checked, by an independent checker in `../../checks/dirk_order16/CHECK.md`; FINDINGS 81.) Not peer reviewed, not formalized.

**Result [N].** *`methods/s26_p16_first.txt` is a real DIRK tableau (A lower triangular, c = A1, 26 stages, 109 digits) that satisfies all 376,464 order conditions of orders 1 to 16:* max |a_ij| = 312, max |b_i| = 0.81, nodes in [0,1]. D. K. Zhang states 27 stages [Q]. The lower bound is 25 (`../lower/NOTES.md`, Theorem 11 [Q]), so the minimum for all trees is 25 or 26, once existence is certified.

Labels: [P] proved here by hand; [X] exact; [M] exact modulo a prime; [N] numerical; [Q] quoted; [C] conjecture or count.
OLD = `../order16/NOTES.md`. Notation of OLD and of `../../checks/dirk_order15/CHECK.md`: F_k = columns of words of length <= k with polynomial 0 ("defects"), d_k = dim F_k, dh_k the same for rows; J = integral from 0; tP_{j-1}: polynomials of degree <= j with f(0) = 0; B(v,u) = int v(1-t)u(t)dt; delta_x f = f(x); U(j) = common kernel in tP_{j-1} of the functionals of the rows of order >= j of the left part, V(j) the same at the right in the variable 1-t; Z = stages with weight 0, K^Z = columns supported on Z; live stages: weight not 0. Primes: stages of the right end, counted from the end (i' is stage 27-i).
K = the polynomial of degree 8 in tP_7 with B(v,K) = 0 for all v in tP_6.

## 1. Tests

| test of `s26_p16_first` | result |
|---|---|
| supervisor's `supervisor_alltrees_dirk.py FILE 26 16`, all trees of orders 1..16 (`logs/alltrees_first.log`) | largest relative error 6.0e-100 (order 16, 235,381 trees) |
| same, order 17, first 3000 trees: fails | 4.3e-8 |
| a_20,15 changed by 1e-40 | errors 1.5e-41 at order 2, growing to 5.8e-37 at order 11 |
| `structure.py` (from the file alone, `logs/structure_first.log`) | d_1..d_8 = 0,0,1,2,3,5,8,10; dh_1..dh_8 = 0,0,1,2,3,5,7,9; supports as in Section 2 |

**Second method, `methods/s26_p16_small.txt`:** max |a_ij| = 188, max |b_i| = 2.05, min |b_i| = 1.3e-2 (nonzero ones), one node outside [0,1] (c_4 = -0.702), smallest node distance 2.9e-3 (c_19, c_24). All trees of orders 1 to 16: at most 4.9e-100; order 17 fails (5.0e-8 in the first 3000 trees) (`logs/alltrees_small.log`). Same dimensions and supports (`logs/structure_small.log`). **Its systems are better conditioned (Section 7.5), so it is the better candidate for a certificate.**
For `first` the smallest node distance is 4.2e-3 (c_7, c_23) and the smallest nonzero |b_i| is 3.3e-3.
The supervisor reports that `first` also passes a separate power-series test, and confirmed the tree test through order 15 in an own run.

## 2. Type Q: structure and why few tree equations are needed

With 26 stages, 9+d_8+dh_7 <= 26 and 9+dh_8+d_7 <= 26. OLD's type t7 (d_7 = 7) has K^Z in F_8 only, and needs extra equations kappa_s = 0. **The spare dimension is put into d_7:**
 (d_6, d_7, d_8 | dh_6, dh_7, dh_8) = (5, 8, 10 | 5, 7, 9), Z = {2,..,8}, b = 0 on Z,
 **F_6 in K^Z, F_7 = K^Z + <t>, F_8 = K^Z + <t, ct, y>** (t: one live defect of degree 7, t = 0 on Z; y: a third live defect of degree 8; in general one can take the live part of At).
Since K^Z is in F_7, every row of order 7 vanishes on Z; equations like kappa_s = 0 do not arise.

**Lemma 1 [P].** *Let a 26-stage tableau have order 16 for linear problems (all words of length <= 15), F_2 = 0, bA = b(1-C), b = 0 on Z and the structure above; let m span F_3. If*
 *(M) m^2 is in F_6 (two equations: the two rows on Z orthogonal to F_6), and (T) sum b t^2 = sum b c t^2 = sum b t y = 0,*
*all conditions of orders 1 to 16 hold.*
Proof (plan of Lemma 4 in the order 15 check). H_k = F_k for k <= 13, H_14 = F_14+<t^2>, H_15 = F_15+<t^2, ct^2, ty, At^2>. b annihilates H_k: (T), and bAt^2 = b(1-c)t^2 = 0. Claim: the product of the stage vectors of a forest with k <= 15 vertices is kappa c^k + d with d in H_k. One tree: AH_{k-1} is in H_k. Product of forests with i >= j vertices, defects d_i, d_j: defects of degree 1 and 2 vanish; for j <= 2 only c^j d_i occurs (cH_14 is in H_15, and i <= 13 for j = 2). For j >= 3, i <= 12 and the linear terms are in F_k. d_i d_j for j <= 6 is in K^Z; this is in F_7, which suffices for k >= 7; k = 6 is (3,3), a multiple of m^2, in F_6 by (M). The only other cases are (7,7): K^Z+<t^2>, and (8,7): K^Z+<t^2, ct^2, ty>. QED

## 3. The linear problem is solved explicitly

**Left part, live stages 9..13** (functionals of e_9..e_13 are evaluations at c_9..c_13). Rows of order 7: those orthogonal to t; rows r_12, r_13 of order 8: those orthogonal to t, ct, y. If r = sum B_i e_i has order 8, then rA has order 7, so sum B_i (Jf)(c_i) + sum A_i f(c_i) = 0 for f in tP_6 with a row (A_i) orthogonal to t. All such relations are residue sums: for q in P_2,
 A_i, B_i = coefficients of G'(c_i), G(c_i) in sum_i Res_{s=c_i} q(s)G(s) / (s^2 prod_j (s-c_j)^2), G = Jf.
- *Stage 12* uses four nodes and q = 1. So sum A_i t_i = sum B_i t_i = sum B_i c_i t_i = 0, i = 9..12: **t is determined by c_9..c_12, which are free** (the formula is symmetric in the four nodes). a_12,12 = -A_12/B_12 is not 0.
- *Stage 13* uses five nodes. There are two branches: a_13,13 = 0 with q = s-c_13, or a_13,13 != 0. **The branch a_13,13 = 0 has real completions and is used here.** In a first search over both branches, 16 of 120 zeros had a real middle stage, all of them zeros with a singular Jacobian (`tmp/l2.jl`), and this is how the branch a_13,13 = 0 appeared (`tmp/l4.jl`; not every zero was assigned to a branch). Completions in the other branch are not excluded. 
 *One equation, quadratic in c_13 [P].* Let D_i = 1/(c_i^2 prod_{j != i}(c_i-c_j)^2) and S_i = 2/c_i + sum_{j != i} 2/(c_i-c_j) over the four nodes c_9..c_12. For q = 1: A_i = D_i, B_i = -D_iS_i. For q = s-c_13 and i <= 12: A'_i = D_i/(c_i-c_13), B'_i = -D_iS_i/(c_i-c_13) - D_i/(c_i-c_13)^2, and A'_13 = 0. The conditions are sum A't = 0 (**equation e**), sum B't = 0 (gives t_13), sum B'ct = 0. Given the second one, the third is sum_{i<=12} (c_i-c_13)B'_it_i = sum B_it_i - sum A'_it_i = -sum A't, so it follows from e (the e[2] of `left5`). Since sum D_it_i = 0, the numerator of e has degree 2 in c_13. So there are 4 parameters for 5 nodes.

Tested numerically: U(7) = {f in tP_6 : (f(c_i)) is a multiple of t} has dimension 3, and JU(7), tU(7) are annihilated by r_12, r_13 (`tmp/t1.jl`).

**Join, as used in the search** (a form with proof is in Section 7). Let the right part consist of the right end and two explicit stages 11', 12' (12 stages); V(7) has dimension 3 and annihilates U(8) after the middle stage 14, which has dimension 5. B(.,K) = 0 on tP_6, so **K must be killed by r_12, r_13, r_14**. Conversely [P, sketch, for general position]:
1. r_12(K) = r_13(K) = 0: two equations for the four left parameters. **Two parameters remain.**
2. Middle stage: nu_14((J-k)f) = nu_14((t-x)f) = 0 for f in U(7), nu_14(K) = 0: six vectors in a 5-dimensional space must have rank 4; two equations for k, x (finitely many solutions; `mids`, one-dimensional search).
3. Let <u_1,u_2> = U(7) after stage 14. U(8) = <u_i, Ju_i, K> has dimension 5, so t u_i = sum a_ij u_j + (combination of Ju_j, K). **The eigenvalues of the 2 x 2 matrix (a_ij) are the nodes of 12', 11'**; they must be real.
4. The functionals B(u_i,.), B(Ju_i,.), B(J^2u_i,.) are those of the right end: orders 8, 7, 6. No further equation: B(tJu_i,.) is dependent on the others because tJ-Jt = J^2. So this is a general end in the sense of OLD, Section 5.

So the linear problem is reduced to three equations for c_9..c_13 and root finding. 58,538 random starts (90 s) gave 10,711 real zeros (`tmp/l5.jl`, `tmp/z13c.txt`). At the zeros the Jacobian of the 13-unknown system `sys13.jl` has rank 11: two visible parameters, as counted.
For comparison: Levenberg-Marquardt from random pairs of ends in 17 unknowns: 1700 starts, no zero (`tmp/j1.jl`; three longer runs were stopped).

## 4. From a linear zero to a method

1. **Real right end** (`tmp/rr.jl`): ten stages with given (g',nu') (6 numbers; OLD, Section 5) and one hidden parameter, besides a_3'3', a_4'4'. Pool of real ends (`tmp/pool.jl`), nearest pairs (zero, end), then LM on the 19 unknowns z of `full.jl`. 36,000 starts gave 151 zeros (many are repetitions). The Jacobian has rank 14 of 19: 5 parameters, as counted (2 visible, 1 hidden, a_3'3', a_4'4'). Moments sum b c^j = 1/(j+1), j <= 15, hold to 1e-13.
2. **(T): three equations in this 5-parameter family** (`tmp/nl.jl`: Newton's method with projection, random a_3'3', a_4'4'): 7748 starts, 12 solutions (800 s on one core). Smallest singular value of the 3 x 5 matrix between 5e-4 and 0.49. Two later runs gave 31 more (10 of them before the run was stopped). Several solutions have weights below 1e-9 and are nearly degenerate.
3. **Stages 2..8** (`zrec.jl`, `tmp/zz.jl`): 9 unknowns (xi, th, k6, x6, x7, k8, x8; k10, k11), 6 equations (E6 of stage 6, three for stage 10, two for stage 11), so 3 hidden parameters; then a_33, a_44 and (M). Real solutions are easy to find: 103 ends for the first solution in 80 s, 13 of them completed with (M).
4. **Tableau** (`build26.jl`, `assemble.jl`): Newton's method with 520 bits, both halves stage by stage, join as in OLD.

**Counts [N].** Live system: 19 unknowns, rank 17 (singular values 4.5e-3, then 3e-13 for `first`). Left system: 11 unknowns, 8 equations, rank 8 (9.7e-3). So near `first` there is a family with 2+3 = 5 parameters.

## 5. Type t7 at (16,25): excluded if the live nodes are distinct [P, sketch]
OLD, Section 7, asks whether kappa_11 = kappa_12 = kappa_13 = 0 are independent of the other equations. **kappa_11 = kappa_12 = 0 already force two equal nodes.**
Let F = t^2(t-x)^2(t-y)^2(t-e), x = c_9, y = c_10, F = Jp, p in U(6) (OLD, Section 5). Stage 11 is explicit and r_11 has order 8, so its functional kills JU(7), hence F. kappa_11 = 0 means that r_11 is supported on the live stages 9, 10, 11, so the functional is a combination of evaluations at x, y, c_11, with a nonzero coefficient at c_11. F(x) = F(y) = 0, so F(c_11) = 0, and c_11 = e if the nodes are distinct. In the same way kappa_12 = 0 gives F(c_12) = 0, so c_12 = e = c_11. QED
**Type Q itself is impossible at 25 stages [P]:** 9+dh_8+d_7 <= 25 with dh_8 >= 9 [Q] gives d_7 = 7.
This uses OLD's form of the ends (general position) and that stages 11, 12 are explicit (OLD, Section 1).
Numerical test (`tmp/k25.jl`, `tmp/k25c.jl`): all 12 printed zeros of kappa_11 = 0 have c_11 = e. With both equations only degenerate zeros were found: in the four examined closely, r_11 and r_12 are multiples of the unit row of stage 9 or 10, so the new stages do not exist.
Not covered: equal nodes (allowed in one half if C stays diagonal), ends that are not in general position, type t6, and any other structure at 25 stages. **So 25 stages for all trees remain open.**

## 6. The other distributions of the spare dimension at (16,26)
Considered by count only [C], and not searched, because type Q worked:
- F_7 in K^Z, |Z| = 8: no tree equations, but needs 27 stages (OLD, Section 2 [P, sketch]).
- |Z| = 6, two live defects of degree 7 (analogue of the explicit method of order 14): d_7 = 8, d_8 = 10 too, but six equations sum b t_i t_j = sum b c t_i t_j = 0 instead of three.
- d_6 = 6 with three distinct live nodes 9, 10, 11 as in type Q: impossible. [P] U(6) would have dimension 2, so it contains p != 0 with F = Jp, F(c_9) = 0; then F(c_10) = F(c_11) = 0, and F has double zeros at 0, c_9, c_10, c_11 but degree <= 7.

## 7. The square systems for an existence proof (`square.jl`, `logs/square_first.log`, `logs/square_small.log`)

**7.1 Live system: 17 equations for 19 unknowns, two of them fixed.**
Unknowns z_1..z_19 = c_9, c_10, c_11, c_12, c_13 | xi, th, k_3, k_4, k_6, x_6, x_7, k_8, x_8, x_9, k_10, x_10, x_11, x_12 of the right end (reflected variable s = 1-t; diagonal entries k, nodes x). Stages 2'..10' are those of `../../checks/dirk_order15/CHECK.md`, Section 2, right half.

| equations | number |
|---|---|
| e (Section 3) | 1 |
| E6', E9', E10' (order 15 check, Section 2) | 3 |
| E11', E12': nu_11', nu_12' on tP_7 kill JV + (s-x)V, x = x_11 or x_12; V = V(7) after ten stages, dimension 5 | 2 |
| nu_11'(K) = nu_12'(K) = 0 | 2 |
| six of the eight numbers D_ai = sum_j G_a,j g_i(c_j), j = 9..13 | 6 |
| (T), divided by the sums of absolute values | 3 |

Here G_1..G_4 is a basis of the rows on stages 9..13 orthogonal to t, and g_i in tP_7 is the polynomial with nu'_i(f) = B(g_i,f), i = 1, 2 for 11', 12'. In E11', E12' the ten vectors are reduced to eight: (s-x)Ju is in JV for u in V(6), because (s-x)Ju = J(su+Ju-xu); so two of the vectors (s-x)v may be left out.

**Lemma 2 (two of the numbers D are dependent) [P].** *If e, E6'..E12' and nu_i'(K) = 0 hold, the D_ai satisfy two homogeneous linear relations.*
Proof. nu_i'(K) = 0 means g_i in tP_6. a_11'11' = a_12'12' = 0 and both functionals kill JV, so nu_i'(J.) is in <nu_9',nu_10'>. If nu_11'(J.), nu_12'(J.) are independent (condition N5), they span it, and nu_i'((s-x_i).) is a combination of them on tP_6. In terms of g: t g_i = (1-x_i)g_i + sum_j M_ij Jg_j + ka_i K, because only multiples of K in tP_7 are orthogonal to tP_6. Evaluate at c_9..c_13 and apply the row B of r_12. Since sum_j B_j(Jg)(c_j) = -sum_j A_jg(c_j) for g in tP_6,
 B((c-1+x_i)g_i) + sum_j M_ij A(g_j) = ka_i B(K), i = 1, 2.
B, cB and A are orthogonal to t, so the left sides are linear in the D_ai. Eliminate B(K): ka_2(first) - ka_1(second) = 0. The same with r_13. QED
So all D_ai vanish if six do and the 2 x 2 determinant of the relations for the other two is not 0. (Numerically: the two relations hold to 3e-17 on the tangent space; determinant 0.28 for `first` if D_12, i.e. numbers 5 and 6 in the order of the program, (a,i) = (1,2), (2,2), are omitted.)

**Lemma 3 (join without further equations) [P].** *Let P = <g_1,g_2>, all D_ai = 0, and let U = U(7) and U(8) belong to the 13 left stages (dimensions 3 and 6). Then P is in U. Let f in U, f not in P, and let P, JP, K, f be independent (N6), ka_1 or ka_2 != 0 (N7). Then U(8) = <P, JP, K, f>, and the middle stage, added to the right part with the functional v -> B(f,v), satisfies Lemma A of the order 15 check with k, y defined by Jf = kf, tf = yf modulo <P, JP, K> (node y in the variable t). The orthogonality B(U_L(j),U_R(l)) = 0, j+l <= 15, holds.*
Proof. g_i in tP_6 has values proportional to t, so it is in U. P, JP, tP are in U(8) because r_12A, r_12C, r_13A, r_13C are orthogonal to t; so K is in U(8) by N7, hence also r_12(K) = r_13(K) = 0. Dimension 6 gives the basis. The right part without the middle stage has V(8) = {v : B(P,v) = 0} and V(7) = {v in tP_6 : B(P,v) = B(JP,v) = 0}; K is orthogonal to tP_6. For v in V(7): B(f,(J-k)v) = B((J-k)f,v) = 0, and the same for t-y. After the middle stage U_R(8) is orthogonal to P and f, so to U; U_R(7) is orthogonal to <P,JP,K,f> = U(8). U_L(j) = 0 for j <= 6 and U_R(l) = 0 for l <= 6 (N8). QED
Then Lemma B of the order 15 check (with 15 in place of 14 and W_7 in place of W_6) gives the tableau with 13+13 stages.

**7.2 Left system: 8 equations for 11 unknowns, three fixed; c_9..c_13 and t are given.**
Unknowns q_1..q_11 = xi, th, k_6, x_6, x_7, k_8, x_8 | k_10, k_11 | k_3, k_4 (stages 2..8 as the general half in the order 15 check; rows r_7, r_8 of order 6).
Equations: E6. Stage 9 has order 6 with functional delta_{c_9}; k_9 = (Ju)(c_9)/u(c_9), <u> = U(5): no equation. Stage 10, order 7, functional delta_{c_10} - (t_10/t_9) delta_{c_9}: kills (J-k_10)f, f in U(6) after stage 9 (dimension 3): 3 equations; (t-c_10)f is killed, because f(c_9) = 0. Stage 11 in the same way: U(6) has dimension 2: 2 equations. Stages 12, 13: no equation (Section 3). (M): r_7(m^2) = r_8(m^2) = 0, m = Ac^2-c^3/3 on stages 2..8.

**7.3 Structure of the whole method [P, sketch; same steps as Section 4 of the order 15 check].** r_10..r_13 and e_1 vanish on Z, and their common kernel on 13 stages is K^Z+<t>. So F_7(L) = K^Z+<t> if one 8 x 8 minor is not 0. e_9..e_13 have order 6, so F_6(L) is in K^Z; it is the kernel of r_7, r_8 there if a 5 x 5 minor is not 0. For each stage i of the right part (13 stages) there is u_i in W_7 with bu_i = (rho_i,e_i), and rho_i(C-y_i) annihilates F_7(L) (7+1+7 = 15), so rho_i = 0 on Z, and b = 0 on Z. Columns of F_k, k <= 8, are continued by -rho_i. This gives F_6 in K^Z, F_7 = K^Z+<t>, F_8 in K^Z+<t,ct,y>. All rows r_2.. have order >= 2 and are independent, so F_2 = 0 at both ends; this gives bA = b(1-C). r_3..r_13 have order >= 3, so dim F_3 <= 1. Then Lemma 1 applies (it needs only the inclusion for F_8).

**7.4 Numbers that must not vanish.**
N1 all node differences c_i-c_j of the 26 stages (equal nodes would be allowed in special cases only); c_i != 0 for i = 2..25.
N2 the numbers z of Lemma A for all stages except the first of each part; for stages 9..13 these are the entries 1, 1, 1, B_12, B'_13. Divisors in stages 2..5: j+1-th (j = 1..4), the 2 x 2 system for x_3, nu_2(t), at both ends.
N3 the vectors used in E6, E9, E10, E11, E12 and in stages 7, 8 are independent apart from the one tested by the equation, and Ju has a nonzero coordinate at each vector left out.
N4 A, B, cB (q = 1) are independent on stages 9..12; t_9 != 0; u(c_9) != 0; t, ct, y independent on stages 9..13.
N5 nu_11'(J.), nu_12'(J.) independent. N6 P, JP, K, f independent. N7 (ka_1,ka_2) != 0. The 2 x 2 determinant for the omitted numbers D.
N8 U_L(6) = 0, U_R(6) = 0 (then also U(j) = 0 for j < 6): the functionals of the rows of order >= 6 span the dual of tP_5.
N9 minors: dim F_7(L) = 8, dim F_6(L) = 5, dim F_7(R) = 7; the rows of order >= 7 have independent functionals on P_7 (so phi(W_7) is the whole space for L and R).
N10 all eta_i (the weights b_14..b_26).
Checked numerically [N]: N1, N10 (Section 1), and the smallest singular values (columns normalized) of the matrices in

| | N5 | N6 | N8 left, right | N9, functionals, left, right |
|---|---|---|---|---|
| first | 0.98 | 4.4e-3 | 3.8e-4, 4.6e-3 | 0.34, 5.1e-3 |
| small | 0.80 | 0.51 | 2.2e-2, 4.2e-2 | 0.46, 0.53 |

The dimensions in N9 follow from d_6 = 5, d_7 = 8, dh_7 = 7 for the whole tableau (`structure.py`). N7: ka = (-0.037, 0.37) for `first`. The determinant is 0.28 (`first`), -0.36 (`small`). N2 to N4 were not listed one by one; the construction in 520 bits loses no accuracy (consistency of the rows 1e-153).

**7.5 Values and regularity.**

| | first | small |
|---|---|---|
| omitted numbers D (order of the program) | 5, 6 | 1, 8 |
| fixed in the live system, smallest singular value of the 17 x 17 matrix | z_7 = th', z_8 = k_3': 5.7e-3 | z_8 = k_3', z_13 = k_8': 4.1e-2 |
| fixed in the left system, smallest singular value of the 8 x 8 matrix | x_8, k_3, k_4: 8.6e-3 | th, x_6, k_4: 6.1e-3 |

All 19 + 11 parameter values with 40 digits are in `logs/square_first.log` and `logs/square_small.log` (the programs normalize rows and functionals to length 1, so singular values depend on this choice).

## 8. Outlook [C]: what the same idea gives elsewhere
- **25 stages at order 16:** the idea (K^Z in F_7 with one live defect) needs d_7 = 8, which 25 stages do not allow; type t7 fails for distinct nodes (Section 5), type t6 is overdetermined by OLD's count. I see no promising structure, but no proof of impossibility either.
- **Order 17** (Zhang 30 [Q], lower bound 28 [Q]): 10+d_8+dh_8 <= n. Type Q at one end has d_8 = 10, so with dh_8 = 9 it needs **n >= 29**. With 28 stages d_8 = dh_8 = 9 and, if d_8 >= d_7+2, d_7 = 7, so there is the same obstacle as at (16,25). So 29 is the natural case. It has more tree equations: the products of degrees (7,9) and (8,8) appear, that is sum b t x for all x in F_9 and sum b y^2 (with F_8 = K^Z+<t,ct,y>). **The parameters of the linear problem at (17,29) were not counted**, so it is open whether they suffice. First step: the count of join equations with the explicit left part of Section 3, then the rank of the tree equations at a linear zero.

## 9. Mistakes and failed attempts
- First search for c_13 by sign changes (`roots13`): finds only the branch a_13,13 != 0, because a_13,13 = 0 is a double zero of that equation. The good branch was seen first as zeros with a singular Jacobian.
- `leq` was first written with e[1], e[2], r_12(K); e[2] is dependent, r_13(K) is needed (`tmp/l5.jl`, first run: 17,333 left ends, no completion).

## 10. Files and commands
`base.jl`, `half16.jl`, `lin16.jl`, `halves.jl`, `t7left.jl`, `lrec.jl`, `poly16.jl`, `start14.txt`, `pool_gen.txt`: copies from OLD (in `halves.jl` one line changed). New: `left.jl` (left part), `lin26.jl`, `sys13.jl` (linear problem), `full.jl` (live system, (T)), `zrec.jl` (stages 2..8), `assemble.jl`, `build26.jl` (tableau), `square.jl` (Section 7), `sizes.jl` (complete tableaux for many solutions), `structure.py`, `solutions.txt` (z and q of the two methods, double precision). Julia 1.10 with ForwardDiff.

    julia build26.jl solutions.txt 1 NEWFILE 520                   (first; line 2: small; 30 s)
    julia square.jl solutions.txt 2                                (Section 7)
    python3 structure.py methods/s26_p16_first.txt 8               (seconds)
    python3 ../../checks/dirk_order15/supervisor_alltrees_dirk.py methods/s26_p16_first.txt 26 16      (about 5 minutes)
    julia tmp/l5.jl 2 90 OUT1;  julia tmp/pool.jl 1 240 POOL;  julia tmp/rr.jl 1 1500 OUT2 OUT1 POOL;  julia tmp/nl.jl 1 800 OUT3 OUT2;  julia tmp/zz.jl 1 80 OUT4 OUT3 1

**To commit:** `NOTES.md`, `*.jl`, `structure.py`, `solutions.txt`, `start14.txt`, `pool_gen.txt`, `methods/`, `logs/`, and from `tmp/`: `t1.jl`, `l2.jl`, `l4.jl`, `l5.jl`, `j1.jl`, `pool.jl`, `rr.jl`, `nl.jl`, `zz.jl`, `z1.jl`, `k25.jl`, `k25c.jl`, `launch.sh`. Not the rest of `tmp/`. `l2.jl` and `l4.jl` were run with an earlier `left5` (now `left5gen`) and do not reproduce their old output with the present files. Jobs: none running.

(Note 2026-12-11: this folder was committed on 2026-12-08, commit 6cbb9b2.)
