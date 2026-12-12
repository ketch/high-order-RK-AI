# Check of an existence proof: order 17 with 35 stages

Date: 2026-12-08. One independent checker (an AI agent); nobody else has checked this file. Not peer reviewed, not formalized.
Checked: `cgpt/certify-17-20-23/README.md`, introduction and section "Order 17" (written by ChatGPT), with `visible17.py`, `products17.py`, `table17.py` and the modules they import.
Labels: [P] proved by hand (here or rederived here); [X] exact; [I] interval or ball arithmetic; [N] numerical; [Q] quoted, not rechecked.

## 1. Verdict

**Correct.** There are explicit Runge-Kutta methods with 35 stages and real algebraic coefficients that satisfy the order conditions of all 1,011,311 rooted trees of orders 1 to 17. Their order is exactly 17. This holds for each of the four stored methods `first`, `a`, `b`, `c` of `one_more/order17c/methods/` (methods moved to `search/solutions/` on 2026-12-12; see realization/cleanup/METHODS.md): an exact method lies within 1.6e-107 of the decimals (difference divided by max(1, abs value)).

The step that was only numerical before (b(tv) = 0 for all v in F_9) is proved correctly. No wrong statement was found. **Three things that the argument needs were not written down or not certified; they are true and are supplied in Section 5.** No number changes.

With the lower bound 32 [Q] the minimal number of stages for order 17 is between 32 and 35.

## 2. Notation

As in `../order15_28/CHECK.md` (below C15), Section 2: words in A and C, W_j (combinations of words of length <= j), w^ (polynomial of w), J (integral from 0), P_j, V_j (elements of P_j that are 0 at 0), B(g,f) = int_0^1 g(1-t)f(t)dt, F_j (columns of words of length <= j with polynomial 0), rows of order j with their functionals, U_j (polynomials in P_j killed by all rows of order >= j), Lemma A (one more stage), Lemma B (join), K^S (columns that are 0 outside the set S), e_i (unit column or unit row; e0, e1, e2 without underscore are numbers). Primes: stages of the reflected (right) half; i' is stage 36-i.
- Left half, 18 stages. n_1..n_4: nodes of the stages 9, 12, 13, 14. t_1 = 1 and t_2, t_3, t_4: values of the defect t of degree 7 there. y_15..y_18: nodes of 15 to 18. P_jl: coefficients in the functionals f(y_j) - sum_l P_jl f(n_l) of these stages.
- Dead stage: one of 12, 13, 14, with P_jl = 0 for all j (14 for `first` and `a`, 12 for `b`, 13 for `c`). Z0 = {2,...,8,10,11}; Z = Z0 and the dead stage; live: the other eight left stages.
- v_l: column with the value 1 at the stage of n_l, 0 at the other three and at Z0, and P_jl at j = 15..18. T_l: element of V_8 with the values of v_l at the nine nodes of stage 1 and of the stages outside Z0 (README: P_i). U: span of T_1..T_4.
- Right half, 17 stages, variable z = s/c, polynomials v0, om = J v0 as in C15, Section 4. y_i also denotes the node of a right stage in the method, eta_i = b_i its weight, rho_i the joining row of C15, Section 5.
- R(f), for a polynomial f: the row of order 7 of the right half with the functional B(.,f) (README: U(f)).

## 3. Visible part

| statement | how it is established | result |
|---|---|---|
| stages 1 to 9, formulas for k and a | C15, Section 3 [P]; [X] `ident17.py` (1) | right |
| stages 10 to 14 (type (9,1), `one_more/order16/NOTES.md`, Section 3) | [P], Section 5 (c); [X] `ident17.py` (2) | right |
| stages 15 to 18, order 8 | [P]: on U_7 one has f(n_l) = t_l f(n_1). So the functional kills (t-y_j)U_7 iff sum_l P_jl(n_l-y_j)t_l = 0, and the other conditions are its values on J U_7. dim U_7 = 4, 3, 2, 1 before 15, 16, 17, 18, so there are 5, 4, 3, 2 conditions for three coefficients: 2 + 1 + 0 equations, and one free coefficient at 18 | three equations, right |
| the row of stage j is e_j - sum_l P_jl e_(n_l) | [P]: Lemma A, with f(n_l) - t_l f(n_1) = functional of stage 12, 13 or 14. So the rows of order 8 are 0 on Z | right |
| the kernel of the rows of order >= 8 in P_8 is U, dimension 4 | [P]: five independent functionals (value at 0, stages 15 to 18) | right |
| right half, stages 1' to 13' | [X] `../orders16_21_exact/ident16.py`, the same half | right |
| stages 14' to 17' | [P], as `../orders16_21_exact/CHECK.md`, Section 3, with U (polynomials of degree 8) instead of the space of degree 7 used there: the functionals are B(.,h) for a basis h of U. The conditions on U are B(J^2 om,h) = B((s-X)J om,h) = 0 (eight equations) and the 4 x 4 determinant. The 3 x 3 minor of om, z om, J om is regular [I], so the element of U that kills these three also kills z^2 om. Discriminant > 0 [I]: two different real nodes | right: 8 + 1 = 9 equations |
| words of length <= 16 | [P]: the eight rows of order >= 7 separate P_7 on both sides [I], so U_j = 0 for j <= 7 on both sides. In a cut l + j <= 16 both kernels can be nonzero only for l = j = 8. There the right kernel is killed by B(.,h), h in U, and the left kernel is in U. The right columns of length 7 span K^17 (9 [I] + 8), so the proof of C15, Lemma B, holds for 18 + 17 stages and length 16, if no left node equals a right node: see Section 5 (a) | right |
| 12 equations, 12 unknowns, the 13th unknown is fixed at its decimal value | [I]: all functions rational, strict inclusion, contraction below 1e-109 | right |

## 4. Nonlinear part

| statement | how it is established | result |
|---|---|---|
| F_7 = K^Z0 + <t>, F_8 = K^Z0 + <v_1..v_4>, F_6 = {v in K^Z0 killed by the rows of 10 and 11} on the left | [P]: common kernels of the rows of order >= 7, 8, 6, of dimensions 10, 13, 7; the ranks are at least that [I]. t = sum t_l v_l on the left half. The dead v_l is a unit vector | right |
| left columns of length 7 span K^18 | 10 + 8 | right |
| defects of degree <= 9 continue to the right by -rho_i v/eta_i | [P]: 7 + 9 = 16 | right |
| dead stage: rho_i = 0, b = 0 | [P], shorter than in the README: rho_i(C-y_i) annihilates the left F_8 (length 7+1+8 = 16), and F_8 contains K^Z. So rho_i = 0 on Z. b - sum rho_i annihilates F_8 as well, so b = 0 on Z | right |
| v_i = f(y_i) - R(f)_i/eta_i | [P]: b u_i w = B(f_i,w^) for the word u_i with b u_i = (rho_i,e_i) and w = f(C). It holds for every f of degree <= 9 whose values agree with v at the eight live nodes, because rho_i = 0 on Z. So degree 7 is enough | right |
| b(tv) = -R(f)t for v in F_9, f in P_7 with the live values of v | [P]: sum over all stages of b t f(c) is 0 (length 7+7), b = 0 on Z | right |
| R(T_l)t = 0 and (yR(T_l))t = 0, l = 1..4 | [P]: R(T_l)t = -b(t v_l), length 15. R(T_l) has order 8 by the construction of 14' to 17', so yR(T_l) = R(tT_l) is a row of order 7, and its product with t is -b((ct)v_l), length 16. ct is in F_8. These are sums b v_k v_l; those with the dead index are 0 because b = 0 there | right |
| first unit row: t(1') = 0 | equation | right |
| **the nine rows span the eight-dimensional space of rows of order 7** | [P]: a row of order 7 is determined by its functional on P_7. [I]: 8 x 8 minor of the functionals on 1, s, ..., s^7, in both formulations. The row of 1' is needed: without it my program finds no nonzero minor [N] | right |
| so b(tv) = 0 for all v in F_9 | [P] | **right** |
| interpolating polynomial T of t at the eight live nodes, degree <= 7 | [P]: subtract a multiple of Pi, the monic polynomial of degree 8 that vanishes there | right |
| r = bCA - b(1-C^2)/2 annihilates all words of length <= 14 | [P]: int t Jf = int (1-t^2)f/2 | right |
| r t^2 = r(t-T)^2 = -c^2 sum over right stages of eta_i delta_i (T-t)_i^2, delta = A'c' - c'^2/2 | [P]: 2Tt has length 14 and T^2 has degree 14 (with degree 8 this fails). At the live left stages t = T. On Z the unit vectors are in F_8, also in the joined method, so r = 0 there | right |
| b(1-C^2)t^2 = 0 | [P]: t, ct in F_8 | right |
| bA = b(1-C) | [P]: 0 on the right by A'1 = c'; on the left it annihilates columns that span | right |
| (A e_2)^2 in F_6 | [P]: S = mixing of the stages 4, 5 and 6, 7 (equal nodes). Each changes r n^2 by -th r_j(n_i-n_j)^2, linear in th, for the rows r of 10 and 11. The 2 x 2 system is regular, and 1-th is not 0 [I] | right |
| hidden system, eight equations, uniform in the visible zero | [I]: the visible enclosures enter F(x0) and F'(box); the preconditioner is a fixed matrix | right |
| coefficients real algebraic; order exactly 17 | [P]: regular zeros of rational systems and one real square root. 18 b c^17 - 1 is not 0 [I] | right |

**All trees [P].** Let H_k = F_k for k <= 13, H_14 = F_14 + <t^2>, H_15 = F_15 + AH_14 + CH_14 + tF_8, H_16 = F_16 + AH_15 + CH_15 + tF_9 + F_8F_8. *Claim:* the product of the stage vectors of a forest with k <= 16 vertices is kappa c^k + d with d in H_k. One tree: A maps H_(k-1) into H_k. Powers of c times d: C maps H_(k-1) into H_k. Products d_i d_j, i >= j, i+j = k <= 16:

| j | i | product |
|---|---|---|
| 1 | | d_1 = 0 |
| 2 | 2..14 | multiple of e_2, in F_2 |
| 3 | 3 | in <e_2,n^2>, n = Ae_2, in F_6 |
| 3 | 4..13 | in K^Z0, in F_7 |
| 4, 5, 6 | j..16-j | in K^Z0, in F_7 |
| 7 | 7, 8, 9 | in K^Z0 + <t^2>, K^Z0 + tF_8, K^Z0 + tF_9 |
| 8 | 8 | F_8F_8 |

Nothing else has i+j <= 16. b annihilates H_16: the new elements are t^2 with words of length <= 2, tF_8 with one letter, tF_9 and F_8F_8. b t^2, bC t^2, bC^2 t^2, b(tv), bC(tv) (v in F_8) and bF_8F_8 are sums b v_k v_l. bA = b(1-C) reduces bA, bAC and bA(tv) to these, and bA^2 t^2 = bA t^2 - bCA t^2. bCA t^2 has its own equation; b tF_9 = 0 was shown above. **So the list in the README is complete.**

## 5. What had to be added

(a) *Distances of the nodes.* Lemma B needs that no left node equals a right node, also for the stages of Z0; rho_i = 0 on Z needs it too. `table17.py` divides only by the distances of the nine left nodes outside Z0 (these include the nodes of 8 and 11). The nodes of 2, 3, 4 = 5, 6 = 7 and 10 are not compared. All 18*17 distances are nonzero [I], with their enclosures (`pivots17.py`) and with mine (`b17.py`). Smallest: 2.4e-2, 3.8e-2, 8.9e-3, 4.3e-4 for `first`, `a`, `b`, `c`. An assertion in `table17.py` would complete the program.

(b) *Skipped pivots.* `table17.half` uses `join21.lin`, which skips a column if its pivot interval contains 0 (the gap found at order 21). The certified ranks 7, 10, 13 use the tableau computed in this way, so the point matters. `pivots17.py` logs the 26 systems of each method: **the number of certified pivots always equals the number of unknowns.** So no column is skipped, the solution is unique, and it is the exact combination, which exists by Lemma A. `lin` does not assert this.
 *Other tests of the form "contains 0":* the 171 entries on and above the diagonal of the left tableau that are set to 0 are exactly [0,0]. The residual test in `lin` is only a consistency test. `visible17.py` and `products17.py` contain no such acceptance.

(c) *Opening of type (9,1).* The README refers to notes that contain a short derivation and a numerical test. Proof of the hypotheses of Lemma A (unit d, xi = x/d, Q = t^2(t-xi)^2):
- After stage 9, U_5 = {(QP)': P in Pi2}, Pi2 = {P in P_2: nu_7((QP)') = 0}, dimension 2, nu_7(f) = f(k) - a f(1). Pc in Pi2 with J(QPc)(xi) = 0; then J(QPc) = Q Cu with Cu = t(t-xi)(e1 t+e0) [X]. Pb and Ph = Cu + (t-z1)Pb in Pi2 are given by two linear equations. Stage 10 kills Jg and (t-z1)g for g in U_5 by definition.
- Psi = Q Ph. Psi' = QPc + QPb + (t-z1)(QPb)' [X], and QPc = J((QPc)'), QPb = J((QPb)'). So the functional of 10 kills Psi', and U_5 = <Psi'> after 10. Stage 11 kills Psi and ((t-w1)Psi)' = Psi + (t-w1)Psi', as required; the third condition, on (Q Cu)' + ka Psi', is a free choice.
- After 11, U_6 = <Psi, ((t-w1)Psi)', (Q Cu + ka Psi)'>; all of it vanishes at xi. Put F = Jf for f in U_6. Stage 12 needs F(w1) = t_2 F(xi): true for J Psi by definition of t_2, for the other two because both sides are 0 (choice of ka).
- After 12, F'(w1) = 0: the space of F is spanned by E2 = J Psi - (t-w1)Psi and E1 = Q(t-w1)^2(t-w2), a multiple of Q(Cu + ka Ph + be(t-w1)Ph); be makes w1 a double zero, and w2 is the third zero. E1 vanishes at w2 and xi, so stage 13 needs only t_3 = E2(w2)/E2(xi). After 13, F'(w2) = 0 leaves one F, which defines t_4.
- Equal nodes are (4,5), (6,7), (8,9), (11,12) only [I]. The combination sigma of Lemma A is a multiple of e_5 at stage 7, 0 at stage 9 and a multiple of e_9 at stage 12. So it is 0 at the earlier stage with the same node.

`ident17.py` checks the identities symbolically and all hypotheses at the stages 6 to 14 in rational arithmetic at six random parameter sets. With a node changed by 1/1000 they fail at every stage.

## 6. Own programs

`fixball.py`: balls with integer midpoint and radius in units 2^-1700, sparse gradients, Krawczyk's test (own code; `fixball_test.py` compares 4.8 million enclosures with rational arithmetic). It replaces FLINT, which is not installed where this was run.

*Visible system (`a17.py`): 65 equations in 66 unknowns; z1 is fixed at its decimal value* (the authors fix P_18,l for the first live l in `first`, y_15 in `b`, x in `c`; so the exact methods differ slightly). Nothing is eliminated:
- opening: U_6 from the four polynomials Jg, (t-z1)g by linear algebra; the conditions of 13 and 14 with multipliers, F(w2) - t_3 F(xi) = m1 F'(w1) and F(w3) - t_4 F(xi) = m2 F'(w1) + m3 F'(w2);
- stages 15 to 18: the functional composed with J is a combination, with unknown coefficients, of the functionals of the earlier stages from 12 on (seven equations on t, ..., t^7 each), and sum_l P_jl(n_l-y_j)t_l = 0;
- join: B(f,.) is a combination of the functionals of 15 to 18 on t, ..., t^8 for f = J^2 om, (z-X/c)J om and z^2 om - e1 z om + e2 om - t' J om. No interpolating polynomial, no determinant.

*Hidden system:* basis t, ct, u of the live part of F_8 (u = one v_l). Only the four rows of order 8 are used. With W = R(Pi), V_p = R(T_p), T_p in V_8 the interpolating polynomial of the profile p: eta = W/Pi(y) and **b p q = sum over right stages of V_p V_q/eta - int T_p T_q** [P: b T_q(C)p = 0, length 16]. No left weights. delta is computed from the rows that annihilate it, not from A.

*Tableau (`b17.py`):* join by linear equations on 18 independent word columns; it uses neither rho = 0 nor b = 0 on Z.

| test | `first` | `a` | `b` | `c` |
|---|---|---|---|---|
| Krawczyk, 65 equations, box 1e-60: norm | 5.9e-46 | 5.9e-46 | 5.6e-47 | 3.8e-47 |
| Krawczyk, 8 equations, uniform, box 1e-70: norm | 4.7e-46 | 1.1e-44 | 2.6e-39 | 6.3e-49 |
| also passed with boxes 1e-200 and 1e-170 | yes | yes | yes | yes |
| minors for the left ranks 7, 10, 13, the right rank 9, the functionals on P_7, the nine rows | nonzero | nonzero | nonzero | nonzero |
| smallest abs eta | 5.9e-7 | 2.1e-8 | 2.7e-6 | 6.1e-4 |
| 630 stored decimals, scaled difference | 1.4e-107 | 1.6e-107 | 1.8e-109 | 2.9e-108 |
| 18 b c^17 - 1 [I] | 2.478847e-7 | 2.395899e-7 | -7.972856e-7 | -4.606942e-7 |
| dimensions of F_2..F_9 [N] | 1, 2, 3, 5, 7, 10, 13, 17 | same | same | same |
| all rooted trees by spans, orders 1 to 17 [N] | 1.6e-280 | 1.9e-280 | 1.5e-282 | 2.4e-286 |

Order 18 fails in all four cases. b F_7F_9, b F_8F_8 and bCA F_7F_7 are 0 to 300 digits; b F_8F_9 and bC^2A F_7F_7, which are not needed, are not 0 (`first`: 4.6e-2, 1.2e-8).

*The authors' programs* were rerun in a copy for all four methods; the numbers agree with their logs and their table.
*`trees16.py`:* a function was split; nothing else changed. The committed version has the SHA-1 that was checked for order 16. `rank16.py` and `tableau16.py` give byte-identical output with both versions, equal to the stored logs.

## 7. Negative controls (`controls17.py`, method `first`)

A center shifted by 1e-40 (one case for each system), or 1e-40 added to one equation (three of the 65, three of the eight): the test fails in all eight cases, image and box are disjoint.
One hidden equation changed by 1e-30, solved again, all trees tested. i|j: a forest with i and a forest with j vertices at the root; T: one subtree at the root.

| changed | orders that fail (up to 17) | splittings at the first failing order |
|---|---|---|
| b t t | 15, 16, 17 | 7\|7 |
| b t ct | 16, 17 | 8\|7, 14\|1, T |
| b t u | 16, 17 | 8\|7 |
| b ct ct | 17 | 9\|7, 8\|8, 14\|2, 15\|1, T |
| b ct u | 17 | 9\|7, 8\|8, 15\|1, T |
| b u u | 17 | 8\|8 |
| t(1') | 17 | 9\|7 |
| bCA t^2 | 17 | 15\|1, T |
| mixing of 4, 5 or of 6, 7 | 16, 17 | 8\|7, 14\|1, T |
| one coefficient a_ij (two cases) | 2 to 17 | |

For the eight equations this is what the induction in Section 4 predicts: each of them is needed, and t(1') = 0 is used only for bF_7F_9.

## 8. What was not checked

Orders 20 and 23 in the same README; lower bounds and minimality; the searches in `one_more/order17c`; the other linear solutions there. The interval library `iv.py` was read and used, not tested again. My programs take their starting values from the stored files and use the same eight hidden parameters; `a17.Sys` and `a17.right` are adapted from `../orders16_21_exact/a16.py`.

## 9. Versions and files that must be committed

SHA-1 (first 12 digits), the same at the beginning and at the end of the check (`logs/sha_start.log`, `logs/sha_end.log`): README 0d68aab66157, visible17 af12449918c9, products17 75dd618b21e9, table17 f89ec8133580, adjoint23 cf942cb8d4b3, join16 f336af84ac4c, trees16 d1ecbca896c5, rank16 836d0eb0b189, join21 321abab62101, opening5 7d1afd01e4ee, chain21 152ac9dd516f, build28 0b5a72e1a6c2, iv 7b43dce7868c, methods first bd8e0146e66f, a 04ff3382ae0b, b 7fcb073bdfb3, c 690c5a8d47bc.

*Needed by the proof and not in the repository:* `cgpt/certify-17-20-23/`: `README.md`, `visible17.py`, `products17.py`, `table17.py`, `adjoint23.py` (helper functions), and the logs `visible17`, `products17`, `table17*`, `verify17-*`.
*In the repository in an older version:* `cgpt/priority-work/trees16.py` (the committed version lacks `right_for_products`, so `products17.py` would not run). `join21.py` and `opening5.py` are also changed, but the order-17 programs use only functions that did not change.
*Only imported, already in the repository:* `chain21.py`, `realization/moderate/explicit20to22/` (`openings.py`, `real.py`, `data/s21_52_b1_1.json`), `realization/moderate/explicit9/data/g23_1.json`.

## 10. Files and commands

Python 3 with numpy and sympy; every run took less than 30 seconds on one core. COPY: scratch copy of the files above. M: `../../../search/solutions` (until 2026-12-12: `../../one_more/order17c/methods`, files `s35_p17_NAME.txt`). NAME: first, a, b or c. `tmp/` is scratch, not to be committed.

    python3 -B fixball_test.py
    python3 -B ident17.py
    python3 -B pivots17.py COPY NAME
    python3 -B a17.py M/s35_p17_realization_NAME.txt tmp/a17_NAME.pkl
    python3 -B b17.py tmp/a17_NAME.pkl M/s35_p17_realization_NAME.txt tmp/s35_NAME_300.txt
    python3 -B t17.py tmp/s35_NAME_300.txt                       (spans17.py: defect spaces, all trees)
    python3 -B controls17.py tmp/a17_first.pkl
