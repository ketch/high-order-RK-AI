# DIRK methods of order 14 for all rooted trees: 20 stages suffice

Date: 2026-12-08. One agent. Checked independently: `../../checks/dirk_order14_nonlinear/CHECK.md` has its own existence proof and certificates for all three stored methods, confirms Lemmas 1 and 2 and the side result, and lists four small corrections in its Section 8 (none changes a result). Not peer reviewed, not formalized.
Labels: [P] proved here by hand; [I] proved with ball arithmetic (`certify.py`); [N] numerical; [Q] quoted; [C] conjecture or count.
O14 = `../order14/NOTES.md`, LOWER = `../lower/NOTES.md`, UPPER = `../upper/NOTES.md`, E12 = `../../one_more/order12_nonlinear/NOTES.md` (explicit, order 12, 19 stages).
Notation of O14: E_k = columns of words of length <= k, F_k = those with polynomial 0 ("defects of degree <= k"), d_k = dim F_k, U(j) = residual polynomials in tP_{j-1}, K = t P_6^{(1,1)}(2t-1), J = integration from 0, delta_y: f -> f(y), J_y: f -> (Jf)(y). K^Z = columns supported on the stages in Z.

## 1. Result

**There is a DIRK method (A lower triangular, c = A1) with 20 stages, real coefficients and classical order 14** [P]+[I], Sections 2 to 4; confirmed on all trees [N]. With the lower bound 20 (LOWER, Theorem 11 [Q], checked in `../../checks/dirk_lower`; it already holds for linear problems and for every field of characteristic 0), **20 is the minimum over the reals.** D. K. Zhang states a method with 21 stages [Q].

| test | `methods/s20_p14_first.txt` | `methods/s20_p14_second.txt` (the certified one) |
|---|---|---|
| `check_trees.py`: reads only the file, shares no code with the construction | all 53272 trees of orders 1..14: abs(gamma b Phi - 1) <= 5.1e-83 | <= 2.8e-84 |
| the same, order 15 (must fail) | all 87811 trees violated | all 87811 violated |
| `../../checks/moderate_dirk/series_test.py` (the supervisor's power series test) | relative defects <= 4e-88 at orders 1..14, >= 1.6e-7 at order 15 | passes, `logs/series_second.log` |
| two entries of row 15 changed by 1e-12, row sum kept | fails, as it must | |
| max abs a, max abs b, implicit stages | 1.9e5, 7.0, 12 | 1.2e5, 2.8, 12 |

The program `check_trees.py` reproduces the known failure of the linear method of O14 (3 of 48 trees of order 7). These methods are not practical: large coefficients, b_15 about -2e-8 with a defect of size 1e4 at stage 15, and one node outside [0,1] (c_15 = -0.42). A third one, `methods/s20_p14_smaller.txt`, has max abs a = 1.2e4 (Section 6).

## 2. The structure, and why all trees follow

The structure is that of E12, one degree higher; the coordinator suggested it. *Z = {2,3,4,6}, W = the other 16 stages, F_5 in K^Z, F_6 = K^Z + <t>* with one defect t that vanishes on Z. So b = 0 on Z, and t is not 0 at stages with nonzero weight. (supp F_6 has 18 stages, so Theorem 3 of O14 does not apply.)

**Lemma 1 [P].** *Let a tableau with 20 stages and c = A1 have order 14 for linear problems. Let |Z| = 4, F_5 in K^Z, F_6 = K^Z + <t>, t = 0 on Z. Let t, ct and K(c) be linearly independent on W without stage 20. If t_20 = 0 and sum b_i t_i^2 = sum b_i c_i t_i^2 = 0, the method has order 14 for all rooted trees.*
Proof. By O14, Section 2: d_6 = 5, d_7 = 7, F_2 = 0, bA = b(1-c), and e_20 is in E_7 with a polynomial kappa K (checked there). Scale K = t (d/dt)P_7(2t-1), P_7 = Legendre polynomial, so <K t^j> = 1 for j <= 6. Pairing with bC^j gives kappa = b_20. Let k be the column K(c) - e_20/b_20 on W, and 0 on Z. (Its entry at stage 20 is 0 only if b_20 = 1/56, the Lobatto weight; here it is not.)
(i) K(c) - e_20/b_20 is in F_7 and K^Z is in F_6, so k is in F_7. Also ct is in F_7. So F_7 = K^Z + <t, ct, k> (dimension 4+3 = 7).
(ii) sum b t k = 0: it equals sum b_i t_i K(c_i) - t_20; the first sum is b K(C) t, a caterpillar expression of degree 7+6 = 13 with value 0, and b = 0 on Z.
(iii) For a forest phi with k <= 13 vertices let x(phi) be its column and f its polynomial. *Claim:* x(phi) - f(c) is in F_k + [k >= 12]<t^2> + [k = 13]<ct^2, At^2, tk>. Induction: A maps these spaces to those of the next degree, and so does multiplication by polynomials in c. Let y, z be defects of degrees i, j in a product, i+j <= 13. Both are 0 for degrees <= 2. The part of yz on Z is in K^Z, which is in F_6, and i+j >= 6. The part on W is 0 if i <= 5 or j <= 5. Otherwise i+j = 12 and it is a multiple of t^2, or i+j = 13 and it is in t<t,ct,k>.
(iv) b annihilates F_k for k <= 13, t^2, ct^2, tk, and At^2 because bA = b(1-c). QED

So the third element k of F_7 on W costs no equation, as in E12. It must not be assumed to be in <t,ct>.

## 3. The half with this structure, and the count

**Left half [P]** (stage: useful functional; a = c_5, x = c_7, y = c_8).
- Stage 5 is an evaluation: the family of O14, Section 4, with theta = 0. The row e_5 acts on E_5 as delta_a, and a_55 = 0. a_33 and a_44 are free, they do not influence anything below, and c_4 = a - a_44.
- Stage 6: sigma = J_x - s7 J_a on {f in tP_4: f(a) = 0}. For f in U(4) = {f in tP_3: f(a) = (Jf)(a) = 0} (dimension 2) the two conditions of the move are (J^2 f)(x) - s7 (J^2 f)(a) = k6 (Jf)(x), and its negative if c_6 = x - k6, because J(tf) = tJf - J^2 f. So k6 = a_66 and s7 solve a 2 x 2 linear system. Fitted from numerical values, not needed: k6 = x(x-a)/(3(2x-a)) [N].
- Stage 7, explicit: delta_x - s7 delta_a on tP_5. It kills JU(5) by the choice of sigma, and (t-x)U(5).
- Stage 8: delta_y - s8 delta_a; s8 and k8 = a_88 solve a 2 x 2 linear system on the two-dimensional U(5).
- Stages 9, 10: the general moves of O14 (a_99 = 0, c_9 from an equation; a_10,10 free, c_10 from an equation).
The rows e_7 - s7 e_5 and e_8 - s8 e_5 annihilate F_6, so t = 1, s7, s8 at stages 5, 7, 8.

**Lemma 2 [P].** *If F_6 is determined by its values at stages 2..6 and F_7 by those at 2..8, and c_2, c_3, c_4, c_6 differ from all other nodes, then F_6 = K^Z + <t> and F_5 is in K^Z.*
Proof. For j in Z let y in F_6 have y_j = 1 and y = 0 at the other stages of 2..6. Then y_7 = s7 y_5 = 0 and y_8 = 0. (C - c_j)y is in F_7 and vanishes at 2..8, so it is 0, and y is supported on stages with node c_j: y = e_j. F_5 vanishes at stage 5 and t_5 = 1. QED

**Count.** The left half has 4 parameters (a, x, y, a_10,10), the right half is a general reflected half of O14 with 7, and 8 pairings remain: 3 parameters [N: rank 8 at the zeros that were kept]. The two free diagonal entries of the reflected stages 3, 4 influence b and t. So the 3 tree equations are posed on a 5-dimensional set, and **2 parameters remain**, besides a_33 and a_44. The branch is not overdetermined.
*Weights and t without the tableau:* let om be the weight of a combination of words of length <= 6 that is the unit row e_i on the right half, rho the left part of this row, z = c_i. rho vanishes on Z and is determined by rho (C-z) x = <om (t-z) f> for x = f(c), deg f <= 6, and for x = t (f = 0). Then b_i = <om> - rho 1 and b_i t_i = -rho t (`nl.py`, 0.15 s per evaluation).

## 4. Existence [I]

`certify.py` (python-flint, 1400 bits; own equations, the input is `zero_second.txt`): 18 unknowns (13 parameters and 5 nodes), two fixed; 16 equations: 5 node equations, 8 pairings, 3 tree equations. Pivots are chosen at the center and then kept, so the map is analytic on the polydisc. Derivatives are enclosed with Cauchy's estimate from one evaluation on a polydisc of radius 1e-70.
- abs(Y F) <= 1e-223, abs(I - Y F') <= 1.3e-32, second order term <= 2.9e-11: **a unique zero within 1e-130 of the center**; it is real by symmetry under conjugation.
- *Equations that are not used:* at explicit stages (reflected stage 7, stages 9 of both halves) (t-x)Ju is left out, where u spans U(j-2). It is automatic: tJ = Jt + J^2 gives (t-x)Ju = J(tu + Ju - xu), and tu, Ju, u are in U(j-1) [P]. The other four pairings follow from the relations in U(7) = U(6)+JU(6)+tU(6) at both ends, as in O14, Section 4 (a 4 x 4 determinant is certified).
- *228 quantities certified nonzero:* differences of all nodes; the numbers z of UPPER, Lemma 2'; the weights b_11..b_20; the stage 9 functionals on U(5), so that U(5) = 0; a 5 x 5 minor of F_6 at stages 2..6, a 7 x 7 minor of F_7 at 2..8 (Lemma 2); a 3 x 3 minor of t, ct, K(c) (Lemma 1).
- So both halves exist, they can be joined (UPPER, Theorem 3 [Q], checked for this use in `../../checks/dirk_order14`), and Lemmas 2 and 1 apply.
- *Controls that must fail, and do* (`logs/certify_controls.log`): center shifted by 1e-120; one moment changed by 1e-40 after Newton's method.

## 5. Cases at 20 stages

| case | status |
|---|---|
| F_6 = K^Z + <t>, Z = {2,3,4,6}, stage 5 an evaluation, right half generic | **methods exist** [P]+[I] |
| supp F_6 has 5 or 6 stages | impossible [Q: O14, Theorem 3] |
| supp F_6 has 7 stages, or other structures | not studied further: the minimum is settled |

*Side result, not needed above [P].* For every 20-stage method of order 14 (all trees) the row (b_i m_i), m = Ac^2 - c^3/3, is a multiple of the reflected defect m^ of degree 3. Proof. Let G_j be the rows orthogonal to E_{13-j}. G_j contains Fh_j, A and C map G_j to G_{j+1}, G_6 = Fh_6 has dimension 5, and all G_j annihilate the column 1. The proofs of LOWER, Lemmas 4, 7, 8, C, D use only these properties, so dim G_6 >= dim G_3 + 4 and G_3 = Fh_3. Forests of degree 3+10 = 13 give sum b m x = 0 for x in E_10. QED (Here it is 0.)

## 6. Search, and mistakes on the way

- *Linear part* (`search_W2.py`): 25 zeros in about 1450 starts on two cores, 20 and 5 minutes; a few have nearly equal nodes. Jacobian of rank 8 at the zeros.
- *Tree equations* (`solve_nl.py`: Newton's method in the 5-dimensional set, nodes kept at least 1e-3 apart, random starts from 3 to 9 linear zeros): 21 runs, 4 converged. The others stopped at the bound for the node distance or after 40 steps; this says nothing about further solutions. Zeros 0, 1, 3 of `logs/zeros.txt` have almost the same left half, zero 2 another one (max abs a = 2.3e8). All four were built as tableaux; 0, 1, 3 were tested on all trees through order 14, zero 2 only through order 9.
- *Smaller coefficients:* zero 3 has **max abs a = 11522** (`methods/s20_p14_smaller.txt`; all 53272 trees, `logs/trees_smaller.log`; not certified). A short descent from zero 0 (`improve_nl.py`, stopped) gave 3.0e4.
- *No calibration on order 13 was made.* It was not needed: the result is tested directly.
- A first version (`search_W.py`) imposed the structure by extra equations on the general left half; about 100 starts gave nothing. Solving the structure in closed form (`leftW.py`) gave zeros at once.
- The control "form" of `certify.py` first changed the moment before Newton's method, which then found a zero of the changed system and the certificate passed; that tested nothing. The same mistake is recorded in O14. Corrected.
- Lemma 1 first had the polynomial K/K(1) for e_20, which is true only for b_20 = 1/56. Corrected; `structure.py` confirms the present form (k_20 = 1.047).
- The first certificate used a radius that was too large for the second order term, and did not certify that the stage 9 functionals are nonzero on U(5). Both corrected.
- Before the coordinator's message I worked on exclusions (supports of F_6 of 7 to 12 stages with zero weights). These attempts were incomplete and are not recorded, except for the side result.

## 7. What a checker should look at first

1. The tableau files with their own tree test. 2. Lemma 1, in particular (i) and (iii). 3. Lemma 2 and the left half: that the moves are those of UPPER, Lemma 2'. 4. `certify.py`: the equations left out, the kept pivots, the use of Cauchy's estimate.

## 8. Next

Smaller coefficients with the two free parameters and other zeros; other positions of Z. The same structure at orders 15 and 16 (lower bounds 23 and 25, best known 24 and 27 [Q]): first find linear methods there.

## 9. Files and commands

    python3 check_trees.py methods/s20_p14_second.txt 14 100            # 15 s; a fourth argument "perturb": control
    python3 structure.py methods/s20_p14_second.txt                      # dimensions, K^Z in F_6, F_7 = K^Z + <t,ct,k>: residuals <= 1e-81
    python3 certify.py zero_second.txt [shift|form]                      # needs python-flint, about 30 s
    python3 -W ignore search_W2.py SEED SECONDS OUT                      # zeros of the reduced linear system
    DPS=40 python3 -W ignore solve_nl.py OUT SEED SECONDS ZEROS          # tree equations; results in logs/zeros.txt
    DPS=130 python3 -W ignore build_nl.py logs/zeros.txt INDEX NEWFILE [a_33 a_44 [NEWFILE for certify.py]]
    DPS=40 python3 -W ignore improve_nl.py ZEROS OUT SEED SECONDS        # descent in the family

`half.py` is a copy from `../order14`, `hpfun.py` consists of the functions of `../order14/build_lin.py`. `nl.py`, `leftW.py`: the structured half and the tree equations.
Indices 0, 1, 3 of `logs/zeros.txt` are the first, the second and the "smaller" method. `logs/linear_zeros.txt`: zeros of the linear system.

**To commit:** `NOTES.md`, all `*.py`, `zero_second.txt`, `methods/`, `logs/`. Not `tmp/` (scratch). All workstation jobs were stopped by PID.

(Note 2026-12-11: this folder was committed on 2026-12-08, commit 3258451.)
