# Order 12 with 19 stages

Date: 2026-12-08. Status: proof by hand plus interval arithmetic for the linear case; Theorem 1 confirmed by an independent check with its own proof and certificates, `../../checks/one_more_order12/CHECK.md`. The supervisor corrected the points listed in Section 1 of that file here. Caterpillar conditions unless stated otherwise.
Labels: [P] proved here; [I] proved with interval arithmetic (`certify.py`); [X] computed exactly; [N] numerical; [Q] quoted; [C] conjecture or heuristic count.

**Theorem 1 [P, I].** *There are real tableaux with 19 stages that satisfy all caterpillar conditions of order 12.* With the lower bound 19 [Q, `../../growth/PROOF.md`, `../../order12/`], **the smallest number of stages at order 12 for linear problems y' = M(t)y is exactly 19.**

Example: `methods/cat_s19_p12.txt` (60 digits). `check_method.py`, which shares no code with the construction, evaluates all 4095 words of length <= 11 separately: largest residual 2e-57 [N]. The residuals of length 12 reach 1e-6, so the order is exactly 12.
The method does **not** have order 12 for nonlinear problems (Section 7).

## 1. Notation

As in `writeup/proof/short_proofs.tex`: (A, C, eta, b) generalized tableau, n = 19 stages, p = 12; E_k, F_k: columns of words of length <= k, and those with polynomial zero; Eh_k, Fh_k: the same for rows; h = bA - b(I-C); <f> = int_0^1 f; J = int_0^t; P_k: polynomials of degree <= k; L = L_6' (derivative of the shifted Legendre polynomial of degree 6, L(1) = 42);
e = e_19. Rows on the first stages are compared at stages >= 2 only, and applied to columns that vanish at stage 1. "r has order k and functional phi": r is orthogonal to F_k and r f(C)eta = phi(f) for deg f <= k, f(0) = 0.
D_m: f -> f^(m)(c), d_m: f -> f^(m)(0).

## 2. What the count forces [P]

19 >= dim E_6 + dim Fh_5 = 7 + dim F_6 + dim Fh_5 >= 7 + 7 + 5. If h != 0, then dim Fh_5 >= 6 (`../../order12/NOTES.md`, Section 2 [Q]), and n >= 20. So at n = 19: h = 0, the method can be reflected, and
 dim F_5 = dim Fh_5 = 5, dim F_6 = dim Fh_6 = 7, E_6 = Ann(Fh_5), Eh_6 = Ann(F_5), Ann(F_6) = Eh_5 + K e_1^T, Ann(Fh_6) = E_5 + K e.
(The last two: dimensions 11 + 1 = 19 - 7, and e_1^T is not in Eh_5, e not in E_5.) e is in E_6 with polynomial b_19 t L, as in `PROOF_H0.md`, Section 4.
F_5 restricts isomorphically to stages 2..6: if dim F_4 = 4 this is lem:onestep, if dim F_4 = 3 it is lem:six. Stage 7 is a pivot of F_6: a row on stages 2..7 orthogonal to F_6 gives rows uA, u(C-c_7) on 2..6 orthogonal to F_5, so these are 0 and u = 0. One more pivot tau >= 8 of F_6 remains. Reflected: Fh_5 is determined on stages 14..18.

**Decomposition.** Let T = columns of E_5 that vanish on stages 1..6, G = columns of F_6 that vanish there, H = span(e_14..e_18). Then
 K^19 = K eta + F_5 + T + G + H + K e, dimensions 1 + 5 + 5 + 2 + 5 + 1,
T is isomorphic to tP_4 (polynomials), and A, C map F_5 -> F_5+G, T -> T+G+Ke, G -> T+G+H+Ke, H -> H+Ke. Here tP_5 = T + K tL, so *modulo G* the maps T -> T are the compressions C0, J0 of multiplication by t and of J to tP_5/(tL).
Let Q = T + G, isomorphic to the stages 7..13. So **the middle 7 x 7 blocks of C and A are extensions by the two-dimensional space G of two explicit 5 x 5 matrices C0, J0.** The eigenvalues of C0 are the zeros of L.

**Order conditions in this decomposition.** They hold if and only if
 (L) the columns w eta, |w| <= 5, have no component in G; (R) the rows bw, |w| <= 5, vanish on G and F_5.
Indeed (L) implies that w eta, |w| <= 5, is in eta + F_5 + T with the right polynomial, because only G leads back to T. Then w eta, |w| <= 6, is in E_6 and has the right polynomial. (R) is the reflected statement, and (bu)(w eta) with |u| <= 5, |w| <= 6 gives all words of length <= 11.
(L) says: let g be a linear form on G and consider gA and gC on T = tP_4. On degrees 1..4 they are functionals of rows of order 4 on stages 2..6. (Then the components F_5 -> G are minus these rows.) (R) is the reflection.

## 3. Why the proof for 18 stages fails [P]

With 18 stages dim G = 1. There is a row V on stages 2..8 orthogonal to F_6, VA and V(C-c_8) are multiples of *one* row u, and the two recurrences leave only c_7 = c_8 = x, V = evaluation at x. Orthogonality to e gives L(x) = 0, the reflection gives x' with L(x') = 0, and int_0^x tL/(t-x') = 0 is false.
With 19 stages dim G = 2:
- Two rows of order 5 (stages 7 and 8) are available before the first row of order 6 (stage 9, if tau = 8). So the first recurrence has solutions with c_7, c_8, c_9 different, in particular the derivatives D_1 + kappa d_1, D_2 + ... below. No node has to be a zero of L: e only has to be orthogonal to the rows of order 6, which is one linear equation for a free coefficient.
- Case A (dim F_4 = 3), which is impossible with 18 stages, is the one used here, at both ends.
- The row V (stages 2..9) and the reflected column X (stages 11..18) still satisfy VX = VAX = VCX = 0, but both now have free parameters, and these equations, part of the system of Section 4, have solutions.

Heuristic count [C]: pairs (A,C) of size m with a common flag, A nilpotent, have codimension m(m+1)/2. With m = 7, type A at both ends, the unknowns exceed the equations by 4. The same count gives -4 for 18 stages, and -1 for order 10 with 14 stages, where tableaux exist only over some finite fields.

## 4. The reduced system (one branch) [P]

*Opening of type A.* c = c_4 = c_5. Rows of order 4 on stages 2..6: u_4 = evaluation at c (stages 4, 5), and rho_6 with the moments (k-1)c^{k-1}, k = 2,3,4, and mu = (c-c_6)/c_6 for k = 1. c_2, c_3, c_6 and s = (u_4)_4 are free.
*Stage 7* (order 5): zeta_7 J and zeta_7(t-c_7) are combinations of u_4, rho_6 on degrees <= 4. Either c_7 = c_6 (type II), or (type I) zeta_7 = D_1 + kappa d_1 with **kappa = -(c/c_6 - 1)(c/c_7 - 1)**.
*Stage 8*, type I: zeta_8 = D_2 + lambda d_2 + w d_1 with 1 + lambda = c/c_8 (the case zeta_8 = d_1 is left out).
*Stage 9* (order 6): phi_9 J and phi_9(t-c_9) are combinations of zeta_7, zeta_8 and phi_9(tL) = 0. Either c_9 = c_8, or
 phi_9 = D_2 + kappa d_2 + v d_1, (lambda, w) = -c_9/(c-c_9) (kappa, v), v from phi_9(tL) = 0.
 So zeta_7, zeta_8, phi_9 span <D_1 + kappa d_1, D_2, kappa d_2 + v d_1>, **which does not depend on c_9**.
*Reflected end.* Put g = 1-c', c' = c_15 = c_16. The reflected stages 13, 12, 11 are of type I with the other alternative, **c_11 = c_12**, x = 1-c_11. Since C is diagonal, the coefficient that couples stages 11 and 12 must vanish. The relation between the six functionals D_1, D_2, D_3, d_1, d_2, d_3 on degrees 1..5 (divided difference) then gives all coefficients, including kappa', as rational functions of g and x (function `mirrored`).
(Without that coefficient being zero there are further solutions, a one-parameter family for each zero according to the check, in which C has a Jordan block at c_11 = c_12. All conditions hold there, but it is not a tableau. This was the first thing the numerical solution gave.)
Let P11, P12, P13 in tP_4 be the polynomials that represent these three reflected functionals on the weights (1-t)P_4.

**The equations.** Unknown: c, g, x. kappa = -P11'(c)/P11'(0), and
 (e1) P11''(c) = 0; (e2) kappa P11''(0) + v P11'(0) = 0; (e3) J0 P10 is in span(P11, P12, P13),
where P10, P11 span the polynomials killed by zeta_7, zeta_8, phi_9. Two conditions are needed in addition, because the program tests (e3) with a determinant: v != 0 and P11 has degree 5 (otherwise the determinant vanishes trivially; this happens for some zeros modulo primes). Both hold at the zeros below [I]. Then c_10 = phi_10(C0 P10)/phi_10(P10), where phi_10 kills P11, P12, P13 and is independent of phi_9.

**Two real zeros [I]** (`certify.py`, Krawczyk test, boxes of radius 1e-40, unique zero in each):
| c | g | x | kappa |
|---|---|---|---|
| 0.6406905516691725... | 0.1833688832607106... | 0.6034581375330536... | 3.4726... |
| 0.3118222545095314... | 0.1806935307728101... | 0.5616571361513876... | -0.7868... |

I did not determine all zeros, and not all branches.

## 5. From a zero to a tableau [P]

Choose c_9, (c_2, c_3, s, c_6) and the four reflected parameters. Rows rho_7..rho_13 of Q: the functionals zeta_7, zeta_8 (with independent components on G), phi_9, phi_10, phi_11 (killing P12, P13), phi_12 (killing P13), phi_13. `build_exact.py` defines A and C on them by expanding rho_i A and rho_i(C-c_i) in earlier rows. The expansions exist:
- rho_7, rho_8, rho_9: the formulas of Section 4.
- rho_10: the annihilator of <zeta_7, zeta_8, phi_9> is <P10, P11>. phi_10 J0 P10 = 0 is (e3), phi_10(C0-c_10)P10 = 0 is the choice of c_10. J0 P11 and (C0-c_11)P11 are in <P12, P13>, which phi_10 kills; and phi_10 P11 = 0.
- phi_9 kills P12 and P13, not only P11: by the formulas for stage 9 it kills J0 P11 and (C0-c_9)P11, and (C0-c_11)P11 = -theta P13 with theta = 6(5g^2-6gx+2x^2)/(g^2(x-g)), which is not 0 over the reals (CHECK.md, Section 2).
- rho_11: the annihilator of the earlier functionals is <P11>; as before.
- rho_12, rho_13: five earlier functionals are a basis. The coefficient of rho_12(C-c_12) at rho_11 is zero because (C0-c_11)P11 is a multiple of P13. So C is diagonalizable.
- rho_13 A and rho_13 C contain one free number each (a multiple of the row on stages 7..12 with functional 0). They are used for (R): let y_13, y_12 in Q be killed by rho_i, i <= 12 and i <= 11. Their T-components are P13 and a combination of P12, P13, and their G-components are independent. Ay_13 = 0 and (C-c_13)y_13 = 0 give A, C on one direction of G as -J0 P13 and -(C0-c_13)P13; Ay_12 and (C-c_12)y_12 are multiples of y_13, with
  the free numbers as factors. So (R) is the reflection of the conditions for stages 7 and 8, which hold for the right choice of the two numbers.
(L) holds by the conditions for stages 7 and 8. The components F_5 -> G, G -> H and those to e are then determined, and (L), (R) give all order conditions. Finally C is brought to diagonal form by a lower triangular matrix, and the stages are scaled to eta = (1,...,1).
*Nonvanishing.* All divisors, all eta_i, and the differences of nodes other than c_4 = c_5, c_11 = c_12, c_15 = c_16 are nonzero for the first zero with c_9 = 4/5, (c_2, c_3, s, c_6) = (1/4, c/2, 1/3, 2/5), reflected (1/15, 1/9, 2/5, 1/4) [I]. This proves Theorem 1.

**Free parameters.** For each zero of the reduced system this branch has **10 free parameters**: c_9; c_2, c_3, s, c_6; the four reflected ones; and one for mixing the stages 11 and 12, which have the same node (`build_exact.py` fixes it).

## 6. Tests

- `check_method.py methods/cat_s19_p12.txt`: dimensions of F_2..F_6 are 1,2,3,5,7 and the same for Fh, h = 0, as predicted [N].
- Model at order 11: Zhang's method with 17 stages has dimensions 1,2,3,5 for F_2..F_5 and Fh_2..Fh_5 and h = 0 [N]: the case without spare dimension, (6+5)+1+5 = 17, with type A openings at both ends (c_4 = c_5 = 0.7727, c_13 = c_14 = 0.6609). Its stage 7 is of type II, c_6 = c_7 = 1/3.
- Two more tableaux with other parameters, one for each zero: 200 digits, residuals of all conditions <= 1e-176; 120 digits, <= 1e-97 [N]. The residuals shrink with the precision, as they must for exact solutions.
- `exact_modp.py 127 283`: the same construction in exact arithmetic over the fields with 127 and 283 elements, from the zeros (c,g,x) = (104,66,17) and (150,234,184): all 4095 conditions hold exactly, and 4052 and 4092 of the 4096 conditions of length 12 fail [X]. Other zeros modulo these primes give no tableau; those that I looked at (p = 127) violate v != 0 or deg P11 = 5.

## 7. All rooted trees

**Open.** No method with 19 stages was found, and none is excluded. What is proved:

**Lemma [P].** *Let a 19-stage method have order 12 for all rooted trees. Let Fn_k be the span of all columns of forests of degree <= k with polynomial zero (closed under products with total degree <= k, and under A). Then Fn_5 = F_5 and Fn_6 = F_6. For y, z in F_5 and x in E_6: sum b_i y_i x_i = 0, in particular sum b_i y_i z_i = 0, and y_19 = 0.*
Proof. The tableau has the minimal n, so Section 2 applies. Fn_5 is orthogonal to Eh_6 and Fn_6 to Eh_5 and e_1^T (5+6 = 11). Their annihilators are F_5 and F_6. The sum is a tree condition of degree 5+6 = 11 with polynomial 0. e is in E_6, so b_19 y_19 = 0. QED

*Consequences for type A.* Let m = Ac - c^2/2. m^2, cm^2 and A(m^2) are in F_5. For stage 7 of type I with c_7 != c, or of type II over the reals, it follows that u_4 and rho_6 annihilate m^2, besides m, cm, c^2 m. If (u_4)_4 != 0 and c_2, c_3, c_6 are different, then **m is a multiple of e_2 on stages 2..6 and c_3 = c/2** [P], and b_2 = 0 if no stage i in 14..18 has c_i = c_2 and (Ac)_i = 0. The exceptional cases ((u_4)_4 = 0; c_2 = c_6) were not followed up.

**The branch of Sections 4 and 5.** Impose c_3 = c/2; c_2 then has no influence on the equations below (tested at one point [N]), and 8 parameters remain (the search below fixes the mixing of stages 11 and 12, so it covers only a 7-parameter slice). The Lemma gives 4 equations y_19 = 0 and 10 equations for the quadratic form on F_5 (and 8 more for F_5 x G). So the family is strongly overdetermined [C].
Numerical least squares on the first 14 equations: `nonlinear_branch.py`, 11 starts for the first zero and 16 for the second (at most 60 function evaluations each, not counting those for the Jacobian; stopped by hand after 7 minutes): smallest norms of the residual 0.13 and 0.50, so no solution [N]. This is very weak evidence: few starts, 6 of the 16 ended where no tableau exists, and not all others had converged. The search in the check, with all 8 parameters, ran into degenerate limits (merging nodes) and is not evidence either. The logs are `tmp/nbB_0.log`, `tmp/nbB_1.log`.

**Openings of the type of Zhang's order 11 method.** There c_7 = c_6 (type II), and all columns of F_4 vanish from stage 7 on; one element of F_5 does not, with values t_i, i >= 7, at the later stages. Assume this for (12,19), and that F_6 at the stages >= 7 is spanned by t and Ct. Then, with rho = c_7/c, [P]
 t_7 = 10 rho^3 - 15 rho^4 + 6 rho^5, and t_8 is a polynomial in c_7/c, c_8/c (`zhang_opening.py` [X]).
 Zhang's method satisfies both: 0.3729 and 0.2962 [N]. Since e is in E_6, there are numbers al, be with
 (al + be c_i) t_i = -c_i L(c_i), i = 7..18. [P]
Counting the remaining conditions for stages 7..11 gives finitely many solutions [C, confirmed by the exact equations for stage 9, which define curves in (c_7, c_8, c_9)/c]. The reflected opening then imposes two more equations.
Sweep (`zhang_sweep.py`, run in pieces for -3 <= c_7/c <= -0.02, 0.02..0.98 and 1.02..4; real, double precision, grid search, so solutions can be missed, and listed ones with a node 0 may be spurious): for no solution found does R = <P12, P13> contain a first reflected functional of type A (I or II).
 The smallest distances are 2.1e-6 (c_7/c = 2.8615, c = 0.1919, the same value for both orders of stages 9 and 10) and then 2.7e-5. The functionals are nearly dependent, so small distances are common. The value 2.1e-6 was reproduced in the check and is not a rounding error. The program skips the first grid cell of each piece. A zero would satisfy only the first of the two equations. [N]
Not covered: tau > 8, equal nodes among stages 7..11, t_i = 0 at zeros of L, other G, dim F_4 = 4 at either end.

## 8. What a checker should look at first

1. Section 2: (L) and (R) imply all order conditions; the block structure, in particular that F_5 -> T, T -> H and F_5 -> H vanish.
2. Section 5: the expansions of rho_10 to rho_13, and the two free numbers used for (R).
3. `certify.py`: interval arithmetic of mpmath; "zero" there means that the interval contains 0, and the exact zeros come from Section 5.
4. The quoted lower bound n >= 19, and dim Fh_5 >= 6 for h != 0.

## 9. Next

- Classification of all branches of the reduced system (types I, II; dim F_4 = 4; tau = 8, 9, 10; equal nodes).
- All trees: the Lemma in Section 7 is strong. Use it to classify the openings completely, then combine with the reflected end. This is the more promising way to exclude 19 stages for nonlinear problems; the counts suggest exclusion [C].
- Smaller coefficients for the linear method: the 10 free parameters have not been optimized (largest |a_ij| about 3.8e3, largest |b_i| about 900 in the stored example).

## 10. Scripts

`build_exact.py` (construction, writes methods/), `reduced_exact.py` (reduced system), `certify.py`, `check_method.py`, `exact_modp.py`; `reduced_num.py`, `reduced_diag.py`, `build_num.py` (the double precision search that found the zeros: `python3 reduced_diag.py 100 0`); `nonlinear_branch.py`, `zhang_opening.py`, `zhang_sweep.py` (Section 7). `tmp/` contains scratch files.
