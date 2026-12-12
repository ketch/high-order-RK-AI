# Order 15 with 28 stages and with 29 stages, all rooted trees

Date: 2026-12-08. Not checked by anyone else (except that both methods passed the supervisor's two numerical tests), not peer reviewed, not formalized.

**Current status (2026-12-12):** the existence of a 28-stage method with real algebraic coefficients within 4e-111 of `methods/s28_p15_first.txt` (removed 2026-12-12; kept copy `search/solutions/s28_p15_realization_first.txt`; see realization/cleanup/METHODS.md) is proved and checked (`../../checks/order15_28/CHECK.md`, FINDINGS 82), so order 15 needs 27 or 28 stages. 27 stages (Section 9f) were studied later in `../order15_27/`, `../order15_27b/` and `../order15_27c/`; still open (`../../../FUTURE_TASKS.md`, High). At order 16 (Section 9g) the bounds are now 30 and 31 (FINDINGS 151; 95, 137).

Labels: [P] proved here; [X] exact computation; [M] exact modulo a prime; [N] numerical; [Q] quoted; [C] heuristic count.

**Main result [N]: 28 stages** (`search/solutions/s28_p15_realization_first.txt`, Section 9). Found after the 29-stage method, which Sections 1 to 8 describe. Section 9 uses their notation and lemmas. The lower bound is 27 [Q], so the minimum would be 27 or 28.

**Result [N].** *An explicit Runge-Kutta method with 29 stages satisfies all 141,083 order conditions of orders 1 to 15:* `methods/s29_p15_first.txt` (removed 2026-12-12; see realization/cleanup/METHODS.md) (110 digits, max |a_ij| = 1.9e6, max |b_i| = 56, nodes in [0, 1.32]). Best before: 30 stages (this project), 31 (stated by D. K. Zhang). Lower bound 27 [Q, `../../growth/PROOF.md`].
**The existence proof is reduced to a certificate [P, unchecked]:** Sections 2 to 6 prove that a zero of 11 rational equations in 11 unknowns gives order 15 exactly, if a list of numbers is not 0 (Section 7). Independently, `cgpt/order15-29-stage-construction.md` (read only, not checked by me) reports a Krawczyk certificate for these 11 equations at another member of the family, and the same final argument as Section 6.

## 1. Tests of the method

| test | result |
|---|---|
| `supervisor_alltrees.py FILE 29 15` (`logs/alltrees_first.log`) | relative errors <= 1.4e-100 at orders 1..15 (87,811 trees at order 15); order 16 fails: 1e-6 in the first 3000 trees |
| supervisor: the same and a power series test on random nonlinear systems | passed (communicated to me) |
| dimensions of F_2..F_7 (`structure.py`, `logs/structure_first.log`) | 1, 2, 4, 5, 7, 10; F_6 = 0 at all stages with weight != 0; gap between accepted and rejected remainders: 0.036 against 1.7e-99 |
| a method of the same type that satisfies only the linear equations (random hidden parameters) | all trees of order <= 14 hold with 60-digit data (1.4e-43), as Section 6 predicts |
| ten equations at the zero, row-scaled Jacobian (20 unknowns) | smallest singular value 4.7e-5: rank 10 |

b = 0 at the stages 2, 3, 4, 5, 6, 7, 9, 10. Equal nodes: (7,8), (9,10), (25,26).

## 2. Notation

As in `../../checks/order14_nonlinear/CHECK.md`, Section 1 (words, W_j, F_j, w^, u~, rows of order j with a functional, B_j, left system, Lemma A, Lemma B). V_j = tP_{j-1}. J: integral from 0. delta_x f = f(x), I_x f = int_0^x f, II_x f = int_0^x (x-t)f. B(g,f) = int_0^1 g(1-t)f(t)dt. K^Z: columns supported on Z. Primes: stages of the right half in the reflected order (i' is stage 30-i). r_i: the row that Lemma A gives at stage i (entry != 0 at stage i, 0 after it).
*Lemma B is used with 15 + 14 stages and words of length <= 14* (replace 13 by 14 and 12 by 13 in its proof; nothing else changes). Its hypothesis is B(g,f) = 0 for g in Uh_l, f in U_j, l+j <= 14.
Z = {2,...,7,9,10}; W = {1,8,11,12,13,14,15}. The stages 8, 11..15 are called live.

## 3. Left half (15 stages): no equation except one for the opening [P, X]

Parameters x, Y, w3, w4, a4, w5, a5, b5 and c_2, c_3, c_5, c_6. W0 = (5Y-2)/(10Y-5), y = Yx, w = W0 x, so **10 Y W0 - 5Y - 5W0 + 2 = 0**. g = -(1-Y)(1-W0)/(Y W0), c_9 = x/(1-g). q = t^2(t-x)^2.
Let u be the monic cubic polynomial in V_3 with II_x(u) = II_x(tu) = 0, and q3 = t(t-c_3).

| stage | order | node | functional | why Lemma A applies | afterwards |
|---|---|---|---|---|---|
| 2, 3 | 1, 2 | c_2, c_3 | values at c_2, c_3 | B_1 = 0 after stage 2 | B_2 = <q3> |
| 4 | 3 | c_4 | N_4: kills Jq3, u; N_4(t) = 1 | c_4 = N_4(t q3)/N_4(q3) | B_2 = 0 |
| 5 | 3 | c_5 | N_5: kills u; N_5(t) = 0, N_5(t^2) = 1 | B_2 = 0 | B_3 = <u> |
| 6 | 4 | c_6 | II_x | II_x(u) = II_x(tu) = 0, and II_x(Ju) = (x II_x(u) - II_x(tu))/2 | B_3 = <u> still, B_4 = ker II_x |
| 7 | 5 | x | I_x | I_x(Jf) = II_x(f), I_x((t-x)f) = -II_x(f) | B_5 = ker I_x |
| 8 | 6 | x | delta_x | delta_x(Jf) = I_x(f); tau = 0 | B_4 = <G''>, G = t^3(t-x)^3 |
| 9 | 5 | c_9 | f'(x)+g f'(0) | kills JG'' and (t-c_9)G'' [X]; on G'' it is 6x^3(1-g) != 0 | B_4 = 0, B_5 = {(qP)': P in P_2, P(x)+gP(0) = 0} |
| 10 | 6 | **c_9** | zeta = I_w - al I_x - be I_y | al, be: zeta(qP) = 0 for P in the plane (two equations). zeta((t-c_9)(qP)') = 0 is then an identity in Y, W0 [X] | B_5 = <(q(t-y)(t-w))'> |
| 11 | 6 | y | delta_y | q(t-y)(t-w) vanishes at y; tau = 0 | B_5 = 0 |
| 12 | 7 | w | delta_w - al delta_x - be delta_y | on B_6 = ker(delta_x, zeta, delta_y): composition with J is zeta; the rest vanishes. tau = al e_8 + be e_11 | dim B_6 = 2 |
| 13 | 7 | w3 | delta_w3 - a3 delta_x - b3 delta_y | a3, b3: two equations, kills JB_6 | B_6 = <f6> |
| 14 | 7 | w4 | delta_w4 - a4 delta_x - b4 delta_y | b4: one equation, kills Jf6 | B_6 = 0 |
| 15 | 7 | w5 | delta_w5 - a5 delta_x - b5 delta_y | nothing to show | U_7 := B_7, dim 3 |

[X]: `identities29.py` (Y, W0 free symbols).
**Equal nodes.** Lemma A needs sigma = 0 at earlier stages with the same node. Stage 8: sigma = 0. Stage 10: the entry of sigma at stage 9 is the coefficient of the functional of stage 9 in zeta((t-c_9).) on V_5, written in I_x, delta_x, f'(x)+gf'(0). It equals a product of factors times 10 Y W0 - 5Y - 5W0 + 2 [X]. This is why Y and W0 are coupled; without it C would have a Jordan block. All other nodes must differ wherever sigma != 0 (an accidental equality such as the collision reported in the cgpt note destroys the construction).
**Rows.** r_8 = e_8, r_11 = e_11, r_j = e_j - a_j e_8 - b_j e_11 for j = 12..15 (a_12 = al, b_12 = be): all are 0 on Z. r_10 is supported on the stages 1..10.
**Defect spaces [P].** Let t_1, t_2 be 0 on Z and at stage 1, with values (1,0) at stage 8, (0,1) at stage 11, (a_j,b_j) at j = 12..15.
- The rows of order >= 7 are e_1, r_12..r_15: five independent rows, with common kernel K^Z + <t_1,t_2>. So F_7 is contained in it. *Equality holds if dim F_7 = 10 on the 15 stages* (a nonzero 10 x 10 minor, to be certified).
- The rows of order >= 6 are e_1, e_8, r_10, e_11, r_12..r_15. Their common kernel is {v in K^Z: r_10 v = 0}, dimension 7. So F_6 is contained in it, *with equality if dim F_6 = 7* (minor to be certified).
- r_3,...,r_15 have order >= 2 and are 0 at stage 2 (r_2 has order 1 and is never used for them). They annihilate F_2, so F_2 = <e_2>; (Ac-c^2/2)_2 = -c_2^2/2. r_4,...,r_15 have order >= 3, so dim F_3 <= 2, and F_3 = <e_2, n>, n = Ae_2 (n_3 = a_32 != 0).
- n is in F_3, so it is 0 on W. **Equation (11): r_10 n^2 = 0** (n^2: squares of the entries). With dim F_6 = 7 it says: n^2 is in F_6. It contains Y and c_3/x, c_5/x, c_6/x only (c_2 scales n); it is solved for c_6.
- The functionals of the seven rows e_1, e_8, e_11, r_12..r_15 separate P_6 (seven different nodes), so phi(W_7) contains K^Z + <t_1,t_2> and a complement: phi(W_7) = K^15.
- U_j = 0 for j <= 6, because B_6 = 0.

## 4. Right half (14 reflected stages) and the seven join equations [P]

Parameters C, p3, p4, p5, e, ka and r2, r3, h6, h9, h11, th. Use the variable s/C, so C = 1 in this section.
f = s + p2 s^2 + p3 s^3 + p4 s^4 + p5 s^5 with p2 = -(3p3+6p4+10p5), so f''(1) = 0. de = -f'(1), v = -de f''(0), q = s^2(s-1)^2, r = (s-e)f + ka JJq. Partner: h -> (1-h)/(1-(1+de)h).
Stages 1'..9' are those of `../../checks/order13_nonlinear/CHECK.md`, Section 3, with ka there = de and v: nodes 0, r2, r3, 1, 1, h6, partner of h6, partner of h9, h9. Afterwards B_5 = <f, Jq>: nu_7'(f) = 0 and nu_9'(f) = 0 by the choice of de and v, and Jq has first and second derivative 0 at 0 and 1.

| stage | order | functional | why Lemma A applies | afterwards |
|---|---|---|---|---|
| 10' | 6 | nu_10 kills Jf, JJq, f, sf | node h10 = nu_10(sJq)/nu_10(Jq) | B_5 = <f> |
| 11', node h11 free | 6 | nu_11 kills Jf, (s-h11)f, r | clear | B_5 = 0; B_6 = <Jf, r, h>, h = (s-h11)f |
| 12' | 7 | nu_12 kills Jf, r, JJf, Jr, sJf, sr | J(sf) = sJf - JJf, so nu_12(Jh) = 0; node h12 = nu_12(sh)/nu_12(h) | B_6 = <Jf, r> |

(nu_9' and nu_10 kill Jf, r, h: nu_9'(Jf) = nu_7'(f), nu_9'(sf) = 2nu_7'(f) + f''(1) = 0, (JJq)'' = q.)
*Join.* Let g in V_7 be the weight of nu_12: B(.,g) = nu_12 on V_7 (unique, since B is regular on V_7 x V_7).
**Equations (1) to (4): the functionals of the left stages 12, 13, 14, 15 kill g**, that is, g is in U_7.
Let H be a complement of g in U_7 (dimension 2), P_0, P_J, P_T the 2 x 2 matrices B(u,h), B(Ju,h), B(su,h) for h in H, u in <Jf, r>, and j = P_0^{-1}P_J, m = P_0^{-1}P_T. They do not depend on the complement, because nu_12 kills u, Ju, su.
**Equations (5), (6), (7): tr j = 0, det j = 0, tr(jm) = 0.** If j != 0, then j = v u with a row u and a column v, uv = 0, and tr(jm) = umv = 0, so um = h13 u.
*Stage 13':* the functional B(.,h) with h in H corresponding to the row u: it kills J<Jf,r> and (s-h13)<Jf,r>. Then B_6 = <v> (the kernel of u). *Stage 14':* a second functional, row u' with u'j = u, node h14 = tr m - h13; u'jv = uv = 0 and u'mv = h14 u'v. Then B_6 = 0.
So the functionals of 12', 13', 14' on V_7 are exactly {B(.,g): g in U_7}, B_7 of the right half is the annihilator of U_7, and U_j, Uh_j = 0 for j <= 6. **Lemma B applies without further equations.**
*Span.* The rows of order >= 6 of the right half are e_1' and those of 9'..14': seven rows R_k. If dim F_6 = 7 on the 14 right stages (to be certified) and the seven functionals are independent on P_6, then F_6(R) is their common kernel and phi(W_6) = K^14.
Finally stage 5' := (1-th) stage 5' + th stage 4' (same node), as in the order-14 check; this preserves all statements.

## 5. Joined tableau [P]

As Section 4 of the order-14 check. For each right stage i there is u_i in W_6 with b u_i = (rho_i, e_i), u_i~ = f_i(1-t), f_i = sum_k (R_k)_i g_k, g_k in P_6 the dual basis.
(a) For |v| <= 7: rho_i(C1-y_i)phi(v) = <f_i(1-t)(t-y_i)v^> (length 6+1+7 = 14). So rho_i(C1-y_i) annihilates F_7, which contains K^Z: **rho_i = 0 on Z**; the seven values on W follow from the moments v = t^0..t^6.
(b) eta_i = <f_i(1-t)> - rho_i 1. b - sum_i b u_i = (b1 - sum rho_i, 0) annihilates K^Z in the same way, so **b1 = 0 on Z**; its values on W follow from seven moments.
(c) If w is in W_8 and w^ = 0, then b u_i w eta = 0 (6+8 = 14), so the right part of w eta is -rho_i (left part). Hence for the whole method, with t_1, t_2 continued by -rho_i t_left: F_2 = <e_2>, F_3 = <e_2,n>, F_6 = {v in K^Z: r_10 v = 0}, F_7 = K^Z + <t_1,t_2>.
All eta_i != 0: scaling by diag(eta) gives eta = 1, c = A1. bA = b(1-C) holds too but is not needed.

## 6. All trees [P]

**Equations (8) to (10): S_ab = sum_j b_j t_{a,j} t_{b,j} = 0** for (a,b) = (1,1), (1,2), (2,2) (after scaling; in unscaled coordinates b_j t_a t_b/eta_j).
**Lemma.** *Under (1) to (11) all conditions of orders 1 to 15 hold.*
*Proof.* H_k = F_k for k <= 13, H_14 = F_14 + <t_1^2, t_1t_2, t_2^2>. b annihilates H_k, k <= 14. Claim: the product of the stage vectors of a forest with k <= 14 vertices is kappa c^k + d, d in H_k. One tree: A maps F_{k-1} to F_k, and Ac^{k-1} - c^k/k is in F_k.
Product of forests with i >= j >= 1, i+j = k: i <= 13, so the linear terms c^i d_j, c^j d_i are in F_k. d_1 = 0. For d_i d_j:
- j = 2: a multiple of e_2, in F_2. j >= 3, k = 6, so (3,3): in <e_2, n^2>, in F_6 by (11).
- 3 <= j <= 6, k >= 7: d_j is in K^Z, so the product is in K^Z, which is in F_7.
- (7,7): in K^Z + <t_1^2, t_1t_2, t_2^2>. j >= 8 is impossible. QED
Only the 48*49/2 = 1176 trees of order 15 with two subtrees of 7 vertices at the root use (8) to (10).

## 7. What a certificate needs

*Square system:* equations (1) to (11). Unknowns: ten of the 20 numbers (x, Y, w3, w4, a4, w5, a5, b5, C, p3, p4, p5, e, ka, r2, r3, h6, h9, h11, th), and c_6/x. `core.joineq` = (1)..(7), `nl29.full` = (1)..(10) without any tableau, `finish29.zn2` = (11). Values: header of the method file. `mpref.refine` chooses the ten unknowns by pivoted QR.
*Must not vanish:* zeta of Lemma A at every stage of both halves; all differences of nodes except the pairs (7,8), (9,10), (4',5'), in particular between the halves; Y, W0, 1-Y, 1-W0, Y-W0, 1-g, 2Y-1; N_4(q3); the 2 x 2 determinants for (al,be), (a3,b3); the coefficient of b4; zeta((qP)') for the second P of the plane; (q(t-y)(t-w))'(y); (delta_w3 on B_6), f6(w4); on the right nu_10(Jq), nu_11(f), nu_12(h), h6, 1-(1+de)h6, 1-(1+de)h9, nu_7'((s-h6)qq') and nu_8'(q^2) as in the order-13 check; det P_0, j != 0; eta_i; n_3.
*Minors:* dim F_6 = 7 and dim F_7 = 10 on the left half; dim F_6 = 7 on the right half; the seven functionals R_k independent on P_6.

## 8. How it was found; freedom

Search: `lin29.py` (seven equations, 14 unknowns, least-norm Gauss-Newton from random starts; about 2 to 3 of 100 starts converge), then `nl29.py` (hidden parameters drawn at random, ranked by the length of the Gauss-Newton step for S = 0, then ten equations in 20 unknowns). The first zero came 20 s after the start on one core. Earlier form of the join equations (traces on a 3-dimensional space): most zeros had h12 = h11 with a Jordan block, or h12 = h14; they are useless.
Ranking by residuals normalized with sum |b t t| failed: that residual becomes small when two nodes merge.
*Family [C]:* 20 - 10 = 10 parameters, two for c_3/x, c_5/x, one for c_2, and mixings of stages with equal nodes and weight 0. So much smaller coefficients should exist; no optimization was done.

## 9. 28 stages

**Result [N].** *An explicit Runge-Kutta method with 28 stages satisfies all 141,083 order conditions of orders 1 to 15:* `methods/s28_p15_first.txt` (removed 2026-12-12; kept copy `search/solutions/s28_p15_realization_first.txt`; see realization/cleanup/METHODS.md) (115 digits, max |a_ij| = 2.46e4, max |b_i| = 3.6e4, nodes in [0, 1.33], smallest difference of unequal nodes 4.7e-4).

| test | result |
|---|---|
| `supervisor_alltrees.py FILE 28 15` (`logs/alltrees_s28_first.log`) | relative errors <= 1.4e-104 at orders 1..15; order 16 fails: 6.4e-6 |
| `check_trees.py FILE 130 15` (copy from `../order13_nonlinear`, other tree generator) | 141,083 trees, absolute errors <= 1.1e-108 (`logs/check_trees_s28_first.log`) |
| dimensions of F_2..F_7 (`logs/structure_s28_first.log`) | 1, 2, 3, 5, 7, 10; F_6 = 0 on all stages with weight != 0; gap 2e-3 against 1.5e-91 |
| control: th changed by 1e-40 after solving (`logs/control_s28.log`) | orders 1 to 14 hold; **exactly 1176 trees of order 15 fail**, as the lemma predicts |
| Jacobians (row-scaled) | 9 linear equations: smallest singular value 2e-4; 3 equations S = 0 in 6 unknowns: 5.8, 4e-3, 9e-4 |

b = 0 at the stages 2..8 and 11. Equal nodes: (4,5), (6,7), (8,9), (11,12), (24,25). h = bA - b(1-C) = 0 (3e-109). (d_6,d_7) = (7,10); (dh_6,dh_7) = (7,9) by construction: equality in n >= 8 + d_7 + 1 + dh_7.

### 9a. Why 28 is possible
Z has eight elements and only the products (7,7) matter, as for 29 stages, so the nonlinear part costs three equations. Two changes make the linear part solvable:
1. *Another opening.* The order of the stages is changed: stage 8 has weight 0, the live stages x, y are 9 and 10, and the stage with functional zeta comes after both. Then zeta may have any coefficient al, and its node is w, so there is no Jordan block and no coupling of w with x, y. The price is a fixed ratio y/x, an algebraic number.
2. *The right end with dh_7 = 9* (type I alpha of the order-14 check) has four essential parameters with 13 stages and six with 14 (c, D, two nodes, and two for stage 14'). At order 14 the polynomial K costs three of them; at order 15 there is no such condition.
Count [C]: left 6 (x, w, al, w3, w4, a4) + right 6 - 12 pairings = 0.

### 9b. Left half (14 stages) [P, X]
Z = {2,...,8,11}, W = {1,9,10,12,13,14}. Numbers of the opening, in units of d = c_4 = c_5: xi = x/d is a zero of the polynomial of degree 14 in `identities28.py`,
 9216x^14 - 161280x^13 + 1316160x^12 - 6634368x^11 + 23060256x^10 - 58423320x^9 + 111164817x^8 - 161240040x^7 + 179000760x^6 - 151248000x^5 + 95712800x^4 - 44001000x^3 + 13914000x^2 - 2720000x + 250000,
with the real zeros 1.3100710... (used) and 1.0253812...; k/d = xi(xi-1)(4xi-5)/(6xi^2-15xi+10) = 0.1509422..., y/d = 0.2548025....
q = t(t-d), u4 = (t-k)qq'. Stages 1..7 as in the order-14 check, Section 3 (c_3 = d/2, c_6 = c_7 = k, nu_7 = delta_k - a delta_d, tau = a e_5): afterwards B_4 = <u4>, since nu_7(q^2) = k^2(k-d)^2 != 0 and nu_7(u4) = 0.

| stage | order | node | functional | why Lemma A applies | afterwards |
|---|---|---|---|---|---|
| 8 | 5 | x | I_x | I_x(Ju4) = 0 is the formula for k/d [X]; I_x((t-x)f) = -I_x(Jf) | Ju4(x) != 0: B_4 = 0; B_5 = ker(nu_7, I_x) |
| 9 | 6 | x | delta_x | delta_x J = I_x; tau = 0 | B_5 = {(QP)': P in P_2, nu_7((QP)') = 0}, Q = t^2(t-x)^2 |
| 10 | 6 | y | delta_y | P -> nu_7((QP)') is a multiple of P -> P(y): this is the polynomial of degree 14 (lam_1/lam_0 = y, lam_0 lam_2 = lam_1^2) [X]. So QP vanishes at y; tau = 0 | B_5 = <F5'>, F5 = Q(t-y)^2 |
| 11 | 6 | **w** | zeta = I_w - al I_x - be I_y | be is defined by zeta(F5) = 0; zeta((t-w)F5') = -zeta(F5) = 0 | zeta(F5') = F5(w) != 0: B_5 = 0 |
| 12 | 7 | w | delta_w - al delta_x - be delta_y | as stage 12 in Section 3; tau is supported on 9, 10, so the equal node at stage 11 does no harm | dim B_6 = 2 |
| 13, 14 | 7 | w3, w4 | as stages 13, 14 in Section 3 (a3, b3 determined; a4 free, b4 determined) | | B_6 = 0, dim U_7 = 4 |

*Spaces:* as in Section 3. The rows of order >= 7 are e_1, r_12, r_13, r_14 (0 on Z): F_7 = K^Z + <t_1,t_2> (if dim F_7 = 10). The rows of order >= 6 are e_1, e_9, e_10, r_11, ..., r_14: F_6 = {v in K^Z: r_11 v = 0} (if dim F_6 = 7).
F_2 = <e_2> (order-14 check, Section 3; row 8 is built from rows of order >= 4, which are 0 at stage 2). The rows of order >= 3 leave dimension 2 on the stages 1..5, so F_3 = <e_2,n>, n = Ae_2.
*Opening equation* r_11 n^2 = 0: replace stage 5 by (1-thL) stage 5 + thL stage 4. Since n_5 = 0 before, r_11 n^2 becomes (old value) - thL (r_11)_5 n_4^2. So thL is given by a formula, and this equation is not part of the system.

### 9c. Right half and join [P]
Type I alpha as in the order-14 check, Section 2, **without K**: e = -12(D+1), v0, om = Jv0, g = 12D(D+1)/c^2, nodes 0, r2 c, r3 c, c, c, (x6,x7), (x8,x9), (x10,x11) with (c-x)(c-x')+Dxx' = 0, nu_11 = f'''(c)+Df'''(0)+gf'(0). After stage 11': B_6 = <om, v0, s v0>.
Let ga in V_7 be the weight of nu_11, and H a complement of ga in U_7 (dimension 3).
**Nine linear equations (`tab28.lin9`)** for x, w, al, w3, w4, a4, c, D, X: the functionals of the left stages 12, 13, 14 kill ga (so ga is in U_7); B(J om, h) = 0 and B((s-X)om, h) = 0 for h in a basis of H.
*Then:* let N be the kernel of h -> B(om,h) in H (dimension 2 if B(om,.) != 0 on H). Elements of N kill om, J om, s om. Put A_i(h) = B(s^i v0, h), [ij] = A_i ^ A_j on N. The equation om'^2 [01] - om' [02] + [12] = 0 has two roots; **they must be real and different.** For each root there is h in N with A_1(h) = om' A_0(h), A_2(h) = om' A_1(h). Since J v0 = om and J(s v0) = s om - J om, the functional B(.,h) kills J B_6 and (s-om')B_6 for B_6 = <om, v0, s v0>: stages 12', 13' with the nodes om'.
If the two functionals are independent on <v0, s v0>, then B_6 = <om>. Stage 14', node X: B(.,h) with h in H, B(om,h) != 0; it kills J om and (s-X)om. Then B_6 = 0. So the functionals of order 7 at the stages 11'..14' are {B(.,g): g in U_7}, and Lemma B (14 + 14 stages, length 14) applies.
Span, the structure of the joined tableau and the lemma for all trees: Sections 5 and 6, with W = {1,9,10,12,13,14} (six moments), r_11 in place of r_10, and dim F_6 = 7 for the right half.
**Nonlinear equations: S_11 = S_12 = S_22 = 0** in the six hidden parameters r2, r3, x6, x8, x10, th of the right half, which do not enter the linear equations.

### 9d. The system for a certificate
**Unknowns and equations (12 + formulas).** 
- xi: the polynomial of degree 14 (9b). k = d k(xi), y = d lam_1/lam_0, d = x/xi.
- (x, w, al, w3, w4, a4, c, D, X): the nine equations of 9c. be, a3, b3, b4 are formulas (9b).
- Nodes of 12', 13': the two roots of the quadratic equation (square root of a positive number, or two more unknowns).
- (r2, x8/c, x10/c): S_11 = S_12 = S_22 = 0, with r3, x6/c, th fixed. `nl28.Lin.terms` gives the summands without a tableau.
- thL: formula (9b). c_2 = d/3 fixed; c_2 does not enter any equation.
The nine equations, S = 0 and xi are triangular (each block uses only the previous ones), so each block can be certified by itself.

**Values** (25 digits: `logs/s28_values.log`; 115 digits: header of the method file)

| | | | |
|---|---|---|---|
| xi 1.31007100004995390632 | x 0.93147385459720320586 | w 0.64984858295855604698 | al 0.42374274722916045859 |
| w3 0.05273770821985623442 | w4 0.38520727573776430936 | a4 -0.08114912157538879672 | c 0.23161939207909503603 |
| D -0.00860766941447722957 | X -0.32655996407943285005 | r2 -0.02289985732013936557 | r3 1.21591660107380805655 |
| x6/c 0.18950462003514836895 | x8/c 0.75645805254411393725 | x10/c 0.79323323376338542302 | th 0.51073902097243828457 |
| be 71.7286975957087503306 | a3 0.00717903402783940555 | b3 0.68368074274364706414 | b4 -14.9024042321507534085 |
| thL -1.04425976096693629445 | node 12' 0.20802125384998266527 | node 13' 0.00320502756073694676 | k/d 0.15094223699285061754, y/d 0.25480252651457023483 |

**Numbers that must not be 0**
- *Nodes.* All differences of nodes except the pairs (4,5), (6,7), (8,9), (11,12), (4',5') = (24,25); in particular between the halves. Smallest: 4.7e-4 (stages 22 and 24).
- *Lemma A:* the last entry zeta of each row. Left: 1 at the stages 9, 10, 12, 13, 14 by the formulas for tau; right: the smallest are 2e-12 and 1.6e-10 at 13', 12' **in the normalization of the program** (they scale with h in N, which is arbitrary).
- *Left:* d, k, k-d (nu_7(q^2)), 6xi^2-15xi+10, Ju4(x), lam_0, F5'' (y) = 2Q(y) (so that delta_y reduces B_5 to <F5'>: the other element (Q(t-y)p)' has the value Q(y)p(y)), F5(w), JF5(y), the 2 x 2 determinant for (a3,b3), delta_w3 on B_6, Jf6(y), f6(w4), (r_11)_5, n_4, 1-thL, c_2.
- *Right:* as in the order-14 check, Section 2 (c, D, D+1, divisors of the classical opening, of nu_6 and of the partners, nu_7 and nu_8 on B_4); nu_9, nu_10, nu_11 independent on V_6; the h -> B(om,h) not 0 on H; [01], the discriminant; nu_12', nu_13' independent on <v0, s v0>; 1-th.
- *Join:* all eta_i. They are the weights b_15..b_28; the smallest is eta at stage 15 = 14': 9.55e-6.
- *Minors:* dim F_6 = 7 and dim F_7 = 10 for the 14 left stages; dim F_6 = 7 for the 14 right stages; the functionals of e_1', 9'..14' independent on P_6; those of e_1, 12, 13, 14 independent on P_7.

### 9e. How it was found
Elimination [P]: the weights J om and (s-X)om must be combinations of the values at the five live nodes, so Pi = (t-x)(t-y)(t-w)(t-w3)(t-w4) satisfies four linear equations for given (c, D, X). One free coefficient is fixed by y/x. **Three equations in (c, D, X) remain** (`s28.py`), for each real root and each order of the nodes: random points, then Newton's method.
Many zeros are useless: (i) the row without w4 is the functional of stage 12; (ii) eta = 0 at stage 14'; (iii) X = 1-w4 (common node); (iv) X = a node of 12', 13'. (i) is divided out. Dividing also by the quantities for (ii) and (iii) gave no usable zero in two tests of about 50 s, so this was removed again; (ii) and (iv) are filtered afterwards. About 30 different zeros from one run of 50 s; only one passed all filters (c = 0.2316, D = -0.0086, X = -0.3266); longer runs: 9g. `lin28.py` refines them.
For this linear solution `nl28.py` (random hidden parameters, ranked by the length of the Gauss-Newton step) gave two zeros on one core, after 59 s and 86 s: one with weights up to 2e12 (not used, not refined) and the stored one. A first run of 50 s found none.

### 9f. 27 stages [C]
The lower bound 27 forces d_7 = dh_7 = 9 (h = 0), or the case h != 0, which was not examined. With right and left ends of the type of 9c the linear equations are overdetermined by two: 6 + 4 - 12 (cut 14 | 13). Other types of ends were not counted separately.
For all trees there is a further obstacle: F_6 = 0 on W needs more than d_7 = 9. If F_7 = K^Z + <t> with one row r of order 6 on Z, three live nodes w0, w1, w2 give two relations e_{w_j} - t_j e_{w_0}; eliminating r, the values at w0, w1, w2 and the derivatives at w0, w1 would be linearly dependent on t^2P_5, which contradicts Hermite interpolation [P, short]. So a live defect of degree 6 is needed, with at least about eight nonlinear equations instead of three.
So 27 stages look unlikely by counting. **No search and no computation modulo primes was made for 27.** The minimum at order 15 is 27 or 28 once the 28-stage method is certified.
Structures for 28 that fail by counting: the opening of Section 3 (-1); types T2 and R of `../order14_nonlinear` (-2 and 0 for the linear part, with eight or more nonlinear equations). [C]

### 9g. For a successor
*Smaller coefficients at 28 stages.* Three runs of 600 s of `s28.py` (without the filter for (iii)) gave 168 different zeros; 162 were refined with real nodes 12', 13'; **8 are usable** (`logs/s28_linear_usable.jsonl`, `.log`; line 2 is the one used here). S = 0 was tried only for that one. Two pairs of them differ by exchanging stage 14 with stage 14' (w4 and 1-X).
Free for optimization: three of the six hidden parameters, c_2, mixings of stages with equal nodes. Other right ends (I beta, II alpha, II beta, D0) were not tried.
*27 stages:* I see no concrete way (9f).
*Order 16 (stated by D. K. Zhang: 34; lower bound 29)* [C, not started]. Keep the left opening of 9b: F_6 = 0 on W, F_7 = K^Z + <t_1,t_2>. If F_8 on W is spanned by t_i, c t_i, then d_8 = 12, and with h = 0 only the products (7,7) and (7,8) remain (degrees <= 15): **six equations sum b t_i t_j = sum b c t_i t_j = 0**, exactly as for order 14 with type T2, against six hidden parameters of a right end of type I alpha.
Dimensions: n >= 9 + d_8 + dh_7 = 9 + 12 + 9 = 30, and n >= 9 + d_7 + dh_8 = 9 + 10 + 11 = 30. So **30 stages is the smallest number for this structure**, if a right end with dh_7 = 9, dh_8 = 11 and enough parameters exists; a polynomial of degree 8 as K at order 14 must be in U_8 at both ends. The linear count for 30 was not made.
31 to 33 stages give spare dimensions and would still improve on 34: count them in the same way (stage of order j with node x: dim U_j - 2 dim U_{j-1} parameters before adding it, plus corrections where JU + (t-x)U is smaller than expected, as for I alpha).

## 10. Files

`core.py` (functionals, join equations; float, mpf or residues modulo a prime), `tab29.py` (Lemma A, join, tableau), `lin29.py`, `nl29.py` (search), `mpref.py`, `finish29.py` (refinement, tableau), `identities29.py`, `structure.py`, `check_trees.py`, `launch.sh` (detached jobs).
28 stages: `s28.py` (three reduced equations), `lin28.py` (refinement of the zeros), `tab28.py` (functionals, halves), `nl28.py` (S = 0), `finish28.py` (tableau), `identities28.py`; `logs/s28_linear_first.jsonl`, `logs/s28_zeros_first.txt` (input of `finish28.py`). `logs/zero_first.txt`: input of `finish29.py`. `tmp/`: scratch, not to be committed.

    python3 nl29.py 102 60                                   (the search that found the method)
    python3 finish29.py FILE_WITH_NL_LINE LINE OUT 110       (30 s)
    python3 ../../checks/order13_nonlinear/supervisor_alltrees.py methods/s29_p15_first.txt (removed 2026-12-12; see realization/cleanup/METHODS.md) 29 15
    python3 s28.py 2 50 > ZFILE;  python3 lin28.py OUT.jsonl ZFILE                             (linear solutions; needs numba)
    python3 nl28.py logs/s28_linear_first.jsonl 0 5 100                                        (S = 0)
    python3 finish28.py logs/s28_linear_first.jsonl 0 logs/s28_zeros_first.txt 1 OUT 115      (10 s)
    python3 ../../checks/order13_nonlinear/supervisor_alltrees.py ../../../search/solutions/s28_p15_realization_first.txt 28 15
    python3 structure.py methods/s29_p15_first.txt (removed 2026-12-12; see realization/cleanup/METHODS.md) 29 7;  python3 identities29.py
