# Check of `one_more/pattern/NOTES.md`: order 13 with 22 stages, order 14 with 25 stages

Date: 2026-12-08. Labels: [P] proved here; [I] certified by interval arithmetic (own code); [X] computed exactly; [N] numerical; [Q] quoted.
Not peer reviewed, not formalized. "Order p for linear problems" means the caterpillar conditions b w(A,C)1 = <w(J,t)1>, |w| <= p-1, c = A1.

## Verdict

- **Theorem J is correct.** Its spanning condition is not needed (Theorem 1 below). "No common node" is needed for the argument in (b), so Result 1 of the notes ("if and only if") must mention it.
- **Theorem A [P]+[I].** *There is an explicit Runge-Kutta method with real coefficients, 22 stages, eta = 1 and c = A1 that has order 13 for all linear problems y' = M(t)y.* It lies within 1.2e-51 (every coefficient) of `one_more/pattern/methods/cat13_s22.txt`. With the lower bound 22 [Q: `writeup/proof/short_proofs.tex`, Section "A stronger bound from order 12 on"; not rechecked here], the minimum is exactly 22.
- **Theorem B [P]+[I].** *The same for order 14 with 25 stages.* The method lies within 1.1e-43 of `cat14_s25.txt` (largest coefficient 1.8e10). In the notes this was only numerical. With the lower bound 24 [Q], the minimum is 24 or 25.
- Both gaps named in the notes for order 13 (spanning condition, eta = 1) are closed.
- Nothing here concerns nonlinear problems: both methods have classical order 6 only; 3 of the 48 trees of order 7 fail [N, own code].

Notation: words in X, Y; X acts as A or J (integral from 0), Y as C or t. W_j: combinations of words of length <= j. w^: column polynomial, u~: row polynomial. <f>: integral over [0,1]. P_j: polynomials of degree <= j. B(f,g) = <f(1-t)g(t)>, a symmetric form.
For a left system (A1,C1,z1): phi(w) = w(A1,C1)z1, N_j = {w in W_j: phi(w) = 0}, U_j = {w^: w in N_j}. For a right system (A2,C2,b2): psi(u) = b2 u(A2,C2), Nh_l and Uh_l in the same way with u~.

## 1. The splitting theorem

**Theorem 1 [P].** *Let A1 z1 = C1 z1, z1 != 0, let the two systems have no common node, and <Uh_l,U_j> = 0 for j+l <= p-1. Then there are A21, z2, b1 such that A = [[A1,0],[A21,A2]], C = diag(C1,C2), eta = (z1,z2), b = (b1,b2) is a generalized tableau of order p.*

*Proof.* Let beta(u,v) = <u~ v^>, defined on T = sum of W_l x W_j (tensor products), l+j <= p-1.
(i) *Splitting.* A flag and one subspace have a common adapted basis. So there are a basis e_a of W_{p-1} adapted to the W_l and to the kernel Nh of psi, and a basis f_b adapted to the W_j and to the kernel N of phi. T has the basis e_a x f_b, deg e_a + deg f_b <= p-1.
The products with f_b in N span T1 = sum W_l x N_j, those with e_a in Nh span T2 = sum Nh_l x W_j, and those with both span sum Nh_l x N_j, where beta = 0. So beta = beta1 + beta2, beta1 = 0 on T1, beta2 = 0 on T2.
(ii) *The matrices R_L.* For L = X, Y and total degree <= p-2 put D_L(u,v) = beta2(u,Lv) - beta2(uL,v) = beta1(uL,v) - beta1(u,Lv); the two forms agree because beta(uL,v) = beta(u,Lv). Nh is closed under right and N under left multiplication by letters. So D_L = 0 if u is in Nh (first form) or v is in N (second form).
In adapted bases of W_{p-2} the vectors psi(e_a), e_a not in Nh, are independent, and so are the phi(f_b), f_b not in N. Hence there is R_L with psi(u) R_L phi(v) = D_L(u,v) in total degree <= p-2 (prescribe it where the degree is <= p-2, anything elsewhere).
Choose b1, z2 with beta1(1,w) = b1 phi(w), beta2(w,1) = psi(w) z2 for |w| <= p-1.
(iii) *Order conditions.* For a word w the sum of D_L(u,v) over w = uLv telescopes to beta2(1,w) - beta2(w,1). So <w^> = b1 phi(w) + psi(w) z2 + sum psi(u) R_L phi(v), which is b w eta for the block matrices with lower left blocks R_X, R_Y.
(iv) *A eta = C eta.* Let e = R_X z1 + A2 z2 - R_Y z1 - C2 z2. For |u| <= p-2, psi(u)e = beta2(u,X-Y) = beta(u,X-Y) - beta1(u,X-Y) = 0, because J1 = t and X-Y is in N_1. If the rows psi(u), |u| <= p-2, span, then e = 0: this is the only use of the spanning condition in the notes.
Without it, choose a row q with q z1 = 1 and replace R_X by R_X - e q. No psi(u) R_X, |u| <= p-2, changes, so (iii) stays true, and now e = 0.
(v) *Diagonal C.* Solve C2 M - M C1 = R_Y (no common node) and conjugate by [[1,0],[M,1]]. This changes only A21, z2, b1. QED

Part (a) of Theorem J: rederived, correct [P] (the column vanishes on the first part, the row on the second).

## 2. One more stage

**Lemma 2 [P].** *Let (A,C,z) be a left system, j >= 1, nu a functional on P_j that vanishes on JU_{j-1} + (t-x)U_{j-1}, and x different from all nodes. Then there are rows sigma, g with sigma phi(v) = nu((t-x)v^), g phi(v) = nu(Jv^) for |v| <= j-1. With tau = sigma(x-C)^{-1}, a = g + tau A, zeta = nu(1) + tau z, the new stage (row a, node x, entry zeta) gives a left system whose new entry of w z is nu(w^) + tau phi(w) for |w| <= j. So for i <= j the new U_i is contained in {f in U_i: nu(f) = 0}; for i > j it is contained in the old U_i.*

*Proof.* sigma, g exist because the right sides vanish for v in N_{j-1}. Let S(w) = nu(w^) + tau phi(w). Then S(1) = zeta, S(Yv) - xS(v) = nu((t-x)v^) - tau(x-C)phi(v) = 0, S(Xv) = nu(Jv^) + tau A phi(v) = a phi(v): induction on |w|. Also a z = S(X) = nu(t) + tau A z = nu(t) + tau C z = S(Y) = x zeta. For w in N_i the new entry is nu(w^). QED

*Remark.* If x = c_k is an old node, the lemma still holds (tau_k = 0) when sigma_k = 0 for all stages k with this node. This is used once: stage 6 (j = 4) of the right half has the node of its stage 2. There sigma_2 = 0 exactly, because (XY - YY/2) has polynomial 0 and maps to -(c_2^2/2) e_2 on the first five stages [X, `opening.py`].

**Opening [X].** Nodes 0, c_2, c/2, c, c, and the rows in `opening.py`, e.g. row 5 = c(1,0,4,1)/6. For all |w| <= 4 the fifth entry of w1 is w^(c), as an identity in c and c_2. Hence f(0) = f(c) = 0 on U_4. If w is in N_3, then Xw is in N_4, so also the integral of f over [0,c] is 0 on U_3. So U_3 is contained in the line of p3 = t(t-c)(t-c/2).

**Reflection [P].** If (A',C',z') is a left system with n stages and R reverses the order of the stages, the right system (R A'^T R, 1 - R C' R, z'^T R) has Uh_l = {f(1-t): f in U_l}.

## 3. The reduced systems (`half.py`)

Upper bounds for the spaces U_j are enough, since Theorem 1 needs only orthogonality. Write M(V,x) = JV + (t-x)V.
Stages 6, 7, 8, 9, 10, 11 have the orders 4, 5, 5, 6, 6, 6 and the nodes x6..x11. Each functional has the kernel stated on the space bounding U_j at that moment (tP_{j-1} if no stage of order >= j came before):

| stage | kernel of the functional | bounds afterwards |
|---|---|---|
| 6 | M(p3,x6) in t(t-c)P_2 | U_4: 2 dimensions |
| 7 | V7 = M(U_4,x7), dimension 4 in tP_4 | U_5: V7; U_4: one line f4 |
| 8 | V8 = span of M(f4,x8) and V7[1] + s8 V7[3] | U_5: V8, dimension 3 |
| 9 | V9 = M(V8,x9), **equation 1: dimension 5, not 6** | U_6: V9; U_5: 2 dimensions |
| 10 | V10 = M(U_5,x10), dimension 4 | U_6: V10; U_5: one line f5 |
| 11 | V11 = span of M(f5,x11) and V10[1] + s11 V10[3] | U_6: V11, dimension 3; U_5 = 0 |

Each kernel contains M(U_{j-1},x), so Lemma 2 applies; the inclusions V8 in V7, V10 in V9, V11 in V10 follow from (t-x)f = (t-x')f + (x'-x)f.

**Order 13.** Both halves have these 11 stages, the right one reflected. With U_5 = 0 the only condition left in Theorem 1 is B = 0 on V11: 6 equations. Together: 7 equations, 9 variables.

**Order 14.** A 12th stage has order 7 and kernel V12 = M(V11,x12), dimension 6 in tP_6. Then U_7 is bounded by V12 and U_6 by the plane U = V11 ∩ V12. The left part gets a 13th stage with node 1/2, order 7 and nu = B(v,.), v in U.
Equations: equation 1, det B|_U = 0, B(f,tg) = B(g,tf) and B(f,Jg) = 0 on U: 6 equations, 10 variables. They suffice [P]: always B(f,tg) + B(g,tf) = B(f,g), so B(f,(t-1/2)g) = 0 on U, and nu is admissible for Lemma 2.
Let u' span the kernel of B|_U (rank 1 is certified) and B(v,v) != 0. U + JU + (t-1/2)U has dimension 6 (certified) and lies in V12, so it is V12, and B(u',V12) = 0.
With the 13th stage, U_6 is bounded by the line of u' and U_7 by V12 ∩ ker nu. B vanishes on U x (V12 ∩ ker nu) and on V12 x u'. These are all pairs with j+l <= 13, since U_5 = Uh_5 = 0.

**[I] (`certify.py`, step 1).** Krawczyk's test succeeds, box radius 1e-100 around the center, the other variables (2 and 4) fixed at rational values: image radius 2.1e-175 for order 13, 2.8e-170 for order 14. All dimensions in the table and all numbers required to be nonzero are certified in the enclosure of the zero. The derivatives are enclosed over the box by forward differentiation.

## 4. From the zero to an ordinary tableau

**Lemma 3 [P].** *Let m satisfy 2m+1 <= p-1, let phi(W_m) and psi(W_m) be the full spaces, and no common node. Then the joined tableau of Theorem 1 is unique, and it is computed as follows.* Take u_i in W_m with psi(u_i) = e_i, so b u_i = (rho_i, e_i). Let y_i be the node of stage i of the right part.
- rho_i (C1 - y_i) phi(v) = <u_i~ (t-y_i) v^> for |v| <= m determines rho_i, and z2_i = <u_i~> - rho_i z1.
- The right part of v eta has the entries <u_i~ v^> - rho_i phi(v). The conditions for u_i X v and for v then determine A21 and b1.

**eta != 0.** Left part: all z_i != 0 [I]. Right part: at the reflected stage 2 the entry is exactly 0 [P]: on the whole half mu_2 z is a multiple of e_2, mu_2 = XY - YY/2: by induction, if this holds before a stage is added, then sigma_2 = 0 in Lemma 2, so tau_2 = 0 and the new entry of mu_2 z is 0. By reflection there is u in W_2 with u~ = 0 and psi(u) proportional to e_s, so (Lemma 3 with y_s) rho_s = 0 and z2_s = 0. All other entries are nonzero [I] (at least 8.7e-6 for order 13; 1.2e-12 for order 14, with enclosures of radius below 1e-90).
*Repair [P]:* stage s and an earlier stage q of the right part have the same node 1 - x6 exactly, and z_q != 0. Conjugation by I + E_sq commutes with C, keeps A strictly lower triangular and gives z_s = z_q. Scaling by diag(eta) gives eta = 1, and A eta = C eta becomes A1 = c. This proves Theorems A and B.

Nodes: for order 13 the pairs of stages (4,5), (18,19), (17,21) have equal nodes, for order 14 (4,5), (21,22), (20,24). All others are distinct [I].

## 5. Tests of the code

- All 8191 and 16383 conditions, evaluated with the enclosures of the final tableaux, contain 0; largest enclosure 2.9e-120 and 1.0e-88. This is not used in the proof.
- *Controls that must fail, and do:* center shifted by 1e-40, and one coefficient of B changed by 1e-40 (in both cases the Krawczyk image and the box are disjoint, so the box has no zero).
  Node x10 changed by 1e-40 after step 1 and the tableau built anyway: 4096 of 8191 conditions exclude 0 (order 13); z2_s excludes 0 (order 14). Final tableau with two entries changed by 1e-40: 8166 of 8191 and 16356 of 16383 conditions exclude 0.
- `ivl.py` (own fixed-point interval arithmetic, 900 bits): 76602 random operations compared with rational arithmetic.
- No code of the author is used. The starting values come from the stored tableaux (`start.py`). The equations here were set up from the recipe and have another parametrization than `certify13.py`.

## 6. Spot checks of the other statements

- Section 1 of the notes [N, `spot.py`]: the dimensions d_k, dh_k of the Khashin and "typeA" (9,13), the rational (8,11) and the Zhang (11,17) methods agree with the table. Not checked: Cooper-Verner, Moenius, Stepanov, and the text on which step of each nonexistence proof fails.
- d = dh = 0,1,2,3,5,7,10,13,15,17,19,20 for the 22-stage method: confirmed [N].
- Order 8 example of Section 4: <uh Ju> = 0 and y = 256/1679 confirmed [X]. The tableau `model8_s11.txt` was not tested.
- Not checked: the 24-stage searches, the parameter counts, "old nodes", orders 9 to 11 from the recipe.

## 7. What the result rests on

The hand proofs above, the correctness of `ivl.py`, `half.py`, `certify.py` and of Python's integers, and for "exactly 22" the quoted lower bound. I found no gap that remains open.

## 8. Commands (one core, under 30 s each)

    python3 opening.py
    python3 start.py ../../one_more/pattern/methods/cat13_s22.txt 13 > start13.txt      (cat14_s25.txt 14 > start14.txt)
    python3 certify.py 13 start13.txt cert13_s22.txt;  python3 certify.py 14 start14.txt cert14_s25.txt
    python3 certify.py 13 start13.txt shift            (also form, join; also 14)
    python3 compare.py cert13_s22.txt ../../one_more/pattern/methods/cat13_s22.txt;  python3 spot.py

`cert13_s22.txt`, `cert14_s25.txt`: decimals within 1e-79 of the exact methods. Logs: `certify13.log`, `certify14.log`, `control*.log`, `opening.log`, `spot.log`.
