# Order 16, explicit, all rooted trees: 32 stages, and what is known about 31

Date: 2026-12-08. Work in progress.
**Result [N].** *`methods/s32_p16_first.txt` (32 stages, 110 digits, max |a_ij| = 4329, max |b_i| = 4707) satisfies all 376,464 order conditions of orders 1 to 16:* `supervisor_alltrees.py FILE 32 16` gives relative errors <= 6.0e-103 (235,381 trees at order 16), and order 17 fails with 4.8e-7 in the first 3000 trees (`logs/alltrees_s32_first.log`).
 Not checked by anyone else, not peer reviewed, not formalized.
The file is not certified: that an exact method exists nearby is not proved (Section 6).

Labels: [P] proved here; [X] exact; [M] modulo a prime; [N] numerical; [Q] quoted; [C] heuristic count.
Known before: 34 stages (stated by D. K. Zhang [Q]); lower bound 29 [Q, `../../growth/PROOF.md`].

## 1. Notation

As in `../order15/NOTES.md`, Sections 2 and 9, and `../../checks/order14_nonlinear/CHECK.md`: F_k (defects: columns of words of length <= k with polynomial 0), d_k = dim F_k, dh_k the same at the reflected end, U_j(m) = polynomials in V_j = tP_(j-1) killed by all rows of order >= j on the first m stages, u_j = dim U_j, Uh_j the same at the reflected end, J = integral from 0, B(g,f) = int_0^1 g(1-t)f(t)dt, delta_x f = f(x), I_x f = int_0^x f, K^Z = columns supported on the set Z of stages with weight 0. Primes: reflected stages. K: the polynomial of V_8 with B(V_7,K) = 0.
*Orders (a,b) of a stage:* a = its order in the left system, b = its order in the reflected system.

## 2. Counts [C]

**This table was written before the computations. Corrections (Section 7):** the left part (9,1) has 2, 3... parameters as given only for openings of type I; with the opening of Section 3 it has 4, 4, 5, 7 for al = 1, 2, 3, 4. The rows with 31 stages and right end I alpha are changed by a relation found later.

**One stage.** A stage of order j with node x has a functional on V_j, modulo the functionals already there, that kills JU_(j-1) and (t-x)U_(j-1). Because tJ - Jt = J^2, there are u_(j-2) relations between these conditions. So it has **u_j - 2u_(j-1) + u_(j-2) parameters** (before it is added; one less if it must also kill K). This formula reproduces all counts in `../order15/NOTES.md` and the count 0 of the linear part at order 14 with 25 stages.

**Middle part at order 16.** Let a left part have 1 + d_7 + al stages (al stages of order 7) and the right part 1 + dh_7 + ga. In between there are be stages of orders (8,8). Then al + be = 7, ga + be = 7, so
 n = d_7 + dh_7 + 16 - be, d_8 = d_7 + al, dh_8 = dh_7 + ga.
With L = U_7 of the left part and R = Uh_7 of the right part (both of dimension be), let j, m be the matrices of J and t from L to the dual of R, relative to the pairing B. *The be stages exist if j is nilpotent and j, m are triangular in a common flag:* be(be+1)/2 equations, minus the relations that come from U_6 != 0 at the two ends (l0 = dim U_6 at the left: 1 for l0 = 1; at the right: 1 for r0 = 1, 3 for r0 = 2).

**Trees.** Let F_6 be in K^Z and F_7 = K^Z + <t_1..t_tau>. Then products of defects with at most 15 vertices matter only for degrees (7,7) and (7,8): sum b t_i y = 0 for all y in F_8.

**Left parts.** (|Z|, tau): (8,2) = the opening of the 28-stage method of order 15, parameters x, w, al | w3 | w4, a4 | w5, a5, b5 for al = 1, 2, 3, 4. (9,1): stages 1..10 of type I alpha, then delta_x with (Jv0)(x) = 0, then delta_w - t_w delta_x: 2, 2, 3, 5 parameters. (10,0): 2 for al = 3 and 3 for al = 4.
**Right parts.** dh_7 = 9, type I alpha: visible parameters c, D | w' | w'' | X, kappa for ga = 1, 2, 3, 4; six hidden ones (r2, r3, x6, x8, x10, th), which enter only the tree equations.

| n | left (Z,tau), al | right (dh_6,dh_7), ga | be | visible | join equations | linear surplus | tree equations / hidden | total |
|---|---|---|---|---|---|---|---|---|
| 30 | (8,2), 2 | (7,9), 2 | 5 | 4+3 | 15-4 | -4 | 6 / 6 | -4 |
| 31 | (8,2), 3 | (7,9), 3 | 4 | 6+4 | 10-1 | **+1** | 8 / 6 | **-1** |
| 31 | (9,1), 3 | (7,9), 3 | 4 | 3+4 | 10-1 | -2 | 4 / 6 | 0, but linear part -2 |
| 31 | (10,0), 3 | (7,9), 3 | 4 | 2+4 | 10-1 | -3 | 0 / 6 | linear part -3 |
| 31 | (8,2), 2 | (7,10), 2 | 5 | 4+8 | 15-2 | -1 | 6 / 6 | -1 |
| 31 | (8,2), 2 | (8,10), 2 | 5 | 4+6 (at most) | 15-4 | -1 | 6 / 9 | +2, but linear part -1 |
| **32** | (8,2), 4 | (7,9), 4 | 3 | 9+6 | 6 | **+9** | 10 / 6 | **+5** |
| 32 | (9,1), 4 | (7,9), 4 | 3 | 5+6 | 6 | +5 | 5 / 6 | +6 |
| 32 | (10,0), 4 | (7,9), 4 | 3 | 3+6 | 6 | +3 | 0 / 6 | linear part +3 |

So 32 stages is the smallest number with a favorable count among these structures.

## 3. The left part of the 32-stage method: type (9,1), a new opening

Z = {2,...,8,10,11}, live stages 1, 9, 12, 13, 14, 15. Unit d = c_4 = c_5. **Parameters xi = x/d, z1, W1, then w3, then w4, t4, and the scale d.** All formulas are rational (`o91.jl`, `opening` and `left91`).
k = xi(xi-1)(4xi-5)/(6xi^2-15xi+10), a = k^3(6k^2-15k+10), nu_7 = delta_k - a delta_1, Q = t^2(t-xi)^2. Pi = {P in P_2: nu_7((QP)') = 0}, dimension 2.
P_c in Pi with J(QP_c)(xi) = 0; H0 = J(QP_c) = Q Cu, Cu = t(t-xi)(e1 t+e0). P_b in Pi with leading coefficient -e1 and Cu + (t-z1)P_b =: Ph in Pi. Psi = Q Ph.

| stage | order | node (unit d) | functional |
|---|---|---|---|
| 1..7 | | 0, c_2, 1/2, 1, 1, k, k | as in `../order15/NOTES.md`, 9b |
| 8 | 5 | xi | I_xi |
| 9 (live) | 6 | xi | delta_xi |
| 10 | 6 | z1 | zeta1: kills Jg and (t-z1)g for g = (QP)', P in <P_b, Ph> |
| 11 | 6 | W1 | zeta2: kills Psi, ((t-W1)Psi)', (H0+ka Psi)', with ka = -H0(W1)/Psi(W1) |
| 12, 13, 14 (live) | 7 | W1, W2, W3 | delta_W - t_W delta_xi |
| 15 (live) | 7 | W4 | delta_W4 - t4 delta_xi, W4 and t4 free |

W2: Cu + ka Ph + be (t-W1)Ph = const (t-W1)^2(t-W2), which determines be and W2. t_W = F*(W)/F*(xi) at W1, W2, W3, with F* = E2 + om E1, E2 = J Psi - (t-W1)Psi, E1 = Q(t-W1)^2(t-W2), om from F*'(W2) = 0.
*Derivation [P, short]:* with F = Jf, JU_6(11) = <J Psi, (t-W1)Psi, H0+ka Psi>. Stage 12 requires F(W1) = t F(xi) on this space, stage 13 the same at W2 on the subspace F'(W1) = 0, stage 14 at W3 on the line F'(W1) = F'(W2) = 0. Only J Psi is not 0 at xi.
*Test [N]:* for three random rational parameter sets every application of Lemma A is consistent to 1e-88, and the rows of order 7 are 0 on Z (`half91.jl`, `tmp/t5.jl`).

So F_7 = K^Z + <t>, with t = 1 at stage 9, t_W at the other live stages; F_6 = {v in K^Z: zeta1 v = zeta2 v = 0}, if the dimensions 10 and 7 are certified. U_7(15) = {f in V_7: f(w_i) = t_i f(x), i = 1..4} =: L, dimension 3.
*(3,3) products:* n = Ae_2. zeta1 n^2 = zeta2 n^2 = 0 are **two linear equations for the mixings** th4 (stages 4, 5) and th6 (stages 6, 7): zeta n^2 = (value without mixing) - th4 zeta_5 n_4^2 - th6 zeta_7 (n_6-n_7)^2 [P]. They do not enter the other equations.

## 4. Right part and join (32 stages)

Right part: type I alpha, stages 1'..11' as in the order-14 check, Section 2, without K. v0 = s+e(s^3/6-s^4/6+s^5/20), e = -12(D+1), om = Jv0 (unit c). 12', 13' of order 7 with free nodes w', w'' (functional: 0 on om, J om, s om; 1, w, w^2 on v0, s v0, s^2 v0), 14' of order 7 with node X (functional: 1, 0, X on om, J om, s om; 0, 0, -ka on v0, s v0, s^2 v0); all modulo nu_11.
**Uh_7(14') = R = <J om, (s-X)om, (s-w')(s-w'')v0 + ka om>** [P].
Join: P0 = B(R,L), j = P0^-1 B(JR,L), m = P0^-1 B(R,tL), 3 x 3 matrices. **Six equations** (`t91.jl`, `eq32`): tr j = tr j^2 = tr j^3 = 0, tr j^2 m = tr jm = 0, and (j^2 m j)_ik = 0 for one entry (i,k) with (j^2)_ik != 0. Then j is nilpotent of rank 2 and m is triangular in its flag.
Stages 15', 16', 17' of order 8: functionals B(.,h) with h = j^2 e_k, j e_k, e_k in L, nodes 1-mu, mu = diagonal entries of m. No further real root is needed. Join by Lemma B with 15 + 17 stages and words of length <= 15: U_j = 0 for j <= 6, Uh_7 = 0, and Uh_8 is the annihilator of L.

## 5. Tree equations (32 stages)

**Lemma [P].** *Let the conditions for all words of length <= 15 hold, bA = b(1-C), b = 0 on Z, F_2 = <e_2>, F_3 = <e_2,n>, F_6 in K^Z, F_7 = K^Z + <t>, n^2 in F_6, and sum b t y = 0 for all y in F_8. Then all conditions of orders 1 to 16 hold.*
Proof as in `../order15/NOTES.md`, Section 6, with H_k = F_k for k <= 13, H_14 = F_14+<t^2>, H_15 = F_15+<t^2, ct^2, At^2>+tF_8. bAt^2 = b(1-c)t^2 = 0, since t and ct are in F_8. Products of defects of degrees i >= j >= 1: j = 1 is 0; j = 2 is a multiple of e_2; (3,3) is in <e_2,n^2>; 3 <= j <= 6 with i+j >= 7 is in K^Z, which is in F_7; (7,7) and (8,7) are in K^Z+tF_8; nothing else has i+j <= 15. QED
F_8 on the live stages has dimension d_8 - 9 = 5: **five equations** (`trees91`; y = t, ct, and three unit vectors at live stages, continued to the right part by -rho). They are computed without a tableau.

**System: 19 unknowns, 11 equations.** Visible: x, xi, z1, W1, w3, w4, t4 | c, D, w', w'', X, ka. Hidden: r2, r3, x6, x8, x10, th. Family near the method: 8 parameters, and c_2 [C; the Jacobian has rank 11, N].
In the stored method the 11 unknowns x, xi, W1, w3, c, D, X, ka, r3, x6, x8 were refined, and z1, w4, t4, w', w'', r2, x10, th kept. Row-scaled Jacobian: singular values 4.2 to 1.4e-5. Values with 110 digits: header of the method file.

**How it was found.** `nl91.jl 32 SEED 160 OUT`: random starts with Levenberg-Marquardt for the six equations (9751 starts in 40 s, 20 solutions with node differences > 4e-3), then random hidden parameters, ranked by the length of the Newton step for the 11 equations, then Newton's method with projection on the six equations. Three runs on three cores gave 23 candidates; only the stored one was refined. Candidates with very small eta are probably false (the scale of the equations contains 1/eta).
Not needed, but it worked: type (8,2) with 32 stages also has many solutions of the linear part (`lin32.jl`, `o16.jl`, `build32.jl`). One of them was built with random hidden parameters: 200 random words of each of the lengths 5, 10, 14, 15 hold to 1e-109 [N]. Its ten tree equations were not solved (about 11,700 Newton runs).

## 6. For an existence proof of the 32-stage method

Krawczyk's test for the 11 equations above, in ball arithmetic. Numbers that must not be 0: the divisors in Section 3 (6xi^2-15xi+10, la_0 la_2 - la_1^2, e1, Ph(W1), J Psi(xi), E1'(W2), leading coefficient for W2), zeta of Lemma A at every stage, all differences of nodes except the equal pairs (4,5), (6,7), (8,9), (11,12), (28,29), det P0, (j^2)_ik, eta_i, 1-th, the determinant for (th4,th6). Minors: dim F_6 = 7, dim F_7 = 10, dim F_8 = 14 on the left half, and the rank conditions of the right half.
To write out: the consistency of stages 10 to 14 as identities in (xi,z1,W1), and that sigma = 0 at earlier stages with the same node, for the pairs (8,9) and (11,12). Measured dimensions F_2..F_8 of the method: 1, 2, 3, 5, 7, 10, 14 [N].
