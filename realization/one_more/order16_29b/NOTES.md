# Order 16 with 29 stages does not exist: a proof that uses both ends

Date: 2026-12-08. **Claim: no explicit Runge-Kutta method of order 16 has 29 stages, already for linear problems y' = M(t)y, over every field of characteristic 0. So the lower bound at order 16 becomes 30** (best known method: 31).
**Status: complete proof by one agent, confirmed by three separate checks: `../../checks/order16_lower_a/CHECK.md` (line by line), `../../checks/order16_lower_b/CHECK.md` (from the statements, with searches for counterexamples) and `../../../cgpt/order16-proof-check/README.md` (by ChatGPT). Not peer reviewed, not formalized.** The places marked "added after the checks" are small omissions that the checkers found and closed; the rest of the proof is the text that they read. Some notes that this file refers to are not in the repository; the proof does not need them. The proof is by hand, except for three small exact computations (`small_checks.py`, a few seconds).
It does not go through the list of single ends one by one. It uses the dimensions at *both* ends, which are forced at 29 stages, and K. The openings I, II and the states enter only in Section 3 (pivots). **Only order 16 is treated.**

Labels: [P] proved here; [X] exact over Q; [N] numerical; [M] modulo a prime; [Q] quoted.
[SP] = `writeup/proof/short_proofs.tex`; [O29] = `../order16_29/NOTES.md`; [CE] = `../../checks/order16_end/CHECK.md`.

## 0. The four items of the task

| item (end) | result | K used? |
|---|---|---|
| (1) type A, dim Q_2(v0) <= 5 (Section 1) | this end alone is impossible [P], Lemma 3 | no, apart from the pivots in Section 3 |
| (1) type A, dim Q_2(v0) = 6 | **exists as a single end without K** (stored methods of orders 21, 22 [N]). A method with 29 stages cannot have it at both ends [P], Section 7; and the other end must have it too, Section 6 | yes |
| (2) gamma, (3) dim F_4 = 4 | no separate treatment after Section 3: such an end has U_5(11) = 0 or U_5(11) != 0 like every other one [P] | yes |
| (4) T_6(13) of dimension 2 (contains type B with dim(U+JU+tU) <= 4) | impossible at both ends at once, and it forces itself at the other end [P], Section 5 | yes |

So single ends with K are **not** all excluded; this is not needed. Without K nothing can be concluded for type A.

## 1. Notation

n = 29 stages, A strictly lower triangular, C = diag(c_i), b, eta, E_k, F_k, hat-E_k, hat-F_k, situation (i) and fact (b): [SP]. d_k = dim F_k. A prime ' denotes the same object for the reflected method; stage i is the reflected stage 30-i, with node 1-c_i.
V_k: polynomials of degree <= k that vanish at 0. J: integral from 0. For k <= 8 every column of E_k has a unique polynomial ([SP], lem:sep).
*Pivot* of a space of columns: a stage where a column of the space has its first nonzero entry. Piv F_k: the set of pivots; ze_k: the last pivot of F_k.
**T_k(s)**: the columns of E_k that vanish on the stages 1..s. **U_k(s)**: their polynomials. If s >= ze_k the two spaces are isomorphic, and I identify them.
R_k(m): rows on the stages 2..m orthogonal to F_k; dim R_k(m) = m-1-#(pivots of F_k that are <= m). Rows are compared at stages >= 2. r in R_k acts on V_k by f -> r(f) := r f(C)eta. U_k(m) is the annihilator of R_k(m) in V_k. R_k(m) is *faithful* if only the row 0 acts as 0. A row *ends* at its last nonzero stage.
R_kA, R_kC are in R_(k-1), and (rA)(f) = r(Jf), (rC)(f) = r(tf). I write nu_j(r) = r(t^j)/j!. Then nu_j(rA) = nu_(j+1)(r) and nu_j(r(C-x)) = (j+1)nu_(j+1)(r)-x nu_j(r). "r acts as e_j": r(f) is a nonzero multiple of the coefficient of t^j.
(K0) [SP, fact (b)]: a row r orthogonal to F_2 with rA = 0, rC = la r is 0.
(Fa) [Q, CE, Lemma 1]: if R_(k-1)(m-1) is faithful, so is R_k(m).
(D) *C is diagonal:* if r ends at m, then r(C-c_m) ends before m, and it is 0 at every stage j with c_j = c_m.
**Z = A^2-CA+AC.** J^2-tJ+Jt = 0, so Z maps a column of E_k to a column of F_(k+2) (k <= 6), and bwZx = 0 for x in E_k and words w with |w|+2+k <= 15. For r in R_k the row rZ is in R_(k-2) and acts as 0. If rA = L and r(C-y) = m, then

    rZ = L(C-y)+(L-m)A.                                                                 (Z)

If Zx = 0, then ACx = CAx-A^2x.
Q_2(f) = <f, tf, t^2f, Jf, tJf, J^2f>.
K = tL(t), L of degree 7 orthogonal to P_6 (degree <= 6) for the weight t(1-t), L(0) = 1. K = t-35t^2+385t^3-1925t^4+5005t^5-7007t^6+5005t^7-1430t^8. Write K_j for the coefficients; none is 0 for j = 1..8. So K is not in t^2P (the polynomials divisible by t^2).
*Exchange of stages:* if a_(i+1,i) = 0, the stages i, i+1 can be exchanged. The result is again a method with 29 stages. So every statement proved for all methods with 29 stages holds for every such order of the stages.

## 2. What 29 stages force [P]

Suppose a method of order 16 with 29 stages exists. It has the minimal number of stages, so [SP] applies.

**2.1** [Q, O29, Proposition 1; checked in CE]. bA = b(1-C), so the reflection applies; c_29 = 1, Ae_29 = 0, Ce_29 = e_29; d_5, d_6, d_7, d_8 = 5, 7, 9, 11 at both ends. So dim E_5, ..., E_8 = 11, 14, 17, 20, and the same for hat-E_k. d_4 is 3 or 4. e_29 is in E_8 and its polynomial is a nonzero multiple of K. **Rows of R_8(m), m <= 28, kill K.** The same at the other end.

**2.2 Dimensions.** If X = Ann(Y) for a space Y of rows, then dim{x in X : x = 0 on 1..s} = 29-s-dim Y+dim{y in Y : y = 0 after s}, and rows of hat-F_k or hat-E_k that vanish after s correspond to columns of F'_k, E'_k that vanish on the first 29-s stages.
- E_8 = Ann(hat-F_7) (20+9 = 29). So dim T_8(s) = 20-s+#(pivots of F'_7 that are > 29-s).
- Ann(E_7) has dimension 12 and is in Ann(F_7) = hat-E_8. A row in it has a weight of degree <= 8 orthogonal to P_7, a multiple of the Legendre polynomial of degree 8, which is not 0 at 1. Its last entry is weight(1)b_29 ([SP], lem:end). (Added after the checks: rows of hat-E_8 have a unique polynomial by lem:sep for the reflected method.) So the rows of Ann(E_7) that are 0 at stage 29 are exactly hat-F_8, and dim T_7(s) = 17-s+#(pivots of F'_8 that are > 29-s) for s <= 28.
- Ann(hat-E_6): dim{vanishing on 1..s} = 15-s+dim T'_6(29-s).   Ann(hat-E_5): dim{vanishing on 1..s} = 18-s+dim T'_5(29-s).

In Section 3 I prove ze_7 <= 11 and ze_8 <= 13 at every end. Hence

    dim T_8(s) = 20-s for s <= 18,     dim T_7(s) = 17-s for s <= 16,     at both ends.       (T)

Also dim T_6(s) >= 14-s and dim T_5(s) >= 11-s, and T_k(s+1) has codimension <= 1 in T_k(s).

## 3. Second-order relations, and the pivots

**Lemma 3 [P].** *Let x in E_k, k <= 6, have the polynomial f != 0 in V_k, with Zx = ZAx = ZCx = 0. Suppose that (H) Cx = la Ax whenever tf = la Jf. Then there is no relation a(C)x+b(C)Ax+gA^2x = 0 with polynomials a = a2t^2+a1t+a0, b = b1t+b0 and a number g, not all 0.*
*Proof.* Put u = J^2f = const t^r+..., r >= 3. Then au''+bu'+gu = 0. The lowest power gives a0 = 0, and then a1 r(r-1)+b0 r = 0.
*Monomials.* If f is a multiple of t^l, then Cx = (l+1)Ax by (H), and ACx = CAx-A^2x gives CAx = (l+2)A^2x. So y = Cx satisfies Cy = (l+2)Ay. y is 0 where c_i = 0, so y = (l+2)C^+Ay, where C^+ inverts the nonzero nodes. C^+A is nilpotent, so y = 0. But its polynomial tf is not 0.
*a1 = 0.* Then b0 = 0, and the equation multiplies t^i by a2 i(i-1)+b1 i+g (in the degree i, up to the common shift). So u has at most two powers t^m, t^m' (only one if a2 = 0). One power: f is a monomial. Two powers: scale a2 = 1; then b1 = -(m+m'-1), g = mm'.
Put y = Cx-(m-1)Ax. Its polynomial is a nonzero multiple of t^(m'-1), Zy = 0, and Cy-m'Ay = C^2x-(m+m'-1)CAx+mm'A^2x = 0. This is the situation of a monomial, a contradiction as above.
*a1 != 0.* b0 = -(r-1)a1 != 0. The roots of a are 0 and z = -a1/a2 (only 0 if a2 = 0). Let s1 be the first stage with Ax != 0 and h = c_(s1). For j < s1 the relation gives a(c_j)x_j = 0. So (Ax)_(s1) = S0+Sz, the contributions of the stages with nodes 0 and z. Zx = 0 at s1 gives h(S0+Sz) = zSz.
ACx = CAx-A^2x is 0 before s1, so A^2Cx is 0 at s1, and ZCx = 0 at s1 gives hzSz = z^2Sz. Hence (h-z)Sz = 0 = hS0, so h is 0 or z. The relation at s1 is b(h)(Ax)_(s1) = 0, so h = z (b(0) != 0) and **b(z) = 0**. (If a2 = 0, h = 0 is the only possibility: contradiction.)
Multiply the relation by A. With ACx = CAx-A^2x, ACAx = CA^2x-A^3x and AC^2x = C^2Ax-2CA^2x+2A^3x we get a(C)Ax+(b-a')(C)A^2x+(2a2-b1+g)A^3x = 0. Let s2 be the first stage with A^2x != 0 (A^2x != 0, its polynomial is u).
For j < s2 with (Ax)_j != 0 this gives a(c_j) = 0, and the relation itself gives b(c_j) = 0; so c_j = z. Hence ZAx = 0 at s2 says c_(s2) = z, and the new relation says (b-a')(z) = 0. But b(z) = 0 and a'(z) = a2z != 0. QED

**3.1 The stages 2 to 9, d_4 = 3.** [Q, CE, Section 3, proved there]. Scale c_4 = c_5 = 1. Piv F_5 = {2..6}, Piv F_6 = {2..8}. r_5 acts on V_4 as f(1). R_4(6) = <r_5,r_6>, R_5(7) = <r_7>, R_5(8) = <r_7,r_8>, R_6(9) = <rho>, where r_i ends at i and rho at 9. r_7A = a r_5+b r_6.
Opening I: b = 0, a != 0, q = t^2(t-1)^2. Opening II: b != 0, c_6 = c_7 = k, k not 0 or 1, r_7(C-k) is a multiple of r_5, q = t(t-1)(t-1/2)(t-k). q spans U_4(7); the same letter denotes its column. R_4(7) is faithful, so R_5(8), R_6(9), R_7(10) are (Fa).
Stage 9 is a pivot of F_7, because R_6(8) = 0. *If q_8 != 0:* R_4(8), R_5(9), R_6(10), R_7(11) are faithful and **Piv F_7 = {2..10}**.

**3.2 gamma: q_8 = 0, d_4 = 3.** Zq is in F_6 and vanishes on 1..8, so Zq = 0. dim U_5(8) = 3, so U_5(8) = <q,tq,Jq> (q is not a monomial).
*(a) q_9 != 0.* Then dim U_5(9) = 2 and R_5(9) is faithful, so R_6(10), R_7(11) are. Suppose stage 10 is not a pivot of F_7: f in R_7(10) ends at 10, fA = al rho, f(C-c_10) = th rho. fZ = 0 (R_5(9) is faithful).
If al = 0, then th rho A = 0; th != 0 by (K0), so rho A = 0, rho(t^j) = 0 for j >= 2, rho C acts as 0 on V_5, rho C = 0 and rho = 0. So al = 1. (Z) at stage 9 gives c_9 = c_10 =: w, then th = 0 by (D). So fC = wf, fA = rho; w != 0, otherwise rho acts as 0.
So f acts on V_7 as f(w), rho on V_6 as int_0^w, up to a common factor. Suppose also stage 11 is not a pivot: g in R_7(11) ends at 11; subtract a multiple of f so that gA = al f; g(C-y) = mu f+nu rho, y = c_11. If al = 0, then g acts as a multiple of e_1, so mu w^j+nu w^(j+1)/(j+1) = 0 for j = 2..6, mu = nu = 0, g = 0.
So al = 1, and (j+1)w^j-yjw^(j-1) = mu w^j+nu w^(j+1)/(j+1) for j = 2..6. After multiplication by j+1 this has degree 2 in j, so y = w, mu = 1, nu = 0. But g(C-w) is 0 at stage 10 by (D), and f is not. So **ze_7 is 10 or 11.**
*(b) q_9 = 0 is impossible.* Q_2(q) lies in U_6(9), of dimension 5. So there is a relation of second order for the polynomial q, and it holds for the column (F_6 has no column that vanishes on 1..8). I apply Lemma 3 to x = q; (H) holds because ze_5 = 6. It remains to show ZCq = ZAq = 0. They are in F_7, with Piv F_7 = {2..9,ze_7}, and vanish on 1..10.
(*) *Remark on one contribution:* if x is 0 before stage i and Zx = 0, then ZCx is 0 also at stage i+1, because (ZCx)_(i+1) = c_i(c_i-c_(i+1))a_(i+1,i)x_i = c_i(Zx)_(i+1). So ZCx vanishes on 1..i+1; and ZAx vanishes on 1..i+1.
With i = 10, ZCq and ZAq vanish on 1..11. This settles ze_7 <= 11. Let **ze_7 >= 12**.
R_8(10) = 0, because R_7(9) = 0. ze_8 > ze_7 by [SP, fact (a)]. So Piv F_8 = {2..10,ze_7,ze_8}, and **stage 11 is not a pivot of F_8**: there is g_11 in R_8(11) ending at 11, g_11A = al f, g_11(C-c_11) = be f, where f spans R_7(10). fA = al' rho, f(C-c_10) = th rho.
R_7(10) is faithful. If al = 0, g_11 acts as a multiple of e_1 and kills K, so it acts as 0, so be = 0: contradiction to (K0). Scale al = 1. This argument (a row of R_8 with rA = 0 acts as 0) is called **(KK)**. rho kills Q_2(q).
- Opening II. By `small_checks.py` (4) [X] dim Q_2(q) <= 5 only if 18k^3-39k^2+25k-3 = 0 (irreducible). al' = 0 would make rho act as a multiple of e_1 (f acts as one, and th != 0), but q'(0) != 0. So al' = 1, and a_j = nu_j(rho) satisfies (j+1-th)a_j = xi a_(j-1), j = 2..6, xi = c_10.
 By (5) [X] this has exactly one solution (xi,th), with xi != 0, **th != -1** and all a_j != 0. nu_j(f) = a_(j-1), and g_11 gives (j+1-be)a_(j-1) = c_11a_(j-2) for j = 3..7, while (j-th)a_(j-1) = xi a_(j-2). So c_11 = xi = c_10 and be = th+1 != 0. But g_11(C-c_11) is 0 at stage 10 by (D): contradiction.
- Opening I. By (3) [X] Q_2(q) = t^2P_4, so rho acts as e_1; scale rho(t) = 1.
 *al' = 1:* nu_2(f) = 1; f(C-c_10) on t^2 and on t gives c_10 = 0, th = 2. g_11(t^3) = 3f(t^2) = 6, g_11(t^4) = 0; so g_11(C-c_11) on t^3 gives c_11 = 0, on t^2 it gives 6 = 2be. (D) at stage 10: contradiction.
 *al' = 0:* f acts as a multiple of e_1, not 0 since th != 0; scale f(t) = 1. f(C-c_10) = th rho gives c_10 != 0. g_11(t^2) = 2, g_11(t^j) = 0 for j >= 3; on t^2: c_11 = 0.
 If ze_7 >= 13, also stage 12 is not a pivot of F_8: g_12 in R_8(12) ends at 12, g_12A = al g_11 after subtracting a multiple of g_11 (g_11A = f), g_12(C-c_12) = mu g_11+nu f. al = 0: g_12 acts as 0 by (KK), so mu = nu = 0, contradiction. al = 1: g_12(t^3) = 6, g_12(t^4) = 0; on t^3: c_12 = 0; on t^2: 6 = 2mu. (D) at stage 11 (c_11 = 0): contradiction.
 So ze_7 = 12. f(q) = 0 since q is in t^2P, and f(q) = f_10q_10 as a row times a column, so q_10 = 0. By (*) with i = 11, ZCq and ZAq vanish on 1..12, so they are 0. Lemma 3 gives the contradiction. QED

**3.3 d_4 = 4** (Lemma 1 of `../order14_proof/NOTES.md`; proof redone). Piv F_4 = {2..5}, Piv F_5 = {2..6} ([SP], lem:onestep). r_6 spans R_4(6), w_j = nu_j(r_6); no two neighbors among w_1..w_4 are 0 ([SP], lem:two, Step 1 with k = 4). r_7 spans R_5(7), r_7A = al r_6, r_7(C-x) = th r_6, x = c_7.
al = 0 gives th w_j = 0 for j = 2, 3, 4, so th = 0 and r_7 = 0. So al = 1, (j+1-th)w_j = xw_(j-1) for j = 2, 3, 4 and (2-th)w_1 = x nu_1(r_7). x = 0 leaves at most one w_j != 0: contradiction. So x != 0 and w_2, w_3, w_4 != 0.
R_5(8) = <r_7,r_8>, r_8A = al r_7 after a subtraction, r_8(C-c_8) = mu r_7+nu r_6. al = 0: mu w_(j-1)+nu w_j = 0 for j = 3, 4, so mu = nu = 0 (w_j/w_(j-1) is not constant), contradiction. al = 1: for j = 2, 3, 4, after division by w_j, (j+1-mu)(j+1-th)/x-c_8(j-th)(j+1-th)/x^2 = nu. So c_8 = x, mu = 1+th, nu = 0; by (D) mu = 0, th = -1.
So r_6, r_7, r_8 act as the double integral, the integral and the value at x, and r_8C = xr_8. r_8A = r_7 and r_8C are orthogonal to F_5, and r_8 kills (6AC^5-C^6)eta, so r_8 is in R_6(8).
Stage 7 is a pivot of F_6 (R_5(6) = 0). A row g in R_6(9) ending at 9 has gA = al r_8, g(C-y) = mu r_8+nu r_7 (after subtracting a multiple of r_8); the computation in 3.2 (a) (with j = 2..5) gives y = x, g(C-x) = r_8, against (D). So Piv F_6 = {2..7,9}.
8, 9 are pivots of F_7 (a row in R_7(8) has A- and C-images in R_6(7) = 0; R_6(9) = R_6(8) = <r_8>, so a row in R_7(9) has gA = al r_8, g(C-y) = mu r_8, and the same computation excludes it). The same argument excludes a row in R_7(10). So **Piv F_7 = {2..10}**. R_4(8) is faithful (three independent functionals on V_4), so R_5(9), R_6(10), R_7(11) are. R_6(9) = <r_8>.

**Summary of 3.1 to 3.3.** At every end R_5(9), R_6(10), R_7(11) are faithful, and either ze_7 = 10, or gamma with ze_7 = 11, c_9 = c_10 = w and R_7(11) = <f>, f acting as f(w).

**3.4 ze_8 <= 13.**
*ze_7 = 11.* 2..10 are pivots of F_8 (R_7(9) = 0), 11 too (F_7 is in F_8). A row g in R_8(12) ending at 12 has gA = al f, g(C-y) = be f. al != 0 by (KK). (j+1)w-yj = be w for j = 2..7 gives y = w, be = 1, against (D) at stage 10. So **Piv F_8 = {2..12}**.
*ze_7 = 10.* Stage 11 is a pivot of F_8. So Piv F_8 = {2..11,ta}. Let R_7(11) = <psi>, a_j = nu_j(psi), j = 1..7, not all 0. **Suppose ta >= 14.** Then there are f12, f13 in R_8 ending at 12 and 13. f12A = psi (by (KK) and scaling), f12(C-xi) = th psi, xi = c_12. f13A = al f12 after a subtraction, f13(C-y) = mu f12+nu psi, y = c_13. Put a_0 = nu_1(f12). Then nu_j(f12) = a_(j-1) for j = 1..8, and (j+1-th)a_j = xi a_(j-1) for j = 1..7.
(i) *xi = 0.* Only one a_j with j >= 1 is not 0, j = i say; th = i+1; scale a_i = 1. On V_7 the rows f12, psi are independent (for i = 7 use a_0 != 0, which follows from f12(K) = 0 and K_8 != 0). al = 0: f13 acts as 0 by (KK), so mu = nu = 0, contradiction. Let al = 1: nu_(j+1)(f13) = nu_j(f12) for j >= 1, and (j+1-mu)nu_j(f12)-y nu_j(f13) = nu a_j for j = 1..7.
 i <= 5: j = i+2 gives y = 0, then j = i+1 gives mu = i+2. i = 6: j = 7 gives mu = 8, j = 2 gives ya_0 = 0; a_0 = 0 contradicts f12(K) = 0 (K_7 != 0); so y = 0. i = 7: j = 2 gives ya_0 = 0, so y = 0, and j = 1 gives mu = 2. In all cases y = 0 = c_12 and mu != 0, against (D).
(ii) *xi != 0.* Let i be the first index in 0..7 with a_i != 0. Then a_j != 0 for i <= j <= 7, and th = i+1 if i >= 1. i = 7: f12 acts as e_8, against K_8 != 0. al = 0: f13 acts as 0, mu a_(j-1)+nu a_j = 0 for j = 1..7; i <= 6, so mu = nu = 0 (for i = 0 the ratio a_j/a_(j-1) = xi/(j+1-th) is not constant). Contradiction. Let al = 1, so nu_j(f13) = a_(j-2) for j = 2..8.
 *i <= 5.* For j >= max(2,i), division of the equation for f13(C-y) by a_j gives ((j+1-mu)/xi-y(j-th)/xi^2)(j+1-th) = nu. At least three values j, degree 2: y = xi, mu = 1+th, nu = 0. (D) at stage 12 gives mu = 0, th = -1, so i = 0. Then f12 and f13 act as f -> int_0^xi f and f(xi), up to factors, so K(xi) = 0 = int_0^xi K. But gcd(K,JK) = t (`small_checks.py` (2) [X]). Contradiction.
 *i = 6.* th = 7. f13(K) = nu_1(f13)K_1+8!a_6K_8 = 0, so nu_1(f13) != 0. j = 1 gives y = 0; j = 6 gives nu = 0; j = 7 gives mu = 8. c_11 != xi by (D), since th != 0. By (Z) f12Z = psi(C-xi)-6psi A, not 0 at stage 11. It is in R_6(11) and acts as 0. So R_6(11) is not faithful, R_5(10) is not faithful by (Fa), and dim U_5(10) >= 2. So there is v != 0 in T_5(11), with polynomial v0.
 Zv is in F_7 and vanishes on 1..12: Zv = 0. At stage 13: (xi-0)a_(13,12)v_12 = 0, so Av vanishes on 1..13. f12 v = f13 Av = 0, so v_12 = 0. (Added after the checks: (H) of Lemma 3 holds for v, because Cv-la Av is in F_6 and vanishes on 1..12, and ze_6 <= 9.) So Q_2(v0) is in U_7(12), the annihilator of psi and f12 in V_7, which is V_5. So v0 satisfies a relation of second order, and the column v does too (ze_7 = 10).
 ta = 14: otherwise f14 in R_8 ends at 14, f14A = al f13, f14(C-y) = mu f13+nu f12+ka psi. On V_7 psi, f12, f13 are independent (degrees 6 and 7; 7; 1), so al = 0 is impossible by (KK). al = 1: nu_2(f14) = nu_1(f13) is the only nu_j(f14) != 0 with j >= 2. j = 2: y = 0; j = 1: mu = 2, against (D) at stage 13 (c_13 = 0). By (*) with i = 13, ZCv and ZAv vanish on 1..14, so they are 0, and Lemma 3 gives a contradiction. QED

**So (T) is proved, at both ends.**

## 4. Columns in T_5(11)

**Lemma 4 [P].** *Let v != 0 be in T_5(11), with polynomial v0. Then Zv = ZAv = ZCv = 0 and dim Q_2(v0) = 6.*
*Proof.* Zv is in F_7 and vanishes on 1..12. ZAv and ZCv are in F_8 and vanish on 1..13 ((*) with i = 12). ze_7 <= 11, ze_8 <= 13. If dim Q_2(v0) <= 5, the relation holds for the column, because it is in F_7 and vanishes on 1..11. (H) holds because F_6 has no column that vanishes on 1..11. Lemma 3. QED

**Monomials (Mo).** *Let s >= ze_k. If x in T_k(s) satisfies Cx = la Ax and Zx = 0, then x = 0* (proof of Lemma 3, first case; it uses only these two equations and lem:sep for E_(k+1)). Added after the checks: the condition s >= ze_k, which says that x != 0 has a polynomial != 0. It holds below, where (Mo) is used for T_6(13), also over an extension field: ze_6 <= 9.

## 5. dim T_6(13) = 1 at both ends

**Proposition 5 [P].** *dim T_6(13) = 1, dim T_6(12) = 2, dim T_6(11) = 3 at both ends.*
*Proof.* dim T_6(13) >= 1. Let U be a subspace of dimension 2 of T_6(13), X = U+CU+AU in T_7(13) (dimension 4). ZU = 0, because ZU is in F_8 and vanishes on 1..14. Write U^ = (u1,u2)^T for a basis; matrices act on such pairs. Consider the relations p.CU^+q.AU^+r.U^ = 0 (p, q, r rows of length 2). They form a space of dimension 6-dim X >= 2. They are equalities of columns, equivalent to the equalities of polynomials.

*Step 1: p = 0 implies q = r = 0.* Otherwise x = q.U^ is not 0 and U = <x,Ax>. X is spanned by x, Ax, Cx, CAx, A^2x, of rank <= 4. A relation al Cx+be CAx+ga A^2x+r1x+r2Ax = 0 gives for Y = J^2f (f the polynomial of x, Y = const t^r+..., r >= 3): (al t+r1)Y''+(be t+r2)Y'+ga Y = 0. So r1 = 0. If al = 0, then r2 = 0 and Y and f are monomials, against (Mo). So al = 1, and r2 = 1-r.
 There is only one such relation (two would give one with al = 0), so dim X = 4, X = T_7(13). dim T_7(14) = 3, so U does not vanish at 14, and x_14 != 0. The relation at 14 gives c_14 = 0. Let a = (Ax)_15. Zx = 0 at 15: c_15a = 0. The relation at 15: c_15x_15+be c_15a+(1-r)a = 0. So a = 0 and c_15x_15 = 0. Then T_7(14) = <Ax,Cx,CAx,A^2x> vanishes at 15, against dim T_7(15) = 2.

*Step 2: normal form.* So there are exactly two relations, dim X = 4, X = T_7(13) = <U,AU>, and U does not vanish at 14. **This holds for every 2-dimensional U in T_6(13).** If dim T_6(13) >= 3, some U would vanish at 14: contradiction. So dim T_6(13) = 2, and

    (C+M0)U^ = -M1AU^,       and, multiplying by A and using ZU = 0,       (C+M0)AU^ = (1-M1)A^2U^.        (5.1)

 For the polynomials let JU^ = t^rho y0+..., y0 != 0, rho >= 2. The lowest powers in (t+M0)(JU^)'+M1JU^ = 0 give M0y0 = 0. So one eigenvalue of -M0 is 0; call the other one z.
 *z = 0 is impossible.* If M0 = 0, a left eigenvector of M1 (over an extension field) gives x with Cx = la Ax, against (Mo). Otherwise M0 = [[0,1],[0,0]] in a suitable basis. At 14: c_14 = 0 and U^_14 = (1,0)^T up to a factor. At 15: AU^_15 = a(1,0)^T, c_15a = 0. If a != 0: c_15 = 0, and the second row of (5.1) gives (M1)_21 = 0, so Cu2 = la Au2, against (Mo). If a = 0: (c_15+M0)U^_15 = 0, so u2 is 0 at 15, and T_7(14) = <u2,AU> vanishes at 15: contradiction.
 *So z != 0.* Take a basis u_z, u_0 with M0 = -diag(z,0); e_z, e_0 are the unit vectors, m_zz, ..., m_00 the entries of M1. Then y0 is a multiple of e_0, and the coefficient of t^rho in the 0-component gives **m_00 = -rho != 0**. m_0z != 0, because otherwise Cu_0 = la Au_0, against (Mo).

*Step 3: the stages 14, 15, 16.* U^_14 is an eigenvector: U^_14 = e_c (scaled), c = c_14 in {z,0}. AU^_15 = a e_c, a = a_(15,14). ZU = 0 at 15: (c_15-c)a = 0.
 *If a != 0:* c_15 = c, the c-component of (5.1) at 15 gives m_cc = 0, so c = z. The 0-component gives zu_0(15) = -a m_0z, not 0. At 16 let d = c_16, p = a_(16,14), r = a_(16,15). ZU = 0 at 16: ra e_z = (d-z)(pe_z+rU^_15). The 0-component gives (d-z)ru_0(15) = 0. If r != 0, then d = z and ra = 0: contradiction. So r = 0 and (d-z)p = 0.
 If p != 0, then d = z and (5.1) at 16 gives zu_0(16) = -p m_0z. T_7(15) is spanned by Au_0 and u_0-(u_0(15)/a)Au_z; both vanish at 16, against dim T_7(16) = 1. So p = 0: stage 16 is not coupled to 14, 15. u_0(16) != 0 (again dim T_7(16) = 1), so d = 0. Move stage 16 before 15. In the new order a = 0. (The space U and the preceding steps do not change.)
 *If a = 0:* (c_15+M0)U^_15 = 0, and the component of U that vanishes at 14 is not 0 at 15 (dim T_7(15) = 2). So {c_14,c_15} = {z,0}, U^_14 and U^_15 are multiples of the corresponding eigenvectors, and T_7(15) = <Au_z,Au_0>.
 At 16: AU^_16 != 0, A^2U^_16 = 0, so AU^_16 = ka e_c with c = c_16 by (5.1), and the c-component of the first equation gives m_cc = 0. So **c_16 = z, m_zz = 0**. *In every case the nodes of the stages 14, 15, 16 are z, z, 0 in some order.*

*Step 4: stage 17.* Take the order with a = 0. T_8(15) (dimension 5) is spanned by e_29, Au_z, Au_0, A^2u_z, A^2u_0: the last four are independent with polynomials in t^2P, and K is not in t^2P. T_8(16) = <e_29,Au_0,A^2u_z,A^2u_0>, and dim T_8(17) = 3. Let d = c_17, A^2U^_17 = a_(17,16)AU^_16 = ep e_z.
 If ep = 0, then Au_0 is not 0 at 17; the second equation (5.1) gives d = 0 and Au_z = 0 at 17, and the 0-component of the first gives m_00(Au_0)_17 = 0: contradiction.
 So ep != 0. The z-component of the second equation is (d-z)(Au_z)_17 = ep, so d != z. ZAU^ vanishes on 1..16, and at 17 it is (z-d)ep e_z != 0. ZAU is orthogonal to hat-E_6 (6+2+7 = 15). By 2.2, with s = 16: -1+dim T'_6(13) >= 1.

*Step 5.* **So dim T'_6(13) >= 2, and Steps 1 to 3 hold at the other end as well.** The reflected stages 14, 15, 16 are the stages 16, 15, 14. So their reflected nodes are z', z', 0 in some order, z' != 0, and their nodes are 1-z', 1-z', 1. The exchanges in Step 3 concern these three stages only. But {z,z,0} with z != 0 contains 0 exactly once, and {1-z',1-z',1} contains 0 twice or not at all. Contradiction.
So dim T_6(13) = 1 at both ends, and the other dimensions follow from 14-s <= dim T_6(s) <= dim T_6(13)+13-s. QED

**Corollary 6 [P].** At both ends: (a) ZE_7 has no column != 0 that vanishes on 1..16. (b) dim T_5(11) <= 1, dim T_5(10) = 1. (c) **ze_8 = 12, so T_7(17) = 0.**
*Proof.* (Added after the checks: all three checkers found that the argument for e = 10 in (c) works for every e, so the three cases at the end of (c) are correct but not needed.) (a) 2.2 with s = 16: the dimension is -1+dim T'_6(13) = 0.
(b) If v != 0 is in T_5(11), then v, Cv, Av are independent (Lemma 4: their polynomials are part of Q_2(v0)). So T_6(11) = <v,Cv,Av>, and v_12 != 0 because dim T_6(12) = 2. So dim T_5(11) <= 1. Suppose dim T_5(10) >= 2. Then T_5(10) = <v,x> with v in T_5(11), x_11 != 0. Ax and (C-c)x, c = c_11, are in T_6(11).
So with polynomials x0, v0: Jx0 = al v0+be tv0+ga Jv0 and (t-c)x0 = al' v0+be' tv0+ga' Jv0. Insert both in (t-c)Jx0-J^2x0 = J((t-c)x0). This is a relation among the elements of Q_2(v0); the coefficients of t^2v0, tv0, v0 are be, al-c be, -c al. Not all are 0, since al = be = 0 would give x0 = ga v0. This contradicts Lemma 4.
(c) Let ze_8 = 13. Then ze_7 = 10 and f12 in R_8(12) ends at 12, f12A = psi, f12(C-xi) = th psi (3.4). dim U_6(11) = 3 = dim R_6(11), so R_6(11) is faithful, and f12Z = 0. (Z) at stage 11: c_11 = xi; by (D) th = 0. So psi(C-xi) = -psi A. xi != 0, because xi = 0 gives f12C = 0 and psi acts as 0. So f12 acts as f(xi), psi as int_0^xi (V_7), phi := psi A as the double integral (V_6).
 R_5(10) is faithful by (b). psi Z = 2phi A+phi(C-xi) = 0. If phi ends at e, then c_e = xi. e = 10 is impossible, since psi(C-xi) = -phi is 0 at stages with node xi. So phi is in R_6(9).
 *d_4 = 4:* phi is a multiple of r_8, which acts as f(x); the double integral is not a multiple of it (the ratios xi(j+1)/(j+3) are not constant).
 *d_4 = 3, q_8 != 0:* phi = rho (scaled), rho(C-xi) = -2rho A, and rho Z = 3LA+L(C-xi) = 0 for L = rho A != 0, since R_4(8) is faithful. L is in <r_7,r_8>. If it ends at 8, then c_8 = xi, and rho(C-xi) is 0 at 8: contradiction. So L = r_7 (scaled), c_7 = xi and r_7(C-xi) = -3r_7A. Opening II: the left side is a multiple of r_5, but b != 0. Opening I: r_7(t^j) = ja for j = 2..5, so j+1-xi j = -3 for j = 2, 3, 4: contradiction.
 *gamma:* phi = rho, c_9 = xi. f12A^2q = rho q = rho_9q_9 != 0. Zq = 0, and ZCq = ZAq = 0, since they are in F_7 and vanish on 1..10 ((*) with i = 9). Let y = c_10. If (Aq)_10 != 0, then y = xi by Zq = 0, all nodes of 9..12 are xi, and A^2q = (C-xi)Aq = 0 at the stages up to 12: contradiction to f12A^2q != 0.
 If (Aq)_10 = 0, then A^2q is 0 at the stages up to 11. At 12, Zq = 0 gives (A^2q)_12 = (xi-y)p, p = a_(12,10)q_10 (the stages 9, 11, 12 have node xi). ACq is 0 at 10 and xi(Aq)_11 at 11, so (A^2Cq)_12 = xi(A^2q)_12, and ZCq = 0 gives xi(A^2q)_12 = y(xi-y)p = y(A^2q)_12. So (A^2q)_12 = 0: contradiction. QED

## 6. Both ends have a column in T_5(11)

Let W = T_7(15), dim W = 2, dim T_7(16) = 1, T_7(17) = 0. So the two pairs of entries W_16, W_17 (W^ = (g,h)^T at the stages 16, 17) are linearly independent, in every admissible order of the stages. ZW = 0 (Corollary 6 (a)).

**Lemma 7 [P].** *ZAW = 0 if T'_5(11) = 0.* ZAW is orthogonal to hat-E_5 (5+2+8 = 15) and vanishes on 1..17. Let a = a_(17,16). AW^_17 = aW^_16, and ZW = 0 at 17 gives (c_17-c_16)a = 0. At 18, ZAW^ is (c_17-c_18)a_(18,17)aW^_16. If a_(18,17)a != 0, then c_16 = c_17 = z, and ZW = 0 at 18 reads a_(18,17)aW^_16 = (c_18-z)(a_(18,16)W^_16+a_(18,17)W^_17).
By independence c_18 = z, and the left side would be 0: contradiction. So ZAW vanishes on 1..18, and by 2.2 the space of such columns has dimension 18-18+dim T'_5(11) = 0. QED

**Lemma 8 (chains) [P].** *There is no relation (C+M0)W^ = -M1AW^ + (numbers)e_29 with M0 = -diag(z,z1), if ZW = ZAW = 0.*
*Proof.* Multiplying by A (Ae_29 = 0): (C+M0)AW^ = (1-M1)A^2W^ at all stages. A^2W != 0: for x in W with polynomial f != 0, bC^iA^2x = int_0^1 t^iJ^2f for i <= 6, and J^2f = t^3s with deg s <= 6, so not all of them are 0. Let s2 be the first stage with A^2W^ != 0, h = c_(s2).
For j < s2: (c_j+M0)AW^_j = 0, so AW^_j = 0 or it is an eigenvector of -M0 with the eigenvalue c_j.
*z != z1.* If AW^_j is a nonzero multiple of e_c, c = c_j, then the c-component of the first relation at j (j <= 28) gives (M1)_cc = 0. So A^2W^_(s2) is a sum of eigenvectors, and ZAW = 0 at s2 (A^3W^ = 0 there) says that it is an eigenvector for h. So it is a multiple of e_h, and (M1)_hh = 0. The h-component of the second relation at s2 is 0 = (1-(M1)_hh)(A^2W^)_h = (A^2W^)_h: contradiction.
*z = z1.* If AW^_j != 0, then c_j = z and the first relation gives M1AW^_j = 0. So M1A^2W^_(s2) = 0, ZAW = 0 gives h = z, and the second relation gives (1-M1)A^2W^_(s2) = 0. So A^2W^_(s2) = 0: contradiction. QED

**Proposition 9 [P].** *dim T_5(11) = dim T'_5(11) = 1.*
*Proof.* Suppose T'_5(11) = 0 (the other case is the reflection). This does not change if the stages 16, 17, 18 are permuted. ZW = ZAW = 0. The seven columns e_29, W, CW, AW lie in T_8(15), of dimension 5. So the relations p.CW^+q.AW^+r.W^ = de e_29 form a space of dimension >= 2.
*Case a = a_(17,16) = 0.* Choose g, h with W^_16 = (1,0)^T, W^_17 = (0,1)^T. AW^ is 0 at 16 and 17. So r = -(p_1c_16, p_2c_17). p = 0 gives r = 0 and Ax = de e_29 for x = q.W^; its polynomial Jf is in t^2P and a multiple of K, so f = 0, q = 0, de = 0. So p determines the relation, and there are relations with p = (1,0) and (0,1): this is the situation of Lemma 8 with z = c_16, z1 = c_17. Contradiction.
*Case a != 0.* Then c_16 = c_17 = z, a_(18,17) = 0 (proof of Lemma 7), and (c_18-z)a_(18,16) = 0. If c_18 != z, stage 18 is not coupled to 16 and 17; move it before 17. The new order has a = 0. If c_18 = z, then (C-z)g, (C-z)h, Ah (with g, h as before) vanish on 1..18, so they are in T_8(18), of dimension 2. It contains e_29, and Ah is not a multiple of e_29 (as above).
So (C-z)g and (C-z)h are combinations of Ah and e_29: the situation of Lemma 8 with z = z1. Contradiction. QED

## 7. The contradiction

By Proposition 9 T_5(11) = <v>, with polynomial v0, dim Q_2(v0) = 6. Write o = Av, u = A^2v. Zv = ZAv = ZCv = 0.

**Lemma 10 [P].** *After a permutation of the stages 12, 13, 14: c_12 = c_14 = w, c_13 = c_15 = y, w != y; among the entries a_ij with 12 <= j < i <= 15 exactly a_(14,12) and a_(15,13) are not 0; o is 0 at 12, 13 and not 0 at 14, 15; u is 0 up to 15; T_7(15) = <B,u> with B = (C-w)(C-y)v.*
*Proof.* v_12 != 0 (proof of Corollary 6 (b)). w := c_12, y := c_13, a := o_13. Zv = 0 at 13: (y-w)a = 0. dim T_6(13) = 1 and T_6(12) = <(C-w)v,o>, so a and (y-w)v_13 are not both 0. I write x for c_15.
*Case i: a = 0, (y-w)v_13 != 0.* T_7(13) has dimension 4 and is <B,o,Co,u>. Stage 14, node z: p1 = a_(14,12)v_12, p2 = a_(14,13)v_13, o_14 = p1+p2, u_14 = 0. Zv = 0 and ZCv = 0 at 14 (ACv = CAv-A^2v is 0 before 14) give (z-w)p1+(z-y)p2 = 0 and w(z-w)p1+y(z-y)p2 = 0, so (z-w)p1 = (z-y)p2 = 0.
 If o_14 = 0, then o, Co, C^2o, u, Cu, Au are in T_8(14). Their polynomials span JQ_2(v0), of dimension 6, in t^2P. With e_29 this gives dimension 7, but dim T_8(14) = 6. **(K is used here.)** So o_14 != 0, and either z = w, p2 = 0, or z = y, p1 = 0. B_14 = 0, T_7(14) = <B,(C-z)o,u>.
 Stage 15: p1 = a_(15,12)v_12, p2 = a_(15,13)v_13, p3 = a_(15,14)v_14, e = u_15 = a_(15,14)o_14. Zv, ZCv, ZAv = 0 at 15 give e = (x-w)p1+(x-y)p2+(x-z)p3, ze = w(x-w)p1+y(x-y)p2+z(x-z)p3, (x-z)e = 0. Let z = w (z = y is the same with w, y exchanged). Then (x-y)p2 = 0 and e = (x-w)(p1+p3). If e != 0, then x = z = w and e = 0. So e = 0, a_(15,14) = 0, p3 = 0, (x-w)p1 = (x-y)p2 = 0, o_15 = p1+p2, u_15 = 0.
 If (x-z)o_15 = 0, then B_15 != 0 (dim T_7(15) = 2), so x is not w or y, o_15 = 0, and (C-z)o, C(C-z)o, u, Cu, Au and e_29 are six independent columns in T_8(15), of dimension 5: contradiction. **(K is used here.)** So o_15 != 0 and x is the one of w, y that is not z. B_15 = 0, T_7(15) = <B,u>. a_(13,12) = 0 since a = 0. If z = y, exchange the stages 12 and 13.
*Case ii: a != 0, y = w.* T_7(13) = <(C-w)v,C(C-w)v,(C-w)o,u>. At 14, node z: u_14 = a_(14,13)a. Zv = 0: u_14 = (z-w)o_14. ZAv = 0: (z-w)u_14 = 0. So u_14 = 0 and (z-w)o_14 = 0. dim T_7(14) = 3, so (z-w)v_14 != 0, o_14 = 0. a_(14,13) = 0, then a_(14,12) = 0. Move stage 14 before 13: this is Case i. Stage 15 does not move. QED

**The same at the other end.** The reflected stages 12, 13, 14, 15 are the stages 18, 17, 16, 15. Lemma 10 for the reflected method permutes only 16, 17, 18, and Lemma 10 for the method itself only 12, 13, 14. Stage 15 is common. So after both permutations, with y = c_15:

    c_12 = c_14 = w,   c_13 = c_15 = c_17 = y,   c_16 = c_18 = x,   w != y,   x != y,   a_(16,15) = 0.        (7.1)

(a_(16,15) is the reflected entry (15,14).)

**End of the proof.** W = T_7(15) = <B,u>; the entries W_16, W_17 are independent (T_7(17) = 0). B_17 = (y-w)(y-y)v_17 = 0. So B_16 != 0, hence x != w. u_16 = a_(16,14)o_14+a_(16,15)o_15 = a_(16,14)o_14. ZAv = 0 at 16, where A^3v is 0, gives xu_16 = w a_(16,14)o_14 = wu_16. **So u_16 = 0.**
The seven columns e_29, B, u, CB, Cu, AB, Au lie in T_8(15), of dimension 5. So there are two independent relations

    p1CB+p2Cu+q1AB+q2Au+r1B+r2u = de e_29.

At stage 16 AB, Au, u are 0 and B is not, so p1x+r1 = 0. A suitable combination of the two relations is not trivial and has p1 = 0, so r1 = 0. The columns B and CB no longer occur. The polynomials of u, Cu, AB, Au are J^2v0, tJ^2v0, J(Gv0), J^3v0 with G = (t-w)(t-y); all are in t^2P. K is not in t^2P, so de = 0.
With o0 = Jv0, u0 = J^2v0: J(Gv0) = Go0-(2t-w-y)u0+2Ju0. So q1Go0+(p2t+r2-q1(2t-w-y))u0+(2q1+q2)Ju0 = 0. But o0, to0, t^2o0, u0, tu0, Ju0 are independent (they span JQ_2(v0)). So q1 = 0, p2 = r2 = 0, q2 = 0: the relation is trivial. **Contradiction. QED**

## 8. Tests against existing methods, and where the proof would fail for them

- *Orders 21, 22 (52, 56 stages), right ends [N]* (`logs/struct_typeA.log`): dimensions 5, 7, 9, 11, type A. These ends have exactly the structure of Lemma 10: nodes w, y, y, w or w, y, w, y, the two couplings, T_7(15) = <B,u>, dim T_6(11..14) = 3, 2, 1, 0, dim Q_2(v0) = 6.
 So the local part of the proof describes real ends and does not exclude them. What fails for them is the rest: e_n is not in E_8, so T_8(15) is spanned without it, there is only one relation instead of two, and the other end has no such structure. This agrees with CE, Section 6.
- *Order 12 with 19 stages [N]* (`logs/struct_order12.log`; two methods, both ends): here the count is also an equality (19 = 5q-11, q = 6). 2.2 is confirmed (Piv E_6 = {1..13,19}), and the plane T_5(9) does satisfy **two** relations with e_19 (7 columns of rank 5), as in Section 6. The proof stops there because ZW != 0. (Added after the checks: Lemma 4 fails even earlier, because ze_6 = 8 and the analog needs ze_6 <= 7; see `../../checks/order16_lower_b/CHECK.md`, Section 5.)
 Indeed the space that must vanish has dimension 19-10-8+dim T'_4(9) >= 1 at order 12, and -1+dim T'_6(13) = 0 at order 16. At order 14 with 24 stages ZAW is not forced to be 0 (the dimension is >= 1 if dim hat-F_4 = 3). So the proof does not apply to orders 12 and 14, and it does not exclude the methods with 19 stages.
- *Orders 13 to 16 (22, 25, 28, 31 stages), both ends [N]* (`logs/struct_14to16.log`): the pivots agree with Section 3 whenever the dimensions are 5, 7, 9, and dim Q_2 = 6 for every column found in T_5(11) (Lemma 3).
- *Enumerations modulo primes [Q]:* the special ends "kind A" of `../order16_30b/NOTES.md` have dim Q_2(v0) = 5. Lemma 3 does not contradict their existence on 15 stages: its contradiction appears at the stage where A^2v starts, which is later.

Methods of orders 17 to 20 were not tested.

## 9. What follows, and what does not

- Order 16 needs at least **30** stages, for classical order and for linear problems, over every field of characteristic 0.
- The other general bounds 5q-11, 5q-8 are not changed here. For even p = 2q > 16 with 5q-11 stages the analogous dimensions in 2.2 are more favorable, but the pivots of F_k for k >= 9 and the analog of Section 5 would have to be worked out. Not done.
- *By-product for order 14:* Lemma 3 needs neither K nor the order. It excludes every end of type A with dim Q_2(v0) <= 5 for which Zv = ZAv = ZCv = 0. In `../order14_proof5/NOTES.md`, Section 10a, these "special points" are listed as open. ZAv and ZCv are in F_8; whether they vanish there must be checked first. Not done.

**What a checker should look at first:** 2.2 (formulas and ranges of s); 3.2 (b) and 3.4 (the case i = 6); Lemma 3; Proposition 5, Steps 2 to 5; that every fact is used in the changed order of the stages only if it was proved for all methods with 29 stages; Lemma 8; the last page of Section 7.
**Quoted facts:** [SP]; bA = b(1-C) (`realization/order12/NOTES.md`, Section 2, checked in `realization/checks/order12/`); O29, Proposition 1 (checked in CE); CE, Section 3 (the stages 2 to 9 for d_4 = 3, and Piv F_7 if q_8 != 0). Theorem 2 of O29 is not used.

## 10. Programs and failed attempts

    python3 small_checks.py                                         logs/small_checks.log      exact; K, gcd(K,JK), Q_2(q) for I and II, the cubic
    python3 struct_test.py FILE STAGES ORDER SIDE KMAX DIGITS TOL   logs/struct_*.log          numerical tests of Section 8; under 1 minute each
    python3 typeA_gen.py 1073741827 OUT                             (input for msolve; not used in the proof)

- First plan for type A: the conditions of Lemma 10 together with "K is in T_8(15)" for one end alone. Modulo 1073741827 this system has finitely many solutions, degree 112 [M]. They would have to be compared with all openings. Not continued, because the second end gives the contradiction without elimination.
- In 3.2 (b) I first expected that the cubic 18k^3-39k^2+25k-3 admits no row f; it does (`small_checks.py` (4): all minors are 0). The case is excluded by stage 11 (th != -1).
- No job was run on the workstation (the team was above its limit of cores when I looked). No command was refused.
