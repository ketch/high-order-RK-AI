# d_9 >= 14 at every end: the cases O2 and O1

Date: 2026-12-08. One AI agent. Not peer reviewed, not formalized.

**Confirmed by two separate checks of the whole proof: `../checks/growth9b/CHECK.md` and, by ChatGPT, `../../cgpt/growth9-proof-check/README.md`; [G9] was also checked in `../checks/growth9/CHECK.md`.** No error was found; the checks fill these short omissions (added by the supervisor):
- [G9], Lemma 3 (b): the columns of U lie in E_(j+2), not in E_j; the identities still hold, in F_(j+3).
- [G9], Proposition 4: there may be stages between b3 and b6, and g2Z ends at b3 or before.
- Proposition 2: v0 is in U_5(12) because its column is the same in E_5 and in E_6.
- Section 4.1: dim Q_2(q) is exactly 5, and the spaces at the stages 10 and 11 are faithful.
- Section 6: at p = 18, dim hat-F_8 >= 11 holds in all cases at the right end, also if bA != b(1-C).

The rest of the text is unchanged.

**Status: both open cases of `../growth9/NOTES.md` are closed [P], without the polynomial K, without the number of stages and without the other end.**
**So d_9 = dim F_9 >= 14 at every end of a tableau of order p >= 18 with the fewest stages, over every field of characteristic 0** (Theorem 1).
It rests on [SP], on the first nine stages in CHECK.md, Section 3, on Lemma 3 of [16b], and on Lemma 3 and Propositions 4, 5 of [G9]. I re-derived the last three line by line and found no error (Section 5); the separate check of [G9] was finished later.

| case | where | needs |
|---|---|---|
| O2: dim F_4 = 4 | Section 2 | by hand |
| O1: dim F_4 = 3, opening I, gamma, q_9 = 0 | Section 3 | by hand; only d_5, d_6, d_7 = 5, 7, 9 and p >= 12 |
| opening II, gamma, q_9 = 0 (in [G9], 4.2) | Section 4.1, second proof | one small exact computation [X] |
| dim F_4 = 3, all other ends (in [G9], 4.1) | Section 4.2, partly new proofs | one small exact computation [X], opening II only |

**Lower bounds that follow (Section 6): 35, 39, 41, 44, 46 at orders 18 to 22; 5q-9 for p = 2q >= 20, 5q-6 for p = 2q+1 >= 19.**

Labels: [P] proved by hand here; [X] exact over Q or a number field; [M] modulo primes; [N] numerical; [Q] quoted.
[SP] = `writeup/proof/short_proofs.tex`; CHECK.md = `../checks/order16_end/CHECK.md`; [16b] = `../one_more/order16_29b/NOTES.md`; [G9] = `../growth9/NOTES.md`.

## 1. Notation and statement

A, C = diag(c_i), eta: the tableau. E_k: span of the words of length <= k in A, C applied to eta; F_k: those with polynomial 0; d_k = dim F_k. J: integral from 0. V_k: polynomials of degree <= k that vanish at 0. Z = A^2-CA+AC; it maps a column of E_k to F_(k+2), because J^2-tJ+Jt = 0.
*Pivot* of a space of columns: a stage where a column of the space has its first nonzero entry; Piv F_k. "F_k is exhausted at m": all its pivots are <= m. Then a column of F_k that vanishes on 1..m is 0.
R_k(m): rows on the stages 2..m orthogonal to F_k; dim R_k(m) = m-1-#(pivots <= m). r in R_k acts on V_k by f -> r(f) = r f(C)eta. K_k(m): rows of R_k(m) that act as 0. U_k(m): the f in V_k killed by R_k(m).
*Order* of a stage i: the largest k such that i is not a pivot of F_k; r_i is a row of this order that ends at stage i. rA and r(C-c_i) are in R_(k-1)(i-1) if r in R_k ends at i.
Q_j(S): span of the words of length <= j in J, t applied to S. nu_j(r) = r(t^j)/j!. e_j: coefficient of t^j. I_n(x): f -> n-fold integral of f from 0 to x; I_0(x) is the value at x.
(K0) a row orthogonal to F_2 with rA = 0, rC = la r is 0. (D) r(C-x) is 0 at every stage with node x. (F) K_(k-1)(m-1) = 0 implies K_k(m) = 0. (Inj) if K_(k-1)(m) = 0, r in R_k(m) and rA = 0, then r = 0.
(Z) If rA = L and r(C-y) = m, then rZ = L(C-y)+(L-m)A; for r in R_k it is in R_(k-2) and acts as 0.
(S) [SP, lem:sep] for 2k <= p a column of E_k has only one polynomial. So the column 0 has only the polynomial 0.

**Theorem 1.** *Let a tableau of order p >= 18 have the fewest stages. Then d_9 >= 14.*

Suppose d_9 <= 13. By [SP] d_5 >= 5 and each step adds at least 2, so **d_5, ..., d_9 = 5, 7, 9, 11, 13**, and d_4 is 3 or 4. This is assumed from here on.

Quoted from [G9] (re-derived, Section 5):
- **(L1)** t^a is not in U_j(m) if F_(j+2) is exhausted at m.
- **(L2)** If v != 0 is in U_j(m) and F_(j+3) is exhausted at m, then dim Q_2(v) = 6.
- **(P5)** F_7 and F_8 exhausted at 12 and K_6(12) = 0 is impossible if d_9 = 13.

**Proposition 2 [P].** *If Piv F_7 = {2..10} and K_5(9) = K_5(10) = 0, then d_9 = 13 is impossible.*
Proof (as in [G9], 4.1; nothing about the first nine stages is used). By (F) K_6(10) = K_6(11) = K_7(11) = K_7(12) = 0. R_7(10) = 0, so R_8(11) = 0 by (K0): stage 11 has order exactly 7, R_7(11) = <psi>.
*Stage 12 does not have order 8.* Let g in R_8(12) end at 12, x = c_12. gA = al psi, g(C-x) = mu psi, and al != 0 by (Inj); al = 1. gZ is in R_6(11), so it is 0: psi(C-x)+(1-mu)psi A = 0. The entry at 11 gives c_11 = x, and then mu = 0 by (D). So psi(C-x) = -L, L = psi A, and L != 0 by (Inj).
psi Z is in R_5(10), so it is 0: L(C-x)+2LA = 0. If L ends at e, then c_e = x. But L = -psi(C-x) is 0 at stages with node x. Contradiction. So Piv F_8 = {2..12}.
*K_6(12) = 0.* R_5(10) has dimension 4, so U_5(10) = <v0>, v0 != 0. If K_6(12) != 0, then K_5(11) != 0 by (F), so U_5(11) = <v0>. Also R_6(12), which has one row more than R_6(11), kills U_6(11), of dimension 6-3 = 3, which is <v0,tv0,Jv0> (v0 is not a monomial by (L1) with j = 5). The rows of R_7(12) (dimension 2, faithful) then kill Q_2(v0), so dim Q_2(v0) <= 5.
v0 is killed by R_5(11) and R_6(12), so it is in U_5(12), and F_8 is exhausted at 12. This contradicts (L2). Now (P5) applies. QED

## 2. O2: dim F_4 = 4 [P]

**2.1 The first ten stages.** This is [16b], 3.3. I went through it again: it uses only lem:onestep, (S), (K0), (D), d_5, d_6, d_7 = 5, 7, 9, and neither K nor the order 16 nor d_3. In short:
- d_5 = d_4+1, so Piv F_4 = {2..5}, Piv F_5 = {2..6} (lem:onestep, k = 4). r_6 in R_4(6), w_j = nu_j(r_6). No two neighbors among w_1..w_4 are 0 (otherwise the column 0 has the polynomial t^l, against (S)).
- r_7 in R_5(7), x = c_7: r_7A = r_6 after scaling, r_7(C-x) = th r_6, (j+1-th)w_j = x w_(j-1) for j = 2, 3, 4, and (2-th)w_1 = x nu_1(r_7). If x = 0, at most one of w_1..w_4 is not 0: contradiction. (The equation for w_1 is needed to exclude w_2 = w_4 = 0.) So x != 0 and w_2, w_3, w_4 != 0.
- r_8 in R_5(8) (d_5 = 5): r_8A = r_7, and three equations of degree 2 in j give c_8 = x, r_8(C-x) = (1+th)r_7, so th = -1 by (D). **r_6, r_7, r_8 act as I_2(x), I_1(x), I_0(x) on V_4, V_5, V_5, up to a common factor, x != 0.** r_8 is in R_6(8), so it has order 6 and acts as I_0(x) on V_6.
- Stage 9 is a pivot of F_6, and 8, 9, 10 are pivots of F_7. So Piv F_6 = {2..7,9}, **Piv F_7 = {2..10}**. R_4(8) = <r_6,r_7,r_8> acts faithfully, so **K_4(8) = K_5(9) = K_6(10) = K_7(11) = 0**.

**2.2 K_5(10) = 0.** This is the only new step. Suppose not. V := U_5(9) has dimension 5-3 = 2. K_5(10) != 0 means that R_5(10) has the same rank on V_5 as R_5(9), so V = U_5(10). The two rows of R_6(10), which is faithful, kill Q_1(V) in V_6, so dim Q_1(V) <= 4.
Let y = (y1,y2)^T be a basis of V, z = Jy, and Y the columns in E_5 with the polynomials y that vanish on 1..10 (unique, since F_5 is exhausted at 6). There are two independent relations

    (tB+A0)y+Gz = 0,   so also   (CB+A0)Y+GAY = 0,   with 2x2 matrices B, A0, G,            (2.1)

(the second one because its left side is in F_6 and vanishes on 1..10). ZY is in F_7 and vanishes on 1..10, so ZY = 0.
V is killed by r_7 and r_8, so **z(x) = 0 and z'(x) = y(x) = 0, x != 0.** Let D(t) = det(tB+A0).
- *D = 0 identically.* No combination of the rows of tB+A0 is 0, because it would give a relation between z1 and z2. So the two rows are l1(t)p, l2(t)p with a constant row p and l1, l2 spanning <1,t>. With z1 := p.z: z1' and tz1' are combinations of z1, z2. If z1' were a multiple of z1, then z1 = 0. So z2 can be eliminated, and (t-be)z1' = al z1 with numbers al, be. z1(0) = 0 gives be = 0, z1 = const t^al. But z1(x) = 0, x != 0: contradiction.
- *D(x) != 0.* z' = -(tB+A0)^(-1)Gz is regular at x and z(x) = 0, so z = 0: contradiction.
- *D(x) = 0, D not 0.* z vanishes at 0 to an order a >= 2; its lowest coefficient n0 satisfies A0n0 = 0, so D(0) = 0 and D = const t(t-x). Both roots are simple. For c in {0,x} let n_c, m_c be the right and left kernels of cB+A0. Then m_cBn_c != 0 (it is a multiple of D'(c)), and n_0, n_x are independent (a common kernel would give D = 0).
 z vanishes at c = 0 and at c = x to some order a_c >= 2. The lowest coefficient is a multiple of n_c, and the next coefficient of (2.1), multiplied by m_c, gives m_c(a_cB+G)n_c = 0. So **m_cGn_c != 0 for c = 0 and for c = x.**
 Let s be the first stage with AY != 0 (it exists by (S)) and h = c_s. For j < s (2.1) gives (c_jB+A0)Y_j = 0, so Y_j = 0 or c_j in {0,x} and Y_j is a multiple of n_(c_j). So (AY)_s = S0n_0+Sxn_x. ZY = 0 at s, where A^2Y = 0, is xSxn_x = h(S0n_0+Sxn_x). So h is in {0,x} and (AY)_s is a multiple of n_h. (2.1) at s, multiplied by m_h, gives m_hGn_h = 0. **Contradiction.**

So K_5(10) = 0, and **Proposition 2 excludes O2.** QED

*Second derivation of 2.2.* By Lemma 3 (a) of [G9] V has the form tz1' = az1-gz2, (t-X)z2' = -g'z1, X != 0, with the exponents 0, 0 at X. z(x) = 0 at a regular point x gives z = 0, and at x = X it needs a positive exponent. Both are impossible.
*K and the number of stages are not used.*

## 3. O1: dim F_4 = 3, opening I, gamma, q_9 = 0 [P]

Scale c_4 = c_5 = 1. From CHECK.md, Section 3, and [16b], 3.1, 3.2: Piv F_5 = {2..6}, Piv F_6 = {2..8}, q = t^2(t-1)^2 spans U_4(7); the same letter denotes its column in E_4, which vanishes on 1..7. Gamma means q_8 = 0. rho = r_9 spans R_6(9), and K_6(9) = 0. Stage 9 is a pivot of F_7, so **Piv F_7 = {2..9,tau}**.
Let q_9 = 0. Then q, Cq, C^2q, Aq, CAq, A^2q vanish on 1..9, so rho kills Q_2(q) = t^2P_4 (P_4: degree <= 4). So rho acts on V_6 as a nonzero multiple of e_1, and U_6(9) = <t^2,...,t^6>.
Zq = 0 (in F_6, 0 on 1..9), and the relation t(t-1)q-(6t-3)Jq+6J^2q = 0 [X, also by hand: integrate t(t-1)q' = (4t-2)q] holds for the columns for the same reason:

    C(C-1)q = (6C-3)Aq-6A^2q.                                                              (3.1)

**Step 1. Aq and Cq vanish on 1..tau-1.** For m = 2..6 let X_m be the column of E_6 with the polynomial t^m that vanishes on 1..9. For m <= 5 the columns CX_m-X_(m+1) and (m+1)AX_m-X_(m+1) are in F_7 and vanish on 1..9, so they vanish on 1..tau-1.
Claim: X_m is 0 at j < tau for m >= 3. Suppose this holds at all stages before j, and let c = c_j. Then X_(m+1) = (m+1)AX_m is 0 at j for m = 3, 4, 5. So X_4 = c^2X_2 = 0 at j. Either c = 0 or X_2 = 0 at j; in both cases X_3 = cX_2 = 0 at j.
Cq and Aq have polynomials in t^3P, so they are combinations of X_3, ..., X_6.
**Step 2. ZCq = 0.** It is in F_7. At a stage j <= tau it depends only on the entries of Cq before j, which are 0 by Step 1. So it vanishes on 1..tau, and F_7 is exhausted at tau.
**Step 3.** Let s be the first stage with (Aq)_s != 0 (Aq != 0 by (S)), h = c_s. For j < s (3.1) gives c_j(c_j-1)q_j = 0. So (Aq)_s = S0+S1, where S0, S1 are the contributions of the stages with nodes 0 and 1.
Zq = 0 at s: S1 = h(S0+S1). ZCq = 0 at s (ACq = CAq-A^2q is 0 before s): S1 = hS1. So (h-1)S1 = 0 and hS0 = 0, and h is 0 or 1. (3.1) at s is h(h-1)q_s = (6h-3)(S0+S1). The left side is 0, 6h-3 is 3 or -3, so (Aq)_s = 0. **Contradiction. QED**

*Remarks.* The long chains of rows that act as e_1 and e_2 exist (Section 7), and Step 1 shows why they do not help: before tau the column q can be nonzero only at stages with node 0, and Aq does not start. Only d_5, d_6, d_7 = 5, 7, 9 and the hypotheses of CHECK.md, Section 3 (p >= 12), are used, not d_8, d_9.
So this also replaces [16b], 3.2 (b), for opening I, without K. **The fallback with K (order 18, 34 stages) is not needed.** It would work directly only for p = 18, since for p = 2q with 5q-11 stages only rows of order q kill the corresponding K of degree q.

## 4. The other ends with dim F_4 = 3

[G9], 4.1 and 4.2, treats them. These are second proofs, shorter at several places.

**4.1 Opening II, gamma, q_9 = 0.** q = t(t-1)(t-1/2)(t-k), k != 0. rho kills Q_2(q), so dim Q_2(q) <= 5. [X] (`exact.py`): this holds iff 18k^3-39k^2+25k-3 = 0; then a q+b Jq+g J^2q = 0, the only relation, with a = t(t-z), z != 0, b(0) != 0, **b(z) != 0**, and dim Q_3(q) = 7, so Q_3(q) = V_7.
As in Section 3: Piv F_7 = {2..9,tau}, U_6(9) = Q_2(q), Zq = 0, and the relation holds for the column q. Let s be the first stage with Aq != 0, h = c_s. Before s the column q is nonzero only at nodes 0, z; (Aq)_s = S0+Sz; h(S0+Sz) = zSz; (ZCq)_s = z(z-h)Sz, and ZCq vanishes before s.
*If (ZCq)_s = 0:* Sz != 0 gives h = z, Sz = 0 gives h = 0 (as S0 != 0); the relation at s gives b(h)(Aq)_s = 0, a contradiction. This settles s < tau (a column of F_7 that vanishes on 1..9 vanishes before tau) and s > tau (ZCq vanishes on 1..tau, so it is 0).
*So s = tau*, Sz != 0, h != z, and hS0 = (z-h)Sz != 0. So among the stages 10..tau-1 both nodes 0 and z occur with q != 0.
 Let r be in R_7(tau-1). All words of length <= 3 that contain A give 0 on q before tau (ACq = CAq-A^2q, AC^2q = zACq there). So the action of r on V_7 = Q_3(q) is determined by the two sums of r_jq_j over the nodes 0 and z, and these are determined by r(q), r(tq).
 K_7(10) = 0, so q_10 != 0. rho kills q and tq, so K_6(10) = 0 and K_7(11) = 0. So r_10, r_11 are independent on V_7, hence q_11 != 0 and {c_10,c_11} = {0,z}. Then r_10, r_11 are independent on <q,tq>, so K_6(11) = 0 and K_7(12) = 0. If tau >= 13, three rows would act independently in a space of dimension 2. So **tau = 12**.
 Stage 10 has order 7 (R_7(9) = 0). If r_11 had order 8, then r_11A = r_10 (scaled, (Inj)), r_11Z is in R_6(10), so it is 0, and its entry at 10 gives c_10 = c_11: contradiction. So F_7 and F_8 are exhausted at 12.
 U_6(11) has dimension 3 and contains Jq, tJq, J^2q, which are independent. r_12 has order 6 and r_12(Jq) is a nonzero multiple of (Aq)_12 != 0. So K_6(12) = 0, and (P5) applies. QED

**4.2 K_5(9) = 0** (alpha, beta, or gamma with q_9 != 0).
*Stage 10 of order 7.* By CHECK.md (Corollary in Section 3) the state is gamma, and by [16b], 3.2 (a) (no K used), c_9 = c_10 = x != 0, r_10 and rho act as I_0(x), I_1(x), and stage 11 has order 6. No computation is needed:
 rho A = I_2(x) is in <r_7,r_8>, which kills q, tq, Jq; so (J^2q)(x) = 0. Put N = I_1(x)(q) = rho(q) != 0. Then I_1(x) is (N, *, 0) on (q, tq, Jq), since I_1(x)(Jq) = (J^2q)(x) = 0, and I_0(x) is (*, *, N), since (Jq)(x) = N. So they are independent on <q,tq,Jq>, r_7, r_8, rho, r_10 are independent on V_5, and **K_5(10) = 0**.
 Piv F_7 = {2..9,11}, R_7(11) = <r_10>. 2..11 are pivots of F_8. g in R_8(12) has gA = al r_10, g(C-y) = mu r_10. al = 0: g kills t^2, t^3, ..., so mu = 0 and g = 0. al = 1: (j+1)x-yj = mu x for j = 2..7, so y = x, mu = 1, against (D) at stage 10. So F_8 is exhausted at 12. K_6(12) = 0 as in Proposition 2 ((L1) with F_7 exhausted at 11). (P5) applies.
*Stage 10 of order 6.* Then Piv F_7 = {2..10}, and Proposition 2 applies if K_5(10) = 0. Otherwise V = U_5(9) = U_5(10) is a plane with dim Q_1(V) <= 4, and by Lemma 3 (a) of [G9] JV = <z1,z2> with

    t z1' = a z1-g z2,   (t-X)z2' = -g' z1,   X != 0,   z1 of order a >= 2 at 0, z2 of order a+1.        (4.1)

 g, g' != 0; if n is the degree, gg' = n(n-a), n > a. If z(x) = 0 at some x != 0, then z = 0 (regular point, or exponents 0, 0). V contains Jq, or (t-h)q for a number h (state beta) ([G9], 4.1), and r_7 kills V.
 - *Opening I, by hand.* r_7 = f'(1)+d f'(0). *a >= 3:* V is in t^2P, so z''(1) = 0. The derivatives of (4.1) at 1 give (a-1)z1' = gz2', z2' = -g'z1', so (a-1+n(n-a))z1'(1) = 0. The factor is a positive integer, so z'(1) = 0. But z' satisfies a system that is regular at 1 (X != 1) or has the exponents 0, -1 there (X = 1): z' = 0, a contradiction.
   *a = 2:* the elements of JV have order 2 or 3 at 0, and those of order 3 are the multiples of z2. J^2q has order 4. J((t-h)q) has order 3 for h != 0 and 4 for h = 0. So z2' = const (t-h)t^2(t-1)^2. By (4.1) z1 vanishes doubly at 1, and then z2 = (2z1-tz1')/g vanishes at 1. So z(1) = 0, a contradiction.
 - *Opening II* [X] (`exact.py`, part 3; own formulas, Groebner bases): r_7 = f(k)-a'f(1), with a' given by r_7(Jq) = 0. For n = 6 and a = 2..5 no plane contains Jq or (t-h)q and is killed by r_7. Control: without r_7 such planes exist for three of the eight cases. This agrees with `../growth9/planes_e1b.py`.

With Sections 2 and 3 this covers d_4 = 3 and 4, and **Theorem 1 is proved**, given the quoted statements. QED

## 5. What I re-derived in [G9]

- **(F), (Inj), (E), (L1), Proposition 4 (all cases), Proposition 5:** correct; each matrix identity, each entry and each use of K_k(m) = 0 was recomputed by hand. The last contradiction in (S2)(O2) is right: s = si g1+ta g2 has the entry chi != 0 at b2, whose node is w = x.
- **(L2):** second proof: it is Lemma 3 of [16b] (checked three times) for the column v. Zv is in F_(j+2), ZAv and ZCv are in F_(j+3); they vanish on 1..m, so they are 0. (H) and the relation hold for the same reason. Polynomials are unique up to E_9, since p >= 18.
- **Lemma 3 (a):** correct. A short proof with columns: with D = det(tB+A0) as in 2.2, the first stage s with AY != 0 gives m_hGn_h = 0 for h = c_s. At h = 0 this contradicts m_0(aB+G)n_0 = 0 if 0 is a simple root. D = const t^2: if A0 = 0, or if m_0Gn_0 = 0, some combination x of Y satisfies Cx = la Ax, against (L1) (over an extension field if necessary). Only D = const t(t-X) with m_XGn_X = 0 is left.
- **Lemma 3 (b):** correct. If D is not 0, the six relations (2.1), t(2.1), J(2.1) are independent (the part with y is a multiple of tB+A0, then m3B = m3A0 = 0), also if B is singular, so dim Q_2(U) <= 6 and Q_2(v) = Q_2(U). So Y, AY, A^2Y have columns in E_(j+2) that vanish on 1..m, and ZY = ZAY = 0. If s3 is the first stage with A^2Y != 0, all AY_j with j < s3 are multiples of n_X, c_(s3) = X, and (2.1) multiplied by A gives m_X(G-B)n_X = 0. So m_XBn_X = 0, against the simple root. If D = 0, dim Q_2(U) = 4 < 6.
- Two remarks, not errors: in 4.2 the subcase "stage 11 of order 6" for opening II cannot occur (Section 4.1 here); the quartic and the resultants in 4.1 are not needed (Section 4.2 here).

I did not read `../checks/growth9/`.

## 6. Consequences [P], given Theorem 1

h = bA-b(1-C). Hats: the spaces of rows bw.
- *Left end:* d_9 >= 14, and with lem:two d_k >= 2k-4 for 9 <= k <= p-4.
- *Right end:* if h = 0, the reflected method has order p and the fewest stages, so dim hat-F_k >= 2k-4 for k >= 9. If h != 0, dim hat-F_5 >= 6 ([Q], `../order12/NOTES.md`, Section 2, checked), so dim hat-F_k >= 2k-4 for k >= 5.
 If h != 0 and there is no end column, dim hat-F_4 >= 5 (lem:typezero), and lem:two holds also for k = 4 in this situation (the addition in CHECK.md, Section 6; I redid it: the moments start at j = 0, so the recurrence holds for j = 1..4, the quadratic equation for j = 2, 3, 4, the cubic one for j = 1..4). So dim hat-F_k >= 2k-3 for k >= 5.
- *p = 18:* n >= dim E_9+dim hat-F_8 >= (10+14)+11 = **35**.
- *p = 2q >= 20:* n >= (q+1+2q-4)+(2(q-1)-4) = **5q-9**.
- *p = 2q+1 >= 19:* with an end column n >= (3q-3)+1+(2q-4), without one n >= (3q-3)+(2q-3): **5q-6** in both cases.

| p | 18 | 19 | 20 | 21 | 22 |
|---|---|---|---|---|---|
| bound in [SP] | 34 | 37 | 39 | 42 | 44 |
| with Theorem 1 | **35** | **39** | **41** | **44** | **46** |

Only the conditions of linear problems are used. Orders up to 17 do not change. The bound 35 at order 18 needs Theorem 1 at one end only.

## 7. Tests

**Random openings built from the definitions [M]** (`sample.py`, own code: A, nodes, all words; one random solution per node). They can refute the statements but do not prove them. Uniqueness of polynomials cannot be seen in an opening; samples that violate it where the proof uses it are counted and not continued.
- *O2*, P = 17, 29 (`logs/sample_O2.log`): all statements of 2.1, 2.2 and the first part of Proposition 2 were asserted on every sample (d_3 = 2 and 3). No assertion failed, and none of the excluded stages (9 of order 6, 10 of order 7, 12 of order 8) occurred. The number of different openings with eight stages is small (see the log). Most stages 12 have dim Q_2(v0) <= 5, the case that (L2) excludes; no other one had a stage 13 of order 8 at these primes, so (P5) itself was not tested.
- *O1*, P = 31, 19 (`logs/sample_O1.log`): 572 openings with 17 to 21 stages, 1 to 5 stages of order >= 7 before tau and 6 after it. q != 0 before tau in 457 of them, always at nodes 0; Aq = 0 at all stages of all samples, as in Section 3.
- *Control that can fail:* the same with a stage of order 5 in place of tau (then d_6 = 8). Aq starts in 180 of 230 samples.

**Stored methods [N], [Q]** (logs of CHECK.md and [16b]): no stored end with d_5 = 5 has d_4 = 4, and none is of the type O1, so no stored method satisfies the hypotheses of Sections 2 and 3. The conclusions of Proposition 2 before (P5) (Piv F_8 = {2..12}, dim U_6(12) = 2) agree with the right ends of the methods of orders 20 to 23. The smallest stored d_9 is 14.

## 8. For a checker

1. Section 3, Step 1 (the differences are in F_7, so they vanish only before tau) and Step 2. This short argument closes the case that looked hardest.
2. Section 2.2, the case D = const t(t-x), and the claim that r_7, r_8 kill V with x != 0.
3. [G9], Proposition 4, case (S2)(O2), and Proposition 5: everything ends there.
4. Section 4.1, "s = tau".

An error on the way: my first version of part 3 of `exact.py` left a' free, and then planes do exist for a = 2; a' is fixed by r_7(Jq) = 0. The first versions of `sample.py` asserted facts that need uniqueness of polynomials.

## 9. Programs (laptop, one thread, each under 1 minute)

`count9.py` (by the supervisor) adds d_9 >= 14 to the counts of `../superlinear/step_two/` and gives the bounds up to order 100 (`logs/count9.log`: order, old bound, new bound). Two programs for the numbers N(g,h) and two ways to minimize agree, with and without the new fact. The bound grows by 2 at every order from 19 to 100.

    python3 exact.py                          logs/exact.log         1 s
    python3 sample.py O2 17 1 30;  python3 sample.py O2 29 2 40                                 logs/sample_O2.log
    python3 sample.py O1 31 1 25;  python3 sample.py O1 19 2 20;  python3 sample.py O1c 31 1 25   logs/sample_O1.log
