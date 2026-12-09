# Order 18 with 35 stages: both ends

Date: 2026-12-09. One AI agent. Not peer reviewed, not formalized.

**Completed and checked (added by the supervisor): order 18 needs at least 36 stages.** The computations that were open here (item 3 below) were done exactly in `../order18_35b/NOTES.md`. The whole proof was checked twice, separately: `../../checks/order18_35a/CHECK.md` (this file line by line, the equations) and `../../checks/order18_35b/CHECK.md` (own exact computation for all cases, the pairs of ends, 25 stored ends). Both found it correct. One case is missing in Section 6.3 (c_16 = c_17 = c_18 = 0, stages 17 and 18 coupled to 16 only); its proof is in `../order18_35b/NOTES.md`, Section 4. Smaller omissions are closed in the checks.

**Target: no explicit Runge-Kutta method of order 18 has 35 stages, already for linear problems y' = M(t)y, over every field of characteristic 0. Then order 18 needs at least 36 stages** (best known method: 39).

**Status of this file when it was written** (item 3 has been done since, see above):
1. [P] Sections 2 to 6: a method with 35 stages would give a common zero of one of three explicit polynomial systems X1, X2, X3 over an extension of Q (or the reflected method would).
2. [X] X2 has no common zero (two formulations, Singular over Q). X1 and X3 have none if a certain polynomial q has degree 5 or 6.
3. **[M] only: X1 and X3 with deg q = 7 or 8 have no common zero modulo the primes tested** (Section 7). Emptiness modulo a prime does not imply emptiness over Q. Computations over Q were running when this was written.

The proof uses the dimensions of both ends and the polynomial K. It does not use a classification of the first eleven stages. Only order 18 is treated (Section 9).

Labels: [P] proved by hand here; [X] exact over Q; [M] modulo a prime; [N] numerical; [Q] quoted.
[SP] = `writeup/proof/short_proofs.tex`; [16b] = `../order16_29b/NOTES.md`; [G9], [G9b], [G12] = `../../growth9/`, `../../growth9b/`, `../../growth12/NOTES.md`; [C12] = `../../checks/growth12a/CHECK.md`.

## 1. Notation

As in [G12], [16b]. n = 35; A, C = diag(c_i), b, eta; E_k, F_k, hat-E_k, hat-F_k; d_k = dim F_k. V_k: polynomials of degree <= k that vanish at 0. J: integral from 0. Z = A^2-CA+AC.
R_k(m): rows on the stages 2..m orthogonal to F_k; they act on V_k. U_k(m): the f in V_k killed by R_k(m). K_k(m): the rows of R_k(m) that act as 0. T_k(s): columns of E_k that vanish on the stages 1..s. If all pivots of F_k are <= s ("F_k is exhausted at s"), T_k(s) and U_k(s) are isomorphic.
Q_1(S) = S+tS+JS for polynomials, S+CS+AS for columns. Q_2(v) = words of length <= 2 in J, t applied to v.
A prime ' marks the reflected method ("the other end"). **Stage i is the reflected stage 36-i.** So the stages 16, 17, 18, 19, 20 are the stages 20', 19', 18', 17', 16'.
*Columns and reflected rows:* a column x that vanishes on 1..s is a row of the reflected method on the stages <= 35-s. A' and C' act on it as A and 1-C.
e = e_35, the last unit column. (t^a)P: polynomials divisible by t^a.
*Exchange:* if a_(i+1,i) = 0, the stages i, i+1 can be exchanged. The result is again a method of order 18 with 35 stages, so everything that is proved for all such methods holds for it. Stages i > j are *coupled* if a_ij != 0.

## 2. What 35 stages force [P]

**2.1** d_9 >= 14 at the left end ([G9b], Theorem 1), and 35 >= dim E_9+dim hat-F_8 = 10+d_9+dim hat-F_8. If bA != b(1-C), then dim hat-F_5 >= 6 and dim hat-F_8 >= 12 [Q, as in [G9b], Section 6], so n >= 36. So bA = b(1-C) and the reflection applies. dim hat-F_8 >= 11, so everything is an equality. The same count for the reflected method gives **d_5, ..., d_9 = 5, 7, 9, 11, 14 at both ends**; dim E_7, E_8, E_9 = 17, 20, 24.
c_35 = 1, Ae = 0. E_9 = Ann(hat-F_8) contains e, and the polynomial of e is a nonzero multiple of K = tL(t), deg L = 8, L orthogonal to P_7 for the weight t(1-t) (as in `../order16_29/NOTES.md`, Proposition 1). **K has order 1 at 0.**

**2.2** The parts 4.1 to 4.5, (5.1) and the order of stage 16 in [G12] need only d_5, ..., d_9 = 5, 7, 9, 11, 14, not d_10 [Q, [C12], Sections 1 and 3; I reread them for this]. They give at each end:
- F_7, F_8 are exhausted at 11, 12, the stages 13 to 16 have the orders 8, 8, 9, 8. So **Piv F_9 = {2..14, 16}**. K_6(14) = 0, so K_7(15) = K_8(16) = K_9(17) = 0.
- T_5(11) = <v>, v has the polynomial v0, dim Q_2(v0) = 6, Zv = ZAv = ZCv = 0.
- R_7(11) = <psi>, whose kernel in V_7 is Q_2(v0). R_9(15) = <f1>, R_7(15) has the basis f1, g1, g2, l1, l2 with f1A = g1, f1C = x f1+g2, g1A = l1, g2A = l2, g2C = y g2+eta_0 l1, **x != y**, l1 a multiple of psi. So

    f1(C-x)(C-y) = eta_0 f1A^2.                                                                                  (2.1)

**2.3 Dimensions.** Ann(E_8) has dimension 15 and is contained in Ann(F_8) = hat-E_9. The weights of its rows are orthogonal to P_8, so they are multiples of the Legendre polynomial of degree 9, which is not 0 at 1. So the rows of Ann(E_8) that are 0 at stage 35 are exactly hat-F_9 (dimension 14). As in [16b], 2.2, for s <= 34: dim T_8(s) = 20-s+#(pivots of F'_9 that are > 35-s). With Piv F'_9 = {2..14,16}:

    s            15  16  17  18  19  20  21
    dim T_8(s)    5   4   3   2   1   1   0                                                                      (T)

So **T_8(19) = T_8(20) = <h>.** Each of the stages 16 to 19 reduces T_8 by one ("drop"), stage 20 does not, also after every admissible exchange.

**2.4 The column h** [P]. h restricted to the stages 21..34 is a row of the reflected method on the stages 2'..15', orthogonal to F'_9. So it is f1' up to a factor. Let h0 be the polynomial of h and M_k = int_0^1 h0 (1-t)^k dt, k <= 9. Then f1'(t^k) = const M_k for 1 <= k <= 9, and (2.1) for the other end, applied to t^j, j = 1..7, is

    k(k-1)(M_k-e1 M_(k-1)+e2 M_(k-2)) = eta' M_k,   k = 3..9,   e1 = x'+y', e2 = x'y'.                            (REC)

## 3. The planes T_7(15) and the relations (R3), (R4) [P]

s := x+y, G = (t-x)(t-y). o = Av, **u = A^2v, B = (C-x)(C-y)v**; o0, u0 the polynomials.

**Lemma 1.** *T_7(15) = <B,u>.* The space has dimension 7-5 = 2. B and u are independent (dim Q_2(v0) = 6), so it is enough that f1, g1, g2, l1, l2 kill G v0 and u0 = J^2v0. psi kills Q_2(v0). For w in Q_1(v0): f1(G w) = eta_0 const psi(w) = 0, f1(J^2w) = const psi(w) = 0, and t J^2w = J^2(tw+2Jw), so f1(J^2w), f1(tJ^2w), f1(t^2J^2v0) are 0. With J(Gv0) = G o0-(2t-s)u0+2Ju0 every value needed is of this form. QED

**Lemma 2.** *The six columns B, u, CB, Cu, AB, Au in T_8(15) (dimension 5) satisfy exactly one relation, and it contains CB. K_7(16) = 0 (so dim T_7(16) = 1).*
Proof. In a relation without CB let a' be the coefficient of B. G has at most a simple zero at 0, so G v0 has a lower order at 0 than u0, J(Gv0), tu0, Ju0: a' = 0. The rest is J of an element of Q_2(v0): all coefficients are 0. If K_7(16) != 0, then T_7(16) = <B,u>, and B, u, Cu, AB, Au are five independent columns in T_8(16), of dimension 4. QED

**Lemma 3.** *U_9(16) = Q_1(U_8(16)).* R_9(16) = <f1>. Let a functional ph on V_9 kill Q_1(U_8(16)). ph on V_8, phJ and ph t are annihilators of U_8(16), so they are the actions of rows r0, r1, r2 of R_8(16). r0A-r1 and r0C-r2 are in R_7(16) and act as 0, so r0A = r1, r0C = r2. ph(t^9) = 9 r1(t^8) = r2(t^8), so by (M9) of [G12] r0 is in R_9(16), and ph is a multiple of f1. QED

e is in T_9(16), which is isomorphic to U_9(16) (F_9 is exhausted at 16). **So e is a combination of words of length <= 1 in A, C applied to T_8(16), as a column.**

**Corollary 4.** *v0 has order 1 at 0, xy != 0, and u_16 != 0.* Of T_7(15)+C,A T_7(15) only B can have a polynomial of order 1. If U_8(16) were in t^2P, K would be in t^2P. So B has order 1. If u_16 = 0, then T_8(16) = <u,Cu,AB,Au> (B_16 != 0; all A-words are 0 at 16; by the relation CB is 0 at 16, so c_16 = 0), which is in t^2P. QED

With v0 = t+..., the terms of order 1 and 2 in the relation of Lemma 2 give, with numbers ka, b, rh (b no longer denotes the weights),

    (R3)   CB = 2AB+ka Cu-b u-rh Au.

It holds at all stages (F_8 is exhausted at 12). ZB = Zu = 0 (they are in F_9 and vanish on 1..16). So ACB = CAB-A^2B, ACu = CAu-A^2u, and A times (R3) is

    (R4)   3A^2B = CAB-ka CAu+b Au+(ka+rh) A^2u.

At a stage j write c = c_j, p = (Au)_j, r = (AB)_j, S_i = a_ji u_i. mu(c) = ka-b/c for c != 0.
*Uncoupled stage* (the stages 16..j-1 give nothing): cB_j = (ka c-b)u_j.
**(e)** *If j >= 17 is uncoupled, c_j = 0 and u_j = 0, then B_j = 0.* T_8(16) contains exactly one basis element nu = B-const u of order 1, and e contains nu with a coefficient != 0, because the other words have order >= 2. All other words are 0 at j, and e_j = 0.

## 4. The stages 16, 17, 18 if b != 0 [P]

z = c_16 != 0 (from (R3) and u_16 != 0), mu = mu(z), nu = B-mu u spans T_7(16). T_8(16) = <nu, (C-z)u, AB, Au>. sg := (2mu-rh)/z. (R3) gives

    c nu_j = 2(r-mu p)+z sg p+(b/z)(c-z)u_j.                                                                      (4.1)

**Single coupling (SC).** *Let j be a stage whose contributions come from uncoupled stages i with distinct nodes z_i != 0, u_i != 0, B_i = mu(z_i)u_i. Put w_i = S_i/z_i. (R4) and Zu = 0 give, for c != 0, sum w_iz_i = c sum w_i and sum w_iz_i^2 = c^2 sum w_i.* So r = mu(c)p.
 With at most two stages i, or with three and c one of the z_i: no coupling, or exactly one i, and c_j = z_i. With three and c not a z_i: all three are coupled or none. For c = 0: p = 0 and sum w_iz_i = sum w_iz_i^2 = 0; with at most two stages no coupling.

**Proposition 5.** *Up to exchanges the stages 16, 17, 18 have one of the types*
- *(O) pairwise uncoupled, with distinct nodes != 0, u != 0 at all three. T_8(18) = <AB,Au>.*
- *(A) 16, 17 coupled, c_16 = c_17 = z; 18 uncoupled to both, c_18 = z2 not 0 or z, u_18 != 0. T_8(18) = <a1,a2>, a1 = AB-mu Au, a2 = nu-sg Au-(b/(z z2))(C-z)u.*
- *(O'') 16, 17 uncoupled with distinct nodes, 18 coupled to exactly one of them, with the same node. An exchange of 16, 17 and then of 17, 18 turns it into (A).*
- *(Ch) chain: c_16 = c_17 = z, sg = 0, c_18 = w != z, a_(17,16), a_(18,17) != 0, nu_17 = 0, nu_18 != 0. T_8(18) contains A nu.*

Proof. *Stage 17 uncoupled.* By (e) and the drop c, u_17 != 0, and c != z by (4.1) and the drop. T_8(17) = <xi,AB,Au>, xi = nu-(b/(z c_17))(C-z)u. Stage 18 uncoupled: again c, u != 0, and xi_18 = -(b/(c z c_17))(c-z)(c-c_17)u_18 != 0: (O). Otherwise (SC): (O'').
*Stage 17 coupled,* p_17 = a != 0. (Zu)_17 = (z-c)a = 0, so c_17 = z, nu_17 = sg a. T_8(17) = <(C-z)u, AB-mu Au, nu-sg Au>. At 18 let S' = S_16+S_17 = p, D = (A^2u)_18 = a_(18,17)a. Zu = 0: D = (c-z)p. r = mu p+sg D, A^2B = mu D. (R4) becomes (c-z)sg D = 0.
 *D = 0:* (c-z)p = 0. p != 0 gives c = z, and all three columns are 0 at 18: no drop. So p = 0, the stage is uncoupled, c != z, and c, u_18 != 0 by (e): (A), with a2 from (4.1).
 *D != 0:* c != z, so sg = 0. A nu = AB-mu Au is sg D = 0 at 18. By (4.1) c nu_18 = (b/z)(c-z)u_18. The drop gives nu_18 != 0 (if c != 0, u_18 != 0; if c = 0, u_18 = 0 and nu_18 is the only entry left): (Ch). QED

**Stage 19 after (Ch).** Z nu = 0 gives (w-c_19)a_(19,18)nu_18 = 0. So *if 18, 19 are coupled, c_19 = c_18*. *If they are not coupled,* (A nu)_19 = 0, so **h is a multiple of A nu**, and nu_19 != 0 by (4.1) and the drop.
**Stage 19 after (A), if 18, 19 are not coupled.** Put D = a_(19,17)a. As above D = (c-z)S', (c-z)sg D = 0, (a1)_19 = sg D, so (a1)_19 = 0 and **h is a multiple of a1 = AB-mu Au**. a2 must drop, and c a2 = (z-c)sg p-(b/(z z2))(c-z)(c-z2)u at 19. So either 19 is uncoupled to 16, 17, 18, with c_19 not in {0,z,z2} and u_19 != 0; or (*chain*) 17, 19 are coupled, sg = 0, c_19 != z, nu_19 != 0.

## 5. b != 0 at both ends [P]

Types at the two ends: (this end, other end); the other end concerns the stages 20, 19, 18 in this order. A statement about a pair also covers the pair with the ends exchanged.

**(O,O').** 18, 19, 20 are pairwise uncoupled with distinct nodes. Stage 19 must drop <AB,Au>, so by (SC) it is coupled to exactly one i in {16,17}, c_19 = z_i, h = AB-mu(z_i)Au. At 20 the contributions come from 16, 17 only. If it is coupled to j, then h_20 = (mu(z_j)-mu(z_i))S_j = 0 gives j = i and c_20 = c_19, a contradiction. So 20 is uncoupled to 16..19. Exchange 19 and 20: the new stage 19 does not drop <AB,Au>. Contradiction.

**(A,O').** By Section 4, 19 is uncoupled to 16, 17, or 17, 19 are coupled with c_19 != c_17. By (SC) at the other end (it must drop at 19' = 17, and 17 is uncoupled to 18), 17 is coupled to exactly one of 19, 20, with the same node. So 17, 19 are not coupled, 17, 20 are, and c_20 = z. Then (A^2u)_20 = a_(20,17)p_17 != 0, but Zu = 0 gives (A^2u)_20 = (c_20-z)(S_16+S_17) = 0 (18, 19 give nothing). Contradiction.

**(A,A').** 19, 20 are coupled, c_19 = c_20, 18 is uncoupled to 16, 17, 19, 20. h = a1 = AB-mu Au.
 *19 uncoupled to 16, 17:* by Section 4 for the other end 17 is uncoupled to 19, 20 (a chain would need 17, 19 coupled). Zu = 0 at 20: (z-c_20)S_16 = 0, so S_16 = 0, since c_20 = c_19 != z. So h_20 = (mu(c_19)-mu(z))S_19 != 0. Contradiction.
 *Chain:* sg = 0, nu_16 = nu_17 = 0, nu_19 != 0, so h_20 = (A nu)_20 = a_(20,19)nu_19 != 0. Contradiction.

**(A,Ch').** The other end has the chain 20, 19, 18. 17 = 19' is uncoupled to 18, so h' = A'nu' and nu' != 0 at 17. 16 = 20' is coupled to 17 and not to 18, so (A'nu')_20' != 0. But h' vanishes at 20'. Contradiction.

**(Ch,Ch').** 18, 19 are coupled (chain of the other end), so c_19 = c_18 by Section 4, but the other end requires c_18 != c_19. Contradiction.

**(O''), reductions.** *Other end (O''):* exchange 19, 20 if necessary, so that 18 is coupled to 20 and not to 19; then exchange 18, 19. The other end now has type (A'). This end has some type. (O,A'), (A,A'), (Ch,A') are excluded. If this end has type (O''), the same two exchanges at this end give type (A) here, and the stages 20, 19 remain coupled, so the other end has type (A') or (Ch'). Excluded.
 *This end (O''), other end (O') or (Ch'):* make this end (A). In the first case 19, 20 stay uncoupled, so the other end is (O') or (O''); in the second case they stay coupled, so it is (A') or (Ch'). All are excluded.

**(O,Ch').** This is the only pair left, with its reflection (Ch,O'). c_19 = c_20 =: c, c != c_18, the pairs 18, 19 and 19, 20 are coupled. By (SC), since 18 is coupled to 19 and c_18 != c: 19 is coupled to 16, 17 and 18, and c is not one of their nodes.
 *c = 0:* p_19 = 0, r_19 != 0, so h = Au. At 20: A^2u = 0, A^2B = a_(20,19)r_19 != 0, and (R4) is 3A^2B = b p_20 = b h_20 = 0. Contradiction.
 *c != 0:* p_19 != 0, r_19 = mu(c)p_19, h = AB-mu(c)Au. At 20 r = mu(c)p, A^2B = mu(c)A^2u, A^2u = a_(20,19)p_19 != 0, and (R4) gives 3mu(c) = ka+rh. So with nu_c = B-mu(c)u

    h = A nu_c,   C nu_c = 2A nu_c+(b/c)((C-c)u+Au).                                                              (X1)

 These equations and (REC) have no common solution: Section 7.

## 6. b = 0 at one end [P]

Let b = 0 at this end; the other end is arbitrary. **nu := B-ka u**, om := 2ka-rh. (R3), (R4) are

    C nu = 2A nu+om Au,      CA nu = 3A^2 nu+om A^2u.                                                             (6.1)

om != 0: otherwise C nu = 2A nu and Z nu = 0, which is impossible ([16b], (Mo)). Zu = Z nu = 0.
*Uncoupled stage:* c nu = 0. If c = 0, e_j = 0 gives nu_j = ta u_j with one number ta for all uncoupled stages with node 0 (including stage 16 if c_16 = 0). u_j = 0 gives nu_j = 0, so an uncoupled stage that drops has u_j != 0.

**6.1 Two forms of h are excluded by computation (Section 7):  (X2) h = A nu;   (X3) h = (C-c)nu for a number c.** This holds for the other end too, if b' = 0.

**6.2 Type I: 16, 17 uncoupled, distinct nodes, nu = 0 at both. Then h has the form (X2) or (X3).** T_8(17) = <nu, A nu, Au>, (A nu)_18 = 0, c_18 nu_18 = om p_18.
 *p_18 != 0:* c = c_18 != 0, nu_18 != 0, T_8(18) = <A nu, (C-c)nu>. Z nu = 0 at 19: (c-c_19)a_(19,18)nu_18 = 0. If 18, 19 are coupled, c_19 = c, so (C-c)nu is 0 at 19 and is h. Otherwise (A nu)_19 = 0 and h = A nu.
 *p_18 = 0:* nu_18 != 0 (drop), so c_18 = 0, and T_8(18) = <A nu,Au>. If 18, 19 are coupled, c_19 = 0 by Z nu = 0, and C nu, which is in T_8(18), is 0 at 19: h = C nu. Otherwise h = A nu. QED

**6.3 The other types.** **[One case is missing here; see the beginning of this file.]** Two uncoupled stages with distinct nodes and nu = 0 can be moved to 16, 17 in all cases except the following, where ta != 0.
 (Stage 17 coupled to 16 gives c_17 = c_16 by Zu = 0. If c_16 = z != 0, then nu_17 = om p_17/z, and at 18 Z nu = 0, (6.1), Zu = 0 and the drop give: 18 is uncoupled to 16, 17 and c_18 != z. If c_16 = 0, then (6.1) at 17 gives ta = -om/2; write nu-ta u = sg p at 17.
 Stage 17 uncoupled gives c_17 != c_16. If one of the nodes is 0 and ta != 0, let S_0, S_z be the contributions at 18: Z nu = 0 and Zu = 0 give c S_0 = 0, (z-c)S_z = 0.)
- **(V1)** P1, P2 coupled, node z != 0; Q uncoupled to them, node 0, nu_Q = ta u_Q.
- **(V2)** Q1, Q2 coupled, node 0, ta = -om/2; P uncoupled to them, node z != 0, nu_P = 0, u_P != 0.
- **(V3)** c_16 = c_17 = 0, coupled, ta = -om/2, sg = 0; 18 coupled to 17, node w != 0, nu_18 = 0, u_18 != 0.

 **Stage R = 19 in these cases.** S: contributions; D = the contribution of P2 (Q2) to (A^2u)_19.
 *(V1):* T_8(18) = <A nu,y2>. (A nu)_19 = (om/z)D+ta S_Q, c A nu = om D, D = (c-z)(S_P1+S_P2)+c S_Q. Either A nu = 0 at 19, so h = A nu (X2); or (V1b) c = 0 and 19 is coupled to Q only; or (V1c) c is not 0 or z, and 19 is coupled to P2 and Q.
 *(V2):* T_8(18) contains C nu. If (C nu)_19 = 0, h = C nu (X3). Otherwise c != 0. Z nu = 0, Zu = 0: ta(c-z)S_P = c sg D, and c nu_19 = 2sg D-2ta S_P. So S_P != 0, and either (V2b) c = z; or (V2c) c is not 0 or z, sg != 0 and 19 is coupled to Q2 and P.
 *(V3):* T_8(18) contains C nu. Either h = C nu (X3), or (V3b) c = w and 19 is coupled to 18 (Z nu = 0 and Zu = 0 give (c-w)S_18 = 0, and c nu_19 = -2ta S_18).

**6.4 (V1b), (V2b), (V3b) are impossible.** Let the stage 18 be Q, P, 18 in the three cases. Then 18, 19 are coupled and c_18 = c_19. At the other end 19 = 17', 18 = 18'. If 19, 20 were coupled, then c_19 = c_20, and by Proposition 5 and 6.3 for the other end 18 would be uncoupled to 19 or have another node. So 19, 20 are uncoupled, c_20 != c_19, and 18, 20 are uncoupled ((SC) if b' != 0; Zu' = 0 at 18' if b' = 0).
 Exchange 19 and 20. The old stage 20 is now 19, so 6.3 applies to it: h has the form (X2) or (X3), or its node is c_18 (V1b, V2b, V3b), or it is coupled to 18 (V1b, V1c, V2b, V2c). The last two are not the case. QED

**6.5 (V1c), (V2c) are impossible.** Let 16, 17 be the coupled pair and 18 = Q (P). 18, 19 are coupled and c_18 != c_19; 16, 17 are uncoupled to 18.
 *19, 20 uncoupled:* b' != 0 would give c_18 = c_19 or c_18 = c_20 with a single coupling ((SC)), so c_18 = c_19: no. b' = 0: by 6.3 the other end has type I (with ta' != 0 and a node 0' at 19 or 20 the coupled stages have equal nodes), excluded by 6.2 and 6.1.
 *19, 20 coupled:* the other end has the type (Ch') (b' != 0) or (V3') (b' = 0). 17 = 19' is uncoupled to 18. (Ch'): the contradiction of (A,Ch') in Section 5, which uses only that 16, 17 are coupled and 18 is uncoupled to both. (V3'): (V3b') is not the case, so h' = C'nu', excluded by 6.1. QED

So if b = 0 at one end, h or h' has the form (X2) or (X3).

## 7. The three systems

Notation: N = J nu0, q = J u0 = J^3v0 (order 4, degree 5 to 8; degree 4 would make v0 a monomial), G = t^2-s t+g. nu0 = G v0-m u0 with m = mu(c) or ka. N is scaled to t^2+..., which is possible because nu0 has order 1 (Corollary 4).
- **X1** (b != 0): r = (b/c)q:  tN'-2N = r+(t-c)r',  (b/c)N' = G r'''-mu r',  h0 = N.
- **X2, X3** (b = 0): r = om q:  tN'-2N = r,  om N' = G r'''-ka r',  h0 = N (X2) or (t-c)N' (X3).

Together with (REC) for h0. The only inequality used is r != 0 (r_4 != 0). Conditions such as x != y, x' != y', the opening, f1(K) = 0 and 3mu = ka+rh beyond its use in the first line are not needed.
*Count:* X1 has 3 free parameters and 4 conditions, X2 has 2 and 4, X3 has 3 and 4.
**Case D = deg q.** The two equations for t^D give m = (D-1)(D-2)-(number) f, f = b/c or om. This is inserted (`normal.py`, option deg).

| system | deg q = 5 | 6 | 7 | 8 |
|---|---|---|---|---|
| X1 | empty over Q [X] | empty over Q [X] | empty mod p [M] | empty mod p [M] |
| X2 | empty over Q [X] | empty over Q [X] | empty over Q [X] | empty over Q [X] |
| X3 | empty over Q [X] | empty over Q [X] | empty mod p [M] | empty mod p [M] |

[X]: Singular 4.4.1, `slimgb` in characteristic 0, the basis is {1} (`logs/singular_Q.log`). X2 was also done in the second formulation, `systems.py` (without the split by the degree, with inverses of g and s^2-4g; 361 s).
[M]: msolve modulo 1073741827 and 1073741789 (`logs/normal_mod.log`), Singular modulo 32003 (`logs/singular_mod.log`), and `systems.py` with msolve modulo 1073741827 and Singular modulo 32003.
*Controls:* X2 without the last two equations of (REC) has 228 solutions modulo 1073741827, counted with multiplicity, in both formulations, which were written separately. Without r_4 != 0 the systems have the degenerate zeros r = 0. The analogous controls for X1 and X3 did not finish in 40 s.

## 8. Tests

- **Stored methods [N]** (`stored35.py`, `logs/stored35.log`, 110 digits): the right ends of five methods of orders 20 to 23 with d_5..d_9 = 5, 7, 9, 11, 14. Lemma 1, (R3) with the coefficient 2 of AB, (R4), ZB = Zu = 0, Piv F_9 = {2..14,16} and dim T_7(16) = 1 hold with relative residuals below 1e-58.
 **The types of Proposition 5 occur:** four ends have type (O'') (18 coupled to 16 only, c_18 = c_16), and one (order 23) has type (O) with stage 19 coupled to 16, 17 and 18, as (SC) says. So the local statements describe existing ends and do not exclude them.
 What fails for these methods: T_8(15..21) has the dimensions 5, 4, 3, 2, 1, **0**, 0. With 35 stages T_8(20) != 0, and h is at the same time the row f1' of the other end. The proof uses this in every case.
- Orders 12 and 13 have no end with d_9 = 14 to which these statements apply (E_8 has no unique polynomials there), so they are not a control.
- (Ch), (V1) to (V3) and b = 0 do not occur in the five ends (b != 0 in all). These cases rest on the proof by hand.

## 9. What follows, and what does not

- If X1 and X3 are empty over Q for deg q = 7, 8 and the proof by hand is correct, order 18 needs at least **36** stages. Until then nothing changes. No other order is treated.
- For p = 20 with 42 stages the count is 11+17+14 with d_9 = 14, d_10 = 17. The structure of the stages 17 to 20 with d_10 = 17 would be needed, and the column in the last T_9 is a row of order 10 of the other end, which has no normal form like (2.1) yet. Sections 3 and 4 hold there as they stand, except where K or (T) is used.

## 10. For a checker

1. 2.3 (the table (T), in particular dim T_8(20) = 1) and 2.4 ((REC)).
2. Lemma 3 and Corollary 4: K is used only there, in (e), and for e_j = 0 at uncoupled stages with node 0.
3. Proposition 5 and the list of pairs in Section 5, in particular the exchanges for (O'').
4. Section 6.3: is the list (V1) to (V3) complete? This part is the least tested.
5. Section 7: that the equations in `normal.py` are (X1), (X2), (X3) with (REC).
6. That [G12], 4.1 to 4.5, (5.1) and the order of stage 16 do not use d_10 = 16 or p >= 20.

## 11. Programs

Laptop, one thread, each under 1 minute; Singular on the workstation.

    python3 normal.py X1 1073741827 msolve sat=1 > F; msolve -t 1 -g 2 -f F -o G; python3 dim.py G        logs/normal_mod.log     (also X2, X3, other primes, drop=2)
    python3 normal.py X1 0 sat=1 deg=8 > F; Singular -q F                                                 logs/singular_Q.log     (X1, X2, X3; deg=5..8; P = 0 means Q)
    python3 systems.py X1 msolve 1073741827 > F   or   python3 systems.py X1 singular 0 > F               second formulation
    python3 stored35.py FILE                                                                              logs/stored35.log

**What is left to run:** `X1 0 sat=1 deg=7`, `X1 0 sat=1 deg=8`, `X3 0 sat=1 deg=7`, `X3 0 sat=1 deg=8` over Q (or any other certificate that 1 is in the ideal). The files are in `~/rk_order18_35` on the workstation (`X1d7.sing`, ...; the logs have the same names; `pids.txt`). `X1.sing` there is X1 for all degrees in the second formulation.
A certificate could also be found by computing the cofactors modulo several primes, rational reconstruction, and an exact check of the identity.

**Failed or not useful:** scaling r_D = 1 instead of N = t^2+... (then zeros with r_4 = 0 or N of order > 2 appear, which have to be removed again); elimination of q5..q8 (higher degrees, much slower); adding the conditions that psi' kills Q_2(v0') (larger matrices); one system for h = J(G v0-mu u0) with free mu (no result in 50 s).
A first version of Section 5 treated T_9(15) instead of T_9(16); then the column of F_9 with the pivot 16 has to be added to the words, and the argument for e_j = 0 is incomplete. Lemma 3 avoids this.
