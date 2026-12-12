# d_10 >= 17 at every end

Date: 2026-12-08. One AI agent. Not peer reviewed, not formalized.

**Current status (2026-12-12):** "No change at the other orders up to 100" (Status) refers to the theorems of this note; later work raised the bounds at orders 46 to 56 and 64 to 100 (FINDINGS 173, `../growth13/`; FINDINGS 205, `../h1_lemmaIprime/`). Current values: `../../figures/lower_bounds.txt`.

**Checked twice, separately:** `../checks/growth12a/CHECK.md` (line by line) and `../checks/growth12b/CHECK.md` (own derivation of Section 3, recomputation of the rest, new searches modulo primes). Both theorems and the bounds are correct. Both checkers found that the formula for m2 in (5.1), case (S2), is not the one of [G9] that is quoted; it is true, and both proved it in the same way. Other omissions are closed there too. The places are marked **[corrected]** below.

**Status.** d_k = dim F_k. Tableaux with the fewest stages for their order, every field of characteristic 0.
- **Theorem 1 [P]:** *d_10 >= 17 at every end if p >= 20.* By hand, given the quoted results.
- **Theorem 2 [P]:** *d_10 >= d_8+5 at every end if p >= 18* (no growth 2, 2 at k = 8; before: k >= 9). It settles all ends with d_8 >= 12.
- **Bounds that follow [X]** (`count12.py`): **42, 46, 48** at orders 20, 21, 22 (before 41, 44, 47); **54, 58, 60** at 24, 25, 26 (53, 56, 59); **66, 70, 72** at 28, 29, 30 (65, 68, 71). No change at the other orders up to 100.
- Openings modulo small primes (Section 6) agree with the proof in all details that they can show.

Labels: [P] by hand here; [X] exact; [M] modulo a prime; [Q] quoted (checked elsewhere).
[G9], [G9b], [G10], [G11] = `../growth9/`, `../growth9b/`, `../growth10/`, `../growth11/NOTES.md`; [C10], [C11] = `../checks/growth10/CHECK.md`, `../checks/growth11a/CHECK.md`; [16b] = `../one_more/order16_29b/NOTES.md`; [S2] = `../superlinear/step_two/NOTES.md`.

## 1. Cases

d_9 >= 14 and steps >= 2 give d_9 = 14 if d_10 = 16. The sequences d_5, ..., d_10 that the known theorems allow:

| | d_5 ... d_10 | excluded in |
|---|---|---|
| A | 5 7 9 11 14 16 | Sections 4, 5 (p >= 20) |
| B | 5 7 9 12 14 16 | Section 3 |
| C | 5 7 10 12 14 16 | Section 3 |
| D | 5 8 10 12 14 16 | Section 3 |
| E | 6 8 10 12 14 16 | Section 3 |

## 2. Notation and tools

R_k(m), K_k(m), U_k(m), T_k(m) (columns of E_k that vanish on 1..m), V_k, J, t, Q_j, Z = A^2-CA+AC, orders, "exhausted": [G9b], [16b]. u_k(m) = dim U_k(m). A row in R_k acts on V_k; S, T denote the action of A, C on functionals: (fS)(w) = f(Jw), (fT)(w) = f(tw).
e_j: coefficient of t^j. I_m(X): m-fold integral up to X; I_mS = I_(m+1), I_mT = X I_m-m I_(m+1).
- (F) K_(k-1)(m-1) = 0 implies K_k(m) = 0. (Inj) K_(k-1)(m) = 0 implies that A is injective on R_k(m). (K0), (D) as in [G9b]: r(C-c_i) is 0 at all stages with the node c_i if r ends at i.
- (Z) r in R_k(m), rA = L, r(C-c_m) = s: rZ = L(C-c_m)+(L-s)A is in R_(k-2)(m-1) and acts as 0. So it is 0 if K_(k-2)(m-1) = 0.
- (L1), (L2) of [G9b]; Lemma 3 (a), (b) and Proposition 4 of [G9]. *Special plane*: the form of Lemma 3 (a), JU = <z1,z2>, tz1' = az1-gz2, (t-X)z2' = -g'z1, X != 0, 2 <= a < n. (z1,z2) is not 0 at any xi != 0 ([G10], Section 6).
- (M9) *If r in R_j(m) has rA, rC in R_j(m), then r is in R_(j+1)(m) iff (j+1)(rA)(t^j) = (rC)(t^j).* (F_(j+1) = F_j+AF_j+CF_j+one column, lem:growth.)

**Lemma 3 [P].** *Let U be a special plane without monomials, d and D its lowest order and degree, N = D-d-1 >= 1. Let F be a functional that kills Q_2(U), with F(T-x)(T-x') = ka FS^2 on t^d, ..., t^D and x != x'. Then F is 0 on t^d, ..., t^(D+2), and all words FS^iT^j with i+j <= 2 are 0 on t^d..t^D.*
Proof. The functionals on <t^d..t^D> that kill U are the combinations of I_2(X), ..., I_(N+1)(X) ([C11], Section 3). If f and fS both have this form, then on the N+1 points d+1..D a combination of I_2..I_(N+1) equals one of I_1..I_N. I_1, ..., I_(N+1) are independent there (a relation is a polynomial of degree <= N in the index). So f has no I_(N+1), and this holds on t^d..t^(D+1). Twice: F = sum of al_m I_m, 2 <= m <= N-1, on t^d..t^(D+2).
The relation holds at N+2 points, where I_2..I_(N+1) are independent. Let m be the smallest index with al_m != 0. The coefficient of I_m gives X in {x,x'}; let x'' be the other number. The coefficient of I_(m+1) is -m(X-x'')al_m = 0. Contradiction. QED (`planes12.py`.)

**Lemma 4 [P] (chi A = rho psi).** *Let psi, chi be rows of order exactly k with la(psi) < la(chi), faithful in R_(k-1), w the node of chi. Let chi A = rho psi (rho != 0), psi C = h psi+mu' psi A and chi C = w chi+a1 psi+a2 psi A. Let P_n = psi(t^n), and let j0 be the first n with P_n != 0. If h != 0 and j0 <= k-2, this is impossible.*
Proof. chi(t^(n+1)) = (n+1)rho P_n and (n+1-mu')P_(n+1) = (n+1)h P_n. Insert this in the third equation and divide by P_n: for max(2,j0) <= n <= k-1 one gets rho[(n+1)-w(n-mu')/h] = a1+a2 h/(n+1-mu'), a polynomial of degree 2 in n with leading coefficient rho(1-w/h) after multiplication.
If three values n occur, w = h, a2 = 0. If only two occur (j0 = k-2), the equation for n = j0-1 gives a2 = 0, and the two equations give w = h. The node of psi at its last stage is h = w, so a1 = 0 by (D) (in the second case a1 = (j0+1)rho, a contradiction). So mu' = -1, chi C = w chi, chi A = rho psi. The equation of (M9) is then the equation psi C = w psi-psi A at t^(k-1), so chi has order >= k+1. Contradiction. QED

## 3. Theorem 2: growth 2, 2 at k = 8

Notation of [G10] with k = 8: two alpha (order 8), two beta (order 9), all others rho (order >= 10). x = u_8, b = u_9-u_8, s8 = first stage with K_8 != 0. Start x = 8, end x = 0.
**Facts for s8 [P], as in [C10], Lemma 6':** *if s8 is a rho, then (Q6) holds for all rows of R_10(s8) and A is injective on R_10(s8)*, because rZ is in R_8(s8-1). Consequences:
- (a) *One beta before s8, s8 a rho: dim R_9(s8) <= 2.* The proof of Lemma 3 of [S2] applies.
- (b) *One alpha, one beta, nothing else before s8, and s8 = rho is impossible:* rho A = s1 (scaled), and (Z), (D) give rho C = c rho, s1C = cs1-s1A. c = 0 would make s1 act as 0. So the three rows act as I_0(c), I_1(c), I_2(c), which are independent on V_8; but K_8(s8) != 0.
- (c) *Both alpha, both beta before s8: dim R_8(s8) <= 7* ([C10], Lemma 6').

Cases (r = number of rows of R_8(s8-1), so x(s8) = 8-r if s8 is down or old):
1. *K_8 = 0 always:* at most 7 rows. No.
2. *Both alpha before s8.* Then s8 is down, b = 2, x <= 4 ([G10], Lemma 4), r >= 4. No beta before: r = 2. One beta: r <= 4 by (Q2), so x = 4, so F_10 is not exhausted ([G10], Lemma 5), so s8 is a rho, against (a).
 Both beta: x <= 2, r >= 6, and by (c) **r = 6, x = 2**.
3. *One alpha.* r <= 3. s8 an old alpha: x <= 4, no. s8 down: b = 1, then at most one new stage, then the second alpha (if it is old, at most one more). If new, at most 4 more, and only 2 if F_10 is exhausted. x = 8-r >= 5, so the second beta comes later and s8 is a rho, r >= 2. r = 2 is (b), r = 3 contradicts (a) (with two beta before s8, F_10 is exhausted).
4. *No alpha:* s8 is an old alpha, x <= 1+1+4.

**The remaining case: r = 6, s8 = rho, U = U_8(s8) a plane, dim U_9(s8) = 4, F_10 exhausted.** U is a special plane without monomials (Lemma 3 (a), Lemma 1 of [G9]). In the notation of [G10], Lemma 6:
*e0 = 1:* rows that act as I_0(xi), I_1(xi), xi != 0, kill U; so JU vanishes at xi. Contradiction.
*e0 = 0, q = 3: the form (4.3) of [G10] holds.* Its proof needs that no g != 0 in G = R_9(M) = <psi,chi> has gA in G. If dim K1 = 2 is reached before s8, this follows from the injectivity of A on R_9(s8-1).
 Otherwise two rows f1, f3 before s8 have f3A = f1+(G), f1A in G. This is (S2) of [G9], Proposition 4: f1A = psi, f3A = f1+chi, f1(C-y) = mu psi+(y-w)chi, y != w. If gA is in G, then chi'A = rho psi for chi' = chi+const psi, and (1), (2) there have the form required in Lemma 4 with k = 9.
 Lemma 4 excludes j0 <= 7, h != 0. *j0 = 8:* f1 and chi' both act on V_8 as multiples of e_1, against K_8(s8-1) = 0. *j0 = 9:* psi acts as 0 on V_8.
 *h = 0:* psi = p1 e_1+p e_(n0), n0 >= 2, p != 0 (otherwise psi A acts as 0). If n0 <= 7, the equation at n0+1 gives w = 0, and at n0 it gives a1 != 0; but (D) gives a1 = 0. n0 = 8, 9: the equations for n = 1, 2 give w = 0 or chi' = 0 on V_8, and w = 0 gives the same contradiction (a1 = 9 rho or 2 rho).
*(4.3):* F = f3-bf2 satisfies FS = f1, F(T-x) = const f2, F(T-x)(T-x') = ka FS^2 on V_8, x != x' ([G10], (6.1); for v = 0, ka = 0 and the same holds). F is in R_10(s8), so it kills Q_2(U). By Lemma 3 F is 0 on t^d..t^(D+2).
 All rows of R_8(s8) are FS^iT^j, i+j <= 3. Those with i+j <= 2 are 0 on t^d..t^D. FS^3 and FTS^2 can be nonzero there only at t^D; they kill U, which has an element of degree D, so they are 0 there too. But R_8(s8) acts as the annihilator of U, which contains I_2(X) on t^d..t^D. **Contradiction. QED**
Range: 2(k+1) = 18 <= p, for both ends and all types of [G10].

## 4. Case A, the stages 12 to 17

d_5, ..., d_10 = 5, 7, 9, 11, 14, 16, p >= 20. There are three stages of order 8, two of order 9; after that all orders are >= 10.

**4.1 Stage 12 [Q], one case new.** The parts of [G9b] before (P5) use only d_5, ..., d_8. So F_7 is exhausted at 11, F_8 at 12, K_5(10) = 0, K_6(11) = K_6(12) = 0, R_7(11) = <psi>, R_7(12) = <psi,chi> =: M, chi ends at 12, w := c_12. The orders 6, 6, 7, 7 come in this order, or (*special gamma*) 6, 7, 6, 7 with r_9, r_10 = I_1(x), I_0(x), x != 0.
*The case [G9b], 4.1 (opening II, gamma, q_9 = 0) is empty:* there R_7(11) acts on V_7 = Q_3(q) through the nodes 0 and z. The functional of the node 0 is 1 on q and 0 on all other words; since q'(0) != 0, it is e_1. So some row r != 0 in R_7(11) has rA acting as 0, rA = 0 (K_6(10) = 0), against (Inj).

**4.2 K_6(13) = 0.** Otherwise U = U_6(12) = U_6(13) is killed, with Q_1(U), by R_7(13) (three rows, faithful), so dim Q_1(U) <= 4, and U is a special plane without monomials (F_8 is exhausted at 12).
- *Type A, K_5(11) != 0.* U_5(11) = <v0>, and dim Q_2(v0) = 6 ([16b], Lemma 4; needs only F_7, F_8 exhausted at 11, 12). v_12 != 0 for its column v (otherwise stage 12 has no effect on U_6(11) = <v0,tv0,Jv0> and K_6(12) != 0). So U = <(t-w)v0,Jv0>, and (t-w)v0, t(t-w)v0, Jv0, tJv0, J^2v0 are five independent elements of Q_1(U). Contradiction.
- *Type B, K_5(11) = 0, orders 6, 6, 7, 7.* Level 1 and (P) of [G9], Proposition 4, with k = 6, apply to psi, chi, and g in R_8(13): all gZ = 0. By the computation (5.1) below (one level lower) gA, g(C-x) span M modulo lower rows and g(T-x)(T-y) = eta gS^2 on V_6, x != y, and R_6(13) is spanned by g, gS, gT, gS^2, gTS. g kills Q_2(U). By Lemma 3 all rows of R_6(13) are 0 on t^d..t^D, but I_2(X) is there. Contradiction.
- *Type B, special gamma.* r_9 acts as I_1(x) and kills U: JU vanishes at x. Contradiction.

**4.3 Type A holds.** Let K_5(11) = 0. Stages 13, 14 have order 8 ([G9], Proposition 5, first step). *Orders 6, 6, 7, 7:* Proposition 4 of [G9] with k = 6 (K_5(b3) = 0 with b3 = 11, K_6(13) = 0, b5 = 13, b6 = 14). Contradiction.
 *Special gamma:* psi = I_0(x), psi A = r_9 = I_1(x), psi C = x psi, c_10 = x != 0. Consider (S1) and (S2) of Proposition 4 for the stages 13, 14 (K_6(13) = 0).
 In (S1) one of the l_i is psi (scaled), with node y, and (1) is (x-y)psi+(1-mu1)psi A = mu2 chi A, where m = mu1 psi+mu2 chi. mu2 = 0 would give y = x, m = psi, against (D) at stage 10. In (S2) (1) has the same form with mu2 = y-w != 0.
 So chi'' = chi+const psi has chi''A = rho psi, and rho != 0 by (Inj). So chi'' acts as rho f'(x)+ka f'(0).
 The equation for the other l_i (S1), or (2) (S2), says that chi''(C-w) is a combination of psi and psi A. As a functional it is rho(x-w)f'(x)+rho f(x)-w ka f'(0). f'(x), f(x), (Jf)(x), f'(0) are independent on V_6. So w = x, ka = 0, and chi''(C-x) = rho psi (K_6(11) = 0). But psi is not 0 at stage 10, whose node is x = w, against (D).

So from here on: U_5(11) = <v0>, column v, Zv = 0, dim Q_2(v0) = 6, v_12 != 0. psi kills Q_2(v0) and Q_2(v0) is its kernel in V_7.

**4.4 K_6(14) = 0.** T_6(12) = <e,om>, e = (C-w)v, om = Av. Let p = c_13.
*a_(13,12) = 0:* om_13 = 0, so e_13 != 0, p != w, T_6(13) = <om>. If K_6(14) != 0, then om_14 = 0, and A om is 0 at 14, so (C-p)e must be nonzero at 14 (K_7(14) = 0): c_14 is not p or w. But (S1) of [G9] requires that one of c_13, c_14 is w (entries at 12), and (S2) that c_13 = c_14. Contradiction.
*a_(13,12) != 0:* (Zv)_13 = 0 gives p = w, T_6(13) = <e>, T_7(13) = <e,Ce,(C-w)om,A om>. Let u = A om. ZAv = 0 and Zv = 0 at 14 give (w-c_14)u_14 = 0 and u_14 = (c_14-w)om_14, so u_14 = 0. If c_14 = w, all four columns are 0 at 14, against K_7(14) = 0. So c_14 != w, then om_14 = 0, so v_14 != 0 and e_14 != 0.
**So K_6(14) = K_7(15) = K_8(16) = K_9(17) = 0.**

**4.5 Stage 15 has order 9.** Suppose g3 in R_8(15) ends at 15 and has order 8. g3Z = 0. A is injective on R_8(15).
*(S1)* g_iA = l_i, g_i(C-y_i) = m_i, l_i a basis of M, y_1 != y_2. As in Proposition 4, g3A = g_i (after subtracting), c_15 = y_i, g3(C-y_i) = b g_j+m3, j != i, m3 in M, and m_i+l_i-b l_j = m3A. If m3 = 0, the equation of (M9) for g3 at t^8 is, after division by 8, the equation g_i(C-y_i) = b l_j-l_i at t^7. So g3 has order >= 9.
*(S2)* g1A = psi, g2A = g1+chi. The part of g3A with g2 is 0 (otherwise c_15 = y, and g3(C-y) contains g2, against (D) at 14). So g3A = chi, c_15 = w, g3(C-w) = b1 g1+m3, and comparison with (2) gives (b1+1+mu)psi = (m2-m3)A. If m2 = m3, f = g2-g3 satisfies fA = g1, fC = wf+(1+mu)g1+(y-w)g2, and (M9) for f at t^8 is the equation for g1C at t^7. So f has order >= 9, and it ends at 15.
*Otherwise* some m != 0 in M has mA in M; it ends at 12, so chi'A = rho psi, chi' = chi+const psi. The equations (1), (2) of [G9] have the form required in Lemma 4 (k = 7). For h != 0, j0 <= 5 this is a contradiction (R_8(12) = 0).
 The other psi are excluded by v0. *j0 = 6:* psi = P_6e_6+P_7e_7 kills tv0 and t^2v0, so v0 has degree <= 3 and Q_2(v0) degree <= 5: dimension < 6. *psi = e_7:* acts as 0 on V_6.
 *h = 0:* psi = p1 e_1+p e_(n0), n0 >= 2, p != 0. n0 <= 5: w = 0 and a1 != 0, against (D), as in Section 3. n0 = 6: psi(tv0) = psi(t^2v0) = 0 give degree <= 3 as for j0 = 6.
 n0 = 7: psi(t^2v0) = 0 gives that v0 has degree <= 4, so Q_2(v0) is in V_6. psi acts on V_6 as p1 e_1, so p1 != 0 (K_6(11) = 0), and psi(v0) = 0 gives that v0 has order >= 2. So Q_2(v0) is in <t^2..t^6>, of dimension 5. Contradiction.
So stage 15 has order >= 9, and exactly 9 (R_9(14) = 0). Its row is f1.

**(5.1) Normal form.** By [G9], Proposition 4, (P) (K_6(13) = 0, f1Z = 0), after scaling

    f1A = g1, f1C = x f1+g2, g1A = l1, g2A = l2, g2C = y g2+eta l1,   x != y,   f1, g1, g2, l1, l2 a basis of R_7(15).

(S1): f1A = g_i = g1, x = y_1, f1(C-x) = si g2; si = 0 gives g1(C-x) = -l1 and l1C = x l1-2l1A, so l1 has the node x at its last stage, against (D). With si = 1, g1(C-x) = l2-l1. Exactly one of l1, l2 has a chi-part, and the corresponding node is w. If it were l1, then x = w and l2-l1 is not 0 at 12, against (D). So l1 is a multiple of psi, y = w, and g2(C-w) is 0 at 12, so it is a multiple of l1.
(S2): x = w, f1C = wf1+si1 g1+(y-w)g2'; put g2 = si1 g1+(y-w)g2', l1 = psi, l2 = g2A; with m2 = ta1 psi-si1 chi (**[corrected]**: not from [G9]; it follows from the entries at stage 12, first check, 2.1) g2C = yg2+const psi.

**4.6 The stages 16 and 17.** Stage 16 has order 8 (Proposition 4 of [G9], k = 7, K_7(15) = 0); row g. F_9 is exhausted at 16.
*Stage 17 has order 9:* if r in R_10(17) ends at 17, rA = a f1, r(C-c) = m f1 and rZ = 0 (K_8(16) = 0): a(f1(C-c)+f1A)-m f1A = 0. a != 0 is impossible because g2 is independent of f1, g1; a = 0 gives m = 0, r = 0. So there is f2, and **F_10 is exhausted at 17**.
*K_7(16) = 0:* otherwise B = U_7(15) = U_7(16) is a plane, killed with Q_1(B) by the four rows of R_8(16), which is faithful, so dim Q_1(B) <= 4. Stage 17 leaves some v != 0 of B in U_7(17), and F_10 is exhausted: Lemma 3 (b) of [G9]. So K_8(17) = K_9(18) = K_10(19) = 0.
**(NG)** *f2A and f2C are not both in <f2,f1,g1,g2>.* Otherwise f2Z is in R_7(15), so it is 0, and level 2 of Proposition 4 of [G9] excludes f1, f2 over <g1,g2>.

## 5. Case A, the stages 18 to 21: contradiction

**5.1 Stage 18.** h1 in R_10(18), z = c_18, L = h1A, m = h1(C-z), both in <f1,f2>, L != 0, and L(C-z)+(L-m)A = 0.
*L ends at 17.* Rename f2 = L. The entry at 17 gives c_17 = z, then m = m1f1 by (D), and f2(C-z) = m1g1-f2A. By (NG) f2A ends at 16. f2Z = 0 (K_7(16) = 0) is f2A(C-z)+(2f2A-m1g1)A = 0, so c_16 = z. But f2(C-z) = -f2A != 0 at 16, against (D).
*So L = f1* (scaled), and mA = (x-z)f1+g1+g2. m ends at 17. Rename f2 = m-f1 and put x2 = c_17, g3 = f2(C-x2):

    h1A = f1, h1C = z h1+f1+f2, f2A = (x-z)f1+g2, f2C = x2 f2+g3,  g3 ends at 16 (NG).                        (5.2)

f1, f2, g1, g2, g3 are a basis of R_8(17), and f1, g1, g2, g3, l1, l2 one of R_7(16). f2Z = 0 gives

    g3A = (x-z)(x-x2)f1+(x-z)g1+(x-z+y-x2)g2+l2+eta l1.                                                        (5.3)

**5.2 K_8(18) != 0.** Let h2 in R_10(19) end at 19, node z', h2A = a h1+be f2+al f1, h2(C-z') = m0h1+m2f2+m1f1.
*a = 0:* h2Z is in R_8(17), so it is 0. Its g3-part gives be = 0. If al != 0, al = 1: m2 = m1 = 1, m0 = z-z', so (h2-h1)A = 0. If al = 0, h2A = 0. Both contradict the injectivity of A on R_10(19): if rA = 0, r acts as ka e_1; s0 = r(C-c) acts as -c ka e_1, s0A acts as 0 and is in R_8(17), so it is 0; A is injective on <f1,f2,h1> by (5.2), so s0 = 0, and r = 0 by (K0).
*a = 1, K_8(18) = 0:* h2Z = 0, the h1-part gives z' = z, m0 = 0 by (D), and the f2-part with be = 0 (g3-part) is 1 = 0. Contradiction.
So **K_8(18) != 0**. Hence K_7(17) != 0, U_7(16) = U_7(17) = <nu>, dim Q_2(nu) = 6 by (L2), U_8(18) = U_8(17) = <nu,t nu,J nu>, U_9(18) = Q_2(nu) (both of dimension 6). Let nu also denote the column; it vanishes on 1..18. Zu = 0 for u = nu, A nu, C nu (F_10 is exhausted).
So Ann(Q_2(nu)) in V_9 is <f1,f2,h1>, and on V_8 h1 = ep for a row ep = ep1 f2+ep2 f1+ep3 g3+ep4 g2+ep5 g1 of R_8(17).
(h1-ep)A acts as 0 on V_7 and ends before 17, so ep A = f1 as rows (K_7(16) = 0). With (5.3) this is a linear system with the solution [X] (`algebra.py`)

    ep3 = ep* , ep* = -1/((x-z)(y-z)),  ep4 = -ep*,  ep1 = -ep*(x-x2+y-z),  ep2 = 1/(y-z).                         (5.4)

In particular x, y != z and **ep3 != 0**.

**5.3 Functionals.** Let ph be a functional on V_10 such that phS and ph(T-c) kill Q_2(nu). Then phS = a h1+be f2+al f1, ph(T-c) = m0h1+m2f2+m1f1, and phTS = phST+phS^2 is an equation on V_8, where h1 = ep and f1, f2, g1, g2, g3 are independent.
- *a = 0: ph is in <h1,e_1>* (as in 5.2; phS = 0 and ph T = 0 up to multiples of h1).
- *a = 1: c is x or y,* and ph is unique modulo h1 (**[corrected]**: for c = 0 only modulo h1 and e_1; not used). For c = z one gets 1 = 0 as before. For c != z subtract a multiple of h1 (m0 = 0). The g3-part is be = ep3(c-z), the f2-part is 1+be(x2-c) = ep1(c-z); with (5.4) this is (c-x)(c-y) = 0. The other parts give al = 2/(c-z), m2 = al+2be [X].

*dim Q_3(nu) = 9, so U_10(18) = Q_3(nu).* Q_3(nu) is in the kernel of h1. If it has another annihilator ph, then ph and phT, phS kill Q_2(nu). If a = 0, e_1 kills Q_3(nu), so e_1 is in <f1,f2,h1> on V_9, against the injectivity of A there. If a = 1: on V_9 ph = b0h1+b2f2+b1f1, so on V_8 phS = b0f1+b2((x-z)f1+g2)+b1g1 = ep+be f2+al f1. There is no g3 on the left, so ep3 = 0. Contradiction.
*nu has order 1 at 0.* Otherwise e_1 kills Q_3(nu), h1 is a multiple of e_1, and f1 = h1A acts as 0.

**5.4 No row of R_10(19) acts as e_1**, shown in 5.2.

**5.5 The stages 19, 20, 21.** A column of T_10(18) is determined by its entries at the stages >= 19, and the functionals "entry at j", 19 <= j <= m, on Q_3(nu) span the same space as the rows of R_10(m). As long as K_9(m-1) = 0, stage m is nonzero on U_10(m-1).
*Stage 19:* A nu, A^2 nu, ... are 0 at 19. So the entry is the functional ta_c: t^i nu -> c^i, words with J -> 0, c = c_19. It extends to a functional ph as in 5.3. If a = 0, ph is e_1 modulo h1, against 5.4. So **c_19 = z1 is x or y.** Let z2 be the other one. K_9(19) = 0 (stage 19 is not 0 on nu), so K_10(20) = 0.
*Stage 20, (A nu)_20 != 0.* (Z nu)_20 = 0 gives c_20 = z1. The entry functional ph has ph(J nu) != 0. So the row h3 has h3A = h2+a'h1+be'f2+al'f1 (scaled), and h3(C-z1) = m0'h1+m2'f2+m1'f1 without h2 by (D). h3Z acts as 0 on V_8. With h2(C-z1) = m2f2+m1f1, h1 = ep on V_8 and r = 1+a'(z-z1): the g3-part is be' = -r ep3, the f2-part is m2+be+a'+be'(x2-z1)+r ep1 = 0.
 By the equation for ep1 in 5.3 the last terms are a'+r/(z1-z) = 1/(z1-z). So m2+be+1/(z1-z) = 0, that is 3/(z1-z)+3be = 0, be = -1/(z1-z) = ep3(z1-z). So (z1-z)^2 = (x-z)(y-z), and since z1 is x or y, x = y. **Contradiction** [X] (`algebra.py`: the sum is +-3(x-y)/((x-z)(y-z))).
*Stage 20, (A nu)_20 = 0.* Then a_(20,19) = 0 and the entry is again ta_c with c = c_20. ta_(z1) is 0 on U_10(19). c = x or y by 5.3, or ta_c is e_1 modulo h1.
 *e_1 is impossible here and at stage 21:* let r in R_10(m), m = 20 or 21, act as e_1 and end at e. rA acts as 0, so rA = 0 (K_9(m-1) = 0). s0 = r(C-c_e) is in R_9(m-1) and acts as a multiple of e_1; s0A acts as 0 on V_8. R_9(m-1) is spanned by f1, f2, h1, h2 and, for m = 21, the row h3 of stage 20, with h_iA = h1+be_if2+al_if1, be_i = ep3(z_i-z).
 If s0 = sum of la_ih_i+..., s0A ends at 18 or before, so it is ro(h1-ep) with ro = sum of la_i. Its g3-part (the rows h_iA, h1A, f2A, f1A have none) gives ro ep3 = 0, so ro = 0, s0A = 0, and its f2-part gives sum la_i be_i = 0. be_1 != be_2, so all la_i = 0, s0 is in <f1,f2,h1>, s0 = 0, r = 0 by (K0).
 So **c_20 = z2**, and K_9(20) = 0 (two independent functionals on <nu,t nu>), K_10(21) = 0.
*Stage 21.* Let s_j = a_(21,j)nu_j, j = 19, 20. Z nu = 0 and ZC nu = 0 at 21 (A nu = AC nu = 0 at 19, 20) say that s_19, s_20 at the nodes z1, z2 have the moments S, c_21S, c_21^2S, S = s_19+s_20. Since z1 != z2, s_19 = s_20 = 0, or exactly one is not 0 and c_21 is its node.
 In the first case the entry is ta_c with c not z1, z2 (those are 0 on U_10(20)), so it is e_1 modulo h1: impossible. In the second case stage 21 is not coupled to the other one of 19, 20, and 19, 20 are not coupled. Exchange the stages so that the coupled pair is 19, 20: this is the case (A nu)_20 != 0, with z1 and z2 exchanged if necessary. Contradiction.
But stage 21 exists (n >= dim E_10 = 27). **So case A is impossible, and Theorem 1 is proved. QED**

*Range.* Polynomials are unique in E_10, so p >= 20. At the right end: if bA = b(1-C), the reflected method is used. Otherwise dim hat-F_5 >= 6 [Q], so dim hat-F_8 >= 12 and Theorem 2 gives dim hat-F_10 >= 17.

## 6. Tests

- **Openings modulo primes [M]** (`../growth9/grow.cpp`, unchanged, DIMS=0,1,2,3,5,7,9,11,14,16, states alpha and beta; `logs/A_ab_*.log`). It keeps at most CAP representatives for each class, so it is not exhaustive.
 P = 17, 19, 23, 29: the orders after stage 12 are always 8, 8, **9, 8, 9**, 10, as in Section 4, and u_6 = 2, 1, 0 at 12, 13, 14. They end at stage 19 (P = 17, reached stage 18), 15 (P = 19), 17 (P = 23, 29; the tail test fails). At P = 17 both K_8(18) = 0 and K_8(18) != 0 occur.
 *Control* (d_10 = 18, P = 17, `logs/Ctl18_ab_17.log`): 702128 openings with 19 stages; then stopped by the memory limit.
- Runs for gamma and dim F_4 = 4 (P = 17, 13) end in long chains of stages that act as 0 or e_1 before the last stage of order 6 (type O1 of [G9b], excluded by hand there). Case B (P = 17) gives similar chains; C, D stopped at the memory limit of 16 GB. These runs decide nothing.
- **`algebra.py`:** (5.3), (5.4), the equations of 5.3 and 5.5 again by sympy [X]. The situation of 5.2 built from functionals modulo 23 without these formulas [M]: of 2413 cases with nu != 0, 741 have dim Q_2(nu) = 6; in all of them dim Q_3(nu) = 9, nu has order 1, and the relation a(t)nu+b(t)J nu+... = 0 has the roots 0, x, y of a, and b(x), b(y) != 0. The others have dim Q_2(nu) = 5 (excluded by (L2)). So the situation of 5.2 is possible for functionals, and the stages 19 to 21 are needed.
- **`planes12.py`:** Lemma 3. The annihilators [X] for all planes with n <= 10; no F modulo 23, 29 [M]; with x = x' there are solutions (control). Modulo 13 and 17 solutions appear; these primes divide numbers n+m that the proof divides by.

## 7. For a checker

1. Section 5.2 and 5.3: h1 = ep on V_8, ep A = f1 as rows, and the uniqueness of ph. Then 5.5, stage 21, the exchange of stages.
2. Section 4.5, the case chi'A = rho psi and the list of psi with few nonzero moments; 4.3, special gamma. These are the least tested parts (short cases by hand only).
3. Section 3, the list of cases, and the use of (4.3) of [G10] when the last of the seven rows is the down stage.
4. Lemma 4, in particular the number of equations for small supports of psi.
Errors on the way: a first version of 4.5 scaled rho to 1 in (S2), where the scaling is already fixed; the first runs of `planes12.py` used primes that are too small.

## 8. Programs (laptop, one thread, each under 1 minute)

    python3 count12.py      logs/count12.log        python3 algebra.py     logs/algebra.log        python3 planes12.py    logs/planes12.log
    DIMS=0,1,2,3,5,7,9,11,14,16 STATE=ab FROM=10 BAD=1 ./grow P 3 10 26 CAP 1      (P, CAP) = (17,12), (19,8), (23,4), (29,2)
    DIMS=0,1,2,3,5,7,9,11,14,18 STATE=ab FROM=10 BAD=1 ./grow 17 3 10 26 4 1       control
