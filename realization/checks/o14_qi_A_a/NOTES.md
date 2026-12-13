# Notes for the check of Q1-Q6 (order 14, 24 stages): derivations

Date: 2026-12-13. Verdicts and problems: `CHECK.md`. Notation and labels as there. Additional notation:
T_k(s) = columns of E_k vanishing on stages 1..s (U_k(s) is its polynomial image); X_f = a column with polynomial f;
Z = A^2 - CA + AC; for a row r of R_k(m), rA and r(C - c_m) lie in R_{k-1}(m-1), rC in R_{k-1}(m), and rZ in R_{k-2}(m-1)
acts as 0 (O16E Section 1); (K0): a row orthogonal to F_2 with rA = 0, rC = la r is 0 (SP).
B(f,g) = int_0^1 f(1-t) g(t) dt; K = t - 27t^2 + ... + 429t^7 spans the annihilator of V_6 in V_7, K'(0) = 1.

## 1. Dimensions (Q2)

**1.1** [P] From README Section 1 [Q, twice]: dim T_7(s) = 17 - #(Piv E_7 cap [1,s]) and Piv E_7 contains 1..15 for any
opposite end (1..16 if the opposite end has d_4 = 3). T_7(s) cap F_7 is the line of the F_7 column with pivot z when
z > s >= 9, else 0. Hence dim U_7(s) = 17 - s - [z > s] for 9 <= s <= 15. Likewise dim T_6(s) = 14 - s +
#{i in Piv F'_7 : i > 24 - s} and T_6(s) cap F_6 = 0 for s >= 8, so dim U_6(s) = 14 - s + [z' >= 25 - s] for 9 <= s <= 15.
**1.2** [P] dim R_6(m) = m - 8 (Piv F_6 = 2..8), so R_6(m) is faithful iff dim U_6(m) = 14 - m iff z' <= 24 - m.
**1.3 Strict cut inequality** [P]. For k with 2k + 2 <= 14 and U = U_k(s), W = W_k(s), both in V = V_k: a column of
T_k(s) and a row of hat-E_k vanishing after s have disjoint supports, also after A or C is applied to the column; the
three pairings B(w,u), B(w,tu), B(w,Ju) are products of total length <= 2k+1 <= 13, so they vanish. If dim U + dim W = k
(B is nondegenerate on V x V), then U = W^perp is invariant under P(t.) and PJ, P: tP_k -> V the B-projection. Its
kernel is t q_k (q_k the degree-k orthogonal polynomial for t(1-t)), so P keeps the values at the k simple roots
0 < xi_i < 1 of q_k, and P(t.) is diagonal in these values with distinct eigenvalues. An invariant U with 0 != U != V is
{u : u(xi_i) = 0 for xi_i not in S}; u = t prod_{xi_i not in S}(t - xi_i) is in U, has constant sign on (0, a)
(a the smallest omitted root), so (PJu)(a) = int_0^a u != 0, contradiction. Over another field of characteristic 0 the
statement is about algebraic numbers and is unchanged. So dim U + dim W <= k - 1 when both are nonzero.
**1.4** [P] With k = 6 and dim W_6(s) = s - 10 + [z > s] (1.1 at the other end), s = z - 1 gives z + z' <= 25 when
11 <= z <= 14 (then both spaces are nonzero). For z = 15, 16 the left space can be 0. Not needed (Section 2.1).

## 2. Gamma ends and d_4 = 4 (Q1, Q5)

**2.1 Phase 1 (own end only).** [P] O16E Section 3 gives the openings, R_4(7) faithful, Piv F_6 = 2..8, the states, and
z = 10 for alpha and beta. In gamma (N_8(q) = 0) the column x_q vanishes on 1..8: Ax_q on 1..9, Cx_q on 1..8.
R_5(8) is faithful (Fa), so U_5(8) = <q, tq, Jq>. R_6(9) = <r_9> is faithful (Fa), so dim U_6(9) = 5 at this end.
If (x_q)_9 = 0, Q_2(q) lies in U_6(9), so dim Q_2(q) <= 5 ("special"). If (x_q)_9 != 0, V = U_5(9) = <Jq, (t-y)q>,
y = c_9, and R_5(9), R_6(10), R_7(11) are faithful.

**2.2 Special q** [X] `c1_special`, `c1b_eta`. det Q_2(q) is 0 for I and -k^2 (18k^3-39k^2+25k-3)/691200 for II. The
relation has the form t(t-eta)q = (al t + be)Jq + ga J^2q with be, eta, al eta + be != 0 (I: eta = 1, al = 6, be = -3,
ga = -6; II: modulo the irreducible cubic). [P] The column of the relation is in F_6 and vanishes on 1..8, so it is 0
(Piv F_6 = 2..8); likewise Zx_q = 0. Let i1 be the first stage with (Ax_q)_{i1} != 0. Before i1 the support of x_q has
nodes in {0, eta}; with s_0, s_eta the contributions to (Ax_q)_{i1}: Zx_q = 0 at i1 gives c(s_0 + s_eta) = eta s_eta,
and the relation gives c(c - eta)x_{i1} = (al c + be)(Ax_q)_{i1}, c = c_{i1}. So c is not 0 or eta and s_0, s_eta != 0.
- i1 = 10: one contributing stage, contradiction.
- i1 = 11 (x_9, x_10 != 0 with nodes 0, eta): if z >= 11, the order-7 row r_10 has r_10 A = la r_9 with la != 0 (else
  N_10 = n f'(0) kills K, n = 0, r_10 = 0 by faithfulness of R_7(10)); then 0 = r_10(Ax_q) = la r_9 x_q = la r_{9,9} x_9.
  If z = 10, Zx_q = Z(C - c_9)x_q = ZAx_q = 0 (pivots 9, 10, 11) give Z = 0 on 9..12, so A^2 = 0 = [C,A] there (N2
  Lemma 2, re-derived: [C,A] = A^2 gives [C,A^j] = jA^{j+1}, and the top nonzero power would be in kernel and image of
  the semisimple ad C), so a_{11,9} a_{11,10} = 0 (c_9 != c_10): one of s_0, s_eta is 0.
- i1 >= 12: J^2q, tJ^2q, J^3q, (t-w)Jq, t(t-w)Jq (w = c_{i1}) lie in U_7(i1) cap t^2P, which has dimension <= 4 since
  dim U_7(i1) <= 5 and K (K'(0) != 0) is in U_7(i1). [X] The rank is <= 4 iff w in {0, eta} (I: gcd of minors w(w-1);
  II: Groebner basis {k^2 cubic, quadratic in w with roots 0, eta}). Contradiction.

**2.3 II off the cubic.** dim Q_2(q) = 6, so (x_q)_9 != 0 and a, b, Ja, ta, tb (a = Jq, b = (t-y)q; Jb = ta - Ja - ya)
are independent for every y (a relation among them is a relation in Q_2(q)) [P], [X]. Zx_q = 0 at 10:
(c_10 - c_9)a_{10,9} = 0.
- z >= 11: as in 2.2, (Ax_q)_10 != 0, so c_10 = y; diagonal C gives r_10 C = y r_10; N_10 kills (t-y)V_6, so
  N_10 = ev_y (y != 0, else N_10 is a multiple of f'(0) and kills K), N_9 = int_0^y on V_6, and N_9 kills
  U_6(9) = V+JV+tV. [X] `c2_p4`: 8y^4-48y^3+109y^2-105y+35 = 0, 35k = -24y^4+104y^3-147y^2+70y. Stage 11 of order 7:
  writing N_11(Jf) = al int_0^y f + be f(y), N_11((t-c)f) = ga int_0^y f + de f(y), the moments force ga = 0,
  be(y - c) = 0, de = al(y - c) + be; be != 0 is a Jordan block on r_10; be = 0 leaves N_11 - al N_10 = n f'(0), which
  must kill K, so r_11 = al r_10 by faithfulness of R_7(11). Hence z = 11 (family P4). [P]
- z = 10 (Phase 2: z' <= 11, dim U_6(10) = 4): V is not in U_5(10). Type A, U_5(10) = U_5(11) = <v0>:
  v0 = a needs a_{10,9} = 0 and (Ax_q) zero through 11: the i1 >= 12 argument, rank 5 off the cubic, contradiction.
  v0 = b needs c_10 = y, a_{10,9} != 0; Z X_a = 0 at 11 gives a_{11,10} = 0 or c_11 = c_10; since
  (C - y)X_a = A X_a + A X_b and X_b vanishes through 11, ((C-y)X_a)_11 = a_{11,10}(X_a)_10, so c_11 = y forces
  a_{11,10} = 0 too, and then Ja is in U_6(11) = <b, tb, Jb>, against the independence above. Type B: Z = 0 on 9..12,
  A_block^2 = [C,A]_block = 0. If A x_q on the block lies in one eigenspace w, the five polynomials of 2.2 are in U_7(12):
  contradiction. Otherwise the nodes are la, la, ka, ka and J^2q, mq in U = U_6(12) (Gb), and g, tg, Jg, mJq, tmq are in
  U_7(12) cap t^2P, dimension 4. [X] `c3_gb` gives the curve of the Gb certificate and excludes p = 0.

**2.4 d_4 = 4: N1 Lemma 1.** [P] r_7A = r_6 after scaling, (j+1-th)w_j = x w_{j-1}, x != 0, w_2..w_4 != 0 (Step 1
of SP lem:two with k = 4 applies by lem:onestep). r_8: a = 0 is (K0)-trivial; a = 1 gives c_8 = x from the
j-quadratic on j = 2, 3, 4, then th = -1 (diagonal C), so r_6, r_7, r_8 act as int_0^x (x-t)., int_0^x, ev_x, and r_8 is
orthogonal to F_6. Stage 9 of order 6: [X] `c5b_lemma1`, only N_9 in <ev_1> (trivial), c = 1 with r_9(C-1) = r_8
(Jordan), or c = 0 with N_9 = f'(0) (K0). Stage 9 of order 5: N_9 kills Jq and (t-u)q, so N_9 = f'(1) + (1-1/u)f'(0)
modulo <int, ev_1> [X]; u = 1 gives r_9(C-1) = r_8 at stage 8, u = 0 gives (K0). Stage 10 of order 7: N_10 =
la g'(x) + nu g'(0) with la(x - c) = 0, nu c = 0: Jordan or (K0). Stage 8 of order 7: R_6(7) = 0. So Piv F_7 = 2..10.
U_4(8) = <q_D> [X], and R_5(9) is faithful, so V = <Jq, (t-y)q>, y = c_9 not in {0, 1}.

**2.5 d_4 = 4 impossible.** [X] `c5_d4`, `c1_special`: dim(V+JV+tV) = 5 for y not in {0,1}; as in 2.3, type A has
v0 = Jq = t^2(t-1)^2(2t-1)/2. Z_{13,12} = 0 (Z X0 = 0, own end): A1 (a_{13,12} = 0) or A2 (c_12 = c_13 = w).
- A2: (t-w)v0, t(t-w)v0, (t-w)Jv0, J^2v0, K lie in U_7(13) (dimension 4); the first four have rank 4 for all w [X].
- A1: Jv0, tJv0, J^2v0, (t-c_12)(t-c_13)v0, K in U_7(13): rank <= 3 of the first four iff {c_12, c_13} = {0,1} [X].
  M_6(11) = Ann<v0, tv0, Jv0> = <ev_1, f'(1), f'(0)> [P]. A row of R_7(m) with node c and N o J, N o (t-c) in M_6(11)
  has N in <f'(1), f''(1), f'(0)> if c = 1, in <f'(1), f''(0), f'(0)> if c = 0, in <f'(1), f'(0)> otherwise [P].
  If c_12 = 0, exchange stages 12, 13 (a_{13,12} = 0; the first 11 stages are unchanged, and X0 is nonzero at the new
  stage 12 since U_5(12) = 0 holds for the new tableau too). Now stage 12 has node 1, U_6(12) = <Jv0, (t-1)v0>,
  U_6 + tU_6 + JU_6 has dimension 4 and annihilator <f'(0), f'(1), f''(1)> [X] `c6_misc`, and M_7(12) (dimension 2, kills
  K, K'(0) != 0) is not inside <f'(0), f'(1)>. So some row r in R_7(12) with node 1 has N = ga f''(1) + be f'(1) +
  de f'(0), ga != 0. E Section 6 re-derived for such r [P]: sigma = r(C-1) in R_6(11) acts as 2ga f'(1) + be ev_1 -
  de f'(0), so by faithfulness sigma = 2ga rho + be r_8 - de kappa; with pi = projection on the node-1 stages, (i)-(iii)
  of E give pi(rho), pi(kappa), pi(z) in <pi(r_8)>, hence pi(r_9) too; r_9(C-u) = p r_6 + q r_7 + t r_8 and
  pi(r_6) = 0 give q = 0; the moments j = 2, 3, 4 give (j+1)(j+2)(1+(1-u)j) - (1-u)(j-2)(j-3)(j-4) = p + q(j+2) +
  t(j+1)(j+2) identically, so q = -60(1-u) != 0. Contradiction.
- Type B: two nodes: [X] the rank condition gives (s,p) in {(2,1), (1,0)}; (2,1) is la = ka; (1,0) fails the p = 0
  conditions. One node: the five polynomials of 2.2 are in U_7(12) for w in {0,1}, which is not a contradiction; after a
  change of basis inside the block (README Section 5 [Q, twice]) the end is of type A with v0 = Jq, excluded above.

## 3. Right-end tests (Q3, Q4)

**3.1 List** [P]: a right end is non-gamma (z' = 10, type A or B), Gb (z' = 10, type B) or P4 (z' = 11).
**3.2 testA** [P]: right type A gives U' = W_6(12) = <Jv0', (t-w')v0'> (columns A X0', (C-w')X0'). If U' is not in t^2P,
U' cap t^2P = <Jv0'>, its derivative is v0', and rank(U', v0', tv0') = rank(Jv0', v0', tv0') <= 3.
**3.3 testB** [P]: N3 Lemma 1: T_7(12) -> S (stages 13..15) has kernel T_7(15) (dimension 2, contains K); T_6(12) maps
injectively (U_6(15) = 0). With x' != z' and basis G, e*, F (Ae* = G): u_* in U cap <G,e*>, w in U cap <G,F>; then
(t - x~)u_* and Jw are in the kernel, so the five vectors (t-y)u_1, (t-y)u_2, Ju_1, Ju_2, K are dependent at y = x~.
If x' = z', (t-x~)U and Jw are in the kernel. Lemma 2 (kernel a line): (i) u_s ~ u_*, u_p ~ w; (t-z~)w and Ju_* are
multiples of G, Ju_* != 0, the kernel is <K, Jw>, so tu_p, u_p, Ju_s, K, Ju_p are dependent; (ii) u_s ~ G and the kernel
is <K, Ju_s>, so Jw, u_s, K, Ju_s are dependent. A kernel of dimension >= 2 occurs for x' = z' (EXAMINE).
**3.4 testP** [P, X `c7_testP`]: README Section 1 identifies R'_7(10) of a right P4 end with T_6(14) of the left end, with
the functional f -> B(f, u). For a root Y of K/t, u* = K/(t-Y) gives B(f, u*) ~ f(1-Y), and 1 - Y is a root of K/t
(K/t is symmetric). So K/(t-Y) is in U_6(14) inside U.
**3.5 P4 planes** [P]: X_b vanishes on 1..10 (c_10 = y), Z X_b = 0 (Piv F_7 = 2..9, 11). b_11 = 0: A' (U = <Jb,(t-w)b>,
U_7 spanned by Jb, tJb, J^2b, (t-w)b, t(t-w)b and containing K; dim Q_2(b) = 6 at all P4 points [X]). b_11 != 0:
(c_12 - c_11)a_{12,11} = 0, so Jb (B1) or (t-c_11)b (B2) is in U; J^2b is in U_7(12); U' = <w*, u2> with w* spanning
W_6(10) = W_6(11); U' + tU' + JU' lies in W_7(12) = Ann(U), dimension 5.

## 4. Levels (Q6)

[P] Alpha (r_9A = r_7): N_9(tf) = N_7(f + tf') for f in V_5, so r_9(C - c_9) = g_7 r_7 + g_8 r_8 gives
theta N_7 = (g_7 - 1)N_7 + g_8 N_8 + c_9 N_9 on V_5. [X] `c4_levels`: N_7, theta N_7, N_9 are independent on V_5 except
for II with 6k^2-15k+10 = 0; if dependent, faithfulness of R_5(9) gives g_8 = 0, and [X] `c4b_alpha_sub` gives then only
c_9 = k = c_7, r_9(C-k) = r_7, impossible at stage 7. So M_5(9) = <N_7, theta N_7, N_9> and its kernel is V.
Beta (c_8 = c_9 = x): diagonal C removes r_8 from r_9(C - x), so N_{j+1} = x N_j + v F_j, N = uA + vP; N(J^2q) = 0
because A^2 x_q vanishes through 9; r_9A = a r_7 + b r_8 with b != 0 (b = 0 is alpha), so M_5(9) = <F, NJ, N>.

## 5. Reproduction and what is open

`cd code && ./run_all.sh` (sympy only; about 12 s; peak memory well under 1 GB). No workstation job was run.
Open / not done here: the counts 48, 72, 144 and the Gb degree-66 orbit (checked twice elsewhere); whether the P4 code
asserts U' not in t^2P before testA (CHECK remark 4).
