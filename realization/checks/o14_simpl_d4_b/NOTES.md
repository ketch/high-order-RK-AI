# Second check of the short route "d_4 = 4 is impossible" (order 14, 24 stages, linear problems)

Date: 2026-12-14. One independent checker (AI agent); not peer reviewed, not formalized. The route is
`../o14_qi_A_a/NOTES.md` Section 2.4-2.5 (CHECK.md there, row Q5 and item 5). I re-derived every step below by hand
and with my own sympy code (`code/`), and read o14_qi_A_a's code (`c5_d4.py`, `c5b_lemma1.py`) and logs only afterwards
(Section 6). Verdicts: `CHECK.md`.

Labels: [P] argued by hand here; [X] exact computation over Q here (sympy, `code/`); [Q] quoted (location given).
No [M] or [N] statements.

## 0. Notation and quoted inputs

Notation as in `../o14_qi_A_a/CHECK.md` (header) and N1 = `realization/one_more/order14_proof/NOTES.md`: E_k, F_k
(columns of words of length <= k; F_k those with zero polynomial), V_k = t P_{k-1}, J = integral from 0,
R_k(m) = rows on stages 2..m orthogonal to F_k, T_k(s) = columns of E_k vanishing on stages 1..s, U_k(s) its polynomial
image, Z = A^2 - CA + AC, K = t - 27t^2 + ... + 429t^7 (K'(0) = 1), (K0) = SP lem:prefix, first paragraph (a row r
orthogonal to F_2 with rA = 0 and rC = la r is 0). Additional notation of this note:
- A row r in R_k(m) acts on V_k as a functional N_r; on V_{k-1}, rA acts as N_r o J and rC as N_r o t. A row
  *ends at* m if its last nonzero entry is at m; then rA and r(C - c_m) lie in R_{k-1}(m-1).
- ev_a f = f(a), d_a f = f'(a), d2_a f = f''(a), int_a f = int_0^a f, iw_a f = int_0^a (a - t) f.
- "faithful": R_k(m) -> V_k^* injective. Faithfulness lemma [P] (as N5 Section 3): if R_{k-1}(m-1) is faithful, so
  is R_k(m) (a row r ending at m' <= m acting as 0 has rA = 0 and r(C - c_{m'}) = 0, so r = 0 by (K0)).
- "Diagonal C" [P]: if r(C - c) is a combination of rows and the combination ends at a stage j with c_j = c, contradiction
  (the entry of r(C - c) at j is r_j(c_j - c) = 0).

Quoted inputs [Q] (all on the allowed list of `../o14_qi_A_a/CHECK.md`, each checked twice):
(Q-a) dim F_5, F_6, F_7 = 5, 7, 9 at both ends; h = 0 (N1 Section 2, SP). (Q-b) SP lem:onestep, lem:prefix, (K0),
lem:two Step 1 (used with k = 4; its proof uses only lem:onestep, facts (a) and (c), and that F_{k+1} is determined
on the first dim F_k + 1 relevant stages, all valid for k = 4 here). (Q-c) README Section 1: dim T_7(s) and dim T_6(s)
formulas, K in U_7(s) for s <= 23. (Q-d) z' <= 11 at the opposite end (Phase 1 of `../o14_qi_A_a/CHECK.md` Section 2,
which uses only that end's data). (Q-e) U_5(12) = 0 (N1 Theorem 1).
From (Q-c), (Q-d) and z = 10 (Section 1): dim U_7(12) = 5, dim U_7(13) = 4, dim U_6(10) = 4, dim U_6(11) = 3 [P];
T_7(s) -> U_7(s) is injective for s >= 10, T_6(s) -> U_6(s) for s >= 9, T_5(s) -> U_5(s) for s >= 6 [P, from the
pivots below]. Only z' <= 13 is needed.

All conditions in Sections 2-5 are homogeneous under t -> t/x, so the unit x = c_7 = c_8 = 1 is used there [P];
K becomes K(xt), and only K'(0) != 0 is used.

## 1. N1 Lemma 1: Piv F_6 = {2..7, 9}, Piv F_7 = {2..10}, so z = 10 [P] + [X] `s1_lemma1.py`

Pivots: d_4 = 4 and d_5 = d_4 + 1 give (lem:onestep) Piv F_4 = 2..5, Piv F_5 = 2..6. So R_4(6) = <r_6>,
R_5(7) = <r_7>, R_4(7) = <r_6, r_7>, R_5(6) = 0; R_6(7) = 0 (r_7 A in R_4(6) = <r_6> and r_6 is not in R_5), so
Piv F_6 = {2..7, tau}, tau >= 8. Write W_j = w(t^j) for the functional w of r_6.
1. Stage 7. r_7A = al r_6, r_7(C - x) = th r_6, x = c_7. al = 0 gives th W_2 = th W_3 = th W_4 = 0, and th = 0 gives
   r_7 = 0 by (K0); so al = 1 after scaling. Then (j+1-th) W_j = j x W_{j-1} (j = 2, 3, 4) and (2-th) W_1 = x n_1
   (n_1 = N_7(t)). x = 0 leaves at most one nonzero W_j (j = 1..4), against lem:two Step 1 (no two consecutive zeros);
   so x != 0, and W_2, W_3, W_4 != 0. [X] the parametrized r_7 satisfies both relations.
2. Stage 8. r_8 A = a r_7 + b r_6. If a = 0, r_8 - b r_7 acts as m f'(0); f'(0) is not in <w, N_7> on V_4 ([X]: the
   (t^3, t^4) minor of [w; N_7] is -36x^2/((th-5)(th-4)^2) != 0), so c_8 m = 0, and (K0) gives r_8 = b r_7: impossible.
   So a = 1, b = 0 after subtracting b r_7. [X] the C-relation on degrees 2..4 forces 24(x - c_8) = 0, so c_8 = x; then
   r_8(C - x) = (1 + th) r_7, and diagonal C (c_7 = c_8) gives th = -1. [X] Then w, N_7, N_8 are a common multiple of
   iw_x, int_x, ev_x, and r_8 C = x r_8. Hence r_8 is orthogonal to F_6 (r_8 A = r_7, r_8 C = x r_8 in R_5, and the one
   extra moment condition holds), so tau >= 9; R_7(8) = 0 since r_8 A = r_7 is not in R_6.
3. Stage 9 of order 6 (would mean tau >= 10): N on V_6 with N o J, N o (t - c) in <int_x, ev_x> on V_5. [X] The
   solutions are <ev_x> for every c, and a second one only at c in {0, x} (gcd of the 10x10 minors of the bordered
   system: c x^10 (x - c)): c = x gives <ev_x, d_x> with r_9(C - x) = be r_8, so be = 0 by diagonal C (c_8 = x);
   c = 0 gives <ev_x, d_0>, and r_9 - al r_8 satisfies (K0). In all cases r_9 is a multiple of r_8 by faithfulness of
   R_6(9) (from R_5(8)): no row of order 6 ends at 9, so tau = 9.
4. Stage 9 of order 5: N on V_5 with N o J, N o (t - c) in <iw_x, int_x, ev_x> = Ann(q) on V_4, where
   q = t(t-x)(5t^2-5xt+x^2) spans U_4(8) [X]. So N kills Jq and (t - c)q. [X] The solution space is
   <int_x, ev_x, d_x + g d_0> with g = 1 - x/c for every c (gcd of the 8x8 minors: x^9, no special c). c = 0: the
   solutions are <d_0, int_x, ev_x>, and d_0 gives (K0). c = x: <int_x, ev_x, d_x> with coefficient 1 of r_8 in
   r_9(C - x): diagonal C. Hence y := c_9 is not 0 or x, and N_9 = d_x + (1 - x/y) d_0.
5. Stage 10 of order 7: N on V_7 with N o J, N o (t - c) in <ev_x> on V_6 (R_6(9) = <r_8>). [X] No solution unless
   c in {0, x} (gcd of the 9x9 minors: c x^4 (x - c)); c = 0: N = d_0 with rA = 0 = rC, (K0); c = x: N = d_x with
   r(C - x) = r_8, diagonal C. Since 2..9 are pivots of F_7 (step 2 and tau = 9), R_7(10) = 0, so Piv F_7 = {2..10}.

Consequences [P] + [X]: R_4(8) = <r_6, r_7, r_8> and R_5(9) = <r_7, r_8, r_9> are faithful, U_4(8) = <q>,
V = U_5(9) = <Jq, (t-y)q> (Jq and (t-y)q are killed by N_7, N_8, N_9 [X]), y not in {0, 1} (unit). The column x_q of q
vanishes on 1..8; (x_q)_9 != 0, since otherwise q, Jq, tq would lie in V ([X] rank[q, Jq, tq] = 3).
Jq = t^2(t-1)^2(2t-1)/2 [X].

## 2. Facts used for both types

- Z x_q = 0 [P]: Z x_q is in F_6 (polynomial J^2 - tJ + Jt = 0) and vanishes on 1..9; Piv F_6 = {2..7, 9}.
  Z X = 0 for X in T_5(9) [P]: Z X is in F_7 and vanishes on 1..10 = through Piv F_7. Here X_a := A x_q and
  X_b := (C - y) x_q are the columns of T_5(9) with polynomials a = Jq and b = (t-y)q (unique, T_5(9) -> U_5(9) is
  injective). At stage 10: (c_10 - y) a_{10,9} = 0.
- [X] rank[a, b, Ja, ta, tb] = 5 exactly when y(y-1) != 0 (gcd of the 5x5 minors: y(y-1)), and Jb = ta - Ja - ya, so
  dim(V + JV + tV) = 5. Hence V is not in U_5(10) (dim U_6(10) = 4) [P]: U_5 drops at stage 10.
- Types [P]: U_5(12) = 0 (Q-e) and U_5 drops by at most one per stage. Type A: U_5(11) = U_5(10) = <v0>; type B:
  U_5(11) = 0.

## 3. Type A [P] + [X] `s2_typeA.py`

v0 [P]: (c_10 - y) a_{10,9} = 0 makes X_a or X_b vanish at 10, so v0 is a or b. v0 = b needs c_10 = y, a_{10,9} != 0;
Z X_a = 0 at 11 gives (c_11 - c_10) a_{11,10} = 0, and (C - y)X_a = A X_a + A X_b (from Z x_q = 0) at stage 11, where
X_b vanishes through 11, gives a_{11,10} (X_a)_10 = 0 when c_11 = y; so a_{11,10} = 0 in both cases, A X_a vanishes
through 11, and Ja lies in U_6(11) = <b, tb, Jb> (dim 3): a relation among a, b, Ja, ta, tb, against rank 5.
So v0 = a = Jq, in t^2 P. Z X_{v0} = 0 at 13 gives (c_13 - c_12) a_{13,12} = 0.
- A2 (c_12 = c_13 = w): (t-w)v0, t(t-w)v0, (t-w)Jv0, J^2 v0 and K lie in U_7(13) (dim 4). [X] the first four have
  rank 4 for every w (gcd of the 4x4 minors is 1), and K is not in t^2 P: rank 5, contradiction.
- A1 (a_{13,12} = 0): Jv0, tJv0, J^2v0, (t - c_12)(t - c_13)v0, K in U_7(13). [X] rank[Jv0, tJv0, J^2v0] = 3, and
  the four have rank <= 3 iff (c_12 + c_13, c_12 c_13) = (1, 0), i.e. {c_12, c_13} = {0, 1} (the 4x4 minors are linear
  in these two symmetric functions; unique solution).
- If c_12 = 0, exchange stages 12 and 13 [P]: a_{13,12} = 0 keeps A strictly lower triangular; all word pairings,
  stages 1..11 and the right end's 11 stages are unchanged. So c_12 = 1 from now on. X_{v0} vanishes through 11, so
  A X_{v0} and (C - 1) X_{v0} vanish through 12: Jv0, (t-1)v0 lie in U_6(12).
- [X] U_6(11) = <v0, tv0, Jv0> (rank 3), killed by ev_1, d_1, d_0; so M_6(11) = <ev_1, d_1, d_0> and R_6(11)
  is faithful (dim 3 = dim M_6(11)). [X] U_6(12) + tU_6(12) + JU_6(12) has dimension 4 and is killed by d_0, d_1, d2_1;
  so M_7(12) (dim 2, as dim U_7(12) = 5) lies in <d_0, d_1, d2_1>, and it is not <d_0, d_1> because it kills K and
  K'(0) = 1. So some r in R_7(12) has N_r = ga d2_1 + bt d_1 + de d_0 with ga != 0. (Also [X]: a row of R_7(m) with node
  c and N o J, N o (t - c) in M_6(11) has N in <d_1, d_0> for c not 0, 1; in <d_1, d2_1, d_0> for c = 1; in
  <d_1, d2_0, d_0> for c = 0, as in o14_qi_A_a.)
- E Section 6, general functional [P] + [X]: sigma = r(C - 1) lies in R_6(11) (c_12 = 1) and acts as
  2ga d_1 + bt ev_1 - de d_0 [X]; faithfulness gives sigma = 2ga rho + bt r_8 - de kappa, rho, kappa in R_6(11) acting
  as d_1, d_0. pi = restriction to the stages with node 1 (pi(s(C-1)) = 0). R_5(11) = <r_7, r_8, r_9, rho, kappa> acts
  on V_5 with rank 4 [X], kernel <z>, z = r_9 - rho - g kappa, g = 1 - 1/u, u = c_9. (i) rho(C-1) acts as ev_1 on V_5
  [X], so rho(C-1) = r_8 + a' z and pi(z) is a multiple of pi(r_8) != 0 (c_8 = 1). (ii) kappa C acts as 0 on V_5 [X],
  so pi(kappa) = pi(kappa C) is a multiple of pi(z). (iii) pi(sigma) = 0 and ga != 0 give pi(rho) in <pi(r_8)>. So
  pi(r_9) is in <pi(r_8)>. r_9(C - u) = p r_6 + q r_7 + t' r_8 (R_4(8)), pi(r_6) = 0 (r_6 = -r_7(C-1)), and pi(r_7),
  pi(r_8) are independent (they end at 7 and 8, nodes 1): q = 0. [X] With r_6, r_7, r_8 normalized to iw_1, int_1, ev_1:
  p = 120(1-u), q = -60(1-u), t' = 13 - 12u. q = 0 needs u = 1, excluded (Section 1). Contradiction.

## 4. Type B [P] + [X] `s3_typeB.py`

**The block is stages 9..12** [P]. X_a, X_b vanish on 1..9 and their entries at 10, 11 form an invertible 2x2 matrix
(type B), and x_q vanishes on 1..8 with (x_q)_9 != 0. Z X = 0 at stages 11, 12 gives Z_{11,10} = 0 and
Z_{12,10} = Z_{12,11} = 0; Z x_q = 0 at stages 10, 11, 12 then gives Z_{10,9} = Z_{11,9} = Z_{12,9} = 0. So Z = 0 on
9..12. On consecutive stages the block of A^2 is the square of the block of A, so (N2 Lemma 2, re-derived:
[C,A^j] = jA^{j+1}, and the top nonzero power would lie in the kernel and the image of the diagonalizable ad C)
A_0^2 = 0 = [C_0, A_0] on 9..12. Stage 9 belongs to the block because x_q starts there; the gamma case has the same
block (column of q vanishing on 1..8, Z x_q in F_6 vanishing through 9, Piv F_6 = 2..8 there).
Let xi = x_q on 9..12 and zeta = A_0 xi (the block of X_a; zeta_9 = 0, zeta != 0 since U_5(12) = 0).
- **One node** (zeta in one eigenspace of C_0, eigenvalue w) [P]: L = <zeta> (on Q = 10..12) is an eigenvector of C_Q
  killed by A_Q. A_Q has rank <= 1 (A_Q^2 = 0 on 3 dimensions) and commutes with C_Q; a basis (f_1, f_2, f_3 = zeta) of
  C_Q-eigenvectors with A f_1 in <f_2, f_3>, A f_2 in <f_3>, A f_3 = 0 exists (A_Q = 0: any eigenbasis; image <e>,
  e = Ag with g, e in one eigenspace: if zeta ~ e take f_1 = g and f_2 an eigenvector of ker A not on <e>; otherwise
  f_1 = g, f_2 = e). The block-diagonal change of basis T (T_Q = [f_1 f_2 f_3]) commutes with C up to a permutation of
  nodes in Q, makes A strictly lower triangular, keeps all word pairings, stages 1..9 and the stages 13..24. In the new
  tableau X_a vanishes at 10, 11: type A with v0 = Jq, excluded by Section 3 (which applies to every tableau with
  d_4 = 4 at the left and the same right end). [X] The rank of the five polynomials J^2q, tJ^2q, J^3q, (t-w)Jq,
  t(t-w)Jq drops to 4 exactly at w in {0, 1} (gcd w(w-1)), so the rank alone would not exclude this case.
- **Two nodes** [P]: zeta has components in at least two eigenspaces; each needs A_0 != 0 there, so dimension >= 2:
  the nodes on 9..12 are la, la, ka, ka with la != ka, and m(C_0) = 0 for m = (t-la)(t-ka) = t^2 - s t + p. Then
  m(C)x_q, A^2x_q vanish through 12 (mq, J^2q in U_6(12)), and m(C)Ax_q (mJq) too, so g = J^2q, tg, Jg, mJq, tmq lie
  in U_7(12) cap t^2P, which has dimension 4 (dim U_7(12) = 5, K'(0) != 0). [X] The 5x5 minors have the lex Groebner
  basis {s^2 - 2s + 1 - p, p(s-2), p(p-1)}: (s, p) in {(2, 1), (1, 0)}. (2, 1) is m = (t-1)^2, la = ka: excluded.
  (1, 0) is {la, ka} = {0, 1}; p = 0 puts mq in t^2P too, and [X] the six polynomials (with mq) have rank 5 for every s
  when p = 0 (gcd of the 5x5 minors is 1): excluded. **Independent second reason** [P]: stage 9 is in the block, so
  y = c_9 is la or ka, and both solutions would need y in {0, 1}, against Section 1.
- Positive controls [X]: at (s,p) = (2,1) the direct rank is 4; opening I (q = t^2(t-1)^2) gives w in {0, 1} for one
  node (as in o14_qi_A_a 2.2, eta = 1); opening II at k = 1/3 (off the cubic) has a genuine two-node solution
  (s, p) = (22, 22) with la != ka and p != 0 (direct rank 4), so the same code finds the Gb-type solutions where they
  exist. Type A: the monomial v0 = t^2 drops rank for all w, a synthetic set drops exactly at w = 0.

## 5. Item 5 of `../o14_qi_A_a/CHECK.md`

[X] Confirmed: the rank condition alone admits (s, p) = (1, 0), i.e. {la, ka} = {0, 1}, besides la = ka = 1; it is
removed only by the p = 0 step (here: six polynomials of rank 5). But the p = 0 step was already present in the
sources: N2 Section 3 (b) treats "mq in t^2P" first and then says "D has only la = ka = 1" for the remaining case, and
N5 Section 7 cites `Dcheck.py`, whose header says it adds mq when p = 0 and computes a separate basis for p = 0 (I read
its first lines; not run). So N2 Section 6a / N5 Section 7 are correct as references; only the one-line summary omits
the p = 0 step. Item 5 is a wording remark, as o14_qi_A_a classed it.

## 6. Comparison with o14_qi_A_a (read after Sections 1-5)

Agreement on every computed item: A2 gcd 1; A1 {0, 1}; two-node Groebner basis identical; p = 0 excluded (they add
J(mq) and assume s != 0, I use mq alone and need no guard on s); stage 9 of order 6 and of order 5 as in their
`c5b_lemma1.log`; q = -60(1-u). Their code covers stage 9 only for Lemma 1; here stages 7, 8 and 10 were also computed,
with the special nodes found from gcds of minors rather than by substituting candidates. Their log reports
det Q_2(q) = 0 for this q; the route does not need dim Q_2(q) = 6, since (x_q)_9 != 0 follows from rank[q, Jq, tq] = 3.
Their text does not name the type-B block; it is 9..12 (Section 4). N1's "m = 0" at stage 8 (o14_qi_A_a remark 7):
with constant terms dropped, nu_1(r_8) = 12/x^3 times the scale, nonzero [X]; harmless either way.

## 7. Reproduction, open points

`cd code && ./run_all.sh` (sympy 1.14, laptop, about 15 s, well under 1 GB); output in `logs/`. Files: `fl.py`
(functional calculus), `s1_lemma1.py` (Section 1), `s2_typeA.py` (Sections 2-3), `s3_typeB.py` (Section 4 and
controls). Nothing is open for this route, given the quoted inputs (Q-a)-(Q-e).
