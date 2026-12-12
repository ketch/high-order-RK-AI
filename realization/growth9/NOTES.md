# Is d_9 >= 14 at every end?

Date: 2026-12-08. One AI agent. Not peer reviewed, not formalized.

**Added by the supervisor after the checks: yes. The two open cases O1 and O2 are closed in `../growth9b/NOTES.md`, which uses Lemmas 1 to 3 and Propositions 4 and 5 below.** Sections 1 to 4.2 were checked in `../checks/growth9/CHECK.md` (correct; Section 2 there closes five omissions). The parts used by `../growth9b/` were checked again in `../checks/growth9b/CHECK.md` and by ChatGPT in `../../cgpt/growth9-proof-check/README.md`; both add a detail to Lemma 3 (b) and to Proposition 4. Apart from the status line that follows, the text below is unchanged and describes the state before `../growth9b/`.

**Current status: d_9 >= 14 holds at every end (FINDINGS 153).** This note proves it [P]+[X] for all ends with dim F_4 = 3, except one subcase of opening I, state gamma (case O1); the case dim F_4 = 4 (O2) is not treated here. Both cases are closed in `../growth9b/NOTES.md`, and the general lower bounds improve from order 18 on (FINDINGS 153). No end with d_9 = 13 was found.

| case | status |
|---|---|
| dim F_4 = 3, states I/II alpha, I/II beta, types A and B, all degenerate planes | **d_9 >= 14 proved** [P], with a small exact computation [X] for one class of planes |
| gamma, N_9(q) != 0 (the row of stage 9 does not kill q) | **proved** [P]+[X] |
| gamma, N_9(q) = 0, opening II (then 18k^3-39k^2+25k-3 = 0) | **proved** [P]+[X] |
| gamma, N_9(q) = 0, opening I, no row of order >= 7 that acts as a multiple of f'(0) before the second stage of order exactly 6 | **proved** [P]+[X] |
| **O1:** the same with such a row | **open**. Such openings exist modulo 17 and 19; none was completed to d_9 = 13 |
| **O2:** dim F_4 = 4 | **open**, not treated; enumeration reached only stage 10 |

Uniform statement (Section 3), for every k: *if two spaces of rows are faithful, then d_(k+2) >= d_k+5.* It contains Theorem 2 of CHECK.md (k = 6) and is used here for k = 7.

Labels: [P] proved by hand here; [X] exact over Q or a number field; [M] modulo primes; [N] numerical; [Q] quoted.
[SP] = `writeup/proof/short_proofs.tex`; CHECK.md = `../checks/order16_end/CHECK.md`.

## 1. Notation, consequences

A, C = diag(c_i), eta, E_k, F_k, d_k, V_k = tP_(k-1), J, pivots, R_k(m), faithful, U_k(m), Z = A^2-CA+AC, (K0), (Z): CHECK.md, Section 1.
K_k(m): the rows in R_k(m) that act as 0 on V_k (so faithful means K_k(m) = 0). *Order* of a stage i: the largest k such that i is not a pivot of F_k; r_i: a row of that order that ends at stage i.
The r_i with order >= k, i <= m, are a basis of R_k(m), and d_k is the number of stages >= 2 of order < k. "F_k is exhausted at m": all pivots of F_k are <= m.
Q_j(S): span of all words of length <= j in J and t applied to the polynomials in S. I_j(x): f -> j-fold integral of f from 0 to x; I_0(x) is the value at x. e_j: coefficient of t^j. x-node: stage with node x.
**Assumption from here on:** the tableau has the fewest stages, p >= 18, d_5, ..., d_9 = 5, 7, 9, 11, 13. So from stage 7 on there are exactly two stages of each of the orders 5, 6, 7, 8 and all others have order >= 9. d_9 = 13 forces these dimensions (d_5 >= 5 and lem:two).

**Consequences if d_9 >= 14 were proved for all ends** (count redone): d_k >= 2k-4 for k >= 9, so for p = 2q >= 20: n >= q+1+(2q-4)+(2q-6) = 5q-9, and p = 18: 10+14+11 = 35. For p = 2q+1 >= 19 with an end column: q+1+(2q-4)+1+(2q-4) = 5q-6.
That is 35, 39, 41, 44, 46 at p = 18, ..., 22 (now 34, 37, 39, 42, 44). For odd p without an end column one needs the addition in CHECK.md, Section 6 [Q].

**Four facts [P].**
- (F) If K_(k-1)(m-1) = 0, then K_k(m) = 0 (CHECK.md, Lemma 1).
- (Inj) If K_(k-1)(m) = 0, r in R_k(m) and rA = 0, then r = 0: r kills t^2..t^k, so rC acts as 0 on V_(k-1), rC = 0, and (K0).
- (E) If r in R_k(m) satisfies rC = xr, it acts on V_k as a multiple of t^i -> x^i (of e_1 if x = 0). So two independent such rows with the same x contradict K_k(m) = 0.
- (Z0) For r in R_k ending at m with node x put l = rA, s = r(C-x). s is 0 at all x-nodes. rZ = l(C-x)+(l-s)A, and this is 0 if K_(k-2)(m-1) = 0.

## 2. Tails [P]

Let F_k be exhausted at m. For j <= k the columns of E_j that vanish on 1..m are determined by their polynomials (U_j(m)), and A, C act on them as J, t: U_(k-1) -> U_k. A stage i > m with node c gives f_i in U_k^* with
 f_i((t-c)y) = 0 and f_i(Jy) in the span of the f_j(y), j < i, for y in U_(k-1)(m).   (T)
The f_i span U_k(m)^*, because 2k <= p. The *closure* of a space Q_L(S) in U_k(m), S in U_(k-L)(m): all functionals on it that can be built with (T), y in Q_(L-1)(S). It must be everything.

**Lemma 1 (monomials).** *t^a is not in U_j(m) if F_(j+2) is exhausted at m.* Let y be its column and y' = Cy. Then Cy' = (a+2)Ay' (both have the polynomial t^(a+2)), y' is 0 at 0-nodes, so y' = (a+2)C^+Ay' and y' = 0, against uniqueness of polynomials.

**Lemma 2.** *Let v != 0 be in U_j(m) and F_(j+3) exhausted at m. Then dim Q_2(v) = 6.*
Proof. Let w = Jv, u = Jw. A relation is Q u''+l u'+c u = 0 with deg Q <= 2, deg l <= 1. u vanishes at 0 to an order a >= 3, so Q = t(q1+q2 t), l(0) = -(a-1)q1.
If Q = 0, v is a monomial (Lemma 1). J of the relation is Q w+(l-Q')u+(c-l'+Q'')Ju = 0.
Let f have node c0 and g(y) = f(Jy), g in the span found before. (T) for y in Q_2(v) gives g(tv) = c0 g(v)-g(w), g(tw) = c0 g(w)-g(u), Q(c0)f(v)+l(c0)g(v)+c g(w) = 0, Q(c0)g(v)+(l-Q')(c0)g(w)+(..)g(u) = 0.
*q1, q2 != 0*, x = -q1/q2. g = 0: c0 = 0 or x, f supported on v, tv. Next g(v) != 0, g(w) = 0: g(tv) = c0 g(v), Q(c0) = 0, l(c0) = 0, so c0 = x (l(0) != 0) and l(x) = 0; one new functional h with h(w) = 1, h(tw) = x. Next g = ..+kh, k != 0: g(tw) = c0 g(w) gives c0 = x, and (l-Q')(x) = -Q'(x) = 0, a contradiction. The closure has dimension <= 3.
*q2 = 0*: only c0 = 0, l(0) != 0: dimension <= 1. *q1 = 0*: then l(0) = 0, only c0 = 0; the functionals v -> 1 and w -> 1 (tv, tw -> 0); then g(tv) = 0 = -g(w) stops: dimension <= 2.
But dim Q_3(v) > 3. (For a combination of two consecutive monomials Q_2(v) is smaller; the argument is the same.) QED

**Lemma 3.** *Let U be a plane in V_j with dim Q_1(U) <= 4.*
(a) *If U is in U_j(m) and F_(j+2) is exhausted at m, then JU = <z1,z2> with t z1' = a z1-g z2, (t-x) z2' = -g' z1, x != 0, a >= 2 (exponents (0,0) at x).*
(b) *If v != 0 is in U and in U_j(m), then F_(j+3) is not exhausted at m.*
Proof. For a basis y of U there are two relations (tB+A0)y+G Jy = 0 with 2x2 matrices. If det(tB+A0) = 0 identically, U is spanned by two consecutive monomials (normal form of the pencil); then (a) is Lemma 1 and (b) is Lemma 2.
Otherwise A0 is singular, because z = Jy vanishes at 0 to an order a >= 2, and the lowest coefficient n0 of z satisfies A0 n0 = 0, m0(aB+G)n0 = 0 for m0 A0 = 0.
A functional with node c is given by al = f(y), be = f(Jy) = g(y), ga = f(J^2y) = g(Jy), with g(ty) = c be-ga and (cB+A0)al+G be = 0, (cB+A0)be+(G-B)ga = 0. First step: det(cB+A0) = 0, al in the kernel.
- det = const*t: second step needs m0 G n0 = 0, but m0 G n0 = -a m0 B n0 != 0. Closure of dimension 1.
- det = const*t^2: only c = 0. If A0 = 0, U is spanned by two monomials and the closure has dimension 2 (G is invertible). If A0 != 0, the second step gives one more functional and the third one stops. Dimension 2.
- det = const*t(t-x), kernels n0, nx, left kernel mx at x. c = 0 is impossible in the second step, as above. c = x needs mx G nx = 0, which means exponents (0,0) at x; this is the form in (a) (basis n0, nx). Otherwise the closure has dimension 2, less than dim Q_2(U). This proves (a).
(b) By Lemma 2 dim Q_2(v) = 6. The relations, t and J times them give dim Q_2(U) <= 6, so Q_2(v) = Q_2(U) contains U, and (T) holds for y in Q_2(U). In the last case let h be the functional of the second step at x (h(Jy) = nx) and g = s0 n0+sx nx+k h, k != 0. (T) for tJy gives x nx = c nx, so c = x; then g(ty) = x g(y)-g(Jy) gives x s0 n0 = k nx, a contradiction since n0, nx are independent. The closure has dimension <= 3 < 6. QED

*Test [M]* (`closure_test.py`, P = 101): all examples agree (closures of dimension <= 3 at length 3; at length 2 only planes with exponents (0,0) pass).

## 3. The ladder [P]

**Proposition 4.** *Let b1 < b2 < ... be the stages that are not pivots of F_k, and suppose that there are at least six. If K_(k-1)(b3) = 0 and K_k(b5) = 0 and the orders of b1..b4 are k, k, k+1, k+1, then b5 and b6 do not both have order >= k+2.*
Below k = 7; the b_i are 11..16 or (10 or 11), 12, ..., 16 or 10, 11, 13, ..., 16. Write psi, chi for the rows of b1, b2, M = <psi,chi>, w = c_(b2); g1, g2 for b3, b4, y1, y2 their nodes, G = <g1,g2>; f1, f2 for b5, b6.
By (F), K_7(b4) = K_8(b5) = K_9(b6) = 0 and K_8(b4) = 0. A is injective on R_7(b3), R_8(b5) by (Inj), and on <f1,f2>: if fA = 0, then fC = c f+s, sA = 0 by fZ = 0, so s = 0 and f = 0. All rows gZ, fZ below are 0.

*Level 1.* g1A = l1, g1(C-y1) = m1 in M. g2A = al g1+l2, g2(C-y2) = m2 in M (if y1 != y2 subtract a multiple of g1; if y1 = y2 the entry at b3 gives this). m_i is 0 at y_i-nodes.
 l1(C-y1)+(l1-m1)A = 0   (1),   al(l1+m1+(y1-y2)g1)+l2(C-y2)+(l2-m2)A = 0   (2). So al(y1-y2) = 0.
**(S1) al = 0.** l1, l2 are a basis of M. If y1 = y2 = y: some l in M has a chi-part, so w = y by the entry at b2; all m are then multiples of psi; the combination with l = psi gives c_(b1) = y by the entry at b1, so m1 = m2 = 0, against (E). So y1 != y2, and then g2 is 0 at b3.
**(S2) al = 1, y1 = y2 = y.** If l1 has a chi-part, then w = y, m1 is 0 at b2, and the entry of (2) at b2 is that of l1, a contradiction. So l1 = psi (scaled), and l2 is a multiple of chi after subtracting a multiple of g1 from g2.
 If w = y, then m1, m2 are multiples of psi, (1) gives c_(b1) = y, so m1 = m2 = 0, against (E). So w != y. If l2 = 0, the entry of (2) at b2 gives m1 in <psi>, then c_(b1) = y, m1 = 0, and (2) is g1A = m2A, g1 = m2, a contradiction. So we may take **l2 = chi**, and the entry of (2) at b2 gives m1 = mu psi+(y-w)chi.

*Level 2.* f1A = l, f1(C-x) = s, l and s in G, s = 0 at x-nodes, l(C-x)+(l-s)A = 0   (P). f2A = a f1+l', f2(C-x') = be f1+s'. The coefficient of f1 in f2Z is a(x-x') = 0.
**(O1) a = 0.** After subtracting a multiple of f1, (l',s',x') satisfies (P) too, and l, l' are a basis of G.
 If x = x': as in (S1), c_(b4) = x, c_(b3) = x, s = s' = 0, against (E). So x != x'. An element with a g2-part has x = y2, so we may take l = g2+a' g1, x = y2, s = s0 g1, and l' = g1, s' = si g1+ta g2.
 (S1): (P) for l' gives x' = y1, si = 0 (entry at b3), m1 = ta l2-l1. (P) for l gives a' = 0, m2 = s0 l1-l2. By the entry of (1), (2) at b2, exactly one of l1, l2, say l_j, has a chi-part, and y_j = w. So m_j is 0 at b2, but it equals a multiple of psi minus l_j there. Contradiction.
 (S2): s0 = 0 (entry at b3, node y); the coefficient of g1 in (P) for l is 1. Contradiction.
**(O2) a = 1, x = x'**, be = 0 (entry at b5). f2Z = 0 reads l+s+l'(C-x)+(l'-s')A = 0   (Q), s and s' are 0 at x-nodes.
 If l has a g2-part, x = y2, and the entry of (Q) at b4 is that of l: contradiction. So l = g1, s = si g1+ta g2, y1-x = ta al, and l' = la g2 after subtracting a multiple of f1 from f2.
 (S1): x = y1, si = 0; the coefficient of g1 in (Q) is 1. Contradiction.
 (S2): (P) gives x = y-ta and m1 = (si-1)psi+ta chi. So ta = y-w, **x = w**. The coefficients of g2, g1 in (Q) give la = -1, s' = si' g1+si g2, and then m2 = -(1+si)chi-si' psi.
 Entries at b2 (node w): g1 = m1/(w-y) = -chi, g2 = m2/(w-y) = (1+si)chi/(y-w). So s = -si chi+(1+si)chi = chi != 0 at b2. But s must be 0 at w-nodes. **Contradiction.** QED

**Proposition 5.** *Let F_7 and F_8 be exhausted at 12 (so R_7(12) has two rows, both of order 7) and K_6(12) = 0. Then d_9 = 13 is impossible.*
Proof. K_7(13) = K_8(14) = K_9(15) = 0. Stage 13 has order 8 (R_8(12) = 0 and (K0)).
*Stage 14 has order 8.* Otherwise f in R_9(14): fA = g1, f(C-x) = mu g1, (Z0) gives c_13 = x = y, mu = 0, g1(C-y) = -g1A, so m1 = -l1 and by (1) l1(C-y)+2l1A = 0. At the last stage of l1 the node is y, and m1 is 0 there. Contradiction. So **F_9 is exhausted at 14**.
*K_6(13) = 0.* Otherwise U = U_6(12) = U_6(13), a plane, and R_7(13) (three rows, faithful) kills Q_1(U), so dim Q_1(U) <= 4. Stage 14 leaves some v != 0 of U in U_6(14). Lemma 3 (b).
*K_7(15) = 0.* Otherwise K_6(14) != 0 by (F), so U_6(14) = U_6(13) = <v>; K_7(14) = 0, so U_7(14) = <v,tv,Jv> (v is not a monomial), and stage 15 kills it. Then the three rows of R_8(15), which is faithful, kill Q_2(v), so dim Q_2(v) <= 5. Lemma 2.
Now Proposition 4 with k = 7. QED

For k = 6, Proposition 4 gives d_8 >= 12 if K_5(11) = 0 (type B) and K_6(13) = 0: a shorter proof of Theorem 2 of CHECK.md. *For larger k* I have no reason why the faithfulness conditions should hold: R_(k-1)(b3) has three rows more than the stages of order exactly k-1, so d_(k-1) matters. No statement for all k was obtained.

## 4. Reaching K_6(12) = 0 when dim F_4 = 3

From CHECK.md, Section 3: openings I, II, q, N_7, K_4(7) = 0, Piv F_6 = {2..8}. So K_5(8) = K_6(9) = K_7(10) = K_8(11) = 0, stage 9 has order exactly 6 (row rho). r_7, r_8 kill Jq and r_7 kills q, tq.

### 4.1 K_5(9) = 0 (alpha, beta, and gamma with rho(q) != 0)
V = U_5(9) is a plane; K_6(10) = K_7(11) = 0.

**Stage 10 of order 6.** F_7 is exhausted at 10.
*K_5(10) = 0.* Otherwise V = U_5(10), R_6(10) is faithful with two rows and kills Q_1(V), so dim Q_1(V) <= 4, and V has the form of Lemma 3 (a). V contains Jq (alpha, gamma: rho A does not involve r_8, or r_8 kills q) or (t-c_8)q (beta: c_8 = c_9 =: h, and rho(C-h) is 0 at stage 8, so it is a multiple of r_7). These have degree 5, so JU in Lemma 3 (a) has degree 6, and 2 <= a <= 5: four families with one parameter x.
**[X]** (`planes_e1b.py`, Groebner bases over Q): in none of them Jq or (t-h)q is in V and N_7 kills V. *Control* (`planes_e1b_check.py`): the 28 points where Jq or (t-h)q is in V were computed; N_7 kills this element to 1e-47, as it must, and not the rest of V.
*Stage 12 does not have order 8.* K_6(11) = 0, so for g in R_8(12): gA = psi, c_11 = c_12 = x, gC = xg, psi(C-x) = -psi A. psi Z is in R_5(10), so it is 0: psi A(C-x) = -2 psi A^2. Let e be the last stage of psi A (9 or 10). The second equation gives c_e = x, the first one c_e != x. Contradiction. So F_8 is exhausted at 12.
*K_6(12) = 0.* Otherwise U_5(11) = U_5(10) = <v0> and stage 12 kills U_6(11) = <v0,tv0,Jv0> (v0 is not a monomial). K_7(12) = 0, so dim Q_2(v0) <= 5, and v0 is in U_5(12). Lemma 2. **Proposition 5 applies.** (v0 is the polynomial of type A.)

**Stage 10 of order 7.** As before r_10A = rho, c_9 = c_10 = s, r_10 = I_0(s), rho = I_1(s), rho A = I_2(s), s != 0. In the states alpha, beta K_4(8) = 0, and the argument just given, one level lower, is a contradiction. So the state is gamma, r_7 and r_8 kill q and tq, and I_2(s)(q) = I_3(s)(q) = 0.
[X] (`special_exact.py`) Opening I: impossible (`resultants.py`: the resultant is 1/317520000). Opening II: 196k^4-672k^3+713k^2-147k+7 = 0, and then N_7, I_2, I_1, I_0 are independent on V_5, so K_5(10) = 0 and U_5(10) = <v0> with dim Q_2(v0) = 6.
Stage 11 does not have order >= 7 (psi = r_10 in the role of g1: r_11A = r_10 after subtracting, (Z0) gives equal nodes and then rho = const*rho A). So F_7 is exhausted at 11. K_6(11) = K_7(12) = 0. Stage 12 of order 8 would give r_10 = I_1(y) on V_7, but it is I_0(s). K_6(12) != 0 would give dim Q_2(v0) <= 5. **Proposition 5 applies.**

### 4.2 K_5(9) != 0 (gamma with rho(q) = 0)
rho kills Q_2(q), so dim Q_2(q) <= 5. [X]: this holds for opening I, and for opening II iff 18k^3-39k^2+25k-3 = 0 (k != 0). In both cases the exponents at x are (0,e) with e != 0, 1, and (J^2q)(x) != 0 (`special_exact.py`). Opening I: x = 1, e = 4.
U_5(9) = <q,tq,Jq>. A row with r(q) != 0 that is the first such row has a node c in {0,x} and leaves P_c = <(t-c)q,Jq>, a plane with dim Q_1 = 4 and exponents (0,e) or (0,e-1) at x. By Lemma 3 (a), **P_c is not in U_5(m) if F_7 is exhausted at m**; by Lemma 2 q is not in U_4(m).
*Stage 10 of order 6:* F_7 is exhausted at 10, and q or P_c is left. Contradiction.
*Stage 10 of order 7 and r_10(q) != 0:* K_6(10) = 0, K_7(11) = 0.
- *Stage 11 of order 6.* It must reduce P_c, so U_5(11) = <v>, K_6(11) = K_7(12) = 0. Stage 12 of order 8 would give r_10 = I_1(y), y = c_10 != 0, so y = x; but r_10(Jq) = 0 and (J^2q)(x) != 0. So F_8 is exhausted at 12, and K_6(12) = 0 by Lemma 2 as in 4.1. **Proposition 5 applies.**
- *Stage 11 of order >= 7, opening II.* dim Q_3(q) = 7, so a row of order 7 is determined by its values on Q_3(q). Since e != 1, r_11A has no r_10-part, r_11 has the other node of {0,x} and order 7, and there is no third row of this kind. So stage 12 has order 6, F_7 and F_8 are exhausted at 12, U_5(11) = <Jq>, dim Q_2(Jq) <= 5, so stage 12 does not kill Jq (Lemma 2) and K_6(12) = 0. **Proposition 5 applies** (b1, b2 = 10, 11).
- *Stage 11 of order >= 7, opening I:* case O1.
*Stage 10 of order 7 and r_10(q) = 0:* opening II: r_10 kills Q_3(q) = V_7, against K_7(10) = 0. Opening I: case O1.

### 4.3 What is missing
**O1.** Opening I, q = t^2(t-1)^2, Q_3(q) = t^2P_5, so e_1 (f -> f'(0)) kills Q_3(q). Then rho acts as a multiple of e_1 and rho A = 0. Rows of order 7, 8, 9 that act as e_1, with rA = 0, can follow before the second stage of order 6, and they give freedom in the conditions "s is 0 at the x-nodes", so the steps above do not apply.
All rows of order >= 7 before the second stage of order 6 act on V_7 as combinations of e_1, e_2, ... [P]. By 4.2 two of the functionals on <q,tq> must be used up before F_7 is exhausted, so some row with e_2 (node 0) and the second stage of order 6 (node 1) are needed [P if only e_1, e_2 occur].
**O2.** dim F_4 = 4. From d_5 on the dimensions are the same, so Proposition 5 can be used. The first eight stages have to be classified, as in Section 3 of CHECK.md, then Section 4.1 repeated without q.

## 5. Enumeration [M]

`grow.cpp` (own code): openings stage by stage, in terms of the rows r_i (A is not needed), all nodes in F_P, merged by the functionals of R_k(m), with at most CAP random representatives per class. So it is **not exhaustive** in the hidden parameters. It applies test (T) whenever some F_k is exhausted (nodes in F_P only).

| run | result |
|---|---|
| alpha, beta, d_9 = 13, P = 17, 19, 23 | openings with stages 13, 14 of order 8 that pass (T): 4, 0, 2 classes; **none has a stage 15 of order 9** (`grow_17_ab.log`, `grow_23_ab.log`; P = 19 not stored) |
| control: the two known openings of orders 20 to 23, P = 29 | `control_known.py` predicts p, w = 12, 20 (II alpha, k = 7) and 21, 23 (I beta, x = 24). With d_8 = 11 only (KM = 8) **both are found with these nodes** and continue to stage 17; with d_9 = 13 neither has an opening beyond stage 13 that passes (T) |
| gamma, P = 17, 19 | stopped by the time limit at stages 20 and 16: no opening contains all 13 pivots of F_9; what remains is case O1 with more and more stages of order 9. Undecided |
| dim F_4 = 4, d_3 = 3 or 2, P = 13 | stopped at stage 10. Undecided |

At P = 17, 19, 23 the known openings are invisible: p = w, or p, w not in F_P (`control_known.log`).
**Stored methods [N]** (logs in `../checks/order16_end/logs`): 54 ends, smallest d_9 = 14, with d_5, ..., d_9 = 5, 7, 9, 11, 14 or 5, 7, 10, 12, 14. No contradiction to anything here.

## 6. For a checker

Hardest points: Lemma 3 (the cases of the pencil, and dim Q_2(U) <= 6 when B is singular); Proposition 4, case (S2)(O2); in 4.2 the sentence that there is no third row (opening II).
Node 0: stage 1 is not compared; x = 0 is allowed in Section 3, where only entries at stages >= 2 are used. Coinciding nodes are used only through "s is 0 at x-nodes". b is not used except for p >= 18 (uniqueness of polynomials in E_9) and lem:opening, lem:two.
An error on the way: the first control failed because it imposed d_9 = 13 on openings with d_9 = 14.

## 7. Programs (laptop, each under 1 minute)

    clang++ -O2 -std=c++17 grow.cpp -o grow                     (build outside the repository)
    STATE=ab FROM=13 ./grow 17 3 9 22 12 1;   STATE=ab FROM=13 ./grow 23 3 9 22 3 1;   STATE=g FROM=12 ./grow 17 3 9 22 4 1
    FIX=6=7,7=7 STATE=ab FROM=14 BAD=1 ./grow 29 3 8 17 12 1;   FIX=8=24,9=24 STATE=ab FROM=14 BAD=1 ./grow 29 3 8 17 12 1        (controls)
    ./grow 13 4 9 24 3 1;   ./grow 13 42 9 24 3 1               (dim F_4 = 4, d_3 = 3 and 2)
    python3 planes_e1b.py;  python3 planes_e1b_check.py;  python3 special_exact.py;  python3 resultants.py;  python3 closure_test.py;  python3 control_known.py
