# DIRK methods: no growth 2, 2 from degree 11 on (ends with an explicit first stage)

Date: 2026-12-09. One AI agent. Not peer reviewed, not formalized.

**Checked twice, separately:** `../../checks/dirk_lower3a/CHECK.md` (line by line) and `../../checks/dirk_lower3b/CHECK.md` (from the statements, with searches for counterexamples). Theorem 1 and the bounds are correct. What was missing or wrong here:
- *Lemma 6, e0 = 1:* the formula for rho D is justified only if M is a b-stage. Closed in two ways: the second check (2.1) treats the case that M is an a-stage; the first check (2.1) shows that this case does not occur, because the last b-stage always comes after the last a-stage. **So Lemma 5 and all cases with both b-stages before the second a-stage are not needed.**
- *Lemma 5, Case 1a,* has a wrong formula (first check; Lemma 5 is not needed).
- *Section 9, "x = 5 does not occur":* true only with an additional condition in `tails3.cpp` (second check).
- Smaller omissions are closed in the checks.
All bounds for orders 12 to 100: `dirk_bounds.txt`.

**Status.** d_k = dim F_k. DIRK: A lower triangular, any diagonal; characteristic 0; only linear problems; tableaux with the fewest stages for their order.

| question | answer |
|---|---|
| (A) growth 2, 2 | **Theorem 1 [P]: d_(k+2) >= d_k+5 for k >= 11, k+2 <= p/2, at every end of type O** (before: k >= 15). By hand, given the quoted results. Ends of type N: not treated, the old K >= 15 is used there. |
| stage bounds [X] | **51, 55, 57, 60, 63, 66, 69, 72 at orders 26 to 33** (before 50, 53, 55, 58, 60, 63, 65, 68); 75, 78, 81, 84, 87, 90, 93 at 34 to 40 (before 71, 75, 77, 80, 83, 87, 89). All orders to 100: `logs/bounds3.log`. **Orders 18 to 25 do not change.** |
| (B) d_10 >= 14 | Open, not attempted directly. It is the statement "no growth 2, 2 at k = 8" if d_8 = 9. Section 9 says how far the present method is from it. |

With k >= 10 in place of 11 one would get 46, 50, 52 at orders 24, 25, 26; with k >= 9 also 41, 45 at 22, 23; with k >= 8 (which is (B)) 36, 40, 42 at 20, 21, 22.

Labels: [P] proved by hand here; [X] exact; [M] modulo a prime; [N] numerical; [Q] quoted; [H] heuristic.
[D] = `../lower/NOTES.md`; [L2] = `../lower2/NOTES.md`; [L2b] = `../../checks/dirk_lower2b/CHECK.md`; [G9], [G10], [G11], [G12] = `../../growth9/`, `growth10/`, `growth11/`, `growth12/NOTES.md`; [C10], [C11] = `../../checks/growth10/CHECK.md`, `../../checks/growth11a/CHECK.md`.

## 1. Notation

As in [L2], Section 1, type O: k = K, T_k = polynomials of degree <= k that vanish at 0, J = integral from 0, V_j(s) = rows on the relevant stages <= s orthogonal to F_j, U_j(s) = elements of T_j killed by V_j(s). **a-, b-, c-stage**: order k, k+1, >= k+2. The assumption g = h = 2 means two a-stages and two b-stages. V_j = V_j(s) if s is clear.
W = U_k(s), W1 = U_(k+1)(s), x = dim W, b = dim W1-x (= kappa+1 in [L2]). **X = 0** at s: no nonzero row of V_k(s) acts as 0 on T_k. s_X: first stage where this fails.
At the start x = k, b = 1. New a-stage: x-1, b+1. Old a-stage: no change. New b- or c-stage: x-1. *Down* stage (b- or c-stage): b-1. Idle: no change, only if X != 0. At the end x = 0.
Q_1(W) = W+tW+JW. For a functional f: (fS)(w) = f(Jw), (fT)(w) = f(tw); TS = ST+S^2 (first letter applied first to f). I_m(y): m-fold integral up to y, I_0 the value; I_mS = I_(m+1), I_mT = y I_m-m I_(m+1). s^n: the functional with value 1 at t^n/n! and 0 at the other monomials.
*Implicit / explicit stage*: a_ii != 0 / = 0. A state is *exhausted* if both a- and both b-stages are used (all later stages are c-stages).
**(N)** If a row u ends at a stage with node c, then u(D-c) is 0 at all stages with node c. (D is diagonal.)

Quoted: [L2]: facts (a) to (e), Lemma 3 (X = 0 at s: a row w of V_(k+2)(s) ends at an explicit stage and wDA = wAD+wA^2), (d) (X = 0: A is injective on V_(k+1)(s)), Lemma 4 (i) (a block of c-stages with b = 2 has at most 3 new stages), Lemma 5 (X = 0, one b-stage: dim V_(k+1) <= 3; for three rows s_3A = s_2, s_2A = s_1, s_3D = xi s_3, s_2D = xi s_2-s_1). Here xi != 0, because otherwise s_3 acts as a multiple of s^1 and s_2 acts as 0. So s_3, s_2 act as I_0(xi), I_1(xi).
If b = 1 and x > 0, then W = t^dP_m. No a-stage in between: at most one new stage, or two if the second one kills W ([L2], Lemma 4 (ii)).

## 2. New c-stages are explicit; what carries over from [G10]

**Lemma 1 [P].** *Let s be a new b- or c-stage with diagonal entry a and node c, f the action of its row on W1 (before s). Then f(Jw) = a f(w), f(tw) = c f(w) on W. If s is a c-stage, a = 0.*
Proof. r(A-a), r(D-c) are in V_k(s-1), which kills W. For a c-stage they are in V_(k+1)(s-1), which kills W1. So r(tJw) = ac f(w) = r(Jtw), r(J^2w) = a^2 f(w), and tJ-Jt = J^2 gives a^2 f(w) = 0. QED
This uses no assumption on X. (Down and idle c-stages can be implicit.)

**So only the b-stages can be new and implicit,** and [G10], Lemmas 1 to 4, which concern functionals with f(Jw) = 0, f(tw) = c f(w), hold for all parts of the sequence in which no implicit stage is new. We need from there (Sigma(W): nodes c for which Phi_c(W) = {f on W1: fS = 0, fT = cf on W} has an element that is not 0 on W; W *regular*: W1 = Q_1(W)):
- (G1) W regular, b = 2, x >= 2: Sigma(W) is {0} or {0,X}, X != 0; f_0 = "lowest coefficient" is in Phi_0(W); dim Phi_X(W) = 1; dim Phi_0(W) = 1 unless W is spanned by monomials; elements for different nodes are independent on W. If W is not regular, W = t^dP_(x-1) and Sigma(W) = {0}.
- (G2) If the new stages are explicit until x = 0, b = 2 at the beginning and no a-stage comes: x <= 4 (repaired proof in [C10], 2.1).
- (G3) The node 0 used by two explicit new stages (no a- or down stage in between; *implicit new stages in between are allowed*): at one of the two W is spanned by monomials. The proof of [G10], Lemma 4 (i), uses only orders at t = 0 and that t is diagonalizable on U_k(s1)/U_k(s2).
- (G4) Nonzero nodes of consecutive explicit new stages at states with x >= 2 are equal.

**Lemma 2 [P].** *Let f be the functional of an implicit new stage at W.* (i) *If Q_1(n) is in W, then f(n) = 0.* (ii) *If t^i, t^(i+1) are in W, f is 0 on both. f is not 0 on at most one monomial in W. So a pair t^i, t^(i+1) in W stays in all states until an explicit stage with node 0 is new.* (Explicit stages with node != 0 vanish on all monomials of W.)
Proof. (i) is the computation of Lemma 1. (ii) f(t^(i+1)) = (i+1)a f(t^i) = c f(t^i). If f(t^i) != 0, then c = (i+1)a != 0 and f(t^(i+1)) != 0; if t^(i+1) is in W, also c = (i+2)a, a contradiction. So f(t^i) = 0 and f(t^(i+1)) = 0. QED

## 3. Exhausted states: x <= 3

**Lemma 3 [P].** *Let s be exhausted, b = 2, 2(k+1) <= p.* (i) *W does not contain t^d and t^(d+1).* (ii) *x <= 3.* (iii) *If x = 3, then W contains no monomial, and there are functionals f_0, f_X, psi on W1, independent on W, with f_0 as in (G1), f_X in Phi_X(W), X != 0, psi S = f_X, psi T = X psi on W; W is killed by three explicit stages with nodes 0, X, X in some order, and no down stage comes before.*

For explicit methods x <= 2 ([G10], Lemma 5). Here x = 3 cannot be excluded in this way [M] (`tails3.cpp`, closure test).

Proof. Columns with polynomials in W1 that vanish on the stages <= s are unique. For i > s let f_i on W1 be the entry at i, a = a_ii, c = c_i, g = sum over j < i of a_ij f_j. For the column y of w in W, A^2y-DAy+ADy = 0 (it is in F_(k+2) and vanishes up to s). So on W

    f_i(tw) = c f_i(w),  f_i(Jw) = a f_i(w)+g(w),  -a^2 f_i(w) = g(Jw)+g(tw)-(c-a)g(w).                                 (3.1)

The f_i span W1*.
(i) Let y be the column of t^d, y' = Dy. Then Dy = (d+1)Ay, and (3.1) gives Dy' = (d+2)Ay'. At the first nonzero entry i of y: c = (d+1)a. If c != 0, i is also the first one of y', c = (d+2)a, so a = 0 = c. So c = 0. If t^(d+1) is also in W, the same holds for its column y'. But y' = Dy is 0 at nodes 0, so y' = 0, against uniqueness.
So W is regular if x >= 2, and a down stage with x > 0 comes only when W = <t^d'> (b = 1 gives W = t^dP_m).
*The span S of the functionals found so far.* As long as there is no down stage and W is not killed, S is independent on W. By (3.1) an implicit stage has f_i in S on W (S is closed: f_jS, f_jT are in S on W), so f_i is in S, otherwise the stage is down. For explicit stages the proof of [G10], Lemma 5, gives that f_i is in L = <f_0,f_X,psi>, except in the case g = al f_0, al != 0, c = 0. There one needs f_i(tw) = 0, f_i(Jw) = al f_0(w), and this is possible only if {w in W: order > o} (o the lowest order in W) is spanned by monomials.
*Exceptional case, x >= 3.* W = <u>+x-1 monomials, no two consecutive. dim Q_1(W) = x+2 >= 1+2(x-1) gives x = 3, and tu in Q_1(W) gives W = <t^(e-1)+ka t^(f-1), t^e, t^f>, f > e+1, ka != 0 by (i). Evaluate (3.1) with g = 0, then g in <f_0>, then g in <f_0,chi>, chi(t^e), chi(t^f) the only nonzero values, chi(t^e)+ka chi(t^f) = 0. For a component mu chi, mu != 0, of g:
 a = 0: g(t^e) = c f(t^e)/(e+1) and g(t^(e+1)) = 0 = c^2 f(t^e)/(e+2), so g(t^e) = 0, a contradiction. a != 0: f(t^e) != 0, and c = 0 or c = (e+2)a; also c = 0 or c = (f+2)a. So c = 0, and then f is in <f_0,chi>. So the f_i span at most two dimensions. Contradiction. (W spanned by monomials: x <= 2 by (i).)
*Otherwise S is in L until a down stage.*
*W contains no monomial:* no down stage; W must be killed by S in L, so x <= 3, and x = 3 needs S = L. This is (iii).
*W contains t^d and x >= 3.* f_X(t^d) = 0 and psi(t^d) = 0 (psi(t^(d+1)) = (d+1)f_X(t^d) = 0 = X psi(t^d)). Put W'' = {w in W: f_0(w) = f_X(w) = 0}.
 **(3.2)** *If f_0, f_X are in Phi_0(W), Phi_X(W), W regular, then w' and tw' are in W for w in W''.* (f_0, f_X are a basis of the functionals on W1/JW, and both vanish on w and tw. So w and tw are in JW.)
 - *d > o.* f_0(t^d) = 0. So t^d is not killed by S, a down stage comes at <t^d>, and S has rank x-1 in {2,3} on W. If f_X exists, t^d is in W'', and t^(d-1) is in W by (3.2), against (i). If f_X does not exist, S has rank <= 1. Contradiction.
 - *Only d = o.* W is killed by L, or a down stage comes at <t^o> (so x = 3 and S = <f_X,psi>, since f_0(t^o) != 0). In both cases f_X, psi exist. W^ = W cap ker f_X contains t^o, is regular by (i) (x = 3 in both cases), and f_0, psi are independent on it by (G1). So dim W'' = 1, W'' = <v>, psi(v) != 0. By (3.2) v', tv' are in W, and psi(v) = psi(Jv') = f_X(v').
 (3.2)-type argument for W^: (t-X)v' is in W^ (v is in W^ cap ker f_0, so (t-X)v is in JW^). So (t-X)v' = al t^o+be v. Apply psi: psi((t-X)v') = 0 (v' in W), psi(t^o) = 0, so be = 0. But t-X does not divide t^o, and v' != 0. Contradiction. QED

## 4. At most one b-stage left: x <= 5

**Lemma 4 [P].** *Let b = 2, no a-stage left, at most one b-stage left. Then x <= 5. With two b-stages left x <= 9.*

Proof. The second claim: at most 3 new c-stages, then a b-stage, then 5. A down stage while x > 0 leaves at most 2 new stages.
First claim: n1 <= 3 new c-stages, then the b-stage, then n2 <= 3 (Lemma 3). If a down stage comes before the b-stage, x <= 3+2. If the b-stage is not new, or new and explicit, x <= 4 by (G2). So let it be new and implicit, with functional f, and x >= 6. Take the last state with x = 6: **(n1,n2) = (3,2) or (2,3)**. Let E = U_(k+1) at the end (dimension 2), or before a down stage that comes while x > 0.
*Multiplicities.* t is diagonalizable on W with respect to E, so a node y != 0 occurs at most twice (dim {e in E: e(y) = 0} <= 2). If a down stage comes at <t^d'>, E has dimension 3, contains t^d', t^(d'+1), and y occurs at most once.
*Step 1: the nodes before the b-stage are X, X (and 0 once if n1 = 3), X != 0.*
 n2 = 3: the node 0 is used later at a state without monomials (Lemma 3). If it were also used before the b-stage, by (G3) that state W_j is spanned by monomials, dim W_j >= 5. The next state contains at least dim W_j-2 >= 3 monomials; nodes != 0 remove none, f at most one (Lemma 2). So the exhausted state with x = 3 contains a monomial, against Lemma 3 (iii).
 n2 = 2: suppose that 0 is used twice among the first three. One of the two states, W_j, is spanned by monomials. *First use at W_j:* after it no node != 0 can be used before the second use ([C10], 2.1), so the order is X, 0, 0 or 0, 0, X; after both uses the state is W_j cap tW_j (minus nothing), which contains two consecutive monomials (dim W_j = 5: three monomials in two runs; dim W_j = 6: the same, and the node X is then impossible).
 *Second use at W_j, not the first:* dim W_j = 5 is followed by X, impossible by [C10], 2.1; dim W_j = 4: the next state contains two consecutive monomials, or it is <t^a-r t^b, t^(a+1), t^(b+1)>, r != 0. There f is 0: f(t^(a+1)) != 0 needs c = (a+2)a_ii, f(t^(b+1)) != 0 needs c = (b+2)a_ii, so one of them is 0, and f at t^a-r t^b gives c = (a+1)a_ii (or c = (b+1)a_ii), a contradiction; if both are 0, f = 0.
 Two consecutive monomials stay until the exhausted state (Lemma 2), against Lemma 3 (i). So 0 occurs at most once, X at most twice (all nodes != 0 are equal, (G4)), and n1 = 3 gives {0,X,X}. (If a down stage comes at <t^d'>, X occurs only once, and n1 = 3 is impossible.)
*Step 2: f_0, f_X, psi on W (x = 6), independent on W, f_0, f_X as in (G1), psi S = f_X, psi T = X psi on W.* The c-stages form a block in which A^2 = 0, AD = DA on the quotient and D is diagonalizable ([L2], Lemma 4 (i)). Hence the functional of the first X is in Phi_X(W) even if 0 was used before, and the second one satisfies psi T = X psi, psi S = const f_X; const != 0 since dim Phi_X(W) = 1. f_0 is in Phi_0(W) in any case. W is regular (X is in Sigma(W)). W cap ker f_X is regular, since no node X is possible at t^dP_m; so f_0, psi are independent on it by (G1).
*Step 3.* Let V3 = {w in W: f_0 = f_X = psi = 0}, dim V3 = 3, M = V3' (derivatives), so V3 = JM, dim M = 3. By (3.2) M and tM are in W. f_X(v') = psi(Jv') = 0 and f_X(tv') = X f_X(v') = 0. So **M+tM is in W^ = W cap ker f_X, of dimension 5.** Q_1(V3) = J Q_1(M) is killed by f_0, f_X, psi in W1, so dim Q_1(M) <= 5.
 For a functional f on Q_1(V3) with fS = af, fT = cf on V3 put f^ = f(J .). From J(tm) = tJm-J^2m: **f^(Jm) = a f^(m), f^(tm) = (c-a)f^(m) for m in M.**   (4.1)
 *Case dim(M+tM) = 4.* M = hP_2, h a polynomial. dim(JM cap hP_3) >= 2, and J(hp) = hR means that rad(h) (product of the different linear factors) divides R. So deg rad(h) <= 2. h = t^m: V3 contains consecutive monomials, which stay until the exhausted state. Contradiction. So h = t^m(t-Y)^l, m, l >= 1, Y != 0, and hR, R = t(t-Y)S1, is in JM for all S1 in P_1.
 *An implicit f is 0 on V3:* f^(hp) = la p(c'), c' = c-a, by (4.1). If la != 0: R(c') = a p(c') with p = R'+Rh'/h. S1 = t-c' gives c'(c'-Y) = 0. S1 = 1 gives a(1+m)Y = 0 (c' = 0) or a(1+l)Y = 0 (c' = Y). Contradiction.
 *An explicit f with node c != 0 that is not 0 on V3 has c = Y, and Y = X.* For a = 0, R(c) = 0 for all S1, so c = Y. psi(tm) = X psi(m) gives psi(hp) = la p(X), and psi(JM) = 0 gives X = Y if la != 0. If la = 0, psi and f_X vanish on M; f_0 does not vanish on M, since otherwise M is in V3 = JM, which is impossible by degrees; f_0(tM) = 0. So thP_1 = M cap ker f_0 is in V3 = J(hP_2); then t-Y divides q for all q in P_1. Contradiction.
 *Case dim(M+tM) = 5.* W^ = M+tM contains V3 = JM, so W^ = Q_1(M), M is regular. f_0 is in Phi_0(M), psi in Phi_X(M) (psi(Jm) = 0), and they are independent on W^, because f_0, f_X, psi are independent on W. By (3.2) for M there is m0 != 0 in M, n = m0', with n, tn, Jn in M. If n is a monomial, V3 = JM contains two consecutive monomials: contradiction as before. So M = Q_1(n).
 *An implicit f is 0 on V3:* f^(tJn) = (c-a)a f^(n) = f^(Jtn), f^(J^2n) = a^2f^(n). So f^(n) = 0, f^ = 0 on M by (4.1).
 *An explicit f with node c != 0 has f^ in Phi_c(M), so c = X* by (G1).
*Step 4.* (3,2): V3 is the state before the b-stage, and f is 0 on it. Contradiction. (2,3): the state before the b-stage is W2 = W cap ker f_X cap ker psi, of dimension 4, and contains V3. f = 0 on V3, so V3 is the state after the b-stage. It is exhausted with x = 3, and its node X' != 0 is used twice (Lemma 3 (iii)). By Step 3 X' = X. Then X occurs four times. Contradiction. QED

*Tests* (`tails3.cpp`, [M], all nodes and diagonal entries, backwards from the last space): with one b-stage x = 4 occurs, x = 5 does not (P = 11, no down stage: degree <= 5 complete, degree 6 one seventh of the cases; with a down stage at <t^d>: degree <= 4 only). So 5 is probably not sharp. Two b-stages were tested only in a small sample (largest x: 4; not in the logs).

## 5. One a-stage: at most five rows

**Lemma 5 [P].** *Type O, k >= 9, X = 0 at s, exactly one a-stage and both b-stages <= s. Then dim V_k(s) <= 5. If it is 5, then U_k(s) = <t^2,...,t^(k-4)>, and the orders of the five stages are a, b, c, b, c.*
(With one b-stage: at most 4 rows, [L2], Lemma 5.)

Proof. Z = V_k(s) with five rows, Y = V_(k+1)(s), dim Y = 4, A: Y -> Z injective. Rows are identified with sequences z_n = z(t^n/n!), n <= k. (zA)_n = z_(n+1), (zD)_n = (n+1)z_(n+1). U = U_k(s), x = k-5 >= 4, dim U_(k+1)(s) = x+2. *Last entry*: if e is the entry of the rows of Z at the last stage (node c, diagonal entry a), then e(yA) = a e(y), e(yD) = c e(y) for y in Y; then pass to ker e, and so on.
**Case 1: s^k is not in Z.** So Z is independent on T_(k-1).
*1a: ZS is in Z on T_(k-1).* Replace t^n/n! by z^n. Then U = zh K[z]_(<x), deg h = 5, and dim Q_1(U) <= x+2 gives h = z^d(z-mu)^N ([G11], Lemma 1 (ii)), d+N = 5.
 - N = 5: Z = {p(n)mu^n: deg p <= 4}, Y the part with deg p <= 3. If e is not 0 on Y, the first equation gives that e is 0 for deg p <= 2, not for n^3; the second one with p = n^2 is a contradiction. (The last stage is not the a-stage.)
 - 1 <= N <= 4: Y acts as the annihilator of Q_1(U) and contains s^1, with s^1A = 0. Contradiction to injectivity.
 - N = 0: Z = <s^1,...,s^5>, s^1 is not in Y, Y = <t_0,...,t_3>, t_i = t_0S^i, t_0 = s^5+..., t_4 = s^1. e(t_i) = a^i. If a != 0: the equations for t_iD give t_0 = sum of a^(l-5)s^l and e = multiple of s^1-coordinate; ker e = <s^2,...,s^5>, and Y cap ker e = <s^3,s^4,s^5>. There the next two entries are the coordinates of s^5 and s^4, both with diagonal entry 0 and node 0; but s^5D = 5s^4, against (N).
 If a = 0: e = coordinate of t_0, node 0. The next entry e' on <t_1,...,t_4> has a' = 0 (then node 0, against (N) since t_0D = 5t_1+...) or a' != 0 and, as before, e' = s^1-coordinate, node 2a' != 0, and then the coordinate of s^4 with node 0. Add a multiple of t_1 to t_0 so that uD is 0 at the stage of e'. Then uD has s^4-coordinate 5, against (N).
*1b: ZS is not in Z.* Then no row y != 0 of Y satisfies yA = mu y: otherwise let {p(n)mu^n: deg p < m} be the largest such space in Y; D maps its last element to q = n^m mu^n modulo this space, up to a factor, q is in Z, not in Y, Z = Y+<q>, and qS is in Z. So Z = <t_0,...,t_4>, t_i = t_0A^i, Y = <t_0,...,t_3>. As in [G11], Lemma 1 (ii): t_iD = xi t_i+(be-i)t_(i+1), i <= 3.
 Entries: e(t_i) = a^i; if a != 0, xi+(be-i)a = c for at least two i, a contradiction. So the last three stages have a = 0, node xi, and entries t_0*, t_1*, t_2*. (N) gives be = 0 and be = 1. Contradiction.
**Case 2: s^k is in Z.** As in [G11], Lemma 1 (i): U = t^dP_(x-1), Z = <u_1,...,u_m0>+<ep_0,...,ep_(m1-1)>, u_l acting as s^l, ep_i as s^(k-i), m0+m1 = 5, m1 >= 1, and Y = <u_1,...,u_m0,ep_0,...,ep_(m1-2)>. With constants mu_i, nu_l:

    ep_iA = ep_(i+1)+mu_i ep_0,  ep_iD = (k-i)ep_(i+1)+(k+1)mu_i ep_0,   u_lA = u_(l-1)+nu_l ep_0,  u_lD = l u_(l-1)+(k+1)nu_l ep_0  (u_0 = 0).

 nu_1 != 0 (injectivity). Let e_i = e(ep_i), g_l = e(u_l), ta = (k+1)a-c. Then (i+1)e_(i+1) = ta e_i (i <= m1-2) and (k+1-l)g_(l-1) = ta g_l.   (5.1)
 *m0 >= 2:* g_1 = 0, so nu_1e_0 = a g_1 = 0, e_0 = 0, all e_i = 0, e = coordinate of u_m0, a = c = 0. If m0 >= 3, the next stage is of the same kind, u_(m0-1), node 0, and u_m0D = m0u_(m0-1)+..., against (N).
 *m0 = 2, m1 = 3:* after u_2 (node 0) the next entry has e_0 = 0 (then it is the coordinate of u_1, node 0, against (N)) or e_0 != 0, a g_1 != 0, ta = 0, e_1 = e_2 = 0, mu_0 = a. Let u_1' = u_1-ga ep_0, ga = g_1/e_0. Then u_1'A = -ga ep_1, u_1'D = -k ga ep_1, ep_1A = ep_2, ep_1D = (k-1)ep_2, and the next entry is the coordinate of u_1', node 0. With u = u_2+const ep_0, uD = 2u_1'+const ep_1. Against (N).
 *m0 = 0, m1 = 5:* e_i = ta^i/i!, mu_i = a ta^i/i!-ta^(i+1)/(i+1)!. On ep'_i = ep_i-(ta^i/i!)ep_0, i >= 1, ep'_iA = ep'_(i+1)-(ta^i/i!)ep'_1, ep'_iD = (k-i)ep'_(i+1)-k(ta^i/i!)ep'_1. The next entry has a' = 0, node c' = -ta (two equations are needed: m1 >= 4). In the same way for ep''_i = ep'_i-(ta^(i-1)/(i-1)!)ep'_1, i >= 2: a'' = 0, c'' = -ta (m1 >= 5). But ep'_1(D-c') = (k-1)ep''_2, against (N).
 *m0 = 1, m1 = 4:* if the last entry has e_0 != 0, then g_1 != 0, the next one is the coordinate of u_1' (node 0) as above, and the next one that of ep_1 (a = 0, node 0), but u_1'D = -k ga ep_1. So the last stage is u_1 (a = c = 0), and the next three are those of ep_0, ep'_1, ep''_2 with m1 = 4: the first has a != 0 (c = (k+1)a-ta, c' = -ta, and ep_0(D-c) = k ep'_1, so c != c'), the second a' = 0, the third a'' != 0 (otherwise c'' = c'). A c-stage is explicit, so the orders are a, b, c, b, c.   U = <t^2,...,t^(k-4)>.
 *Six rows.* The fifth row ends the sequence a, b, c, b, c, so the sixth stage is a c-stage, explicit and new at U = t^2P_m with b = 2: by (2.1) of [G10] it acts on U as the lowest coefficient. So m0 = 2, m1 = 4, and the argument for m0 = 2 applies (it uses only ep_0, ep_1, ep_2). QED

*Test [M]* (`one_alpha.cpp`, exhaustive: all chains of rows given by sequences, all nodes and diagonal entries): P = 13, k = 9 and P = 17, k = 12. Five rows: 1320 and 3360 chains, all of them a, b, c, b, c with zero moments 2..k-4; six rows: none; c-stages are always explicit. *Control:* four rows occur with all orders that are allowed. The program was run after the proof was found.

## 6. Both a- and both b-stages: at most eight rows

**Lemma 6 [P].** *Type O, k >= 9, X = 0 at s, both a- and both b-stages <= s. Then r = dim V_k(s) <= 8. If s+1 is a down stage, then not (r = 8 and x = 3).*

Proof. M: last of the four special stages. G = V_(k+1)(M), Y2 = V_(k+2)(M), e0 = dim Y2, dim G = 2+e0, dim V_k(M) = 4+e0; q: number of c-stages in (M,s]; r = 4+e0+q. On Q = V_(k+1)(s)/G = V_(k+2)(s)/Y2 (dimension q) D is diagonalizable, A is strictly triangular (c-stages are explicit), DA-AD = A^2, so A^2 = 0 and AD = DA. ker A on Q is K1/Y2, K1 = {f in V_(k+2)(s): fA in G}, dim K1 <= 2+e0. **So q <= 4.** "(Z)": fDA = fAD+fA^2 on V_(k+2)(s).
*e0 <= 2:* if M is a b-stage by [L2], Lemma 5, if M is an a-stage by Lemma 5.
*e0 = 2, M an a-stage.* Before M there are the five rows of Lemma 5, and G is V_(k+1)(M-1), which kills Pi = <t^2,...,t^(k-4)>. For a D-eigenvector f in K1 (modulo Y2), fS = 0 and fT = cf on Pi. So c = 0 and f acts on Pi as the lowest coefficient (not as 0, since X = 0 and the five rows are the annihilator of Pi). So dim K1/Y2 <= 1. If q = 2, f2A = f1+(G), f2D = 0 f2+(G), so f2(t pi) = 0 and f2(J pi) = f1(pi) on Pi; but Jt^2 = t^3/3. Contradiction. So q <= 1, r <= 7.
*e0 = 2, M a b-stage.* s_3, s_2, s_1 as in Section 1. f in V_(k+2)(s) with fA = s_3 would have fD = xi f+s_3 by (Z), against (N) (s_3 ends at a stage with node xi). So dim K1 <= 3, q <= 2, r <= 8.
*e0 = 1.* **[See the beginning of this file: M must be a b-stage here.]** Y2 = <rho>, rho A = g, rho D = xi rho+th g. If fA = rho, (Z) gives fD = xi f+(th+1)rho, and (N) gives th = -1, fD = xi f. Let q >= 3. Then dim ker A >= 2, K1A = G, such f exists, and K1 = <rho,f,f1>, f1D = x1f1+s1, s1 in G, h := f1A, G = <g,rho,h>.
 *q = 4 is impossible:* then ker A = im A on Q, so there is F with FA = f+ga, FD = xi F+s, ga, s in G. After subtracting multiples of rho and f, ga = ga3 h. (Z) for F: ga3[h(D-xi)+hA]+rho = sA. ga3 = 0: rho = sA = fA, s = f, not in G. ga3 = 1: (Z) for f1 is hD = x1h+(s1-h)A, so (x1-xi)h = (s-s1-f)A. If x1 != xi, then (x1-xi)f1 = s-s1-f, but f1, f are independent modulo G; if x1 = xi, f = s-s1 is in G. Contradictions. So r <= 8.
*e0 = 0.* r <= 8 since q <= 4.

**r = 8, x = 3, then a down stage.** The state after it is exhausted, b = 2, with the same W. So Lemma 3 (iii) holds: f_0, f_X, psi, and W contains no monomial. U := W cap ker f_0 is a plane, dim Q_1(U) = 4, and f_X, psi are independent on U. Hence U has the form of [G9], Lemma 3 (a) (case "c = x in the second step" there): JU = <z1,z2>, tz1' = az1-g z2, (t-X)z2' = -g'z1.
 Quoted: (P1) (z1,z2) is not 0 at any xi != 0 ([G10], Section 6). (P2) with d, D' the lowest order and the degree of U, N = D'-d-1, the functionals on <t^d,...,t^D'> that kill U are the combinations of I_2(X), ..., I_(N+1)(X) ([C11], Section 3).
 *e0 >= 1* (q = 3 or q = 2): V_(k+2)(s) contains a row with fD = xi f and V_(k+1)(s) its image fA (f and rho, or s_3 and s_2). f acts as I_0(xi) up to a factor, xi != 0 (otherwise fA acts as 0), fA as I_1(xi). So JU vanishes at xi, against (P1).
 *e0 = 0, q = 4.* As in [G10], Lemma 6: K1 = <f1,f2>, f_iA = l_i, G = <l_1,l_2>, V_k(M) = G+GA (direct), f_iD = x_if_i+s_i, l_iD = x_il_i+(s_i-l_i)A; and f3, f4 with f3A = f1+b1l_2, f3D = x_1f3+..., f4A = f2+b2l_1, f4D = x_2f4+... .
 x_1 = x_2 =: y: (Z) for f3, f4 gives s_i = -l_i, and after subtracting elements of K1, f3D = y f3, f4D = y f4, so f3, f4 act proportionally, against X = 0.
 x_1 != x_2: (Z) for f3, f4 gives s_1 = -l_1-be_1l_2, s_2 = -l_2-be_2l_1, be_1 = b1(x_2-x_1), be_2 = b2(x_1-x_2). Put ph_1 = f3-b1f2, ph_2 = f4-b2f1. Then ph_iA = f_i and

     ph_1D = x_1ph_1-be_1 ph_2A,   ph_2D = x_2ph_2-be_2 ph_1A,      V_k(s) = <ph_iA^j: i = 1,2, 0 <= j <= 3>.                  (6.1)

 (For explicit methods the entries at the last stages of l_1, l_2 exclude this. Here these two b-stages can be implicit.)
 ph_i is in V_(k+2)(s) and kills Q_2(U) = Q_1(Q_1(U)). As in [G12], Lemma 3, (P2) for ph_i, ph_iS, ph_iS^2 gives ph_i = sum of al_(i,m)I_m(X), 2 <= m <= N-1, on t^d..t^(D'+2). Compare coefficients in (6.1) on t^d..t^(D'+1), where I_2..I_(N+1) are independent. Let m be the smallest index with (al_(1,m),al_(2,m)) != 0. The coefficient of I_m gives (X-x_i)al_(i,m) = 0, so exactly one is not 0, say i = 1, X = x_1. The coefficient of I_(m+1) in the first equation gives -m al_(1,m) = -be_1al_(2,m) = 0. Contradiction, as m >= 2.
 So ph_1, ph_2 are 0 on t^d..t^(D'+2), ph_iA^j is 0 on t^d..t^D' for j <= 2, and for j = 3 it can be nonzero only at t^D'; it kills U, which has an element of degree D', so it is 0. So V_k(s) kills t^d, and t^d is in W. Contradiction. QED

## 7. Proof of Theorem 1

Growth is at least 2 ([D], Lemma B), so assume g = h = 2 at k >= 11. k is the number of new stages. s_X: first stage with X != 0; by [L2], fact (c), it is an old a-stage or a down stage. In the list, "x <=" is the largest x after s_X.

| before s_X | rows | s_X and later | k <= |
|---|---|---|---|
| both a, both b | 8 | down, exhausted, b = 2: x <= 3 (Lemma 3), not (8,3) (Lemma 6) | 10 |
| both a, one b | 5 | down c-stage, b = 2: 5 (Lemma 4); down b-stage: 3 | 10 |
| both a, no b | 2 | down b-stage, b = 2: 5 | 7 |
| one a, two b | 5 | old a: 3 for at most four rows; for five rows W = t^2P_m and Lemma 3 (i): 1 | 7 |
| one a, two b | 5 | down, b = 1: 1; a new: 1; exhausted: 3 | 10 |
| one a, one b | 4 | old a, b = 2: 5 | 9 |
| one a, one b, at most three rows | 3 | down c-stage, b = 1: 1; a new: 1; then 5 | 10 |
| one a, one b, four rows | 4 | down: W = t^dP_m, but s_3 acts as I_0(xi), xi != 0, and kills W: W = 0 | 4 |
| one a, one b | 4 | down b-stage, b = 1: 1; a new: 1; 3 | 9 |
| one a, no b | 1 | old a, b = 2: 9 | 10 |
| one a, no b | 1 | down b-stage, b = 1: 1; a new: 1; 5 | 8 |
| no a | 0 | old a, b = 1; a new: 1, then 9; or 1+1+5, 1+1+3 | 10 |

If the second a-stage is old at b = 1, b stays 1 and at most 2 more are new. If X = 0 always, k <= 8. `count3.py` evaluates the same list. So k <= 10. QED
Range: uniqueness of polynomials in E_(k+1) (2(k+1) <= p) and [D], Lemma B for k, k+1; both follow from k+2 <= p/2.

## 8. Stage bounds [X]

`bounds3.py` uses the count of [L2b] (all its conditions) and excludes (2,2) for k >= 11 at ends of type O only.

| p | 26 | 27 | 28 | 29 | 30 | 31 | 32 | 33 | 34 | 35 | 36 | 37 | 38 | 39 | 40 |
|---|---|---|---|---|---|---|---|---|---|---|---|---|---|---|---|
| before | 50 | 53 | 55 | 58 | 60 | 63 | 65 | 68 | 71 | 75 | 77 | 80 | 83 | 87 | 89 |
| **now** | 51 | 55 | 57 | 60 | 63 | 66 | 69 | 72 | 75 | 78 | 81 | 84 | 87 | 90 | 93 |

At some orders (31, 35, 39, ...) the minimum is attained with an end of type N. The same theorem for type N would give one more there.

## 9. Open

- **k = 10** (46, 50 at orders 24, 25). Six lines of the table have to be improved by one. x <= 4 in Lemma 4 is true in all tests and would settle those that use 5 or 9. What remains then is the first line, (r,x) = (8,2) and (7,3), and five rows with one a-stage followed by a down stage.
 (8,2) is possible for functionals: if be_1be_2 = 16 in (6.1), the eight functionals can span <I_0(X),...,I_7(X)>, whose kernel is a plane with dim Q_1 = 4 [H, by a short computation that is not written out]. So rows (entries, (N)), or the later stages, have to be used.
- **An implicit down stage at s_X.** For explicit stages s_X the proof of Lemma 6 also covers s_X itself, and r <= 7. An implicit c-stage can be down, and I have no general restriction for it.
- **k = 8, which is (B)**, needs all lines <= 7. The present lemmas are far from that.
- **Type N.** Lemmas 1 and 2 and (G1) to (G4) do not use f(0) = 0. Lemma 3 (i), Lemma 4, Lemma 5 (the equations (5.1) and (N) for D instead of D+A) and (P1), (P2) have to be redone.

## 10. For a checker

1. Lemma 4, Step 1 (the cases with monomials) and Step 2 (that f_X and psi satisfy the equations on all of W). Then Step 3, dim(M+tM) = 5.
2. Lemma 3: the sentence "an implicit stage has f_i in S, otherwise it is down", the exceptional case, and the case d = o.
3. Lemma 5, Case 2, and the sixth row. The result is confirmed modulo two primes.
4. Lemma 6, (6.1), the case e0 = 1, q = 4, and the use of (P1), (P2) for DIRK methods (both are statements about the plane U only).
5. The list in Section 7.

Weak points of the tests: on stored methods and on random systems the extreme cases do not occur (largest x after the last a-stage with one b-stage left: 2; at most 6 rows in Lemma 6; `logs/states3_*.log`). Only two stored tableaux were tested. Lemma 6 was not tested by a search.

## 11. Programs (laptop, one thread, each run under 1 minute)

    clang++ -O2 -std=c++17 tails3.cpp -o OUT/tails3;  clang++ -O2 -std=c++17 one_alpha.cpp -o OUT/one_alpha      (OUT outside the repository)
    commands for tails3 and one_alpha: in logs/tails3.log, logs/one_alpha.log
    python3 count3.py                           logs/count3.log
    python3 bounds3.py 100 11 12 10             logs/bounds3.log
    python3 states3.py mod                      logs/states3_mod.log
    python3 states3.py ../order18/methods/lin18_s32_a.txt ../order20c/methods/s39_p20_first.txt      logs/states3_stored.log

`tails3.cpp`, "cost": number of b-stages used; a stage of cost 0 is explicit and its functional extends to W1+tW1+JW1 as it must for a c-stage. With cost 0 the closure test of (3.1) is full for the states with x = 3 without monomials and never for those with monomials, as in Lemma 3.
