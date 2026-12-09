# Check of `../../dirk/lower3/NOTES.md`: DIRK methods, no growth 2, 2 from degree 11 on (ends of type O)

2026-12-09. One AI agent that did not write the notes. Not peer reviewed, not formalized.
Labels: [P] proof read line by line and rederived by hand; [X] exact; [M] modulo a prime; [N] numerical; [Q] quoted, not proved again here.

## Verdict

- **Theorem 1 is correct**, given the quoted results in Section 5: d_(k+2) >= d_k+5 for k >= 11, k+2 <= p/2, at every end of type O of a DIRK tableau with the fewest stages.
- **The stage bounds are correct** at all orders 18 to 100: 51, 55, 57, 60, 63, 66, 69, 72, 75, 78, 81, 84, 87, 90, 93 at orders 26 to 40; orders 18 to 25 do not change.
- **No gap that changes a statement.** One argument is missing (2.1), one formula in Lemma 5 is wrong but harmless (2.2), and three places need one more sentence (2.3 to 2.5). All are closed here.
- **The missing argument also makes the proof shorter:** the last b-stage always comes after the last a-stage. So **Lemma 5 and all table lines "one a, two b" are not needed**. Two further lines give 7, not 10 (2.6). This does not change k <= 10. It leaves three lines instead of six for k = 10.

The repairs and simplifications in Section 2 are mine and were checked by nobody else.

Notation of the notes: d_k = dim F_k; T_k: polynomials of degree <= k that vanish at 0; V_j(s): rows on the relevant stages <= s orthogonal to F_j; W = U_k(s), W1 = U_(k+1)(s): elements of T_k, T_(k+1) killed by V_k(s), V_(k+1)(s); x = dim W, b = dim W1-x; a-, b-, c-stage: order k, k+1, >= k+2; X = 0: no nonzero row of V_k(s) acts as 0 on T_k; s_X: first stage where this fails; J: integral from 0; Q_1(W) = W+tW+JW; a *pivot* of F_j is the first nonzero position of one of its elements.
[D], [L2], [L2b], [G9] to [G12], [C10], [C11] as in the notes.

## 1. Statement by statement

| statement | result |
|---|---|
| effects of a stage on x, b; (N); xi != 0 in Section 1 | [P] |
| **Lemma 1** | [P], [M]. r(A-a), r(D-c) end before s and are in V_k(s-1), for a c-stage in V_(k+1)(s-1). f(tJw) = ac f(w) = f(Jtw), f(J^2w) = a^2 f(w). **X = 0 is used nowhere**, only that the stage is new (f != 0 on W). `tails3a.cpp` tries all a for c-stages: no new one with a != 0. |
| (G1) to (G4) | [P] for the transfer to DIRK: they concern only functionals with f(Jw) = 0, f(tw) = cf(w), and that t is diagonalizable on U_k(s1)/U_k(s2), which holds with any diagonal entries. (G3): an implicit stage in between only passes to a subspace, so the orders at t = 0 behave as before. (G2) with a down stage: the down stage may be implicit; only the new stages after it must be explicit. The results themselves: [Q] with the repair of [C10], 2.1. |
| Lemma 2 | [P] |
| **Lemma 3**, (3.1), "the f_i span W1*" | [P], with 2.1. Uniqueness in E_(k+1) needs 2(k+1) <= p in type O. |
| Lemma 3 (i) | [P], [M]. Does not use b = 2, so it also applies after a down stage. |
| Lemma 3, "an implicit stage is in the span or is down" | [P]. g is in the span S, and S is closed on W: f_j(Jw), f_j(tw) are in S. So -a^2 f_i is in S on W. If f_i is not in S, it is an element of S plus a functional that is 0 on W, and this is a down stage. |
| Lemma 3, exceptional family | [P], [M]. W = <t^(e-1)+ka t^(f-1), t^e, t^f> rederived. All solutions f of (3.1), also down ones, are in <f_0,chi> as functionals on W1, so the span has dimension <= 2 < 5. For a != 0 the equation is c(c-(e+2)a) = 0. |
| Lemma 3, d > o and d = o | [P], [M]. For d = o: S is in <f_X,psi> if a down stage comes at <t^o>; (t-X)v' is in W^, and then al t^o+be v with be = 0. |
| Lemma 3 as a whole | [M] test 3: closure of (3.1) for **all** W of dimension 3 and 4 in <t,...,t^5> |
| **Lemma 4**, reduction to (3,2), (2,3); multiplicities | [P] |
| **Lemma 4, Step 1** | [P], with 2.3. All orders of the nodes 0, X before the b-stage were gone through. |
| **Lemma 4, Step 2** | [P]. The c-stages form an exact block; its quotient Q is the space of all functionals on U_k(start) that vanish on U_k(end). So an equation in Q is an equation **on all of W**. S commutes with T on Q, so it maps the X-eigenspace (dimension 2) to itself; S = 0 there would give dim Phi_X(W) = 2. |
| **Lemma 4, Step 3, dim(M+tM) = 4** | [P]. h = t^m or t^m(t-Y)^l; implicit f: a(1+m)Y = 0 or a(1+l)Y = 0; explicit f: c = Y = X. |
| **Lemma 4, Step 3, dim(M+tM) = 5** | [P]. M+tM = W^ = Q_1(M), so (G1) and (3.2) apply to M with x = 3. f_0, psi kill JM = V3 and are independent on W^. n, tn, Jn are in M; if n is not a monomial, they are a basis. |
| Lemma 4, Step 4 | [P]. For (3,2) the node 0 acts as f_0, because W is not spanned by monomials (X is in Sigma(W)). For (2,3) X would occur four times. |
| Lemma 4, "x <= 9 with two b-stages left" | [P], not needed (2.6) |
| **Lemma 5** | [P], one wrong formula (2.2). **Not needed** (2.1). |
| **Lemma 6**, r <= 8 | [P], [M] test 2. M is always a b-stage (2.1), so "e0 = 2, M an a-stage" is empty. |
| **Lemma 6, e0 = 1, q = 4** | [P]. f1 can be scaled so that ga3 = 1. Both cases x1 != xi, x1 = xi contradict that f, f1 are independent modulo G. |
| **Lemma 6, (6.1)** | [P]. s'' := f3D-x_1f3 = b1 s_2 and s_1 = -l_1-be_1l_2 follow from G cap GA = 0. The identity is one of rows; A is injective because X = 0 at s. |
| **Lemma 6, form of U** | [P], with 2.4. (P1), (P2): [P], [X] test 4; they are statements about the plane only. |
| Lemma 6, r = 8, x = 3 | [P], [X]. e0 >= 1: the row fA is in V_k(s) and kills U, so JU vanishes at xi. e0 = 0: coefficients of I_m, I_(m+1) recomputed; phi_i is used on degrees <= D'+2 <= k+2, which is allowed for rows of V_(k+2)(s). |
| **Section 7, table** | complete [X] (test 1), [P]. Largest k = 10. |
| Range | [P]. k+2 <= p/2 gives 2(k+1) <= p and k+1 <= p-6 for [D], Lemma B. |
| Section 8, and the values for k >= 10, 9, 8 | [X] test 5. At 31, 35, 39 the same theorem for type N would give one more: confirmed. |
| Section 9, be_1be_2 = 16 | [P] only this: if ph_1, ph_2 are combinations of I_0(X), ..., I_4(X) with an I_4 part, the coefficient of I_5 in (6.1) gives be_1be_2 = 16. The rest of that remark was not checked. |

**Typical errors of this series.**
- *Monomial spaces:* 2.3.
- *Down stage as a row of the next space:* not used. After s_X only W, W1 and the columns of later stages occur.
- *Identities of functionals as identities of rows:* only in Lemmas 5 and 6, always at s with X = 0.
- *rA ends earlier than r:* used only for c-stages with X = 0 (explicit by [L2], Lemma 3). The b-rows l_1, l_2, g, h may be implicit, and no step needs the last stage of their images.
- *Index ranges:* (P2) needs N >= 1, which holds because U contains no monomial.

## 2. Omissions, one error, repairs

**2.1 The order of the last a- and b-stage [P].** Lemma 3 calls a state exhausted when both a- and both b-stages are used, and then uses that a column of F_(k+2) that vanishes on the stages <= s is 0. This also needs that no pivot of F_k comes later. The notes don't say this. It is true:
let tau be the last pivot of F_j, j <= p-1, and y in F_j start at tau. (A-a_(tau,tau))y and (D-c_tau)y are in F_(j+1), start after tau, and are not both 0 ([D], Lemma 4 (a)). So **the last pivot of F_(j+1) comes after that of F_j**. Hence all pivots of F_k are before the last a-stage, and the last a-stage is before the last b-stage. ([C11], 2.2, has this for explicit methods.)
*Consequence.* Both b-stages can never come before the second a-stage. So the hypothesis of Lemma 5 does not occur in the proof of Theorem 1, and these parts can be deleted: Lemma 5, "e0 = 2, M an a-stage" in Lemma 6, the two lines "one a, two b", and the cases where a second b-stage comes before the second a-stage. Theorem 1 then rests on Lemmas 1 to 4 and 6.

**2.2 Lemma 5, Case 1a, N = 0 [P].** The notes say that for a != 0 the equations give t_0 = sum of a^(l-5)s^l and that e is a multiple of the s^1-coordinate. **This is not correct:** the coefficient c_1 of s^1 in t_0 stays free, and e = a^4(s^1-coordinate)+(1-c_1a^4)(s^5-coordinate).
*Repair:* replace s^5 by s^5-ep s^1, ep = (1-c_1a^4)/a^4. Then ker e = <s^2,s^3,s^4,s^5-ep s^1>. Since s^1A = s^1D = 0, A and D act on it as before, and the contradiction to (N) is the same. The same holds for e' in the case a = 0, with s^4-ep' s^1.

**2.3 Lemma 4, Step 1 [P].**
- n2 = 3: "the next state contains at least dim W_j-2 monomials; nodes != 0 remove none" assumes that 0 is not used again before the b-stage. Take for W_j the *last* use of 0 before the b-stage; (G3) applies to it and the later use.
- n2 = 2: the node 0 could be used three times. This is impossible: tu is in E for the eigenvectors u with node 0, so the multiplicity is at most dim E = 2 (at most 3-1 = 2 if a down stage comes at <t^d'>). With this the list of cases is complete.

**2.4 Lemma 6, form of U [P].** [G9], Lemma 3 (a), is proved for explicit methods, so it cannot be quoted for a DIRK state; the notes only point to a case of its proof. The argument: let y be a basis of U (column of two polynomials). Since dim Q_1(U) = 4, there are two relations (tB+A0)y+G Jy = 0.
 If det(tB+A0) is identically 0, U = <t^d,t^(d+1)>, which is excluded. Otherwise A0 is singular (lowest order at t = 0). With al = f_X(y), be = psi(y), independent vectors, (XB+A0)al = 0 and (XB+A0)be+G al = 0. So det(tB+A0) = const t(t-X), B is invertible, and in the eigenbasis the second equation says that the entry of G at (X,X) is 0. This is the stated form; a >= 2 and a < n follow from the lowest order and the degree.

**2.5 Exact block after a down stage.** In the table the rule "b = 1: at most one new stage, or two if the second one kills W" is needed for intervals that contain b-stages. This is [L2], Lemma 4 (ii), as corrected there for DIRK methods. The notes use it correctly.

**2.6 Two lines of the table give 7 instead of 10 [P], [X].** Lines "one a, no b, old a" and "no a, old a": no b-stage has been used, so no c-stage can come before the first b-stage ([L2], fact (b)). So at most 1+5 new stages follow instead of 9. The bound 9 in Lemma 4 is not needed.
**What is left for k = 10:** (rows, x) = (8,2) or (7,3) with everything used; five rows, then a down c-stage, then 5; a, b, c, then a down c-stage, then 1+1+5. With x <= 4 in Lemma 4 only the first remains. (The notes, Section 9, list six lines and also "five rows with one a-stage"; this last case does not occur.)

## 3. Own programs

1. `cases3a.py` [X]. All sequences of events from the statements: a-stage new or old; b-stage new (explicit or implicit), down, idle; c-stage new (explicit), down, idle, where down and idle stages may be implicit. Largest k = 10 with the statements of the notes, and 10 with 2.1 added. *Controls:* 11 if Lemma 4 is replaced by 6, if Lemma 3 is replaced by 4, or if (8,3) or "four rows, then down" is allowed; 14 with the rules of [L2] alone, as there.
2. `rows3a.cpp` [M], P = 5, 7. Lemma 6 was not tested in the notes. Rows as entry vectors, D diagonal, b-stages with arbitrary diagonal entry, yDA = yAD+yA^2 on V_(k+2), A injective; random prefixes, then a search over all nodes for further c-stages.
 **Eight rows occur for e0 = 0, 1 and 2, nine never** (no search was cut off). So 8 cannot be improved by these relations alone. *Controls:* explicit b-stages: 7, as in [G10]; A not injective, or without the identity: 14 (limit of the program). Three c-stages after one b-stage: never, in agreement with [L2], Lemma 5. The samples are random, not exhaustive.
3. `tails3a.cpp` [M]. (i) States with b = 2 and at most one b-stage, built backwards, P = 11, degree <= 5, all nodes and diagonal entries, without and with a following down stage at <t^d> (complete, except that for a last element y with (t-c)y, (J-a)y proportional only 40 random last spaces are taken); small samples for P = 13 and for degree 6 without b-stage: largest x = 3 without and **4 with one b-stage, never 5**. Degree 5 with a down stage and a b-stage is new compared with the notes. Where both programs did the same case, the numbers of states with the largest x agree (12 and 220 without a down stage; 64 for degree 5 and 4224 for degree 4 with one).
 (ii) Closure of (3.1) for all W in <t,...,t^5> with dim Q_1(W) = dim W+2, P = 11 and 13. Dimension 3: full only for 30 and 36 spaces, **none of which contains a monomial**. Dimension 4: never full. Dimension 2: never full in (i) if W contains t^d, t^(d+1). *Control:* for dimension 2 it is full in most cases.
4. `planes3a.py` [X]. Special planes 2 <= a < n <= 12: dim Q_1, no common zero of z1, z2 except 0, the annihilator <I_2(X),...,I_(N+1)(X)>. For n <= 10, 3080 systems (6.1) with sample values x_1 != x_2, be_1, be_2: only ph_1 = ph_2 = 0. *Control:* for x_1 = x_2 = X, be_1 = be_2 = m there are nonzero solutions.
5. `bounds3a.py` [X], imports nothing. Compared with `logs/bounds3.log` of the notes: 83 orders, the columns "known", k >= 11, 12, 10 and the three kinds of ends (O,O), (O,N), (N,N): no difference. The exclusion is first used for d_13, at order 26.
6. `pivots3a.py` [M], modulo 2^31-1: 2.1 on 30 ends of extrapolated midpoint and trapezoidal methods: no violation.

## 4. Not checked

- I read the notes before I checked the proofs, so the proofs were recomputed and not found independently.
- The programs of the notes were not run again. `tails3.cpp`, `count3.py` and the beginning of `bounds3.py` were read; `one_alpha.cpp` and `states3.py` were not. Lemma 5 was checked by hand only.
- Step 3 of Lemma 4 starts from x = 6. Such states do not exist, so no program tests it directly.
- No stored method was tested.
- Section 9 except the points above. Type N.

## 5. Quoted

[D] (Lemmas 3, 4, B, E, Theorem 9, the table of Theorem 10); [L2], facts (a) to (e), Lemmas 3 to 5 (the proofs were read again; they do not depend on the number of a-stages); [L2b], Theorem 3, for the other pairs of growth numbers; [L2], Theorem 2 (type N); [G10], Lemmas 1 to 4 with [C10], 2.1; [C11], Section 3, for (P2) (also confirmed by test 4).

## 6. How to reproduce

Laptop, one thread, each run under one minute, small memory. Build the C++ programs outside the repository (OUT).

    python3 -B cases3a.py;  python3 -B planes3a.py;  python3 -B pivots3a.py             logs of the same names
    python3 -B bounds3a.py 100 ../../dirk/lower3/logs/bounds3.log                       logs/bounds3a.log
    clang++ -O2 -std=c++17 rows3a.cpp -o OUT/rows3a;   OUT/rows3a P PREFIX SECONDS SEED [noinj|noz]   (IMPL=0: explicit b-stages)       logs/rows3a.log
    clang++ -O3 -std=c++17 tails3a.cpp -o OUT/tails3a;  OUT/tails3a P D MODE MAXCOST PART NPARTS       (parameters in each log entry)    logs/tails3a.log

`rows3a` stops after a given processor time (8 to 12 s), so the numbers of samples depend on the machine.
Errors of my own: the first version of `planes3a.py` expected dim Q_1(U) = 4 also for n = a+1, where U is spanned by two consecutive monomials.
