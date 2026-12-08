# Second check of `../../one_more/order16_29b/NOTES.md`: order 16 with 29 stages

Date: 2026-12-08. Check by one AI agent; not peer reviewed, not formalized. The work of the first checker was not read.

**Verdict: I found no error. Every step from Section 2 to Section 7 was derived again by hand, and every local claim was attacked by a program. The proof is correct, given the lemmas of [SP]. So order 16 needs at least 30 stages, for linear problems y' = M(t)y too, over every field of characteristic 0.**

There are three small omissions in the text (Section 3), all closed here in one line each, and one part of Corollary 6 (c) that is correct but not needed.
What this verdict rests on: the statements of [SP] (Section 6), which I read and used as stated.

Labels: [P] proved by hand here; [X] exact over Q; [M] exact modulo primes; [N] numerical.
[SP] = `writeup/proof/short_proofs.tex`; [Notes] = the file that is checked; [CE] = `../order16_end/CHECK.md`.

## 1. Notation

A is strictly lower triangular, C = diag(c_i), eta the starting column, b the weights, n the number of stages. E_k: span of the columns w eta, w a word in A, C of length <= k. F_k: the columns of E_k that have an expression with polynomial 0. Hats: the same for the rows bw. d_k = dim F_k. A prime denotes the reflected method (stage i becomes n+1-i, node 1-c_i).
V_k: polynomials of degree <= k that vanish at 0. J: integral from 0. Z = A^2-CA+AC. *Pivot* of a space of columns: a stage where some column of it has its first nonzero entry. ze_k: the last pivot of F_k.
T_k(s): the columns of E_k that vanish on the stages 1..s. R_k(m): the rows on the stages 2..m that are orthogonal to F_k. *Faithful*: only the row 0 acts as 0 on the polynomials in V_k.
Q_2(f) = <f, tf, t^2f, Jf, tJf, J^2f>. K = tL, L of degree 7, orthogonal to the polynomials of degree <= 6 for the weight t(1-t). q (as a column): the generator of T_4(7) if d_4 = 3; gamma: q_8 = 0. p = 2q is the order in Section 5, where no column q occurs.
(D): C is diagonal, so r(C-c_m) is 0 at every stage with node c_m.

## 2. Table of the statements

"Test": search for a counterexample from the hypotheses alone. "Proof": my own derivation.

| statement | test | proof | verdict |
|---|---|---|---|
| 2.1: bA = b(1-C); d_5..d_8 = 5, 7, 9, 11 at both ends; e_29 in E_8 with polynomial a multiple of K | analogs at orders 10 [M] and 12 [N] hold | yes, with the lemma "bA != b(1-C) implies dim hat-F_5 >= 6" | correct |
| 2.2: four dimension formulas | all s, both ends: 4 tableaux of order 10 with 14 stages [M], 5 methods of order 12 with 19 stages [N] | yes | correct; one omission, 3 (a) |
| Lemma 3, a1 != 0 | exhaustive on blocks: P = 3 (5 stages), P = 5 (4), P = 7 (3) | yes | correct. Each of Zx = 0, ZAx = 0, ZCx = 0 is needed: without one of them there are counterexamples |
| Lemma 3, monomials, and (Mo) | exhaustive: P = 3 (5 stages), P = 7 (4) | yes | correct; one omission, 3 (b). Without Zx = 0 false |
| Lemma 3, two powers | reduces to monomials | yes | correct |
| (*) | used in all tests | yes: the entry of ZC at (i+1,i) is c_i times that of Z | correct |
| 3.1: stages 2 to 9, d_4 = 3 | [CE] | yes, all of [CE], Section 3 | correct |
| 3.2 (a): gamma, q_9 != 0: ze_7 <= 11 | 13193 openings modulo 13: 178 have a stage 10 of order 7, always with c_10 = c_9, never also a stage 11 | yes | correct, and the case ze_7 = 11 is realized |
| 3.2 (b): q_9 = 0 impossible | all rows f, g_11, g_12 modulo 8 primes: exactly the family that the text leaves for Lemma 3, and no g_12 | yes | correct |
| 3.3: d_4 = 4 | openings modulo 13, 19: c_7 = c_8, Piv F_6 = {2..7,9}, no stage 10 of order 7 | yes | correct |
| 3.4: ze_8 <= 13 | all functionals psi and rows f12, f13, f14 modulo 8 primes: only the case i = 6, theta = 7, y = 0 has f13, none has f14 | yes | correct; one omission, 3 (c) |
| (T) | see 2.2 | yes | correct |
| Lemma 4 | right ends of orders 20 to 23 [N]: Zv = ZAv = ZCv = 0, dim Q_2 = 6 | yes | correct |
| Prop. 5, Step 1 | exhaustive, P = 13 | yes | correct |
| Prop. 5, Steps 2, 3 | exhaustive, P = 3, 5: the nodes of 14, 15, 16 are always z, z, 0 with z != 0 | yes | correct. False without (Mo) or without the ranks |
| Prop. 5, Step 4 | exhaustive, P = 3: ZAU != 0 at stage 17 | yes | correct |
| Prop. 5, Step 5 | - | yes | correct |
| Corollary 6 (a), (b) | order 12: the bound in (a) is attained | yes | correct |
| Corollary 6 (c) | - | yes, shorter (Section 4) | correct |
| Lemma 7 and the case a != 0 of Prop. 9 | exhaustive, P = 11 | yes | correct |
| Lemma 8 | exhaustive: P = 3 (4 stages), P = 5 (3 stages) | yes | correct. False without ZAW = 0 |
| Prop. 9 | - | yes | correct |
| Lemma 10 | exhaustive, P = 3, 5, 7; right ends of orders 20 to 23 [N] | yes | correct. False without the two uses of K |
| (7.1) and u_16 = 0 | exhaustive, P = 3, 5 | yes | correct |
| last relation in Section 7 | identities [X] | yes | correct |

No block or opening contradicts a claim. Every local lemma with a nontrivial conclusion (3.2 (a), 3.3, 3.4 with i = 6, Steps 2 to 4, Lemma 7, Lemma 10) has realizable local hypotheses, so these lemmas are not empty.
Limits of the tests: blocks of 2 to 5 stages over fields with 3 to 13 elements; the openings are random samples; Step 5, Prop. 9 and the last relation are global and rest on the hand proofs.

## 3. Omissions in the text, all closed (the additions are mine)

(a) *2.2, Ann(E_7).* The text uses a unique polynomial of degree <= 8 for rows of hat-E_8. lem:sep of [SP] gives it for rows only up to length 7. It holds here because bA = b(1-C): apply lem:sep to E'_8 of the reflected method.
(b) *(Mo).* As written it claims x = 0 for every x in T_k(s). If x is in F_k and la = 0, the argument gives only Cx = 0. The proof needs a nonzero polynomial, which is guaranteed if s >= ze_k. In all uses (T_6(13), also over an extension field) this holds.
(c) *3.4, i = 6.* Hypothesis (H) of Lemma 3 is not mentioned for v. It holds: Cv-la Av is in F_6 and vanishes on 1..12, and ze_6 <= 9.

## 4. My derivation, where it differs or where the weight lies

**2.2.** If Y is a space of rows, the columns in Ann(Y) that vanish on 1..s are the columns on the last n-s stages killed by the restriction of Y. The restriction has rank dim Y-dim{y in Y: y = 0 after s}. All four formulas follow with dim hat-F_7 = 9, dim Ann(E_7) = 12, dim hat-E_6 = 14, dim hat-E_5 = 11.

**Lemma 3, a1 != 0.** The first stage s1 with Ax != 0 sees only stages j with a(c_j) = 0, so with node 0 or z. Zx = ZCx = 0 at s1 separate the two contributions, and the relation at s1 gives c_(s1) = z, b(z) = 0.
The first stage s2 with A^2x != 0 sees only stages with a(c_j) = b(c_j) = 0, so with node z; ZAx = 0 gives c_(s2) = z. A times the relation, at s2, is (b-a')(z) = 0. But a'(z) = a2 z != 0. The identity AC^2x = C^2Ax-2CA^2x+2A^3x uses ZCx = 0, Zx = 0 and ZAx = 0.

**Section 3.** Each step has the same form. A new row r has rA and r(C-y) in the span of the earlier rows of one order less. Comparing the action on t^j gives a polynomial identity in j of degree <= 2 at three or more values of j. So y equals the node of an earlier stage whose row occurs in r(C-y) with a coefficient that is not 0, against (D).
I checked the number of available j in every case (3.2 (a): five; 3.3: three, then four; 3.4, i <= 5: three or more), and that each row is compared in a space that was proved faithful. For i = 6 only two values are available. This is why it needs Lemma 3.

**Proposition 5, nilpotent M0, shorter.** With M0 = [[0,1],[0,0]], JU^ = t^rho y0+t^(rho+1) y1+... and y0 a multiple of (1,0)^T, the second component at t^rho gives (M1)_21 = 0, so Cu2 = la Au2, against (Mo). The argument with stages in the text is correct too, and it was tested separately.

**Proposition 5, Steps 4, 5.** ZAU is orthogonal to hat-E_6 because 6+2+7 = 15. The space of such columns that vanish on 1..16 has dimension -1+dim T'_6(13). So a nonzero value at stage 17 forces dim T'_6(13) >= 2. T'_6(13) depends only on the stages 17 to 29 as a set, so exchanges among 14, 15, 16 do not change it.
The multiset of nodes {z,z,0} = {1-z',1-z',1} is impossible: 0 occurs once on the left, and twice or not at all on the right.

**Corollary 6 (c), shorter.** As in the text, ze_8 = 13 gives psi(C-xi) = -psi A, and phi = psi A satisfies phi(C-xi) = -2phi A and acts as a double integral over [0,xi] with xi != 0, so phi != 0.
Let phi end at stage e. The second equation at e gives c_e = xi. The first equation at e gives phi_e = -psi_e(c_e-xi) = 0. Contradiction. The text uses this only for e = 10 and then treats d_4 = 4, q_8 != 0 and q_8 = 0 separately. Those cases are correct but not needed.

**Section 7.** T_7(15) = <B,u> with B = (C-w)(C-y)v, u = A^2v. B_17 = 0 because c_17 = c_15 = y (stage 15 belongs to both blocks). So B_16 != 0 and c_16 != w; then ZAv = 0 at 16 and a_(16,15) = 0 give u_16 = 0.
T_8(15) has dimension 5, so the seven columns e_29, B, CB, AB, u, Cu, Au satisfy two relations. At stage 16 only B and CB are not 0, so one combination of the relations contains neither. It is a relation among AB, u, Cu, Au, e_29. K is not divisible by t^2, so e_29 drops out, and the rest contradicts dim Q_2(v0) = 6.

**The lemma behind bA = b(1-C)** (`realization/order12/NOTES.md`, Section 2): derived again, (i) to (iv), including the shifted versions of lem:opening and lem:six. It gives 29 >= 20+10 if bA != b(1-C).

## 5. Transfer to p = 2q with n = 5q-11 stages

Indices that count stages move by 3 per unit of q at the near end (T_(q-3)(3q-13), T_(q-2)(3q-11), W = T_(q-1)(3q-9)). The decisive numbers are:

| quantity | general | q = 6 (19) | q = 7 (24) | q = 8 (29) |
|---|---|---|---|---|
| (T) for T_q needs ze_(q-1) <= | 2q-5 | 7; true (6) | 9; true | 11; true |
| (T) for T_(q-1) needs ze_q <= | 2q-3 | 9; true (8) | 11; true | 13; true |
| Lemma 4 needs ze_(q-1) <= | 3q-13 | **5; false (6)** | **8; false if d_4 = 4 (9)** | 11; true |
| Lemma 4 needs ze_q <= | 3q-11 | **7; false (8)** | **10; not proved for gamma with ze_7 = 11** | 13; true |
| Step 5: ZAU != 0 forces dim T'_(q-2)(2q-3) >= | q-6 | 0, nothing | **1, but Steps 1 to 3 need dim T'_5(10) >= 2** | 2 |
| Cor. 6 (a): ZW lies in a space of dimension | 7-q+dim T'_(q-2)(2q-3) | **1** | dim T'_5(11) | 0 |
| Lemma 7: ZAW lies in a space of dimension | 8-q+dim T'_(q-3)(2q-5) | **2** | **1+dim T'_4(9)** | dim T'_5(11) |

F_q has 2q-5 pivots >= 2, so ze_q >= 2q-4. The bound ze_q <= 3q-11 therefore requires q >= 7. This is the fact that is true for q = 8 and false for q = 6.

**Order 12, 19 stages.** The first step that fails is the pivot bound for Lemma 4, earlier than the place named in [Notes], Section 8. In the five stored methods, at all ten ends [N] (`logs/equal_count_12.log`): (T), dim T_4(7) = 1, dim T_3(5) = 1 and T_5(11) = 0 (the analogs of Propositions 5, 9 and of Corollary 6 (c)) are *true*.
Lemma 4 is *false*: T_3(5) = <v> with dim Q_2(v0) = 5, and one of ZAv, ZCv is not 0. Corollary 6 (a) is *false*: dim ZW = 1, the largest value that the formula allows. Lemma 7 is *false*: dim ZAW = 1. The seven columns e_19, W, CW, AW have rank 5, as predicted. So the proof does not exclude the known methods.

**Order 14, 24 stages.** (T) transfers; the bound ze_7 <= 11 needs rows of order 7 that kill the polynomial K of order 14 (`ladder.py`, part 3 [M], and by hand as in 3.2).
The first step that fails is again the pivot bound for Lemma 4, but only for ends with d_4 = 4 or gamma with ze_7 = 11. **The first step that fails for every end is Proposition 5, Step 5:** Steps 1 to 4 give only dim T'_5(11) >= 1, which is type A at the other end and no contradiction.
If one assumes T_5(11) = 0 at both ends (type B), Proposition 5 and ZW = 0 hold, and **Lemma 7 fails**: ZAW lies in a space of dimension at least 1. So the proof does not settle order 14.

## 6. Dependencies; no circular use

Order of the proof. "Both" means: proved for an arbitrary end, so for both.
1. [SP] and the lemma on bA != b(1-C) -> 2.1 (both ends; d_k, K).
2. 2.1 -> 2.2, formulas that contain pivots or dimensions of the *other* end as unknowns.
3. Lemma 3: no method needed, only lem:sep for E_k, k <= 8.
4. Section 3: d_5..d_8 and K *at the same end*, and Lemma 3. Nothing from the other end. -> ze_7 <= 11, ze_8 <= 13 (both).
5. 2.2 + 4 -> (T) (both; each end uses the pivots of the other).
6. Lemma 4: 3 + 4 at the same end.
7. Prop. 5, Steps 1 to 4: (T) and ze_8 <= 13 at the same end. Step 5: the result at this end gives the *hypothesis* dim T'_6(13) >= 2 at the other one; Steps 1 to 3 are implications and may be applied there. Then nodes are compared. Not circular.
8. Corollary 6: 2.2, 6, 7 (both). (c) gives ze_8 = 12 at each end; T_7(17) = 0 at one end uses ze_8 of the other.
9. Lemma 7, Prop. 9: 2.2, 8 at this end and the assumption T'_5(11) = 0. Lemma 8 uses only ZW = ZAW = 0 and order conditions of length <= 15.
10. Lemma 10: (T), 6, 7, 8 at the same end, K through e_29 in T_8(14), T_8(15). Section 7: Lemma 10 at both ends, T_7(17) = 0.

*Exchanges of stages.* i and i+1 are exchanged only after a_(i+1,i) = 0 was proved. The result is a method with 29 stages, again with the fewest stages, so 1 to 8 hold for it. Prop. 5 moves stages inside {14,15,16}; Prop. 9 inside {16,17,18}; Lemma 10 inside {12,13,14} at one end and {16,17,18} at the other.
The last two sets are disjoint and stage 15 stays, so both normal forms hold at the same time. T_k(s) does not change under exchanges inside 1..s or inside s+1..29.

**Not derived again, used as stated in [SP]:** lem:min, lem:sep, lem:growth, lem:end, lem:reflection, lem:onestep, lem:two, lem:typezero, and facts (a), (b) before lem:onestep. I read their proofs and saw no gap. lem:opening and lem:six were followed again in the shifted form only.
Not checked: Sections 8 to 10 of [Notes], except the tests that are repeated here; the statements there about enumerations in other folders.

## 7. Errors made during this check

- The first version of `equal_count.py` scaled rounding noise up to size 1 and reported one false value for Ann(hat-E_4) (right end of one method of order 12). Corrected; all logs are from later runs.
- The first run for d_4 = 4 contradicted 3.3 in many openings. The cause: an opening does not know the global fact that no two neighbors among nu_1..nu_4 of r_6 are 0 (lem:two, Step 1, uses the order conditions). With this fact imposed there is no contradiction. The run without it is kept as a negative control (`logs/openings_E_control.log`); the lines "WRONG" there are expected.

## 8. Programs (laptop, one core, each run about 1 minute or less)

    python3 exact.py                                                    logs/exact.log           K, gcd(K,JK), Q_2(q), the cubic, identities of Section 7 [X]
    python3 ladder.py P            (P = 17, 19, 23, 29, 31, 37, 41, 43) logs/ladder.log          Section 3 for functionals [M]
    clang++ -O2 -std=c++17 blocks.cpp -o blocks                         (build outside the repository)
    ./blocks TEST P M [DROP]                                            logs/blocks.log          exhaustive search on blocks; DROP: negative controls [M]
    clang++ -O2 -std=c++17 openings.cpp -o openings                     (includes ../order16_end/ends.cpp)
    ./openings D 19 1 40;  D 13 2 40;  E 19 1 20;  G 19 1 40;  H 11 3 55;  H 13 4 55             logs/openings_*.log [M]
    python3 equal_count.py FILE 19 12 100 1e-45                         logs/equal_count_12.log  the five files search/solutions/s19_p12_realization_*.txt [N]
    python3 equal_count.py ../order10_short/tableau_F*.txt 14 10        logs/equal_count_10.log  (one file per run) [M]
    python3 equal_count.py FILE STAGES ORDER 75 1e-40                   logs/typeA.log           orders 20 to 23, files in README.md at the project root [N]
