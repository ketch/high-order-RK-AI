# Second check of `../../dirk/lower2/NOTES.md`, and the bound from all growth pairs

2026-12-08, one AI agent. Not peer reviewed, not formalized.
Labels: [P] proved or rederived by hand; [X] exact computation; [M] modulo a prime; [N] numerical; [Q] quoted, not rechecked here.
[D] = `../../dirk/lower/NOTES.md`, [S2] = `../../superlinear/step_two/NOTES.md`, "the notes" = `../../dirk/lower2/NOTES.md`, "first check" = `../dirk_lower2/CHECK.md`.

## 0. Verdicts

| claim | verdict |
|---|---|
| (1) Theorem 1 of the notes: d_(k+2) >= d_k+5 if K >= 15, k+2 <= p/2 | **correct**: lemmas [P], count 14 and 10 [X] |
| (1) Theorem 2: type N, d_5 >= 5, d_k >= 2k-5 for 6 <= k <= p/2, p >= 12 | **correct** [P], given the lemmas of [D]; excluded cases also [M] |
| (1) stage bounds of the notes | **correct** [X] |
| (2) remark in the first check, Section 4 (all growth pairs) | **correct**. Full statement and proof in Section 3; N*(g,h) and all bounds recomputed, no number changes. The condition K >= 15 is not needed. |

**Bounds:** unchanged up to order 47 compared with the notes, then 114, 118, 121 at orders 48, 49, 50 and 158, 231, 317 at 60, 80, 100. Table in Section 4, file `dirk_bounds_100.txt`.
The verdict on (1), the programs and the numbers for (2) were finished before I read the first check and its programs.
Two limits of this independence: I had read `count.py` of the notes before I wrote my own count, and my task description already contained some of the claimed bounds for (2) (orders 48, 50, 60, 80, 100).

## 1. Part (1), statement by statement

Notation is that of the notes, Section 1. "Sequence" of a row: its moments nu_1, nu_2, ... .

| statement | result |
|---|---|
| action of rA, rD; V_(j+1)A, V_(j+1)D in V_j | [P] Follows from the definition of F_j by expressions; uniqueness of polynomials is not needed here, only for (e) (degree k). So k+2 = p/2 is allowed in type N. |
| Lemma 3 | [P] |
| (a), (b) | [P] Only (E) and triangularity. Independent of windows. |
| (c), (d) | [P] (d) uses JT_k = tT_k, true in both types. |
| (e) | [P] f in T_k killed by V_k gives f(D)z in F_k, so f = 0 by uniqueness in E_k (2k <= p-1). |
| Lemma 4 (i) | [P] W_b/W_a -> Z_b/Z_a is an isomorphism because Z can grow at a b- or c-stage only if W grows. D is diagonalizable on Q: V_k(b)/V_k(a) is represented by the entries on (a,b], where D is diagonal. Trace argument and the exclusion of 2 kappa+2 rederived; order of vanishing 0 is allowed. |
| Lemma 4 (ii) | [P] In type N with u(0) != 0 the quotient q still vanishes at 0, so a nonzero root of u costs one dimension too many, and u = t^d. Characteristic polynomial for U_k(b) = 0 also for d = 0. The bound 2 with b-stages: apply the first case up to the stage before the last new one. |
| Lemma 5 | [P], [M] (test 3) |
| [D], Lemma A | [P] rederived completely (all points T = 0,...,-M, descent in M, the case ka = 0). It does not use the zero rule, and is valid for every sigma and K. |
| [D], 4.3, case al = 0 | [P] rederived with independence of the sequences instead of the zero rule. |
| Lemma 6 | [P] all cases; [M] (test 3). The proof needs only **K >= 7**. |
| windows | [P] T_k^w is spanned by consecutive monomials, J and t map it onto the same subspace of T_(k+1)^w, and T_k^w is contained in T_(k+1)^w. Nothing else is used in (e) and Lemma 4. If the first a-stage acts as 0 on the window, the count starts with X != 0, so Lemmas 5, 6 and the factor 2 kappa are not used. |
| count, Section 3 | [X] 14 and 10, two methods (test 1) |
| Theorem 2, d_5 >= 5 | [P] with Lemmas 7, 8, C of [D] [Q]; [M] (test 4) |
| Theorem 2, d_6 >= 7 | [P]: the dimensions 2,3,4,5,6 fall under [D], Lemma D(i), only 1,2,3,5,6 remains; (S1) and (S2) rederived, including G, H, the solutions Q of (9), and the entry at stage 5. Uses Lemma B(ii) of [D] [Q]; [M] (test 4) |
| ends of type N: 5q-13, 5q-11, 5q-12, 5q-9 | [P], from q = 6 on |

No error found. The two short arguments that the notes leave out (D diagonalizable on Q; [D], Lemma A for large s) are given above; the first check gives them too.
One sentence of the hand count ("if a b-stage is left when X_k != 0 begins: at most 13") is wrong for the order new, down, new, which gives 4+1+1+(3+1+3)+1 = 14. The first check found this; I confirm it. The total 14 is not affected.

## 2. Tests (own programs)

1. `count2b.py` [X]: the rules of Section 3 evaluated (i) stage by stage for 2 <= g,h <= 12, (ii) for (2,2), (2,3), (2,4), (2,5), (3,2), (3,3) by going through all orders of the separating events. They agree. Controls for (2,2): 18 without Lemma 5, 16 without Lemma 6.
2. `rules2b.py`: facts (a), (b), (c), (e), Lemmas 3, 4, 5, 6, Lemma 4 for windows of dimension >= K-4, and the number of new stages <= the count for (g,h), all read off from pivot sets.
 [M] 678 systems modulo 2^31-1 (extrapolated Euler, midpoint and trapezoidal methods, direct sums, random trees of theta steps). [N] 11 stored tableaux of orders 14 to 22, both ends, 138 pairs (end, k). No violation.
 *Weak for the extreme cases:* in the stored methods at most two new stages in an exact interval, at most two rows in Lemma 5 and at most four in Lemma 6 occur, and at most 10 new stages. All these ends have type O.
3. `chains2b.cpp` [M], all chains of rows given by sequences. Lemma 6: (P,K) = (13,7) type O and (13,8) type N: 5628 chains with five rows, all with a window of dimension K-4; with four rows 12 have none. Lemma 5: P = 13 and 17, both types: no chain of four rows, and exactly one of three rows up to scaling. So 3 cannot be improved by these relations alone.
 My first version for Lemma 5 found chains of four rows. It did not use that s_2, s_3, ... end later than s_1A and s_1D, so it did not contain Lemma 3; this was an error in the test. P = 11 is too small for K = 8 (factorials up to (K+3)! occur).
4. `typeN2b.py` [M]: type N, dimensions 1,2,3,4 and 1,2,3,5,6, P = 11 and 13: no solution. Control (P = 11): without (DR) there are solutions.

The tests modulo primes are not proofs in characteristic 0.

## 3. Part (2): all growth pairs

**Setting.** A DIRK tableau of order p with the fewest stages, one of its ends (columns, or rows transposed), k+2 <= p/2, K = dim T_k (k in type O, k+1 in type N), g = d_(k+1)-d_k, h = d_(k+2)-d_(k+1), **g, h >= 2**. (By [D], Lemma B(i), this holds for k >= 7 in type O and k >= 6 in type N, p >= 12.) We need k >= 3 (type O) or k >= 2 (type N) for (E).

**Rules.** Go through the stages of order >= k from left to right. X: is there a nonzero row in V_k(s) that acts as 0 on T_k (X = 1) or not (X = 0). kappa as in the notes; at the beginning X = 0, kappa = 0. v = dim V_(k+1)(s). As long as U_k(s) != 0:

- (R0) The first stage is an a-stage. There are g a-stages and h b-stages.
- (R1) An a-stage is new (kappa increases by 1) or old (then X = 1 from there on).
- (R2) A b- or c-stage is new (kappa unchanged), or down (only if kappa >= 1; kappa decreases by 1, X = 1 from there on), or idle (Z and W do not grow; only if X = 1). The first stage that is not an a-stage is a b-stage.
- (R3) An interval without a-, b- and down stages has at most 2 kappa new stages if X = 0, and at most 2 kappa+1 if X = 1.
- (R4) Let kappa = 0 (then X = 1 once there has been an a-stage). An interval without a- and down stages has at most one new stage, or two if U_k becomes 0 at the second one; after that there is no new stage.
- (R5) While X = 0 and exactly one b-stage has occurred, v <= 3.
- (R6) While X = 0 and exactly one a-stage has occurred, v <= 3, that is, dim V_k(s) <= 4.

*Which of them hold for all g, h >= 2.* (R0) to (R5) always hold, for any numbers g, h:
(R0), (R1): fact (a) and the definitions. If an a-stage is old, dim V_k grows and dim Z does not, so X = 1.
(R2): if Z grows at a b- or c-stage, so does W. Down stages have kappa >= 1 before them because kappa >= 0 after them by (e). At a down stage dim V_k grows and dim Z does not. Idle stages need X = 1 by (c). The last sentence is (b).
(R3), (R4): Lemma 4. X does not change inside such an interval. kappa = 0 after the first a-stage means that an old a-stage or a down stage has occurred, so X = 1.
(R5): Lemma 5. Its hypothesis is on the stages <= s only: one b-stage **so far**. The total h does not enter. The proof uses the rows s_1 (ending at the b-stage) and s_2, s_3, s_4 in V_(k+2), the row s_1A, which can be any element of V_k, and X_k(s) = 0. So the number of a-stages does not enter.
(R6) is not always true. Lemma 6 also has a hypothesis on the stages <= s only (one a-stage so far); r_2, ..., r_5 are any rows of V_(k+1), ending at b- or c-stages, so h does not enter. For K >= 7 it says: (R6) holds, **or** there is a window T_k^w of dimension >= K-4 on which the row of the first a-stage acts as 0.

**Windows.** For a window T_k^w the numbers g, h, the kinds a, b, c and the facts (a), (b) are the same, since they do not depend on functionals. New, old, down, kappa, U are defined with T_k^w, T_(k+1)^w. The number of new stages is dim T_k^w, because V_k maps onto the dual of T_k and so onto that of T_k^w. If the first a-stage is old for the window, then X = 1 from the first stage on, and only (R0), (R1), (R2) and the parts of (R3), (R4) with X = 1 are needed. These hold for windows by (e) and Lemma 4.

**Definition.** N_gen(g,h): the largest number of new stages in a sequence of events allowed by (R0) to (R6). N_old(g,h): the same if the first a-stage is old (then (R5), (R6) are empty). N*(g,h) = max(N_gen(g,h), N_old(g,h)+4).

**Theorem 3 [P], given N_gen and N_old.** *In the setting above, K <= N*(g,h).*
*Proof.* A sequence of events that makes all polynomials of T_k vanish has exactly K new stages (e).
If K <= 6, there is nothing to prove: A, A, B, new, new, B with four new c-stages after it (two a-stages, kappa = 2, X = 0) is allowed for all g, h >= 2, so N_gen >= 10.
Let K >= 7. If (R6) holds, all rules hold and K <= N_gen. If (R6) fails at a stage s, then X_k(s) = 0, there is one a-stage <= s and dim V_k(s) >= 5. Lemma 6 gives a window of dimension >= K-4 in which the first a-stage is old. Its dimension is its number of new stages, so K-4 <= N_old. QED

So the "4 +" is the loss of at most four dimensions in Lemma 6, and it is added to the window count, not to N_gen. **No threshold K >= 15 is needed.** For (2,2) it is the conclusion: N*(2,2) = max(14, 10+4) = 14.

**Numbers [X]** (`count2b.py`, `count2b.log`). For all 2 <= g,h <= 12
 N_gen(g,h) = 2gh+2g^2-2g+h, N_old(g,h) = 2gh+2(g-1)^2+g-2, so N_gen-N_old-4 = g+h-4 >= 0 and **N* = N_gen**.
These formulas are verified for this range, not proved for all g, h. Only values in this range are used; other pairs are treated as allowed.

| g \ h | 2 | 3 | 4 | 5 | 6 | 7 | 8 | 9 |
|---|---|---|---|---|---|---|---|---|
| 2 | 14 | 19 | 24 | 29 | 34 | 39 | 44 | 49 |
| 3 | 26 | 33 | 40 | 47 | 54 | 61 | 68 | 75 |
| 4 | 42 | 51 | 60 | 69 | 78 | 87 | 96 | 105 |

An order of events that reaches N_gen: for g = 2: A, A, B, 2 new, then h-1 times (B, 4 new), down, 3 new, down, 1 new: 2+3+5(h-1)+3+1 = 5h+4.

**Corollary 4 [P]+[X].** *If K >= 30 and k+2 <= p/2, then d_(k+1) >= d_k+3.* (Explicit methods, [S2]: k >= 29.)
Proof. F_(k+2) = F_(k+1)+AF_(k+1)+DF_(k+1)+(one column), and AF_k+DF_k is in F_(k+1). So h <= 2g+1. With g = 2 this gives h <= 5 and K <= 29. QED

## 4. Stage bounds

`bounds2b.py` [X] minimizes d_j over all sequences of increments that satisfy
- d_7 >= 7 and growth >= 2 from k = 7 on (type O) [Q: D, Lemmas E, B]; d_6 >= 7 and growth >= 2 from k = 6 on (type N) [Theorem 2];
- K <= N*(g,h) for each k with k+2 <= p/2, where g, h are the increments at k and k+1;
- k+1 <= D^2+3D+1, D = g+h, where polynomials in E_(k+2) are unique [Q: D, Theorem 9] (in type N not for k+2 = p/2).

The two ends are then combined by the table in [D], Theorem 10. Increments up to 59 are allowed; the program asserts that larger ones cannot give a smaller d_j. (`more.py` of the first check allows only increments up to 11 without saying why this is enough. The results are the same.) The minimum is always attained with type O at both ends. Adding h <= 2g+1 changes nothing up to order 100.
Up to order 33 the bounds are 5q-15 (p = 2q) and 5q-12 (p = 2q+1).

"before [D]": [D] with Theorem 9; "Theorem 1": the notes, only (g,h) = (2,2) excluded; "all pairs": Theorem 3.

| p | 34 | 35 | 36 | 37 | 38 | 39 | 40 | 41 | 42 | 43 | 44 | 45 |
|---|---|---|---|---|---|---|---|---|---|---|---|---|
| before [D] | 70 | 73 | 75 | 78 | 80 | 83 | 85 | 88 | 90 | 93 | 95 | 98 |
| Theorem 1 | 71 | 75 | 77 | 80 | 83 | 87 | 89 | 92 | 95 | 99 | 101 | 104 |
| **all pairs** | **71** | **75** | **77** | **80** | **83** | **87** | **89** | **92** | **95** | **99** | **101** | **104** |

| p | 46 | 47 | 48 | 49 | 50 | 51 | 52 | 53 | 54 | 55 | 56 | 57 |
|---|---|---|---|---|---|---|---|---|---|---|---|---|
| before [D] | 100 | 103 | 105 | 108 | 110 | 113 | 115 | 118 | 120 | 123 | 125 | 128 |
| Theorem 1 | 107 | 111 | 113 | 116 | 119 | 123 | 125 | 128 | 131 | 135 | 137 | 140 |
| **all pairs** | **107** | **111** | **114** | **118** | **121** | **125** | **128** | **132** | **135** | **139** | **142** | **146** |

| p | 58 | 59 | 60 | 61 | 62 | 63 | 64 | 65 | 66 | 67 | 68 | 69 |
|---|---|---|---|---|---|---|---|---|---|---|---|---|
| before [D] | 130 | 133 | 135 | 138 | 141 | 145 | 147 | 150 | 153 | 157 | 159 | 162 |
| Theorem 1 | 143 | 147 | 149 | 152 | 155 | 159 | 161 | 164 | 167 | 171 | 173 | 176 |
| **all pairs** | **150** | **155** | **158** | **162** | **165** | **169** | **172** | **176** | **179** | **183** | **186** | **190** |

| p | 70 | 71 | 72 | 73 | 74 | 75 | 76 | 77 | 78 | 79 | 80 | 81 |
|---|---|---|---|---|---|---|---|---|---|---|---|---|
| before [D] | 165 | 169 | 171 | 174 | 177 | 181 | 183 | 186 | 189 | 193 | 195 | 198 |
| Theorem 1 | 179 | 183 | 185 | 188 | 191 | 195 | 197 | 200 | 203 | 207 | 209 | 212 |
| **all pairs** | **193** | **197** | **200** | **204** | **207** | **211** | **215** | **220** | **223** | **227** | **231** | **236** |

| p | 82 | 83 | 84 | 85 | 86 | 87 | 88 | 89 | 90 | 91 | 92 | 93 |
|---|---|---|---|---|---|---|---|---|---|---|---|---|
| before [D] | 201 | 205 | 207 | 210 | 214 | 219 | 221 | 224 | 228 | 233 | 235 | 238 |
| Theorem 1 | 215 | 219 | 221 | 224 | 228 | 233 | 235 | 238 | 242 | 247 | 249 | 252 |
| **all pairs** | **239** | **243** | **247** | **252** | **255** | **259** | **263** | **268** | **272** | **277** | **281** | **286** |

| p | 94 | 95 | 96 | 97 | 98 | 99 | 100 |
|---|---|---|---|---|---|---|---|
| before [D] | 242 | 247 | 249 | 252 | 256 | 261 | 263 |
| Theorem 1 | 256 | 261 | 263 | 266 | 270 | 275 | 277 |
| **all pairs** | **290** | **295** | **299** | **304** | **308** | **313** | **317** |

The numbers of the first check (114, 118, 121, 139, 158, 231, 317 at orders 48, 49, 50, 55, 60, 80, 100) and its N* are confirmed. All values that the notes list for Theorem 1 are confirmed.

## 5. Gaps and repairs

- Remark of the first check: it was stated with K >= 15 and without a proof. Repaired in Section 3; the condition is not needed.
- Notes: the sentence in the hand count mentioned in Section 1. Not needed for the result.
- The counts for (g,h) other than (2,2) rest on programs: mine (two methods for six pairs, one method for the others) and that of the first check, which agrees for the 12 pairs in its log.

## 6. Not checked

- Propositions 7 and 8, and Sections 5 and 6 of the notes (openings, why d_10 >= 14 does not follow, order 16).
- [D] except Lemma 4(b), Lemma A and the parts of Section 4.3 used in Lemma 6. Lemmas 7, 8, B, C, D, E, Theorem 9 and the table of Theorem 10 were read and are quoted; their check is `../dirk_lower/CHECK.md`.
- The programs of the notes other than `count.py` (read, not run). Of the first check I read `more.py`, `mycount.py`, `mybounds.py` and did not run them.
- Closed forms of N_gen, N_old outside 2 <= g,h <= 12. Whether any of the numbers N* is the best possible.

## 7. How to reproduce

Laptop, one thread, each run under one minute, small memory. OUT: a folder outside the repository; M = `../../dirk`.

    python3 count2b.py 12                                count2b.log
    python3 bounds2b.py 100 NEWFILE                      bounds2b.log, dirk_bounds_100.txt
    python3 rules2b.py mod                               rules2b_mod.log
    python3 rules2b.py M/order22b/methods/s47_p22_first.txt ...      rules2b_stored.log (file names in the log)
    clang++ -O2 -std=c++17 chains2b.cpp -o OUT/chains2b;  OUT/chains2b 13 7 0 6;  OUT/chains2b 13 8 1 6;  OUT/chains2b 17 10 0 5  ...      chains2b.log
    python3 typeN2b.py 13 N 1;  python3 typeN2b.py 11 N 1;  python3 typeN2b.py 11 N 0      typeN2b.log
