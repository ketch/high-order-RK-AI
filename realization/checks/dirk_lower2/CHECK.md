# Check of `../../dirk/lower2/NOTES.md` (better lower bounds for DIRK methods)

2026-12-08, independent checker (one AI agent). Not peer reviewed, not formalized.
Labels: [P] proof read line by line and rederived by hand; [X] exact; [M] modulo a prime; [N] numerical; [Q] quoted, not checked here.
Notation is that of the notes. [D] = `../../dirk/lower/NOTES.md`, [S2] = `../../superlinear/step_two/NOTES.md`, [G9] = `../../growth9/NOTES.md`. "Opening": the first stages of a tableau.

## Verdict

| claim | verdict |
|---|---|
| 1. Theorem 1: d_(k+2) >= d_k+5 for K >= 15, k+2 <= p/2 | **correct** [P], count [X] with an enumeration of my own: 14, and 10 in a window |
| 2. Theorem 2: type N, d_5 >= 5, d_k >= 2k-5 for k >= 6 | **correct** [P]; the two excluded cases also exhaustively modulo primes [M] |
| 3. Stage bounds | **correct** [X], all values recomputed. From order 48 on the lemmas of the notes give more than the notes state (Section 4; my remark, not checked by others) |
| 4. Proposition 8, Proposition 7 | **correct** [P], Proposition 7 given the proof of [G9], Proposition 4, which I reread for nonzero diagonal entries elsewhere |
| 5. The two 25-stage tableaux of order 16 | **correct** [N], and stated with the right strength |

No error that affects a result, and no gap in a proof that changes a statement. Three short arguments are missing or only quoted (Section 2) and one sentence of the hand count is wrong as it stands (Section 2, item 4; the total 14 is not affected).

## 1. Statement by statement

| statement | result |
|---|---|
| V_(j+1)A, V_(j+1)D in V_j; rA acts as f -> r(Jf), rD as f -> r(tf) | [P] A f(D)z - (Jf)(D)z is in F_(j+1). Type O: all columns used vanish at stage 1. |
| Lemma 3 | [P] w(DA-AD-A^2) acts as w((tJ-Jt-J^2)f) = 0 on T_j, so it is in X_j(m) = 0. Entry at m: -a_mm^2 w_m. |
| (a), (b) | [P] With (A-a), (D-c) in place of A, D. No functionals occur, so they hold for every window. |
| (c) | [P] The step from X_k(s-1) = 0 gives dim X_k(s) = 1; wA and wD are in X_k(s), hence multiples of w. That wA ends earlier is not needed. Not used in windows. |
| (d) | [P] JT_k = tT_k in both types. |
| (e) | [P] V_k maps onto T_k^* because 2k <= p-4. kappa+1 = dim U_(k+1)-dim U_k >= 1. |
| D diagonalizable on Q | [P] See Section 2, item 1. The diagonal of A plays no role. |
| Lemma 4 (i) | [P] On an exact block all of w, wA, wD stay in the spaces needed, so the identity holds on Q; the traces of A^2, A^3, ... are 0, A is nilpotent, A^2 = 0. The exclusion of 2 kappa+2 uses J injective, orders of vanishing at 0 and D diagonalizable; order 0 (type N) is allowed. |
| Lemma 4 (ii) | [P] The points where the quotient q must vanish are the roots of the common factor and 0; there is at most one such point, so the factor is t^d, d >= 0. If U_k(b) != 0 only D is used, so b-stages are harmless. If U_k(b) = 0 and there is a b-stage, the block without its last new stage has U_k != 0, so dim Q <= 2. |
| Lemma 5 | [P] s_2, s_3, s_4 end at stages with zero diagonal entry by Lemma 3, so s_iA is a combination of earlier rows. s_1A may have a component on s_1 (entry a). The step x = 0: the rest of the identity is (y-th-1)s_1+x s_1A = 0; if x != 0, s_1A and then s_1D = xi s_1+(th-1)s_1A are multiples of s_1, against (E). (DR) is applied to s_2, s_3 and to s_3, s_4, which are neighbors in V_(k+1)(s), with s_iD in V_(k+1). |
| Windows | [P] T_k^w = span of consecutive monomials; J and t map it into T_(k+1)^w, and both images are equal. dim T_(k+1)^w = dim T_k^w+1. V_k maps onto the dual of T_k^w. The proofs of (e) and Lemma 4 use nothing else. a- and b-stages do not depend on the window; new, old, down, kappa and U do. Rules that use X_k = 0 (2 kappa instead of 2 kappa+1, Lemmas 3, 5, 6, (c), (d)) are not used in windows, neither in the notes nor in `count.py`. |
| Lemma 6, al = 0; al = 1, xi != 0 | [P] Independence of the moments 1..K replaces the zero rule of [D] everywhere. Numbers of indices for Lemma A of [D]: K-s+2 >= 4, 5 for s <= K-3. s = K+1 is excluded because r_2 would act as 0. |
| Lemma 6, al = 1, xi = 0 | [P] All index ranges: s-3 >= 2 is needed (s >= 5), s+1 <= K-1 for r_3 and s+2 <= K-1 for r_4. nu_1(r_3) is not determined at first; it does not enter. Type N: nodes la' - ka = 0 for r_3, r_4, coefficient (s+2)mu_3-mu_3. |
| Lemma 6 as a whole | [M] Section 3, test 2, including K = 15. |
| Count in Section 3 | [X] Section 3, test 1. |
| [D], Lemma B at k and k+1 | [P] Range: k+1 <= p/2-1 <= p-6. |
| Theorem 2, d_5 >= 5 | [P] K = 3, 4, 5; Lemmas 7, 8, C of [D] hold for k >= 2 in type N. In (DR) the coefficient is th(4)-1. Both cases rederived. |
| Theorem 2, d_6 >= 7, (S2) | [P] With the shifted index, r_2 = U_1 (th = -1), G and H are as stated, (9) is an identity of degree <= 3 at four values. s_4D = s_4-(i+1)s_3 for s_4 = U_i, because U_i, U_(i+1), U_(i+2) are independent on four indices. |
| Theorem 2, d_6 >= 7, (S1) | [P] H-3G, ka'^2 = 0, ka_1 = 0, r_1(D-xi) = 2s_3-3ka s_4; the entry at stage 5 gives ka = 0. xi = 0 is included. |
| Formulas 5q-13, 5q-11, 5q-12, 5q-9 for ends of type N | [P], [X], with q = 6 separately. Order 16: 27 or 28 stages, order 17: 29 or 31. So 25, 26 and 28 stages need type O at both ends. |
| Proposition 8 | [P] 9+9+7 = 25 forces equality; E_8 is the annihilator of Fh_7 because the pairing has degree 15 <= p-1; <t^a P> = be for a <= 7. Both ends can be normalized together: the first change of basis involves only stages with node 0, the second only stages with node 1. |
| Proposition 7 | [P] Section 2, item 3. [N] no violation on the stored methods (test 5). |
| `count.py` | [X], read after my own program was finished: every rule is one of the lemmas, and no arrangement is missing. Its table agrees with mine at every order that it lists. |

**Places where the explicit proof uses that rA ends earlier than r:** nilpotency of A on Q (replaced by traces), (a), (b) (replaced by A-a), (c) (not needed), Lemmas 3 and 4 of [S2] (replaced by Lemmas 5 and 6 here). I found no other place.

## 2. Omissions and repairs

1. *Why D is diagonalizable on Q (Lemma 4).* The notes only state it. V_k(b)/V_k(a) is embedded in the rows on (a,b] by restriction. Each class has a representative w in V_(k+1)(b), since there is no a-stage in (a,b], and wD is in V_k(b). So the image is invariant under the diagonal matrix D, and Q (also Q for a window) is a quotient of it that is compatible with D.
2. *[D] is used for indices that are not in its range of small K (Lemma 6).* [D], Lemma A, is stated for general sigma and K, and its proof does not use the zero rule. So the use for s up to K-3 is allowed.
3. *Proposition 7.* It should be said where the zero diagonal entries are used: the entries of (1), (2), (P), (Q) of [G9] at b1, b2, b3, b4 contain a term (row)A whose row can end at that stage. Lemma 3 gives a = 0 at b1, b2 from X_(k-2)(b2) = 0, at b3, b4 from X_(k-1)(b4) = 0, at b5, b6 from X_k(b6) = 0. A is injective on V_k(b4) and V_(k+1)(b6) by (d). Diagonal entries at stages between the b_i do not occur.
4. *Hand count in Section 3.* "If a b-stage is left when X_k != 0 begins: at most 13" holds only if both a-stages have been used. With the sequence new, down, new one gets 4+1+1+(3+1+3)+1 = 14 with a b-stage left. The notes cover this by "all other arrangements give at most 14" and by the program. **So 14 is reached by two different arrangements**, and lowering 15 in Theorem 1 needs a better estimate for both.
5. *Lemma 4 (ii) cannot be omitted:* without it the window count is 11, which does not contradict a window of dimension K-4 = 11 at K = 15.
6. *Section 5, stored methods.* "The smallest d_10 is 14" comes from degrees k > p/2 (order 14), where the lower bounds say nothing. For k <= p/2 the smallest d_9 is 12 (30 ends) and the smallest d_10 is 15 (18 ends). Also, d_8 = 9 at both ends occurs already for the two 25-stage tableaux of order 16, not only from order 19 on. Nothing depends on this.

## 3. Own programs

1. `mycount.py` [X], written from the statements of the lemmas before `count.py` was read: maximum 14; first a-stage old with window rules 10; new-down-new 14. Controls: without Lemma 6: 16, without Lemma 5: 18, with the bounds for explicit methods: 13, as in [S2]. `mybounds.py` [X]: 71, 75, 77, 80, 83, 87, 89 at p = 34..40, 119, 149, 209, 277 at p = 50, 60, 80, 100; the earlier bounds 70, 73, 75, 78, 80, 83, 85, 110, 135, 195, 263; no change for p <= 33; the consequences 36, 40, 42, 45, 47 of a hypothetical d_10 >= 14. The minimum is always at two ends of type O.
2. `chain.cpp` [M]: Lemma 6 without its case analysis, all chains of rows over F_P. (P,K) = (13,8), (17,11), (19,15), (23,16), types O and N: **no chain with five rows without a window of dimension K-4**. With four rows there are 12, 16, 18, 22 such chains (the first two numbers agree with `chain6.cpp`).
3. `openN.cpp` [M]: all openings of type N with prescribed orders, with complete matrices A, D, z (D diagonalizable, no origin row, words span everything, zero rule of [D]). Orders 1,2,3,4,>=5,>=5 (d_5 = 4): **none** over F_11 and F_13. Orders 1,2,3,4,4,5,>=6,>=6 (d_6 = 6): **none** over F_11 (136 openings with 7 stages, none with 8). Controls: without the zero rule 828576 openings with d_5 = 4 (so the zero rule, which uses later stages, is needed); orders 1,2,3,4,4,5,5,6,6 (d_6 = 7) are completed in each of three samples.
4. `rules.py`: (b), (c), (e), Lemmas 3, 4, 5 from the definitions, Lemma 4 and (e) for **all** windows. [N] all 27 stored DIRK tableaux of orders 14 to 22 under `realization/dirk`, 54 ends, 3 <= k <= p/2; [M] 3591 openings of type N over F_11. No violation. *Weak for the extreme cases:* at most 2 rows in Lemma 5 and at most 2 new stages in an exact block occur, as the author says.
5. `ladder.py` [N], stored methods of orders 14, 16, 18, 20, 21, 22, 5 <= k <= p/2: at 44 cases (end, k) the hypotheses of Proposition 7 hold; the orders are never the excluded ones, and the stages are explicit as Lemma 3 says. The excluded orders do occur (68 cases) where a hypothesis fails, so the hypotheses cannot simply be dropped.
6. `lin16.py` [N]: both 25-stage tableaux, 65535 conditions of linear problems: largest error 4.5e-107 and 5.6e-105 (the 4.4e-58 of the notes is the precision of the arithmetic used there); all 65536 conditions of the next order fail. Both ends have type O, d_1..d_8 = 0,0,1,2,3,5,7,9. The 14 rows on the stages 2..24 orthogonal to F_8 kill P_8 to 2.1e-99; the polynomial of degree 7 is not killed (2.5e-5 to 2.8e-2), and the row of stage 25 does not kill P_8, as it must be.

**Strength of the claim on order 16.** The notes say that the conditions hold numerically, that exact tableaux nearby are not proved to exist, and that only then linear problems cannot give 26. This is right. "Very probably not provable" is an expectation, not a result, and is worded as one.

## 4. Remark: the same lemmas give more from order 48 on (mine, to be checked by someone else)

The notes use the count only for (g,h) = (2,2). Lemmas 4, 5, 6 do not depend on g and h: Lemma 5 needs one b-stage, Lemma 6 one a-stage. If Lemma 6 gives a window, K-4 is at most the window count. So for K >= 15 the pair (g,h) is impossible if K > N*(g,h), the maximum of the full count and 4 + the window count (`more.py` [X]):
N*(2,2) = 14, N*(2,3) = 19, N*(2,4) = 24, N*(2,5) = 29, N*(3,2) = 26, N*(3,3) = 33.
With all pairs the bounds are unchanged up to p = 47, and then

| p | 48 | 49 | 50 | 55 | 60 | 80 | 100 |
|---|---|---|---|---|---|---|---|
| notes | 113 | 116 | 119 | 135 | 149 | 209 | 277 |
| with all pairs (g,h) | 114 | 118 | 121 | 139 | 158 | 231 | 317 |

This is what [S2] does for explicit methods. I have only one program for these counts. With the rules for explicit methods it reproduces the values of [S2]: 13, 18, 23, 28 for (2,2) to (2,5) and 25 for (3,2).

## 5. Not checked

- [D], except the parts reread for Lemma 6 and Theorem 2 (Lemmas A, B (ii), C, D, 7, 8, Section 4.3); its check is `../dirk_lower/CHECK.md`. [G9], Proposition 4, was read for the diagonal entries; its own checks are `../growth9/` and `../growth9b/`.
- Section 5 of the notes except Proposition 7, the consequences of d_10 >= 14 and the dimensions of stored methods: the openings with d_9 = 11 modulo 17, the parameter counts [H], `special_steps.py`, items 2 to 4 of "Where it fails", and the unstored program on sequences of orders.
- `open.cpp`, `chain6.cpp`, `test_rules.py`, `dims.py` were not read; I compared only their logs with my results.
- Conditions for nonlinear problems. Existence of exact tableaux near the two stored ones.
- The tests modulo primes are tests, not proofs in characteristic 0.

## 6. How to reproduce

Laptop, one thread, each run at most about one minute, small memory. Build the C++ programs outside the repository (OUT). M = `../../dirk`.

    python3 mycount.py;  python3 mybounds.py;  python3 more.py
    clang++ -O3 -std=c++17 chain.cpp -o OUT/chain;   OUT/chain 13 8 0;  OUT/chain 13 8 1;  OUT/chain 17 11 0;  FAST=1 OUT/chain 19 15 0   (others: logs/chain.log)
    clang++ -O3 -std=c++17 openN.cpp -o OUT/openN
    Z8ROWS="2:3 3:4 4:5" OUT/openN 11 1 2 3 4 5 5;   Z8ROWS="2:3 3:4 6:6" OUT/openN 11 1 2 3 4 4 5 6 6      (63 s)
    Z8ROWS="2:3 3:4" KEEP=9 SEED=2 OUT/openN 11 1 2 3 4 4 5 5 6 6                                           (control)
    PRINT=1 KEEP=9 STOP=400 SEED=5 OUT/openN 11 1 2 3 4 4 5 5 6 6 | python3 rules.py mod
        (logs/rules_mod.log: the same for the orders 12334555, 12234555, 1234456, 12334455, 11234555, 112234555, 12343555, 112334555)
    python3 rules.py num 22 M/order22*/methods/*.txt;  python3 ladder.py 22 M/order22*/methods/*.txt        (other orders in the same way)
    python3 lin16.py M/order16/methods/lin16_s25_2.txt M/order16/methods/lin16_s25_4.txt
