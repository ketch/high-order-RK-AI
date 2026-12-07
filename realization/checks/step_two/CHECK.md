# Independent check of `realization/superlinear/step_two/NOTES.md`

Date: 2026-12-07. Checked by an AI agent that did not write the notes. Each lemma was derived by hand before the author's scripts were used. Not peer reviewed, not formalized.
Labels: **proved** = derived by hand here; **exact** = computed exactly (over Q, with integers, or modulo a prime); **quoted** = taken from a file that was checked earlier. Nothing here is floating point.

## Verdict

**Theorems A and B and the stage bounds are correct.** I looked for a third error and found none: Lemmas 1 to 4, statements (a) to (d), Proposition 5, the program `count.py` and the stage table all hold, for types I, II and III. The omissions are small (listed under "Omissions") and do not affect a result.

**Two lemmas can be sharpened** (proofs below; they are mine and need a check by someone else):
- Lemma 3 holds with 2 instead of 3, by the same computation. Then N(2,2) = 13 instead of 14 and N(2,5) = 28 instead of 29. Theorem A then holds for 14 <= k <= p-14, Theorem B for 29 <= k <= p-29, and the first improved order is 32 (70 stages) instead of 34.
- Lemma 4 holds for every h in the form dim V_k(s) <= 3, with a shorter proof. This does not change the numbers N(g,h) that I computed.

Lemma 2 is not needed for g >= 2 (exact, g, h <= 5).

## Step by step

| Step | Verdict | What was checked |
|---|---|---|
| V_j, last stages, V_{j+1}A, V_{j+1}D in V_j | correct, proved | Types I, II: the entry of wA at stage 1 can be dropped, because row 1 of A is zero and all columns used vanish at stage 1. So A and D restricted to the stages > o act on the rows. dim V_j(s) = number of stages in (o,s] that are not pivots of F_j. |
| (1) | correct, proved | Needs w orthogonal to F_{j+1}, so j <= k for w in V_{k+1}. For w in V_{k+2} it also holds for j = k+1. Only j >= 1 is used, also in type III. |
| S, T: W_s -> Z_s | correct, proved | They are restrictions of fixed linear maps K^{k+1} -> K^k. S maps W_s into Z_{s-1}. |
| Kinds of stages | exhaustive, proved | At a stage that is not free V_k(s) = V_k(s-1) + V_{k+1}(s), so Z cannot grow without W. W -> Z (dropping nu_{k+1}) need not be injective; this is allowed ("down"). A b-stage can be regular new, down, or change neither Z nor W; the last kind occurs (test 1). |
| N >= min(k,p-k) | correct, proved | Rows bC^a, a <= p-1-k, and degrees a+j <= p-1. Type I: Cauchy matrix 1/(a+j+1). Types II, III: the form with weight 1-t on polynomials of degree < M is nondegenerate. |
| (2), kappa >= 0 | correct, proved | If U_k(s) = 0, kappa can be -1; then Z is everything and no new stage follows. |
| Q: isomorphism | correct, proved | Onto because no stage is free; equal dimensions because kappa does not change. |
| T diagonalizable on Q | correct, proved, also with zero-moment rows | V_k(b)/V_k(a) is embedded in the rows on (a,b] by restriction. Its image is invariant under the diagonal matrix D, because every class has a representative in V_{k+1}(b). The map onto Q commutes with D and T, so its kernel is invariant. |
| Exact block, S^2 = 0 | correct, proved | For w in V_{k+2} the three moments are (j+2), (j+1) and 1 times nu_{j+2}(w), 1 <= j <= k. In operators ST - TS = S^2; apply the lemma with C = -T. |
| Lemma 1, 2(kappa+e) | correct, proved | dim{w : Sw in Z_a} <= dim Z_a + e. If X(b) = 0, then e = 0 by (F2) with eigenvalue 0. |
| Lemma 1, 2(kappa+1) excluded | correct, proved | Equality gives U'_{k+1} in JU_k and ker J = JR, hence U'_{k+1} in J(JU_k). The eigenvector argument at t = 0 is valid; u_la can be taken in U_k because U_{k+1} = U_k + U'_{k+1}. |
| Lemma 2 | correct, proved | dim U_{k+1} = dim U_k + 1 forces the degrees to be an interval. Number of distinct roots r: m+1 <= max(m+2-r,0), so r = 1. Case U_k(b) = 0: G has degree exactly m+1 because U_k(a) and U_{k+1}(b) intersect in U_k(b) = 0; the characteristic polynomial is as stated with c_i != 0. |
| (a), (b), (c), (d), (3) | correct, proved | In (c) the row w ends at s because X(s-1) = 0. In (d) (3) holds because the row has zero moments and lies in V_k(s). |
| Lemma 3 | correct, proved; not sharp | See below. The number of free stages does not matter, so it may be used for all g. |
| Lemma 4, case (a) | correct, proved | The moments (5) of `growth/PROOF.md` hold for 1 <= j <= k; Step 5 there needs j = 2,...,5, so k >= 5, and only s_3 in V_{k+1}. xi = 0 is excluded by X(s) = 0. |
| Lemma 4, case (b) | correct, proved | Signs, (4) and (5) rederived. Range 2 <= j <= k. Divisions are by b_{j+1} with j+1 >= k-1 >= j_0, and by xi. Solutions near degree k: j_0 = k with xi != 0, and l = k, k+1 with xi = 0, are all excluded; k >= 4 is enough here. Also exact, test 3. |
| Proposition 5 | correct, proved | All orders of events; every use satisfies its hypotheses. X = 0 before the first old free or down stage by (c). Lemma 3 is used only before the second b-stage, Lemma 4 only before the second free stage. Two omissions, below. |
| `count.py` | correct, exact | Own program with all kinds of stages written out: equal for all g, h <= 6. The rules with pre = 'rbn', 'rbb' are Lemma 4 for general h ("all three are b-stages"); the rule v >= 3 is Lemma 3 for general g; used >= 1 is (b). No rule goes beyond the lemmas. Leaving out b-stages that change nothing is harmless. |
| Theorem A | correct, proved | g, h >= 2 needs k+1 <= p-5. |
| Theorem B | correct | h <= 2g+1 proved: two new columns give at most four products, plus the residual of degree k+2. N(2,h) = 14, 19, 24, 29 for h = 2..5: exact. |
| Stage bounds | correct, exact | See below. |

## Omissions (none affects a result)

1. Proposition 5 (i) does not mention the order new, down, old. It gives at most 3+1+1 = 5.
2. A b-stage at which neither Z nor W grows is not mentioned in the hand count. It only separates exact blocks and uses up a b-stage, so a new b-stage is at least as good.
3. "D is diagonal in the entries at the last stages" needs the argument in the table above.
4. `count.py` prints "general/PROOF.md"; the bound it compares with is in `superlinear/PROOF.md`.
5. "For p <= 40 only N(2,2) is used" is true, and remains true up to p = 47.

## Sharper Lemma 3 (proved)

*If X(s) = 0 and there is only one b-stage <= s, then dim V_{k+1}(s) <= 2.*

Take s_1, s_2, s_3 as in the notes: s_2, s_3 in V_{k+2}, s_2A = s_1, s_3A = s_2, rho = s_1A, s_2D = xi s_2 + theta s_1. Use (3) also for s_2, which the notes do not do:
 s_1D = s_2AD = s_2DA - s_2A^2 = xi s_1 + (theta-1) rho.
rho ends before s_1, so the node at the last stage of s_1 is xi. Then the entry of s_2(D-xi) = theta s_1 at that stage is 0, so theta = 0. But (3) for s_3 gives s_3(D-xi) = (theta+1)s_2, and the nodes at the last stages of s_2 and s_3 are equal, so theta = -1. Contradiction. QED

The value 2 is attained by E1, E0 (test 1). Hand count with this lemma for g = h = 2: the first part has at most 2+2+1+4 = 9 stages, and the total is at most max(9+3, 4+7, 2+7) + 1 = 13. Order new, down, new: 13 as in the notes. The other cases give at most 11. So N(2,2) = 13.

## Stronger Lemma 4 (proved)

*Let k >= 5, X(s) = 0 and only one free stage <= s. Then dim V_k(s) <= 3, for every h.*

Let r, s_1, s_2, s_3 be the first four rows; s_1, s_2, s_3 in V_{k+1}. Then s_1A = r, s_1D = xi s_1 + theta r, s_2A = s_1 + mu r, s_2D = c s_2 + y s_1 + x r, after scaling. With b_j = nu_j(s_1) and t_j = nu_j(s_2), (4) of the notes holds, t_{j+1} = b_j + mu b_{j+1} for 1 <= j <= k, and for 2 <= j <= k
 (j+1-y)b_j + ((j+1)mu - x)b_{j+1} = c b_{j-1} + c mu b_j.   (5')
- *xi != 0, b_{k-1} != 0.* As in the notes, j = k-2, k-1, k give c = xi. So y = 0 (equal nodes), and then (theta+1)(j+1-theta)/xi + mu theta - x = 0 at three points, so theta = -1, x = -mu. With s_2 - mu s_1 in place of s_2 these are the three rows (5) of `growth/PROOF.md`, and Step 5 there excludes s_3.
- *xi != 0, b_{k-1} = 0.* Then b_j = 0 for j < k and b_k != 0. t_j = 0 for 2 <= j <= k-1, and degree 1 gives c t_1 = 0. t_1 != 0, since s_1, s_2 are independent in degrees <= k. So c = 0. Let s_3A = la s_2, la != 0 (A is injective), and s_3D = c_3 s_3 + y_3 s_2 + (terms in s_1, r). Degree 2: 0 = 3nu_3(s_3) = c_3 la t_1, so c_3 = 0 = c, and y_3 = 0 (equal nodes). Degree 1: 2 la t_1 = 0, a contradiction.
- *xi = 0.* Exactly one b_l != 0 with 2 <= l <= k+1. If l <= k-1: (5') for j = l+1 gives c = 0 = xi, so y = 0, and (5') for j = l gives (l+1)b_l = 0. If l = k: (5') for j = 2 gives c b_1 = 0. If c = 0, then y = 0 and j = k gives (k+1)b_k = 0. If c != 0, then b_1 = 0, t_2 = 0, t_1 = 0, and s_2 depends on s_1 in degrees <= k. If l = k+1: b_1 != 0, so c = 0 and y = 0, and degree 1 gives 2b_1 = 2t_2 = 0. QED

This uses neither V_{k+2} nor (3). The second case shows three rows that are not the ladder E2, E1, E0: their functionals are supported near degree k and in degree 1. They exist in actual systems (test 1).

## Counts and stage bounds (exact)

| rules | N(2,2) | N(2,3) | N(2,4) | N(2,5) | N(3,2) |
|---|---|---|---|---|---|
| notes (= `count.py`) | 14 | 19 | 24 | 29 | 26 |
| Lemma 3 with 2 | 13 | 18 | 23 | 28 | 25 |
| Lemma 3 with 2, without Lemmas 2 and 4 | 15 | 20 | 25 | 30 | 27 |
| without Lemmas 3 and 4 | 18 | 23 | 28 | 33 | 32 |
| only Lemma 1 with 2kappa+1, and Lemma 2 | 21 | 27 | 33 | 39 | 36 |
| only S^2 = 0 (blocks <= 2kappa+2) | 26 | 33 | 40 | 47 | 43 |

((a), (b), (c) are used in every line.)

| p | 32 | 33 | 34 | 35 | 36 | 37 | 38 | 39 | 40 | 50 | 60 | 100 |
|---|---|---|---|---|---|---|---|---|---|---|---|---|
| before | 69 | 72 | 74 | 77 | 79 | 82 | 84 | 87 | 89 | 114 | 139 | 267 |
| N(2,2) = 14 only | 69 | 72 | 75 | 79 | 81 | 84 | 87 | 91 | 93 | 123 | 153 | 281 |
| notes, all N(g,h) | 69 | 72 | 75 | 79 | 81 | 84 | 87 | 91 | 93 | 125 | 162 | 321 |
| Lemma 3 with 2, all N(g,h) | 70 | 74 | 76 | 79 | 82 | 86 | 88 | 91 | 94 | 127 | 164 | 326 |

- `bounds.py` prints all orders 12 to 100. All entries of the table in the notes are confirmed. **Up to p = 47 the bounds of the notes depend only on N(2,2) = 14.** From p = 48 on (118 instead of 117) they also use other values N(g,h), so 125 at p = 50 and 162 at p = 60 do.
- Ranges: columns up to degree q, rows up to q-1 (p = 2q) or q (p = 2q+1). Every pair (k,k+1) used has k+1 <= p-5 and k+2 <= q, so min(k,p-k) = k, and Theorem 1 of `superlinear/PROOF.md` applies (2(k+2) <= p for columns, <= p-1 for rows).
- Starting values at degree 5: 5 for columns and for rows; 6 for rows without an end column (quoted). For even p the residual h = 0 and h != 0 give the same number. For odd p, h = 0 always has an end column; the case h != 0 without an end column is computed separately, and the minimum is taken.

## Tests (own code, exact modulo primes, from the definitions)

All run in this directory with `python3 -B`, one core, under one minute each.

1. `test_blocks.py 251` and `test_blocks.py 1009 big`. `build.py` adds stages to a random system so that the new row is orthogonal to F_k, F_{k+1} or F_{k+2} and acts as a prescribed functional (linear equations for the new row of A). Then everything is computed again from the definition of F_j: the kinds of stages, kappa, (a) to (c), (F2), S^2 = 0, DA-AD = A^2 and T diagonalizable on Q, and the bounds of Lemmas 1 to 4 in the sharper form. These systems satisfy (F2) and (F4), which is all the lemmas use, but not the order conditions. E_i is the i-fold integral from 0 to xi, x_1 the coefficient of t.

| System | types | result |
|---|---|---|
| E2 free, E1, E0 | I, II, III | Sharper Lemma 3 (2) and Lemma 4 (3) attained. |
| two such ladders, g = h = 2 | I, II, III | N = 6. Exact block with 2 new stages, kappa = 2, X = 0; the bound is 4. |
| E3 free, E2, zero row (free old), zero row (b), then E1, E0, x_1 | I, II, III | **Exact block with 3 new stages, kappa = 1, X != 0: the bound 2kappa+1 is attained**; g = h = 2. |
| the same at two points xi | I | **Exact block with 5 new stages, kappa = 2: 2kappa+1 is attained**; k = 9, g = h = 3, 273 stages. |
| E2, E1 free, then E1 again, E0 | I, II, III | The third row is a down stage at which X becomes nonzero, as in (c). |
| three functionals near degree k | I, II | The second case of the stronger Lemma 4; no fourth row. |

 In all systems except the one with 273 stages I then tried all 251 nodes of the field for a further stage. No new stage with a row in V_{k+2} was possible in any of them.
2. `test_random.py SEED TRIALS` (100 30; 200 30; 300 35): 95 systems of type I with k = 6 and up to 3 free rows, extended while possible by trying all 101 nodes. No violation. Largest N for g = h = 2: 5. `test_random.py methods`: Euler extrapolation of orders 10 and 12 and the seven stored 14-stage tableaux of order 10, columns and rows: no violation, N >= min(k,p-k); exact blocks have at most one new stage, as the author says.
3. `brute_lemma4.py P k` for (P,k) = (11,5), (13,5), (13,6), (13,8): all solutions for r, s_1, s_2 over the field with P elements are the ladder and the case near degree k, and no s_3 exists. This confirms both cases of Lemma 4 and the stronger form.
4. `count_own.py` (27 s), `bounds.py` (3 s).
5. The author's scripts run and give the stated results. `example7.py` was run but not rederived.

**What the tests do not reach.** For g = h = 2 the largest N in any system is 6, against the bound 14 (13). For X = 0 I reached kappa new stages in an exact block, not 2kappa; whether 2kappa is possible is open. Actual methods of type II were not tested here, only prepared systems of type II.

## Remarks

- **A shorter route.** Lemma 1, the sharper Lemma 3 and (a) to (d) alone give N(2,2) = 15 and N(2,5) = 30. So Theorem A for 16 <= k <= p-16 and Theorem B for 31 <= k <= p-31 need neither Lemma 2 nor Lemma 4, which are the longest parts. The bounds are then 80, 84, 86, 89, 92 stages at p = 36,...,40; the first improved order is 36. With Lemma 1 (in both forms) and Lemma 2, without Lemmas 3 and 4, N(2,2) = 18.
- If Lemma 4 is kept, the stronger form has the shorter proof and replaces both cases.
- Lemma 1 cannot be improved for X != 0 (test 1). With the sharper Lemma 3, N(2,2) = 13 is reached by two different orders of events: both free stages first, and new, down, new. A better block bound for X = 0 alone therefore does not lower it.
