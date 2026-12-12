# Better lower bounds for DIRK methods: what carries over from the explicit case

Date: 2026-12-08. One AI agent. Not peer reviewed, not formalized. Checked by two separate agents: `../../checks/dirk_lower2/CHECK.md` (Theorems 1 and 2, the stage bounds, Propositions 7 and 8, Section 6) and `../../checks/dirk_lower2b/CHECK.md` (Theorems 1 and 2, the stage bounds). Both found them correct; the short arguments missing here are given there. Corrections from these checks are marked.
**From order 48 on the second check has better bounds** (its Theorem 3: the same count for all pairs of growth numbers, not only 2, 2).

**Current status (2026-12-12):** the bounds of this note are superseded by `../lower3/` (FINDINGS 165): 51, 55, 57, 60, 63, 66, 69, 72 stages at orders 26-33 and 75, 78, 81, 84, 87, 90, 93 at orders 34-40 (all values in `../lower3/dirk_bounds.txt`). So the bounds at orders 34-40 in the status table below are superseded, and the sentence "The bounds for orders 12 to 33 do not change" holds only for orders 12-25. Order 16 needs 25 or 26 stages (FINDINGS 81).

**Status.**

| question | answer |
|---|---|
| (a) analog of "d_9 >= 14" | The analog is **d_10 >= 14**. **Open.** It would give 36, 40, 42 at orders 20, 21, 22 (now 35, 38, 40). |
| could the analog start one degree earlier, with d_9 >= 12? | Not with the arguments used so far: openings with d_9 = 11 exist modulo 17 that pass the tests used here [M]. No stored method has d_9 < 12 [N]. |
| two steps of growth two at higher degree | **Theorem 1 [P], count [X]: d_(k+2) >= d_k+5 for k >= 15** (k >= 14 if there is no explicit first stage). **Better DIRK bounds from order 34 on**: 71, 75, 77, 80, 83, 87, 89 at p = 34..40 (before 70, 73, 75, 78, 80, 83, 85). |
| ends without an explicit stage (type N) | **Theorem 2 [P]: d_k >= 2k-5 for k >= 6** (before 2k-6). So 25 or 26 stages at order 16, and 28 at order 17, need an explicit stage at both ends. |
| (b) analog of "order 16 with 29 stages is impossible" | **Very probably not provable from the conditions of linear problems**, which is all that the explicit proof uses: two 25-stage DIRK tableaux of order 16 for linear problems are stored [N]; an exact one nearby (existence not proved) would be a counterexample. The structural part of the explicit proof does carry over (Proposition 8 [P]). |
| does the DIRK proof reduce DIRK methods to explicit ones? | No. It repeats the argument with rows r(A-a_ii), r(C-c_i). |

**The bounds for orders 12 to 33 do not change.** Order 16 stays open (25 or 26 stages).

Scope: A lower triangular, diagonal entries arbitrary (zero, nonzero, equal, all allowed), any field K of characteristic 0, only the conditions of linear problems y' = M(t)y.
Labels: [P] proved by hand; [X] exact; [M] modulo a prime; [N] numerical; [Q] quoted; [H] heuristic.
[D] = `../lower/NOTES.md` (checked in `../../checks/dirk_lower/`); [S2] = `../../superlinear/step_two/NOTES.md`; [SL] = `../../superlinear/PROOF.md`; [G9] = `../../growth9/NOTES.md`; [G9b] = `../../growth9b/NOTES.md`; [16b] = `../../one_more/order16_29b/NOTES.md`.

## 1. Notation

A, D = diag(c_i), the starting column z (the column of ones for a method), E_k, F_k, d_k = dim F_k, the types O and N, the relevant stages: [D], Section 1. Everything holds for the columns and, transposed, for the rows; hats denote the rows. The tableau has the fewest stages.
*Type O*: there is an origin row (a row u with uA = uD = 0); then stage 1 is normalized to a_11 = c_1 = 0 and the stages 2..n are relevant. *Type N*: there is none, and all stages are relevant.
J: integral from 0. V_j: rows on the relevant stages orthogonal to F_j. V_(j+1)A and V_(j+1)D are contained in V_j. V_j(s): those supported on stages <= s.
T_j: polynomials f of degree <= j, with f(0) = 0 in type O. r in V_j acts on T_j by f -> r f(D)z; rA acts as f -> r(Jf), rD as f -> r(tf) (for f in T_(j-1)). K := dim T_k, so K = k in type O and K = k+1 in type N.
X_j(s): rows of V_j(s) that act as 0. ([G9] writes R_j, V_j, K_j(s) for V_j, T_j, X_j(s).)
*Order* of a stage m: the largest j such that m is not a pivot of F_j. V_j(s) has a basis of rows, one ending at each stage <= s of order >= j.
For fixed k: **a-stage**: order k; **b-stage**: order k+1; **c-stage**: order >= k+2. g = d_(k+1)-d_k and h = d_(k+2)-d_(k+1) are the numbers of a- and b-stages.
Z_s in T_k^*: image of V_k(s). W_s in T_(k+1)^*: image of V_(k+1)(s). kappa_s = dim Z_s-dim W_s. U_j(s) in T_j: the polynomials killed by V_j(s).
A stage is *new* if Z grows there. A stage that is not an a-stage is *down* if only W grows (kappa decreases by 1). An a-stage is *old* if Z does not grow.
*Facts from [D]:* **(E)** a row u in V_3 (type N: V_2) with uA and uD multiples of u is 0. **(DR)** if two neighboring rows of a basis of V_k(s) (ordered by last stage) end at stages with equal nodes, the coefficient of the earlier one in (later one)D is 0.

**Theorem 1 [P], with a finite count [X].** *If K >= 15 and k+2 <= p/2, then d_(k+2) >= d_k+5.*

**Theorem 2 [P].** *At an end of type N, p >= 12: d_5 >= 5 and d_k >= 2k-5 for 6 <= k <= p/2.*

**Stage bounds [P]+[X]** (`count.py`, `logs/count.log`; also uses d_k >= 2k-7 in type O from [D] and FINDINGS 50 for DIRK methods):

| p | 33 | 34 | 35 | 36 | 37 | 38 | 39 | 40 | 50 | 60 | 80 | 100 |
|---|---|---|---|---|---|---|---|---|---|---|---|---|
| before | 68 | 70 | 73 | 75 | 78 | 80 | 83 | 85 | 110 | 135 | 195 | 263 |
| **now** | 68 | 71 | 75 | 77 | 80 | 83 | 87 | 89 | 119 | 149 | 209 | 277 |

With one end of type N at least 5q-13 (p = 2q >= 12) or 5q-11 (p = 2q+1 >= 13) stages are needed; with two ends of type N 5q-12 or 5q-9. Count: [D], table in the proof of Theorem 10, with the new dimensions.

## 2. Lemmas for DIRK methods

This follows [S2], which treats explicit methods. I say what changes.

**Lemma 3 (explicit stages) [P].** *Let w in V_(j+2) end at stage m and X_j(m) = 0. Then a_mm = 0 and wDA = wAD+wA^2.*
Proof. tJ-Jt = J^2, so the row w(DA-AD-A^2) of V_j(m) acts as 0 and is 0. Its entry at m is -a_mm^2 w_m. QED
This replaces "rZ = 0" in [G9]: the identity holds where the action is injective, and there it also forces the diagonal entry to be 0.

**Facts [P].**
- (a) V_k(s) = 0 before the first a-stage. (b) The first stage of order >= k+1 is a b-stage. Proof: a row w of the next space with the smallest last stage has w(A-a), w(D-c) ending earlier, so both are 0, and (E).
- (c) If X_k(s-1) = 0 and X_k(s) != 0, then s is an old a-stage or a down stage. Proof: otherwise there is w != 0 in V_(k+1)(s) that acts as 0 on T_(k+1). Then w, wA, wD are in X_k(s), which has dimension 1, and (E) gives w = 0. (The explicit proof uses that wA ends earlier. This is not needed.)
- (d) If X_k(s) = 0, then A is injective on V_(k+1)(s). Proof: wA = 0 implies that w kills JT_k, hence wD acts as 0 on T_k, so wD = 0, and (E).
- (e) kappa_s >= 0 if U_k(s) != 0. V_k maps onto T_k^*, because polynomials in E_k are unique ([D], Lemma 3). So **there are exactly K new stages**.

**Lemma 4 (blocks) [P].** *Let (a,b] be an interval without a-stages and down stages, with Q = Z_b/Z_a and U_k(a) != 0.*
(i) *If it contains no b-stage ("exact"), dim Q <= 2 kappa+1, and dim Q <= 2 kappa if X_k(b) = 0.*
(ii) *If kappa = 0, then dim Q <= 1 if the block is exact or U_k(b) != 0. So dim Q <= 2 always.*
Proof. (i) A and D act on Q; D is diagonalizable there, and DA-AD = A^2. In the explicit case A is nilpotent on Q because it is strictly triangular. Here it is nilpotent by the trace argument of [D], Theorem 9: tr A^(i+2) = tr(A^i(DA-AD)) = 0 for all i >= 0. So A^2 = 0 on Q ([SL], Lemma). The rest of the proof of [S2], Lemma 1, uses only dimensions and orders of vanishing at t = 0, and (d).
(ii) kappa = 0 gives U_k(a) = t^d P_m ([S2], Lemma 2; in type N d = 0 is possible: a root rho != 0 of the common factor would impose two conditions on the quotients, at rho and at 0). If U_k(b) != 0, then Q* = t^dP_m/t^d'P_m' with d'+m' = d+m, t has one nilpotent Jordan block on it and is diagonalizable, so dim Q <= 1. If U_k(b) = 0 and the block is exact, A is nilpotent on Q and [S2] gives dim Q <= 1. In a block with b-stages A need not be nilpotent; but before the last new stage U_k != 0, so dim Q <= 2. QED
*Difference:* [S2] has dim Q <= 1 for every block with kappa = 0.

**Lemma 5 [P].** *If X_k(s) = 0 and there is only one b-stage <= s, then dim V_(k+1)(s) <= 3.* (Explicit methods: 2.)
Proof. Let s_1, s_2, s_3, s_4 be the first rows of V_(k+1)(s); s_1 ends at the b-stage by (b), the others at c-stages, which are explicit (Lemma 3). By (d), after subtracting multiples of earlier rows of V_(k+2) and scaling, s_2A = s_1, s_3A = s_2, s_4A = s_3.
s_2D = xi s_2+th s_1. The identity of Lemma 3 for s_2 gives s_1D = xi s_1+(th-1)s_1A.
s_3D = c s_3+y s_2+x s_1. The identity gives c s_2+y s_1+x s_1A = xi s_2+(th+1)s_1. So c = xi. If x != 0, then s_1A and s_1D are multiples of s_1, against (E). So x = 0, y = th+1, and (DR) (the nodes of s_2, s_3 are xi) gives y = 0, s_3D = xi s_3.
s_4D = c's_4+y's_3+x's_2+x''s_1. The identity gives c' = xi and y' = 1, but (DR) gives y' = 0. Contradiction. QED
*Where the explicit proof goes further:* th = -1, so s_1 ends at a stage with node xi-2a, a its diagonal entry, and s_2(D-xi) = -s_1. For a = 0 the entry at this stage is a contradiction. For a != 0 it is not.

**Windows.** For 0 <= i, i' let T_k^w be the polynomials in T_k of degree <= k-i' that vanish at 0 to i orders more than required. J and t map T_k^w to T_(k+1)^w. So all definitions and (a), (b), (e) and Lemma 4 hold with T_k^w, T_(k+1)^w in place of T_k, T_(k+1), and there are exactly dim T_k^w new stages with respect to the window. In terms of the moments nu_j, 1 <= j <= K, of [D], Section 4 (nu_j(r) = r D^j z/j! in type O, index shifted by one in type N), a window is an interval of indices j.

**Lemma 6 [P].** *Let K >= 15, X_k(s) = 0 and only one a-stage <= s. If dim V_k(s) >= 5, there is a window of dimension >= K-4 on which the row of this a-stage acts as 0.*
Proof. Let r_1 be the row of the a-stage and r_2, ..., r_5 the next ones; they are in V_(k+1). This is the situation of [D], Sections 4.1 to 4.3, but [D], Lemma 8 (the "zero rule"), is not available; instead the sequences nu(r_i) are independent on 1..K. Notation of [D]: r_2A = ka r_2+al r_1, r_2D' = la r_2+th r_1, x = nu(r_2), a = nu(r_1), D' = D (type O), D+A (type N).
- *al = 0:* ka != 0 and x_1 != 0 by independence, and r_3 is impossible ([D], 4.3).
- *al = 1, xi = la-th ka != 0.* (j+1-th)x_(j+1) = xi x_j. If no x_j is 0, r_5 is impossible ([D], 4.3; only Lemma A there is used). Otherwise th = s is an integer, x_j = 0 exactly for j < s, 2 <= s <= K. If s <= K-3, Lemma A of [D] applies to r_3 and r_4 (it needs K-s+2 >= 4 and >= 5), and (DR) gives th = -2 or -1, a contradiction. If s >= K-2, then a_j = 0 for j <= K-4: window 1..K-4.
- *al = 1, xi = 0.* x_j = 0 except x_1 = G and x_s, s = th in 2..K+1. x_s != 0, otherwise r_1, r_2 are dependent; scale x_s = 1. a_j = x_(j+1)-ka x_j = 0 except for j in {1,s-1,s}.
 s <= 4: window s+1..K. s >= K-1: window 2..K-3.
 *5 <= s <= K-2.* Let r_3A = ka'r_3+mu r_2, r_3D' = la'r_3+be r_2+ga r_1, be* = be-ga ka, w = nu(r_3): w_(j+1) = ka'w_j+mu x_j, (j+1)w_(j+1) = la'w_j+be*x_j+ga x_(j+1).
 If (ka',la') != 0: for j outside {1,s-1,s}, w_j != 0 implies ka' != 0, la' = (j+1)ka', w_(j+1) != 0; so this cannot happen for both j and j+1. Hence w_j = 0 for 2 <= j <= s-3 and s+1 <= j <= K-1, then w_(s-2) = ka'w_(s-3) = 0, w_(s-1) = 0, w_s = 0, and the equations for j = s-1, s give ga = mu = be* = 0, against (E).
 So ka' = la' = 0. Then w_s = 0, ga = 0, w_(s+1) = mu, be = (s+1)mu, mu != 0 by (E), and j = 1 gives (s-1)mu G = 0, so G = 0. For s = K-2 this gives the window 1..K-4.
 For s <= K-3 consider r_4, r_4A = ka_4r_4+mu_3r_3, r_4D' = la_4r_4+be_3r_3+be_2r_2+be_1r_1. If (ka_4,la_4) != 0, the same argument gives nu_j(r_4) = 0 for 2 <= j <= K-1, and be_1 = be_2 = mu_3 = be_3 = 0, against (E). If ka_4 = la_4 = 0, then be_1 = be_2 = 0, be_3 = (s+2)mu_3 != 0. r_3 and r_4 end at stages with node 0, and the coefficient of r_3 in r_4D is (s+2)mu_3 or, in type N, (s+1)mu_3. This contradicts (DR). So r_4 is impossible. QED

## 3. Proof of Theorem 1

By [D], Lemma B, g, h >= 2. Suppose g = h = 2. We bound the number of new stages.
**If the first a-stage is old** (also with respect to a window): at most 10. Before the second a-stage kappa = 0: at most one new stage, and only if a b-stage was used ((b), Lemma 4). If the second a-stage is new: without earlier b-stage 1+(1+3+1+3)+1 = 10; with one earlier b-stage 1+1+(3+1+3)+1 = 10. Other cases give less.
**So the alternative in Lemma 6 is impossible for K >= 15:** the window would have dimension >= 11. Therefore, while X_k = 0 and only one a-stage has occurred, dim V_k(s) <= 4.
**General count.** While X_k = 0: with both a-stages and one b-stage used there are at most 2+3 rows (Lemma 5), then the second b-stage, then an exact block of at most 4: 10 rows. If both b-stages come before the second a-stage: at most 4+1+4 = 9. X_k != 0 begins at a down stage or an old a-stage (c). After it kappa = 1: an exact block of at most 3, a down stage, and at most 1: total 14.
If both a-stages have been used and a b-stage is left when X_k != 0 begins: at most 5+(3+1+3)+1 = 13 (corrected: with only one a-stage used, the order new, down, new gives 4+1+1+(3+1+3)+1 = 14). All other arrangements give at most 14 as well: **[X]** `count.py` goes through all of them in two ways (a recursion over states and an enumeration of strings of events); both give 14, and 10 if the first a-stage is old.
So K <= 14. QED

*Second derivation, tests.* `chain6.cpp` tests Lemma 6 exhaustively (all nodes, all diagonal entries, all solutions up to scaling) over F_13 (K = 8, both types) and F_17 (K = 11, type O): every chain with five rows has the window; with four rows 12 and 16 chains have none (control: the statement with 4 instead of 5 fails, as it must, because of the integrals at one node).
`test_rules.py` tests monotonicity, (b), (c), Lemmas 3, 4, 5 on the 50 ends of the stored DIRK methods of orders 14 to 22 listed in its logs [N] and on 2448 openings modulo 17, types O and N [M]: no violation. Blocks of two new stages with kappa = 2 and two rows in Lemma 5 occur; three rows in Lemma 5 and blocks with more than two new stages were not seen, so the tests of the extreme cases are weak and 14 is probably not sharp.

## 4. Type N: proof of Theorem 2

Indices as in [D]: K = k+1, D' = D+A, primed node la' = la+ka (la: node, ka: diagonal entry), and for r_i = ..., the coefficient in r_iD is the one in r_iD' minus the one in r_iA. [D], Lemmas 7, 8, A, B, C, D(i) hold for both types.
**d_5 >= 5.** F_2 != 0 ([D], Lemma 4), so d_2 >= 1, and it is enough that growth by one at k = 2, 3 and 4 (K = 3, 4, 5) is impossible. This is [D], Lemma D(ii), with (DR) for type N. Let s_1..s_5 be the rows there.
 xi != 0: ka(3) = ka(4) = 0 and la'(3) = la'(4) = xi, so the nodes are equal and (DR) gives th(4)-1 = 0. Then for s_5 ([D], 4.3, K = 5, th = 1) ka(5) = 0, la'(5) = xi, and the coefficient of s_4 in s_5D is (th+1)mu-mu = mu != 0, against (DR).
 xi = 0: as in [D], th(4) = 4, ka(3) = ka(4) = 0, la'(3) = la'(4) = 0, and (DR) gives th(4) = 1. Contradiction.
**d_6 >= 7.** If d_5 >= 6, this is [D], Lemma 4(d). Let d_5 = 5 and d_6 = 6. Then d_2 = 1, and by Lemma D(i) (d_2..d_6) = (1,2,3,5,6). This is the case excluded in [D], Lemma E, for type O with k one larger. I repeat it with the changes. s_3, s_4: rows orthogonal to F_4 that end at stages 4, 5; r_1: the row orthogonal to F_5 that ends at stage 6; r_2, r_3, ...: orthogonal to F_6. By Lemma B(ii) al = 1 and (S1) th = 4 or (S2) th = -1. In both cases ka = ka_2 != 0: otherwise the nodes of r_2, r_3 are equal, and (DR) gives th mu = 0.
 *(S2)* Scale xi = 1, U_i = (1/(j+i)!)_j. U_i(A) = U_(i+1), U_i(D') = U_i-iU_(i+1). r_2 = U_1, r_1 = U_2-ka U_1. G = r_1(A-ka_1) = U_3-(ka+ka_1)U_2+ka ka_1U_1 and H = r_1(D'-la'_1) = -2U_3+(1-la'_1+ka)U_2-(1-la'_1)ka U_1 are independent (H = -2G gives ka = 0) and span <s_3,s_4>.
 nu_j(s_3) = Q(j)/(j+3)!, deg Q <= 2, and (9) of [D] is Q(j+1)(j+1-th) = xi_3Q(j)(j+4) for j = 1..4, an identity. So s_3 = U_1, U_2 or U_3, ka(s_3) = 0, la'(s_3) = 1. s_4A = ka's_4+mu s_3 with s_4 in <U_1,U_2,U_3> gives s_4 = 0 for s_3 = U_1, and ka' = 0, s_4 = U_1 or U_2 for s_3 = U_2 or U_3. Then both nodes are 1 and the coefficient of s_3 in s_4D is -i-1 (s_4 = U_i), not 0. This contradicts (DR).
 *(S1)* V_i = (xi^(j-i)/(j-i)!)_j; V_i(A) = V_(i-1), V_i(D') = xi V_i+iV_(i-1). The computation in [D] uses only moments and holds for the primed quantities: s_3 = V_2, s_4 = V_3, ka(s_4) = 0, la'(s_4) = xi, ka_1 = 0, la'_1 = xi, r_1(D'-xi) = 3V_2-4ka V_3. Here r_1A = V_2-ka V_3, so r_1(D-xi) = 2s_3-3ka s_4. The node of stage 5, where s_4 ends, is xi, and s_3 is 0 there. So ka = 0, a contradiction.
**k >= 6:** growth is at least 2 by [D], Lemma B(i). QED

*Test [M]* (`open.cpp`, `logs/open_low.log`): random openings of type N over F_11 and F_13. With dimensions 1,2,3,4 or 1,2,3,5,6 none is completed; with 1,2,3,5,7 many are (control). So 2k-5 cannot be improved at k = 6 by an argument about the first stages alone.
An error on the way: the first version of the program found openings with 1,2,3,5,6. They contained an origin row, so they were not of type N. The program now tests this.

## 5. Why the proof of "d_9 >= 14" does not carry over

**The right degree.** [D] gives d_6, d_7, ... >= 5, 7, 9, 11, 13 in type O; explicit methods have the same numbers at k = 5, 6, ... . Counting parameters of an opening with two stages of each order >= 5 [H], d_9 = 11 leaves 4 free parameters and d_10 = 13 leaves -1, exactly as d_8 = 11 and d_9 = 13 for explicit methods.
- d_9 = 11 occurs [M]: `logs/open_d9.log` has 918 openings over F_17 with stages of orders 2,3,4,5,5,6,6,7,7,8,8,9,9. They pass the test that the polynomials not yet killed can be killed by later stages (test (T) of [G9], with diagonal entries).
- Stored methods [N] (`logs/dims.log`): d_8 = 9 occurs at both ends from order 19 on, and for the two 25-stage tableaux of order 16; the smallest d_9 is 12. The smallest d_10 is 14, but this comes from degrees above p/2; for k <= p/2 it is 15 (corrected).
- d_10 = 13: none found, but only few openings reached stage 14 (`logs/open_d10.log`). This is weak evidence.

**What would follow from d_10 >= 14 at every end of type O** (`count.py`, with Theorem 2 for type N): 36 at order 20, 5q-13 for p = 2q >= 22, 5q-10 for p = 2q+1 >= 21, that is 36, 40, 42, 45, 47 at p = 20..24. The best methods have 39, 43, 47 at orders 20 to 22.

**What carries over.**

**Proposition 7 (the ladder) [P], given [G9], Proposition 4.** *Let b1 < ... < b6 be the first six stages that are not pivots of F_k, and X_(k-2)(b2) = X_(k-1)(b4) = X_k(b6) = 0. Then the orders of b1..b6 are not k, k, k+1, k+1, >= k+2, >= k+2.*
Proof. By Lemma 3 all six stages are explicit, and the identity rZ = 0 of [G9] holds for the rows of b3..b6. The proof of [G9], Proposition 4, uses only these six rows, their entries at b1..b6, (Inj) = (d), (E) of [G9] (two independent rows with rD = xr act proportionally), and that the diagonal entries of A at b1..b6 are 0. QED
For explicit methods X_(k-1)(b3) = X_k(b5) = 0 is enough. Here b1, b2, b4, b6 could otherwise be implicit, and then rZ has the entry a^2 r_m at its last stage.

**Where it fails.** To use Proposition 7 for k = 8 one needs that certain rows act injectively. [G9] and [G9b] get this from a classification of the first nine stages and from three lemmas about columns. For DIRK methods:
1. *(L1), monomials.* With y' = Cy the proof gives Cy' = (a+2)Ay'. For explicit methods y' = 0 follows. Here the first nonzero entry i of y' only satisfies c_i = (a+2)a_ii. One more degree is needed to exclude it (then also c_i = (a+3)a_ii).
2. *(L2), dim Q_2(v) = 6.* The first two steps hold, since Zv = 0 and ZAv = 0 force the stages where v and Av start to be explicit. The third step, at the stage where A^2v starts, has a solution with diagonal entry X/c, c the coefficient of J^2v in the relation and X its node [X] (`special_steps.py`; for a = 0 the same equations are contradictory). Excluding it needs ZA^2v = 0, again one more degree.
3. *Order of the stages.* For explicit methods Piv F_6 = {2..8} and Piv F_7 = {2..10} in most cases. For DIRK methods the orders can be interleaved from the beginning, for example 2,3,4,5,6,5,6,7,7 [M] (`logs/open_low.log`). So the classification has many more cases.
4. *Dimension.* T_7 has one dimension more than T_6, so the planes in [G9], Lemma 3, become spaces U of dimension 3 with dim(U+tU+JU) = 5. They are not classified.

So the tools needed for d_10 >= 14 do not exist yet. I also tried to lower the number 15 in Theorem 1 by using several consecutive degrees at once (a count over all sequences of orders). With Lemma 5 and Proposition 7 as additional rules, sequences with minimal dimensions d_6, ..., d_q remain at least for q = 14 and 15, so at most a few orders could be gained in this way. This was not pursued, the program is not stored, and nothing here depends on it.

## 6. Order 16 with 25 stages

**Proposition 8 [P].** *Let a DIRK tableau have order 16 and 25 stages. Then both ends have type O, and at both ends d_7, d_8 = 7, 9 and d_6 is 5 or 6. Normalize the last stage to an origin column e (a = 0, c = 1). Let P_8 = tQ, deg Q = 7, with <t(1-t)Q t^a> = 0 for a <= 6 (<f>: integral over [0,1]). Then e has the polynomial const*P_8 in E_8, const != 0, and every row on the stages 2..24 that is orthogonal to F_8 kills P_8. The same holds at the other end.*
Proof. It has the fewest stages, since 25 is a lower bound. With an end of type N at least 27 stages are needed (Theorem 2). With two ends of type O, 25 >= dim E_8+dim Fh_7 = 9+d_8+dh_7 >= 9+9+7, so there is equality, and E_8 is the space of all columns orthogonal to Fh_7. The reflected count gives dh_8 = 9 and d_7 = 7. d_6 >= 5 and d_7 >= d_6+1 ([D]) give d_6 = 5 or 6.
A row v of weight omega satisfies ve = omega(1)be ([D], Lemma 3(c)), so Fh_7e = 0 and e is in E_8. Its polynomial P has P(0) = 0 and <t^aP> = be != 0 for a <= 7. So P = tQ and <t(1-t)Qt^a> = 0 for a <= 6, which determines Q up to a factor. e-P(D)z is in F_8, so a row on 2..24 orthogonal to F_8 kills P. QED
(d_6 = 6, d_7 = 7 is growth by one at k = 6, which [D] excludes only for d_6 = 5.)

**This is the first part of the explicit proof ([16b]). The second part, which derives a contradiction from it, has no analog for linear problems:** the stored tableaux `../order16/methods/lin16_s25_2.txt` and `lin16_s25_4.txt` have 25 stages and satisfy all 65535 conditions of linear problems with errors <= 4.4e-58 in 60-digit arithmetic, and they have exactly the structure of Proposition 8, with d_6 = 5: rows orthogonal to F_8 kill P_8 to 1e-106 (control: the analogous polynomial of degree 7 is not killed) [N] (`order16_25.py`, `logs/order16_25.log`).
That exact tableaux exist near these decimals is not proved. If they do, no argument that uses only linear problems can give 26 at order 16. They are not methods for nonlinear problems (`../order16/NOTES.md`).
So a proof of 26 must use order conditions for nonlinear problems, for example componentwise products of columns in E_8, together with Proposition 8. I did not find such an argument.

## 7. For a checker

1. Lemma 6, case al = 1, xi = 0, and the use of windows: is every statement used for "first a-stage old" ((b), (e), Lemma 4) really valid for a window?
2. Lemma 4 (ii) for blocks with b-stages, and the corresponding rules in `count.py` (kap = 0).
3. Lemma 5, the step x = 0.
4. Section 4, (S2): the shift of indices and (DR) in type N.

Not used: [G9], [G9b], [16b], except in Proposition 7 and for comparison. Equal nodes are used only through (DR); node 0 and equal or zero diagonal entries need no separate treatment.

## 8. Programs (laptop, one thread, each run under 1 minute)

    python3 count.py                                              logs/count.log
    clang++ -O2 -std=c++17 chain6.cpp -o chain6;  ./chain6 13 8 0;  ./chain6 13 8 1;  ./chain6 13 8 0 4;  ./chain6 13 8 1 4;  ./chain6 17 11 0       logs/chain6.log
    clang++ -O2 -std=c++17 open.cpp -o open                       (build both outside the repository; usage in the file)
    PRE=7 SUB=3 ./open 17 1 45 2 3 4 5 5 6 6 7 7 8 8 9 9          logs/open_d9.log;   other runs: first lines in logs/open_low.log, logs/open_d10.log
    python3 dims.py 11 FILES (VERB=0: dimensions only)            logs/dims.log
    python3 test_rules.py 10 FILES;  python3 test_rules.py mod DUMPS        logs/test_stored_*.log, logs/test_openings.log
    python3 special_steps.py;  python3 order16_25.py FILES        logs/special_steps.log, logs/order16_25.log

`open.cpp` enumerates all pairs (a_ii, c_i) for each new stage, but takes only one random solution for each pair and random first stages. It is a search, not a proof.
