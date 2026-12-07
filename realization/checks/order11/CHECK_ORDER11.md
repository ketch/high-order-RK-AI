# Independent check of "order p >= 11 needs ceil(3p/2) stages already for the caterpillar conditions"

Date: 2026-12-07. Object: `realization/order11/PROOF.md`, with its notation (datum (A, D, z) of shift m; S_k, E_k, F_k; f_k = dim F_k; eps = type; g = 3+eps; primes for the right datum).
Labels: [P] re-derived here by hand; [X] computed exactly in characteristic 0; [F] finite field (evidence in characteristic 0, not proof); [M] exact tableau or method modulo a 61-bit prime; [N] high-precision numerical.

## Verdict

**Theorem 1 is correct: for every p >= 11, m >= 0 and field of characteristic 0, also without c = A1. In particular Cat(11,16) is empty. I found no gap and no wrong step in Sections 1-4, and the statements of Section 5 are correct.**
The fixes in Section 4 below are expository; none changes the argument. Fixes 1 and 2 should be made before publication, because the text uses a statement slightly outside the range in which it states it.

I assumed a mistake and looked for it in the places named in the task. The proof uses no computation; my computations are tests. This is not a formal verification.
A second, shorter proof of Theorem 2 exists in `writeup/proof/short_proofs.tex` (Lemma "Six stages" and the lemma for h != 0). I checked it too (Section 3 below), so the new ingredient now has two proofs.

## 1. Step table

| Step | Status | How checked |
|---|---|---|
| 1. Eigenbasis of an invariant subspace and of a quotient | correct | [P]; [M] `realizations.py` builds these bases, asserts distinct first indices, strict triangularity, all word conditions |
| 1. (M1) and (M2) together; n <= last nonzero index of b | correct: each follows from minimality of the same n | [P]; [M] 108 padded tableaux (8 redundant stages added; the reduction removed exactly 8) |
| 2. J_m, S_k, dim E_k = k+1+f_k, type, F_1 | correct | [P] |
| 2. (E); "type 1 implies e_1^T exceptional"; words of positive length span {v_1 = 0} | correct | [P]; [M],[N] |
| 2. Pairing (1) | correct: boundary terms vanish because m+i+1 >= 1 and JP(0) = 0; the factor 1/m! is common to both sides | [P]; [X] `ladder.py`, symbolic m; [M],[N] on full bases of S'_k x S_l |
| 2. Gram argument, (2), including 2k = p | correct; stated for the left datum only, used for both (fix 1) | [P]; [M],[N] |
| 2. Lemma 1 | correct (j >= 1 is what puts (m+2)ADz - D^2z in U) | [P]; [M],[N] |
| 3. Lemma 2, type 0 (r = 1 and r >= 2) and type 1 | correct | [P]; [F] asserted at every prefix |
| 3. rows u_j, eps <= j <= g+1: unique, last entry nonzero | correct; j = 0 is outside Lemma 2 but trivial (fix 2) | [P] |
| 3. (a), (b), (c), (3)-(5) and index ranges | correct; (3), (4) hold exactly for eps <= k <= j-1, and every use is inside | [P]; [X] |
| 3. Step 1, i = eps..g-1 | correct at both ends: y_l has l <= g, the two differences have degree i+1, i+2 <= g+1 | [P] |
| 3. Steps 2 and 3 | correct | [P]; [X] `ladder.py`, all zero patterns, symbolic m, both types |
| Corollary 3 | correct | [P]; [M],[N] |
| 4. p = 2q+1, both cases; "u is not in E_q" | correct: the rows bC^a, a <= q, use length q+q = p-1 | [P]; [M],[N] |
| 4. p = 2q, both cases | correct: {P : (0,P) in S_q} has dimension <= 1 because the q conditions a <= q-1 are independent on P_q | [P]; [M],[N] |
| 5. p = 9, 10 | correct | [P] Section 2 below; [M],[N] |
| 5. s >= ceil(3p/2) for all p >= 10 (c = A1, m = 0) | correct, given `cat10_theory/NOTES.md` | [P] |

## 2. Points I checked hardest [P]

- **Coordinate 1 in type 1.** uA may have an entry tau at coordinate 1. It is applied only to D^k z with k >= 1 and to words of positive length, which vanish there. u(D-d) has no entry at coordinate 1 because D is diagonal and u_1 = 0. So (3) starts at k = 1 = eps, as stated.
- **Type 0 and type 1 are one algebraic system.** Only m+k occurs in (3)-(5). With M = m+eps and moments numbered from 0, both types give the same equations. They differ only in the last line of Step 3.
- **Step 2, x = 0.** th = m+eps+2 is not 0 in characteristic 0; this is where be_g = 0 gives the contradiction. al_{g-1} is defined, since g-1 = eps+2 >= eps+1.
- **Statement (a) is needed once** (Step 3, al* = 0), and there the span argument runs over words of length eps..g+1 on g+2-eps coordinates: enough, as the spans start with dimension 1.
- **An exceptional row is a property of the whole datum.** Rows on a prefix are multiplied by the full A and D, and uA = 0 = uD there is the global statement. So excluding exceptional rows of the datum excludes them on prefixes.
- **Length budgets.** p = 2q+1: F'_q with E_q, 2q = p-1. p = 2q: F'_{q-1} with E_q, 2q-1 = p-1. Corollary 3 is used at q-1 >= 5 for p = 2q, which is why p = 10 is not covered.
- **p = 10.** Left type 1: dim E_5 >= 11, f'_4 >= 4-eps'. Left type 0, right type 1: dim E'_5 >= 11 (separation at 2k = p for the right datum, by e_n), f_4 >= 4. Both type 0: dim E_5 >= 11 (either lambda exists and f_5 >= 5, or f_5 >= 6 and at most one dimension is lost), f'_4 >= 4. So 15 unless both types are 1, then 14.
- **p = 9.** One of lambda, u missing: 5+5+3 = 13. Both present: 5+(4-eps)+(4-eps')+1 = 14-eps-eps'. So 13 unless both types are 1, then 12.
- **Combined claim.** For p = 10 one uses only that no 14-stage tableau with c = A1 exists (shorter ones are padded with unused stages). The types of a minimal realization do not enter.

## 3. Computations

**Arithmetic of Steps 2 and 3 [X]** (`ladder.py`). Rows u_{g-2}, ..., u_{g+1} with all their moments, relations (3), (4), condition (c) written as be_j = (x_{j-1}-x_j)t_j, each al_j in {0,1} after scaling, symbolic M. Groebner bases over Q, for every choice of nonvanishing moments allowed by Step 1 and (a):
the only consistent case has al* = be* = 0, x* = 0, x_g = x_{g-1}, u* = (s_0,0,0,0,0), which is the configuration that the last line of Step 3 excludes. Controls: dropping (c) at u_g or at u* makes the system consistent.

**Search for data violating Theorem 2 [F]** (`closure.cpp`, `run_closure.sh`; own method). A coordinate is stored as its vector of values on words. For each node the admissible new coordinates form a linear space, so prefixes are enumerated by linear algebra instead of by trying all entries. This reaches larger fields than the author's test.

| Type, degree | Fields | Rank found | Rank needed |
|---|---|---|---|
| **type 0, k = 4**, exhaustive | F_7 (m = 0,1), F_11 (m = 0,1,2,3,5), F_13 (m = 0,1,2,3,7), F_17 (m = 0,1), F_19 (m = 0); up to 347958 prefixes | 5 or 6 | 9 |
| type 0, k = 4, random, 5000 each, m = 0, 1 | F_49, F_121, F_169, F_251 | 5 or 6 | 9 |
| **type 1, k = 5**, exhaustive | F_7 (m = 0), F_11 (m = 0-3), F_13 (m = 0,1,2,3,6), F_17 (m = 0,1), F_19 (m = 0); up to 161622 prefixes | 5 or 7 | 10 |
| type 1, k = 5, random, 1000-2000 each | F_49 (m = 0), F_121, F_169, F_251 (m = 0, 1) | 5 or 7 | 10 |
| control: one degree lower (type 0, k = 3; type 1, k = 4), F_11, m = 0,1,2 | exhaustive | 7; 8 reached | 7; 8 |
| control: **type 0 with an exceptional row**, k = 4, F_11, F_13, F_101, m = 0, 2 | random | 9 reached | 9 |
| control: D triangular instead of diagonal, type 0, k = 4 | random | 9 always | 9 |

"Exhaustive" means all prefixes and all further nodes in that field, up to change of basis. The ranks agree with the author's over F_7. Two conclusions: the hypothesis "no exceptional row" in type 0 cannot be dropped (dimensions 1,2,3,4 occur with separation through 4), and diagonality of D is essential.
The same search at degree 5 for type 0 with an exceptional row (dimensions 1,...,5) found no separated datum in 6000 random prefixes over F_11 and F_13; so f_5 >= 5 in Corollary 3 may not be sharp in that case. This is not needed. A third run, over F_101, hit its time limit and gives no information.

**Tableaux with c != A1 [M]** (`realizations.py levels`). Levels 1..p, where level i has at least i nodes and integrates the interpolant on level i-1, and level 1 has A = 0. This satisfies all 2^p - 1 word conditions for any nodes. Choosing the nodes of the first and last level gives every combination of:
left type 1 / left type 0 with lambda / left type 0 without lambda, and right type 0 with u / without u, with weights (1-t)^m, m = 0..3. Orders 5-12, three seeds (138 tableaux), 108 of them with 8 redundant stages added, which the construction of Section 1 removed again. All statements of Sections 1, 2, 4, 5 and Theorem 2 are asserted.
Examples at p = 11: left dimensions 1,2,5,9,14 (with lambda) and 1,3,6,10,15 (without). These tableaux are far from the bound (about p^2/2 stages), so they test the statements, not their sharpness. Right type 1 occurs only in the methods below.

**Methods [M],[N]** (`realizations.py methods`, `reflect`). Cat(5,6), (6,7), (7,9) points, Stepanov (10,15), the exact (11,18) method, Zhang (11,17) and (10,16), two (9,13) methods, (11,20), (11,21); rows b, bA, bA^2 (and bA^3); reflections. All assertions pass and the dimensions agree with the author's table.
One method has bA != b(I-C) with m = 0: Cat(5,6) point 3. Its reflection is a six-stage realization with left type 0 and no lambda, f = 1,2, at equality in the count.

**The shorter proof of Theorem 2, for all m [P].** With the rows u_{g-1}, u_g only: if f_j = j-eps for j <= g, then d_g = d_{g+1} = d != 0 and u_g D^k z is proportional to d^k. If v on coordinates eps+1..g+2 kills F_{g+1}, then vA = kappa u_g, v(D-d') = rho u_g (d' = d_{g+2}), and for consecutive k
(m+k+1) kappa d - (m+k) kappa d' = rho d, so kappa(d-d') = 0; if kappa != 0, then d' = d, rho = kappa, against coordinate g+1 of v(D-d') = rho u_g. So kappa = rho = 0 and v = 0 as in Lemma 2. If f_g > g-eps, Lemma 1 gives f_{g+1} >= 5 directly. This replaces Step 3 and uses Steps 1 and 2 one row lower (separation through g-1, apart from Lemma 1). I recommend it for the paper.

## 4. Corrections, with replacement text

1. **Section 2, (2).** It is stated for the left datum at 2k = p, but Section 5 uses it for the right one. Replace the statement by:
 "**Separation.** Both data are separated through k if 2k <= p-1. A datum that has an exceptional row is also separated through k when 2k = p. (2)"
 and the last sentence of the proof by: "The right datum is the same with the columns C^a eta in place of the rows b C^a; if it has an exceptional row and 2k = p, then (E) gives f = xQ, and the Gram argument is used for the weight (1-t)^{m+1}."
2. **Section 3, rows u_j.** Lemma 2 is stated for r >= 1, but j = 0 occurs in type 0. After "**its entry at j+1 is not 0**" add: "(For j = eps, F_eps = 0 and u_eps is a multiple of e_{eps+1}^T.)"
3. **"Where diagonal C is used".** The list is incomplete. Replace by: "the eigenbases in Section 1, the operator D^+ (Lemma 1, Step 1), (c) in Steps 2 and 3, and, in type 1, the fact that u(D-d) has no entry at coordinate 1 (Lemma 2 and (b))."
 (With D only triangular, Lemma 2 itself fails in type 1: the assertion in `closure.cpp` stops there.)
4. **Section 1.** "Let n be minimal for given p, m" -> "Let n be minimal for the given K, p, m, over all realizations (eta arbitrary)".
5. **Section 1, proof.** After "is diagonalizable on W" insert: ", so W ∩ Fl_{r+1} has a C-invariant complement in W ∩ Fl_r, of dimension at most 1".
6. **Introduction, Idea.** "with one degree less if the first relation (m+1)bA = b(I-C) fails" -> "with one degree less if the first relation (m+1)bA = b(I-C) fails and no column u != 0 satisfies Au = 0, Cu = u (if such a u exists, it supplies the missing dimension)".
7. **Section 4, remark for c = A1.** "For a tableau with c = A1 at p = 11" -> "For a minimal realization of a tableau with c = A1 at p = 11 (n coordinates, so s >= n)", and then n and e_n for s and e_s. In the tableau itself, u exists in general only modulo the columns killed by all rows bw.
8. **Corollary 3.** Add: "(It is used with q-1 in place of q when p = 2q.)"
9. **Section 5.** Add: "The types are those of the minimal realization; right type 1 can occur there although bA != b(I-C) in the tableau."
10. **Status line.** Can now cite this check.

## 5. Where a reader would stumble

- The right datum: b^T with letters A^T, I-C means that the letter next to b acts first. One example (bA has polynomial x/(m+1), x = 1-t) would help.
- "Type 0" is the general case and "type 1" the special one with the relation; names such as "(m+1)Az = Dz holds / fails" are easier to remember.
- The exceptional row lambda and the column u play the roles of e_1^T and e_s. Say so when they are defined, not only at the end of Section 4.
- Theorem 2 treats both types at once with ranges starting at eps. A reader will check one type and distrust the other. State that (3)-(5) depend only on m+k, so that type 1 is type 0 with m replaced by m+1 and one coordinate ignored, except at the end of Step 3.
- Apart from Lemma 1, Step 1 is the only place where separation is used in Theorem 2; say so.

## 6. Why existing methods are not excluded

The count equals the number of stages in the cases closest to the bound:
(9,13): 5 + 3 + 4 + 1 = 13. (10,15): 11 + 4 or (Stepanov) 12 + 3 = 15. (11,17), Zhang: dim E_5 = 11, dim F'_5 = 5, and u = e_17: 11 + 5 + 1 = 17. At p = 9 the degree-5 surplus is not available (q = 4), so the count stops at 12 when both types are 1.
All 38 stored tableaux of order 11 in `search/solutions/` have 17 to 23 stages; none of higher order is stored. Dimensions were computed for four of them (the exact or high-precision ones); for the others only s >= 17 was compared.

## 7. A possible extension (not claimed by the author, not fully checked)

At p = 10, m = 0, without c = A1: a minimal realization with n = 14 has both types 1, and then f_4 = f'_4 = 3, f_5 = f'_5 = 5 by the count on both sides. Sections 3-6 of `cat10_theory/NOTES.md` are written for data (eta arbitrary). So 15 stages should be needed at order 10 for m = 0 without c = A1 too. I read those sections only with this question in mind; they should be reread before it is stated.

## 8. Commands (from this directory)

`python3 ladder.py` (35 s). `python3 realizations.py levels 1 11`, `levels 2 12 pad`, `levels 3 12`, `methods`, `reflect` (each under a minute).
`c++ -O2 -std=c++17 -o closure closure.cpp; bash run_closure.sh ./closure controls` (laptop, under two minutes), `type0`, `type1` (one workstation core each). `./closure 11 1 0 0 5 1 3000 1 1` and `./closure 13 1 0 0 5 1 3000 2 1`: degree 5 with an exceptional row. Logs: `logs/`.
File loaders and the exact reductions of Stepanov's and the (11,18) method come from `../lib.py`; everything else is separate code.
