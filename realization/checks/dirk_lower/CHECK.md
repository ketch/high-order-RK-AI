# Check of `../../dirk/lower/NOTES.md` (lower bounds for diagonally implicit methods)

2026-12-08, independent checker (one agent). Not peer reviewed, not formalized.
Labels: [P] proof read line by line and rederived by hand; [C] computed exactly; [N] numerical; [Q] quoted, not checked.

## Verdict

| statement | verdict |
|---|---|
| Theorem 6, Corollary 6' (quadratic bound, no or few zero diagonal entries) | **correct** [P] |
| Theorem 9 (p^{3/2} for every DIRK method) | **correct** [P], given Theorem 1 of `../../superlinear/PROOF.md`; I reread its Steps 1 to 6 for this purpose |
| Theorem 10 (low orders) | **correct** [P] |
| **Theorem 11 (5q-15 for p = 2q >= 12, 5q-12 for p = 2q+1 >= 13)** | **correct** [P]; all exclusions in Section 4 also confirmed by Groebner bases over Q [C] |

I found no error and no gap that needs repair. Remarks on presentation and shortening are at the end.

The most critical test is passed. Zhang's methods attain the bound at orders 12 and 13, so they must satisfy every inequality in the proof with equality, and they do:

| method | types | dim F_0, F_1, ... (columns) | rows | count | stages |
|---|---|---|---|---|---|
| order 12 [C], modulo 4 primes near 10^9 | O, O | 0,0,0,1,2,3,**5**,7,9,11 | the same | 15 | 15 |
| order 13 [N], about 40 digits | O, O | 0,0,0,1,2,3,**5**,8,10,12,14,15,16 | the same | 18 | 18 |

This answers the point "not tested" in Section 5 of the notes. It also shows that d_3, ..., d_6 >= 1,2,3,5 in type O cannot be improved, at either end. (For p = 12 and 13, degrees k >= 7 are outside the range of Lemma E.)

## Step by step

| step | result |
|---|---|
| Set-up, F_k without A eta = C eta | [P] Reducing at the rightmost A gives F_k = F_{k-1} + AF_{k-1} + CF_{k-1} + <kAC^{k-1}eta - C^k eta>. The transposed and reversed tableau satisfies the same conditions. |
| Lemma 1 | [P] Basis vectors with distinct first positions i keep the diagonal entries a_ii, each at most once. For rows use last positions. Order conditions are preserved. |
| Lemma 2 | [P] The change of basis is lower triangular and commutes with D; row l becomes 0, so stage l can be moved to the front. The origin row is unique up to a factor. The two ends need not be normalized at the same time, since dimensions and types do not depend on the basis. |
| Lemma 3 | [P] (a), (b): moment matrices of the weights 1 and t are nonsingular over Q. (c): P = tQ, deg Q <= q-1, and <t^a(1-t)tQ> = 0 for a <= q-1 gives Q = 0. An O type at both ends is needed, as stated. |
| Lemma 4 | [P] All parts, for both types; (b) uses no condition on p. |
| Lemma 5, Theorem 6, Corollary 6' | [P] Including the remark on h != 0 and the closed forms. |
| Theorem 9 | [P] tr A^{i+2} = 0 gives nilpotency. Steps 1 to 6 do not use the diagonal of A. In Step 4 only the order of vanishing at t = 0 is used, so c_1 = 0 is not needed. The constant 1/(3 sqrt 2) is right. |
| Table in Theorem 10 | [P] All six entries and the small cases q = 1, 2; recomputed in `bounds_check.py` [C]. |
| Lemma 7 | [P] W is invariant because its rows are orthogonal to F_{k+1}; Lemma 4(b) applies since k >= 3 (O), k >= 2 (N). |
| Rows r_1..r_5 | [P] Needed: 2*4 <= p-1 and 4+(k+1) <= p-1, that is p >= 9, k <= p-6. In type O one combination of the five rows can be lost. |
| (DR), moments, type N | [P] nu'_j = nu_{j-1}, D' = D+A gives (2) for 1 <= j <= k+1. The correction of the coefficient in (DR) by that of A is right. |
| Lemma 8 | [P] All four columns are in F_{k+1} and vanish on the first d_k+1 relevant stages; l = 0 is allowed in type N. |
| 4.1 | [P] Both cases; s <= 4 because a_1 = ... = a_{s-2} = 0. |
| Lemma A | [P] Formula for N, degree M+2 in (6), the points T = 0, ..., -M, the descent in M, and the case ka = 0. [C] for M = 1, 2, 3 (the only ones used) in `lemma_A.py`. |
| r_3 with al = 0; r_3, r_4, r_5 with xi != 0 | [P], [C]. Numbers of values of j: K-1, or K-2 if th = 4; needed 4, 5, 6. If th = 1, the first moment of r_3 is 0; this is covered by the case with zeros. |
| xi = 0 | [P], [C]. Only s = 4 at K = 6 is left, and nothing for K >= 7. |
| Lemma B | [P], [C]. The families S1, S2 at K = 6 are exactly the solutions over Q. |
| Lemma C | [P] Including the two extra points T = 0, -1 of (7) and the restriction for K = 4. |
| Lemma D | [P], [C]. |
| Lemma E | [P], [C]. The case (1,2,3,5,6) was rederived for S1 and S2. The rule for D between s_4 and r_1 is really needed only for S1 with xi = 0; without it there is a solution (control run). |
| Theorem 11 | [P], [C]. All combinations of types, q = 6 separately. Lemma B is needed for k <= q-1 <= p-6. |

## Tests

Own code; nothing is taken from `chains.cpp`, `test_tableaux.py` or `bounds.py`.

1. **Exclusions over Q** [C]: `groebner.py`, `meet.py`, Singular 4.4.1, 55 runs with 6105 polynomial systems, each run at most 2 s. Used are only the equations (1), (2), "D is diagonal" (as an equation with an unknown entry), Lemma 4(b) and Lemma 8.
 The unknowns are diagonal entries, nodes, coefficients and moments. In type N the original D is used, not D+A. The two-row recursion (3) is used to organize the cases, and runs with four or five rows use the result of the run with one row less.
 - Growth by one at k = 7 (O), k = 6 (N): no solutions with five rows. Larger k follow, because the equations for the first moments are a subset.
 - k = 6 (O), k = 5 (N): exactly S1 and S2 reach r_4.
 - Lemma D(i), both types, and D(ii): no solutions. Dimensions 1,2,3,5,6: no solutions.
 - An emptiness result holds over every field of characteristic 0. It is not a formal proof: it relies on Singular.

 Commands: `python3 groebner.py in && python3 meet.py in`; then `SINGULAR=<path> ./run_groebner.sh in/*.sing` (workstation, cores 56-59); then `python3 check_logs.py log`. Logs without the library messages: `singular_logs/`, summary `check_logs.log`.
2. **Lemma A** [C]: `python3 lemma_A.py` (2 s, sympy).
3. **Zhang, order 12, 15 stages** [C]: `python3 -I zhang12.py DIR`. His formulas are evaluated modulo primes at which the defining equations (degrees 36, 3, 2) have roots: 4 primes, 24 reductions, all with the same result. The conditions through order 12 (and failure at 13), types, and dimensions are computed with `lib.py`.
 Dimensions modulo P are at most those in characteristic 0. Since the count already gives 15, d_6 = 5 and dh_5 = 3 (and the reflected values) hold in characteristic 0 too, if the method is right there.
4. **Zhang, order 13, 18 stages** [N]: `python3 zhang13.py DIR`. The coefficients come from his script `replay.py` (ball arithmetic); conditions, ranks and types from own code. Smallest accepted pivot 4e-11, largest rejected entry 1e-39, residuals of the conditions below 1e-42.
 The files for tests 3 and 4 were downloaded from `dzhang314/RKResearch`, branch main, on 2026-12-08 (head d78e242d); the paths are in the scripts. The files are not copied here, except one reduction modulo a prime (`zhang12_modP.json`).
5. **Extrapolated methods** [C]: `python3 test_extrap.py 14` (modulo 2^31-1): midpoint, trapezoidal, implicit and explicit Euler, orders 3 to 14, reduced to minimal tableaux. Types NN and ON occur. Lemmas 3, 4, B(i), D, E, the dimension form of Lemma 5, Theorem 9 and the counts hold in all cases.
6. **Joined methods** from `../../dirk/upper` [C]: `python3 test_joined.py 20`, orders 4 to 20, all of type OO; the same assertions hold. At p = 20 the dimensions are 0,0,0,1,2,4,6,8,11,14,20.
7. **Known methods** [C] with quoted numbers: `python3 bounds_check.py`. No bound exceeds the numbers of stages in `LEADS.md`; equality at p = 12, 13. At p = 10 the bound is 11, which agrees with the real minimum stated by Zhang [Q]. Theorem 9 first improves the bound at p = 62, as stated.

Not tested: a DIRK method of order >= 14 near the bound (20 stages at p = 14). So d_7 >= 7 has been tested only on methods with more stages than the best known ones. It rests on the hand proof and on test 1.

## Remarks

1. **The index shift in type N is not needed.** Keep D and let the moments start at j = 0. Then (3), and the results r_3D = xi r_3 + (th+1)r_2, r_4D = xi r_4 + (th+2)r_3 and th = -2 are the same in both types. Only the first index (1 or 0) and S1 (th = 4 or 3) differ. This removes D' and the second version of (DR). [C] for the values of k used.
2. **K = 6 and K = 7 are enough.** For K > 7 use only the first seven moments. Then Lemma B(i) is a finite statement.
3. **Weaker and shorter versions** (`bounds_check.py`):

 | p | 12 | 13 | 14 | 15 | 16 | 17 | 18 | 19 | 20 |
 |---|---|---|---|---|---|---|---|---|---|
 | Lemma B(i) only (no Lemmas C, D, E) | 14 | 16 | 17 | 19 | 21 | 24 | 26 | 29 | 31 |
 | Lemmas B, C, D, without the case 1,2,3,5,6 | 15 | 18 | 19 | 21 | 23 | 26 | 28 | 31 | 33 |
 | Theorem 11 | 15 | 18 | 20 | 23 | 25 | 28 | 30 | 33 | 35 |
 | Zhang, lower [Q] | 15 | 18 | 19 | 21 | 22 | 24 | 25 | 27 | 29 |

 All have the leading term 5p/2. The first version omits 4.4 and 4.5, gives 5q-19 (p = 2q >= 16) and 5q-16 (p = 2q+1 >= 15), and improves Zhang's table only from p = 18 on.
 The second omits only the long last step of Lemma E, gives 5q-17 (p = 2q >= 16) and 5q-14 (p = 2q+1 >= 15), and improves the table from p = 16 on. The improvements at p = 14 and 15 need the last step.
4. The last step of Lemma E could be given as a computation over Q (`meet.py`), with the hand proof in an appendix.
5. Small additions for the reader: in 4.3, say that r_3 has a zero first moment if th = 1, so that the case with zeros applies to r_4; in Lemma E (S1), mu = 0 contradicts (E) directly.
