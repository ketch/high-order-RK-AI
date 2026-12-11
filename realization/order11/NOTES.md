# Notes on Cat(11,16)

Date: 2026-12-07. **Answer: Cat(11,16) is empty over every field of characteristic 0.** The proof is in `PROOF.md` (by hand, complete; not yet checked by anyone else when this was written; corrected 2026-12-11: checked in `../checks/order11/CHECK_ORDER11.md`, FINDINGS 42); it gives s >= ceil(3p/2) for all p >= 11.
With Zhang's 17-stage method of order 11 (`search/solutions/s17_p11_zhang_rkresearch.txt`) the real minimum is 17 for both problem classes: no gap at order 11.
(The 1024 caterpillar conditions of that method were checked here with residuals below 1e-21, the tolerance of the test; the file has about 35 digits [N]; that it is an exact method of order 11 is quoted from Zhang's repository.)
Labels: [P] proved, [F] exhaustive over a finite field, [X'] exact method reduced modulo a 61-bit prime, [N] numerical, [Q] quoted.

## The supervisor's leads

1. *Two cases at equality in the count.* Correct, with one addition: in case N, c_16 != 1, since otherwise e_16 is killed by V_4 and is not in E_5. Neither case occurs.
2. *Case D.* dim F'_5 >= 5 is right, and it already gives a contradiction: F'_5 kills E_5 (dimension 11) **and e_16**, and e_16 is not in E_5, so s >= 11+1+5 = 17. Equivalently, T_5 would be the annihilator of F_5 and contain e_1^T, whose weight is the reproducing kernel
 of P_5 at t = 0; its value at t = 1 is 1-3+5-7+9-11 = -6, but stage 16 of e_1^T is 0. No information on F_4 or F_6 is needed.
3. *Cuts.* Not needed. (A row of T_5 on stages 1..6 is in general just e_1^T, so that cut gives nothing.)
4. *Case N.* The rows still form a datum, with the first relation bA = b(I-C) missing. Its defect dimensions are at least 1,2,3,5 (degrees 1-4), one degree earlier than 0,1,2,3,5. This is Theorem 2 of `PROOF.md` in type 0. It gives dim F'_5 >= 6 and s >= 17.
5. *Construction of a point.* Not attempted, since the set is empty.

## Tests on methods (`test_methods.py`; logs `test_exact.log`, `test_cat.log`, `test_hp.log`)

Both data are built from the definitions for b and for the rows b A^m (exact for (1-t)^m/m! through order p-m). The script asserts pairing, separation, growth, Theorem 2, Corollary 3 in the form used, and the count. All assertions pass. Selected lines:

| Output row | Right type | dim F_1.. | dim F'_1.. | Count | s |
|---|---|---|---|---|---|
| Zhang (11,17) [N] | 1 | 0,1,2,3,5 | 0,1,2,3,5 | 17 | 17 |
| (11,18) [X'] | 1 | 0,1,2,4,6 | 0,1,2,3,5 | 18 | 18 |
| Stepanov (10,15) [X'] | 1 | 0,1,2,4,6 | 0,1,2,3,5 | 15 | 15 |
| Stepanov, row bA (p = 9, m = 1) [X'] | 0 | 0,1,2,4 | 1,2,3,5 | 14 | 14 |
| (9,13) `typeA_fixed` [N] | 1 | 0,1,2,3 | 0,1,2,4 | 13 | 13 |
| Cat(7,9) points [N] | 1 | 0,1,2 | 0,1,2 | 9 | 9 |
| Cat(5,6), point 3 [N] | 0 | 0,1 | 1,2 | 6 | 6 |

So both statements of Theorem 2 are sharp (0,1,2,3,5 and 1,2,3,5 occur), and the count excludes none of these methods. No stored row with m = 0, p >= 9 and right type 0 was found among those tested; type 0 at p >= 9 was tested on rows with m >= 1 only.
All methods have c = A1, so the left datum always has type 1 here; the part of Theorem 1 without c = A1 was not tested on methods.

## Exhaustive test of Theorem 2 [F] (`surplus_closure.cpp`, log `surplus_closure.log`)

This does not use the ladder of rows u_j. If the dimensions are minimal, S_k is determined by the first k coordinates, and every later coordinate is a functional on S_k satisfying linear conditions. Adding all admissible ones gives the largest possible rank; separation needs rank 2k+1-eps.

| Field, type eps, shift m, degree k | Prefixes | Largest rank | Needed |
|---|---|---|---|
| controls: F_5, F_7, eps 0, k = 3 (m = 0; F_7 also m = 1) | 996; 4650; 4650 | 7 | 7 |
| controls: F_5, F_7, eps 1, k = 4 (m = 0; F_7 also m = 1, 2) | see log | 8 | 8 |
| F_5, m = 0; F_7, m = 0, 1, 2; eps 0, k = 4 | 2640; 14532, 14892, 14892 | 6 | 9 |
| F_7, m = 0, 1; eps 1, k = 5 | 14616 each | 7 | 10 |

Nodes outside the prime field are not covered. Evidence, not proof. Lemma 2 of `PROOF.md` is asserted at every prefix. Runs over F_11 were started and stopped after a few minutes (they would take hours); they give no information.

## Superseded versions

- My first proof for case N showed dim F'_5 >= 6 by following u_0,...,u_4, and excluded case N at (9,12) with a version of Zhang's lemma on represented abscissae. Step 3 of `PROOF.md`, suggested by Lemma B of `order9/SHARED.md`, makes the abscissae unnecessary.
- Counting with V_4 (dimension >= 4 or 5) instead of F'_5 is what loses the stage in the three-halves note.

## Commands

From this directory: `python3 test_methods.py exact`, `cat`, `hp` (about a minute each or less).
`c++ -O2 -std=c++17 -o sc surplus_closure.cpp; ./sc P eps m k` (k = 3: seconds; F_7 with k = 4, 5: a few minutes on one workstation core).
