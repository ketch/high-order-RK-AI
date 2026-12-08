# Check of `../../growth11/NOTES.md` from its statements: growth 2, 3 is impossible for k >= 13

Date: 2026-12-08. One AI agent that did not write the notes. Not peer reviewed, not formalized.

## Verdict

- **Theorem 1 is correct**, given the quoted results of [G9], [G10], [S2]. No counterexample to any lemma was found.
- **Lemmas 1, 2, 3: proved again by hand before the proofs in the notes were read** (Section 2). The proofs in the notes are also correct. My proof of Lemma 2 is shorter and needs no functionals. I had read the statements and the hints in Section 10 of the notes (among them "dim K1 <= 2+e0"), and [CK], before.
- **Section 5 (eleven rows and a plane): correct, with one wrong side remark and three omitted steps.** All four are small and are closed in Section 3. The conclusion is confirmed by a separate search that is exhaustive modulo 17, 19 and 23 over all planes and all spaces W, for nodes in the prime field. I did not find my own hand proof of Section 5 before reading the one in the notes; I ran the search first and then checked the proof line by line.
- **The two kinds of error found in growth10 do not occur here** (Section 3, end).
- **The table of stage bounds is correct** for all orders 18 to 100.

Labels: [P] proved by hand here; [X] exact; [M] modulo a prime; [N] numerical (not used here); [Q] quoted, not proved again.
[S2] = `../../superlinear/step_two/NOTES.md`; [G9] = `../../growth9/NOTES.md`; [G10] = `../../growth10/NOTES.md`; [CK] = `../growth10/CHECK.md`.

Notation as in the notes. d_k = dim F_k. R_j(s): rows on the stages <= s orthogonal to F_j. At a state s with X(s) = 0 (no nonzero row of R_k(s) acts as 0): Z = R_k(s), W = R_(k+1)(s), W2 = R_(k+2)(s).
alpha, beta, rho: stages of order exactly k, exactly k+1, at least k+2. la(r): last stage of r. r(i): entry of r at stage i. U = U_k(s): polynomials in V_k = <t,...,t^k> killed by Z. J: integral from 0. Q_1(U) = U+tU+JU.
(N): if rC = cr+r' with r' ending earlier, then r' is 0 at all stages with node c. (Q6): fCA = fAC+fA^2 for f in W2.

## 1. Statement by statement

| statement | verdict | how |
|---|---|---|
| (N), (Run) | correct | [P] |
| Lemma 1 (one alpha: at most 3 rows, k >= 6) | correct | [P] own proof, 2.1; proof in the notes checked; [M] exhaustive, 4.1 |
| (T1), (T2) | correct, also for the planes of 5.3 | [P]; [M] agrees (4.3) |
| Lemma 2 (e0 = 1: at most 6 rows) | correct | [P] own proof, 2.2; proof in the notes read; [M] exhaustive, 4.2 |
| Lemma 3 (two alpha, three beta: at most 11) | correct | [P] own proof, 2.3, with nearly the same argument as the notes; [M] samples, 4.2. 11 is reached in the abstract model |
| Section 4, list of cases | complete | [P] derived again from the lemmas: k <= 13, and k = 13 only with 11 rows, a down stage and a plane |
| 5.1 (one chain; U is not <p,Jp>; formula for G_iC) | correct | [P] |
| 5.2 and Lemma 4 | correct; one side remark wrong, two steps omitted | [P], Section 3; [M] 4.3 |
| 5.3, D = k-1 | correct | [P]; [M] 4.3 |
| 5.3, D = k-2 | correct; an index range is exceeded when N = 8 | [P], Section 3; [M] 4.3 |
| Section 6, eight rows | confirmed for k = 10 only | [M] 4.3 |
| Section 7, table | confirmed | [X] `bounds11.py` |
| [G9] Lemma 3 (a), the form of the plane | quoted; regular pencils rechecked | [P] for det(tB+A0) not identically 0, [Q] for the singular pencil |
| [G10] Lemmas 4, 5; (Q1), (Q2), (Q4), (Q5) | quoted | [Q]. I checked only that their statements do not depend on the number of beta |
| [G10] Lemma 6 and form (4.3) | quoted | [Q]; the bound 7 is also [M], exhaustive modulo 5 and 7 |

## 2. Own proofs [P]

### 2.1 Lemma 1

Take the first four rows. A: W -> Z is injective, strictly lowering, of codimension 1. So Z = <g_0,...,g_3>, g_(i+1) = g_iA, W = <g_0,g_1,g_2>, and (g_i)_n = G_(n+i) for one sequence G_1, ..., G_(k+3).
g_2C = x g_2+th g_3 gives, with be = th+2: (m-be)G_m = x G_(m-1) for 4 <= m <= k+3.   (1)
g_1C = y g_1+a g_2+a' g_3 and g_0C = z g_0+b g_1+b' g_2+b'' g_3 in the same way.

*x != 0.* By (1) G_m = 0 implies G_(m-1) = 0 for m >= 4. Let j be the first index >= 3 with G_j != 0.
- j = 3. Insert (1) in the equation for g_1 and divide by G_(n+3): an identity of degree 2 in n at the k-1 points n = 2..k. It gives y = x, a = be-1, a' = 0. The nodes at la(g_1), la(g_2) are x, so (N) gives a = 0. For g_0: degree 3 at the k-2 >= 4 points n = 3..k (**here k >= 6 is used**), so z = x, b = be, and (N) gives b = 0. But b = a+1. Contradiction.
- 4 <= j <= k+1. Then be = j, and the equation for g_1 at n >= max(2,j-3) gives a' = 0, y = x, a = j-1 != 0, against (N).
- j = k+2. g_2 is a multiple of s^k, g_1 = G_2s^1, g_1C = (k+1)g_2, g_0 = G_1s^1+G_2s^2, g_0C = 2g_1. So la(g_0), la(g_1) have the node 0, and g_0C = 2g_1 is not 0 at la(g_1). Contradiction.
- j = k+3: g_2 = 0.

*x = 0.* At most one G_l with l >= 4 is not 0, and one is, since g_3 != 0. la(g_2) has the node 0. The highest terms of g_1 and g_1C = 2G_3s^1+(l-1)G_ls^(l-2) (the second term only if l <= k+2) give y = 0 in all cases. So a = 0 by (N). But for l <= k+2 the coefficient of s^(l-2) needs a != 0, and for l = k+3 g_1C = 2g_2. Contradiction. QED

### 2.2 Lemma 2

By [G10] the last special stage M is a beta, W(M) = G = <g,rho,h>, h ends at M, rho A = g, rho C = xi rho, and no f in W2 has fA = rho. Suppose that two rho come after M. Then ker A on Q = W/G is a line, and there are f1, f2 in W2 and one node y with
f1A = h+ka rho, f2A = f1+u rho, f1C = y f1+s1, f2C = y f2+s2, s1, s2 in G.
(Q6) for f1, entry at M: c_M = y. (Q6) for f2: s1 = -h-ka rho-ug+u(y-xi)rho+s2A. The entry at M is -h(M) != 0, because s2A ends before M. But s1 = f1(C-y) is 0 at all y-nodes. Contradiction. QED
(The notes separate the cases "independent" and "dependent" and use functionals in the second one. This is not needed.)

### 2.3 Lemma 3

By Lemma 1 the last special stage M is the third beta. Let e0 be the number of rho before M, G = W(M), G- = W(M-1), Y = W2(M), so dim G = 3+e0, dim Y = e0, dim Z(M) = 5+e0, and e0 <= 3 by [G10], Lemma 6. K1 = {f in W2: fA in G}. On Q = W/G, of dimension q: A^2 = 0, AC = CA, C is diagonalizable, ker A = K1/Y.
- *dim K1 <= 2+e0.* If K1A = G, then G cap GA = YA (g = g'A = fA with f in K1 gives g' = f in Y). So dim(G+GA) = 2(3+e0)-e0 = 6+e0 > 5+e0. Contradiction. So dim ker A <= 2, q <= 4, and dim Z <= 9+e0.
- *Let f1 in K1 be an eigenvector on Q that lies in the image of A.* f2A = f1+l, f1C = y f1+s1, f2C = y f2+s2, l1 = f1A. (Q6) for f1 at M: (y-c_M)l1(M) = 0. (Q6) for f2 at M: s1(M) = (y-c_M)l(M)-l1(M). If l1(M) != 0, then c_M = y and s1(M) != 0, against (N). So **l1 is in G-.**
- *e0 = 3, q = 4.* Then ker A = im A, so K1A is in G-, and by dimension K1A = G- = <l,l',f1,f2,f3> in the form (4.3) of [G10]. So FA = f2 for some F in K1, and (Q6) gives FC = x'F+vf1+f2. At la(f2), which has the node x', f1 is 0 and f2 is not. This contradicts (N). So dim Z <= 11. QED

*Which last beta can occur with 11 rows* (used for the search in 4.2). Some F as in the second step has s1(M) != 0; otherwise the stage M can be left out and eight rows with two beta remain, against [G10], Lemma 6. So h = F(C-y) can be taken as the row of M. (Q6) for F and for f2 then give hA and hC in terms of the rows before M; the formulas are in the header of `stages.cpp`.

## 3. Remarks on Section 5 of the notes, with repairs [P]

1. **Lemma 4, ka = 0: the sentence "l has at most one nonzero entry in [g,M-1]" is wrong.** (ta-i)l_i = 0 holds for i > g only, so l_g can be different from 0 as well. The conclusion stays: [g+1,M-1] has at least 6 indices (M >= 9, g <= 2), at most one of them has l_i != 0, so three consecutive l_i are 0 and (Run) applies.
2. **5.2, r >= 2 and r = 1: "l is 0 on G_3, ..."** The displayed support {0,1,be+2} does not give this if be is large. Missing step: an entry that contains G_(be+1)* needs, by (5.1), an earlier entry that is not 0 on G_be. The earlier ones are in <G_0*,G_(be+1)*,s^r*>, so be = 0. Then the support is in {0,1,2}, and l(G_i) = 0 for i >= 3 as stated.
3. **5.3, D = k-2, N = 8 (d = 2): the proof uses (5.2) for i = 5, but states it only for i <= N-4 = 4.** It is used for the node at la(gh_5) (both cases) and for ka'_5 = ka_4 in the case "gh_2, gh_3 above ze". At these places be = 3 or be = 2 is already known from i <= 4. So the recurrence (n-be)G_n = xi G_(n-1) can be continued beyond n = k+5. The value of g_6 at t^k is free, because s^k is in W, so g_6 can be chosen as the window of the continued sequence. Then (5.2) holds for i = 5. For D = k-1 the stated range (i <= 6) is enough.
4. **5.2 uses the formula for G_iC, which needs N >= 3.** For r = 9, 10 one has N = 2, 1. The argument for r >= 3 uses only the values of the entries on the s^l, which do not depend on this formula, and at most 3 entries with e(s^1) = 0 are possible. So nothing is missing.

Checked in detail and correct: the number of zeros in Lemma 4 (at least 3 for E^2 and 4 for E^3; exactly 4 for M = 9, g = 2); the node c of an entry of type E^1 and E^1(y_i) = k ka_i in 5.3, D = k-1; the comparison of the two recurrences for D = k-2; the count of stages that are not alpha (seven, six, and three in Z_(T-1)).

**Errors of the kinds found in growth10.**
- *Spaces spanned by monomials.* They occur only as t^dP_m from (Q4), or are excluded for U by [G9], Lemma 1. "All later nodes are 0" is used only inside Lemma 4 of [G10], in the repaired form of [CK], 2.1.
- *The row of a down stage.* No row of the down stage is used. W is taken at s_X-1, where X = 0, and W on V_k is the annihilator of U_(k+1)(s_X-1) cap V_k, of dimension x+1. From the down stage only U_k(s_X) = U_k(s_X-1) and dim U_(k+1)(s_X) = 4 are used. The degree D = k is allowed and treated (5.2).

## 4. Tests [M]

### 4.1 Lemma 1, exhaustive (`onealpha.py`)

All sequences G and all x, th of 2.1 modulo P; then C triangular, rows independent on V_k, and (N).
- Four rows: no system for (P,k) = (11,5), (13,5), (11,6), (13,6), (17,6), (13,7), (13,8).
- *Controls.* Three rows, (11,6): 110 systems. Four rows with k = 4: 90 systems (P = 11), 132 (P = 13). Four rows, k = 6, without (N): 3963 (P = 11), 6555 (P = 13).
- k = 5 gives none either, so k >= 6 may not be sharp. This is not needed.

### 4.2 Lemmas 2 and 3 (`stages.cpp`)

Abstract model: Z = K^m with the entries at the last stages as coordinates, so C is diagonal; A strictly lowering and injective on W; (Q6) on W2. Functionals are not used. For each node the possible rho are the solutions of a linear system, and all of them are followed.

| stages before the free rho | P | mode | largest number of rows | bound |
|---|---|---|---|---|
| alpha alpha beta beta ([G10], Lemma 6) | 5, 7 | exhaustive, 352290 and 5188758 states | 7 | 7 |
| the three orders with e0 = 1 (Lemma 2) | 5 | exhaustive, 96420 states | 6 | 6 |
| the same | 7 | exhaustive, 958860 states | 6 | 6 |
| three beta, e0 = 0 | 5 | samples | 8 | 9 (2.3) |
| three beta, e0 = 1 | 5 | samples | 9 | 10 (2.3) |
| three beta, e0 = 2 (all orders) | 5, 7 | restricted last beta (2.3), random part; some runs cut by a time limit | 10 | 11 |
| three beta, e0 = 3 | 5, 7 | the same | **11** | 11 |

*Controls (P = 5).* Without injectivity of A, and also without (N), the bounds are exceeded at once: 7 rows for Lemma 2, 8 for alpha alpha beta beta, 13 with three beta (in each case the largest number that the run allowed).
**Eleven rows with two alpha and three beta are found** (order alpha alpha beta beta rho rho rho beta rho rho rho), modulo 5 and modulo 7. `verify_example.py` checks one example for each prime from the definitions. So 11 cannot be improved with these relations alone. I did not examine whether these systems can be represented by functionals.

### 4.3 Section 5 (`plane.cpp`)

For every plane U of the form [G9], Lemma 3 (a) (X scaled to 1, 2 <= a < n <= 14; 78 planes, 12 of them spanned by monomials) the program asks whether some W allows a complete system of 11 stages. The entries of the rows at a stage are an element e of V_13/U with (t-c)e in U' and Je in U'+(span of the later entries), U' = U_14(s_X-1) = Q_1(U)+<v>.
For given v, adding entries one after another decides this. v is not sampled: the first entry that uses v determines v by a linear system for each node and each ratio. So **all W are covered, for nodes in F_P.** `flags.py` of the notes covers only a part of them. No bound on the number of beta and no count of alpha is used.

| k | P | planes | rows needed | largest number of entries |
|---|---|---|---|---|
| 13 | 17 | all | 11 | 5 |
| 13 | 19 | all | 11 | 6 |
| 13 | 23 | all | 11 | 5 |

- *Only stages that are not alpha* (mode w, P = 17, planes with n = 12, 13, 14): at most 3 entries that are independent on W. The proof needs 7 and Lemma 4 allows 4 for r = 0.
- *Controls.* Complete systems are found for k = 5, 6, 7, 8, 9 (3, 4, 5, 6, 7 rows and a plane of this form) with P = 17. So the search finds systems where they exist.
- In the complete systems for k = 6 to 9 with D < k, D is k-1 or k-2 and d <= 2, as (T1), (T2) say. Without injectivity of A (mode n) d = 3 occurs as well.
- *Eight rows with two alpha:* for k = 10, P = 23 and the plane killed by x1, I_0, ..., I_6 a complete system of eight stages is found.

### 4.4 Stage bounds [X] (`bounds11.py`)

Own program, nothing imported. It gives N(2,2..5) = 13, 18, 23, 28 and N(3,2) = 25 as in [S2], reproduces `figures/lower_bounds_100.txt` without the new conditions, and **agrees with `growth11/logs/count11.log` at all 83 orders 18 to 100**, with growth10 alone and with Theorem 1.

| p | 18-31 | 32 | 33 | 34 | 35 | 36 | 37 | 38 | 39 | 40 | 50 | 60 | 80 | 100 |
|---|---|---|---|---|---|---|---|---|---|---|---|---|---|---|
| growth10 | | 77 | 80 | 83 | 87 | 89 | 92 | 95 | 99 | 101 | 135 | 172 | 246 | 334 |
| with Theorem 1 | same | 78 | 82 | 85 | 89 | 92 | 96 | 99 | 103 | 106 | 141 | 178 | 252 | 340 |
| only k >= 14 (without Section 5) | same | 77 | 80 | 83 | 87 | 90 | 94 | 97 | 101 | 104 | 139 | 176 | 250 | 338 |

Every pair (k,k+2) that is used has k+2 <= q = floor(p/2), so 2(k+1) <= p-2.
Quoted [Q]: d_5 >= 5, d_9 >= 14, the start d_5 >= 7 for rows without an end column, growth at least 2, the inequality of `superlinear/PROOF.md`, the lemmas of [S2].

## 5. Limits, and what was not checked

- The results marked [Q]. In particular Lemmas 4 and 5 of [G10] (with the repair in [CK]) were not proved or tested again.
- All searches are modulo small primes, with nodes in the prime field only. They support the proofs by hand and do not replace them. P = 5 and 7 in 4.2 are smaller than 11, the number of rows; no factorials occur in that model, but integers up to the length of the chains under A do.
- The searches with three beta are samples, not exhaustive, and those with a time limit cover only the first part of the enumeration.
- Section 4.3 depends on [G9], Lemma 3 (a), for the list of planes.
- Section 6 of the notes for k other than 10, and the open questions in Section 8, were not checked. `flags.py`, `example8.py` and `count11.py` were not run again.
- Stored methods were not tested.

## 6. How to reproduce

One thread. Build outside the repository: `clang++ -O2 -std=c++17 stages.cpp -o stages`, the same for `plane.cpp`.

    python3 -B bounds11.py                                                      logs/bounds11.log
    python3 -B onealpha.py P k [M] [noN]                                        logs/onealpha.log
    ./stages P TYPES MAXQ DROP NSAMPLE SEED TIMELIMIT PRINT KEEP                logs/stages.log, logs/long.log
    ./stages 7 aabbrrrM 5 0 0 5 40 1 0.02 | python3 -B verify_example.py        logs/verify_example.log (example in long.log)
    ./plane P k MODE [A B]                                                      logs/plane.log, logs/plane_w.log, logs/long.log

`logs/long.log`: one core of a workstation, `run_long.sh`. Everything else: laptop, each run under about one minute.

Errors of my own on the way: the first version of `plane.cpp` did not impose that A is injective and found systems with d = 3 and D < k; in the first version of the restricted search in `stages.cpp` the row l0 was left out, so that not all last beta were covered (those runs were discarded).
