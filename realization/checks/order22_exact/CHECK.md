# Check of an existence proof: order 22 with 56 stages

Date: 2026-12-08. One independent checker (an AI agent); nobody else has checked this file. Not peer reviewed, not formalized.
Checked: `cgpt/priority-work/order22-and-IIbeta.md`, section "An explicit method of classical order 22" (written by ChatGPT), with `full22.py`, `seed22.py`, `predict22.py`, `export22.py`, `join21.py`, `chain21.py`, `opening5.py`.
Labels: [P] proved by hand (here or rederived here); [X] exact; [I] interval or ball arithmetic; [N] numerical; [Q] quoted, not rechecked.

## 1. Verdict

**Correct, with the same small repair as at order 21 (Section 5).** There is an explicit Runge-Kutta method with 56 stages and real algebraic coefficients that satisfies the order conditions of all rooted trees of orders 1 to 22. Its order is exactly 22. No number changes.

My enclosure agrees with `search/solutions/s56_p22_cgpt.txt` to 4.8e-85 (difference divided by max(1, abs value)), the rounding of that file.

The proof uses the 19-stage seed of order 12 (`../one_more_order12_nonlinear/CHECK.md`, below C12), Theorem E and Lemmas A, B of `../../nonlinear/build/NOTES.md` (BUILD), and the check of the second part at order 21 (`../orders16_21_exact/CHECK.md`, C21). The text only sketches the extension of Lemma A to rows of order 10; a full proof is in Section 3.

## 2. Notation

J: integral from 0. P_j: polynomials of degree <= j. f: the vector field, h: the step size. Rows, their functionals and orders, k-rows, good rows, valuations v_s of the stage errors e_s: as in BUILD, Section 1. U(j): polynomials of degree <= j killed by the functionals of all rows of order >= j.
Seed: A, b, c, C = diag(c); a_seed = c_4 = c_5; Z = {2,3,4,6}, the stages with weight 0; the other stages are called live. K^Z: columns that are 0 outside Z. F_k: columns of words of length <= k in A and C with polynomial 0.
t in "r t^2": the profile, the column Ac^4 - c^5/5; squares and products of columns are entrywise.
Stages: 1 to 19 seed, 20 endpoint (value at 1), 21 = S (order 8, node s), 22 = T (order 9, node s), 23 = H (order 9, node h), 24, 25, 26 = T1, T2, T3 (order 10, nodes y1, y2, y3), 27 to 30 marks x1..x4 (order 11).
q spans U(7); Q = (t-s)q. E_x f = f(x), I_x f = integral of f over [0,x]. T1 = I_x3 + g1 I_x1 + g2 E_x1 + g3 I_x2 + g4 E_x2, T2 = I_x2 + a1 I_x1 + a2 E_x1, T3 = I_x1. The symbols T, T1, T2, T3 stand for the functionals too.
Second part (primes): as in C21. d, a: scale of the reflected opening and of the predictor; the physical marks are 0, a, a x1, ..., a x4.

## 3. Rows of order 10 although 2v = 10 [P]

Lemma A of BUILD asks for 2 v_s >= j+1 on the support of a row of order j. Here v_s = 5 at the live seed stages. This is enough for j = 8, 9 but not for j = 10.

**Lemma A'.** *Suppose that on the support of the rows in use e_s = h^5 t_s D + O(h^6), with numbers t_s and one vector D (a combination of elementary differentials). Let all hypotheses of Lemma A hold for j = 10 except 2 v_s >= 11, and let m' be a row of order 9 that satisfies (R1), (R2). Then the new stage has the same form of error with t_new = (m t)/z, and its row r satisfies (R1), (R2) for j = 10. If r t^2 = 0 (the new stage included), r is a k-row of order 10.*

*Proof.* The proofs of (R1) and (R2) do not use (R3). For (R2), l = 0, one needs that g is a k-row of order 9; the rows of order >= 9 are, because 2*5 >= 10. From z e_new = m e + r e and r e = O(h^11) the formula for t_new follows.
In r k, k_s = h f(U_s), the first two parts are as in Lemma 0: nu(y') and O(h^12). The third part is (h/2) sum r_s f''(y(c_s))(e_s,e_s) + O(h^16) = (h^11/2) f''(y0)(D,D) (r t^2) + O(h^12). QED

So for each of T1, T2, T3 there is one further condition, and no other product of errors occurs below h^12. This is the claim of the text.
- *Seed rows.* b C^k has order 11-k and satisfies (R1), (R2) directly, because the seed has order 12. b and bC are k-rows of order 11 and 10 for the same reason (in particular b t^2 = b c t^2 = 0).
- *Marks.* A mark x has no multiplication row. It needs I_x as a k-row of order 10. Then its error is O(h^12), as Theorem E requires for n = 11. The endpoint has error O(h^13).
- *Dense order 11.* The rows of order >= 10 are those of stage 1, the endpoint, b, bC, T1, T2, T3 and the four marks: eleven rows. If their functionals are independent on P_10, Lemma B applies.

*Test that the three conditions are the right ones* (`controls22.py`): with r t^2 = 1e-12 for one of T1, T2, T3 and the fourteen other equations solved again, all words still hold through order 11, and the rooted trees fail exactly at order 11.

## 4. The predictor, statement by statement

| statement | how it is established | result |
|---|---|---|
| seed: two Krawczyk tests and 131 nonzero numbers | [I] `refine.py`, the program of C12 with other input. It omits the test c_8 != c_3, since here the enclosures of c_8 and c_3 = a_seed/2 overlap. [P] That test is not needed: stage 8 uses only stage 5 in its multiplication row, the rows of order >= 5 are 0 at stage 3, and the argument for K^Z uses the nodes a_seed/2, a_seed, c_6 only. The factor c_2/a_seed = 191/500 instead of 1/3 changes nothing in C12 | right |
| transfer of the seed | [P] both libraries use units 2^-1600; the endpoints m-r, m+r are integers and are copied exactly. [I] all 380 numbers of my own run lie inside the transferred intervals | right |
| errors through degree four vanish on the live stages; degree five: multiples of one profile | [P] C12, Sections 4, 5: F_4 is in K^Z, F_5 = K^Z + one line, and the stage vector of every forest with k <= 9 vertices is kappa c^k plus an element of F_k. [N] rank 0 for 1 to 4 vertices, rank 1 for 5 | right |
| t = Ac^4 - c^5/5 represents it | [I] t_5 = 0.00993..., nonzero | right |
| signed rows vanish on Z | [I] b is [0,0] exactly on Z in the transferred data. The other rows are combinations of rows with this property | right |
| U(7) = <q>, U(8) = <Q, Jq> after S, five polynomials Q, Jq, J^2 q, JQ, tQ in degree nine | [X] `ident22.py`; their determinant on t^5..t^9 is a constant times s(s-1) | right |
| T needs only the values 0, 1, 0, 0, 0 on these five | [X] (t-s)Jq = JQ + J^2 q | right |
| T has the node of S | [P] evaluate the multiplication row on q: the seed rows kill q, S(q) = 1, and the value is T((t-s)q) = T(Q) = 0. So the coefficient of the row of S is 0, and only this row has an entry at S | right |
| U(9) after H = <JQ, (t-h)Q, J^2 q - eta Q> | [P]: five dimensions minus T and H; all three are killed | right |
| six, four and one conditions | [P]: T1 must kill J U(9) and (t-y1)U(9); T1 is nonzero on U(9) [I], so two dimensions remain for T2, then one for T3 | right |
| T1(JQ) = 0 may replace T1(J((t-h)Q)) = 0 | [X]+[P]: T1(J((t-h)Q)) = (y1-h)T1(JQ) if the other conditions hold. Only "suffices" is needed | right |
| r t^2 = 0, three equations | Section 3 [P] | right |
| the fourteen equations suffice | [P]: they give all hypotheses of Lemma A' for T1, T2, T3; then T3, T2 and T1 give I_x1, I_x2, I_x3 one after the other | right |
| formula for the fourth mark | [P]: u in U(10) after three marks has u = Ju = 0 at 0, 1, x1, x2, x3, so Ju = W (At+B) with numbers A, B and W = t^2 (t-1)^2 (t-x1)^2 (t-x2)^2 (t-x3)^2, by degree 11, and int W(At+B) = 0. If A = 0, then B = 0. W >= 0, so 0 < x4 < 1. u(x4) = A W(x4) is not 0 because x4 is not an earlier mark [I] | right |
| Krawczyk: 14 equations, box 1e-115, contraction 3.88e-82 | [I], uniform in the enclosure of the seed | right |
| the function is the same at the center and on the box | not discussed in the text. `predict22.py` chooses columns (`pivots`) and a pivot (`restrict`) by comparing intervals, so another choice would be another function. `ranks22.py` logs all choices: the same in all evaluations | right |
| rank conditions | [I] `row` asserts that all available functionals are independent (27 systems in the final construction), so the coefficients are unique and a regular minor gives them exactly. At order >= 10 there are 11 independent rows | right |
| normalizations z, different nodes | [I]: divisions | right |

Not mentioned in the text, and harmless: y3 = x1 exactly ([X]: I_x1(tu) = x1 I_x1(u) - I_x1(Ju)), so stages 26 and 27 have the same node. A mark has no multiplication row, so this is allowed.

**Free coefficients.** The conditions fix the functionals of S, T, H only modulo the functionals of the seed rows. `predict22.py` takes one representative. Another representative gives other coefficients in the rows of S, T, H and later stages (changes up to 0.2), with the same nodes, marks and weights. I built both methods; both have order 22. So the method is not isolated, and the stored coefficients depend on this choice.

## 5. The second part and the join

`opening5.py`, `chain21.py` and `join21.py` are the files checked in C21 (same SHA-1). What is new:

| statement | how it is established | result |
|---|---|---|
| marks are intervals | [P]+[I]: the enclosures enter the weight polynomial, hence F(x0) and F' on the box. The preconditioner is a fixed real matrix. So the inclusion holds for the exact marks. Control: a mark with the uncertainty 1e-85 makes my test fail on the box 1e-95 | right |
| Krawczyk, seven equations: box 1e-90, contraction 6.83e-60 | [I]. The first chain node is a fixed rational number | right |
| the reduction to seven equations, the five stages 16' to 20', the repeated node y1 | C21, Section 5 [P]. The argument does not use the number or the values of the marks; the functionals f_0..f_6 enter only through f_(i-1) = f_i((q-x_i) .) | right |
| g_5, g_6 | [I] the matrix f_i(U_j), i, j = 1..4, is regular (determinant -9.61e-34 in my normalization) | right |
| (H1), (H2) for e = 9, I = 6 | [P]: as in C21; rho_0 has order 9, rho_1..rho_6 order 10 | right |
| (H3) | [I]: all 26 entries of rho are nonzero, no reflected node is one of the six marks | right |
| count | n = 11, e = 9 <= n, g = 6 marks, all existing stages, I = n+1-g = 6, p = n+e+2 = 22; 30+15+5+6 = 56 | right |
| coefficients are real algebraic | [P]: seed, predictor and second part are regular isolated zeros of rational systems over the previous field, with rational fixed numbers; one real square root, discriminant > 0 [X] | right |
| order exactly 22 | [I]: 23 b c^22 - 1 = -1.496574468e-10 | right |

**Repair (the same as at order 21).** `join21.lin` skips a column when its pivot interval contains 0. This does not prove that the column is dependent. `ranks22.py` logs all 32 systems: in every one the certified number of pivots equals the exact rank known from the kernel dimensions. So every minor gives the exact row. An assertion of these ranks in `join21.py` would make the program complete.

**Other places where an interval that contains 0 is accepted as 0.**
- `join21.stage`, repeated node (`prev[omit].has0()`): 0 by proof (C21).
- `predict22.stage`, `omit=20`: the entry is dropped without a test; 0 by proof (Section 4).
- `predict22.restrict`: T1(JQ) contains 0 and is not used as pivot. The formula for the new basis is right in any case.
- `refine.py`, one entry above the diagonal for the mixed pair of stages: 0 exactly, because the mixing matrix is triangular.
- The residual tests in `lin`, `predict22_audit.py` and the tree test in `refine.py`: cross-checks, not used in the proof.
- `parts.join`, threshold 1e-38: as in C21, not needed for existence. The case "rho = 0" does not occur (smallest abs rho 7.8e-10, smallest distance of a node from a mark 1.7e-3).

## 6. Own programs

`seed22own.py` runs the text of `refine.py` with another arithmetic (`seedball.py`, python-flint, 4000 bits) and smaller boxes. The equations of the seed are the same.
`p22.py`: 17 unknowns, the 14 and y3 and two kernel coefficients. Without elimination of the kernels: seven conditions for T1, five for T2, two for T3. Every row is found from a fixed integer projection of the moment equations, without a choice of pivot columns. The nonlinear conditions are r (Ac^4)^2 = nu(t^10)/25 (nu: functional of r) with the full tableau; given the linear conditions this is r t^2 = 0 [P].
`b22.py`: 24 equations as in C21, with the balls of `p22.py` as marks; own stages and own join.

| test | result |
|---|---|
| seed, Krawczyk, 9 and 3 equations | boxes 1e-60 passed; boxes 1e-500 and 1e-480 passed |
| seed, all rooted trees by spans [N] | orders 1 to 12: defects <= 6.4e-931; order 13 fails |
| predictor, Krawczyk, 17 equations, uniform in the seed | box 1e-100 passed, norm 8.2e-78 (1.0e-64 with the authors' representative); box 1e-400 passed |
| numbers that must not vanish | T1((t-h)Q) = 0.266, T2 on the next kernel element -7.1e-5, T3(u) = 6.2e-4 [I] |
| marks x1..x4 | 0.40431609357, 0.91018415955, 0.56488054693, 0.16532300997; smallest distance of two of the six marks 0.0898 |
| comparison with the authors' enclosures | with their representative all 4 marks, 900 entries of A and 330 of the dense rows lie in their intervals |
| predictor, all rooted trees by spans [N] | dense rows and marks, orders 1 to 11: defects <= 5.0e-735; order 12 fails |
| second part, Krawczyk, 24 equations, uniform in the marks | box 1e-95 passed, norm 5.5e-75; box 1e-380 passed |
| equal nodes in the second part | (4,5), (6,7), (13,14), (12,15), (16,18); all others differ by at least 0.0120 |
| (H1), (H2), 300 random words [N] | 3.5e-736; control with one letter more 2.4e-12 |
| 56-stage tableau, all rooted trees by spans [N] | orders 1 to 22: defects <= 6.0e-724 (both representatives); order 23 fails |
| `search/solutions/s56_p22_cgpt.txt` read back, the same test [N] | orders 1 to 22: defects <= 1.0e-62; order 23 fails |
| `full22.py` rerun in a scratch copy | same lines in the log, same tableau byte for byte |
| opening, all 1023 words (`open21.py`, copied) | [X] right |

**Negative controls** (`controls22.py`, `b22.py ... controls`), changes of 1e-40. Krawczyk's test fails for: shifted centers (three for each system), a number added to one equation (six of the 17, four of the 24), a changed weight of the seed, each changed mark. One changed coefficient of the predictor or of the final tableau: the span tests fail at low orders.

## 7. Versions, files, what was not checked

SHA-1 (first 12 digits): full22.py 3f8c8d5464b0, seed22.py 9ae721583165, predict22.py bc3e40e67619, predict22_audit.py 17f18a03544a, export22.py 400f15dbed07, join21.py 5162e1fbae79, chain21.py 152ac9dd516f, opening5.py 01b26746fa93, join16.py f336af84ac4c, trees16.py 129606b3f2ab, search/solutions/s56_p22_cgpt.txt 2151c3adb27f, order22-and-IIbeta.md efa3aa8a03a7; `order12_opt/refine.py` e28992f1afae, search/solutions/s19_p12_realization_smallcoef.txt e88aee22c1b9; C12 `halves.py` a850e3c98397, `ball.py` 3feda91cc5eb; `order15_28/iv.py` 7b43dce7868c, `build28.py` 0b5a72e1a6c2; q10B_sc.jsonl c85da8a34546, s22_56_d2_1.json 3aee6f54a36b. None of them changed during the check.

*Needed by the proof and not in the repository* (found by logging every file that `full22.py` opens): in `cgpt/priority-work/`: `full22.py`, `seed22.py`, `predict22.py`, `export22.py`, the tableau `search/solutions/s56_p22_cgpt.txt`, and the text `order22-and-IIbeta.md`. Linked from the text: `README.md`, `predict22_audit.py`, `full22.log`, `predict22_audit.log`, `series22.log`, `forest22.log`. All other files that the program opens are tracked and unchanged.

Not checked: the lower bound 44; the section on order 14 in the same text; a second formulation of the seed equations (only another arithmetic; the equations were checked in C12); the proofs in C12, C21 and of Theorem E beyond the steps named above [Q]; FLINT and sympy. My programs share the starting values and the exact opening with the authors' programs; `b22.py`, `ball.py`, `spans.py`, `open21.py` come from C21.

## 8. Files and commands

Logs: `logs/`. Each run took less than 90 s on one core and less than 140 MB. COPY is a scratch copy of the repository, because the authors' programs write files. START = `moderate/explicit3/data/q10B_sc.jsonl`, CHAIN = `moderate/explicit20to22/data/s22_56_d2_1.json`, REF = `search/solutions/s56_p22_cgpt.txt`. `full22_rerun.log`, `audit22_rerun.log`: the authors' programs. `series22_rerun.log`: `../tools/series_test_own.py` on the tableau with the representative "top".

    python ident22.py
    python COPY/cgpt/priority-work/seed22.py seed22.json
    python seed22own.py COPY seed22.json seed.pkl
    python ranks22.py COPY opening.json blocks.json
    python p22.py seed.pkl START pred_m.pkl 4000 moments blocks.json      (the same with top, pred_t.pkl)
    python open21.py opening.json
    python b22.py CHAIN opening.json pred_m.pkl REF 4000 s56_310_moments.txt      (the same with pred_t.pkl)
    python b22.py CHAIN opening.json pred_m.pkl REF 4000 none controls
    python controls22.py seed.pkl START s56_310_moments.txt REF
