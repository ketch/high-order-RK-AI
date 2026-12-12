# Check of two existence proofs: order 20 with 47 stages, order 23 with 60 stages

Date: 2026-12-08. One independent checker (an AI agent); nobody else has checked this file. Not peer reviewed, not formalized.
Checked: `cgpt/certify-17-20-23/README.md`, introduction and sections "Order 20" and "Order 23" (written by ChatGPT), with the programs listed in Section 8. The section "Order 17" was not read for correctness.
Labels: [P] proved by hand (here or rederived here); [X] exact; [I] interval or ball arithmetic; [N] numerical; [Q] quoted, not rechecked.

## 1. Verdicts

**(A) Correct, with the repair of Section 6.** There is an explicit Runge-Kutta method with 47 stages and real algebraic coefficients that satisfies the order conditions of all rooted trees of orders 1 to 20. Its order is exactly 20.

**(B) Correct, with the same repair.** The same for order 23 with 60 stages; the order is exactly 23.

The repair adds an argument that the programs do not contain. It changes no number.

| | (A) | (B) |
|---|---|---|
| my enclosure against the authors' tableau (`search/solutions/s47_p20_cgpt.txt`, `search/solutions/s60_p23_cgpt.txt`) | 4.4e-85 | 4.9e-85 |
| against the stored numerical method (`s20_47_a.txt` (removed 2026-12-12; kept copy `search/solutions/s47_p20_cgpt.txt`; see realization/cleanup/METHODS.md), `erk23_60_a.txt` (removed 2026-12-12; kept copy `search/solutions/s60_p23_cgpt.txt`; see realization/cleanup/METHODS.md)) | 4.8e-80 | 4.9e-80 |
| (p+1) b c^p - 1 [I] | 4.27410817687e-9 | -1.03832786923e-10 |

Distances are largest differences divided by max(1, abs value).

Both proofs use Theorem E and Lemmas A, B of `../../nonlinear/build/NOTES.md` (BUILD) and results of `../orders16_21_exact/CHECK.md` (C21) and `../order22_exact/CHECK.md` (C22).

## 2. Notation

J: integral from 0. P_j: polynomials of degree <= j. E_x f = f(x), I_x f = integral of f over [0,x]. Rows, their functionals and orders, k-rows, good rows, stage errors e_s and their valuations v_s: as in BUILD, Section 1. h is the step size there. U(j): polynomials of degree <= j killed by the functionals of all rows of order >= j. A row of order j with functional nu and node x can be added if nu is 0 on J U(j-1) and (t-x)U(j-1) (BUILD, Section 4).
Theorem E: n = dense order, e = order of the second part, g = number of marks, I = n+1-g = number of chain stages, p = n+e+2. Primes: stages of the second part.

(A), first part: stages 1 to 13 seed, 14 endpoint, 15 to 19 = S6, S7, T, H1, H2 (orders 6, 7, 8, 8, 8), 20 to 22 marks x1, x2, x3. S7 and T have the node s. U6, U7, U8: the spaces U(6), U(7), U(8) before S6. q spans U(6) after S6. F = U(7) after T, of dimension 2.
M = <I_x1, I_x2 + h1 E_x1, I_x3 + h2 E_x1 + h3 E_x2>. j and m: the maps that J and multiplication by t induce on F modulo the kernel of M.
Seed: A, b, c, C = diag(c), r = 1-c, D = {2,3,4}; the other stages are called live. q_s = Ac - c^2/2 (called q in the text), profile t = Ac^3 - c^4/4. d: the row that continues b_i u_i, u = the defect r^2/2 - (reflected A)r.

(B), second part, variable s: u, v span U(7) of the opening; F = <Ju, Jv>, JF = J(F), G = JF + F + <sJu>; psi_0..psi_6: chain functionals, psi_(k-1) = psi_k((s-x_k) .); T_k = <psi_0..psi_(k-1), psi_1 J..psi_k J>; W_0..W_3, n', g, h as in the text.

## 3. Claim (A), statement by statement

| statement | how it is established | result |
|---|---|---|
| S6, S7 and T are possible | [P]: U(5) = 0, so S6 is free. T is 0 on (t-s)U7 and J^2 q. The functional of S7 is TJ. It is 0 on Jq, and on (t-s)q because J((t-s)q) = (t-s)Jq - J^2 q with Jq in U7. T is 0 on J U(7) because U(7) is the kernel of TJ in U7 | right |
| T may have the node of S7 | [P]: T((t-s) .) is 0 on U7, so it is a combination of the functionals of stage 1, the endpoint, b and bC. The coefficient of the row of S7 is 0 because all five functionals are independent [I] | right |
| three equations "T in M on U8" | [P]: T is 0 on the three-dimensional kernel of M in U8. Then T, H1, H2 span M, and the integrals I_x1, I_x2, I_x3 become available one after the other | right |
| j and m are maps of F | [P]: TJ and T(t .) are 0 on F, so the values of M on JF and tF lie in the plane of the values on F | right |
| tr j = det j = tr(jm) = 0 gives H1 and H2 | [P]: j is nilpotent. If j is not 0, j = f (x) l with l(f) = 0, and tr(jm) = l(mf) = 0 says that m preserves <f>. H1 = l and H2 with H2(f) not 0 meet all conditions. The converse holds too | right |
| j is not 0 | not stated as a test, but certified: the program divides by H2(f), and f is a column of j | right |
| the seven equations for the second part, five links | C21, Section 5 [P]: the argument uses f_0..f_4 and the regular matrix f_i(U_j), i, j = 1..4. With five links only f_5 J remains, and it follows from this matrix | right |
| Krawczyk, 13 equations: box 1e-87, contraction 6.9e-57 | [I]. h3 and the first chain node are fixed rational numbers | right |
| seed: the eight equations suffice for order 9 | Section 4 [P] | right |
| the conditions R(t^2) = 0 for T, H1, H2 | [P]: Lemma A' of C22 with valuation 4 and order 8 instead of 5 and 10. On the live stages e = h^4 t D' + O(h^5) with one vector D'. The rows of orders 6 and 7 satisfy 2v >= j+1. All signed rows are exactly 0 on D | right |
| the profile of a new stage is mt/z | [P]: z e_new = m e + r e with r e = O(h^7) or smaller | right |
| Krawczyk, 11 equations: box 1e-72, contraction 1.4e-51, uniform in the visible zero | [I]: the enclosures of the functionals, nodes and marks enter F(x0) and F' | right |
| dense order 9, marks with errors O(h^10) | [P]+[I]: nine independent rows of order >= 8 on P_8, Lemma B; evaluation stages of order 9 | right |
| new free coefficients in `gauges20.json` | [P]: each functional may be changed by functionals of rows of at least its order. The final rank 9 excludes the coefficient 0 of the new functional | right |
| opening with other hidden parameters and node order w, p, w, p | [X] by `opening5.py`, which tests the system that it builds, and by `exact_opening.py` | right |
| stages 16' to 20', entry of 18' at 16' | C21 [P]. I repeated the calculation with arbitrary normalizations and representatives (new argument `stage_refs`): the entry is 0 | right |
| (H1), (H2), (H3) | [P] as in C21; [I] 25 nonzero entries, no node is a mark | right |
| count | n = 9, e = 9, g = 5, I = 5, p = 20; 13+1+5+3 = 22 and 15+5+5 = 25 | right |

The node of H2 is exactly x1, because I_x1(tf) = x1 I_x1(f) - I_x1(Jf). A mark has no multiplication row, so this is allowed. The text does not mention it.

## 4. The seed of order 9 [P]

*Reflected end.* For the classical opening with its endpoint, word defects of length <= 4 are 0 at 1' and 5', so they lie in <u,ru,r^2 u>. Those of length <= 3 are also killed by the weights, which leaves <u,ru>. Mixing 4' and 5' commutes with r. So the six actions hold with polynomials of the stated degrees. Stage 6' has six equations for five entries and its defect.

*Forward actions on stages 8 to 13.* Let V be one of the six input rows b, br, br^2, br^3, d, dr, and VA its target. For the input f and the target g, V(Af-g) = (VA)f - Vg. This contains only quadrature up to degree 7 and moments of d up to degree 5. Rows and targets are 0 on D. At the stages 1, 5, 6, 7 the actions hold by construction. So Af-g, restricted to stages 8 to 13, is killed by a regular 6 x 6 matrix.

*Words.* F_3 = <q_s, Cq_s> is 0 at the live stages. This needs the two early equations. F_4 is a multiple of t there, since A(Cq_s) = l t with the number l of the text. A row bu with |u| <= 4 is b p(r) + d s(r), deg p <= 4, deg s <= 2, and it is 0 on D. Split a word of length <= 8 into 4+4. Polynomial parts need degree 8 for b and degree 6 for d. The profile needs b r^j t = 0 for j <= 4 and d r^j t = 0 for j <= 2. All but j = 4 and j = 2 follow from the backward actions on c^3.

*Trees.* The stage vector of a forest with k vertices is kappa c^k + e_k. For k <= 7 each product of two errors has a factor with at most three vertices, so it is supported on D. Hence for k <= 7, e_k is in F_k plus words of length k-l applied to columns supported on D, 4 <= l <= k. For k = 8 there is also the product of two errors with four vertices each, which is a multiple of t^2 at the live stages. The rows bw, |w| <= 4, are 0 on D, the word conditions kill F_8, and b t^2 = 0 is the last equation. So the 2 + 3 + 3 equations suffice.

*Test* (`pred20_controls.log`): with one number set to 1e-20 and the other equations solved again,
- b r^4 t or d r^2 t: the seed fails at order 9, not at 8;
- b t^2: the seed fails at order 9, while the words still hold;
- T t^2, H1 t^2 or H2 t^2: the seed and all words still hold, and the dense rows fail exactly at the forests with 8 vertices;
- the moment d r^4: the seed fails at order 8 (lower orders were not logged).

## 5. Claim (B), statement by statement

| statement | how it is established | result |
|---|---|---|
| predictor at line 2 of the data, 14 equations: box 1e-115, contraction 1.0e-82 | the equations and the proof of C22, Sections 3 and 4, hold for every zero at which the listed numbers are nonzero. [I] at this zero | right |
| sJv is in G; J U(8) is in G | [X] `exact_opening.py` | right |
| first triple (orders 8, 9, 9) | [P]: n, n_z are 0 on G + <h>, n(sf) = n_z(f) on U(8). On Ju, Jv both sides are 0, so three equations remain. With the cubic relation on <u,v> the functionals (n_z - gamma n)((s-beta) .), n_z - gamma n, n_z - r n meet all conditions, for every r | right |
| after it U(8) = F, U(9) = G + <h> | [P] if r differs from gamma and the functionals are independent; [I] dimensions certified | right |
| second triple (orders 9, 10, 10) | [P]: the same with n = n' + tW_3, n_z = r n' + kW_3. n(sf) = n_z(f) on JF because sJf = J(sf) + J^2 f; on h by equations 6, 7; on G modulo JF by three linear equations. The third functional is (k-rt)W_3. [I] r - gamma and k - rt nonzero | right |
| after it U(9) = JF + <h> | [P]+[I] | right |
| W_2 | [P]: it is 0 on J^2 F and (s-y2)JF because the 2 x 2 determinant is 0 and one column is nonzero [I]; on h, sh, Jh by the choice of h | right |
| h is well defined | [P]: g satisfies the six conditions too, so their kernel in the eight-dimensional U(9) has dimension 2 [I] and contains g | right |
| W_1 = psi_1 J with node y1, W_0 = psi_0 with node y0 | [P]: items 3 to 5. For f_1 in the last kernel psi_0(Jf_1) = psi_1 J(sf_1) + psi_1 J^2 f_1 - x_1 psi_1 J f_1 = 0 | right |
| chain predecessors psi_k J, k <= 4 | [P]: W_k must contain psi_k J with a nonzero coefficient. The text does not say this. It follows from the test that stage 1, W_0..W_3, the functional of 20' and psi_1..psi_5 are independent on P_10 | right |
| psi_5 J, psi_6 J | [P]: item 1 and psi_4 not in T_4; then the full rank on P_10 | right |
| seven equations, x_1 and x_2 fixed: box 1e-85, contraction 4.2e-48, uniform in the marks | [I] | right |
| opening with swapped nodes and other hidden parameters | [X], as in (A) | right |
| no repeated node among the 15 new stages | [I]: the program divides by all differences | right |
| changed representatives of the functionals | [P]: rows of at least the same order may be added; [I] the coefficient of the new functional is nonzero | right |
| (H1), (H2), (H3) | [P]: rho_i(C-x_i) = rho_(i-1), rho_0 = row of psi_0 of order 10, rho_1..rho_6 of order 11; [I] 30 nonzero entries, no node is a mark | right |
| count | n = 11, e = 10, g = 6, I = 6, p = 23; 30 + (15+9+6) = 60 | right |

**Real algebraic coefficients** [P], both claims: each Krawczyk test gives a regular isolated zero of a system of rational equations over the previous field, with fixed rational numbers. The two triples of (B) and the opening need real square roots; the discriminants are positive [I].

## 6. Intervals that contain 0, and choices

- **Repair: `join21.lin`** skips a column when its pivot interval contains 0. This does not prove dependence (C21, C22). `ranks.py` logs all systems, 36 for (A) and 36 for (B). In every one the certified number of pivots equals the exact rank, (number of monomials) - dim U. So every minor gives the exact row. An assertion of these ranks in the programs would close the gap.
- `front20.predictor.row` has the same type of selection and no residual test. In all systems all available functionals are certified independent, so the weights are unique and exact.
- `predict22.row` asserts this.
- **The same function at the center and on the box.** `select` (minors), `pivots` and `max` choose by comparing intervals. Another choice on the box would be another function, and Krawczyk's test would prove nothing. The text does not discuss this. [I] In the tests with 13, 11, 14 and 7 equations all choices are the same in all evaluations.
- `adjoint23.kernel(M, 3)` in `build23.py` (five rows, rank 3): two rows are exactly 0 and `s bb` depends on the others, so the rank is at most 3 [P]; the minor is regular [I].
- Other kernels in `visible20`, `seed20`, `front20`, `adjoint23`: the rank is the number of rows, so nothing is dropped.
- `front20.stage` (`omit`) and `join21.stage` (`omit`): 0 by proof (Section 3).
- Thresholds 1e-80 (`polynomials`) and 1e-60 (`build23`): a vector is used only if its determinant is certified above the threshold. The first list must reach the exact dimension 8 (asserted); the second concerns only the representative.
- Comparisons with stored decimals, `audit20.py`, `predict22_audit.py` and the export are cross-checks. Existence does not use them. "Order exactly p" uses the exported enclosure; I confirm it with my own.

## 7. Own programs

Arithmetic: FLINT balls with gradients, 4000 bits, through `ballc.c` and `ballc.py`. No code is shared with the authors' interval libraries.
- `joint20.py`: 40 equations, the stage conditions themselves, with explicit elements of the kernels.
- `pred20.py`: 16 equations; predecessor rows from a fixed integer projection; quadratic conditions in the form r(Ac^3)^2 = nu(t^8)/16 (nu: functional of r).
- `p23.py`: the 17 equations of C22 (`p22.py`) at the other zero, in the new arithmetic.
- `adj23.py`: 38 equations, nothing eliminated.
- `second20.py`, `second23.py`: own stages. The join is written from the text of Theorem E (after `b22.py`).

| test | (A) | (B) |
|---|---|---|
| opening, all 1023 words, kernels 2, 5, 8 [X] | right | right |
| Krawczyk, marks and chain | 40 equations, box 1e-87, norm 2.1e-71; box 1e-400 passed | 38 equations, box 1e-85, norm 1.1e-64; box 1e-160 passed |
| Krawczyk, first part | 16 equations, box 1e-72, norm 2.0e-51; box 1e-300 passed | 17 equations, box 1e-100, norm 3.3e-67; box 1e-200 passed |
| my balls inside the authors' intervals, first part | marks 3 of 3, seed and endpoint 308 of 308, dense rows 198 of 198; A 448 of 484 (see below) | marks 4 of 4, A 900 of 900, dense rows 330 of 330 |
| smallest distance of two marks; node to mark; smallest abs rho | 0.0287; 0.0131; 1.2e-8 | 0.0489; 0.0106; 1.9e-9 |
| stage conditions on explicit kernels | in the 40 equations | [I] all nine stages, with the dimensions of U(8), U(9) |
| first part, all forests [N] | through 8 vertices <= 5.0e-563; 9 fails | through 10 vertices <= 1.9e-227; 11 fails |
| (H1), (H2), 200 random words [N]; control with one letter more | 7.7e-771; 9.3e-10 | 1.4e-197; 6.7e-9 |
| full tableau, all rooted trees by spans [N] | orders 1 to 20 <= 7.4e-541; order 21 fails | orders 1 to 23 <= 4.1e-180; order 24 fails |
| authors' text file read back [N] | orders 1 to 20 <= 6.6e-45; 21 fails | orders 1 to 23 <= 1.5e-39; 24 fails |
| `../tools/series_test_own.py` on that file [N] | <= 2.4e-67; order 21: 0.0069 or more | <= 8.1e-65; order 24: 2.2e-8 or more |
| authors' programs rerun in a scratch copy | same tableau, byte for byte | same tableau, byte for byte |

The 36 entries of (A) that are not inside the authors' intervals differ by at most 4.5e-97. They belong to the new stages. The functionals are matched to the 95-digit numbers of `gauges20.json` in other coordinates, so my representative is another one.
The span test samples products of basis elements by random integer combinations. It is a numerical test.

**Negative controls**, changes of 1e-40: Krawczyk's test fails for every shifted center (6, 4, 3, 6 cases for the systems with 40, 16, 17, 38 equations), for a number added to one equation (7, 8, 7, 11 cases), for each changed functional of the first part of (A), and for each changed mark of (B). It also fails if a mark of (B) is known only to 1e-75. A coefficient of a tableau changed by 1e-20: the span test fails at order 2.

## 8. Versions, files, what was not checked

SHA-1 (first 12 digits). In `cgpt/certify-17-20-23/`: visible20.py ef4584289119, seed20.py 860b642999a1, front20.py 7f17346cb62e, gauges20.py b8ccda78c377, gauges20.json 2b94eb8936cf, build20.py f2bdfab16096, audit20.py 66d2d273e9a8, export20.py f664cad114d4, predictor23.py e7c5a86e243f, adjoint23.py cf942cb8d4b3, build23.py 9020ece46fa9, export23.py d9a2785e76b2, search/solutions/s47_p20_cgpt.txt a546b4534052, search/solutions/s60_p23_cgpt.txt ac971b46b38e, README.md 0d68aab66157. In `cgpt/priority-work/`: join21.py 321abab62101, opening5.py 7d1afd01e4ee, predict22.py 89fe4296c2af, trees16.py d1ecbca896c5. Data: s20_47_e2_1.json fe4076bf1eff, s20_47_e2_1.first.json 2f5840c6e9c4, s20_47_e2_B.seed 6974d389dcff, g23_1.json 8af31ad52c69, q10B_sc.jsonl c85da8a34546.
chain21.py, join16.py, rank16.py, seed22.py, predict22_audit.py, refine.py, halves.py, iv.py, build28.py have the SHA-1 values of C21 and C22 where these are listed there. All 75 files of the two `cgpt` folders were unchanged between the start and the end of the check.
Compared with the versions checked in C21 and C22, join21.py, opening5.py and predict22.py only have new optional arguments; the defaults give the old programs. In trees16.py one function was split into two (for order 17); the parts used here are unchanged.

*Needed by the proofs and not in the repository* (from a log of every file that the programs open):
- not tracked, in `cgpt/certify-17-20-23/`: `visible20.py`, `seed20.py`, `front20.py`, `gauges20.json`, `build20.py`, `predictor23.py`, `build23.py`, and the text `README.md`;
- tracked, but the committed version lacks the new arguments: `cgpt/priority-work/join21.py`, `opening5.py`, `predict22.py`;
- for the export and the cross-checks: `audit20.py`, `export20.py`, `export23.py`, `search/solutions/s47_p20_cgpt.txt`, `search/solutions/s60_p23_cgpt.txt`; linked or useful: `gauges20.py` and the logs of orders 20 and 23. The text links to `cgpt/priority-work/README.md` and `order22-and-IIbeta.md`, which are not tracked; copies of the sections used are `../orders16_21_exact/PROOF.md` and `../order22_exact/PROOF.md`. `gauges20.py` needs `realization/moderate/explicit20b/first8s.py`, which is not tracked. The proof needs only the numbers in `gauges20.json`, which may be any rational numbers for which the tests pass.

Not checked: order 17; the lower bounds 39 and 47; the 19-stage seed of order 12 beyond a rerun [Q, C22]; the proofs of Theorem E, of C21 and C22 beyond the steps named above [Q]; FLINT and sympy. My programs share the starting values, the fixed numbers, the exact opening and, for (B), the enclosure of the seed with the authors' programs. The parametrization of the seed in `pred20.py` follows the text; only its solution steps are different.

## 9. Files and commands

`sh run.sh COPY WORK LOGS` runs everything. COPY is a scratch copy of the repository, because the authors' programs write files. All runs use one core.
`opening.py`: opening, stages, join. `dump.py`: writes the exact openings. `exact_opening.py`: after `open21.py`. `ranks.py`: Section 6. `readback.py`: text files. Logs: `logs/`.
