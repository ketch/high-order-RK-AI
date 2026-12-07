# Check of "Methods with few stages" (`sec:upper`) in `writeup/proof/short_proofs.tex`

Date: 2026-12-08. Version of 01:14, lines 1156-1391 (copy: `tmp/copy.tex`; unchanged at the end of the check). Check by the AI agent who wrote the earlier proof in `../nonlinear/CHECK.md`, so it is independent of the LaTeX text but not of the argument. [P]: rederived by hand; [X]: exact, modulo the prime in `../nonlinear/build.py`.

## Verdict

**The proof of Theorem `thm:upper` is correct and self-contained [P].** No mathematical error. Four places need a correction of the wording (A), the first because a letter has two meanings in one formula. The places in B are correct but leave a step to the reader. The file compiles without warnings.

## A. Corrections

1. *Line 1292.* `\psi_n(J^lq\,f)`, `l+\deg q\le n-i`: here q is a polynomial, but in this lemma q is the starting degree. Write `\psi_n(J^lQ\,f)` for polynomials Q with `l+\deg Q\le n-i`. (Same letter in line 1179, next to the order q of line 1177; there too Q is better.)
2. *Lines 1189, 1198.* e_s and v_s depend on f, but the rows must not. Add after line 1189: "Here and below, O(h^m) is meant for all f in all dimensions, and v_s is the largest number that is valid for all f."
3. *Lines 1322, 1336, 1359: rational coefficients.* The theorem claims them, but `lem:dense` and `lem:endpoint` do not state them. Add "with rational coefficients" in line 1322, and in line 1359 "All its coefficients can be chosen rational if those of the given method and of Y are."
4. *Line 1390 (last remark).* The claim on the constant is right, but "throughout" and "the same bounds" are not precise: in the linear sense `lem:dense` is not used at all, and the counts differ in the terms of order p. Proposed: "For linear problems y'=M(t)y, `lem:dense` is not needed: `lem:pipe` in the linear sense, with q=0 and N=n-1, gives dense order n directly. With `lem:endpoint` this leads to the same leading term (2/3)p^{3/2}. So our upper bounds for the caterpillar conditions and for all rooted trees have the same leading term, and we do not know whether the smallest numbers of stages differ at large orders."

## B. Unclear places, with proposed wording

1. *Line 1204.* Add: "A row keeps its order and functional when stages are added (its new entries are zero)." This is used in every step of `lem:pipe`.
2. *Line 1276.* "or q if this is larger" is ambiguous. Write f_n = max(q, #{i>=1: i+rho_i-1<=n}), and add "so f_{n-1}<=N-1 for n<=H" (needed in line 1285: the first stage of a layer has order f_{n-1}+1 <= N).
3. *Line 1292.* "for generic nu" needs: "psi_n(t^d) is a nonzero multiple of nu(t^{d+H-n}), so psi_n is generic if nu is. These conditions do not involve the nodes, so nu can be fixed first."
4. *Lines 1294, 1297.* "is not zero at all stages" can be read as "is zero at some stage". Write "has a nonzero entry at every stage of the layer", and in 1294 "has nonzero entries at the new stage and wherever a has".
5. *Line 1300.* Add "for generic nu" after z = psi_1(t)/x_1 != 0. Also say that r_i and z_i are given by formulas that do not divide by z_i, so they are defined for every theta.
6. *Line 1325.* Why is the node of U_s = Y(x_s) equal to x_s? "For constant f, the definition gives sum_i b_i(t) = t." Also "D(2)=2" (line 1327): "for n=2 take one more stage with c_2 != 0 and the row (k_2-k_1)/c_2". Say that q >= 1 and q < N <= 2q+1 for n >= 3.
7. *Line 1344.* (b) is (b) of `lem:pipe`. Replace "As l<=n, this implies G=0" by "Since l<=n, we may take Q(t)=G(1-t), and <tQ^2>=0 gives G=0" (over Q; for other fields the pairing is nondegenerate because it is so over Q). Add at the end: "There are finitely many s, so one choice of the x_i and of sigma serves all of them."
8. *Line 1346.* The words in 1-C^ are combinations of words in C^ that are not longer; one clause is enough. The assumption h=0 of `sec:reflect` is not needed here.
9. *Line 1361.* "all W_s are O(h^{n+1})": add "(by induction on s)".
10. *Line 1177.* "saves about half of the work": true only for the last step (leading terms 0.33 instead of 0.61 times p^{3/2}). Write "saves nearly half of the work of the last step".
11. *Line 1175.* "The coefficients are large, so ... of theoretical interest only" is more than we know. Write "In our examples the coefficients are large; we have not tried to reduce them."
12. *Section 1* (lines 35-53) announces only lower bounds. Add a sentence on `sec:upper`. Moenius's constant 4/3 could be named in line 1057 or 1164.

**Letters.** Clashes inside one proof: q (A1); in `lem:endpoint` G is a polynomial (1344) and a column (1357), and Q is any polynomial (1344, 1346) and the series of the Q_m (1365). Use g_s for the first G and R for the general polynomial. Harmless: f (right-hand side, polynomial, f_n); row a and entries a_si; D, epsilon, beta, iota in different proofs; Y as a letter of words in Section 1.

## C. Line by line [P]

| Part | Verdict |
|---|---|
| Definition, `eq:krow` | correct; valuations j+2 in all three parts |
| `lem:add` | correct in both senses: node (sum xz, divided by z), r1 = nu(1), rA = g, r(C-x) = -a; (R2) from order j-1 of a at d-1; (R3) from the hypothesis on a |
| `lem:many` | correct; T(m+1) >= D is what is needed for the mu_s; the minimizing tau is unique. [X]: D = 1..28, smallest m spans, m-1 does not |
| `lem:pipe` | correct: layers, orders min(i,N), degrees n-i-u, D = i and m = n-i, free stages, count. a -> a - theta*eps gives r' = +eps, and the sign of z_i' is right [X: layers of 1 to 6 stages] |
| `lem:dense` | correct: (q+1) + (N-1) + (N-q) = 2n-2 <= 2n-1; total 4n + n/2 + 2 |
| `lem:endpoint` | correct. `eq:back` [X]: all words of length <= l, l = 0..5, deg Q = l+3; false at length l+1. Word lengths p-m-1 <= l and (p-m-1)+1+(m-n-2) = l |
| Final proof | correct: n, l+1 <= p/2; (11/2)n + 2 + (5/2)l <= 4p - 1/2; p = 3 has 3 stages |
| Table | correct: 90, 253, 932, 24347 from the formulas; built and tested up to p = 100 in `../nonlinear/`. Lower bounds agree with the earlier tables (5q-11 = 39, 89; 267, 7487) |
| Last remark | constant correct. [X]: the linear variant has caterpillar order exactly p for p = 5..12 |

Command: `python3 test_text.py` (under 1 s). Not checked: the rest of the document, except the statements used here.
