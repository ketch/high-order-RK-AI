# Independent check of `writeup/proof/short_proofs.tex`

Date: 2026-12-07. File checked: 512 lines, md5 d681dd15c373a00f1a04009ee5826bfa. It compiles without warnings (10 pages). Labels: [P] re-derived by hand; [X] exact computation in characteristic 0; [F], [M], [N] as in `CHECK_ORDER11.md`.

## Verdict

**All theorems are correct, and every proof is correct after small additions to the text. I found no wrong step and no wrong formula.** Order 10 is, as the document says, not proved in it: its last step is the computation in `cat10_theory/NOTES.md`, which I did not redo here.
Corrections 1-4 below concern mathematical statements that are imprecise as written; the others help the reader.

## 1. Step table

| Item | Status | Remarks |
|---|---|---|
| Examples, J, J*, pairing (eq. pair) | correct [P],[X] | correction 2 |
| Lemma min (fewest stages) | correct [P] | correction 5 |
| Lemma sep | correct [P] | columns: lengths k+(k-1) <= p-1; rows: 2k <= p-1 |
| Lemma growth | correct [P] | range: b kills F_j for j <= p-1, and F_{j+1} with j+1 <= p-1. Rows: (1-t)^2 - 2J*(1-t) = 0 and bY eta = 1/2. No separation needed |
| Lemma end (a)-(c) | correct [P] | (c) uses q+q <= p-1 |
| Count; p = 5, 6, 7 give 6, 7, 9; p = 8, 9, 10 give 10, 12, 13 | correct [P] | p = 2q uses F^_{q-1} with q-1 >= 1 |
| Table of vectors | numbers correct: 4+2, 6+1, 6+3 | correction 8 |
| Reflection | correct [P] | correction 6 |
| Lemma prefix | correct [P]; [F] every prefix | correction 1 |
| Opening, Step 1 | correct [P] | i = 1, 2; columns in F_4; (0,t^{i+1}) in S_3, and 6 <= p |
| Opening, Step 2 | correct [P] | eq. nu with j = 4, k = 1,2,3 is in range |
| Opening, Step 3 | correct [P] | eq. two: j = 4 at k+1 = 2,3 and j = 3 at k = 1,2; both in range |
| Opening, Step 4 | correct [P] | k! a_k : 1, 2c/3, c^2/2, proportional to c^2/2, c^3/3, c^4/4 |
| Opening, Corollary g, Six stages on methods | confirmed [M],[N] | five data with dim F_4 = 3, `short_proofs_check.py` |
| Corollary g | correct [P] | correction 7 |
| Order 8 | correct [P],[X] | lengths 3+4 = 7. One side of the reflection is enough: c is eliminated because the cubic must equal pi_3. Groebner basis over Q: no c, c' |
| Six stages | correct [P] | 1 <= k <= 4 uses defects of degree <= 5 and u_4 C^k eta = c^k, k <= 4. No condition on p beyond Opening |
| Order 9, Step 1 | correct [P] | lengths 3+5 = 8; omega = 0 already follows from k = 1..4 |
| Order 9, Step 2, eq. square | correct [P],[X] | lengths 3+2+3 = 8; boundary terms vanish by sigma(1) = 0 and J(theta^2)(0) = 0 |
| Order 9, Step 3 | correct [P],[X] | both quartic systems have the unit ideal over Q (independent of the elimination); all displayed formulas, 168X^2-49X+3, 231X^2-68X+1, 4448 confirmed |
| Remark on characteristic 139 | the file exists; result taken from `checks/order9/CHECK_ORDER9.md` | not rerun here |
| A fifth defect | correct [P] | growth at j = 4 needs p >= 6 |
| Order 10, the count and dim F_4 <= 3 | correct [P] | lengths 5+4 = 9; the same for the reflection |
| Order 10, last step | quoted | correction 9 |
| Section 9, p = 2q and p = 2q+1, three cases | correct [P] | same conclusion as `order11/PROOF.md` for m = 0, c = A1 |
| Section 9, lemma for h != 0 | correct [P]; index ranges in Section 2 below | [M],[N] on three rows bA; [F] `closure.cpp` |
| Remarks | triangular example correct; list of uses of "C diagonal" incomplete | correction 3 |
| Statement "verified in Lean", attributions | not checked | |

## 2. Section 9: every index range of "all indices lowered by one" [P]

| Step | Range needed | Available |
|---|---|---|
| dim F_4 >= 4, dim F_j = j | growth for rows with h != 0, j = 1..3 | 1 <= j <= p-2 |
| (a) r = 1 | uA = 0 and u(D-d_1) = 0 by triangularity; Az-Dz in F_1 | yes |
| (a) r = 2,3,4 | uA, u(D-d_r) on stages 1..r-1, orthogonal to F_{r-1}; F_1 in F_r | yes |
| u_j, j = 1,2,3 | j+1 stages against dim F_j = j; last entry nonzero by (a) with r = j | yes |
| (b) j = 2,3 | u_jA on stages 1..j, orthogonal to F_{j-1}; target u_{j-1} = u_1, u_2 | yes |
| (b) moments | (k+1)AD^kz - D^{k+1}z in F_{k+1}, 0 <= k <= j-1; k = 0 is Az-Dz | yes. No stage is ignored, so k = 0 is allowed |
| (c) | y_0, y_1, y_2 in S_2; i = 0,1; columns in F_3, zero on stages 1,2,3; (0,t^{i+1}) in S_2 | F_3 is determined by stages 1..3 since dim F_3 = 3; separation for rows, 4 <= p-1 |
| (d) | alpha_2 = 0: a_1 = a_2 = 0. alpha_3 = 0: j = 3, k = 1,2, then k = 0 | yes |
| (e) | j = 3 at k+1 = 1,2; j = 2 at k = 0,1 | yes. a_0 != 0 and d != 0 as in Step 4 |
| (f) | vA, v(D-d_5) on stages 1..4, orthogonal to F_3; n_{k+1} for 0 <= k <= 3; consecutive k = 1,2 | yes |
| (f), last line | vA = 0, vD = d_5 v, and v(Az-Dz) = 0 | F_1 in F_4 |

The proof of (a)-(f) uses dim F_j = j only for j <= 3. It holds for every weight (1-t)^m with m+k in place of k (checked by hand). The rows bA of Stepanov's, Zhang's and the (11,18) method (m = 1, dimensions 1,2,3,5) confirm (a), (e), (f).

## 3. Corrections with replacement text

**1. Lemma prefix, proof.** "uA = 0" holds only at stages 2, 3, ...; uA can have an entry at stage 1, where eta is not zero. The conclusion is right because A eta = C eta, but this is not said, and the same sentence is cited again in Opening, Step 2, and in Six stages. Replace "From $2AC\eta-C^2\eta\in F_2$ ... The consequences follow." by:

> Here $uC=c_ru$ holds at all stages, because $C$ is diagonal and $u$ has no entry at stage~1; the row $uA$ may still have an entry at stage~1. From $2AC\eta-C^2\eta\in F_2$, and since $C\eta$ vanishes at stage 1, we get $0=2uAC\eta=uC^2\eta=c_r\,uC\eta$. If $c_r=0$, then $uC=0$; so $uC\eta=0$ in any case, and $uA\eta=uC\eta=0$. Any other word of positive length is $Aw'\eta$ or $Cw'\eta$ with $|w'|\ge1$. Since $w'\eta$ vanishes at stage~1, $uAw'\eta=0$ and $uCw'\eta=c_r\,uw'\eta$. By induction on the length $u$ annihilates all words of positive length, and $u=0$ by $(*)$. The consequences follow.

Also, at the start of the proof, replace "by \cref{lem:min} they end with all of $\K^{r-1}$" by:

> by \cref{lem:min} they end with all of $\K^{r-1}$, because all words of positive length vanish at stage~1 and, together with $\eta$, span $\K^n$

**2. After eq. (pair).** "This is all we use from the order conditions" follows the orthogonality statement, but the proofs also use the values in (pair) (Lemmas sep, end; orders 8, 9). Moreover a column can have more than one polynomial when k is large (S_5 at order 9 is used in eq. square). Replace the sentence by:

> Equation \eqref{eq:pair} is all we use from the order conditions. (``$x$ has polynomial $P$'' always refers to a pair $(x,P)\in S_l$. For large $l$ a column may have several polynomials; \eqref{eq:pair} holds for each of them.)

**3. Remarks, first paragraph.** A fourth use is missing: if C were only triangular, uC could have an entry at stage 1 and Lemma prefix would fail (this happens over finite fields, `closure.cpp`). Replace "The diagonal form of $C$ is used in three ways: ... force a coefficient to vanish." by:

> The diagonal form of $C$ is used in four ways: to choose a basis of eigenvectors (\cref{lem:min}); through the matrix $C^+$ (\cref{lem:growth} and Step 1 of \cref{lem:opening}); in \cref{lem:prefix} and after it, where a row without entry at stage 1 keeps this property when multiplied by $C$; and in \eqref{eq:diag}, where equal nodes force a coefficient to vanish.

**4. Introduction, "The idea", last sentence.** It describes orders 8-10 only. Replace "For larger $p$ the count is tight only if ..." to the end by:

> For $p=8,9,10$ the count is one or two stages too low. It can be tight only if the first stages and the last stages have a special form, and we then find a row on the early stages and a column on the late stages whose product has two different values. (At order 8 the row alone is enough.) The same analysis of the first stages gives one more defect from degree five on, and for $p\ge11$ the count with this defect, for columns and rows, suffices.

**5. Lemma min, proof.** Replace "In this basis $A$ is again strictly lower triangular and $C$ diagonal, so" by:

> Order this basis by the first nonzero stage. Then $A$ is again strictly lower triangular and $C$ diagonal, and $A\eta=C\eta$ still holds, so

and "with the fewest possible stages $n$" by "with the fewest possible stages $n$ among all generalized tableaux of order $p$ over $\K$; a method with $s$ stages then has $s\ge n$".

**6. Reflection.** "every statement proved for the method also holds for its reflection" needs that the reflection satisfies h = 0 too. After "and $n$ is still minimal." add:

> The reflected method also satisfies $h=0$, because this is the transpose of $A\eta=C\eta$. A polynomial $P(t)$ of the reflected method is the weight $P(1-t)$ of the original one.

**7. Corollary g, proof.** Replace "Since $x$ vanishes on the stages of $u_3$ and $u_4$, $0=u_3x=\int_0^cg$ and $0=u_4x=g(c)$." by:

> The column $x-g(C)\eta$ lies in $F_3\subseteq F_4$, so $u_3$ and $u_4$ annihilate it. Since $x$ vanishes on the stages of $u_3$ and $u_4$, \cref{lem:opening} gives $0=u_3x=\int_0^cg$ and $0=u_4x=g(c)$.

**8. Table in Section 3.** e_n is a column but is listed under "rows". Replace the sentence before the table by:

> It is worth seeing which vectors take up the room (written for $\eta=\one$, with the smallest possible numbers of defects). The columns listed are independent, and the row defects are orthogonal to them. If $h=0$, there is one row defect less, but the row defects are also orthogonal to the further column $e_n$.

**9. Order 10.** Replace "They depend also on $c_6$ and $c_9$ and on one free coefficient each." by:

> Up to a factor, the polynomial of the column depends on $c$, $c_6$ and one free coefficient, and the weight of the row on $c'$, $c_9$ and one free coefficient.

It may be added that `NOTES.md` treats further openings (its cases G2-G5), which Lemma Opening excludes, so only its cases (G1, X1) are needed.

**10. Section 5, convention.** After "are meant at these stages." add:

> This loses nothing, since these rows are applied only to columns that vanish at stage 1. Rows determined by orthogonality conditions are unique only up to a nonzero factor, which we fix when convenient.

**11. Opening, proof.** "It exists since $\dim F_j=j-1$, and it is unique with nonzero entry" -> "It exists since $\dim F_j=j-1$ (and $n\ge10$ by \cref{thm:count}); it is unique up to a factor, with nonzero entry". In Step 3, "then $a_1=a_2=0$." -> "then $a_1=a_2=0$, contradicting Step 1."

**12. Order 9, Step 1.** "if a multiple of $e_1^T$ had weight" -> "if a nonzero multiple of $e_1^T$ were in $\hE_3$, with weight". In Step 3, case $c_6=c_7$: "are orthogonal to $\PP_2$, so they are equal" -> "are orthogonal to $\PP_2$ and vanish at $c$, so they are equal".

**13. Lemma for h != 0.** In (c), after "although its polynomial is $t^{i+1}$" add ", contradicting \cref{lem:sep} for rows ($2\cdot2\le p-1$)". In (f), "and $v=0$ as in (a)" -> "and $v=0$ as in (a), since $Az-Dz\in F_1\subseteq F_4$". After "with $A\mapsto J$, $D\mapsto t$" add "(this $t$ is $1-t$ in the old variable)".

**14. Section 1.** "Methods with these numbers of stages are known for $p\le 11$" has no references. They are needed, at least for orders 9, 10 and 11.

## 4. Where a Runge-Kutta expert would get lost

- **Generalized tableaux.** The reason for arbitrary eta appears before the reader has seen the reflection. One sentence helps: for b with nonzero entries the reflection is an ordinary tableau after scaling the stages by b_i.
- **Two meanings of "row".** Output-type rows bw (with a weight) and rows on the first stages orthogonal to defects (with moments). They meet only in orders 8 and 9, where v = kappa u_4. Announce this in Section 5.
- **Lemma prefix** in familiar terms: for r = 2, F_2 is spanned by Ac - c^2/2, and the lemma says that its entry at stage 2, -c_2^2/2, is not zero. This example would make the induction readable.
- **Step 1 of Opening** is the least familiar argument. Say first what it does: two adjacent zero moments would give a column that starts too late, and nilpotence kills it.
- **Section 9 renames A^T to A and reuses F_k, u_j, a_k.** Use other letters, or repeat in the text that these belong to the rows of the original method.
- The name h for D(1) is good; "end column" should be tied at once to c_s = 1 at the last stage.

## 5. Command

`python3 short_proofs_check.py` (seconds; log `logs/short_proofs.log`): all displayed algebra of Sections 6 and 7, and Lemmas prefix, Opening, Six stages, Corollary g and the lemma for h != 0 on stored methods.
None of the methods of order >= 8 that I tested has h != 0 with the unweighted row b, so that lemma was tested on the rows bA (weight 1-t) and over finite fields.
