# Second check of `writeup/proof/short_proofs.tex`

Date: 2026-12-07. File checked: 660 lines, md5 9f707f1470329c694af67af2e66842f3, i.e. with the new subsection "The idea". It compiles without warnings or overfull lines (15 pages). Labels: [P] re-derived by hand; [X] exact over Q; [F] over a finite field; [M] modulo a large prime; [N] numerical.
The previous check is `realization/checks/order11/CHECK_SHORT_PROOFS.md`.

## Verdict

- **Section 8 (order 10 over the reals) is correct and complete.** Every step was re-derived; every formula is verified by `algebra.py`. Corrections 5-11 add reasons; none repairs an error.
- **The other new or changed parts (empty word, prefix lemma, remark after order 10) are correct.**
- **The subsection "The idea" has two statements that are not true as written** (corrections 1 and 4) and two that are imprecise at order 10 (corrections 2 and 3). The theorems are not affected.

## 1. "The idea", statement by statement

| Statement | Status |
|---|---|
| Table calculus/method; bAc = 1/6; "at most p-1 multiplications and integrations before the last integral" | true: words with length <= p-1 |
| Stage 2 gives 0 instead of c_2^2/2; d != 0; c_2 = 0 means that stage 2 repeats stage 1 | true (a_21 = c_2) |
| bd = bCd = bAd = 0 "and so on" | true for at most p-3 further operations; "in any allowed way" covers this |
| "The same happens from the other end"; the difference of bA and b(I-C) is a row defect orthogonal to many columns | **misleading:** unlike d, this difference h can be zero. It is zero for a method with D(1), and it is zero in the tight cases of orders 8-10. Correction 1 |
| Columns + rows <= s | true |
| Order 5: 1, c, c^2, d independent; always two row defects, or one and one more column | true: dim E_2 = 4, and dim F^_2 >= 2, or h = 0, dim F^_2 >= 1 and e_n not in E_2, F^_2 e_n = 0. Lengths 2+2 = 4 |
| "This is the whole proof for orders 5, 6 and 7" | true |
| p -> p+2: one more power, one more column defect, one more row defect, three stages | true for the count: 3q-2 for p = 2q, 3q for p = 2q+1 |
| "falls short by one or two stages" at 8, 9, 10 | true: 10, 12, 13 against 11, 13, 15 |
| With as many stages as the count allows, the first four stages act like a classical method of order four on [0,c], and stages 4, 5 have time c | true: u_3 integrates all words of length 1, 2, 3 exactly over [0,c]. But at order 10 the count allows 13, which the fifth defect excludes at once; the proof works with 14. Correction 3 |
| "The conditions look the same when the step is read backwards" | true only if bA = b(I-C). Tightness of the count gives this at orders 8 and 10; order 9 needs the extra argument in its Step 1. Correction 2 |
| Order 9: two shared stages; A^2 moves x out of reach of v; value is minus the integral of a square | true (over the reals) |
| "Orders 8 and 10 are variations on this argument" | imprecise: neither ends with one number that has two values. Correction 3 |
| p >= 11: "always one more defect than the simple argument gives, ... for the columns and for the rows" | **false for the rows as stated.** True for the columns. For the rows it holds if h = 0, or if h != 0 and there is no end column. If h != 0 and there is an end column, or for even p with h != 0, the proof does not obtain an extra row defect beyond dim F^_k >= k; the room comes from the end column or from h itself. Correction 4 |

## 2. Section 8 and the other changed parts

| Item | Status | Remarks |
|---|---|---|
| Section 1, rest; table | correct | |
| Empty word (after eq. cat) | correct [P] | changing b_1 affects only the empty word, since w1 vanishes at stage 1 for nonempty w; A and c are unchanged |
| Lemma prefix, new proof | correct [P] | the length bound in (*) is no longer needed: correction 12 |
| Corollary "A fifth defect", eq. fourteen | correct [P] | Theorem count with q = 5; n >= dim E_5 + dim F^_4, lengths 5+4 = 9 |
| Equality at 14: h = 0, dim F^_4 = 3, dim F_4 = 3 | correct [P],[F] | second statement: the same count for the reflection |
| Step 1: x, v | correct [P],[X],[F],[N] | dim E_3 = dim E^_3 = 6 |
| N > 0, E > 0 | correct [P] | correction 6 |
| Step 2, eq. noshort | correct [P],[F] | weight in P_4, moments t^1..t^5: still enough. Correction 7 |
| Step 2, V_0 | correct [P],[X] | V_0 is a nonzero row because independent weights give independent rows (2*4 <= p-1). Dependence of the two weights would need c' = 1 |
| Step 2, commutator, path, c_6 = c_7 without the Claim | correct [P],[F],[N] | E != 0 gives x_6, a_76 != 0 at once, so the Claim of PROOF.md is not needed. Reflection maps (6,7) to (9,8). Correction 8 |
| Supports of X and V | correct [P] | first place where diagonal C matters at stages 6..9; it fails for the relaxed solutions [N] |
| Step 3, eq. quintics | correct [P],[X] | V(C-a) has length 5; x, Cx, Ax have length <= 4 |
| Step 4, eq. ba | correct [P],[X] | |
| Step 5 | correct [P],[X] | corrections 9, 10 |
| Step 6 | correct [P],[X] | here q = m^2 is real, so the real root of the cubic is the only candidate and no embedding is needed. All bounds hold: R <= 0.475/0.5725 < 0.83, 0.49*0.83^2 < 0.34, 0.35/0.57 > 0.61 |
| Figure 2 | correct | v on 1..9, x on 6..14, V on 1..7, X on 8..14. In Step 5 and later only V and X of the caption are used |
| Remark after order 10 | correct | 13 >= 13, 14 >= 14, ceil(3p/2) >= p+4 for p >= 11 (indeed for p >= 7) |
| Section 9, Remarks, "Why the next stage escapes" | read for consistency; correct | Stepanov: dim F_4 = 4, dim F^_4 = 3 [M] |

**Can an expert in Runge-Kutta methods follow Section 8 with only this document?** Yes, with corrections 5-10. Every lemma that is used is in the document. The two places where such a reader would stop are tJ - Jt = J^2, which is introduced only in the part of order 9 that a reader interested in real methods is told to skip, and the field automorphism in Step 5 (correction 10 says what it does).

## 3. Corrections with replacement text

**1. The idea, row defects.** Replace "Their difference is a \emph{row defect}, which must be orthogonal to many columns." by:

> Their difference is a \emph{row defect}, which must be orthogonal to many columns. This first row defect may be zero, for instance for the known methods of orders $10$ and $11$. But then the last stage belongs to the time $1$, and this provides one more independent column instead.

**2. The idea, reading backwards.** Replace "The conditions look the same when the step is read backwards from $t=1$ to $t=0$, so the method must end in the mirror image of such a beginning." by:

> One also finds that the first row defect is zero, $bA=b(I-C)$. Then the conditions look the same when the step is read backwards from $t=1$ to $t=0$, so the method must end in the mirror image of such a beginning.

**3. The idea, orders 8 and 10.** Replace "Orders $8$ and $10$ are variations on this argument." by:

> At order $8$ the row $v$ alone is enough: the conditions on it determine a cubic polynomial, and two of its roots would have to satisfy a relation that they do not. At order $10$ the special beginning first produces one more defect, which raises the count from $13$ to $14$. If there are exactly $14$ stages, the same row and column share four stages, and the order conditions give equations for the times of the middle stages that have no solution.

**4. The idea, p >= 11.** Replace "The analysis of the first stages shows that there is always one more defect than the simple argument gives, from degree five on, for the columns and for the rows, and with it the count gives $\lceil\frac32p\rceil$." by:

> The analysis of the first stages shows that, from degree five on, there is always one more column defect than the simple argument gives. The other end of the method also takes up at least one more dimension than in the simple count, either by one more row defect or by one more column. With these two the count gives $\lceil\frac32p\rceil$.

**5. Before Step 1 of order 10.** Replace "The proof for other fields of characteristic $0$ has the same beginning and two more cases at the end; see \texttt{realization/order10\_short/PROOF.md}." by:

> Over other fields of characteristic $0$ the number $E$ below can be zero, so that $a_{76}=0$ or $a_{98}=0$ is possible. See \texttt{realization/order10\_short/PROOF.md} for these further cases.

**6. Step 1.** After the display of N and E add:

> Both are positive for all real $c$ and $c'$, because $\sigma^2$, $\vartheta^2$ and $J\vartheta^2$ are nonnegative on $[0,1]$ and zero at finitely many points only.

**7. Step 2, eq. noshort.** Replace "and then it is zero as in Step 1 at order 9." by:

> and then it is zero as in Step 1 at order 9. (Its weight is now in $\PP_4$, and the conditions $\ang{\omega t^k}=0$ for $1\le k\le5$ are still enough.)

**8. Step 2, commutator.** Replace "Now use $tJ-Jt=J^2$ as at order 9. Since $4+2+3=9$, $V_0(CA-AC-A^2)x=0$." by:

> Integration by parts gives $t\,Jf-J(tf)=J^2f$ for every polynomial $f$. So $(CA-AC-A^2)x$ has polynomial zero, and since $4+2+3=9$, $V_0(CA-AC-A^2)x=0$.

and "and only one term is left:" by:

> and since $V_0$ ends at stage $7$ and $x$ begins at stage $6$, only one term is left:

**9. Step 5, degree 8.** Replace "$r_1^2$ nor $r_2^2$ is a square in $\mathbb Q(\sqrt7)$, since their norm is $\frac1{21}$, and their product $\frac1{21}$ is not a square there either." by:

> $r_1^2$ nor $r_2^2$ is a square in $\mathbb Q(\sqrt7)$, since their norm $\frac1{21}$ is not a square in $\mathbb Q$, and their product $\frac1{21}$ is not a square in $\mathbb Q(\sqrt7)$, since neither $21$ nor $7\cdot21$ is a square in $\mathbb Q$.

**10. Step 5, end.** Replace "so both terms are positive. This is a contradiction." by:

> so both terms are positive by Step 1. This is a contradiction. (In other words, if \eqref{eq:ba} held for one assignment of the nodes, it would also hold with $a$ and $b$ exchanged (and possibly $c$ and $c'$), where the left side has the opposite sign and the right side is still positive.)

**11. New remark after the order-10 proof** (optional, parallel to the one at order 9):

> \begin{remark}
> Characteristic $0$ is needed here too. Over the fields with $13$, $73$, $463$ and $1231$ elements there are tableaux with $14$ stages that satisfy all caterpillar conditions of order $10$ (\texttt{realization/checks/order10\_short/}). The one over the field with $73$ elements satisfies every equation of Steps 1 to 4 and belongs to the case of Step 6.
> \end{remark}

**12. Lemma prefix, proof** (optional simplification). The proof now shows that u annihilates all words of positive length, so the bound on their length is not used. Replace "The spans of the words of length $1,\dots,k$ on these stages begin with the multiples of $C\eta=A\eta$ and grow strictly with $k$ until they are constant. So words of length at most $r-1$ suffice. $(*)$" by "$(*)$". The later references "As in the proof of \cref{lem:prefix}" stay valid.

## 4. Scripts

`algebra.py` (all displayed formulas of Section 8), `systems.py` (its final system, case (P) and (P'), from the supports), `steps.py` (Steps 1-4 on the F_73 tableau and the F_251, F_563, F_73369 data; Steps 1-2 on the relaxed solutions; the statements that apply to Zhang's and Stepanov's methods).
Commands and logs: `CHECK_ORDER10_SHORT.md`, Section 6. The document was compiled in a scratch directory with `pdflatex short_proofs.tex`, twice.

**Not checked:** attributions and the statement on Lean; the text of Sections 3-7 and 9 was read for consistency, not checked again in detail, apart from the opening lemmas, which Section 8 uses and which I re-derived.
