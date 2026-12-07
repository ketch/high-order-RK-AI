# Check of "A stronger bound from order 12 on" in `writeup/proof/short_proofs.tex`

Date: 2026-12-07. Checked by an AI agent that did not write the section. The LaTeX text was read first as a self-contained proof;
`realization/growth/PROOF.md` and its check were read afterwards. The file was being edited during the check. Line numbers (L) refer to the
version with 1012 lines, in which the row side of Section 2 is written with the residuals b mu-hat_j; its new text was checked too.

## Verdict

**The proof in the section is correct and complete**, given the early sections, and agrees with PROOF.md. One sentence of the overview (L828) is
false as written; the proof does not use it. Both tables are correct. All references resolve, the file compiles, and nothing refers to the removed sections.

## What was checked (by hand unless a script is named)

| Part | Result |
|---|---|
| Tables in Sections 1 and 10; final count | correct (`check.py`, count for p = 11..199) |
| Situation (ii) | T is lower triangular and commutes with C; column j of T^{-1}AT is zero; n, dimensions, h != 0 and lem:min are kept |
| Transposed tableau | F_k is the transpose of F-hat_k also for the new definition of F-hat_k; d_1 = 0, z_1 = b_n != 0 in (ii) |
| eq:resid, first stage | correct; in (iii) d_1 = 0 cannot occur, since e_n would be an end column |
| Facts (a)-(d) | correct for the stated ranges; (d) needs 6 <= p-1 (rows) and 6 <= p (columns), true since p >= 10 |
| lem:onestep, example after it | correct; (a) needs k <= p-1, (b) needs k >= 2 |
| lem:two, existence of r_1..r_4, eq:ladder, eq:shift | correct for 1 <= j <= k |
| Steps 1-5 | correct; index ranges and divisors checked; eq:quad, eq:three (also j = 1), eq:cubic by `check.py` |
| Text after lem:two (derivative, Jordan block) | correct; nu_1(r_4) = 1 for lambda = 1 also fits f'(xi) |
| Theorem | k <= q-1 <= p-5; lem:sep needs 2q <= p; lem:end(c) needs 2q <= p-1; all satisfied |
| Remark after the theorem | dim F_6 = 7 for the four stored tableaux over F_13, F_73, F_463, F_1231 (exact, `check.py`, own code, all words checked) |
| "The idea", last paragraph | right in substance; see 2 |
| Remarks, first paragraph | correct; the list of places is incomplete, see 8 |
| Early sections used here (lem:min to cor:g, lem:six, cor:surplus, lem:typezero) | no mathematical error found |

## Corrections

1. **L828 (error):** "for each of the next stages, there is a row that ends there and is orthogonal to F_{k+1}. ... the first four of these rows".
   The first row r_1 is orthogonal to F_k only. No nonzero row ending at stage m+1 is orthogonal to F_{k+1}, which takes all values up to m+1. Proposed:
   "Therefore there are four rows that end at the next four stages, one at each; the first is orthogonal to $F_k$ and the other three to $F_{k+1}$. The order conditions determine how these rows act on the columns of polynomials, and the fourth one is impossible because $C$ is diagonal."
2. **L102 (same point, ambiguous):** "all columns with polynomial zero up to this degree ... orthogonal to all of them" is true for degree k, false for k+1.
   Proposed: "Then the columns with polynomial zero up to degree $k$ are determined by their entries at the first stages, and for each of the next four stages there is a row that ends at this stage and is orthogonal to these columns. The last three rows are also orthogonal to the new column."
   The upper limit k <= p-5 is also missing; "in the range needed for the count" would do.
3. L91: "This is why the bounds grow like 3p/2" no longer describes the final bounds. Proposed: "This is why this count grows like ...".

## Places where a reader may get stuck

4. L839: E_k and "polynomial" are used in (ii), (iii) (fact (c), Step 1), but the proof of lem:typezero introduces only F_k. Section 2 gives F_1 = 0, which
   is false here. Add: "Likewise $E_k$ is the transpose of $\hE_k$, and a row of weight $\omega(t)$ becomes a column with polynomial $\omega(1-t)$. Here $F_1$ is spanned by $\delta$ and need not be zero."
5. eq:resid: in (ii), (iii) these are not the generators b mu-hat_j of F-hat_k. Add: "These columns have polynomial zero, since $(j+1)J(t^j)=t^{j+1}$."
6. Fact (b), L851: equations between rows hold at stages >= 2 only, but z_1 != 0. Replace "If $\lambda=0$, then $uD=0$" by
   "If $\lambda=0$, then $uD=0$ also at stage 1, because $D$ is diagonal and $u_1=0$". Also, lambda is a scalar here and a row in eq:noend; write
   "$\lambda=0$ is excluded because there is no end column". Fact (a), L850, should end with "so $y=0$ by \cref{lem:min}" for (ii), (iii).
7. L978, proposed: "For $k=5$, the bound for $F_5$ is \cref{cor:surplus}. The bound for $\hF_5$ is \cref{cor:surplus} for the reflection if $h=0$, and \cref{lem:growth} if $h\ne0$. If moreover there is no end column, \cref{lem:typezero} and \cref{lem:growth} give $\dim\hF_5\ge6$."
8. L993: C^+ is also used in lem:typezero (c), and equal nodes also in lem:six and lem:typezero (e), (f). Add these references.

Typographical: L209 "The quantity mu_j 1 sometimes called" lacks "is"; L786 "is strictly lower triangular, the columns ... span" lacks "and"; the entry Albrecht1987 is not cited.

## Not checked

Theorems for orders 8, 9 and 10 beyond the lemmas listed; the cited literature and the bounds quoted from Zhang's repository; the other paragraphs of "Remarks".
