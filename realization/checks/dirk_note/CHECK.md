# Check of `writeup/proof/dirk_bounds.tex`

2026-12-08, independent checker (one agent). File version: 626 lines, modified Dec 8 02:50. Not peer reviewed, not formalized.
Labels: [P] rederived by hand from the note; [C] computed exactly modulo 17 (`check_rows.py`); [Q] quoted, not checked.

## Verdict

**All theorems and lemmas are correct as stated, and the proofs are complete up to one omitted sentence (gap 1).** I found no mathematical error.
There is one wrong source (error 1), one sentence that claims more than is shown (error 2), and one hypothesis that is only in the surrounding text (gap 2).

## Errors and gaps

**Error 1, wrong source.** End of Section "Large orders": "In separate notes (`realization/dirk/upper/NOTES.md`) we construct SDIRK methods of order p with at most p^2/8 + 15p/8 stages for every p >= 3."
The theorem in that file (Theorem 7) has 17p/8. The bound with 15p/8 is proved in `realization/checks/dirk_upper/CHECK.md`, Section 2; NOTES.md only mentions it in its header. Correction: cite both files, or write 17p/8.

**Error 2, too strong.** Remark after the proof of Lemma `dims`: "The argument shows why the dimensions 1,2,3,5 in degrees 3 to 6 are possible for DIRK methods, and they do occur."
The argument only fails to exclude them. Proposed: "The argument does not exclude the dimensions 1,2,3,5 in degrees 3 to 6, and they do occur, if Zhang's methods are correct."

**Gap 1, passing on the situation.** After Lemma `step`: "the rows r, R_0, ..., R_M are again in the situation (S), with M+1 in place of M and sigma+1 in place of sigma."
The text proves the equations (S), but not the alternative that Lemma `step` also assumes (all X_j nonzero, or X_j = 0 exactly for j <= sigma). It is not automatic that the same alternative holds: if sigma = iota-1, no X_j is zero before, but the new first number is zero. This happens for theta = iota at the row r_4. The claim is true. Add at the end of the paragraph:

> This also shows that $X_{\iota-1}=0$ if and only if $X_\iota=0$ or $\sigma=\iota-1$. So again either no number is zero, or $\sigma+1\ge\iota$ is an integer and exactly the numbers with $j\le\sigma+1$ in the new numbering are zero. (If $\sigma=\iota-1$, the first zero appears in this step.)

In "The row r_4", "The number of integers is the same as before" then needs: "because sigma-M = theta-2 in both cases; for theta = iota the first number is now zero, but j_0 = iota as before".
In "The row r_5", "So no X_j is zero" needs: "because sigma = -3 and sigma = -2 in the two previous steps, so sigma is never iota-1".

**Gap 2, hypothesis.** Lemma `step` needs xi != 0 (it divides by xi, and N = 0 implies beta_t = 0 only then). This is said only in "If xi != 0, the rows r_3, r_4, r_5 are treated by the same argument". Put "Let xi != 0" into the situation before (S).
Also, "We scale such that X_{sigma+1} = 1" uses sigma+1 <= k+M. This follows from the number of integers j (sigma-M+M+2 <= k-1).

## Step by step

| step | result |
|---|---|
| Table, Theorems 1 to 4, text of Section 1 | [P], [C]. All entries agree with the formulas, with `LEADS.md` and with the table in `short_proofs.tex`. Difference 4 to the explicit bound for p >= 12 (also at p = 11). |
| Reflection without A eta = C eta | [P] The tableau conditions are preserved, and the operation is an involution that keeps the a_ii. F_1 = span(A eta - C eta) may be nonzero; nothing in the note uses F_1 = 0. |
| Lemma `min` | [P] Minimal among all tableaux implies minimal for the list of its own diagonal entries, so the lemma applies in all three uses (general, all a_ii nonzero, at most z zeros). |
| Normalization of the first stage | [P] T is lower triangular and commutes with C; row l of TAT^{-1} is zero; the existence of x with Ax = 0, Cx = x is not affected. |
| Lemma `facts` (a)-(e) | [P] (b): both values of iota, only F_{iota+2} is used, no condition on p. (d) is used up to k = p-1 in (e), which is in range. |
| Lemma `sep` (a)-(c) | [P] (b): dim E_q/F_q = q+1 minus the dimension of the polynomials of the zero column. (c): the quoted proof uses order conditions, Lemma `min`, c_1 = 0 and eta_1 != 0 only. |
| (odd), (even), Theorem `low` | [P] Including q = 1, 2. (even) holds for every combination of types; the reflection is needed only for the sentence after it, and the proofs of Theorems 1 and 2 do not need it. |
| Theorem `main` from Lemma `dims` | [P], [C]. p = 12 uses d_5, as stated. |
| Lemma `onestep` | [P] k >= iota+2 is enough for `facts`(b), since W is orthogonal to F_{k+1}. |
| Five rows, (ladder), two rules | [P] Needs 4+(k+1) <= p-1 and 8 <= p-1, as stated. |
| Zero rule | [P] For l >= iota; all four columns lie in F_{k+1}. |
| Lemma `rtwo` | [P] |
| Case alpha = 0 | [P], [C] for K = 5. At K = 4 there are further solutions, so K >= 5 is needed. |
| Lemma `step` | [P] All three steps, with t = 0, 1 <= t <= M-1, t = M. [C] for M = 1, 2, 3, iota = 0, 1 and all sigma in F_17 allowed by the size of the prime (84 cases). With one j fewer the conclusion fails in most cases, so the count M+3 is right. |
| Rows r_3, r_4, r_5 | [P] Numbers of j: K-1, or K-2 if theta = iota+3, for both iota. Needed: 4, 5, 6. See gap 1. |
| Case xi = 0 | [P], [C] for theta = iota+4 (K = 6, 7) and theta = iota+3 (K = 6), both iota. |
| Lemma `two` | [P] S1 at xi = 0 uses 0^0 = 1. |
| Lemma `twice` | [P], [C] for K = 4, 5, 6, both iota. Both exclusions at K = 4 are necessary for the recurrences. |
| Lemma `notthrice` | [P] (a) uses k = iota+5 <= 6 <= p-6. (b) uses k = 3 = iota+2, K = 4 and 5, all in range. |
| Lemma `dims`, S1 and S2 | [P] All sequences, the degrees (4 values for degree 3) and the ranges of j. [C] no solution; without the diagonal rule for r_1 and s_4 there are solutions, so the last comparison in S1 is needed. |
| Theorem `delta` | [P] Only Step 2 of the quoted proof uses the diagonal of A. Steps 3 to 5 use polynomials, pivots and that C is diagonalizable. Step 4 uses zeros at t = 0 of polynomials, not c_1 = 0. |
| Theorem `super`, order 62 | [P]; [C] first improvement at p = 62. |
| Zhang's theorem, remark on zeros | [P]; [C] formulas for q < 60. A invertible gives iota = 0, so (even) starts with q. |
| Statements about Zhang's repository | Agree with `LEADS.md` and `dirk/lower/NOTES.md`. I did not open the repository. [Q] |

References to `short_proofs.tex` (Section 2, Lemmas 2, 5, 21, 26, Theorem 24, Corollaries 14, 25, Figure 3): all labels exist and point to the intended results. Compiled in a scratch folder without warnings or undefined references.

Comparison with `dirk/lower/NOTES.md`: theta in type N there refers to C+A. So S2 has theta = -1 there and -2 here; this is consistent.

Not tested here: complete tableaux. The earlier check did this (`../dirk_lower`, tests 3 to 6), and the statements about dimensions are the same.

## Test

`python3 check_rows.py` (11 s, one core; output in `check_rows.log`). Nodes, diagonal entries, theta and g run through F_17, the other unknowns enter linearly. Original indices, iota = 0 and 1; xi != 0 is scaled to 1. This is exact modulo 17 and supports the hand proofs; it is not a proof in characteristic 0.

## Suggestions for the reader

1. **F_1.** A reader of `short_proofs.tex` expects F_1 = 0 and d_k >= k-1. After the definition of F_k add: "In contrast to \cite{SP}, $F_1$ is spanned by $A\eta-C\eta$ and need not be zero, also if $\iota=1$. Explicit methods have $\iota=1$ and $F_1=0$."
2. **Lemma `min`.** Add: "The condition $A\eta=C\eta$ is dropped. A tableau that is minimal among all tableaux is also minimal for the list of its own diagonal entries, so the lemma applies to it."
3. **"They are the transposes of the spaces E_k and F_k of the reflected tableau"**: add "with the stages in reversed order".
4. **Lemma `onestep`.** Say where the hypothesis is used: "\cref{lem:facts}(b) applies because the rows in $W$ are orthogonal to $F_{k+1}\supseteq F_{\iota+2}$."
5. **The row r_3.** Write out the subtraction once: "If $r_3A-\kappa_3r_3=\rho\,r_2A+\rho'r_2$, then $\widetilde r_3=r_3-\rho\,r_2$ satisfies $\widetilde r_3A-\kappa_3\widetilde r_3=(\rho'+\kappa_3\rho)\,r_2$."
6. **(S1).** Add "with $\xi^0=1$ also for $\xi=0$".
7. **Case S1, end.** Before "that is, r_1(C-xi) = 3s_3 - 4 kappa s_4" add "because $H$ is a combination of $s_3$ and $s_4$, whose sequences $V_2$ and $V_3$ are linearly independent".
8. **Symbols with several meanings.** The ones that can confuse: M (polynomial M(u) for alpha = 0, then an integer); N (N(u), N(T)); Pi (permutation matrix, then the products Pi_t); T (matrix, then j-sigma, then a quotient space); alpha_1 (coefficient in r_3A, then in r_1A); m (number in `facts`(b), stage, max(q-z,0)); g (g(T), then x_iota); P (polynomial, then H-3G). Also kappa(i) in Lemma `notthrice` but kappa(s_i) and theta_3 in Lemma `dims`. Renaming M(u), N(u) in the case alpha = 0 and the permutation matrix would remove the worst ones.
9. **Section "Sources and checks".** "The case distinctions in Sections 5 and 6 were also confirmed by Groebner basis computations": the earlier check lists the exclusions (Lemmas `two`, `notthrice`, `dims`), but Lemma `twice` only as checked by hand. Write "The exclusions in ...". The sentence "checked by a separate agent" referred to the notes; this file is the check of the present text.
