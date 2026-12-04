# Check of `butcher1975_restated.tex` against the scan `literature/1975orderbound.pdf`

Checked 2026-12-04 by an independent subagent. The scan was rendered with `pdftoppm` at 250 dpi
(all 12 pages, read in halves) and at 500-600 dpi for small print: the tree drawings on p. 305,
the definitions of U_1, U_2, V_1, V_2 (p. 312), and U_3, V_3 (pp. 313-314). Every page was legible;
no place in the scan was unreadable.

## Summary

- **Discrepancies that change the mathematics: none found.** Every displayed equation, matrix,
  index range, case condition and table entry I compared agrees with the scan symbol by symbol.
- **Cosmetic discrepancies: 5** (listed below).
- **Markers:** I agree with every UNCLEAR and NOTE marker except one detail of the NOTE on V_3
  (p. 314). That NOTE says index 3 never appears, which is not quite right (see below).
- **Omissions:** no proof step, case or displayed equation is missing. The connecting prose is
  paraphrased, as the file says.

## How carefully each page was checked

| page | content | care |
|---|---|---|
| 304 | abstract, (1.1), (1.2), u_0..u_9, Thm 1.1 | symbol by symbol; u_1..u_9 recomputed from (1.2) with floor (all match) |
| 305 | p. 305 summary, tree notation, tree drawings, Table 1 | symbol by symbol, all 17 rows x 4 columns; drawings at 600 dpi |
| 306 | Phi, phi_i, gamma, Thm 2.1, (3.1), T', (3.2)-(3.3) | symbol by symbol; checked count (s-1)(s+4)/2 = 3(s-1)+(s-1)(s-2)/2 |
| 307 | (3.4)-(3.6), Defs 3.1-3.2, Thm 3.3, a^l, b a^l, a^l d, d, a, b, zero patterns | symbol by symbol |
| 308 | Lemma 3.4, (3.7), proof; Lemma 3.5, (3.8), t', first Phi' display | symbol by symbol; the factorial chain in the proof of Lemma 3.4 rechecked by hand |
| 309 | rest of Lemma 3.5 proof, (3.9), Thm 3.6, Lemma 3.7, (3.10) | symbol by symbol; the gamma identities rechecked by hand |
| 310 | proof of Lemma 3.7 (both chains), Lemma 3.8, (3.11), proof | symbol by symbol; both factorial chains rechecked by hand |
| 311 | Sec. 4 intro, Def. of degenerate, Lemma 4.1, Thm 4.2, Thm 4.3 statement | symbol by symbol |
| 312 | U_1, U_2, V_1, V_2, U_1V_1, U_2V_2, rank inequality | 500 dpi crops, symbol by symbol; I also rederived the i,j <= q entries of U_1V_1 and U_2V_2 from (3.6) (they match the printed formulas) |
| 313 | (4.1), the beta integral, rows of U_1, cases (i)-(iv), U_3 (first 3 lines) | symbol by symbol; checked the beta-function exponents |
| 314 | rest of U_3, V_3, end of Thm 4.3 proof, Lemmas 5.1, 5.2 | 500 dpi crop of V_3; symbol by symbol; the Lemma 5.1 arithmetic rechecked |
| 315 | end of Lemma 5.2 proof, completion of proof, references | symbol by symbol; the floor-function steps rechecked |

## Cosmetic discrepancies

1. **p. 305, line 91 of the .tex.** The .tex adds "e.g. [_2 tau]_2 = [[tau]]". This example is
   not in the paper. It is correct, but it is an unmarked addition.
2. **p. 305, Table 1 caption.** The scan's caption is only "TABLE 1". The .tex adds "The 17 trees of
   order <= 5." The phrase comes from the paper's prose just above the table.
3. **p. 305, lines 84-88 of the .tex.** An editing slip: the parenthetical ends "... in the text}
   draws [t_1t_2t_3].)" just after "... and draws [t_1t_2t_3]." The phrase is duplicated and the
   sentence is garbled. The content is right.
4. **p. 314, Lemma 5.1 statement.** The scan prints "If n = 0.1, ..." (a period where a comma
   belongs). The .tex reads "n=0,1,\dots" and does not mark the change. The file's preamble
   says that nothing has been corrected silently, so strictly this needs a NOTE. The
   correction is obviously right.
5. **p. 311, Thm 4.2 proof, last parenthetical.** The paper says that the construction is used
   "several times" in Thm 4.3, at least implicitly. The .tex drops "several times".
   (Minor: the scan's rows display on p. 313 uses spacing and dots that the .tex
   approximates. The entries are identical.)

## Verdict on each marker

| location (.tex line) | marker | verdict |
|---|---|---|
| 56, (1.2) | NOTE: [.] is floor | **Agree.** Recomputing u_1..u_9 with floor reproduces all printed values (7, 11, 17, 25, 37, 53, 75, 105, 146). The bracket is also used as floor on pp. 311-315. |
| 85, p. 305 drawings | UNCLEAR: t_2 = [tau^2], t_3 = Y = [_2 tau^2]_2 | **Agree.** At 600 dpi, t_2 is a root with two leaves ("V"), and t_3 is a "Y": a root, one child, and two leaves on that child. This is the same drawing as the Table 1 row [_2 tau^2]_2. I could not count the nodes of the composite drawing reliably (9 expected). |
| 205, Thm 3.3 proof | NOTE: scan reads "(1, 1)" | **Agree.** The scan clearly prints "(1, 1)". (1.1) is meant. |
| 386, Lemma 3.8 proof | NOTE: phi(t') printed without subscript i | **Agree.** Confirmed in the scan. |
| 445, Thm 4.3 statement | NOTE: "Runge-Kutta scheme", not "generalized" | **Agree** that the scan says "nondegenerate Runge-Kutta scheme" (twice). Reading it as a generalized scheme is consistent with the proof: the proof begins "If (3.1) were such a scheme", and degeneracy is defined only for (3.1). |
| 478, U_1V_1, U_2V_2 | NOTE: computation not shown | **Agree.** The scan says only "It is easy to verify ..." and "In fact, the matrix products simplify to ...". (I rederived the i,j <= q entries and they agree with the printed ones. I did not rederive the zero entries.) |
| 511, rows of U_1 | NOTE: the step to the three alternatives is not spelled out | **Agree.** The scan goes straight from the displayed rows to "so that b_s = 0 or c_{s-1} = 1 or ...". (For the first of these rows I checked that the last entry is b_s a_{s,s-1}(1-c_{s-1}), using b^{(2)}_{s-1} = 0.) |
| 534, cases (i), (ii) | NOTE: compressed | **Agree.** The .tex follows the scan closely. |
| 552, V_3 | NOTE: c^j vs c^{j-1}; index 3 never appears | **Partly agree.** (a) c_2^j d_2 and c_{k+2}^j d_{k+2} for j <= q are printed exactly so (confirmed at 500 dpi). (b) **The claim that index 3 never appears is not accurate.** The last line of V_3 (j > q+1) is printed with no k = 1 / k > 1 split, as sum_l a^{(j-q-1)}_{k+2,l}(c_l d_l - (m+1) d_l^{(1)}). For k = 1 it therefore involves row 3 of **a**. The .tex transcribes this line correctly; only the NOTE's comment is wrong. In U_3, and in the other lines of V_3, index 3 is indeed skipped. (c) Interpretation, not stated in the paper: the c^j need not be a misprint. The j = q+1 lines of V_3 are c_k times the corresponding V_1 entries. With c^j, the first q rows are also c_k times the V_1 entries c_k^{j-1} d_k. If every row carried such a factor c_k, the stage-3 column would vanish when c_3 = 0 (case (iii)), which would explain why stage 3 is dropped. The j > q+1 line carries no factor c, so this reading does not cover it. I mention this only as a possible reading. |
| 560, U_3V_3 | NOTE: no details | **Agree.** The scan gives only the one-paragraph summary. |
| 586, Lemma 5.1 | NOTE: reduction to p = u_n not justified | **Agree.** The scan says only "It is only necessary to consider the case p = u_n." (The missing reason is easy: raising p and s by 1 each preserves both inequalities.) |
| 620, completion | NOTE: how Thm 4.3's hypothesis follows is not spelled out | **Agree.** The scan says only that it "follows from the induction hypothesis and from Lemmas 5.1, 5.2." |
| 630, completion | NOTE: only s = p+n is treated | **Agree.** The scan's final paragraph treats only s = p+n. The case s < p+n is not discussed. (It would follow by padding with zero-weight stages, but the paper does not say so.) |

## Omissions

None of substance. Every theorem, lemma, definition, numbered equation ((1.1), (1.2), (3.1)-(3.11),
(4.1)), case (i)-(iv) and proof step in the scan has a counterpart in the .tex. Only prose was
dropped: the closing sentence of the Sec. 5 intro ("Some concluding remarks will then complete the
proof") and the paper's word "(trivial)" for the identity [2N/3] - [N/3] = [(N+1)/3].
