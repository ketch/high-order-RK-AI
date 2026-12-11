# Check of `realization/parallel/LITERATURE3.md` (checker A)

Date: 2026-12-11. Independent checker for the realization supervisor. `LITERATURE3.md` was not edited.

**Verdict: holds with corrections.** All citations agree with the PDFs. All [X] results were reproduced with
independent code. All quoted page numbers were checked against the pages. The main conclusion holds: no paper in the
set contains the odd-step or truncated GBS construction, and nothing in them changes a bound on P(p) or S_dep(p).
Two statements are wrong: Summary item 7 gives P(8) = 2 and P(12) = 3 as exact, and Section 4 reverses an inequality
in a Sommeijer quote. The claim "no extrapolation-based parallel method in any of these papers" needs a
qualification, because of the Baiocchi chapter of LNM 1386 and the introduction of Rauber-Runger 1994. There are also
smaller wording and label fixes (Section 2 below).

Labels as in the project: [P] proved, [X] exact computation, [N] numerical, [Q] read on the page (location given),
[H] judgment. P(p) = least number of processors for classical order p in p sequential steps (FINDINGS 169, 201,
204); S_dep(p) = least number of stages at depth p. Depth = number of levels of the stage dependency graph.

## 1. What was checked and how

- **Citations** [Q]: the first page, the page headers, and where needed the PDF metadata of each PDF
  (`literature/S0025-5718-1983-0679439-3.pdf`, `1-s2.0-0898122185900616-main.pdf`, `1009069.pdf`, `2308D.pdf`,
  `10-4-463.pdf`, `sfb124-94-10.pdf`, the Concurrency 1999 PDF, `1-s2.0-016892749500063Z-main.pdf`,
  `LNM1386_Bellen_Gear_Russo_1989_proceedings.pdf`). I read the text layer with `pdftotext` and checked page images
  wherever the text layer was garbled: Cash 1983 pp. 181-182; Cash 1985 pp. 395, 401, 405-407; Rosser pp. 422,
  429-432; Sommeijer p. 155.
- **[Q] statements**: each one checked on the cited page (Section 3 below).
- **[X] computations**: (a) the report's Appendix A script, rerun unchanged from the project root
  (`appendixA_rerun.log`); (b) my own script `check_tableaux.py` (`check_tableaux.log`, < 1 s on the laptop). It
  generates trees by level sequences (Beyer-Hedetniemi) and computes elementary weights recursively, so it is
  written independently of `rkx.py`. I typed the tableaux myself from the page images. Positive controls: tree counts
  1, 1, 2, 4, 9, 20, 48, 115; RK4 gives order 4; RKF45's fifth-order weights give order 5.
- **Keyword search** of every PDF's text for extrapol, Gragg, midpoint, Bulirsch, Richardson and processor
  (Section 4 below).

## 2. Corrections

1. **Summary item 7 is wrong: "P(8) = 2 exactly, P(12) = 3".** P(8) = 2 is numerical only (FINDINGS 169). Exactly,
   2 <= P(8) <= 3 (lower bound FINDINGS 168/204, upper bound from GBS). P(12) = 3 is the conjecture ceil(p/4) of
   FINDINGS 179. The proved upper bound is 4 (GBS, p/4 + 1). The report's own table in Section 7 gives P(8) correctly
   ("<= 3 (GBS), = 2 numerical"). Suggested text: "(P(8) = 2 numerically, P(8) <= 3 exactly; P(12) <= 4, conjectured 3)".
2. **Section 4, Sommeijer p. 155: the inequality is reversed.** The page says "if the number of iterations
   m ≤ p* − 1, then we have obtained an explicit RK method where the number of effective stages equals the order"
   (checked on the page image). The report has "with m >= p* - 1". For m > p* - 1 the order stays at p* while the
   number of effective stages m + 1 grows, so the report's version is also false as mathematics. Replace it with
   "m <= p* - 1" (in practice m = p* - 1).
3. **Summary item 1 ("none contains ... any extrapolation-based parallel method [H, from a full reading]") needs a
   qualification.**
   - LNM 1386, Baiocchi, *Stability in linear abstract differential equations*, Remark 4.2, pp. 20-21 [Q]. Baiocchi
     writes that Richardson extrapolation is "very poorly adapted to parallel computations". He proposes instead to
     solve the linear problem with two theta-methods (theta_1, theta_2 > 1/2) at the same step k, one on each of two
     processors, and to combine the results, (2θ2−1)U_{k,θ1} − (2θ1−1)U_{k,θ2} over 2(θ2−θ1), into an O(k^2)
     approximation. This is a two-processor method that combines two solutions in parallel, as extrapolation does.
     It is limited to linear problems, uses implicit methods and has order 2, so it has no bearing on P(p).
     Section 6 of the report says the Baiocchi chapter was read by "titles and first pages" only, so the phrase "from
     a full reading" does not cover it.
   - Rauber-Runger 1994, p. 2 (introduction) and p. 24 (conclusions) [Q]: "The most promising methods for a
     parallel execution are extrapolation methods and iterated Runge-Kutta (RK) methods". The report cites van der
     Houwen-Sommeijer (ICS 1990) and the authors' own CONPAR'94 and PARLE'94 implementation papers. Section 5.2's
     "no extrapolation" should read "mentions parallel extrapolation methods only by citation; constructs or
     analyzes none".
   - Neither source contains odd-step or truncated GBS, or anything about order against depth. So the priority
     statements of FINDINGS 201 and 204 are unaffected.
4. **Summary item 2, "Their methods have orders <= 6"**: this is not true of Rosser. He supplies formulas for all
   N <= 8, "which permits going to a tenth order Runge-Kutta" (p. 429). The block methods given in full (Cash; Rosser
   N = 2, 4) have orders <= 6.
5. **Section 2 (Cash 1985, pp. 405-407):**
   - The order-5 formula at n+2 is not a separate low-order BERK formula. It is the n+2 member of the BERK 4(3)
     pair: order 4 at n+1, order 5 at n+2, and embedded order-3 formulas at both points (p. 405).
   - (4.1) has two parameters, lambda and mu. lambda·mu = 7/175 maximizes the stability interval, and mu = 1/8 is
     chosen "arbitrarily" (p. 406). It is a one-parameter family only after the stability choice. I checked that the
     p. 406 tableau is 2·(4.1) with mu = 1/8 and lambda = 56/175 (row 4 gives (0, 56/175, 84/175)).
   - On Lawson's formula, Cash says that Lambert's copy is exact and that Lawson's original formula is itself wrong
     (order 2). The report's wording suggests a misprint in Lambert's book.
6. **Section 7 closing [H]**: "For every p >= 5 the constructions in these papers use at least as many processors
   as GBS" holds only for constructions at depth p. Cash 1985's order-5 formula uses one processor but needs depth 6,
   as the table itself shows. Add "at depth p".
7. **Section 7 table, PIRK row**: the last column ("ceil(p/4) odd p, p/4+1 for p = 0 mod 4") leaves out the
   relevant case. Here p = 2s is even, and for p = 2 mod 4 GBS gives (p+2)/4 = ceil(p/4).
8. **Minor page and attribution fixes** (none changes a conclusion):
   - Sommeijer speedups: about 2.8 for the PDIRK code (Section 3.1.3, p. 159) and about 3.7 for PSODE (p. 165). The
     range 2.5-3.7 is the conclusion's summary for both codes (p. 166). The report attributes the whole range to
     PSODE.
   - Iserles-Norsett: the L-stable nu = 2 type I methods are on p. 481. Section 4 runs from p. 478 to p. 482, not
     478-480.
   - van der Veen et al.: "j* is at best 2 or 3" is on p. 399 and refers to the authors' earlier experiments. It is
     not among the results on pp. 400-407.
   - Rosser N = 2 uses formulas (7.2)-(7.13), not (7.3)-(7.13).
9. **Labels:**
   - "The scheme is sequential by design" (Section 3) and the processor counts in Summary item 4 ("order 5 on
     3 processors", etc.) are the report's readings. They should be marked [H] or [X], not [Q]. Rauber-Runger 1999
     speaks of s disjoint processor groups (p. 373), and the levels come from the [X] check.
   - Summary item 6 attributes "depth >= order" to Sommeijer p. 155. That page only says "an optimal result [16]",
     citing Iserles-Norsett; the bound itself is Iserles-Norsett Theorem 1. This is acceptable as worded.

## 3. Statement-by-statement record

**Citations [Q]. All agree with the PDFs:**
- Cash, Math. Comp. 40 (1983), no. 161, 175-191 (p. 175 header). Part I, "The nonstiff case".
- Cash, Comp. & Maths. with Appls. 11 (1985), no. 4, 395-409 (header on p. 395). Received September 1984. The PDF
  title metadata is "PII: 0898-1221(85)90061-6".
- Rosser, SIAM Review 9 (1967), no. 3 (July), 417-452. Received December 2, 1966. Retiring President's address at
  the SIAM 1966 National Meeting.
- Sommeijer, J. Comput. Appl. Math. 45 (1993) 151-168. Received 28 October 1991, revised 11 February 1992.
- Iserles-Norsett, IMA J. Numer. Anal. 10 (1990) 463-488. Received 19 September 1988, revised 15 May 1989.
  Sommeijer's reference [16] dates it 1991, which is wrong; the report correctly uses 1990.
- Rauber-Runger report: title as given, dated November 3, 1994, "supported by DFG, SFB 124, TP D4". The report
  number is not printed, as the report says.
- Rauber-Runger 1999: Concurrency: Pract. Exper. 11(7), 367-385. Received 9 February 1998, revised 12 October 1998.
  The DOI is in the PDF's own footer. Reference 7 is Int. J. Supercomput. Appl. 10(1), 62-90 (1996), as stated.
- van der Veen, de Swart, van der Houwen: Appl. Numer. Math. 18 (1995) 397-411. Received 19 September 1994.
- LNM 1386 (Springer 1989): eight chapters. Bellen pp. 22-35, Nevanlinna pp. 97-102, Norsett-Simonsen pp. 103-117.

**[Q] statements, checked on the pages** (all hold unless listed in Section 2):
- **Cash 1983**:
  - p. 175: aim, and H = ph.
  - p. 176: Bond's thesis; Rosser and Sarafyan less accurate at internal points; Part II concerns DIRK.
  - pp. 177-179: the EDE criterion.
  - pp. 181-182: the three variants of (2.9), (2.10) with decimal a_6j, and (2.11) with 12 stages. The rows under
    the dashed lines are internal weights: checked exactly against the explicit formulas of p. 181.
  - p. 183: the quote "order 2, 3, 4 ... 1.5, 2, 3 function evaluations per step".
- **Cash 1985**:
  - pp. 395-397: v = 2 after experiments; rescaling from 2h to h.
  - pp. 397-401: RKF45 plus the 6(4) pair at n+2, s = 9; s = 7 "not possible"; s = 8 shown impossible under
    (2.6) with RKF45 fixed.
  - p. 401: a76 = 0.04 (hat), a87 and a98 nonzero; page image read.
  - p. 405: the remarks on Lawson and Lambert, and on Butcher (Dundee 1971, reference 2).
- **Rosser**:
  - pp. 417-418: blocks of N steps.
  - pp. 421-423: Milne's Method IV, (3.2)-(3.9), with coefficients checked on the image. Y_{m,r} has order r + 2
    for r <= 4, Y_{4,5} is "of order seven", and "a sixth order Runge-Kutta" (p. 423).
  - pp. 426-427: Jacobi, then Gauss-Seidel.
  - pp. 427-428: P_m(w)/Q(w); Y_{m,r} is the first r + 2 terms.
  - p. 429: the N = 2r, 2r + 1 rule, up to N = 8 and order 10.
  - pp. 430-432: (7.1)-(7.23); N(N+3)/2 evaluations; 14 against 20 (Milne) and 16 (accelerated).
  - pp. 435-436: five function and two derivative evaluations per block of 4, i.e. 5/4 per step.
  - "Parallel" occurs once, in the sense "to parallel Milne more closely" (p. 427).
- **Sommeijer**:
  - p. 154: (3.1a).
  - p. 155: Theorem 3.1, sm + 1 stages, "effective number of stages equals only m + 1", Gauss-Legendre minimal.
    The inequality is reversed in the report (Section 2, item 2).
  - p. 157: the explicit corrector, "at least p"; Table 3.1.
  - p. 167: reference [18], "in preparation".
- **Iserles-Norsett**:
  - p. 470: the quote "not facilitated much".
  - p. 474: Theorem 2, p <= 2(q+1).
  - p. 475: type I and II; "{nu, mu, 0} implementation"; "very severe".
  - p. 480: "order 5 is unattainable, regardless of the value of nu" with internal order 3, {nu, 1, 2}.
  - p. 482: Section 5, 0-implicit methods set aside.
  - The [H] argument that Theorem 2's hypotheses exclude explicit methods of order >= 5 is correct. With r = 2,
    q = 1 the zero block holds for every explicit method, so p <= 4. The paper itself notes the bound 4 for type II
    methods with c_1 != 0.
- **Rauber-Runger 1994**: pp. 2-4, the IRK scheme (2)-(4) with p = min(p*, m+1); p. 13 (Section 5) and Section 6.3,
  the 3-stage Radau corrector of order 5 with 4 iterations.
- **Rauber-Runger 1999**: p. 373, the Fig. 4 table and its counts (13, 21, 36 against DOPRI5 7, DVERK 8, DOPRI8 13),
  min{r, m+1}, sm + 1; p. 385, the conclusion.
- **van der Veen et al.**: pp. 398-399, (2.2), N_seq, PIRKAS and PDIRKAS; Theorem 3.3 and Corollaries 3.4-3.6; the
  four-stage Radau IIA tables.
- **LNM**: Bellen pp. 23-24 (Picard with quadrature, log2 N) and pp. 25-31 (Newton or Steffensen across the steps,
  speedup model); Nevanlinna, Propositions 1-2 and the smoothness discussion.

**[X] items, reproduced exactly** (`check_tableaux.log`; the report's own script gives the same,
`appendixA_rerun.log`):

| item | report | this check |
|---|---|---|
| Cash 1983 (2.9) EDE, H = 2h | order 2, depth 3 | order 2 (order-3 conditions 0/2), depth 3; the other two variants also order 2, depth 3 |
| Cash 1983 (2.10), printed decimals | order 3 to 8e-11, order 4 fails (3e-3), levels 0,1,2,2,3,4 | max defect 8.25e-11 (order 3), 3.09e-3 (order 4); same levels; depth 5, widths 1,1,2,1,1 |
| Cash 1985 p. 406, order 5 at n+2 | 17/17, 0/20 at order 6, depth 6 | same |
| Milne Method IV, R sweeps | order min(R+1, 6), depth R+1, 4 per level, 1 + 4R stages | R = 1..7: orders 2,3,4,5,6,6,6; depths R+1; widths 1,4,4,...; every order-7 condition fails |
| Rosser N = 2 | 6 stages, order 4, levels 0,1,2,3,4,4 | same (order-5 conditions 0/9) |

Extra check [N], not an [X] item of the report: Cash 1985 (2.8), the 9-stage formula at n+2 typed from p. 401. With
the printed decimals its order-6 weights satisfy all trees through order 6 to 3.3e-11, and order 7 fails (1.8e-4).
The order-4 weights reach order 4. The levels are 0, 1, ..., 8, so depth 9, which confirms the report's [H] reading
of the sparsity.

## 4. Main conclusion: keyword and processor search

Hits in the text layer (counts per paper; the Cash 1985 text layer is an OCR of a scan):

| paper | extrapol | Gragg | midpoint | Bulirsch | Richardson | processor |
|---|---|---|---|---|---|---|
| Cash 1983 | 2 ("local extrapolation" in error control, p. 184) | 1 (reference to Gragg-Stetter multistep PC) | 0 | 0 | 0 | 0 |
| Cash 1985 | 0 | 0 | 0 | 0 | 0 | 0 |
| Rosser 1967 | 8 (polynomial extrapolation to a new node in x, and Appendix B for PC methods) | 0 | 0 | 0 | 0 | 0 |
| Sommeijer 1993 | 2 (predictor extrapolated from the previous step) | 0 | 0 | 0 | 0 | 29 |
| Iserles-Norsett 1990 | 0 | 0 | 0 | 0 | 0 | 25 |
| Rauber-Runger 1994 | 6 (parallel extrapolation methods cited, pp. 2, 24) | 0 | 0 | 0 | 0 | 78 |
| Rauber-Runger 1999 | 1 ("local extrapolation", p. 369) | 0 | 0 | 0 | 0 | 104 |
| van der Veen et al. 1995 | 0 | 0 | 0 | 0 | 0 | 0 |
| LNM 1386 (whole volume) | Baiocchi Section 4 and Remark 4.2 (pp. 20-21); residue-smoothing extrapolation (van der Houwen et al.); predictor extrapolation (Norsett-Simonsen); local extrapolation (Shampine) | 0 | 0 | 0 | Baiocchi | many |

Processor counts that appear in the papers are of these kinds:
- s processors for an s-stage corrector (Sommeijer, Rauber-Runger);
- "at least p" processors for an explicit corrector (Sommeijer p. 157);
- {nu, mu, 0} implementations, including Butcher's order-5 example as {2, 5, 0} (Iserles-Norsett p. 470, already in
  `LITERATURE.md`);
- machine sizes (Alliant FX/4; iPSC/860, Paragon and SP2 with 4-32 processors).

None of these is a lower bound on processors at fixed depth. None reaches order p at depth p with fewer processors
than GBS for p >= 5 [H, from the table in Section 7 of the report, corrected as in item 6].

So: **no paper in the set contains odd-step or truncated GBS, or extrapolation in h used as a fixed explicit
parallel method; nothing changes P(p) or S_dep(p)** [H, from the search above and the sections read]. The only
extrapolation-type parallel idea found is Baiocchi's two-theta combination (item 3), which is outside our class.

## 5. The [H] judgments

They are reasonable, and almost all are labeled. Two need changes:
- Summary item 1's "from a full reading" does not cover the LNM chapters read only by their first pages.
- Summary item 7 states conjectured or numerical values as exact.

The interpretation of Milne's Method IV as the Jacobi (Picard) family of `extrap_picard/NOTES.md` Section 4 is
right. The first sweep from Y_{m,0} = y0 + m h f(y0) is one Picard sweep from the constant predictor. Equispaced
m = 1..4 nodes give orders 2, 4, 4, 6, which agrees with Rosser's rule on p. 429 and with my R-sweep computation
(order 6 = N + 2 for N = 4).

## 6. Files

- `check_tableaux.py`: independent exact checker and the tableaux as typed by me; `check_tableaux.log`.
- `appendixA_rerun.log`: output of the report's Appendix A script, run unchanged from the project root.

No paper is needed beyond those in `literature/`.
