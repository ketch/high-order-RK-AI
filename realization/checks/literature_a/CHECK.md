# Check of three literature notes (parallel RK, effective order, RKN)

Checked 2026-12-09 by an independent checker agent. Notes checked:
`realization/parallel/LITERATURE.md`, `realization/effective_order/LITERATURE.md`, `realization/rkn/LITERATURE.md`.
Every [Q] statement was compared with the PDF in `literature/` (text layer, and page images where the OCR is poor or
a formula matters). Every [N]/[P]/[H] claim was redone with my own reasoning or code (this folder). Page numbers are
the printed page numbers.

Notation: p = classical order; s = number of stages; depth = 1 + the largest level (stage 1 has level 0);
P(p) = least number of processors for some explicit RK method of order p in p sequential steps; S(p) = least number
of stages for order p (`stage_bounds.md`).

## Summary of verdicts

| # | Item | Verdict |
|---|---|---|
| 1 | Norsett-Simonsen p. 109 / Iserles-Norsett p. 470 order-5 two-processor example: misprint, unique fix a51 = 15/16, a52 = -3/2, order exactly 5, levels and partitions | correct |
| 2 | Jackson-Norsett Fig. 3 (p. 58): order exactly 5, levels 0,1,2,3,4,4 (5-parallel, 2 processors) | correct |
| 3 | Midpoint extrapolation: P(p) <= floor(p/4)+1 = ceil((p+2)/4) for even p; order and depth p; attributions to Jackson-Norsett p. 58 and Ketcheson-bin Waheed Table 1; values P(1..8) | correct (schedule now proved for all even p; two wording points) |
| 4 | Butcher 1969: definition, restricted methods, family on p. 137, example of classical order 4, misprint theta_2 = 1/2 -> 1/4 | correct with corrections (two further misprints on p. 137 the note does not mention; two small inaccuracies in the reading of the restricted conditions) |
| 5 | Sommeijer 1993: order <= 2s (Section 2.3, p. 226); the note's proof order <= 2 x depth; table of known RKN methods and attributions | correct |
| 6 | DOIs under "Further papers" (all 18 DOIs in the three notes looked up on Crossref) | correct (all resolve to the stated papers) |
| 7 | Other [Q] statements in the three notes | correct, with four minor wording/page points (Section 7) |
| 8 | Copyright | fine: only titles and single words or short phrases in quotation marks; no excerpts |

## 1. The order-5 two-processor example (Norsett-Simonsen p. 109, Iserles-Norsett p. 470)

- Tableau read from the page images (NS p. 109; IN p. 470, zoomed): c = (0, 1/8, 1/4, 1/2, 3/4, 1); a21 = 1/8;
  a31 = 0, a32 = 1/4; a41 = -1/2, a42 = 1, a43 = 0; a51 = 21/16, a52 = -15/8, a53 = 3/4, a54 = 9/16;
  a61 = -17/7, a62 = 4, a63 = 0, a64 = -12/7, a65 = 8/7; b = (7, 0, 32, 12, 32, 7)/90. Both papers print the same
  entries, as the note says. Butcher (1965) is the attribution in both.
- `check_ns_butcher5.py` (exact arithmetic, own tree code `rktrees.py`; log `check_ns_butcher5.log`):
  - As printed, the order-3 condition b.A.c = 1/6 fails: b.A.c = 3/20 (= 0.15, as the note says). The order report is
    (n, #trees, #satisfied) = (3,2,1), (4,4,1), (5,9,2): classical order 2.
  - With a51, a52 unknown and all other printed entries fixed, the Groebner basis of the order <= 5 conditions is
    {a51 - 15/16, a52 + 3/2}: the unique solution is a51 = 15/16, a52 = -3/2. The row sum stays 3/4.
  - Corrected method: all 17 conditions through order 5 hold; 6 of the 20 order-6 conditions hold, 14 fail. Order
    exactly 5.
  - Levels (from the nonzero pattern): 0, 1, 2, 2, 3, 4; depth 5; stages 3 and 4 share level 2, so 2 processors.
- Level partitions: NS p. 110 prints L_{1,2} = {2}, L_{2,2} = {3}, L_{1,3} = {4}. NS p. 107, condition (b), allows
  r <= s in both cases (same processor and different processors), so as printed this partition is admissible even
  though a32 != 0; IN p. 468 prints r < s across processors, under which it is not. IN p. 470 prints
  L_{1,3} = {3}, L_{2,3} = {4}, consistent with the levels above. All as the note states.
- I confirm that `literature/Butcher-1965-nonexistence.pdf` is "On the attainable order of Runge-Kutta methods"
  (Math. Comp. 19, 408-417), the paper IN cite, and its text layer contains no such tableau. The note's "attribution
  unconfirmed" is fair.

## 2. Jackson-Norsett Fig. 3 (p. 58)

- Tableau read from the page image (zoomed): c = (0, 1/3, 2/5, 1, 2/3, 4/5); a21 = 1/3; a31 = 4/25, a32 = 6/25;
  a41 = 1/4, a42 = -3, a43 = 15/4; a5j = (6, 90, -50, 8)/81; a6j = (6, 36, 10, 8, 0)/75;
  b = (23, 0, 125, 0, -81, 125)/192.
- `check_jn_fig3.py` (log `check_jn_fig3.log`, exact): all 17 conditions through order 5 hold; 3 of the 20 order-6
  conditions hold, 17 fail; order exactly 5. Levels 0, 1, 2, 3, 4, 4 (a65 = 0), depth 5, 2 processors. The note is
  correct. (HNW I, Section II.2, Exercise 5, pp. 154-155, states the corrected weights (23, 0, 125, 0, -81, 125)/192,
  attributed to Nystrom 1925, consistent with Jackson-Norsett's reference.)
- The text of p. 58 says what the note says: Kutta's 3-parameter family has a65 = 0; the figure is the corrected
  formula of HNW I Exercise 5, p. 154; Butcher's 2-parameter family (Butcher 1987, p. 199) with v = 0 has a43 = 0.

## 3. Extrapolated explicit midpoint rule

**Construction checked** (`check_midpoint_extrap.py`, log `check_midpoint_extrap.log`, exact arithmetic): Gragg's
method without smoothing step, step numbers n_k = 2k (k = 1..r, r = p/2), extrapolated in h^2, written as one
explicit RK tableau.

- p = 4, 6, 8: s = 5, 10, 17 = (p^2+4)/4; all conditions through order p hold; none of the conditions of order p+1
  holds (9, 48, 286 trees); depth p. This confirms the note's [N] (including "all 115 trees of order 8").
- General even p: order >= p follows from the h^2-expansion of y_h for an even number of steps (HNW I, Section II.9,
  formula (9.18), p. 229) and extrapolation; since the depth is p, the order is at most p (Iserles-Norsett Theorem 1),
  so it is exactly p. (The note checks only p <= 8; this closes the gap for the order.)

**Schedule, proof for every even p** (my argument; the note verified it only for p <= 16):
stage 1 (= y_n) is computed in time unit 1. Sequence k contributes a chain of 2k-1 stages Y_{k,1}, ..., Y_{k,2k-1};
Y_{k,j} depends only on stage 1 and on Y_{k,j-1}, Y_{k,j-2}, never on another chain. So s = 1 + r^2 and the depth is
1 + (2r-1) = p. In time units 2..p (T = p-1 = 2r-1 slots) the r chains are independent, each of length <= T, with
total work r^2. McNaughton's wrap-around rule fills processor after processor; a chain that does not fit at the end
of processor i is split: its first t' tasks go to the start (slots 0..t'-1) of processor i+1 and its remaining tasks to
the end (slots t..T-1) of processor i. Since the chain length t' + (T - t) <= T gives t' <= t, the first part
finishes before the second starts, so precedence holds. Hence P = ceil(r^2/(2r-1)) processors suffice, which is also
the counting lower bound ceil((s-1)/(p-1)) for this tableau. Finally
r^2/(2r-1) = r/2 + 1/4 + 1/(4(2r-1)), so ceil(r^2/(2r-1)) = r/2 + 1 for even r and (r+1)/2 for odd r, i.e.
floor(r/2) + 1 = floor(p/4) + 1 = ceil((p+2)/4) for every even p. The script builds and verifies this schedule
(every stage once, after all stages it depends on, within p time units) for all even p <= 40, and confirms that
one processor fewer is impossible (counting).

**Attributions.**
- Jackson-Norsett p. 58 [Q] is correct: the same processor can compute the k-step and (p-k)-step Euler values, which
  halves the processor count, and the midpoint rule as base method halves it again (possibly losing free choice of
  stability polynomial); they believe the construction overestimates stages and processors; no formula is given.
  Wording point: the note's summary near the top says the midpoint rule "roughly halves the processor count of Euler
  extrapolation". That is right relative to Euler extrapolation with the pairing (ceil(p/2) processors); relative to
  Jackson-Norsett's own construction (one processor per Euler sequence, p processors) the two halvings together give
  about p/4. Suggest saying "halves it again, after pairing".
- Ketcheson-bin Waheed, arXiv:1305.6165 (text of the version dated March 18, 2014, read through alphaXiv; I could not
  confirm the version label "v3"): Table 1 gives for Ex-Midpoint s = (p^2+4)/4, s_seq = p, P = ceil((p+2)/4), and for
  Ex-Euler P = ceil(p/2). Section 2.1 states that smoothing is not used, and Algorithm 2 uses the step numbers 2k,
  k = 1..p/2. So the [Q] is correct and the method matches the one checked above. Ketcheson-bin Waheed define P as
  the number of processes needed for the optimal speedup s/s_seq and do not give a schedule; the proof above supplies it.
- Kiehl Lemma 3.1 (p. 400) also names midpoint extrapolation with h_i = h/(2i) and the smoothing step omitted as
  reaching s_p = p; correct as the note states.

**Values of P(p)** (S(p) from `stage_bounds.md`: S(5..8) = 6, 7, 9, 11; lower bound (S(p)-1)/(p-1), since the first
time unit holds only one distinct stage):

| p | lower bound | upper bound | note says |
|---|---|---|---|
| 1-4 | 1 | 1 (classical methods with s = p) | 1 (correct) |
| 5 | 5/4 -> 2 | 2 (item 1, item 2) | 2 (correct) |
| 6 | 6/5 -> 2 | 2 (midpoint extrapolation, 10 stages) | 2 (correct) |
| 7 | 8/6 -> 2 | 4 (Euler extrapolation, ceil(7/2); KbW Table 1) | [2, 4] (correct) |
| 8 | 10/7 -> 2 | 3 (midpoint extrapolation, 17 stages) | {2, 3} (correct) |

Also correct: a depth-7 method on two processors has at most 1 + 6*2 = 13 distinct stages (note, Consequence 2a).

## 4. Butcher 1969, "The effective order of Runge-Kutta methods" (LNM 109, pp. 133-139)

All seven pages read from the page images. The [Q] items on pp. 133-139 are correct as stated (opening statement
p. 133; products and inverses pp. 133-134; definition p. 134; theorem with b = ed, c = d^{-1}e, pp. 134-135; 17
conditions for order 5, restricted methods, closure under products and inverses p. 135; theta_1..theta_4 and the
order-5 vector (1, 1/4, 1/5, 1/15) p. 136; family with lambda != 0, mu not 0, 2/5, 7/8, 1, and the example p. 137;
alpha = 1/3200, beta = -1/600 and "a of order 4, b and c of order 3" p. 138; the "Butchered solution" p. 139; no
reference list).

`check_butcher1969.py` (log `check_butcher1969.log`) and `butcher1969_family_variants.py` (log
`butcher1969_family_variants.log`), exact/symbolic:

- **Example (lambda = 1/5, mu = 1/2)**: nonzero entries as the note lists; c = (0, 1/5, 2/5, 1/2, 1); classical order
  exactly 4 (8 conditions through order 4 hold, 4 of 9 order-5 conditions hold, 5 fail); theta = (1, 1/4, 5/24, 1/15).
  It satisfies the four restricted conditions. Confirms the note's [N].
- **Misprint theta_2 = 1/2 -> 1/4: confirmed.** With theta_1(d) = 0 all cross terms in the composition rule vanish,
  so theta_2(ed) = theta_2(e) + theta_2(d) = 1/4 + theta_2(d) (theta(e) is the order-5 vector), and theta(da) = theta(ed)
  gives theta_2(a) = 1/4. The example has theta_2 = 1/4, and the corrected family below has theta_2 = 1/4
  identically. Both places the note names print 1/2 (p. 136, theta_2(ed); p. 137, condition (3)).
- **Further misprint on p. 137 (not in the note):** the condition on d is printed theta_3(a) = 1/15 + 4 theta_2(d).
  From p. 136 (theta_3(ed) = 1/5 + theta_3(d) + 4 theta_2(d)) and Butcher's own computation at the bottom of p. 137
  (theta_2(d) = (1/4)(5/24 - 1/5) = 1/480), it should be 1/5 + 4 theta_2(d).
- **Further misprint in the family on p. 137 (not in the note):** as printed (a52 = 125(2mu-1)/(75(5mu-2))) the family
  does not satisfy the conditions for general mu: theta_1 = (350mu - 139)/(72(5mu - 2)), not 1, and the stage-order
  and D-type conditions fail. With the denominator 72 instead of 75 (a52 = 125(2mu-1)/(72(5mu-2))), the family
  satisfies all four restricted conditions and theta = (1, 1/4, (13 - mu)/60, 1/15) identically in lambda, mu (at
  mu = 1/2, theta_3 = 5/24 as Butcher states). The example is unaffected because a52 = 0 at mu = 1/2. If the note's
  family is ever used, the 72 must be used. (I checked only that the corrected family satisfies the conditions, not
  Butcher's "necessarily", i.e. that every restricted 5-stage solution is in it.)
- **Reading of the restricted conditions** (the note marks it as its own reading): printed on p. 135 as a_{s1} = 0;
  sum_{j,k} a_ij a_jk = (1/2)(sum_j a_ij)^2 for i != 1; sum_i a_si a_ij = a_sj (sum_i a_si - sum_i a_ji) for j != s;
  sum_{i,j} a_si a_ij a_j1 = 0. Two small corrections: (i) the D-type condition is printed for j != s, and since the
  columns are j = 0..s-1 this excludes no column (it holds for all columns in the example and in the corrected
  family); the note's "columns other than the last" is not what is printed. (ii) The fourth condition is cubic in the
  coefficients (b A a_{.,1} = 0 in matrix form), not quadratic.
- Starting and finishing methods b, c (p. 138): classical order 3 each (as Butcher states), and theta(b) =
  (1, 121/480, 5/24 + alpha, 1/15 + beta), theta(c) = (1, 119/480, 1/5 - alpha, 1/15 - beta) with alpha = 1/3200,
  beta = -1/600, exactly as printed. Both are restricted methods.
- Butcher 2016 (Subsection 388): Lemma 388A (beta(tau) = 0 may be assumed), Table 388(I), the effective-order-5
  derivation with C(2)-type assumptions (and b-weighted conditions on column 2), tableau (388e), and the
  effective-order-4 method with convenient stepsize change are all there. Correct.
- [H] items (no lower bound in the paper, nothing on effective order >= 6, no references): consistent with my reading.

## 5. Sommeijer 1993 (Appl. Numer. Math. 13, 221-240)

- [Q] items checked against the text: effective stages (p. 222); Definition 2.1 (p. 223); PIRKN construction
  (2.4)-(2.5), (m+1)s stages in m+1 effective stages on s processors (pp. 224-225); Theorem 2.2, order
  min(p, 2m+q) (p. 225); (2.6b), A = A_RK^2, b^T = b_RK^T A_RK, d = b_RK, citing Hairer 1979 (p. 226, page image);
  Section 2.3 (p. 226): order of an s-stage explicit RKN method cannot exceed 2s, attained only for s = 1, stated
  without proof or reference; Table 3 (p. 229) (m, s, order) = (1,2,4), (2,3,5), (3,4,8), (4,5,9), (5,6,12);
  p. 230: N4 (Nystrom 1925, order 4, 3 stages), H8 (Hairer [11], 1977, order 8, 8 stages), H10 (Hairer [13], 1982,
  order 10, 11 stages), BG8 (Beentjes-Gerritsen, order 8, 9 stages); p. 222: H10 needs 11 evaluations versus at
  least 17 for known RK methods of order 10, and the embedded pairs listed; Conclusions pp. 238-239. All correct.
- **The note's proof of order <= 2 x depth: correct.** On y'' = lambda y with z = h^2 lambda, depth k gives A^k = 0,
  Y = sum_{j<k} (zA)^j (e y_n + c h y'_n). The y_n-coefficient of y_{n+1} is a polynomial of degree <= k in z, while
  the exact one is sum_j z^j/(2j)!, so the term z^{k+1}/(2k+2)! = O(h^{2k+2}) is missing: p1 <= 2k+1. The
  y_n-coefficient of y'_{n+1} is (z/h) times a polynomial of degree <= k-1, while the exact one is
  (1/h) sum_j z^{j+1}/(2j+1)!; the missing term is O(h^{2k+1}): p2 <= 2k. So order <= 2k <= 2s. The argument does not
  use any relation between c and A. The consequences are also right: Gauss-based PIRKN with s = p/2 and
  m = p/2 - 1 iterations has blocks at levels 0..m, so depth p/2 on p/2 processors; for odd p, Radau-IIA-based PIRKN
  with s = (p+1)/2 gives depth (p+1)/2 on (p+1)/2 processors. The remark that the first level can hold s distinct
  stages Y_i = y_n + c_i h y'_n (so the count is s <= depth x processors) is correct.
- **Known methods and attributions:** as above; HNW I, Section II.14, Table 14.2 (p. 285) gives Nystrom's order-5
  method with 4 stages and states that it needs only four evaluations. `check_rkn_small.py` (log `check_rkn_small.log`,
  mpmath, 50 digits, a nonlinear coupled test problem) confirms the local-error orders: N4 has local errors O(h^5)
  in y and y' (order 4); the Table 14.2 order-5 method has O(h^6) (order 5). I did not have the H8 and H10
  coefficients, so those two are checked only as attributions.
- [H] "Sommeijer does not use trees": correct; the order proof is the fixed-point recursion, and the stability analysis
  uses b A^{j-1} e = 1/j! (p. 227).

## 6. DOIs (`crossref_check.py`, log `crossref_check.log`)

All 18 DOIs given in the three notes were looked up on Crossref. Each resolves to the paper named in the note, with
matching authors, journal, volume, pages and year: the four parallel papers, Skeel-Tam 1992, Tam-Skeel 1993,
van der Houwen-Sommeijer 1991, Burrage 1995 (book), Butcher 1969, Butcher-Sanz-Serna 1996, Butcher 1972,
Butcher-Chartier 1999, Blanes-Casas-Ros 1999, Sommeijer 1993, Hairer-Wanner 1975, Hairer 1976/77 (Crossref: issue
of September 1976; Sommeijer cites 1977, as the note says), Hairer 1982, Calvo-Sanz-Serna 1992.

## 7. Minor points in other [Q] statements (no change of substance)

- Norsett-Simonsen p. 109: the paper writes that the order can equal the number of stages when the number of stages
  is "less than 4" (sic); the note's paraphrase "up to 4 stages" is the correct fact but not literally what is
  printed. Similarly Iserles-Norsett p. 469 write "more than five stages" (sic) where four is meant.
- Kiehl: the assumption list on p. 398 does not include unlimited processors; that assumption is on p. 399 ("enough
  processors") and in the Conclusion (p. 408). Put "pp. 398-399".
- "Comparison with our bounds": "all four prove only depth >= p" — Norsett-Simonsen state Theorem 2 but defer the
  proof to Iserles-Norsett.
- Everything else I checked matches: Iserles-Norsett Theorem 1 and its proof via g_k = A^k c (p. 469), the MIMD
  remark (p. 468), "explicit methods gain little" (p. 470); Jackson-Norsett definitions (p. 54), Theorems 2.1, 3.1,
  3.2 (pp. 55-57), p. 59 (5-stage 3(4) pair vs 4-parallel 2-processor pair; Owren-Zennaro 4, 6, 8; 11, 16, 22),
  Theorem 4.3; Kiehl Lemma 3.1 with the credit to Norsett-Simonsen or Skeel-Tam (p. 400), Theorem 3.4 and Remark 3.5
  (p. 401), Remark 3.8 (p. 403), Lemma 4.1 (p. 405), Theorem 5.2 with the gcd check for s <= 30 and Remark 5.4
  (p. 407), Section 6 (r > p/2 for parallel extrapolation, [24] = van der Houwen-Sommeijer 1991 for r < p/2, p. 408).

## Files in this folder

- `rktrees.py`: rooted trees, elementary weights, order report and levels (exact rationals); own code.
- `check_ns_butcher5.py`, `check_ns_butcher5.log`: item 1.
- `check_jn_fig3.py`, `check_jn_fig3.log`: item 2.
- `check_midpoint_extrap.py`, `check_midpoint_extrap.log`: item 3.
- `check_butcher1969.py`, `check_butcher1969.log`, `butcher1969_family_variants.py`,
  `butcher1969_family_variants.log`: item 4.
- `check_rkn_small.py`, `check_rkn_small.log`: item 5.
- `crossref_check.py`, `crossref_check.log`: item 6.

All scripts run in under 1 s each on the laptop (except the Crossref lookup, network-bound).
