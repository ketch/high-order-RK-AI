# Literature on explicit RKN stage counts, second batch (2026-12-11)

One research agent. The second pass ("[literature 2026-12-11]") was checked once, `../checks/rkn_lit_a/CHECK.md` (holds
with corrections, applied and marked "[corrected, check rkn_lit_a]"); the Battin and Albrecht sections at the end were
checked once in the second round of the same check (corrections marked "[corrected, check rkn_lit_a, round 2]"). Continues `LITERATURE.md` (Sommeijer 1993). The table of known (order, stages) pairs
is in `NOTES.md` Section 1. Labels: [Q] stated in the source at the location given; [R] bibliographic record or abstract
only (the paper itself was not opened); [H] my reading. **[literature 2026-12-11]** Also [X] exact check here, [N] check here in
floating point at the stated precision.

## Opened

- **Hairer, Norsett, Wanner, *Solving ODEs I*, 2nd ed., Section II.14** (`literature/hairer vol1.pdf`).
  - (14.8): explicit Nystrom methods for y'' = f(x, y); Definition 14.1 (order p: both y and y' errors O(h^{p+1})).
  - Definition 14.11 (SN-trees) and Theorem 14.12 (order conditions with 1/((rho+1)gamma) for bbar, rho <= p-1, and 1/gamma
    for b, rho <= p); Table 14.3 lists the 13 SN-trees of order <= 5 [Q]. Reproduced exactly by `rkn_trees.py` [X].
  - Table 14.2: Nystrom's order-4 method with 3 stages and order-5 method with 4 stages [Q]; text p. 285: the order-5
    method needs four evaluations, against six for RK methods [Q].
  - Lemmas 14.13, 14.14 and (14.26)-(14.29): simplifying assumptions bbar = b(1-c), abar 1 = c^2/2 and their
    generalizations; p. 293 sketches the construction of order 5 with 4 stages [Q].
  - p. 290: with abar_ij and a_ij both free (y'' = f(x, y, y')), the RK conditions are a subset of the Nystrom
    conditions, so the extra freedom cannot raise the order [Q]; Exercise 3 [Q].
  - p. 294: embedded pairs: Fehlberg (1972); Bettis (1973) 5(4); Dormand-Prince (1978) 7(6); Filippi-Graf (1986) 8(7),
    9(8), 10(9), 11(10); Dormand-El-Mikkawy-Prince (1987) 8(6) and 12(10) [Q]. No stage counts are given there.
  - Exercise 5 (p. 301): extrapolation gives order p = 2k with p^2/8 + p/4 + 1 stages [Q].
  - No lower bound on stage counts in Section II.14 [H, read pp. 283-301].

## Opened in a second pass [literature 2026-12-11]

The user downloaded six papers; all were read (Hairer-Wanner 1976 only in its summary and Section 10). Page numbers are
those of the journals. Hairer writes the methods with "s" where s-1 is the number of evaluations per step, so his s is
our number of stages plus one; in all of Hairer's methods below the last stage has a nonzero y' weight, so his counts
equal ours. The order of every method with printed coefficients was checked here with `check_method.py` (files in
`methods_known/`, named in `NOTES.md` Section 6).

- **Hairer, Wanner, *A theory for Nystrom methods*, Numer. Math. 25 (1976) 383-400, doi:10.1007/BF01396335**
  (`literature/BF01396335.pdf`).
  - Summary (p. 383): the tables of order conditions up to order 7 in Bettis (1972) contain errors; the N-tree theory
    gives the correct ones. Systems y'' = f(y, y') (p. 383).
  - Section 10 (pp. 399-400): for y'' = f(y, y') a Nystrom method cannot gain order over RK with the same number of
    evaluations; for y'' = f(x, y) it can, "order 6 with only 5 function evaluations" (p. 400), with one explicit
    rational method, nodes 0, 1/5, 1/2, 4/5, 1 [Q]. Checked: order 6 exactly [X]; it is entry by entry our
    `methods/s5_p6_exact_q15.txt` [X].
  - No lower bounds.
- **Hairer, *Methodes de Nystrom pour l'equation differentielle y'' = f(x, y)*, Numer. Math. 27 (1977) 283-300,
  doi:10.1007/BF01396178** (`literature/BF01396178.pdf`). Class y'' = f(x, y).
  - The abstract (p. 283) says: all methods of order s for s = 2, 3, 4; one-parameter methods of order s for s = 5, 6;
    special methods of order s-1 for s = 8, 9 (s-1 evaluations). The earlier summary of the abstract in this file and in
    `NOTES.md` ("orders not stated") was a misreading.
  - Lemma 4, Definition 8 (pp. 286-289): for distinct nodes, abar_si fixed by quadrature, the a_ij are fixed uniquely by
    linear (Vandermonde) systems; with a_si = abar_si (1 - alpha_i) only the y' conditions remain (Lemmas 6, 7).
  - Theorem 9 (p. 289): order s for s = 2, 3, 4 under one condition on the nodes. Theorem 11 (p. 289): order 5 with 4
    evaluations. **Theorem 14 (p. 291): order 6 with 5 evaluations** (s = 6) for distinct nodes with alpha_1 = 0,
    alpha_5 = 1 and one condition on alpha_2, alpha_3, alpha_4. p. 297: explicit one-parameter family with nodes
    0, alpha, 1/2, 1-alpha, 1 (formulas for all a_ij); p. 298, Table 5: alpha = 1/4 ("already given by Albrecht [4]",
    i.e. Albrecht, ZAMM 35 (1955) 100-110; [corrected, check rkn_lit_a] read later, see the Albrecht section below: his eq. (2.1) is this method), 1/5, 1/2 - sqrt(3)/6, and Fehlberg's RKN 6(7) for comparison.
    Checked: alpha = 1/4, 1/5, 1/3 have order 6 exactly and are our `s5_p6_exact_q14`, `q15`, `q13` [X]. [corrected, check rkn_lit_a]
    Hairer lists 1/4, 1/5 and 1/2 - sqrt(3)/6 [corrected, check rkn_lit_a, round 2]; alpha = 1/3 is a member of his p. 297 formulas that he does not
    list.
  - Section 3, p. 291: with s = 7 (6 evaluations) **no order-7 method could be found**; the N-tree 20 (his Table 2) caused
    the difficulty. No impossibility is claimed. Theorems 20, 21 (p. 293): order 7 with 7 evaluations, order 8 with 8.
    Tables 6, 7 (p. 299), nodes p. 298 (order 7: alpha_2 = 1/2 and the 6-point Lobatto nodes) and p. 300 (order 8:
    0, 5/14, 5/7, 1/7, 1/2, 6/7, 2/7, 1). Checked: Table 6 has order 7 [N, residual 6e-21]; Table 7 has
    order 8 exactly after converting the values to fractions (denominators < 4 x 10^5) [X]. [corrected, check rkn_lit_a] Hairer prints 21
    significant digits; the stored Table 6 file holds them rounded to 20 digits, and the Table 7 fractions agree with 20
    of the 21 printed digits (three entries, A(6,1), A(7,1), A(8,6), differ by one unit in the 21st digit). All
    constructions assume distinct nodes (Definitions 8, 17) [H: inferred from the definitions; p. 291 says only that no
    order-7 method was found].
  - Section 4 (pp. 293-296): lower bounds: no order 3 with 1 evaluation (p. 293), no order 4 with 2 (p. 294), no order 5
    with 3 (Lemma 23, p. 296); also all methods of maximal order for 1, 2, 3 evaluations. Nothing on order 6 with 4
    evaluations or more.
  - Remark p. 300: an order-10 method with 11 evaluations is announced (= Hairer 1982).
- **Hairer, *A one-step method of order 10 for y'' = f(x, y)*, IMA J. Numer. Anal. 2 (1982) 83-94,
  doi:10.1093/imanum/2.1.83** (`literature/2-1-83.pdf`).
  - p. 83: s-1 is the number of evaluations; the method has s = 12, i.e. 11 evaluations; 440 equations (abstract).
  - **p. 84: "Battin (1976) has shown that for a seventh-order method one needs at least 7 function evaluations."**
    Hairer adds that excluding order 10 with s = 10 (9 evaluations) by the same technique is very likely possible, and
    that order 10 with s = 11 (10 evaluations) is an open question. The reference (p. 93) is R. H. Battin, *Resolution of
    Runge-Kutta-Nystrom condition equations through eighth order*, AIAA J. 14 (1976) 1012-1021 (doi:10.2514/3.7183; [corrected, check rkn_lit_a]
    confirmed by Crossref and by the scan). Read later: see the Battin section at the end of this file.
  - Construction (pp. 84-87): nodes with repetitions alpha_8 = alpha_4, alpha_9 = alpha_3, alpha_10 = alpha_1 = 0 and
    alpha_11 = 1; alpha_4..alpha_7 a permutation of interior 6-point Lobatto nodes (p. 85). Tables 2, 3 (pp. 91-92):
    two methods, 21 significant digits ([corrected, check rkn_lit_a] stored rounded to 20). Checked Table 2: order 10 [N, residual 6e-21; order-11 conditions 2e-6]. Its y' weight of
    stage 1 is 0 but stage 1 is used by later stages, so it has 11 stages in our sense.
- **Dormand, El-Mikkawy, Prince, *Families of Runge-Kutta-Nystrom formulae*, IMA J. Numer. Anal. 7 (1987) 235-250**
  (`literature/7-2-235.pdf`; doi:10.1093/imanum/7.2.235 by the journal's pattern and the download URL
  academic.oup.com/imajna/article/7/2/235; the DOI is not printed on the scan; [corrected, check rkn_lit_a] confirmed by Crossref). Class y'' = f(x, y).
  - FSAL convention (3.1), p. 238: c_s = 1, bhat_s = 0, a_sj = bhat_j, so s-1 new evaluations per step; names such as
    RKN6(4)6FM give s. [corrected, check rkn_lit_a] DEP (p. 240) call this number "the number of function evaluations"; it is s, the
    number of stages including the FSAL stage, whereas Filippi-Graf's k counts evaluations per step.
  - RKN4(3)4FM (Table 3, p. 240) and **RKN6(4)6FM = DEP6(4)** (Table 5, p. 244): 6 stages, order 6, y' weight of
    stage 6 is 1/12, so 6 stages in our sense (5 evaluations per step). Checked: the sixth-order formula has order 6
    exactly [X]. Section 4 (p. 241): with s = 5 no distinct fourth-order y' formula for a 5(4) pair was found; this
    concerns embedded pairs, not the order of a single formula. No statement on order 6 with 5 stages.
- **Dormand, El-Mikkawy, Prince, *High-order embedded Runge-Kutta-Nystrom formulae*, IMA J. Numer. Anal. 7 (1987)
  423-430** (`literature/7-4-423.pdf`; doi:10.1093/imanum/7.4.423, same remark; [corrected, check rkn_lit_a] confirmed by Crossref). Class y'' = f(x, y).
  - RKN8(6)9FM (Table 1, p. 425; text p. 426): FSAL, s = 9; the eighth-order formula has bhat_9 = bhat'_9 = 0, so it
    is an **8-stage method of order 8** in our sense (8 evaluations per step); the order-6 formula uses all 9 stages.
    **Misprints in the scan** (each checked at 600 dpi): a_73 is printed -6663147/3320675, which gives order 2 and a row
    sum different from c_7^2/2; with -6663147/3220675 the eighth-order formula has order 8 exactly [X]. b'_7 is printed
    1610737/402071040; with 1610737/40207104 (then sum b' = 1 and b = b'(1-c)) the sixth-order formula has order 6
    exactly [X]. The corrected values are my inference from these checks.
  - p. 426: El-Mikkawy's thesis (1986) has a 7(6) pair with FSAL and s = 8.
  - **RKN12(10)17M**, p. 426: started with s = 18 and FSAL, but c_16 = c_17 = 1, and the authors chose a
    17-stage process without FSAL. Coefficients not printed. [corrected, check rkn_lit_a] So order 12 with **at most** 17 stages in our
    sense: without the coefficients it cannot be seen whether the y' weight of stage 17 is nonzero. p. 427: Filippi-Graf's RKN11(10) uses 18 stages with FSAL,
    so both use 17 evaluations per step.
- **Filippi, Graf, J. Comput. Appl. Math. 14 (1986) 361-370** (`literature/1-s2.0-0377042786900737-main.pdf`). Class
  y'' = f(x, y).
  - pp. 361-362: stages f_0..f_n; with alpha_n = 1 and gamma_nj = c_j (FSAL) the evaluations per step drop from n+1 to n.
    Table 1 names pairs "RKN i(j)-k" with k evaluations per step: 8(7)-9, 9(8)-11, 10(9)-14, 11(10)-17 (new), and older
    p(p+1) pairs up to 11(12)-20. [corrected, check rkn_lit_a] With FSAL a k-evaluation pair has k + 1 stages, so [Q] gives order 10 with
    at most 15 and order 11 with at most 18 stages; 14 and 17 (leaving out the FSAL stage, as in the printed 9(8)-11
    pair) are [H].
  - Only RKN 9(8)-11 is printed (Table 2, pp. 368-369, 28 digits): its order-9 formula uses f_0..f_10 (y' weight of
    f_10 is 0.030), so **order 9 with 11 stages**; f_11 enters only the error estimate. Checked: order 9 [N, residual
    6e-29], from the OCR text with obvious letter/digit fixes, one digit read from the image and two exponent markers
    fixed by digit count. No lower bounds.

## Records or abstracts only (first pass; superseded where the paper was opened above)

- E. Hairer, *Methodes de Nystrom pour l'equation differentielle y'' = f(x, y)*, Numer. Math. 27 (1977) 283-300,
  doi:10.1007/BF01396178 [R, University of Geneva archive, unige:12535]: methods of all orders for s = 2, 3, 4,
  one-parameter methods for s = 5, 6, and special methods of order s-1 for s = 8, 9, where s-1 is the number of
  evaluations per step (summary of the abstract). So order 7 with 7 and order 8 with 8 evaluations [R]. **[literature 2026-12-11]** Paper now read (above); the abstract says "of order s" for s = 5, 6 as well.
- E. Hairer, G. Wanner, *A theory for Nystrom methods*, Numer. Math. 25 (1976) 383-400, doi:10.1007/BF01396335 [R,
  unige:12534]: theory of Nystrom trees; notes errors in earlier tables of conditions up to order 7. **[literature 2026-12-11]** Read (above).
- E. Hairer, *A one-step method of order 10 for y'' = f(x, y)*, IMA J. Numer. Anal. 2 (1982) 83-94,
  doi:10.1093/imanum/2.1.83 [R, publisher page]: 440 nonlinear equations solved; the abstract gives no stage count
  (Sommeijer gives 11, `LITERATURE.md`). **[literature 2026-12-11]** Read (above): 11 confirmed.
- J. R. Dormand, M. E. A. El-Mikkawy, P. J. Prince, *High-order embedded Runge-Kutta-Nystrom formulae*, IMA J. Numer.
  Anal. 7 (1987) 423-430, doi:10.1093/imanum/7.4.423 [R]: pairs 8(6) and 12(10). (Corrected after the checks of 2026-12-11: checker B gives
  doi:10.1093/imanum/7.2.235 for a 1987 paper of these authors; which DOI belongs to which paper is unconfirmed. **[literature 2026-12-11]** Resolved above: 7.2.235 is *Families of
  RKN formulae* (DEP6(4)), 7.4.423 is this paper (8(6) and 12(10)); 17 stages for 12(10) confirmed in the paper. Their
  FSAL 6(4) pair and that of Papakostas-Tsitouras 1999 use 5 evaluations per step but are 6-stage methods.) A MATLAB File Exchange page
  implementing the 12(10) pair (RKN1210) states 17 function evaluations per step [secondary, not checked in the paper].
- E. Fehlberg, NASA TR R-381 (1972), NTRS record 19720012011 [R]: classical eighth- and lower-order RKN formulas with
  stepsize control for y'' = f(t, y); formula tables not read.
- S. Filippi, J. Graf, J. Comput. Appl. Math. 14 (1986) 361-370 [R, HNW bibliography]. **[literature 2026-12-11]** Read (above).

## Searches without result

Web and alphaXiv searches (2026-12-11) for lower bounds / order barriers / minimal stage numbers of explicit RKN methods
for y'' = f(t, y): nothing beyond Sommeijer's unproved "order <= 2s" (`LITERATURE.md`). One result concerns RKN
*splitting* methods (minimum 17 stages at order 8 for that class, arXiv 2202.01541, not opened), a different class.
**[literature 2026-12-11]** The only lower-bound statement found in the papers read in the second pass is second-hand:
Hairer 1982, p. 84, citing Battin 1976 for "order 7 needs at least 7 evaluations" (see above). [corrected, check
rkn_lit_a] Battin 1976 was read later (last section): its argument (an outline) assumes distinct nodes p_1..p_5 and simplifying
assumptions; the one repeated node it treats, p_1 = p_0 = 0, is a copied stage [corrected, check rkn_lit_a, round 2].

## Battin 1976 (read 2026-12-11)

R. H. Battin, *Resolution of Runge-Kutta-Nystrom condition equations through eighth order*, AIAA J. 14 (8) (1976)
1012-1021, doi:10.2514/3.7183 (`literature/3.7183.pdf`; the DOI is printed in the download stamp on every page and
matches the file name). Read in full as page images. Class: x'' = f(t, x) (p. 1012).

- **Setting and counting** (pp. 1012-1013). Stages k_0..k_{n-1}, nodes p_i, abar = c_ij (with c_i0 fixed by the row
  sum q_i), y weights a_i, y' weights b_i; "n is the number of stages, i.e., the number of evaluations of f". Every
  stage is counted, as in our notes. p. 1014, item 4: a variant with n = m stages, p_0 = 0, p_{m-1} = 1 and
  c_{m-1,j} = a_j (FSAL: m evaluations in the first step, m-1 afterwards); its counts are given separately ("first
  stage only", Tables 3, 5).
- **Assumptions.** (i) a_i = (1 - p_i) b_i (Observation 1, p. 1013; "we always have a_i = (1 - p_i) b_i", p. 1016).
  (ii) Distinct nodes: Observation 2 (pp. 1013-1014) solves the quadrature equations with a Vandermonde matrix and notes
  that its nonvanishing is equivalent to p_i != p_j; all later residues have Vandermonde determinants, differences
  p_ij and weights b_i in the denominators. (iii) For orders 6-8 the condition equations are those of Table 6
  (p. 1017), written for **p_0 = 0, q_i = p_i^2/2 (abar 1 = c^2/2), a_i = (1 - p_i) b_i** (table heading). The
  equations for p_0 != 0 are derived only for m <= 5 (Tables 2, 4; p. 1016).
- **Order 7 with 6 stages** (pp. 1018-1019; residues in the Appendix, pp. 1020-1021). Within (i)-(iii), the
  consistency conditions are reduced to four cases. Case 3 uses "p_5 cannot be one"; Case 4 ends with P(p_j) = 0 for
  j = 1, 3, 4, 5, "which is possible only if two of the p_j's are equal" (P a fixed cubic), and the section ends "we
  reluctantly conclude that a seventh-order, six-stage algorithm does not exist" (p. 1019). [corrected, check rkn_lit_a, round 2] The argument is an
  outline: the residues are given without proof (Appendix: only row and column operations), the derivation divides by
  b_2..b_5 and then settles b_5 = 0 (Case 3) with "it is easy to see", and Case 4 assumes "for the moment" b_2 = 0.
  So Battin argues (in outline) the case of 6-stage methods with **distinct nodes p_1..p_5, c_1 = 0, abar 1 = c^2/2
  and bbar = b(1 - c)** (and, implicitly, nonzero weights where they are divided by). The only repeated node treated is
  Case 2, p_1 = p_0 = 0: with q_1 = p_1^2/2 this gives k_1 = k_0, a copied stage (effectively 5 stages, excluded anyway
  by Theorem 2 of `NOTES.md`). [H] It does **not** cover our setting. Lemma 5 of `NOTES.md` already excludes
  distinct nodes for (7,6) without any simplifying assumption, and Lemma 6 gives bbar = b(1 - c); the remaining case,
  a (non-degenerate) repeated node, is exactly the one Battin treats as a contradiction. So S_RKN(7) stays open as in
  `NOTES.md` Section 3.9; Battin's result is covered by Lemma 5 together with Theorem 2 [corrected, check rkn_lit_a, round 2].
- **Order 6 with 5 stages** (abstract; pp. 1017-1018; Table 7, p. 1017). General solution within (i)-(iii): p_0 = 0,
  p_4 = 1, L_6(p_1, p_2, p_3, 1) = 0 (i.e. int_0^1 p(p - p_1)(p - p_2)(p - p_3)(p - 1) dp = 0), b_2, b_3, b_4 != 0, two
  free parameters; Albrecht's formula is the case p = (0, 1/4, 1/2, 3/4, 1) (p. 1018). Battin calls the general
  two-parameter solution "a new result" (abstract). Checked [X]: Table 7's formulas evaluated in exact arithmetic
  (script in the scratchpad, file `methods_known/battin1976_o6_s5_table7_albrecht_nodes.txt`) give exactly our
  `s5_p6_exact_q14` at nodes (0, 1/4, 1/2, 3/4, 1), `q15` at (0, 1/5, 1/2, 4/5, 1) and `q12` at (0, 1/2, 1/4, 3/4, 1);
  `check_method.py`: order 6 exactly, observed 6.02, 6.01. So our two-parameter family is Battin's (1976) [Q + X: his claim of generality plus four members, q12-q15, checked
  (q13 by checker A)] [corrected, check rkn_lit_a, round 2], and Battin's
  constraint L_6(p_1, p_2, p_3, 1) = 0 is Hairer's Theorem 14 condition (both are the quadrature condition of degree 5).
- **Other methods** (formulas in free parameters, no numerical tableaux): orders 2, 3, 4 with 1, 2, 3 stages (Table 3,
  p. 1014); order 5 with 4 stages (Table 5, p. 1016: one family with p_1, p_2 = (4 -+ sqrt 6)/10, p_3 = 1, one with p_0 = 0
  and L_5(p_1, p_2, p_3) = 0); order 7 with 7 stages (p. 1019, Table 8: extra assumptions b_1 = 0, A_i^2 = p_i^3/6,
  hence p_1 = p_2/2; five free parameters); order 8 with 8 stages (p. 1020, Table 8: also A_i^3 = p_i^4/24 and p_7 = 1;
  the author "has not succeeded" in computing two residues and states that they vanish for p_7 = 1 "by numerical
  experiment"). Table 1 (p. 1012) summarizes RKN stages 4, 5, 7, 8 for orders 5-8. Stage counts in our sense: the
  last stage has b_{n-1} != 0 in all of them as far as the formulas show (b's are required nonzero in Tables 5, 7, 8);
  I did not construct the order-7 or order-8 members.
- **Lower bounds.** Only the (7,6) nonexistence above. No statement that order 6 needs 5 stages; the abstract and
  p. 1012 say only that (m-1)-stage methods are known to exist through m = 6. Observation 2 (p. 1013) is the remark
  that m quadrature conditions on n = m-1 distinct nodes require one constraint (D_m = 0) on the nodes; it is not a
  stage bound. p. 1012 also quotes Butcher's RK bounds (not RKN).

## Albrecht 1955 (read 2026-12-11)

J. Albrecht, *Beitrage zum Runge-Kutta-Verfahren*, Z. Angew. Math. Mech. 35 (1955) 100-110 (in German;
`literature/Z Angew Math Mech - 1955 - Albrecht - Beitr ge zum Runge‐Kutta‐Verfahren.pdf`). Extract of a 1954
dissertation (TH Hannover; footnote p. 100). Read as page images.

- Section 1 (pp. 100-102): Collatz's general Runge-Kutta ansatz for y^(n) = f(x, y, ..., y^(n-1)) with Taylor matching
  (1.9); the solution (1.10) (Zurmuhl's, 4 auxiliary values, nodes 1/2, 1/2, 1) and, for y^(n) = f(x, y, ...,
  y^(n-2)), (1.11) with 3 auxiliary values (nodes 0, 1/2, 1). For y'' = f(x, y), (1.11) is a 3-stage method matching
  y through h^4 and y' through h^4, i.e. order 4 (Nystrom's order 4 with 3 stages). The introduction (p. 100) says
  that in the general case the Taylor expansion shows no better formulas than Zurmuhl's can be set up; this concerns
  the general class with y' in f, not y'' = f(x, y), and no proof of a stage bound is given.
- **Section 2, eq. (2.1), p. 103: a 5-stage method for y'' = f(x, y)** (k_0..k_4, nodes 0, 1/4, 1/2, 3/4, 1, printed
  error terms h^7 for y and h^8 for h y', i.e. order 6), with Table 1 (p. 103: Taylor expansions of the auxiliary
  values) and the ansatz (2.2) (p. 104), which assumes abar 1 = c^2/2 (a_0 + a_1 = 1, ...). y' weights
  (7, 32, 12, 32, 7)/90 (Boole's rule; last weight 7/90 != 0), so **5 stages in our sense, order 6**. Transcribed to
  `methods_known/albrecht1955_o6_s5_eq2_1.txt`; `check_method.py`: order 6 exactly, observed 6.02, 6.01 [X]. It is
  entry by entry our `s5_p6_exact_q14` and Hairer 1977's alpha = 1/4 member [X]. Albrecht presents it as an example
  ("z. B.") of what a special ansatz gives; he gives no family, no derivation of the conditions beyond Table 1, and no
  statement that fewer stages are impossible. A numerical example (p. 104) compares (2.1) at h = 0.2 with (1.11) and
  the symmetric rule (4.7) at h = 0.1 ("about the same work").
- Section 4 (pp. 108-109): "symmetric" Runge-Kutta formulas, e.g. (4.7) for y'' = f(x, y); these use values at
  x_{j-1} and x_{j+1} (two-step formulas needing a starting procedure, p. 109), so they are not one-step RKN methods.
- Section 5 (pp. 109-110, "Vordifferentiation"): y' = g(x, y) is differentiated to y'' = f(x, y) and integrated with an
  RKN-like ansatz (5.3) in which y' is recomputed from g, so only the y formula matters; with 2, 3, 4 auxiliary values
  the matching reaches h^4, h^6, h^8 under conditions on the nodes ((5.4), (5.5)). This is a different problem (no y'
  conditions) and gives no RKN stage count.
- Section 3 (pp. 104-108): error bounds for Heun's and Kutta's methods for y' = f(x, y); not relevant here.
- **Lower bounds:** none.
