# Check of the RKN literature pass [literature 2026-12-11] (checker A)

Checked 2026-12-11 by one independent checker. Object: the changes marked "[literature 2026-12-11]" in
`realization/rkn/NOTES.md` and `realization/rkn/LITERATURE2.md`, and the nine new files in
`realization/rkn/methods_known/`. Sources: the six PDFs in `literature/` (`BF01396335.pdf`, `BF01396178.pdf`,
`2-1-83.pdf`, `7-2-235.pdf`, `7-4-423.pdf`, `1-s2.0-0377042786900737-main.pdf`), rendered with `pdftoppm` at 110-400
dpi and read as images; the text layers (OCR) were used only to compare long decimal strings, and differences were
resolved on the images. Labels: [X] exact computation here, [N] floating point here, [V] read on the page image here.
Page numbers are journal page numbers.

## Verdict

**Holds with corrections.** Every quoted statement checked is on the page cited, all transcriptions checked agree with
the print, and both misprints in DEP 1987b Table 1 are as described. None of the six papers proves that order 6 is
impossible with 4 stages. The corrections are minor: wording that goes slightly beyond the page, labels, and two
stage counts that are upper bounds rather than exact counts.

## Corrections

1. **q13 is not one of "Hairer's methods".** NOTES Section 5, row p = 6, says "q13, q14, q15 are Hairer's methods with
   alpha = 1/3, 1/4, 1/5". Hairer 1977 lists alpha = 1/4, 1/5 and 1/2 - sqrt(3)/6 (p. 298) [V]. alpha = 1/3 is a member
   of his p. 297 formulas that he does not list. Suggested: "q13, q14, q15 are the members alpha = 1/3, 1/4, 1/5 of
   Hairer's family (p. 297); Hairer lists 1/4 and 1/5 (p. 298)". (Section 1 already says "coincide entry by entry with
   Hairer's family at alpha = 1/3, 1/4, 1/5", which is correct.)
2. **Date of the upper bound for order 6.** Section 1 says "the upper bound is from 1976 (or 1955)"; Section 5, row 6
   says "upper bound 1976". Hairer 1977, p. 298 [V]: the alpha = 1/4 method "est déjà donnée par Albrecht [4]" (Albrecht,
   ZAMM 35 (1955) 100-110). Make both places say "1976 (Hairer-Wanner), or 1955 (Albrecht, as attributed by Hairer 1977,
   p. 298; not seen)".
3. **Hairer 1977, p. 291, "with distinct nodes".** The page says only: "Pour s = 7 nous n'avons pu trouver une méthode
   d'ordre 7. C'était le N-arbre 20 (Table 2) qui nous a donné des difficultés" [V]. The restriction to distinct nodes
   (and a_si = abar_si(1 - alpha_i)) is inferred from the context (Definition 8, p. 289; Definition 17, p. 292). Section 5,
   row 7, "found no (7,6) method with distinct nodes", should say "found no order-7 method with 6 evaluations (p. 291);
   his search was within methods with distinct nodes (Definitions 8, 17) [H]". Section 1 states this correctly.
4. **Filippi-Graf 10(9)-14: the count 14 is also [H].** NOTES Section 1, row "10, 11 | 14, 17", marks only the 17 as
   [H]. Table 1 of Filippi-Graf (p. 364, footnote a) [V] defines "RKN i(j)-k" with k = f-evaluations per step. With FSAL
   (eq. (4), p. 362) the k-evaluation pair has k + 1 stages. That the order-10 formula leaves out the last stage (so 14
   stages in our sense) is known only for the printed 9(8)-11 pair. For that pair, the heading of Table 2 (p. 368) states
   c^Lambda_11 = 0 and c_11 = 0 [V], so its count of 11 is [Q]. For 10(9)-14 and 11(10)-17 the counts 14 and 17 are
   [H]; the [Q] upper bounds are 15 and 18 stages. (DEP 1987b, p. 427 [V]: "The RKN11(10) uses 18 stages with FSAL".)
   No bound in the notes changes: S_RKN(11) <= 17 follows from S_RK(11) anyway.
5. **DEP RKN12(10)17M: "17 stages" is an upper bound in our sense.** p. 426 [V]: s = 18 with FSAL was tried, "c_16 = c_17
   = 1, and it was thus found preferable to choose bhat'_18 = bhat_18 = b'_18 = b_18 = 0, so that we have a 17-stage
   process without FSAL. ... The coefficients may be obtained from the authors." Without the coefficients we cannot see
   whether bhat'_17 is nonzero. So: order 12 with **at most** 17 stages [Q; order not checked here]. The entry 17 in
   Section 5 (upper bound) is unaffected. Also, NOTES Section 1 line "FSAL pairs (Dormand-El-Mikkawy-Prince,
   Filippi-Graf) have one stage more than evaluations per step" does not apply to RKN12(10)17M, which is not FSAL; the
   row itself says so.
6. **Hairer 1977 Table 7: "fractions that match all printed digits" is not quite right.** Hairer prints 21 significant
   digits (20 after the decimal point), not 20 [V]. Of the 44 nonzero entries, 41 equal the stored fractions to all 21
   printed digits. Three differ by one unit in the 21st digit [X, V]: A(6,1) printed -4.23323615160349854228e-2, while
   -363/8575 = -4.2332361516034985422741e-2; A(7,1) printed 3.22643343051506316811e-3, while 83/25725 =
   3.2264334305150631681244e-3; A(8,6) printed 1.74633123689727463313e-2, while 833/47700 = 1.7463312368972746331237e-2.
   This does not affect the exact order-8 check, but the file header ("each fraction agrees with the printed value to the
   printed digits") and NOTES Section 1 row 8 should say "to 20 of the 21 printed digits (3 entries differ by one unit
   in the last digit)". Similarly, `hairer1977_o7_s7_table6.txt` and `hairer1982_o10_s11_table2.txt` store the printed
   21-digit values rounded to 20 significant digits. All 35 and 73 nonzero entries checked are exact roundings of the
   printed values [N, OCR compared and differences resolved on the images]. "20-digit values transcribed" should read
   "printed 21-digit values rounded to 20 digits".
7. **Beentjes-Gerritsen row (older row of the Section 1 table).** "| 8 | 9 | ... (8 stages + 1 for an embedded order-7
   solution)". By the convention stated just above the table ("the counts below are those of the higher-order formula
   alone"), this row gives 8 stages for the order-8 formula. It duplicates the 8 | 8 row and should read 8 or be
   removed. (Secondary source; not checked in the paper.)
8. **FINDINGS 180 wording (advice).** The six papers support "the upper bound S_RKN(6) <= 5 is classical". They do not
   contain a proof that order 6 is impossible with 4 stages (see below). "The lower bound is ours" should be worded as
   "we found no earlier proof", because the following were not read: Battin 1976 (AIAA J. 14(8), 1012-1021,
   doi:10.2514/3.7183, which according to Hairer 1982 proves the bound for order 7 and covers RKN conditions "through
   eighth order"), Albrecht 1955 (ZAMM 35, 100-110), Fehlberg 1972 (NASA TR R-381), Bettis 1973, Horn 1977 (dissertation,
   UT Austin) and El-Mikkawy 1986 (PhD thesis, CNAA).
9. **Small point (optional).** DEP 1987a, p. 240 [V], says the second number in "RKN4(3)4FM" "indicates the number of
   function evaluations". It is in fact s, the number of stages including the FSAL stage (3 new evaluations per step).
   LITERATURE2 correctly says "names such as RKN6(4)6FM give s". It might help to note that DEP call this "number of
   function evaluations", while Filippi-Graf's k counts evaluations per step.
10. **Battin DOI can now be marked as confirmed.** Crossref (api.crossref.org/works/10.2514/3.7183) returns "Resolution
    of Runge-Kutta-Nystrom condition equations through eighth order", R. H. Battin, AIAA Journal 14, issue 8,
    1012-1021, 1976. This matches the reference in Hairer 1982, p. 93 [V]. NOTES and LITERATURE2 say "per a scilit
    record, not checked".

## What was checked and how

### 1. Transcriptions (nine files)

For each file, three nonzero entries of abar were chosen with Python `random` (seed 20261211). In addition, the last row
and all weights were checked against the printed table [V]. Results (all agree unless stated otherwise):

| file | random entries | last row / weights | result |
|---|---|---|---|
| hairer_wanner1976_o6_s5 | a43 = 16/125, a41 = 14/125, a52 = 14/27 | row 6 of A (1/16, 25/108, 4/27, 25/432, 0); last row of Abar (1/16, 125/432, 8/27, 125/432, 1/16), p. 400 | agree [V]; all 25 entries also equal Hairer's p. 297 formulas at alpha = 1/5 [X] |
| hairer1977_o6_s5_alpha1_4 | a41 = 3/32, a53 = -1/14, a31 = -1/24 | all entries | all 25 entries equal the p. 297 formulas at alpha = 1/4, typed from the 300-dpi image (`hairer77_family.py`) [X] |
| hairer1977_o7_s7_table6 | a61, a42, a71 | A(8,·), Abar(8,·), p. 299 | agree (file = printed value rounded to 20 digits) [V, N] |
| hairer1977_o8_s8_table7 | a62 = -2078/11025, a42 = 3/1225, a76 = 2/175 | A(9,·), Abar(9,·), p. 299 | agree; see correction 6 for three last-digit differences elsewhere in the table [X, V] |
| hairer1982_o10_s11_table2 | a11,4, a11,10 = 0.5, a4,2 | A(12,·), Abar(12,·), p. 91 | agree [V, N]; ALPHA(11) is printed as 1 with a faint print defect in one zero [V] |
| filippi_graf1986_rkn98_o9_s11 | GAMMA(6,0), GAMMA(8,5), GAMMA(10,0) | GAMMA(10,·), GAMMA(11,·), C(·); also GAMMA(7,5), C(6), C(8), which the agent fixed by hand | agree to 28 digits on the 300-dpi images [V] |
| dep1987a_rkn64_6fm_o6_s6 | a52 = -30073/281250, a32 = 1/22, a31 = -1/2200 | row 6, bhat, bhat', Table 5, p. 244 | agree [V] |
| dep1987b_..._o8_s8_corrected | a42 = -9/100, a86 = -705/14272, a76 = 114/1645 | row 8, bhat, bhat' (stages 1-8), Table 1, p. 425 | agree, except a73 (corrected; see below) [V] |
| dep1987b_..._o6_s9_corrected | a74 = 270954/644135, a85 = 13335/28544, a86 = -705/14272 | row 9 (= bhat), b, b' | agree, except a73 and b'_7 (corrected) [V] |

**DEP 1987b misprints** (Table 1, p. 425; rendered at 400 dpi and rotated) [V]:
- a73 is printed **-6663147/3320675**.
- b'_7 is printed **1610737/402071040**; b'_3 is printed 1610737/40207104, and b_7 is printed 1610737/402071040.

Computation [X] (`check_method.py` on variants in this folder, log `run_dep_misprints.log`; `dep_rowsum.py`, log
`dep_rowsum.log`):
- Eighth-order formula with the printed a73 (`dep_o8_printed.txt`): order 2. With -6663147/3220675 (the stored file):
  order 8; local-error test observed order 7.96, 7.98.
- Row 7 sum minus c_7^2/2: 1066103520/17111703929 with the printed a73, and 0 with the corrected value.
- Sixth-order formula with both printed values: order 0. With only b'_7 printed: order 0, and sum b' - 1 =
  -1610737/44674560. With only a73 printed: order 2. With both corrected (the stored file): order 6 (observed 6.02,
  6.01). With the corrected b'_7, sum b' = 1 and b_i = b'_i(1 - c_i) for all i; with the printed b'_7, this fails only at i = 7.

So both misprints are as the agent states, and the corrections are the unique one-digit changes that restore the
conditions. That they are the authors' intended values is an inference, but a strong one.

### 2. Quoted statements

| claim | page | finding |
|---|---|---|
| HW 1976: Bettis' tables up to order 7 contain errors; systems y'' = f(y, y') | p. 383 | holds [V] |
| HW 1976: order 6 with only 5 evaluations, nodes (0, 1/5, 1/2, 4/5, 1); for y'' = f(y, y') no gain over RK | p. 400 (and p. 399, Section 10) | holds [V] |
| Hairer 1977 abstract: "all methods of order s for s = 2, 3, 4"; "methods with one parameter of order s for s = 5, 6"; "special methods of order s - 1 for s = 8, 9"; s - 1 = evaluations | p. 283 | holds [V] |
| Lemma 4 (p. 286), Definition 8, Theorems 9, 11 (p. 289), Lemmas 6, 7 (p. 288) | pp. 286-289 | holds [V] |
| Theorem 14: s = 6, alpha_1 = 0, alpha_5 = 1 and 1/30 - (a2+a3+a4)/20 + (a2a3+a2a4+a3a4)/12 - a2a3a4/6 = 0 give order 6 | p. 291 | holds [V]; the condition is a sufficient condition within the class M (distinct nodes, Definition 8) |
| p. 291: no order-7 method found with s = 7; N-tree 20 caused the difficulty; no impossibility claimed | p. 291 | holds [V] (see correction 3 on "distinct nodes") |
| Theorems 20, 21: order 7 with s = 8, order 8 with s = 9 | p. 293 | holds [V] |
| Section 4: no order s+1 for s = 2, 3, 4 (orders 3, 4, 5 with 1, 2, 3 evaluations); Lemma 23 (no order 5 with s = 4) | pp. 293-296; Lemma 23 on p. 296 | holds [V]. The s = 3 case is a one-sentence argument (p. 294). Nothing on s >= 5 |
| Order-6 family, nodes 0, alpha, 1/2, 1 - alpha, 1, all a_ij given | p. 297 | holds [V]; formulas evaluated at alpha = 1/3, 1/4, 1/5 equal q13, q14, q15 entry by entry [X] |
| alpha = 1/4 "déjà donnée par Albrecht [4]"; methods 1/4, 1/5, 1/2 - sqrt(3)/6, Fehlberg RKN 6(7) | p. 298 | holds [V] |
| Order-7 nodes: alpha_2 = 1/2, the others the 6-point Lobatto nodes; order-8 nodes 0, 5/14, 5/7, 1/7, 1/2, 6/7, 2/7, 1 | pp. 298, 300 | holds [V] |
| Remark: an order-10 method with 11 evaluations is announced | p. 300 | holds [V] |
| Hairer 1982: s - 1 evaluations; 11 evaluations; 440 equations | pp. 83-84 | holds [V] |
| Hairer 1982: "Battin (1976) has shown that for a seventh-order method one needs at least 7 function evaluations"; order 10 with s = 10 "very likely" excludable "with the same technique"; s = 11 "an open question" | p. 84 | holds, quoted verbatim [V] |
| Hairer 1982: alpha_8 = alpha_4, alpha_9 = alpha_3, alpha_10 = alpha_1 = 0, alpha_11 = 1; alpha_4..alpha_7 a permutation of the interior Lobatto nodes | pp. 84-85 | holds [V] |
| Hairer 1982 Table 2: Abar(12,1) = 0, stage 1 used by later stages, Abar(12,11) = 1/30 | p. 91 | holds [V] |
| DEP 1987a: FSAL convention (3.1) | p. 238 | holds [V] |
| DEP 1987a: with s = 5 no distinct fourth-order y' formula (5(4) family) | p. 241 | holds [V]; concerns embedded pairs only |
| DEP 1987a Table 5: bhat'_6 = 1/12 | p. 244 | holds [V] |
| DEP 1987b: El-Mikkawy (1986, PhD thesis, CNAA) 7(6) pair, FSAL, s = 8 | p. 426; reference list | holds [V] |
| DEP 1987b: RKN12(10)17M, 17-stage process without FSAL, coefficients from the authors | p. 426 | holds [V] (see correction 5) |
| DEP 1987b: Filippi-Graf RKN11(10) uses 18 stages with FSAL; both use 17 evaluations per step | p. 427 | holds [V] |
| Filippi-Graf: f_0..f_n, FSAL (4) reduces evaluations from n+1 to n | p. 362 | holds [V] |
| Filippi-Graf: "RKN i(j)-k", k = evaluations per step; new pairs 8(7)-9, 9(8)-11, 10(9)-14, 11(10)-17; older p(p+1) pairs up to 11(12)-20 | pp. 363-364 | holds [V] |
| Filippi-Graf: only 9(8)-11 printed; its order-9 formula uses f_0..f_10 (c^Lambda_11 = 0, c_10 = c_11 = 0, C(10) = 0.0303); f_11 only in the control formula (c^K_10 = -lambda, c^K_11 = +lambda) | pp. 362, 364 (assumptions (III), (V)), 368 (heading of Table 2) | holds [V]; the order-9 formula uses 11 stages |

**Is there a lower bound for order 6 in these papers?** No. HW 1976 contains no lower bounds. Hairer 1977 proves
impossibility only for orders 3, 4, 5 with 1, 2, 3 evaluations (Section 4, pp. 293-296); Section 5 (pp. 296-300)
constructs methods and contains no impossibility statement for s >= 5. Hairer 1982 cites only Battin for order 7.
DEP 1987a/b and Filippi-Graf contain no lower bounds (DEP 1987a, p. 241 concerns embedded 5(4) pairs). Pages I read as
images: HW 1976 pp. 383, 399-400; Hairer 1977 pp. 283, 286, 288-300; Hairer 1982 pp. 83-85, 91; DEP 1987a pp. 235,
238, 240-244; DEP 1987b pp. 423-427 (Table 1 at 400 dpi); Filippi-Graf pp. 361-364, 368-369. For the other pages I
searched the text layers of all six PDFs for "impossib", "not exist", "n'existe", "at least", "lower bound", "minimum
number", "cannot be", "ne peut pas". The only hits are the ones already quoted: HW 1976 p. 400 (y'' = f(y, y')),
Hairer 1977 pp. 293-296 (s <= 4), and Hairer 1982 p. 83 (RK order 10) and p. 84 (Battin) [V, text search]. So the
claim in NOTES ("What these papers do not contain is the lower bound ... unless Battin 1976 contains it") holds, with the
caveat that OCR text search on pages I did not view could miss a statement. See correction 8 for the papers that were
not read.

### 3. Stage-count convention

For each method with printed coefficients, the last stage used by the stated formula has a nonzero y' weight [V]:
HW 1976 1/16; Hairer 1977 alpha = 1/4: 7/90; Table 6: 1/30; Table 7: 53/1200; Hairer 1982 Table 2: 1/30 (Abar(12,1) =
Abar(12,2) = 0, but stages 1 and 2 are used by later stages); DEP 1987a sixth-order formula: bhat'_6 = 1/12 (6 stages,
5 new evaluations); DEP 1987b eighth-order formula: bhat'_8 = 223/7938, bhat'_9 = 0 (8 stages); DEP 1987b sixth-order
formula: b'_9 = 3/20 (9 stages); Filippi-Graf 9(8)-11: C(10) = 0.0303, c^Lambda_11 = 0 (11 stages). So the counts
4|3, 5|4, 6|5, 7|7, 8|8, 9|11, 10|11 in NOTES Sections 1 and 5 follow the convention. The exceptions are corrections 4,
5 and 7.

### 4. DOIs

The scans print "IMA Journal of Numerical Analysis (1987) 7, 235-250", title "Families of Runge-Kutta-Nystrom
Formulae" (download URL .../imajna/article/7/2/235/...), and "(1987) 7, 423-430", "High-Order Embedded Runge-Kutta-Nystrom
Formulae" (URL .../7/4/423/...) [V]. Crossref (api.crossref.org) gives for 10.1093/imanum/7.2.235: "Families of
Runge-Kutta-Nystrom Formulae", Dormand, El-Mikkawy, Prince, IMA J. Numer. Anal. 7(2), 235-250; and for
10.1093/imanum/7.4.423: "High-Order Embedded Runge-Kutta-Nystrom Formulae", same authors, 7(4), 423-430. Both DOIs
are confirmed. (The queries sent only the DOIs.)

### 5. Other statements in the edited sections

Also checked and found supported: the [X] statement that the Theorem 14 condition is linear in alpha_3. It is
satisfied by the q12 nodes (alpha_2, alpha_3, alpha_4) = (1/2, 1/4, 3/4). For (c_2, c_4) = (1/3, 3/5) it gives
alpha_3 = 3/5; for (1/3, 5/7) it gives alpha_3 = 1/3; for (1/3, 4/5) it reduces to -1/900 = 0, so there is no
solution [X, `hairer77_family.py`, log `hairer77_family.log`]. Also supported: "Hairer's s is our number of stages plus
one"; "Section 4 of DEP 1987a concerns embedded pairs"; the Hairer 1982 description of Table 2's zero weights; and
"Battin 1976 has not been read". I found no other overstatement.

## Papers not in `literature/` that would help

- R. H. Battin, *Resolution of Runge-Kutta-Nystrom condition equations through eighth order*, AIAA J. 14(8) (1976)
  1012-1021, doi:10.2514/3.7183. This is the most important one: according to Hairer 1982 it proves that order 7 needs 7
  evaluations, and it may say something about order 6.
- J. Albrecht, *Beiträge zum Runge-Kutta-Verfahren*, Z. Angew. Math. Mech. 35 (1955) 100-110. Possible earliest source
  of the 5-stage order-6 method. (`literature/1987Albrecht.pdf` is P. Albrecht, SIAM J. Numer. Anal. 24 (1987), a
  different paper.)

## Files in this folder

`hairer77_family.py` (+ `.log`): Hairer 1977 p. 297 formulas compared with five stored files, and the Theorem 14
condition. `dep_rowsum.py` (+ `.log`): row sum and weight identities in DEP 1987b. `dep_o8_printed.txt`,
`dep_o6_printed.txt`, `dep_o6_printed_b7only.txt`, `dep_o6_printed_a73only.txt`: method files with the printed
(misprinted) values. `run_dep_misprints.log`: `check_method.py` output for these files and for the two corrected files.

## Second round (2026-12-11): Battin 1976, Albrecht 1955, new files, corrections applied

Sources: `literature/3.7183.pdf` (Battin, AIAA J. 14(8) (1976) 1012-1021; all 10 pages read as images at 130 dpi,
Table 7 at 300 dpi) and `literature/Z Angew Math Mech - 1955 - Albrecht - ...pdf` (pp. 100-104 read as images, eq. (2.1)
at 300 dpi; the other pages searched in the text layer only). Objects: the Battin and Albrecht sections at the end of
`rkn/LITERATURE2.md`, the matching passages of `rkn/NOTES.md`, the files `albrecht1955_o6_s5_eq2_1.txt` and
`battin1976_o6_s5_table7_albrecht_nodes.txt`, and corrections 1-7, 9, 10 above.

**Verdict: holds with corrections** (items R1-R3 below; all minor).

### (a) Battin's (7,6) nonexistence proof (pp. 1018-1019, Appendix pp. 1020-1021)

- **Simplifying assumptions: confirmed [V].** The heading of Table 6 (p. 1017), whose equations the proof uses, reads
  "[p_0 = 0, q_i = 1/2 p_i^2, a_i = (1 - p_i) b_i]". In our notation this is c_1 = 0, abar 1 = c^2/2 and bbar = b(1 - c).
  p. 1016 adds "we always have a_i = (1 - p_i) b_i". The equations for p_0 != 0 exist only for m <= 5 (p. 1016).
- **Distinct nodes: essentially confirmed, with one nuance [V].** The residues R(pi), R(lambda^0), R(phi) (p. 1018)
  have the Vandermonde determinants V_5(p_1) and V_4(p_2) and the products p_2 b_2 ... p_5 b_5 in their denominators.
  So the nodes p_1, ..., p_5 are assumed distinct, and b_2, ..., b_5 and p_2, ..., p_5 nonzero. The final case ends
  with "P(p_j) = 0 for j = 1, 3, 4, 5, which is possible only if two of the p_j's are equal" (p. 1019), and this is
  taken as the contradiction. Case 1 (p_5 = 1) is dismissed because it needs p_4 = 1 as well, again a repeated node.
  - **R1 (nuance).** Case 2 does treat a repeated node: p_1 = 0 = p_0. Under Battin's assumption q_1 = p_1^2/2 this
    gives c_10 = 0, so k_1 = k_0, a duplicated stage (effectively 5 stages). That case is excluded anyway by Theorem 2
    (order 7 needs at least 6 stages). So the phrase "distinct nodes" in LITERATURE2 and NOTES (lines ~98-104, 467) is
    accurate except for this degenerate case. Suggested wording: "distinct nodes p_1..p_5 (the only repeated node
    treated, p_1 = p_0 = 0, duplicates stage k_0 under his assumptions)".
  - **R2 (rigor).** The argument is a sketch. The residues are "given without proof" in the text, and the Appendix only
    outlines row and column operations. The derivation divides by b_2, ..., b_5, yet Case 3 then finds b_5 = 0 and
    settles it with "it is easy to see that the resulting condition equations cannot be satisfied". Case 4 "assume[s]
    for the moment that also b_2 = 0". "Battin proves (7,6) impossible ..." (NOTES, LITERATURE2) would be more accurate
    as "Battin argues (in outline) ...". This does not change any conclusion in the notes.
- **Comparison with our Lemma 5: confirmed [H, from the hypotheses as stated].** Lemma 5 (NOTES 3.7) excludes every
  (7,6) method with all nodes distinct, with no simplifying assumption. Battin excludes distinct p_1..p_5 under
  c_1 = 0, abar 1 = c^2/2 and bbar = b(1-c), plus the degenerate case p_1 = p_0 = 0. Lemma 5 together with Theorem 2
  therefore covers everything Battin covers, and more. The repeated-node case of Section 3.9 is not treated by Battin
  in any non-degenerate form. So S_RKN(7) is not settled by Battin, as NOTES now says.
- **Other lower bounds in Battin: none [V, plus text search].** The only nonexistence statement is (7,6): it is in the
  abstract and on p. 1019, and the text search found no other. "Minimal stage" in the abstract and title is not proved
  except for (7,6). Table 1 (p. 1012) lists the RKN stage counts 4, 5, 7, 8 for orders 5-8 as achieved, not as proved
  minimal. Nothing in Battin says that order 6 needs 5 stages. The abstract: "for mth-order accuracy, (m - 1)-stage
  methods are possible through m = 6". The other quantitative bounds on p. 1012 are Butcher's RK bounds.
- Also confirmed [V]:
  - n = number of stages = number of evaluations of f (p. 1012).
  - FSAL variant, item 4, p. 1014.
  - Order-5 families, Table 5, p. 1016: p_1, p_2 = (4 -+ sqrt 6)/10 with p_3 = 1, or p_0 = 0 and L_5 = 0.
  - Order 7 with 7 stages (Table 8; b_1 = 0, A_i^2 = p_i^3/6, so p_1 = p_2/2).
  - Order 8 with 8 stages, where R(e_5) = R(e_6) = 0 for p_7 = 1 was found "by numerical experiment" (p. 1020).

### (b) Albrecht (2.1) and Battin's Table 7

- **Albrecht 1955, eq. (2.1), p. 103 [V, X].**
  - Five auxiliary values k_0..k_4 with nodes 0, 1/4, 1/2, 3/4, 1. The y' weights are (7, 32, 12, 32, 7)/90, so the
    last weight is 7/90 != 0: **5 stages in our sense**.
  - The printed error terms are h^7 for y and h^8 for h y'.
  - The ansatz (2.2) on p. 104 assumes row sums alpha_i^2/2.
  - All 25 entries equal `s5_p6_exact_q14` and Hairer 1977's alpha = 1/4 member [X, `battin_table7.py`, and the
    comparison in round 1].
  - Albrecht introduces it with "z. B." (for example). He gives no family and no statement that fewer stages are
    impossible. Text search of all 11 pages found no such statement.
- **Battin's Table 7 is the general two-parameter family under his assumptions [V, X].**
  - Constraints (p. 1017): p_0 = 0, p_4 = 1, L_6(p_1, p_2, p_3, 1) = 0, b_2, b_3, b_4 != 0. Two free parameters.
  - That this is the general solution under p_0 = 0, q = p^2/2 and a = (1 - p)b is Battin's claim, from the reduction
    on pp. 1017-1018 ("necessary and sufficient ... p_4 = 1, L_6(p_1, p_2, p_3, 1) = 0").
  - L_6(p_1, p_2, p_3, 1) = int_0^1 x(x - p_1)(x - p_2)(x - p_3)(x - 1) dx is minus Hairer's Theorem 14 condition
    [X, by expansion].
  - I typed Table 7 from the 300-dpi image (`battin_table7.py`, log `battin_table7.log`) and evaluated it exactly.
    At nodes (1/4, 1/2, 3/4) it gives q14; at (1/5, 1/2, 4/5) q15; at (1/2, 1/4, 3/4) q12; at (1/3, 1/2, 2/3) q13. In
    each case all entries are equal, and L_6 = 0 at all four node sets.
  - **Battin is the one who calls it new.** The abstract says: "the general sixth-order algorithm, shown here to have
    two free parameters and to include Albrecht's formula as a special case, appears to be a new result". p. 1018 says
    Albrecht's formula is the special case p = (0, 1/4, 1/2, 3/4, 1).
  - The statement in NOTES that our two-parameter family "is Battin's 1976 family" rests on Battin's claim of
    generality plus these four members. A label such as [Q + X] would be accurate.

### (c) The two new method files

- `albrecht1955_o6_s5_eq2_1.txt`: every entry agrees with the printed (2.1) [V]. All of abar, c, d and b were compared
  at 300 dpi; note that a_51 = 0, since k_4 has no k_0 term.
- `battin1976_o6_s5_table7_albrecht_nodes.txt`: every entry equals my independent evaluation of the Table 7 formulas at
  p = (0, 1/4, 1/2, 3/4, 1) [X]. The header's description of the index mapping (Battin's c_ij = abar, a_i = y weights,
  b_i = y' weights, stage k = k_{k-1}) agrees with pp. 1012-1013.
- Both files equal q14, so the order check of q14 applies to them.

### (d) Corrections 1-7, 9, 10 as applied

All are applied correctly, with these remarks:

- **R3 (small; it goes back to my own suggested wording).** The corrected text for item 1 says "Hairer lists (only)
  1/4 and 1/5". Hairer also lists alpha = 1/2 - sqrt(3)/6 (p. 298). NOTES §1 row 6, NOTES §5 row 6 and LITERATURE2
  line ~57 should read "Hairer lists 1/4, 1/5 and 1/2 - sqrt(3)/6".
- Item 5: NOTES §1 still shows "17" in the stages column of the RKN12(10)17M row. The status column and §5 say "at
  most 17", so "<= 17" in the stages column would be consistent. Cosmetic.
- Items 2, 3, 4, 6, 7, 9 and 10 are applied as stated:
  - 1955 upper bound in both places, with the unread papers listed.
  - p. 291 and [H] inferred from the definitions.
  - <= 15 and <= 18 [Q], with 14 and 17 [H].
  - 21 printed digits and the three last-digit differences, in NOTES, LITERATURE2 and the three file headers.
  - Beentjes-Gerritsen row changed to 8.
  - The DEP naming remark.
  - Crossref confirmation of the DOIs.
- Correction 8 (FINDINGS wording) also appears in NOTES ("for the lower bound we found no earlier proof than Theorem 2
  here").
- LITERATURE2's header says that the Battin and Albrecht sections "are not checked". After this round they are checked
  once, with R1-R3.

### Files added in this round

`battin_table7.py` (+ `battin_table7.log`): Battin's Table 7 typed from the page and compared with six stored files (q12, q13, q14, q15 and the two new files).
