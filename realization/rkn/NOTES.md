# Explicit Runge-Kutta-Nystrom (RKN) methods: least number of stages

Started 2026-12-11 by one research agent (reports to the realization supervisor).

**Checked 2026-12-11** by two independent checkers, `../checks/rkn_a/CHECK.md` and `../checks/rkn_b/CHECK.md`. Both: holds
with corrections. The corrections are applied below and marked **[corrected]**.
Work in progress; sections are filled in as the work proceeds.
**[2026-12-11, supervisor]** Numerical 9-stage methods of order 9 and 10-stage methods of order 10 were found
later the same day: S_RKN(9) <= 9 and S_RKN(10) <= 10 [N], see `order10/NOTES.md` (checked twice; FINDINGS 199).
**[2026-12-11, supervisor]** (7, 6): the branches END only and START only of Section 3.9 are empty over C by hand proofs;
the branch "neither" is empty modulo four primes only. See `order7/NOTES.md` (checked twice; FINDINGS 202). The "iff" for G_i6 in
Section 3.9 should read "if F_i6, T_i6 and all E_kl are empty" (it misses END-only points with c_i = c_6 = 1).
**[2026-12-11, supervisor]** (8, 7): all 41 reduced systems are empty modulo three primes [M], with the structure of
`order8/NOTES.md` Section 2 proved by hand; see `order8/NOTES.md` (checked twice; FINDINGS 209). Not certified over Q.

**Labels.** [P] proved by hand here; [X] exact computation over Q; [M] computation modulo a prime; [N] numerical;
[Q] quoted from a source I opened (location given) or whose bibliographic record I checked; [H] interpretation or
hypothesis.

## 0. Notation

An explicit s-stage RKN method for y'' = f(t, y) (Hairer-Norsett-Wanner I (HNW), Section II.14, (14.8)):
Y_i = y_0 + c_i h y'_0 + h^2 sum_j abar_ij f(t_0 + c_i h, Y_j), y_1 = y_0 + h y'_0 + h^2 sum_i bbar_i f_i,
y'_1 = y'_0 + h sum_i b_i f_i, with abar strictly lower triangular. In these notes A := abar (s x s),
C = diag(c), d := b (the weights of y'_1, a row), b := bbar (the weights of y_1, a row). The row sum A 1 = c^2/2 is
*not* assumed, and c_1 = 0 is not assumed. Order p means local errors O(h^{p+1}) in y and in y' (HNW Definition 14.1).
S_RKN(p) = least s for which an explicit RKN method of order p exists.

## 1. Literature (step 1)

Sources opened: HNW I (`literature/hairer vol1.pdf`, Section II.14, pp. 283-301 of the book), Sommeijer 1993 (through
`LITERATURE.md`, checked). **[literature 2026-12-11]** Opened since (details and page numbers in `LITERATURE2.md`):
Hairer-Wanner 1976 (`literature/BF01396335.pdf`), Hairer 1977 (`literature/BF01396178.pdf`), Hairer 1982
(`literature/2-1-83.pdf`), Dormand-El-Mikkawy-Prince 1987a (`literature/7-2-235.pdf`) and 1987b (`literature/7-4-423.pdf`),
Filippi-Graf 1986 (`literature/1-s2.0-0377042786900737-main.pdf`). Fehlberg 1972 (NASA NTRS record) is still known only
from its record. Searches (web, alphaXiv; 2026-12-11) for lower bounds on the number of stages of explicit RKN
methods found **none** beyond the depth bound order <= 2 x (number of stages) (stated without proof by Sommeijer, p. 226;
proved in `LITERATURE.md` Section 2). **[literature 2026-12-11]** The papers opened since add: Hairer 1977 proves that
order s+1 is impossible with s-1 = 1, 2, 3 evaluations (pp. 293-296; i.e. orders 3, 4, 5 need 2, 3, 4 stages), and
Hairer 1982 (p. 84) states that Battin (1976) showed that order 7 needs at least 7 function evaluations (see below).
[literature 2026-12-11] Battin 1976 and Albrecht 1955 were read later the same day: Battin argues (in outline) the (7,6) case only
for distinct nodes p_1..p_5 under simplifying assumptions; the only repeated node he treats, p_1 = p_0 = 0, duplicates
stage k_0 (below) [corrected, check rkn_lit_a, round 2]; Albrecht has no lower bound.
Absence claims rest on a few searches and on the papers that I could open.

**y'' = f(t, y) (the class studied here).** Order conditions: HNW Theorem 14.12 [Q]: sum_i bbar_i Phi_i(t) =
1/((rho(t)+1) gamma(t)) for SN-trees with rho(t) <= p-1 and sum_i b_i Phi_i(t) = 1/gamma(t) for rho(t) <= p. SN-trees
(Definition 14.11 [Q]): N-trees whose fat vertices have only meagre sons.

**[literature 2026-12-11]** Table rewritten after reading the papers. Stage counts are in the sense of these notes (a
stage is a row of abar with its own f evaluation; the last one counts if its weight is nonzero). Hairer's papers write
the method with "s", where s-1 is the number of evaluations per step (Hairer 1977, p. 283 and abstract; Hairer 1982,
p. 83), so his "s" is our number of stages plus one; in every Hairer method below the last stage has a nonzero y' weight.
FSAL pairs (Dormand-El-Mikkawy-Prince, Filippi-Graf) have one stage more than evaluations per step; the counts below are
those of the higher-order formula alone. [corrected, check rkn_lit_a] This does not apply to RKN12(10)17M, which is not FSAL. DEP 1987a
(p. 240) say the second number in names like RKN4(3)4FM gives "the number of function evaluations"; it is in fact s,
the number of stages including the FSAL stage, while Filippi-Graf's k in "RKN i(j)-k" counts evaluations per step. Files of the checked methods: `methods_known/`.

| order p | stages | source | status |
|---|---|---|---|
| 4 | 3 | Nystrom 1925, HNW Table 14.2 (left) | [Q]; order checked here exactly [X] |
| 5 | 4 | Nystrom 1925, HNW Table 14.2 (right); Hairer 1977 Theorem 11 (p. 289) and p. 296-297 (one-parameter family); Battin 1976, Table 5 (p. 1016) [[literature 2026-12-11]]; HNW p. 285 contrasts this with the six evaluations RK needs | [Q]; order checked here exactly [X] |
| 6 | 5 | Hairer-Wanner 1976, p. 400 (one method, nodes 0, 1/5, 1/2, 4/5, 1, "order 6 with only 5 function evaluations"); Hairer 1977, Theorem 14 (p. 291: M(alpha_1..alpha_5) with distinct nodes, alpha_1 = 0, alpha_5 = 1 and one condition on alpha_2, alpha_3, alpha_4 has order 6) and p. 297 (explicit one-parameter family, nodes 0, alpha, 1/2, 1-alpha, 1); Hairer 1977 p. 298 attributes the member alpha = 1/4 to Albrecht 1955. **[literature 2026-12-11] Earliest: Albrecht 1955, eq. (2.1), p. 103** (nodes 0, 1/4, 1/2, 3/4, 1); **Battin 1976**, Table 7 (p. 1017): general two-parameter solution (with p_0 = 0, abar 1 = c^2/2, bbar = b(1-c), distinct nodes) | [Q]; HW 1976, Albrecht 1955 and Hairer 1977 checked exactly here [X]. [corrected, check rkn_lit_a] `q13`, `q14`, `q15` are the members alpha = 1/3, 1/4, 1/5 of Hairer's family (p. 297); Hairer lists 1/4, 1/5 and 1/2 - sqrt(3)/6 (p. 298) [corrected, check rkn_lit_a, round 2]. `q14` = Albrecht (2.1), `q15` = HW 1976, entry by entry. Battin's Table 7 formulas give `q12`, `q14`, `q15` exactly at their nodes [X] |
| 7 | 7 | Hairer 1977, Theorem 20 (p. 293), Table 6 (p. 299): 7 evaluations, alpha_2 = 1/2 and the 6-point Lobatto nodes; Battin 1976, Table 8 (p. 1019), formulas with five free parameters (not constructed here) [[literature 2026-12-11]] | [Q]; order 7 checked here from the printed 21-digit values rounded to 20 digits [corrected, check rkn_lit_a] [N] (residual 6e-21; order-8 residual 9e-6) |
| 8 | 8 | Hairer 1977, Theorem 21 (p. 293), Table 7 (p. 299): 8 evaluations, rational nodes 0, 5/14, 5/7, 1/7, 1/2, 6/7, 2/7, 1; Dormand-El-Mikkawy-Prince 1987b, RKN8(6)9FM (p. 425): 9-stage FSAL pair whose order-8 formula uses stages 1-8 only | [Q]; both checked **exactly** here [X] (Hairer's printed values (21 significant digits) were converted to fractions with denominators < 4 x 10^5; [corrected, check rkn_lit_a] these agree with 20 of the 21 printed digits, and 3 of the 44 nonzero entries differ by one unit in the 21st digit; the DEP table has misprints, see `LITERATURE2.md`); Battin 1976 (p. 1020) has 8-stage formulas whose last two residues he verified only "by numerical experiment" [[literature 2026-12-11]] |
| 8 | 8 | Beentjes-Gerritsen 1976 (Sommeijer p. 230: 8 stages + 1 for an embedded order-7 solution, so 8 for the order-8 formula in the convention above) | [Q, secondary] [corrected, check rkn_lit_a] |
| 9 | 11 | Filippi-Graf 1986, RKN 9(8)-11 (Table 2, pp. 368-369): FSAL, 12 stages, the order-9 formula uses the first 11 (heading of Table 2: the y and y' weights of f_11 are 0) | [Q]; order 9 checked here from the printed 28 digits [N] (residual 6e-29) |
| 10 | 11 | Hairer 1982, Table 2 (p. 91) and Table 3 (p. 92): s = 12, i.e. 11 evaluations (pp. 83-84) | [Q]; Table 2 checked here from the printed 21-digit values rounded to 20 digits [corrected, check rkn_lit_a] [N] (order 10, residual 6e-21; order-11 residual 2e-6) |
| 10, 11 | <= 15, <= 18 (14, 17 [H]) | Filippi-Graf 1986, pairs 10(9)-14 and 11(10)-17 (k = evaluations per step, p. 364; with FSAL k + 1 stages; DEP 1987b p. 427: the RKN11(10) uses 18 stages with FSAL; coefficients not printed) | [corrected, check rkn_lit_a] [Q] for the upper bounds 15 and 18; the counts 14 and 17 assume that the higher-order formula leaves out the FSAL stage, as in the printed 9(8)-11 pair [H] |
| 12 | <= 17 [corrected, check rkn_lit_a, round 2] | Dormand-El-Mikkawy-Prince 1987b, RKN12(10)17M, p. 426: begun as an 18-stage FSAL process, but c_16 = c_17 = 1 and the 18th stage was dropped, leaving a 17-stage process without FSAL; coefficients not printed ("may be obtained from the authors") | [corrected, check rkn_lit_a] [Q] order 12 with **at most** 17 stages in our sense (whether the y' weight of stage 17 is nonzero cannot be seen); order not checked here |

Sommeijer p. 222 also lists p(p+1) pairs (Fehlberg; Filippi-Graf) up to 11(12) with 20 stages; they do not improve the
counts above.

**Upper bound from RK methods.** By HNW (14.3)-(14.5) [Q, p. 283], an s-stage RK method (A, b) of order p gives an
s-stage RKN method with abar = A^2, bbar = bA, of order p (HNW p. 290 and Exercise 3; also Sommeijer (2.6), quoted in
`LITERATURE.md`). Hence S_RKN(p) <= S_RK(p) for all p; with the project's explicit-RK results this gives, e.g.,
S_RKN(p) <= 0.667 p^{3/2} + 4p asymptotically (FINDINGS 55) and S_RKN(11) <= 17, S_RKN(12) <= 19 (FINDINGS 31, 67).

**[literature 2026-12-11] Order 6 with 5 stages is classical; the earlier statement here ("not found anywhere") was
wrong.** Hairer-Wanner 1976 (p. 400) give an explicit order-6 method with 5 evaluations, and Hairer 1977 gives a family
(Theorem 14, p. 291; explicit one-parameter subfamily p. 297; Table 5, p. 298), the member alpha = 1/4 being attributed
there to Albrecht 1955. [literature 2026-12-11] Seen since: Albrecht 1955, eq. (2.1), p. 103, gives exactly this method (= `q14`), and
Battin 1976 (Table 7, p. 1017) gives the general two-parameter solution under p_0 = 0, abar 1 = c^2/2, bbar = b(1-c) and
distinct nodes; his formulas reproduce `q12`, `q14`, `q15` exactly [X] (`LITERATURE2.md`). The abstract of Hairer 1977 says "methods with one parameter of order s for s = 5, 6" (s-1
evaluations); the earlier reading of it ("orders not stated") was a misreading. Our exact methods `s5_p6_exact_q13`,
`q14`, `q15` coincide entry by entry with Hairer's family at alpha = 1/3, 1/4, 1/5 (q15 is also the HW 1976 method) [X].
Our "two-parameter family for generic (c_2, c_4)" is Battin's 1976 family [Q + X: Battin's claim that Table 7 is the
general solution under his assumptions, and four members (q12-q15) checked] [corrected, check rkn_lit_a, round 2] and matches Theorem 14, whose condition on (alpha_2, alpha_3, alpha_4) is
linear in alpha_3: `q12` (nodes 0, 1/2, 1/4, 3/4, 1) satisfies it, and for the three pairs (c_2, c_4) = (1/3, 3/5),
(1/3, 5/7), (1/3, 4/5) where we found no solution, the condition gives alpha_3 = 3/5 = c_4, alpha_3 = 1/3 = c_2, and no
alpha_3 at all, respectively, while Theorem 14 needs distinct nodes [X, small computation; that the two families
coincide everywhere is H]. What these papers do **not** contain is the lower bound: no statement that order 6 is
impossible with 4 stages (Hairer 1977 proves impossibility only up to order 5 with 3 evaluations, Lemma 23, p. 296;
[literature 2026-12-11] Battin 1976 and Albrecht 1955 contain no such statement either).
[corrected, check rkn_lit_a] So in S_RKN(6) = 5 the upper bound is from 1955 (Albrecht, eq. (2.1)), with the general family in Battin 1976 and
Hairer 1977 and a further member in Hairer-Wanner 1976; for the lower bound we found no earlier proof than Theorem 2 here
(not read: Fehlberg 1972, Bettis 1973, Horn 1977, El-Mikkawy 1986). **[corrected]** (unchanged) The FSAL 6(4) pairs DEP 1987a (RKN6(4)6FM) and Papakostas-Tsitouras
1999 use 5 evaluations per step but are 6-stage methods (y' weight of the FSAL stage 1/12 in DEP 1987a, Table 5, p. 244).

**[literature 2026-12-11] Order 7 with 6 stages.** Hairer 1977, p. 291: with 6 evaluations (s = 7) he could not find a
method of order 7; the N-tree 20 of his Table 2 caused the difficulty. His constructions assume distinct nodes
(Definitions 8 and 17) [H: the restriction is inferred from these definitions; p. 291 does not state it], which by
Lemma 5 here cannot give (7,6) anyway. Hairer 1982, p. 84: "Battin (1976) has shown
that for a seventh-order method one needs at least 7 function evaluations"; Hairer adds that order 10 with 9 evaluations
can very likely be excluded by the same technique, and that order 10 with 10 evaluations is open. **[literature 2026-12-11] Battin 1976 read** (`literature/3.7183.pdf`, doi:10.2514/3.7183, [corrected, check rkn_lit_a] confirmed by Crossref and by the download stamp
on the scan; details in `LITERATURE2.md`): [corrected, check rkn_lit_a, round 2] the nonexistence argument (pp. 1018-1019, Appendix pp. 1020-1021) is an
outline (residues given without proof, one case settled by "easy to see") made within his Table 6 equations, which
assume c_1 = 0, abar 1 = c^2/2 and bbar = b(1-c) (p. 1017), and it assumes distinct nodes p_1..p_5: its last case ends
with a cubic vanishing at four nodes, "which is possible only if two of the p_j's are equal" (p. 1019), and this is
taken as the contradiction. The only repeated node it treats is p_1 = p_0 = 0 (Case 2), which under his assumptions
makes k_1 a copy of k_0, i.e. effectively 5 stages, excluded anyway by Theorem 2. So Battin argues (in outline) that
(7,6) is impossible for distinct nodes p_1..p_5 under these simplifying assumptions. Lemma 5 here already excludes distinct nodes with no simplifying assumption, and the case left
open in Section 3.9 (a repeated node) is exactly the one Battin does not treat. **S_RKN(7) is therefore not settled by
the literature**; Battin's result is a special case of Lemma 5. Our stage count agrees with Battin's (n = number of
evaluations of f, p. 1012).
Order 8 with 7 stages: no statement found in any paper read.

**y'' = f(t, y, y') (general Nystrom methods (14.4)).** HNW p. 290 [Q]: the RK conditions are a subset of the Nystrom
conditions (Exercise 3), so the extra freedom cannot raise the order; an s-stage general Nystrom method of order p gives
the RK method (A, b) (all-fat N-trees) of order p. Hence S_general(p) >= S_RK(p) [H, from HNW's statement: the RK
conditions are those of the N-trees with only fat vertices], and S_general(p) <= S_RK(p) via (14.5). So **for
y'' = f(t, y, y') the least number of stages equals that of explicit RK methods** [H; to be checked by a second agent].
Everything below concerns y'' = f(t, y).

**Papers** **[literature 2026-12-11]** (items 1-5 were downloaded by the user and read; summaries in `LITERATURE2.md`):
1. E. Hairer, *Methodes de Nystrom pour l'equation differentielle y'' = f(x, y)*, Numer. Math. 27 (1977) 283-300,
   doi:10.1007/BF01396178 (`literature/BF01396178.pdf`). Read.
2. E. Hairer, *A one-step method of order 10 for y'' = f(x, y)*, IMA J. Numer. Anal. 2 (1982) 83-94,
   doi:10.1093/imanum/2.1.83 (`literature/2-1-83.pdf`). Read.
3. E. Hairer, G. Wanner, *A theory for Nystrom methods*, Numer. Math. 25 (1976) 383-400, doi:10.1007/BF01396335
   (`literature/BF01396335.pdf`). Read (Section 10 and the summary; the tree theory only skimmed).
4. J. R. Dormand, M. E. A. El-Mikkawy, P. J. Prince, two papers in IMA J. Numer. Anal. 7 (1987), both read:
   (a) *Families of Runge-Kutta-Nystrom formulae*, 235-250 (`literature/7-2-235.pdf`, download URL
   academic.oup.com/imajna/article/7/2/235), hence doi:10.1093/imanum/7.2.235: RKN4(3)4FM and RKN6(4)6FM (= DEP6(4));
   (b) *High-order embedded Runge-Kutta-Nystrom formulae*, 423-430 (`literature/7-4-423.pdf`, URL .../7/4/423), hence
   doi:10.1093/imanum/7.4.423: RKN8(6)9FM and RKN12(10)17M. (The DOIs are not printed on the scans; they follow the
   journal's volume.issue.page pattern of the download URLs; [corrected, check rkn_lit_a] both confirmed by Crossref.)
5. S. Filippi, J. Graf, *New Runge-Kutta-Nystrom formula-pairs of order 8(7), 9(8), 10(9) and 11(10) for differential
   equations of the form y'' = f(x, y)*, J. Comput. Appl. Math. 14 (1986) 361-370. Read.
6. E. Fehlberg, NASA TR R-381 (1972) (free on NTRS, record 19720012011). Not read.
7. R. H. Battin, *Resolution of Runge-Kutta-Nystrom condition equations through eighth order*, AIAA J. 14 (1976)
   1012-1021, doi:10.2514/3.7183 (`literature/3.7183.pdf`). [literature 2026-12-11] Read; see above and `LITERATURE2.md`.
8. J. Albrecht, *Beitrage zum Runge-Kutta-Verfahren*, Z. Angew. Math. Mech. 35 (1955) 100-110 (`literature/Z Angew Math
   Mech - 1955 - Albrecht - Beitr ge zum Runge‐Kutta‐Verfahren.pdf`). [literature 2026-12-11] Read: eq. (2.1), p. 103, is the 5-stage
   order-6 method `q14`; no lower bounds (`LITERATURE2.md`).
9. Not read: D. G. Bettis 1973 (Celest. Mech. 8), M. K. Horn 1977 (dissertation, UT Austin), M. E. A. El-Mikkawy 1986
   (PhD thesis, CNAA).

## 2. Order conditions and the exact checker (step 3, first part)

**Derivation (independent of HNW, agrees with it).** Write f(Y_i) as a series over SN-trees. A meagre leaf at a fat
vertex comes from the term c_i h y'_0 in Y_i and contributes a factor c_i; a meagre vertex with a fat son sigma comes
from h^2 sum_j abar_ij f(Y_j) and contributes (A Phi(sigma))_i. So Phi((k, sigma_1..sigma_m)) = c^k prod_l A Phi(sigma_l)
(componentwise). For the exact solution, y(theta h) = y_0 + theta h y'_0 + h^2 J^2[f(y(. h))](theta), J = integration from
0, so the same recursion holds with c -> t and A -> J^2 and gives the polynomial Q_tau(t) = t^k prod J^2 Q_sigma.
Comparing y'(h) = y'_0 + h int_0^1 f and y(h) = y_0 + h y'_0 + h^2 int_0^1 (1-theta) f term by term:
  (D) d Phi(tau) = int_0^1 Q_tau for rho(tau) <= p,   (B) b Phi(tau) = int_0^1 (1-t) Q_tau for rho(tau) <= p-1.
[X] `rkn_trees.py` implements this; `check_rkn.py` confirms: the gammas 1/int Q of the 13 SN-trees of order <= 5 are
those of HNW Table 14.3; the numbers of SN-trees of orders 1..12 are 1, 1, 2, 3, 6, 10, 20, 36, 72, 137, 275, 541 (HNW:
1, 1, 2, 3, 6 up to order 5); Nystrom's methods of HNW Table 14.2 have exact orders 4 and 5; a perturbation of one
coefficient lowers the order to 2; classical RK4 turned into an RKN method by (14.5) has order 4.

**Linear problems.** For y'' = M(t) y with M free, the conditions are those of the SN-trees in which every fat vertex has
at most one fat son ("caterpillars"); they are the words w in the letters A, C applied to 1, with polynomial
Q_w = w(J^2, t) 1. Their number at order n is the Fibonacci number F_n (1, 1, 2, 3, 5, 8, 13, ...) [X]. The y'_0-terms of
the exact solution give the same words again, so no other conditions arise. **[corrected: P]** Proof: take y'_0 = 0 and
M(t) = sum_k M_k t^k/k! with independent noncommuting matrices M_k; then the elementary differentials of the caterpillar
trees are the distinct noncommutative monomials M_{k1}...M_{km} y_0, which are linearly independent, so every word
condition is necessary; with y'_0 != 0 the terms M_{k1}...M_{km} y'_0 have the weights of the words C^{k1} A ... A C^{km+1},
which already occur. Checker B's rank test supports this [N].

## 3. Lower bounds (step 2)

### 3.1 Setting: words, cuts, polynomials

Only the conditions of linear problems are used, so every bound below holds for y'' = M(t) y already. A *word* is a
product of the letters A (= abar) and C; its *degree* is deg w = 2 #A + #C (the order of its tree minus 1).
J^2 is the double integral from 0, J* P(t) = int_t^1 P. The conditions (D), (B) of Section 2 for words read
  d w 1 = <Q_w>,  deg w <= p-1;   b w 1 = <(1-t) Q_w>,  deg w <= p-2,   <f> := int_0^1 f.
*Row polynomials:* d u has polynomial omega_u obtained by reading u from the left, starting from 1, and applying (J*)^2 for
A and multiplication by t for C; b u likewise starting from 1-t. Since <P J^2 Q> = <((J*)^2 P) Q>, every condition of a
word uw gives (row of u)(column w1) = <omega Q>, if deg(row) + deg(column) <= p-1, where a b-row has degree deg u + 1.

Spaces (generalizing `writeup/proof/short_proofs.tex`, Section 2):
- E_l = span{w 1 : deg w <= l}; F_l = span{u nu_j 1 : deg u + j + 2 <= l}, nu_j := A C^j - C^{j+2}/((j+1)(j+2)), d_l = dim F_l.
- Ehat_k = span{d u : deg u <= k} + span{b u : deg u <= k-1}; Fhat_k = span{rho_j u : j+2+deg u <= k} + span{bhat u :
  1 + deg u <= k}, rho_j := d C^j A - d p_j(C), p_j := (J*)^2 t^j = [(1-t) - (1-t^{j+2})/(j+2)]/(j+1), bhat := b - d(I-C);
  dh_k = dim Fhat_k.
All columns of F_l and rows of Fhat_k have polynomial 0; reducing at the rightmost (leftmost) A shows that a column of
E_l with polynomial P is P(C)1 modulo F_l, and a row of Ehat_k with polynomial omega is d omega(C) modulo Fhat_k.
**Cut inequalities** (k + l <= p-1): Fhat_k is orthogonal to E_l and Ehat_k to F_l, so
  (I) n >= dim E_l + dh_k,   (II) n >= d_l + dim Ehat_k.
**Uniqueness** (as `lem:sep`): if 2l <= p-1 the polynomial of a column of E_l is unique and dim E_l = l+1+d_l (pair a
zero column with d C^a, a <= p-1-l); if 2k <= p-1, dim Ehat_k = k+1+dh_k.

### 3.2 The lemmas

Let the method (A, c, d, b) have order p and the fewest stages n among methods of order p (for linear problems).
**START** means c_1 = 0. **END** means c_n = 1 and b_n = 0.

**Lemma 1 (growth by one every two degrees) [P].** For 1 <= j <= p-1: F_j != F_{j+2} and Fhat_j != Fhat_{j+2}.
*Proof.* Columns: suppose U := F_j = F_{j+2}. Then AU is in F_{j+2} = U and CU in F_{j+1} = U. Let z = C1. The column
nu_1 1 = A z - C^2 z/6 lies in F_3, which is in U since j+2 >= 3. Let C^+ be the diagonal matrix inverting the nonzero
c_i (zero elsewhere); it is a polynomial in C, so it maps U into U, and (C^+)^2 C^2 z = z because z vanishes where
c_i = 0. Hence z - N z is in U with N = 6 (C^+)^2 A, which is nilpotent and maps U into U; so N^i z - N^{i+1} z is in U
for all i, and summing, z is in U. But d is orthogonal to F_j (j <= p-1) while d z = d c = 1/2.
Rows: suppose V := Fhat_j = Fhat_{j+2}; V A and V C lie in V. Let z = d(I-C) (degree 1, polynomial 1-t). Then
z A - z (I-C)^2/6 has polynomial (J*)^2(1-t) - (1-t)^3/6 = 0 and degree 3, so it lies in Fhat_3, in V. Let B invert the
nonzero entries of (I-C)^2 (zero elsewhere); z(I-C)^2 B = z because z vanishes where c_i = 1. So z - 6 z A B is in V,
and A B is nilpotent; as before z is in V. But V is orthogonal to E_0 = span{1} (j <= p-1), while z 1 = 1 - 1/2 = 1/2. QED

**Lemma 2 (start of the counts) [P].** d_0 = d_1 = 0, dh_0 = 0. If not START, then d_2 >= 1. If not END, then dh_2 >= 1.
*Proof.* F_2 = span{nu_0 1}, nu_0 1 = A1 - c^2/2 has first entry -c_1^2/2. Fhat_2 = span{bhat, bhat C, rho_0},
rho_0 = dA - d(I-C)^2/2. If Fhat_2 = 0, then bhat = 0 and rho_0 = 0; the last entry of dA is 0, so d_n(1-c_n)^2 = 0, and
b_n = d_n(1-c_n). If d_n = 0, then b_n = 0 and stage n is not used by y_1, y'_1 or any other stage, so it can be
deleted, against minimality. Hence c_n = 1 and b_n = 0, i.e. END. QED

So d_{2m} >= m - [START], d_{2m+1} >= m, dh_{2m} >= m - [END], dh_{2m+1} >= m (for 2m, 2m+1 <= p+1).

**Lemma 3 (start and end) [P].**
(a) START: the polynomial of a column of E_l is unique if 2l <= p, and dim E_l = l+1+d_l.
(b) END: the polynomial of a row of Ehat_k is unique if 2k <= p, and dim Ehat_k = k+1+dh_k.
(c) END: the unit column e_n is orthogonal to Fhat_k (k <= p-1), and e_n is not in E_l if 2l <= p-2, or if 2l = p-1 and
    START. Then (I) improves to n >= dim E_l + 1 + dh_k.
(d) START: the unit row e_1^T is orthogonal to F_l, and is not in Ehat_k if 2k <= p-2, or if 2k = p-1 and END. Then (II)
    improves to n >= d_l + dim Ehat_k + 1.
*Proof.* (a) With c_1 = 0, the first entry of a column with polynomial P is P(0) (words containing A have first entry 0
and polynomial vanishing at 0). A zero column has P(0) = 0, P = tR with R in P_{l-1}, and <t^{a+1} R> = 0 for
a <= p-1-l, so R = 0 when p-1-l >= l-1.
(b), (c) Under END, every word row r = d u or b u satisfies r e_n = omega_r(1) d_n: true for d (polynomial 1), for b
(b_n = 0 = (1-t)(1) d_n); appending A gives 0 on both sides (A e_n = 0 since A is strictly lower triangular, and
(J*)^2 omega vanishes at 1); appending C changes neither side (c_n = 1). By linearity this holds for all rows of Ehat_k
with a given expression. A zero row with polynomial omega then has omega(1) d_n = 0, and d_n != 0 by minimality (b_n = 0);
so omega = (1-t) sigma, and <(1-t) sigma t^a> = 0 for a <= p-1-k gives sigma = 0 if p-1-k >= k-1: (b). Rows of Fhat_k
have polynomial 0, so they kill e_n. If e_n = x in E_l with polynomial P, then d omega(C) e_n = omega(1) d_n = <omega P> for
all omega of degree <= m := p-1-l. Taking omega = (1-t) sigma, sigma in P_{m-1}, P is orthogonal to P_{m-1} for the weight
1-t. If m-1 >= l this gives P = 0, so d_n = <P> = 0, impossible. If m = l (p = 2l+1), P is a multiple of the orthogonal
polynomial pi_l of degree l for the weight 1-t on [0,1]; with START, P(0) = (e_n)_1 = 0, and pi_l(0) != 0 because its
roots lie in (0,1); so again P = 0. (Over a field K of characteristic 0 the same holds: the orthogonality conditions are
linear equations with rational coefficients, and the rational solution pi_l has pi_l(0) != 0.)
(d) With c_1 = 0, e_1^T x = P(0) for a column x with polynomial P, so e_1^T kills F_l. If e_1^T is a row of Ehat_k with
polynomial omega, then <omega Q> = Q(0) for all Q of degree <= m := p-1-k; Q = t sigma gives that t omega is orthogonal to
P_{m-1}. If m-1 >= k, omega = 0, but <omega> = 1. If m = k, omega is a multiple of the orthogonal polynomial of degree k
for the weight t, which does not vanish at 1; with END, omega(1) d_n = e_1^T e_n = 0 gives omega = 0, again a
contradiction. QED

### 3.3 The bound

**Theorem 2 [P].** *An explicit RKN method of order p >= 3 for y'' = f(t, y) has at least p - 1 stages. The same holds
for the conditions of linear problems y'' = M(t) y alone.* (Order <= 2 x stages, the known bound, gives only ceil(p/2).)

*Proof.* Take a method with the fewest stages n. Four cases (START or not) x (END or not); in each, one cut of (I) with
k + l = p - 1 gives n >= p - 1, using the minimal dimensions after Lemma 2:
- p = 2q+1, cut l = k = q (2q <= p-1): n >= q+1 + d_q + dh_q (+1 for e_n if END and START, Lemma 3(c)).
  Neither: q+1 + 2 floor(q/2) >= 2q. One of them: q+1 + floor(q/2) + floor((q-1)/2) = 2q. Both:
  q+1 + 2 floor((q-1)/2) + 1 >= 2q.
- p = 2q, cut l = q-1, k = q: n >= q + d_{q-1} + dh_q (+1 for e_n if END, Lemma 3(c), since 2(q-1) <= p-2).
  Neither: q + floor((q-1)/2) + floor(q/2) = 2q-1. END only: q + floor((q-1)/2) + 1 + floor((q-1)/2) >= 2q-1.
  START and END: d_{q-1} >= (q-3)/2 (q odd) or (q-2)/2 (q even), dh_q >= (q-1)/2 (q odd) or q/2 - 1 (q even), and
  q + d_{q-1} + 1 + dh_q >= 2q-1 in both parities.
  START only: for q even q + (q/2-1) + q/2 = 2q-1; for q odd use the cut l = q, k = q-1 (Lemma 3(a), 2q <= p):
  n >= q+1 + d_q + dh_{q-1} >= q+1 + (q-1)/2 + (q-1)/2 = 2q. QED

`count_bound.py` [X] evaluates (I), (II) with Lemmas 1-3 for all cuts and branches: the result is exactly p - 1 for
3 <= p <= 30 (and 1 at p = 2); no cut does better in the worst branch, so p - 1 is the limit of these three lemmas.

**Sharpness at low order.** S_RKN(3) <= 2? (to be filled), S_RKN(4) = 3 and S_RKN(5) = 4 (Nystrom's methods, Section 1).
See Section 4 for 6, 7, 8.

### 3.4 Tests of the lemmas on methods [X, N]

`cutspaces.py` computes dim E_l, d_l, dim Ehat_k, dh_k from the spanning sets of Section 3.1 (ranks from singular values;
the gap between the smallest kept and the largest dropped singular value is printed).
- Nystrom's order-5 method (exact rationals, 60 digits): d_0..d_5 = 0,0,0,1,2,3; dh_0..dh_5 = 0,0,0,1,2,3. START and END
  hold (c_1 = 0, c_4 = 1, bbar_4 = 0); Lemma 1 holds; the cut (I) at l = 2, k = 2 with e_n gives 3 + 0 + 1 + 0 = 4 = n.
- Nystrom's order-4 method: d = 0,0,0,1,2; dh = 0,0,0,1,2.
- An order-6, 5-stage solution of Section 4 (double precision; gaps >= 1e9): d = 0,0,0,1,2,3,4 and dh the same;
  c_1 = 6.5e-8, c_5 = 0.9999994 (near START and END; Theorem 2's count says a 5-stage method of order 6 has both START
  and END or neither, Section 3.5). The cut (I) at l = 2, k = 3 is tight: 3 + 0 + 1 + 1 = 5.

### 3.5 What equality in Theorem 2 forces (used to design searches)

`count_bound.py v` lists, for each branch (START?, END?), the best count. With n = p - 1 stages:
- p = 5, n = 4: the branch "neither START nor END" gives 5, so a 4-stage method of order 5 has c_1 = 0 or
  (c_4 = 1 and bbar_4 = 0). [P, by the count]
- p = 6, n = 5: "START only" and "END only" give 6; so START and END hold together or not at all. Numerically
  (Section 4) most solutions have c_1 = 0, c_5 = 1. A repeated "solution" with neither (nodes 0.295766, 0.887298,
  0.112702, 0.5, 0.833333; the 3-point Gauss nodes 1/2 -+ sqrt(15)/10, 1/2 among them) has residual 9e-12 but
  coefficients of size 1.4e7, so it is probably a near-confluent near-miss, not a method [N]; see Section 4.
- p = 7, n = 6: "START and END" gives 7, so not both. In the three other branches the low dimensions are fixed
  (**[corrected]**: not all cuts are tight). Example, START only: d_2 = 0 (A1 = c^2/2), F_3 = F_4 of dimension 1 (spanned by Ac - c^3/6, which
  then lies in one eigenspace of C, and Ac^2 - c^4/12 is a multiple of it), dh_2 = dh_3 = 1, dh_4 in {2, 3} (not forced to 2). END only is the
  mirror image (b = d(I-C), dA = d(I-C)^2/2, Fhat_3 = Fhat_4 of dimension 1). Neither: F_2 = F_3 = span{A1 - c^2/2},
  supported on the stages with node c_1, and Ac - c^3/6 = (c_1/3)(A1 - c^2/2).
- p = 8, n = 7: all four branches give exactly 7.

### 3.6 Superlinear growth (Theorem 3)

This is the RKN version of Theorem 1 of `../superlinear/PROOF.md` (checked there for RK). Notation as there: M_s =
columns vanishing at stages 1..s, piv = set of pivots (first nonzero positions), phi: E_k -> P_k the polynomial map
(defined for 2k <= p-1), D_i = piv(E_i) \ piv(F_i), |D_i| = i+1, A_s(i) = phi(E_i cap M_s), dim A_s(i) = |D_i cap (s,n]|.

**Relation.** On polynomials, [t, J^m] = m J^{m+1}, so [t,[t,J^2]] = 6 J^4. Hence for x in E_j the column
R x := (C^2 A - 2 C A C + A C^2 - 6 A^2) x lies in E_{j+4} and has polynomial 0, i.e. R x is in F_{j+4}. [P]

**Lemma 4 [P].** *Let T have a basis t_1..t_m with C t_a = x_a t_a and A t_b = sum_{a>b} alpha_ab t_a (A strictly lower
triangular, C diagonal). If C^2A - 2CAC + AC^2 = 6 A^2 on T, then A^2 = 0.*
*Proof.* Entry (a,b) of the relation reads (x_a - x_b)^2 alpha_ab = 6 (alpha^2)_ab, (alpha^2)_ab = sum_{b<k<a} alpha_ak alpha_kb.
Induction on a-b: (alpha^2)_ab = 0 if a-b <= 1. If it holds for all differences < D and a-b = D, then alpha_ak != 0
(a-k < D) forces x_a = x_k, and alpha_kb != 0 forces x_k = x_b; so a nonzero term needs x_a = x_b, and then the relation
at (a,b) gives 6 (alpha^2)_ab = 0. QED
(For RK, the relation CA - AC = A^2 and the Lemma of `../superlinear/PROOF.md` give A^2 = 0 for diagonalizable C and
nilpotent A. Here the triangular form is needed in the proof; it is available, see Step 2.)

**Theorem 3 [P, not checked].** *Let 2(j+4) <= p-1 and delta = d_{j+4} - d_j. Then j+1 <= (delta+1)(delta+6).
The same holds for the rows (dh).*
*Proof* (Steps of `../superlinear/PROOF.md` with step 4 instead of 2).
1. N_E = piv(E_{j+4}) \ piv(E_j) (|N_E| = delta + 4), N_F = piv(F_{j+4}) \ piv(F_j) (|N_F| = delta) cut the stages into
   blocks I = (s, s'] without new pivots; f(s) = dim A_s(j+4) - dim A_s(j).
2. For i = j..j+4 let R_i, G_i be the restrictions to I of E_i cap M_s, F_i cap M_s. Their dimensions are the numbers of
   pivots in I, equal for i = j and j+4, so R_i = R, G_i = G. A maps E_i cap M_s into E_{i+2} cap M_s and C into
   E_{i+1} cap M_s, so R and G are invariant under the diagonal blocks A_I, C_I. By the relation, R(A,C) x is in
   F_{j+4} cap M_s for x in E_j cap M_s, so C^2A - 2CAC + AC^2 - 6A^2 maps R into G. *Triangular basis of T = R/G:* R and G
   are C_I-invariant, so each is the direct sum of its parts in the eigenspaces of C_I (coordinate subspaces). In each
   eigenspace take a basis of the part of G with distinct pivots and extend it by vectors of the part of R with the
   remaining pivots of that part. Together these form a basis of R with distinct pivots, containing a basis of G; for a
   basis vector x with pivot pi, A_I x has pivot > pi, and its expansion uses only basis vectors with pivots > pi. Order
   the basis vectors of R not in G by pivot: their classes form a basis of T in which C is diagonal and A strictly lower
   triangular. By Lemma 4, A^2 = 0 on T.
3. So for x in E_j cap M_s there is y in F_{j+4} cap M_s agreeing with A^2 x on I; A^2 x - y is in E_{j+4} cap M_{s'} with
   polynomial J^4 phi(x). Hence J^4 A_s(j) is contained in A_{s'}(j+4).
4. If A_s(j) != 0 the inclusion is strict: as in Step 4 there, with V_{j+4} = J^4 U_j of order >= m+4, u = v + sum u_la,
   v in V_j, (t - la) u_la in V_{j+1}, both contained in V_{j+4}; then u has order >= m+1. (C is diagonalizable on T.)
5. So |D_j cap I| = dim A_s(j+4) - dim A_{s'}(j+4) <= f(s) - 1 when A_s(j) != 0, and 0 otherwise.
6. f starts at 4 and changes by +1 at stages of N_F only, -1 at N_E only, 0 at both. With a = |N_F \ N_E|,
   c = |N_F cap N_E| (a + c = delta), the sum of max(f-1, 0) over the blocks is at most (rising to a+4, flat, falling to 0)
   (3 + ... + (a+3)) + c (a+3) + (0 + ... + (a+2)) = (a+3)^2 - 3 + c(a+3). At most a elements of D_j are new pivots of F.
   So j+1 <= a + (a+3)(a+c+3) - 3 <= delta^2 + 7 delta + 6 = (delta+1)(delta+6).
Rows: the same argument with pivots taken from the right (last nonzero entries), right multiplication by A and C, and
J* in place of J ([t, J*] = -J*^2, so [t,[t,(J*)^2]] = 6 (J*)^4 as well). QED

**Corollary [P, X].** delta >= (sqrt(4j+29) - 7)/2, so d_k >= k^{3/2}/6 - O(k), and with the count of Theorem 2,
S_RKN(p) >= (1/(3 * 2^{3/2})) p^{3/2} - O(p), about 0.118 p^{3/2}. `count_superlinear.py` [X] (Lemma 1 + Theorem 3, no
START/END refinements): the bound exceeds p - 1 first at p = 57 (57 stages); 116 at p = 100, 310 at p = 200,
3522 at p = 1000 (ratio to p^{3/2}: 0.116, 0.110, 0.111, tending to 0.118).
**With S_RKN(p) <= S_RK(p) <= (2/3) p^{3/2} + 4p (Section 1), S_RKN(p) grows like p^{3/2}.** [P + Q; Theorem 3 unchecked]

### 3.7 Order p with p-1 stages for p = 7, 8, 9: a repeated node is needed (Lemma 5)

`equality_cases.py p n` [X] enumerates all dimension vectors (d_0.., dh_0..) allowed by Lemmas 1-3 and all cuts (I),
(II) with n stages, per branch. With n = p - 1 (dimensions up to index 6 or 7):
- p = 7, n = 6: (START, END) = (no, no): d = 0 0 1 1 2 ..., dh = 0 0 1 1 2 ...; (no, yes): dh = 0 0 0 1 1 ...;
  (yes, no): dh = 0 0 1 1 ...; (yes, yes): no vector (as in Section 3.5).
- p = 8, n = 7: all four branches allowed; in each, dh_2 = dh_3 = 1 or dh_3 = dh_4 = 1.
- p = 9, n = 8: (no, no) impossible; in the other three, dh_2 = dh_3 = 1 or dh_3 = dh_4 = 1.
- p = 6, n = 5: only (no, no) (with dh_2 = dh_3 = 1) and (yes, yes).

**Lemma 5 [P].** *If Fhat_k = Fhat_{k+1} has dimension 1 for some k <= p-2, then two stages of the method have the same
node.* Proof: Fhat_k = span{w}; w C is in Fhat_{k+1} = span{w}, so w C = mu w and w is supported on the stages with
c_i = mu. Fhat_k is orthogonal to E_0 = span{1} (k <= p-1), so the sum of the w_i over these stages is 0; as w != 0,
there are at least two such stages. QED

**Corollary [P + X].** *A method of order 7 with 6 stages, of order 8 with 7 stages, or of order 9 with 8 stages has two
stages with equal nodes. A method of order 6 with 5 stages has either c_1 = 0, c_5 = 1, bbar_5 = 0, or two equal nodes.*
This explains the numerical near-misses at (7,6) and (8,7) with distinct nodes and growing coefficients (Section 4),
and it gives a smaller search space: (7,6) and (8,7) with one prescribed pair c_i = c_j.

### 3.8 Modular checks of Theorem 2 on the linear conditions [M]

`gen_ms.py` writes the conditions of linear problems (words, Section 2) with n stages as an msolve input (expanded,
integer coefficients reduced modulo 65521; msolve built from current source, `~/rk_msolve/inst/bin/msolve`). The
reduced Groebner basis modulo 65521 is [1] (no solution over the algebraic closure of F_65521) for (p, n) = (4, 2),
(5, 3), (6, 4), in agreement with Theorem 2 (n >= p-1). This is evidence modulo one prime, not a proof. Positive
control: (5, 4) (solutions exist) did not finish in 40 s (positive-dimensional), so msolve did not report [1] there.
(7, 5): also [1] modulo 65521 (0.3 s). (7, 6) without further structure: stopped at its memory cap (Section 3.9).

### 3.9 Order 7 with 6 stages: reduction to small systems [P] and their status [M]

By Lemmas 5 and 6, a 6-stage method of order 7 satisfies the conditions of linear problems of order 7 with
b = d(I-C) and c_i = c_j for some pair i < j. `batchmsR.sh` writes these 15 systems (`gen_ms.py 7 6 lin 65521 ...
bhat0,Rij`: 26 unknowns, 53 polynomials) and computes reduced Groebner bases modulo 65521 with msolve (900 s each).
If all 15 bases are [1] over Q (not only modulo one prime), then S_RKN(7) >= 7, hence S_RKN(7) = 7 with Hairer's
7-stage method. Status (results modulo 65521 only, so [M]): see `~/rk_rkn/ms/batchR.log`; summarized in Section 5.
The unreduced linear system for (7, 6) (33 unknowns, 53 polynomials, no Lemma 5/6 structure) was stopped at its memory
cap (systemd MemoryMax 16G, killed after a few minutes); the (8, 7) system was therefore not started. Both belong on the
list of jobs to rerun with a higher cap if wanted (FUTURE_TASKS memory table); the reduced systems of this section make
the first unnecessary if they finish.

### 3.9 (continued) Refined reduction and status at the end of the session (05:57 workstation time)

Refinement of the reduction [P]: in the branches with dh_2 = dh_3 = 1 (neither START nor END, and START only), Lemma 6
gives bhat = 0 and the repeated node is c_6 (some c_i = c_6, i < 6). In the branch END only, c_6 = 1, bbar_6 = 0 and
dh_2 = 0, i.e. bhat = 0 and rho_0 = dA - d(I-C)^2/2 = 0, and some pair of nodes is equal (Lemma 5). Hence the 20 systems
- E_ij (15 pairs): linear conditions, b = d(I-C), c_6 = 1, rho_0 = 0, c_i = c_j (c_i = 1 if j = 6) (`batchmsFT.sh`);
- G_i6 (i = 1..5): linear conditions, b = d(I-C), c_i = c_6 (`batchmsR.sh`, `batchmsR2.sh`, `batchmsRp.sh`);
cover every 6-stage method of order 7. For G_i6 two smaller alternatives are being computed (`batchmsB.sh`): F_i6 adds
the column and row structure of the branch "neither" ((c_k - c_1)(A1 - c^2/2)_k = 0, Ac - c^3/6 = (c_1/3)(A1 - c^2/2),
(c_k - c_6) rho0_k = 0, (1-c_6)^2 rho1_k = 2 p_1(c_6) rho0_k), T_i6 those of "START only" (c_1 = 0, A1 = c^2/2,
(c_k - c_2) u_k = 0 and Ac^2 - c^4/12 = (c_2/2) u with u = Ac - c^3/6, and the same row equations). **[corrected]**
T_i6 uses c_2 != 0: if c_1 = c_2 = 0, then A1 = c^2/2 gives abar_21 = 0, so stages 1 and 2 are identical and can be
merged into a 5-stage method of order 7, against Theorem 2. The 20 main systems E_ij, G_i6 do not use this. G_i6 is empty iff
both F_i6 and T_i6 are, for the purposes here.

Results modulo 65521 ([M], msolve, reduced Groebner basis [1] = empty over the algebraic closure of F_65521):
- E_ij: all 15 empty (each in 1 to 160 s, at most 1.1 GB).
- G_46, G_56 empty (seconds). Also G_12, G_13, G_14 (not needed) empty.
- G_36: not finished in 1800 s (stopped by its time limit). G_16, G_26: running (core 26, 3600 s each). F_i6, T_i6: running
  (core 60, 2400 s each).
So, modulo 65521, no 6-stage method of order 7 exists unless one with c_i = c_6 for i in {1, 2, 3} does. Results modulo
one prime are evidence, not proof (an empty system modulo p can have solutions over Q only if p is one of finitely many
exceptional primes); a proof needs either these systems over Q (or modulo several primes plus a degree argument), or a
hand argument that excludes the repeated node directly.

## 4. Numerical searches (step 3)

**Tools.** `search_rkn.py` (Python, MINPACK LM via scipy, analytic Jacobian; first runs) and `rkn_ns.jl` (Julia,
NonlinearSolve.jl `LevenbergMarquardt()` with geodesic acceleration, the project's default solver; analytic forward-mode
Jacobian, checked against central differences at the start of every run, error <= 2e-6 relative to entries of size up to
~10^3). The conditions are exported by `rkn_prog.py` from `rkn_trees.py` (validated in Section 2). Unknowns: abar
(strictly lower), c, d, b; nothing is fixed (c_1 = 0 and abar 1 = c^2/2 are not imposed). Residuals are scaled by gamma.
A success is max |scaled residual| < 1e-11; successes are written as raw double vectors and refined to 60 digits by
`refine_rkn.py` (Gauss-Newton with minimum-norm steps in mpmath, truncated SVD at 1e-12 relative), then stored in
`methods/`. The project's fast RK evaluators (rkjit, TriJacRev) do not apply: they evaluate RK, not RKN, conditions;
the RKN systems here have at most a few hundred equations.
Workstation runs: `~/rk_rkn/`, cores 26, 54, 55, 60, one process per core, MemoryMax 16G (`launch.sh`, `batchj.sh`).

### 4.1 Results so far (2026-12-11, 05:15 workstation time) [N unless marked]

| (p, s) | conditions | runs (solver, structure) | starts | successes | remarks |
|---|---|---|---|---|---|
| (5, 4) | 20 eq., 18 unknowns | Julia LM, none | 75 | 19 | c_1 = 0 or c_4 = 1 in every success (as Section 3.5 requires) |
| (6, 5) | 36 / 25 | Julia LM, none | 2283 | 80 | most have c_1 = 0, c_5 = 1; two repeated "successes" with coefficients 1.4e7 (near-misses, see 3.5); exact rational family found separately (`exact65.py`) [X] |
| (7, 6) | 66 / 33 | Python MINPACK + Julia LM, none | ~1200 | 0 | best max residual 6e-10, coefficients growing |
| (7, 6) | linear conditions only (53 / 33) | Julia LM | 3600 | 0 | best 6.8e-11 |
| (7, 6) | + START structure (S0S1: c_1 = 0, A1 = c^2/2, stage order 3 except stage 2) | Julia LM | 2400 | 0 | 22 near-misses (max res 3e-10 to 1e-8) with coefficients 1e5 to 1e7 and distinct nodes; c_2 = c_3/2 as forced by the structure |
| (7, 6) | + one repeated node c_i = c_j (Lemma 5), 15 pairs x 240 s | Julia LM | running | | |
| (8, 7) | 122 / 42 | Python + Julia LM, none | ~1000 | 0 | best 5e-9 |
| (8, 7) | + START and END structure (S0E0) | Julia LM | 600 (running) | 0 | near-misses with best 5e-10 |
| (8, 8) | 122 / 52 | Julia LM, none | ~200 | 3 | all with c_1 = 0, c_8 = 1; consistent with Hairer's 8-stage method |

Refinement to 60 digits (`refine_rkn.py`): the first version stalled at residuals 1e-22 (order 5), 1e-19 (order 6) and
4e-18 (order 8) because the SVD cut-off was fixed; the two (6,5) runs with large coefficients stalled at 6e-15 and
8e-13 (so they are not methods). The cut-off was made adaptive; refinement is being redone.

### 4.2 Results added later in the session [N]

| (p, s) | runs | starts | successes | remarks |
|---|---|---|---|---|
| (7, 6) | repeated node c_1 = c_2, c_1 = c_3 (Julia, 240 s each) | ~1800 | 0 | best residual 1e-6 to 1e-5 (no near-misses) |
| (7, 7) | Julia LM, none | ~5000 | 624 | refined: `methods/s7_p7_fulllm_81_5171.txt` (residual 7e-32) |
| (8, 7) | + START and END structure (S0E0) | 600 | 0 | near-misses with residual 5e-10 and large coefficients |
| (9, 8) | Julia LM, none | 1600 | 0 | best residual 4e-7 (stopped) |
| (9, 9), (10, 10) | Julia LM, none | running | | |

Stored methods (`methods/`), each checked by `check_method.py` (order from the trees; observed order of the local error
on a nonlinear non-autonomous test problem):
- exact: `s1_p2_exact.txt` (order 2; observed 2.05), `s2_p3_exact.txt` (3; 3.02), `s5_p6_exact_q12/q13/q14/q15.txt`
  (order 6 exactly; observed 6.01 and 5.99 for q14, q15);
- 60-digit refinements of numerical solutions: `s4_p5_fulllm_11_38.txt` (order 5, max residual 8e-31; observed 5.03),
  `s5_p6_fulllm_23_0.txt` (6, 3e-30; 6.01), `s7_p7_fulllm_81_5171.txt` (7, 1e-32; 6.98), `s8_p8_fulllm_23_7.txt`
  (8, 4e-28; 8.09), `s8_p8_fulllm_23_72.txt` (8, 2e-28; 7.93). The refinements converge linearly (factor 4 per step),
  so these points lie within about the square root of the residual of an exact solution, not within 1e-30.

## 5. Table (step 4; updated as runs finish)

S_RKN(p) = least number of stages of an explicit RKN method of order p for y'' = f(t, y). Lower bounds: Theorem 2
(p - 1, Section 3.3), Theorem 3 (Section 3.6), and monotonicity S_RKN(p-1) <= S_RKN(p) (an order-p method has order p-1).

| p | lower bound (ours) | best known method (literature) | found here | S_RKN(p) |
|---|---|---|---|---|
| 1 | 1 | - | - | 1 |
| 2 | 1 | - | 1 stage, exact (c = 1/2) [X] | 1 |
| 3 | 2 (Thm 2; also Hairer 1977, p. 293: no order 3 with 1 evaluation [literature 2026-12-11]) | 2, Hairer 1977 Theorem 9 (p. 289) [Q] | 2 stages, exact rationals [X] | 2 |
| 4 | 3 (Thm 2; also Hairer 1977, p. 294: no order 4 with 2 evaluations [literature 2026-12-11]) | 3, Nystrom 1925 (HNW Table 14.2) [Q, X] | - | 3 |
| 5 | 4 (Thm 2; also Hairer 1977, Lemma 23, p. 296: no order 5 with 3 evaluations [literature 2026-12-11]) | 4, Nystrom 1925 (HNW Table 14.2) [Q, X] | 4 stages, many [N] | 4 |
| 6 | 5 (Thm 2; not found in the literature read) | **5, Albrecht 1955 (eq. (2.1), p. 103); Battin 1976 (Table 7, general solution); Hairer-Wanner 1976 (p. 400); Hairer 1977 (Theorem 14, p. 291; family p. 297) [Q, X]** [literature 2026-12-11] | 5 stages, exact rationals (two-parameter family for generic (c_2, c_4); no solution over C for (c_2, c_4) = (1/3, 3/5), (1/3, 5/7), (1/3, 4/5); four rational members confirmed exactly by both checkers) [X]. **Not new** [literature 2026-12-11] [corrected, check rkn_lit_a]: q13, q14, q15 are the members alpha = 1/3, 1/4, 1/5 of Hairer's family (p. 297; Hairer lists 1/4, 1/5 and 1/2 - sqrt(3)/6, p. 298 [corrected, check rkn_lit_a, round 2]); q14 = Albrecht 1955, q15 = HW 1976; the family is Battin's (Table 7) [Q + X: his claim of generality plus four members checked] [corrected, check rkn_lit_a, round 2] and Hairer's Theorem 14 (Section 1) | **5** [corrected, check rkn_lit_a] (upper bound 1955, Albrecht; lower bound Theorem 2, no earlier proof found) |
| 7 | 6 (Thm 2); 6 stages need two equal nodes and bbar = b(1-c) (Lemmas 5, 6); 7 if the 20 reduced systems of 3.9 are empty over Q ([M]: 17 of 20 empty mod 65521, 3 running) | 7, Hairer 1977 Table 6 [Q; order checked from the 21-digit values rounded to 20 digits, N] [corrected, check rkn_lit_a]; Battin 1976 Table 8 [Q] | 7 stages, 624 numerical successes, one refined (residual 7e-32) and checked two ways [N]; 6 stages: none in about 10,000 starts | 6 or 7 (7 likely). [literature 2026-12-11] [corrected, check rkn_lit_a] Hairer 1977 (p. 291) found no order-7 method with 6 evaluations; his search was within methods with distinct nodes (Definitions 8, 17) [H]. Battin 1976 (pp. 1018-1019) argues (in outline) that (7,6) is impossible for distinct nodes p_1..p_5 with c_1 = 0, abar 1 = c^2/2, bbar = b(1-c), plus the degenerate repeated node p_1 = p_0 = 0 (a copied stage) [corrected, check rkn_lit_a, round 2] (read; covered by Lemma 5 with Theorem 2), so the case left in 3.9 is not covered |
| 8 | 7 (Thm 2); 7 stages need two equal nodes (Lemma 5) | 8, Hairer 1977 Table 7 (exact rationals) and DEP 1987b RKN8(6)9FM [Q, X]; Battin 1976 (p. 1020, partly numerical) [literature 2026-12-11] | 8 stages, two refined (residuals 2e-27, 4e-28) and checked two ways [N] (exact 8-stage methods exist in the literature, see Section 1); 7 stages: none in about 1,600 starts | 7 or 8 |
| 9 | 8 (Thm 2); 8 stages need two equal nodes (Lemma 5) | 11, Filippi-Graf 1986 RKN 9(8)-11 [Q, N] (and <= 11 via order 10) [literature 2026-12-11] | 8 stages: none in 1,600 starts (best residual 4e-7); 9 stages: run started | 8 to 11 |
| 10 | 9 (Thm 2) | 11, Hairer 1982 [Q; Table 2 checked from the 21-digit values rounded to 20 digits, N] [corrected, check rkn_lit_a]; Hairer 1982 (p. 84) calls 10 evaluations open [literature 2026-12-11] | 10 stages: run started | 9 to 11 |
| 11 | 10 (Thm 2) | <= 17 (= S_RK(11), via HNW (14.5)); Filippi-Graf 1986 RKN 11(10)-17: <= 18 [Q], 17 [H] (Section 1) [literature 2026-12-11] [corrected, check rkn_lit_a] | - | 10 to 17 |
| 12 | 11 (Thm 2) | <= 17, Dormand-El-Mikkawy-Prince 1987b, p. 426 [Q; literature 2026-12-11; coefficients not printed, so whether the last stage has nonzero y' weight is unknown] [corrected, check rkn_lit_a] | - | 11 to 17 |
| p >= 57 | Theorem 3, ~0.118 p^{3/2} (57 at p = 57, 116 at p = 100) | <= S_RK(p) <= (2/3) p^{3/2} + 4p | - | Theta(p^{3/2}) |

## 6. Files

**Files (`realization/rkn/`).** `rkn_trees.py` (SN-trees, exact conditions), `check_rkn.py` (validation on HNW methods),
`check_method.py` (order of a stored method, exact or 60 digits, plus an independent local-error test on a nonlinear
non-autonomous problem), `cutspaces.py` (dimensions of E_l, F_l, Ehat_k, Fhat_k), `count_bound.py` (Theorem 2 count),
`equality_cases.py` (dimension vectors allowed at n stages), `count_superlinear.py` (Theorem 3 count), `search_rkn.py`
(Python MINPACK search, refinement routine), `rkn_prog.py` + `rkn_ns.jl` (Julia NonlinearSolve search with structure
modes S0, S1, E0, E1, Rij), `refine_rkn.py`, `exact65.py` (exact order-6 methods), `gen_ms.py` (msolve inputs),
`launch.sh`, `batch1.sh`, `batchj.sh`, `batchr.sh`, `batchms.sh` (workstation launchers). Methods: `methods/`
(exact: s1_p2, s2_p3, s5_p6 x 4), `methods_known/` (Nystrom's order-4 and order-5 methods from HNW Table 14.2).
**[literature 2026-12-11]** Added to `methods_known/`, each transcribed from the paper and checked with `check_method.py`
(exact order in Fractions, or 60 digits with zero test 1e-20, plus the local-error test): `hairer_wanner1976_o6_s5.txt`,
`hairer1977_o6_s5_alpha1_4.txt` (exact, order 6), `hairer1977_o7_s7_table6.txt` (printed 21 digits rounded to 20,
order 7), `hairer1977_o8_s8_table7.txt` (exact, order 8), `hairer1982_o10_s11_table2.txt` (printed 21 digits rounded to
20, order 10) [corrected, check rkn_lit_a],
`filippi_graf1986_rkn98_o9_s11.txt` (28 digits, order 9), `dep1987a_rkn64_6fm_o6_s6.txt` (exact, order 6, 6 stages),
`dep1987b_rkn86_9fm_o8_s8_corrected.txt` (exact, order 8, 8 stages) and `dep1987b_rkn86_9fm_o6_s9_corrected.txt` (exact,
order 6): the last two with the misprints of DEP 1987b's Table 1 corrected as stated in their headers.
[literature 2026-12-11] Also `albrecht1955_o6_s5_eq2_1.txt` (Albrecht's (2.1), exact, order 6; = q14) and
`battin1976_o6_s5_table7_albrecht_nodes.txt` (Battin's Table 7 formulas evaluated at nodes 0, 1/4, 1/2, 3/4, 1; exact,
order 6; = q14).
Workstation: `~/rk_rkn/` (logs in `logs/`, raw solutions in `sols/`, refined methods in `methods_ws/`, msolve in `ms/`,
PIDs of launched batches in `pids.txt`; a batch's Julia child must be stopped by its own PID).
Added later: `equality_cases.py`, `count_superlinear.py`, `batchmsR.sh`, `batchmsR2.sh`, `batchmsRp.sh`, `batchmsFT.sh`,
`batchmsB.sh` (msolve batches of Section 3.9), `batchmsR8.sh` (prepared for (8, 7), not run), `ex65.sh` (on the
workstation only); `LITERATURE2.md`.

**Lemma 6 [P] (order 7 with 6 stages).** *A 6-stage method of order 7 has bbar = b(1-c) (here: b = d(I-C), bhat = 0).*
Proof. **[corrected]** A *generalized RKN tableau* is (A, C, eta, d, b) with A strictly lower triangular, C diagonal, a
column eta and rows d, b satisfying d w eta = <Q_w> and b w eta = <(1-t) Q_w> for the words of the linear conditions;
unlike RK, no condition A eta = C eta is needed. In a generalized tableau with the fewest stages, the columns W eta span
K^n (`lem:min`), so every w eta has first entry a multiple of eta_1, hence eta_1 != 0; with eta_1 != 0 the proofs of
Lemmas 1-3 and Theorem 2 go through (x_1 = P(0) eta_1 under START). Checker B found the generalized (7,5) case empty
modulo two primes [M]. A 6-stage method of order 7 therefore has the fewest stages also among generalized tableaux; so its columns W eta span K^6 (the reduction of `lem:min` in
`writeup/proof/short_proofs.tex` applies verbatim to RKN). In the branch END-only, dh_2 = 0, so bhat = 0. In the branches
with dh_2 = dh_3 = 1 (Section 3.7), the cut (I) at l = k = 3 is tight: 6 = dim E_3 + dh_3 = 5 + 1, so Fhat_3 = span{w}
is the full annihilator of E_3, and E_3 = ann(w). If bhat != 0, then bhat spans Fhat_1, which lies in Fhat_3, so
ann(bhat) = E_3; Fhat_1 is orthogonal to E_5 (1 + 5 = 6), so E_5 = E_4 = E_3. Then A E_3 and C E_3 lie in E_3, so E_3
is an invariant subspace containing eta of dimension 5 < 6, against spanning. QED
(Hence also, in those branches, w is a multiple of rho_0 = dA - d(I-C)^2/2, and the repeated node of Lemma 5 is c_n:
some stage i < n has c_i = c_n != 1.)
Checker B [M]: the (6,5) analog of Lemma 6 holds modulo 65521 for all i. Checker B's direct (7,6) tests of Lemma 6 did
not finish (time limit and memory).

## 7. What remains

1. Independent checks (two, as usual) of Theorem 2 (with Lemmas 1-3), Theorem 3 and its corollary, Lemmas 5 and 6, and
   the exact order-6 methods. Theorem 3 is new as far as the literature searched goes.
2. S_RKN(7): finish the 3 open reduced systems (G_16, G_26, G_36 or their F/T splits), then certify over Q (or find a
   hand argument that excludes c_i = c_6). Then S_RKN(7) = 7.
3. S_RKN(8): the same reduction (Lemma 5 holds; a Lemma 6 analog is not proved; 21 pairs x branches).
4. Orders 9 and 10: numerical searches at (9, 9), (10, 10), (10, 9) with structure; lower bounds 8 and 9.
5. **[literature 2026-12-11]** Done: Hairer 1977 and 1982, Battin 1976 and Albrecht 1955 read (Section 1). Order 6 with 5
   stages is classical (Albrecht 1955; Battin 1976; HW 1976; Hairer 1977). Battin's (7,6) nonexistence argument (an outline)
   assumes distinct nodes p_1..p_5 and simplifying assumptions (its one repeated node, p_1 = p_0 = 0, is a copied stage),
   so it does not settle S_RKN(7); item 2 remains open [corrected, check rkn_lit_a, round 2].
6. Better general bounds: an RKN analog of the growth-by-two lemma (`lem:two`) and of the START/END refinements in
   Theorem 3; the constant 0.118 in Theorem 3 is half of the RK constant 0.236 because the relation has degree 4.

## 8. Jobs still running on the workstation (2026-12-11, 05:58 workstation time), all in `~/rk_rkn/`

| core | batch PID (child PID) | what | ends at the latest | output |
|---|---|---|---|---|
| 26 | 768427 (msolve 768446) | G_26 then G_16 of Section 3.9, 3600 s each, own MemoryMax 15G | ~08:00 | `ms/batchR_65521.log` |
| 54 | 760649 (julia 760651) | (9, 9) search, 3600 s | ~06:50 | `logs/Q_p9_s9_full_91.log`, raw solutions `sols/raw_s9_p9_*` |
| 55 | 712712 (julia 762875) | (10, 10) search, 3600 s | ~06:52 | `logs/P_p10_s10_full_82.log`, `sols/raw_s10_p10_*` |
| 60 | 760466 (msolve 760507) | F_i6, T_i6 (i = 1..5) of Section 3.9, 2400 s each | ~12:40 (10 runs) | `ms/batchB_65521.log` |

Stop a batch by killing its batch PID and then its current child PID (both exact PIDs; `pids.txt` lists batch PIDs).
Successful (9,9)/(10,10) runs leave raw double solutions; refine with `python3 refine_rkn.py methods_ws sols/raw_...`
and check with `check_method.py`. Methods of order >= 9 found there must be stored (CLAUDE.md).
