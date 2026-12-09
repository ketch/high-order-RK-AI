# Check of `realization/connections/NOTES.md` (checker b, from the statements)

Date: 2026-12-09. Checker b. Method: I read the statements of `NOTES.md` (propositions, claims, numbers, quotations)
and confirmed or refuted each with my own reasoning and my own programs. I did not run or read the author's
scripts; I read the author's two search logs only at the end, to compare outcomes. I did not read
`realization/checks/connections_a/`. All computations ran on the laptop, each under one minute.

Labels: [P] proved, [N] numerical, [Q] quoted, [H] heuristic. Verdicts: **confirmed**, **confirmed with
corrections**, **refuted**, **not checked**.

## Summary table

| # | Statement in NOTES.md | Label there | Verdict | Basis |
|---|---|---|---|---|
| 1a | Prop. 1: caterpillars span a Hopf subalgebra H_cat; restriction G -> G_cat is a surjective homomorphism | P | confirmed | own proof (D1); caterpillar counts 2^{n-2} enumerated for n <= 9 (`counts.log`) |
| 1b | Prop. 2: p <= S_eff(p) <= S(p); S_eff(5) = 5 | P, Q | confirmed | own proof (D2); Butcher 2016, Subsection 388, tableau (388e), opened |
| 1c | Prop. 3(a): RB identity with f = 1 is tJ - Jt = J^2; R = CA - AC - A^2 generates F_k; f = g = 1 gives c^2 = 2Ac | P | confirmed (one factor) | `algebra_checks.py`: kernel spanned by uR v and u(a - c) for k <= 7; failure is -2 mu_2 1, not mu_2 1 |
| 1d | Prop. 3(b): nilpotent weight-0 RB operator on K^s forces c = 0 | P | confirmed (needs char 0 or char > s) | own proof (D3). The gloss "an explicit stage matrix can never satisfy it exactly" is false as stated (A = 0 does); true when c != 0 |
| 1e | tJ^2 - J^2 t = 2J^3 | P | confirmed | algebra + `algebra_checks.py` |
| 2a | W >= (S(p)-1)/(p-1) at depth p | P | confirmed, but "W = largest level width = number of processors" is wrong | D4: the bound holds for the processor count of any schedule of length p; level width can exceed the processor count (extrapolation: width p-1, ceil(p/2) processors) |
| 2b | W >= 2 for p >= 5, W >= 3 for 18 <= p <= 100, W >= 4 for 61 <= p <= 100 | P | confirmed | `width_bound.py` against `figures/lower_bounds.txt` and `stage_bounds.md` |
| 2c | Definition of depth (stage 1 at level 0; depth = 1 + max level) and s <= 1 + (p-1)W | — | confirmed | D4; depth = number of sequential f-evaluations; b A^{p-1} 1 != 0 forces depth >= p |
| 3a | **Order 6 (linear) at depth 6 needs 8 stages, not 7** | N | **refuted** | 7-stage depth-6 tableaux exist for two of the five profiles; verified to 60 digits on all 63 words and by tree recursion, observed order 6.0 (D5) |
| 3b | **"If this holds for classical order too, ... no analog at order 6 with 7 stages"** | H | **refuted (numerically)** | 7-stage explicit tableaux of **classical** order 6 with depth 6 (2 processors, 6 effective stages): all 37 tree conditions to 3e-61 at 60 digits; observed order 6.0 on a nonlinear problem (D6) |
| 3c | 8-stage depth-6 table: "five profiles without a solution" | N | partly refuted | profile (author's notation) 1,2,1,1,1,2 has solutions (3/28 starts here, and trivially by padding a 7-stage solution with an unused stage); 1,1,1,1,2,2 also has solutions by padding although my search missed them |
| 3d | Depth table of stored methods (13, 16, 18, 24, 28, 41, 47; largest level 1, 2, 2, 3, 3, 2, 3) | N | confirmed with a caveat | D7, `my_depth.py`; agrees only if entries below ~1e-60 are treated as zero (e.g. a_{28,27} = 3.7e-224 in s47-p20); with exact-zero test the depths are 13, 16, 18, 28, 36, 43, 55 |
| 4 | Generic length: 49 at p = 10, 6364 at p = 20 (and the rest of the table) | P | confirmed | D8; definition: least s with s(s+1)/2 >= N_p; all table entries recomputed (`counts.log`) |
| 5 | Spreading out: no tableau over Q-bar implies none over F-bar_l for all but finitely many l | P | confirmed with corrections | D9: statement (a) needs "algebraically closed" tests, and the exceptional primes are unknown; an order-9 instance (139 divides 4448) is already in `short_proofs.tex` |
| 6 | References | Q | mostly confirmed; two misattributions; one wrong absence claim | D10 |
| 7 | Overstatements | — | several | D11 |

## Details

### D1. Proposition 1 [P, confirmed]

Caterpillar: every vertex has at most one non-leaf child. (i) A subtree rooted at any vertex keeps each vertex's
children, so it is a caterpillar. (ii) The trunk after an admissible cut: each remaining vertex keeps a subset of its
children, and a child that was a leaf stays a leaf, so the number of non-leaf children cannot increase. Hence
Delta(H_cat) is in H_cat (x) H_cat. H_cat is the polynomial algebra on a subset of the free generators of H_CK,
graded and connected, so it is a Hopf subalgebra (the antipode recursion stays inside), and every character of H_cat
extends to H_CK. Restriction respects convolution because it only uses Delta. Caterpillars are exactly the trees
whose elementary differentials can be nonzero for y' = M(t)y written autonomously (two non-leaf children would both
need the y-slot of a linear f). Counts (explicit enumeration of rooted trees, `counts.py`): 1, 1, 2, 4, 8, 16, 32,
64, 128 caterpillars of order 1..9, i.e. 2^{n-2} for n >= 2, and 2^{p-1} of order <= p.

### D2. Proposition 2 [P, confirmed]

Ladders t_n span a Hopf subalgebra with Delta t_n = sum_k t_k (x) t_{n-k}, so alpha -> R_alpha = 1 + sum alpha(t_n) z^n
is a homomorphism into a commutative group and is constant on conjugacy classes; effective order p forces
b A^{n-1} 1 = 1/n! for n <= p, so A^{p-1} != 0 and s >= p. Upper bound beta = 1. Butcher 2016 (project copy),
Subsection 388: "Deriving an effective order five method using simplifying assumptions" derives an explicit method
with s = 5 and gives the tableau (388e); definition (388a) and G1/(1 + H_p) in Subsection 387 as quoted.

### D3. Proposition 3 [P, confirmed with two small corrections]

(a) With f = 1, J(1) = t, so t J(g) = J(J(g) + t g): tJ - Jt = J^2. With A in place of J and C in place of t this
gives R = CA - AC - A^2. `algebra_checks.py` verifies, for k = 2..7 with exact rational linear algebra, that the kernel
of P -> P(J,t)1 on noncommutative polynomials of degree <= k equals span{u R v} + span{u(a - c)}; since
u(A - C)1 = 0, the columns of F_k are spanned by u R v 1. With f = g = 1: c^2 = 2Ac; its failure c^2 - 2Ac equals
-2 mu_2 1 (`short_proofs.tex` line 192: mu_2 1 = Ac - c^2/2), a multiple of mu_2 1, not mu_2 1 itself.
(b) The induction A(c^{n-1}) = c^n/n divides by n <= s, so it needs characteristic 0 or > s; then c^s = s! A^s 1 = 0
and c = 0. The proof only uses the identity with f = 1. The sentence after the proof, "an explicit stage matrix can
never satisfy it exactly", is false as written (A = 0 satisfies it); it holds for c != 0, e.g. whenever b c = 1/2.
tJ^2 - J^2 t = 2J^3 follows from tJ = Jt + J^2 applied twice; also checked on polynomials.

### D4. Processor bound [P, confirmed; definition corrected]

With the note's definition (level 0 = stages with zero row; level = longest chain; depth = 1 + max level), depth is
the number of sequential f-evaluations, and b A^{p-1} 1 = 1/p! forces depth >= p. Level-0 stages all equal f(t_0, y_0)
(c_i = 0), so a reduced method has one. With W stages per level, s <= 1 + (p-1)W, so W >= (S(p)-1)/(p-1). The first
stage is counted correctly. Lower bounds are caterpillar bounds, so they apply.

Correction: "width W = largest number of stages on one level = number of processors needed" is not right. Stages can
be scheduled later than their level without increasing the depth, so the number of processors can be smaller than
the largest level width. Euler extrapolation has level widths p-1, p-2, ..., 1 but runs in p sequential steps on
ceil(p/2) processors (Ketcheson and bin Waheed 2014, Table 1, column P, opened via arXiv:1305.6165v3). The bound
s <= 1 + (p-1)P still holds for the processor count P of any schedule with p steps (step 0 can only compute the
level-0 stage), so all stated consequences stand for processors as well.

`width_bound.py`: with L(5..11) = 6, 7, 9, 11, 13, 15, 17 and `figures/lower_bounds.txt` for 12..100,
ceil((L-1)/(p-1)) >= 2 for all 5 <= p <= 100, >= 3 exactly from p = 18 on (L(17) = 33 < 34, L(18) = 36), >= 4 exactly
from p = 61 on (L(60) = 178 < 179, L(61) = 182). Asymptotically (2/3)(p/2)^{3/2}/p = 0.236 p^{1/2}.

### D5. Depth-6 searches, linear order 6 [N; the note's 7-stage claim is refuted]

Own code `dsearch.py`: unknowns are the entries a_ij allowed by a level profile (n_0 = 1 stage on level 0, given widths
on levels 1..5, a_ij free only if level(j) < level(i)) and b; residuals b w 1 - int_0^1 w(J,t)1 dt for the 32 canonical
words (|w| <= 5, ending in C or empty); analytic Jacobian (checked against central differences, max diff 3e-9);
MINPACK LM from N(0, 0.5^2) starts. Every reduced depth-6 tableau with 7 stages fits one of five profiles (level 0 has
one stage, levels 1..5 at least one, total 7). Profiles below are widths of levels 1..5 (the author's logs prepend the
level-0 entry 1).

7 stages (seed 11, 45 s per profile, `p6_s7.log`):

| widths 1..5 | starts | solved (max res < 1e-11, max coef < 1e6) | best max residual |
|---|---|---|---|
| 1,1,1,1,2 | 30 | 0 | 1.8e-7 (max coef 550) |
| 1,1,1,2,1 | 29 | **3** | 6e-17 (max coef 2.8) |
| 1,1,2,1,1 | 30 | 0 | 9.0e-8 (max coef 500) |
| 1,2,1,1,1 | 26 | 0 | 8.2e-8 |
| 2,1,1,1,1 | 29 | **2** | 3e-17 (max coef 4.0) |

Verification (`find_save.py`, `verify_trees.py`): the solutions were polished in 60-digit arithmetic on all 63 words
of length <= 5 (not only the 32 canonical ones): max residuals 3e-62, 1e-61 (profile 1,1,1,2,1) and 6e-62, 4e-62
(profile 2,1,1,1,1). Levels recomputed from the entries: [0,1,2,3,4,4,5] and [0,1,1,2,3,4,5], depth 6. Max |a_ij|
between 1.1 and 12. An independent tree-recursion check over all 20 caterpillars of order <= 6 gives residuals
<= 2.5e-16 in double precision; the 5 non-caterpillar trees are not satisfied (1e-4 to 1.5e-1). On
y' = M(t)y with random 3x3 M_0 + sin(2t)M_1 + e^{-t}M_2, the observed orders between N = 10, 20, 40, 80 steps are
5.9-6.2 for all four tested tableaux.

The three profiles without solutions show the border behavior: continuing LM from the best point
(`refine_best.py`, `refine_unsolved.log`) lowers the residual only while the coefficients grow (e.g. profile
1,2,1,1,1: 1.2e-7 at max coef 110 to 4.7e-8 at 450), with two nodes coalescing and their weights growing with opposite
signs (e.g. c = 0 and 4e-4 with b_1 = 26.7, b_2 = -26.7). So these are approximate solutions at infinity, consistent
with the tangent-point picture of Section 3.1.

Comparison with the author's log `depth_search_p6_s7.log`: the author ran 11-14 starts per profile and found none.
My success rates on the two good profiles are about 7-10 %, so 11-13 failures had probabilities of roughly 0.25 and
0.45. The negative conclusion was a sampling failure.

8 stages (seed 12, 45 s per profile, `p6_s8.log`): solved in widths 1,1,1,3,1 (5/34), 1,1,2,2,1 (14/37), 1,2,1,2,1
(27/47), 1,2,2,1,1 (15/35), 2,1,1,1,2 (3/28), 2,1,1,2,1 (49/69), 2,1,2,1,1 (33/53), 2,2,1,1,1 (15/37), 3,1,1,1,1
(12/38); none in 1,1,1,1,3, 1,1,1,2,2, 1,1,2,1,2, 1,1,3,1,1, 1,2,1,1,2, 1,3,1,1,1. Adding an unused stage
(b_i = 0) to a 7-stage solution gives solutions for every 8-stage profile that contains a 7-stage solvable profile
plus one stage, in particular 2,1,1,1,2 (author's 1,2,1,1,1,2, listed by the note as unsolved) and 1,1,1,2,2 (missed by
my search too). So the sentence "the five without a solution have a widened last level or a width-3 level at levels
2-3" is wrong for 2,1,1,1,2 and its pattern statement is not meaningful.

### D6. Classical order 6, 7 stages, depth 6 [N, new]

Random starts for all 37 tree conditions (`classical_search.py`, finite-difference Jacobian, about 6 starts per
50 s) found nothing in 5-6 starts per profile (`classical_p6_s7.log`; stopped early). Starting instead from the
linear solutions of profile 1,1,1,2,1 (`classical_from_linear.py`), LM converged in 3 of 11 starts. Polished in
60-digit arithmetic on all 37 rooted trees of order <= 6 (`verify_classical.py`, tree recursion, exact 1/gamma):
max residuals 2.9e-61, 4.5e-61, 1.9e-61; levels [0,1,2,3,4,4,5], depth 6; observed orders on a nonlinear
nonautonomous 2x2 system 5.97-6.07. One of them has c = (0, 1/3, 1/3, 1, 0.7236..., 0.2763..., 1) (the inner nodes
look like (5 +- sqrt 5)/10) and b = (1/12, 0, 0, 0.5033..., 5/12, 5/12, -0.4200...). Tableau to 50 digits:
`classical_p6_s7_depth6_1_1_1_2_1.txt`.

So an explicit 7-stage method of classical order 6 runs in 6 sequential f-evaluations on 2 processors (numerically;
existence of an exact real tableau is not proved here, though the residuals and the algebraic-looking nodes make it
very likely). With W >= 2 for p >= 5 this gives W(6) = 2 numerically, as W(5) = 2 (Butcher's example quoted by van
der Houwen and Sommeijer). I did not check whether this is in the literature (Norsett-Simonsen 1989, Iserles-Norsett
1990 and Jackson-Norsett 1995 are the likely places; not opened). Natural next test: order 7 with 9 stages at depth 7.

### D7. Stored methods: depths [N, confirmed with a caveat]

`my_depth.py` (own parser, mpmath): with |a_ij| <= 1e-60 treated as zero I get exactly the note's table: depths 13,
16, 18, 24, 28, 41, 47 and largest level widths 1, 2, 2, 3, 3, 2, 3. With an exact-zero test the four larger
methods are deeper (s31_p16: 28, s39_p18: 36, s47-p20: 43, s60-p23: 55), because the files contain entries such as
a_{15,14} = -1.9e-228 (s31), a_{28,27} = 3.7e-224 (s47), a_{37,36} = 1.3e-172 (s60): numerical zeros far below the
stated precision. The note should say that a threshold was used. For the "decimal approximations of real algebraic
coefficients" files (s47, s60) I cannot confirm that the exact entries are zero.

### D8. Generic length [P, confirmed]

Definition (Section 1.3 item 3): if s(s+1)/2 < N_p then generic l_p > s, so generic l_p >= least s with
s(s+1)/2 >= N_p. Explicit tableaux with s stages have s(s-1)/2 + s parameters, and tableaux with fewer stages embed
by zero padding. Recomputed (A000081 by the Euler-transform recursion, cross-checked by enumeration up to order 9):
N_p = 1205, 7813, 141083, 20247374, 1547867058882 for p = 10, 12, 15, 20, 31; generic l_p >= 49, 125, 531, 6364,
1759470; in G_cat (2^{p-1}): 32, 64, 181, 1024, 46341. All entries agree. The growth is about sqrt(2 N_p), exponential.

### D9. Primes [P, confirmed with corrections]

Precise statement: fix (p, s) and the system (caterpillar or all trees) of order conditions with s stages; its
coefficients lie in Z[1/p!] because gamma(tau) is a product of subtree sizes <= p. If the system has no solution over
Q-bar (equivalently over C), the Nullstellensatz gives N = sum g_i f_i with N a nonzero integer and g_i in
Z[1/p!][x]; for every prime l > p with l not dividing N there is then no solution over F-bar_l, hence none over any
F_{l^k}. Conversely a solution over a number field reduces to solutions over finite extensions of F_l for all but
finitely many l. Corrections:
- (a) "a search modulo a large random prime is a valid test of existence in characteristic 0, up to finitely many
  exceptional primes" holds only for tests over the algebraic closure (Groebner bases mod l). A search for F_l-points
  is not such a test in the direction "solutions exist over Q-bar", because the reductions live in extensions of F_l.
  The exceptional primes are not known in advance (N is not known), which is exactly the caveat in the project
  CLAUDE.md about msolve modulo one prime.
- (b) for order 10 with 14 stages the needed hypothesis is impossibility over C; `short_proofs.tex` (line 852)
  proves 15 stages over R and refers to `realization/order10_short` for other fields, as the note says.
- The note proposes to test whether exceptional primes divide a resultant of the proof. `short_proofs.tex` line 826
  already has such an instance at order 9: the proof divides by 4448 = 2^5 * 139, and there is a 12-stage tableau over
  the field with 139^2 elements. The note should cite it.

### D10. References [Q]

Opened (content checked):
- van der Houwen, Sommeijer, J. Comput. Appl. Math. 29 (1990) 111-127, doi:10.1016/0377-0427(90)90200-J (CWI copy of
  the journal pages). The quotations are verbatim: "The next question is the least number of processors needed to
  implement an optimal explicit RK method" and "So far, we did not succeed in answering the question of least number
  of necessary processors." Iserles-Norsett [9] is credited with the lower bound of p effective stages, and the
  5th-order 6-stage Butcher method on two processors is "mentioned" in [12]. **Misattribution in the note:** the
  question whether p effective stages always suffice was posed in [12] = S. P. Norsett, H. H. Simonsen, *Aspects of
  parallel Runge-Kutta methods*, LNM 1386, Springer 1989, 103-117, doi:10.1007/BFb0089234, not by Jackson and Norsett
  ([10] there is cited for iterating implicit RK methods). The note's Section 9 item 2 ("the origin of the depth
  question") should name Norsett-Simonsen. The paper's "optimal" methods have order = number of effective stages,
  which matches the note's depth p.
- Benvenuti, Farina, IEEE TAC 49 (2004) 651-664 (record via Crossref; content from the "to appear" preprint hosted at
  Rutgers, which may differ from the published text). "still an essentially open problem" is verbatim (end of
  Section VI). **Misattribution:** Example 9 is a third-order H(z) whose minimal positive realization has order 4; the
  fourth-order family H(z, m) with positive realizations of order >= m+1 for every m >= 4 is due to B. Nagy and
  M. Matolcsi, IEEE Trans. Circuits Syst. I 50 (2003) 782-784 (their [126]), which Benvenuti-Farina report.
- Landsberg, Teitler, FoCM 10 (2010) 339-366, arXiv:0901.0487: Proposition 10.1 says exactly what is quoted (ranks
  1, 2, d; normal forms x^d, x^d + y^d, x^{d-1}y); rank d of x^{d-1}y via Theorem 4.1 (Comas-Seiguer) and
  Corollary 4.5. Confirmed.
- Butcher 2016: Theorem 317A (statement and proof as described; the constructions are direct sums, scaling and one
  appended stage, so explicit tableaux suffice), Subsection 387 (H_p, G1/(1 + H_p), Theorems 387E and 387G: C(xi) and
  D(xi) are normal subgroups of G1), Subsection 388 (effective order, explicit s = 5 example (388e)). Confirmed.
- Hairer-Norsett-Wanner I, Section II.14: "explicit Nystrom methods (14.8) of order 5 with s = 4 can now easily be
  constructed", text before (14.28); (14.8) is for y'' = f(x, y). Confirmed.
- Zhang, RKResearch, `ai-generated/research/erk-near-order-p-stage-closure/README.md` (raw GitHub): for every p >= 1
  and delta > 0 a real explicit p-stage tableau with all residuals tau! b Phi_tau - 1 below delta for |tau| <= p,
  unbounded coefficients. Confirmed. **Its construction sets c_1 = 0, c_i = eps^{2^{p-i}}**, so all nodes coalesce
  at 0 as eps -> 0. Open problem 7 ("do Zhang's p-stage limits have coalescing nodes?") is answered for this family
  by the README itself.
- Ketcheson, bin Waheed, CAMCoS 9 (2014) 175-200, arXiv:1305.6165: Table 1 gives Ex-Euler s = (p^2-p+2)/2,
  s_seq = p, P = ceil(p/2) processes. Confirmed, and relevant to D4.
- Brouder, EPJC 12 (2000) 521-534, arXiv:hep-th/9904014: says Butcher showed Runge-Kutta methods are "dense" in the
  space of rooted tree homomorphisms (attributing it to Butcher 1972). Confirmed.
- Connes, Kreimer, CMP 199 (1998) 203-242, arXiv:hep-th/9808042: Theorem 2 is the universal property among
  commutative Hopf algebras with a Hochschild 1-cocycle L (= B+). The note's "universal commutative algebra with a
  1-cocycle" should say "commutative Hopf algebra".
- Amendola, Friz, Sturmfels, Forum Math. Sigma 7 (2019) e10, arXiv:1804.08325: **the note's absence claim is wrong**.
  Example 2.2 treats the "canonical monomial path" t -> (t, t^2, ..., t^d) (the moment curve; equal to the note's
  moment path up to a diagonal rescaling) and gives its signature entries in closed form. I did not see RK-type
  realizations there.

Records confirmed (Crossref; content not checked): Butcher 1972 Math. Comp. 26, 79-106; Butcher 1969 LNM 109,
133-139; Chartier-Hairer-Vilmart FoCM 10 (2010) 407-427; Iyudu Comm. Algebra 42 (2014) 3507-3540
(doi:10.1080/00927872.2013.788184); Berstel-Reutenauer CUP (Crossref date 2010, doi:10.1017/CBO9780511760860; the
series number 137 not checked); Iserles-Norsett Phil. Trans. A 357 (1999) 983-1019; Lyons-Victoir Proc. R. Soc. A 460
(2004) 169-198, doi:10.1098/rspa.2003.1239; De Loera-Lee-Malkin-Margulies ISSAC 2008, 197-206,
doi:10.1145/1390768.1390797 (the journal version is J. Symbolic Comput. 46 (2011) 1260-1283, under a different
title); Iserles-Norsett IMA J. Numer. Anal. 10 (1990) 463-488; Jackson-Norsett SIAM J. Numer. Anal. 32 (1995) 49-82;
Kiehl, Appl. Numer. Math. **17(4) (1995) 397-409** (the note left the volume open); Blanes-Casas Appl. Numer. Math. 54
(2005) 23-37; Rumelin SIAM J. Numer. Anal. 19 (1982) 604-613.

Not opened: Guo, Notices AMS 56(11) (2009) 1436-1437 (ams.org returned 403; the identity itself is verified in D3);
Kiehl 1995 (content; zbMATH refused); Sommeijer 1993 (RKN); Moenius Zenodo (checked elsewhere).

### D11. Overstatements and other remarks

- Summary row 1, Section 5.1 and open problem 1 rest on "7 stages of depth 6 cannot have linear order 6 (the
  numerics say so)"; this is false (D5), and even classical order 6 has 7-stage depth-6 methods (D6). The
  "Conjecture [H]: at depth p the number of stages grows quadratically" loses its numerical support at p = 6; only the
  Euler-chain argument remains.
- Section 3.2: "depth-minimal methods are (as far as known) wide" contradicts the note's own citation (Butcher's
  6-stage order-5 method of depth 5 on two processors) and D6.
- Section 2.1: absence claim about the moment path in Amendola-Friz-Sturmfels is wrong (D10).
- Section 1.5: "the linear conditions test only the Rota-Baxter identity with one argument equal to 1" is an
  interpretation; the provable content is Prop. 3(a). The table of "three regimes" is a compilation of cited results,
  correctly labeled.
- Prop. 1 and Prop. 2 are elementary; the note does not claim novelty for them, which is appropriate. I did not
  search whether Prop. 1 is in the literature.
- Open problem 7 is already answered for Zhang's family (D10).

## Files

All in `realization/checks/connections_b/`:
`dsearch.py` (linear depth-profile search), `run_p6.sh`, `p6_s7.log`, `p6_s8.log`; `refine_best.py`,
`refine_unsolved.log`; `find_save.py`, `find_11121.log`, `find_21111.log`, `sols_1_1_1_2_1_seed21.npy`,
`sols_2_1_1_1_1_seed11.npy`; `verify_trees.py`, `verify_trees.log`, `verify_trees_21111.log`;
`classical_search.py`, `run_classical.sh`, `classical_p6_s7.log` (stopped early), `classical_sol_p5_*.npy` (order 5,
6 stages, depth 5: Butcher-type check); `classical_from_linear.py`, `classical_from_linear.log`,
`classical_p6_1_1_1_2_1_from_linear.npy`, `verify_classical.py`, `verify_classical.log`,
`classical_p6_s7_depth6_1_1_1_2_1.txt`; `my_depth.py`, `my_depth.log`; `counts.py`, `counts.log`;
`algebra_checks.py`, `algebra_checks.log`; `width_bound.py`, `width_bound.log`.
