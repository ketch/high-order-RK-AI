# Check of `realization/connections/NOTES.md` (connections to other fields)

Date: 2026-12-09. Independent checker, laptop only. Object: `realization/connections/NOTES.md` (533 lines, 2026-12-09),
with `depth_of_methods.py`, `depth_search.py`, `depth_search_p6_s7.log`, `depth_search_p6_s8.log`. No existing file was
changed. Labels as in the note: [P] proved, [N] numerical, [Q] quoted, [H] heuristic.

Verdicts: **correct**; **correct, wording** (true, but the text says more than is shown or is imprecise; fix given);
**repaired** (gap or error in the argument, repair given); **wrong** (counterexample or contradicting source);
**not checked**.

## Summary table

| # | Item (section of the note) | Label | Verdict |
|---|---|---|---|
| 1 | Prop. 1: caterpillars span a Hopf subalgebra; restriction G -> G_cat surjective homomorphism (1.2) | P | correct |
| 2 | 2^{n-2} caterpillars of order n; dim of truncated G_cat is 2^{p-1} (1.2) | P | correct |
| 3 | "every lower bound of this project is a statement about G_cat" (1.2) | - | correct, wording (true for the explicit bounds of README/stage_bounds, which state that they use only the caterpillar conditions; say so) |
| 4 | l_p subadditive under composition (1.3.1) | P | correct |
| 5 | l_p(e^theta) = l_p(e) (1.3.2) | P | correct |
| 6 | Generic elements: s(s+1)/2 < N_p implies l_p > s; G_cat version (1.3.3) | P | correct |
| 7 | Table: N_p = 1205, 7813, 141083, 2.0e7, 1.5e12; generic l_p >= 49, 125, 531, 6364, 1759470; G_cat >= 32, 64, 181, 1024, 46341 (1.3) | N/P | correct (recomputed, `counts.py`) |
| 8 | Row l_p(e) = S(p): 15, 19, 27-28, 42-47, 75-107 (1.3) | Q | correct (matches README and `stage_bounds.md`) |
| 9 | l_p(e) = S(p) = Theta(p^{3/2}) (1.3.4) | Q | correct (FINDINGS 50, 55) |
| 10 | Border length of e is exactly p, from Zhang's closure theorem (1.3.5) | Q+P | correct; Zhang's README says what is claimed (opened today) |
| 11 | Dictionary: Butcher group, G_p = G1/(1+H_p), Theorem 317A, explicitness of its proof (1.1) | Q | correct (Butcher 2016 opened) |
| 12 | Brouder: RK methods "dense" (1.1) | Q | correct (Brouder's text, attributing it to Butcher 1972) |
| 13 | Effective order definition via conjugacy, Butcher 2016 Subsection 388 (1.4) | Q | correct |
| 14 | Prop. 2: p <= S_eff(p) <= S(p) (1.4) | P | correct |
| 15 | Butcher derives an explicit 5-stage method of effective order 5, so S_eff(5) = 5 (1.4) | Q | correct (Butcher 2016, (388e)) |
| 16 | Connes-Kreimer universal property of (H_CK, B+) (1.5) | Q | **correct, wording**: CK's Theorem 2 is universality among commutative *Hopf* algebras with a 1-cocycle; the property needed for K^s with A (not a Hopf algebra) is that rooted forests with B+ form the free (initial) commutative algebra with one linear operator. That is an elementary fact; see details |
| 17 | (K[t], J) is a weight-0 Rota-Baxter algebra (1.5) | Q | correct (identity verified directly; Guo 2009 record only) |
| 18 | Prop. 3(a): f = 1 gives tJ - Jt = J^2; failure R = CA - AC - A^2; f = g = 1 gives c^2 = 2Ac, failure -2 mu_2 1 (1.5) | P | correct |
| 19 | Prop. 3(b): nilpotent weight-0 RB operator on K^s has A1 = 0 (1.5) | P | correct (needs characteristic 0 or > s) |
| 20 | "an explicit stage matrix can never satisfy it exactly (b)" (1.5) | - | **wrong as stated**: A = 0 satisfies it. Correct form: an explicit stage matrix satisfying it has c = 0, so no explicit method of order >= 2 has one |
| 21 | C(xi), D(xi) normal subgroups (Thms 387E, 387G) (1.5) | Q | correct |
| 22 | "C(xi) is the RB identity for arguments that are powers of c of low degree" (1.5) | - | correct, wording: precisely, C(xi) <=> RB(1, c^j) for 0 <= j <= xi-2 (characteristic 0) |
| 23 | Three-regimes table (1.5) | P/Q | correct; the m(k) = k+1 entry is correct; wording issue in the paragraph after it (item 24) |
| 24 | "without the triangular constraint it is k+1" (1.5) | - | correct, wording: the k+1 example (collocation) drops nilpotency of A as well, not only triangularity |
| 25 | Signature dictionary: I = signature of the moment path; b c^k and b C^{k2} A C^{k1} 1 (2.1) | P | correct |
| 26 | Linear order p <=> agreement in all words of weight <= p (2.1) | P | correct |
| 27 | Amendola-Friz-Sturmfels: polynomial and piecewise linear paths, no moment path in abstract (2.1) | Q | correct (abstract) |
| 28 | Benvenuti-Farina 2004: H(z,m) with positive realizations of order >= m+1, m >= 4; "still an essentially open problem" (2.2) | Q | correct, wording: the H(z,m) result is reported in their Example 9 from Nagy and Matolcsi (2003, their ref. [126]); attribute it to them |
| 29 | Structured realization dimension S_lin(p) vs p without the diagonal constraint (2.2) | P/Q | correct (short_proofs.tex, remark "Where the special form..."); minor: an RK realization has state dimension s+1 in `CONNECTIONS.md`, so say "s stages" or "dimension s+1" consistently |
| 30 | Lemma `lem:two`: fourth row is the tangent functional P -> P'(xi) (3.1) | P | correct reading; "precisely the statement" overstates (item 31) |
| 31 | "the dimension of F_k grows by at least two is precisely the statement that diagonal C cannot produce tangent functionals" (3.1) | - | correct, wording: this is the mechanism of the final contradiction in the proof, not an equivalent statement |
| 32 | Landsberg-Teitler Prop. 10.1 (3.1) | Q | correct (opened) |
| 33 | Unbounded gap: border length p vs length >= 0.236 p^{3/2} - O(p) (3.1) | P | correct |
| 34 | "I did not check whether the nodes coalesce" in Zhang's families; open problem 7 (3.1, 6.7) | H | **answered by Zhang's own formula**: c_1 = 0, c_i = eps^{2^{p-i}}, so all p nodes tend to 0 (one p-fold confluent point, not pairs). Open problem 7 should be removed or restated |
| 35 | Depth table of seven stored methods (3.2) | N | correct (rerun, and independent Decimal reader; robust for tolerances 1e-60 to 1e-12; with tolerance exactly 0 the numerical files give larger depths because of stored noise of size 1e-230) |
| 36 | Exclusions at orders 17/18 are degree-bounded Nullstellensatz certificates; NulLA (3.3) | Q | correct (arXiv:0801.3788 opened, NulLA is named there) |
| 37 | Spreading out: no solution over Q-bar => none over F-bar_l for all but finitely many l; converse (3.3) | P | correct, with hypotheses stated below |
| 38 | (a) "a search modulo a large random prime is a valid test of existence in characteristic 0, up to finitely many exceptional primes" (3.3) | - | **correct, wording**: the exceptional sets (in both directions) are not known in advance, so this is not a certificate; and a search over the prime field F_l can miss solutions that live only in F_{l^f} (the project's own 12-stage order-9 tableau is over F_{139^2}) |
| 39 | (b) order-10 tableaux over F_13, F_73, F_463, F_1231 occur at finitely many primes, "provided that 14 stages are impossible over C" (3.3) | P | correct; the proviso is what the project claims (short_proofs.tex line 74: other fields of characteristic 0 in `realization/order10_short/PROOF.md`) |
| 40 | Hilbert matrix, Jacobi (1,1), Lobatto nodes (4) | standard | correct |
| 41 | Signature (3,3), c_4 = c_5, Butcher's orthogonal cubic, Theorem J (4) | dictionary | spot-checked against the cited files: consistent |
| 42 | Legendre congruence P_{N+1}(y) = y^{N+1} mod l, N = l^h (4) | - | correct (sympy check for (l,h) = (3,1),(3,2),(5,1),(5,2),(7,1)) |
| 43 | van der Houwen-Sommeijer 1990, Introduction: quotes (5.1) | Q | quotes correct (opened); **attribution wrong**: the question whether p effective stages suffice was posed in their ref. [12], Norsett and Simonsen (LNM, 1989), not by Jackson and Norsett; Butcher's 6-stage example is also mentioned in [12] |
| 44 | Upper bound on processors missing (5.1) | - | **omission**: the same paper shows that PIRK with an s-stage Gauss corrector (order 2s) needs only s processors, so W(p) <= ceil(p/2). This should be stated next to the lower bound |
| 45 | Processor bound W >= (S(p)-1)/(p-1) at depth p (5.1) | P | correct |
| 46 | W >= 2 for p >= 5; W >= 3 for 18 <= p <= 100; W >= 4 for 61 <= p <= 100 (5.1) | P/N | correct (recomputed from `figures/lower_bounds.txt`; thresholds are sharp in the table: W bound 2 at p = 17, 3 at p = 60) |
| 47 | W >= about 0.236 p^{1/2} (5.1) | P | correct |
| 48 | Euler extrapolation: depth p, 1 + p(p-1)/2 stages, average width p/2 (5.1) | P | correct (the width itself is p-1) |
| 49 | Ketcheson-bin Waheed 2014 tabulate processors for extrapolation (5.1) | Q | correct (Table 1 opened: "number of processes required to achieve optimal speedup") |
| 50 | Kiehl 1995: lower bounds on parallel stages for several classes (5.1) | Q | correct at record/abstract level |
| 51 | Depth-search table, p = 4 and 5 (5.1) | N | reproduced with seed 0 (9/20; 0/20; 13/30 vs 14/30; 20/30) |
| 52 | Depth-search, p = 6, 7 stages: 0 solved in 61 starts, best 6e-8 to 1e-6 (5.1) | N | reproduced exactly (deterministic rerun); **evidence weaker than presented**, see details |
| 53 | Depth-search, p = 6, 8 stages: 10 of 15 profiles solved (5.1) | N | correct: the same 10 profiles are solved in the rerun; counts per profile equal or within 1-2 of the log |
| 54 | "the five without a solution have a widened last level or a width-3 level at levels 2-3" (5.1) | - | correct, wording: two *solved* profiles (1,1,1,2,1,2 and 1,1,1,1,2,2) also have a widened last level |
| 55 | Graded-A statements: columns with m letters A supported on levels >= m; rows with m' letters A on levels <= p-1-m' (5.1) | P | correct |
| 56 | Conjecture: quadratic stage count at depth p (5.1) | H | labeled; upper bound p^2/2 + O(p) follows from PIRK (item 44), not mentioned |
| 57 | HNW I, II.14: explicit Nystrom order 5 with 4 stages (5.3) | Q | correct (opened) |
| 58 | tJ^2 - J^2 t = 2J^3 (5.3) | P | correct |
| 59 | CONNECTIONS Section 2: s >= p + dim F_{p-1} >= 2p-1, sharp at p = 6; lem:two needs 5 <= k <= p-5 (5.4) | Q | correct |
| 60 | Records: Iserles-Norsett 1990 and 1999, Jackson-Norsett 1995, Butcher 1969, Blanes-Casas 2005, Iyudu 2014, Brouder 2000, Connes-Kreimer, Landsberg-Teitler | Q | records confirmed |
| 61 | Records not rechecked: Butcher 1972, Chartier-Hairer-Vilmart 2010, Lyons-Victoir 2004, Rumelin 1982, Berstel-Reutenauer 2011, Guo 2009 page numbers, Sommeijer 1993 | Q | not checked |
| 62 | Internal references to sections | - | wording: line 9 and Section 2.2 refer to "Section 9" for sources and searches, but they are in Section 8; line 7 lists Sections 2.4-2.5, which do not exist |

## Details

### Proposition 1 (caterpillars, Section 1.2)

Checked step by step.
- A subtree rooted at a vertex v of a caterpillar is a leaf or the lower part of the spine with its leaves: a caterpillar.
- Removing the pruned subtrees from a caterpillar removes children of some vertices; a non-leaf child can become a leaf or
  disappear, a leaf child stays a leaf or disappears, so each vertex keeps at most one non-leaf child. The trunk is a
  caterpillar.
- So Delta(H_cat) is in H_cat (x) H_cat. Counit fine. In a connected graded bialgebra the antipode is given by the
  recursion S(x) = -x - sum S(x')x'', which stays in a graded subbialgebra. So H_cat is a Hopf subalgebra.
- H_CK is the free commutative algebra on the trees and H_cat is generated by a subset of the generators, so
  characters of H_cat extend (arbitrary values on other trees): restriction is onto, and it is a group homomorphism
  because the convolution product uses only Delta, which restricts.

Count: a caterpillar of order n is determined by a spine v_1 (root), ..., v_m and leaf numbers k_m, ..., k_1 with k_1 >= 1
(bottom spine vertex) unless n = 1; the number with m spine vertices is C(n-2, m-1), and the sum over m is 2^{n-2}.
So 1 + sum_{n=2}^p 2^{n-2} = 2^{p-1}. This matches the words of length n-1 with A1 = C1. Correct.

Also correct (5.2): G_cat is not abelian, because H_cat is not cocommutative (the tree [tau,tau] gives tau^2 (x) tau but not
tau (x) tau^2).

### Section 1.3

1. Composition is concatenation of tableaux (explicit stays explicit), and the product in G_p only depends on the
   truncations (Butcher, Theorem 387A, opened). Correct.
2. Scaling A and b by theta multiplies b Phi(tau) by theta^{|tau|}. Correct (theta invertible).
3. The image of K^{s(s+1)/2} has Zariski closure of dimension at most s(s+1)/2; tableaux with fewer stages are padded
   with zero stages, so the union over s' <= s is in one image. Correct over any infinite field. `counts.py`
   recomputes A000081 and all numbers of the table: identical, including N_31 = 1 547 867 058 882 and 1759470, 46341.
5. Zhang's README (`ai-generated/research/erk-near-order-p-stage-closure/README.md`, read on GitHub 2026-12-09 through
   the raw file): for every p >= 1 and delta > 0 a real explicit p-stage tableau with
   max over 1 <= |tau| <= p of |tau! b Phi_tau - 1| < delta; unbounded coefficients are necessary; the limit is the
   order-p Taylor integrator. That is the statement used. The lower half (fewer than p stages: b A^{p-1} 1 = 0, a closed
   condition) is correct, for the Euclidean and the Zariski closure. So "border length exactly p" is correct.

### Proposition 2 (effective order)

Butcher 2016, Subsection 388 (opened): alpha has effective order p if beta alpha beta^{-1} is in E(1 + H_p) for some
beta in G1. Proof in the note: for y' = My only tall trees t_n contribute; Delta(t_n) = sum_k t_k (x) t_{n-k}, so alpha ->
R_alpha(z) = 1 + sum alpha(t_n) z^n is a homomorphism into the abelian group 1 + zK[[z]], constant on conjugacy classes;
hence b A^{n-1} 1 = 1/n! for n <= p and A^{p-1} != 0, so s >= p. Correct. The 5-stage method (388e) of Butcher with
effective order 5 is in the book (derivation "using simplifying assumptions", opened). So S_eff(5) = 5. Correct.

### Section 1.5 (Rota-Baxter)

- Weight-0 identity: d/dt of J(f)J(g) is f J(g) + J(f) g, and both sides vanish at 0. Correct.
- (a) With f = 1: t J(g) = J(J g) + J(t g), i.e. tJ - Jt = J^2. For a tableau (componentwise product, operator A)
  the failure with f = 1 is (CA - AC - A^2) g; with f = g = 1 it is c^2 - 2Ac = -2 mu_2 1, where
  mu_2 1 = Ac - c^2/2 (short_proofs.tex, line 192). Correct; the note's sentence calls -2(Ac - c^2/2) "the first
  stage error mu_2 1"; it is -2 times it.
- (b) Induction: if A(c^{n-2}) = c^{n-1}/(n-1), the identity with f = 1, g = c^{n-2} gives
  c^n/(n-1) = A(c^{n-1})/(n-1) + A(c^{n-1}), so A(c^{n-1}) = c^n/n. Then c^n = n! A^n 1, and A^s = 0 gives c = 0.
  Uses division by n <= s (characteristic 0 or > s). Correct.
- "an explicit stage matrix can never satisfy it exactly": the zero matrix does. What (b) shows is that c = 0, which
  contradicts b c = 1/2 (order 2). Repair: "no explicit method of order >= 2 has a Rota-Baxter stage matrix".
- C(xi): by the same induction, given A1 = c, C(xi) (A c^{k-1} = c^k/k for k <= xi) is equivalent to the identity with
  f = 1, g = c^j for 0 <= j <= xi - 2 (characteristic 0). The note's phrase is right in spirit; give this form.
- Connes-Kreimer (arXiv:hep-th/9808042, opened): Theorem 2 states that (H, L) is universal among pairs of a commutative
  Hopf algebra and a 1-cocycle, with Hopf algebra morphisms. K^s with A is not a Hopf algebra, so this theorem is not the
  one that gives the evaluation map Phi. The relevant fact is that rooted forests with B+ form the initial commutative
  algebra with one linear operator: any (R, L) receives exactly one algebra map with phi(B+(F)) = L(phi(F)), defined by
  recursion on the number of vertices (forests are monomials in trees, each tree is B+ of a forest). One-line proof;
  replace the citation or add this sentence.
- Three-regimes table. Implicit: ceil(p/2) from Gauss (order 2s) and the stability function (s >= p/2): standard.
  m(k) = k+1: collocation with k+1 distinct nodes satisfies C(k+1), so w(A,C)1 = q_w(c) for |w| <= k, E_k is the
  space of polynomials of degree <= k evaluated at c (dimension k+1, polynomials unique by Vandermonde), and any
  admissible tableau has dim E_k >= k+1. Correct. DIRK Theta(p^{3/2}) (FINDINGS 58: same leading constant) and SDIRK
  p(p+2)/8 to p^2/8 + 15p/8 (FINDINGS 57; the lower bound is for nonzero diagonal, which SDIRK has): correct. Euler chains
  1 + p(p-1)/2: `cgpt/asymptotic-stage-growth.md`, Section 1. S_lin(k+1) <= m(k) <= S_lin(2k): same file. Correct.
- "without the triangular constraint it is k+1": the example achieving k+1 has an invertible A. Say "without
  triangularity and nilpotency".

### Section 2 (signatures, realization)

- The two hand checks are right: b c^k = 1/(k+1); b C^{k2} A C^{k1} 1 has exact value
  int_0^1 t^{k2} t^{k1+1}/(k1+1) dt = 1/((k1+1)(k1+k2+2)), equal to the iterated integral. The general dictionary
  (coefficient of M_{k_n}...M_{k_1} y_0 is b C^{k_n} A ... A C^{k_1} 1 times h^{weight}) follows from expanding
  Y_i = y0 + h sum a_ij M(c_j h) Y_j. Correct.
- Benvenuti-Farina (preprint version, Rutgers copy, opened): Example 9 is a third-order H(z) whose minimal positive
  realization has order 4; the text then reports that "in reference [126]" (Nagy and Matolcsi, IEEE TCAS-I 50 (2003)
  782-784) a family H(z,m) of fourth order is given whose positive realizations have order at least m+1 for every m >= 4.
  The phrase "still an essentially open problem" is at the end of Section VI, before Section VII. So the quote is right,
  the construction is Nagy-Matolcsi's.

### Section 3

- Lemma `lem:two` (short_proofs.tex lines 1073-1171): nu_j(r_1) = xi^{j+2}/(j+2)!, nu_j(r_2) = xi^{j+1}/(j+1)!,
  nu_j(r_3) = xi^j/j!; the rescaled fourth row has nu_j = xi^{j-1}/(j-1)!, i.e. P -> P'(xi), and the paper says it would
  give a Jordan chain of length two for D. The tangent-vector reading is correct. It is the last step of a five-step
  proof, so "precisely the statement" should be "the mechanism of".
- Landsberg-Teitler (arXiv:0901.0487v3, opened): Proposition 10.1 says rank 1, 2 or d with normal forms x^d, x^d + y^d,
  x^{d-1}y; tangent points have rank d by Theorem 4.1 (Comas-Seiguer). Correct.
- Zhang's nodes: c_1 = 0 and c_i = eps^{2^{p-i}} (2 <= i <= p), A and b from Lagrange interpolation on the first i-1 nodes
  (README, Construction). As eps -> 0 all nodes tend to 0. So the question in 3.1 and open problem 7 is answered by the
  formula: the nodes coalesce, all into one point, which fits the "tangent/confluent" picture in a stronger form than
  "in pairs". (This is about this family; other families might behave differently.)

**Spreading out (3.3), precise hypotheses.** Fix (p, s) and write the conditions (caterpillar or all trees) as
f_i = gamma_i * (polynomial with integer coefficients) - 1, or with values 1/gamma_i; all denominators divide a power of
p! (gamma(tau) and the caterpillar values are products of integers <= p). Then:
1. If the f_i have no common zero over Q-bar, then 1 is in the ideal over Q (Nullstellensatz; membership of 1 does not
   depend on the field extension). Clearing denominators: N = sum g_i f_i with N a nonzero integer, g_i in Z[x] and the
   f_i over Z[1/p!]. For every prime l > p with l not dividing N there is no common zero over F-bar_l (so over no
   field of characteristic l). Primes l <= p: the conditions are not defined mod l in the form with 1/gamma; in the form
   gamma_i bPhi = 1 they read 0 = 1 for trees with l | gamma, so there is no solution either. So the set of primes with a
   solution is finite. Correct.
2. Converse: a solution over Q-bar lies in a number field K, in O_K[1/m] for some m; reducing modulo a prime of O_K above
   l gives a solution over a finite field F_{l^f} for every l not dividing m (and l > p). So all but finitely many l carry
   one. Correct, but note f can be > 1: the solution need not lie in F_l.
3. Hence (a) as worded needs the caveats in the table (item 38): the exceptional primes are unknown in advance, and a
   search restricted to F_l is not a test of existence over F-bar_l. The project's example of a 12-stage order-9 tableau
   over F_{139^2} (short_proofs.tex line 826) is of this kind. A Groebner basis over F_l decides existence over F-bar_l,
   which is what the argument needs. (This matches the msolve caveat in the project CLAUDE.md: report such results as
   "modulo a prime".)
4. (b) is correct given that 14 stages are impossible at order 10 over every field of characteristic 0 (claimed by the
   project: short_proofs.tex line 74 and README; the proof for fields other than R is in
   `realization/order10_short/PROOF.md`, which I did not check).

### Section 3.2 (depths) [N]

`depth_of_methods.py` rerun on the seven files: output identical to the table. Independent reader
`depth_check.py` (Decimal, no float conversion) gives the same stages/depth/width for tolerances 1e-60, 1e-30, 1e-12.
With tolerance 0 the files `s31_p16_first`, `s39_p18_first`, `s47-p20`, `s60-p23` have entries of size 1e-230 to 1e-400
that are printing noise of structural zeros; counted as nonzero they would give depths 28, 36, 43, 55. So the table
depends on the tolerance only through this noise; the stated values are the right ones. Log: `depth_check.log`.
The table column "largest level" is the width (largest number of stages on one level); rename it.

### Section 5.1 (parallel RK)

- van der Houwen-Sommeijer 1990 (CWI copy ir.cwi.nl/pub/1663, text layer, opened): the quotes "The next question is
  the least number of processors needed to implement an optimal explicit RK method" and "So far, we did not succeed in
  answering the question" are there. The question "whether it is always possible to find explicit RK methods of order p
  using not more than p effective stages" was "posed" in their ref. [12] = S. P. Norsett, H. H. Simonsen, *Aspects of
  parallel Runge-Kutta methods*, in: A. Bellen (ed.), Numerical Methods for ODEs, L'Aquila 1987, LNM, Springer 1989.
  The lower bound of p effective stages is their ref. [9] = Iserles-Norsett, DAMTP report 1988/NA12 (later IMA J. Numer.
  Anal. 10 (1990) 463-488, record confirmed). Butcher's 6-stage example is "mentioned" in [12]. So "Jackson and Norsett
  asked" (Section 5.1) and the list in Section 9 item 2 ("the origin of the depth question") should be corrected:
  Norsett and Simonsen. The same paper states that PIRK with an s-stage corrector of order p needs no more than p
  effective stages with s processors, and Gauss-Legendre correctors (order 2s) need only s processors. Hence
  (S(p) - 1)/(p - 1) <= W(p) <= ceil(p/2), and at most 1 + (p-1) ceil(p/2) stages at depth p. Both should be in the note;
  the upper bound bears on the quadratic conjecture.
- Processor bound and numbers: see table; `counts.py` output in this folder (run it with python3).
- Graded A: (Av)_i needs a_ij != 0 with level(j) < level(i), so A raises the lowest level by one; C keeps supports; b A
  lowers the highest level by one. Correct.

**Depth searches [N].** `rerun_depth_search.py` imports the residual function of `depth_search.py` and repeats the same
starts (same seed and random draws) for the logged number of starts, without the 50-second cutoff, and also prints for
each start the final max residual, max |coefficient| and the number of evaluations.

Seven stages (seed 1, logged counts 11, 12, 11, 13, 14): 0 solved in each profile, best residuals 6.05e-8, 3.65e-7
(log: 3.58e-7), 1.80e-7, 7.09e-7, 1.20e-6. Reproduced. Logs `s7_*.log`.

What the logs show in addition: 47 of the 61 starts stopped at the evaluation cap (4000) without converging (the others stopped on
LM's tolerances), with largest coefficients between 5 and 1600 in size. Continuing the two best starts of profile (1,2,1,1,1,1) and one of (1,1,2,1,1,1)
(`probe_long.py`, logs `probe_*.log`): the residual keeps decreasing slowly while the coefficients grow
(6.1e-8 -> 1.8e-8 with max |x| 33 -> 60; 1.4e-7 -> 5.7e-8 with 12 -> 18; 1.8e-7 -> 1.2e-7 with 18 -> 20), and then LM
stops on its step tolerance. This is what Zhang's theorem predicts: 6 stages at depth 6 already approach order 6 with
unbounded coefficients, so the infimum of the residual over 7-stage depth-6 tableaux is 0 whether or not a solution
exists. Small residuals (6e-8 to 1e-6) therefore carry no information, and the only evidence is that none of the 61
starts converged to a bounded solution, while 8 to 11 of 12 starts do in the best eight-stage profiles. The p = 5,
five-stage control (impossible) behaves the same way (best 9.0e-7, 0/20). I agree with "seems to need 8", but I would
add this caveat and not call the 7-stage case settled numerically.

Eight stages (seed 2, logged counts), rerun / log, solved starts: (1,2,2,1,1,1) 8/8; (1,2,1,2,1,1) 8/9;
(1,2,1,1,2,1) 11/9; (1,2,1,1,1,2) 0/0; (1,1,2,2,1,1) 8/8; (1,1,2,1,2,1) 7/7; (1,1,2,1,1,2) 0/0; (1,1,1,2,2,1) 6/6;
(1,1,1,2,1,2) 1/1; (1,1,1,1,2,2) 1/1; (1,3,1,1,1,1) 3/3; (1,1,3,1,1,1) 0/0; (1,1,1,3,1,1) 0/0; (1,1,1,1,3,1) 3/2;
(1,1,1,1,1,3) 0/0. The same ten profiles are solved, with residuals near 1e-16 (bounded solutions). Logs `s8_*.log`.
"Many with 8" and "10 of 15 profiles" are confirmed; the five unsolved eight-stage profiles are only weak evidence of
nonexistence for the same reason as the seven-stage runs.

Small cases with seed 0 (the reproduction line in the note): p = 4: 9/20 (note: 9); p = 5 with 5 stages: 0/20 (note: 0);
profile (1,1,1,2,1): 13/30 (note: 14); profile (1,2,1,1,1): 20/30 (note: 20). The note does not give the seeds for these
rows; small differences in counts are expected (see below).

Reproducibility: the per-profile counts are not bit-reproducible: with the same seed and the same starts, some counts
differ by one or two from the logs, presumably from rounding differences in the LM iterations on these ill-conditioned
problems. The qualitative picture is the same.

### Section 5.3 (RKN)

HNW I, Section II.14 (project copy, opened): "explicit Nystrom methods (14.8) of order 5 with s = 4 can now easily be
constructed", just before (14.28). Correct. tJ^2 - J^2 t = (tJ - Jt)J + J(tJ - Jt) = 2J^3. Correct.

### Wording, overall

- The note is careful with labels. The places where a claim is stronger than its evidence: item 20 (never satisfy),
  item 31 ("precisely"), item 38 (valid test), item 52 (small residuals), item 54 (characterization of unsolved
  profiles), and the attribution in item 43. Item 34 (open problem 7) is already answered by the cited source.
- No place presents a reformulation as a new theorem: Sections 1.2-1.5 and 2 label themselves "reformulation" and say
  which statements are elementary. The sentence "as a statement about the Jordan plane it may be new" (1.5) is marked [H].
- Section 0, row 1: "many [solutions] with 8" is right; "Minimal known methods are almost sequential" matches 3.2.

## Files

All in `realization/checks/connections_a/`:
- `CHECK.md` (this file)
- `counts.py`: tree counts, generic lengths, processor bounds
- `depth_check.py`, `depth_check.log`: independent depth computation
- `rerun_depth_search.py`, `run_s7.sh`, `run_s8.sh`, `s7_*.log`, `s8_*.log`: deterministic reruns of the depth searches
- `probe_long.py`, `probe_*.log`: continuation of the best seven-stage starts

Sources opened: Butcher 2016 (project copy); HNW I (project copy); Iserles-Norsett 1999 (project copy, record);
van der Houwen-Sommeijer 1990 (CWI copy); Benvenuti-Farina 2004 (preprint, Rutgers copy); Landsberg-Teitler
arXiv:0901.0487v3; Connes-Kreimer arXiv:hep-th/9808042; Brouder arXiv:hep-th/9904014; De Loera et al. arXiv:0801.3788;
Ketcheson-bin Waheed arXiv:1305.6165; Zhang's README (GitHub raw file); arXiv abstract pages of Iyudu and
Amendola-Friz-Sturmfels. Record level only (web search): Kiehl 1995, Iserles-Norsett 1990, Jackson-Norsett 1995,
Butcher 1969, Blanes-Casas 2005, Guo 2009. Not checked: Butcher 1972, Chartier-Hairer-Vilmart 2010, Lyons-Victoir 2004,
Rumelin 1982, Berstel-Reutenauer 2011, Sommeijer 1993, Norsett-Simonsen 1989 (not opened; known only from the
reference list of van der Houwen-Sommeijer).
