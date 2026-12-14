# Check A of three proposed simplifications of the order-14 / 24-stage exclusion proof

Date: 2026-12-14. One independent checker (AI agent); not peer reviewed. Check B of the same claims was not read.
Source of the claims: `cgpt/order14-24/simplifications/README.md` (ChatGPT, 14 December 2026), sections "IIβ with IIβ",
"Direct invertibility of the derivative pairing" and "Organization". Nothing in `cgpt/` was run, imported or edited;
its logs and data files were read as data. Verdicts are collected in `CHECK.md`.

Labels: [P] proved or re-derived by hand here; [X] own exact computation (sympy, rational arithmetic) or exact
re-addition of recorded data; [M] computation modulo a prime; [Q] quoted (location given); [H] heuristic.

Notation. README = `cgpt/order14-24/README.md`. B(f,g) = int_0^1 f(t) g(1-t) dt (README Section 1); J = integration
from 0; V_k = polynomials of degree at most k vanishing at 0; K = t - 27t^2 + 225t^3 - 825t^4 + 1485t^5 - 1287t^6
+ 429t^7 (README Section 1), kappa = B(K,1). In claim 1, tau is the reflected trace on the normalization S of the
moving II-beta curve, h the 6 x 6 determinant of round ten, c the physical scale, k, X the opening coordinates,
q = 6k^2 - 15k + 10, v(.) the order at a place; "count" = (number of geometric branches) x v(tau).

## 1. II-beta / II-beta: the new grouping of the zero count

**Claim.** deg tau <= 3 * 4883 + 108 = 14757 (round-ten principal divisor inequality), and the excluded zeros number
13829 + (419 + 48) + 64 + 397 = 14757, with 397 = 88 (round 7) + 309 (round 8) positive Newton contributions and
64 from the 32 origin branches.

**1.1 Upper bound** [X, Q]. `code/c1_divisor.py` recomputes the Newton part of sum b and sum p from the 78 raw branch
lines of `cgpt/order14-24/bb/round10/checks.log` (b = v(h) lower bound "value", p = 3 value - cert, times the number of
branches): 168 and 54, equal to the printed Newton totals. Adding the other printed rows gives column sums 0 for
X, E3, n6, D, u, T, c, delta and sum b = -4883, sum p = 108, so deg tau <= 108 + 3 * 4883 = 14757. The local values of
the non-Newton rows are [Q], checked twice in FINDINGS 240. The "identification of 4,883 ordinary poles" is not used by
this bound: inequality (1) of round ten and the summed divisor of h (sum v(h) = 0) give deg tau <= sum p - 3 sum b
directly; the pole identification only shows that the bound is attained [P]. So calling it an optional control is
correct, given that the lower count reaches 14757.

**1.2 The three groupings** [X]. `code/c1_newton.py` reads the 77 Newton lines that carry a trace order (the 78th, q 1
with 20 branches, records only a credit bound for v(h) and no trace order) and checks on every line that
count = m v(tau) and v(tau) = v(N) - 4 v(det H) (N = (det H)^4 tau), and, on the lines with positive count, that v(N)
is below the recorded precision. Results:

- 28 lines have positive count; their sum is **397**. No (chart, index) occurs twice.
- Every one of them has v(c) != 0 (scale zero or pole), so none is an admissible point.
- Matched one by one with the published tables: 21 lines are exactly the 21 non-origin rows of the round-eight table
  (base, ramification, orders of D, T, c, number of branches, v(tau)), total **309**; 7 lines are exactly the seven
  infinite-scale groups of round seven ((3,5), (4,5), (4,6), (3,6), the two 12-branch groups at k = 3/2, 5/3, and the
  indeterminate opening at k = 3/2, X = 2), total **88**. Nothing is left over on either side.
- By sign of v(c): positive Newton contributions at zero scale 224, at infinite scale 173.

Hence the three groupings are the same count:

| grouping | terms |
|---|---|
| round 10 README | 13829 + 555 (= 467 + 88, round 7) + 373 (= 309 + 64, round 8) |
| README status table | 13829 + 691 (zero scale: 467 + 224) + 237 (infinite scale: 88 + 149, where 149 = 85 + 64) |
| simplification | 13829 + (419 + 48) + 64 + 397 (= 88 + 309) |

All equal 14757 = 108 + 3 * 4883. Here 419 = 110*2 + 80*2 + 12*2 + 3*2 + 3*3 (round-seven scale-zero table) and
48 = 24 * 2 (the group with two leading moments zero), both [Q] from `bb/round7/README.md`, checked twice (FINDINGS 232,
and for the 12-branch part FINDINGS 246 Q12).

**1.3 Identification of each term with checked data** [Q]:

| term | source | checks |
|---|---|---|
| 13829 | round-7 simple layer (lifted, opposite test fails) | FINDINGS 232: `cgpt_o14_round7_a` (lifting argument), `cgpt_o14_round7_b` (own code, two primes) |
| 419 + 48 | round-7 scale-zero groups (232 branches) | FINDINGS 232: round7_b own recomputation of 419 and 467, round7_a orders [N]; FINDINGS 246 (Q12, 12-branch part exact); round-10 rows "zero-scale" 122, 80, 24, 6 (FINDINGS 240) |
| 64 | round-8 origin group, 32 branches, v(c) = -2, v(tau) = 2 | FINDINGS 237 (round8_a symbolic), FINDINGS 246 Q11 (exact) |
| 88 of 397 | round-7 infinite-scale groups, = round-10 Newton lines p35 4, p45 2, p46 1, p36 1, b 1, g 1, bX 2 | FINDINGS 232 (round7_a [N]), FINDINGS 246 Q10 (exact, all seven centres), FINDINGS 240 (round-10 checks) |
| 309 of 397 | round-8 groups other than the origin, = 21 round-10 Newton lines | FINDINGS 237 (round8_b exact, 21 of 22 groups = 309; round8_a [N] 17 rows), FINDINGS 240 (round10_b recomputed 64 of 78 Newton groups exactly) |
| 14757 upper | round-10 divisor | FINDINGS 240 (twice) |

**1.4 No zero counted twice** [P, X, M].
- Simple layer against everything else: c is a unit on the 13829 lifts; all other places have v(c) != 0.
- Scale zero (v(c) > 0) against scale pole (v(c) < 0): disjoint.
- Round-7 scale zero (467) against the zero-scale Newton places (224): the latter lie over k = 1, k = infinity and the
  roots of q only (`c1_newton.py`). The round-7 places lie over finite k with: the exact cubics 10k^3-7k^2+7k-1,
  6k^3-9k^2-3k+1, the n1 = n2 = 0 group (2k-1)(3k^2-3k-1), the 12-branch group over the sextic
  360k^6-918k^5+...+1; none vanishes at 1 and each has nonzero resultant with q [X] (`c1_disjoint.py`). For the 110- and
  80-branch groups the base polynomials of `bb/round7/boundary.json` are squarefree of degrees 110 and 80 and coprime
  to (k-1) q modulo 1000003; in the 12- and 24-branch algebras (k-1) q(k) is a unit [M]. Since a lifted point has
  residue a root of its base polynomial, no lift has k = 1 or q(k) = 0 [P]. Control: an algebra with k = 1 is reported
  as a nonunit.
- Origin (64) against the Newton places over k = 0: the origin branches have v(D) = 3 and X/k tending to a root of the
  degree-16 factor; the Newton lines with positive count over k = 0 have v(D) = 0 (zero 3), 6 (zero 7), or X -> 5/4
  (zeroX 4, 5, 12, 13). Different orders or limits give different places [P, from recorded orders].
- Round-7 groups against round-8 groups within the 397: different base fibres (k in {0, 1, 2, inf, roots of q} for
  round 8; the roots of 6k^2-7k-6, 22k^3-23k^2-11k-13, 18k^2-17k-17, 3k-5 and k = 3/2, 5/3 for round 7); within one base,
  different Newton-tree paths are different places [Q, round 8 "Local computation", checked in FINDINGS 237, 240].
- The 397 does not contain the origin: the origin group is not among the Newton lines of the log (it is the separate
  row "origin" of the round-10 sum).

**1.5 Generic nonvanishing** [P, Q]. tau is not identically zero on S: the 13829 simple zeros have a unit derivative
along the curve (round 7, FINDINGS 232), and every Newton line gives a finite v(tau); S is irreducible (FINDINGS 247).
h is not identically zero since its orders on the Newton lines are finite and were recomputed exactly (FINDINGS 240,
check B). So the principal-divisor argument applies.

**1.6 Remark.** The README's own check (`simplifications/check.py`, function newton_count) keys lines by their first two
tokens and sums positive counts; it does not identify the groups or check v(c) != 0. The identification above is new.
The one Newton line without a trace order (q 1) contributes nothing to the lower count; since the lower count reaches
the upper bound, tau has no further zeros anywhere, including there.

## 2. Direct invertibility of the derivative pairing

**Setting** [Q, README Section 9; checked twice, `o14_casesplit_a` items 9.5-9.7, `o14_casesplit_b` item 21, cited in
FINDINGS 231]. U, U' in V_6 are the two B-end planes (polynomial images of T_6(12) at each end, in their own local times);
U = <f, u> with node eigenvectors f (simple node z, D_z f in U) and u (double node y, D_y u = beta f - u in U), where
D_lam a = (t - lam) a' + lam a'(0) K'; likewise U'. Mutual moments: B(a,d) = B(ta,d) = B(Ja,d) = 0 for a in U, d in U'.
Annihilator identity: U = Ann_{V_6}(U' + JU') and U' = Ann_{V_6}(U + JU). L, L' are the node actions (L f = z f,
L u = y u), defined from the method, not as T H^{-1}. H(a,d) = B(a',d) - kappa a'(0) d'(0).

**Identities** [X] (`code/c2_pairing.py`, generic symbolic a, d, g in V_6): B(t^i,t^j) = i!j!/(i+j+1)!; K'(0) = K(1) = 1,
B(K,t^j) = 0 (j = 1..6), kappa = 1/56; B symmetric; B(a',d) = B(a,d'); B(Ja,d) = B(a,Jd); B(a,td) = B(a,d) - B(ta,d);
B(K',g) = kappa g'(0); B(D_lam a, d) = B(ta',d) - lam H(a,d); B(a, D_mu d) = B(a,td') - mu H(a,d);
B(ta',d) + B(a,td') = B(a',d) - B(a,d); the two displayed identities of the simplification,
B(ta',g) = B(a',g) - B(a,tg') - B(a,g) and B(ta',Jg) = B(a,(1-t)g - Jg); and B(a,(1-t)g - Jg) = B(ta,g) - B(Ja,g),
which is how the mutual moments kill it; B(a',Jg) = B(a,g) when a(0) = 0. The polynomial lemma (a in V_6, a'(0) = 0,
t a' = alpha a + beta a' implies beta = 0 and a monomial) checked for each lowest degree 2..6.

**The argument, step by step** [P].
1. From the node identities and B(D_lam a, d) = 0: B(ta',d) = H(La,d), B(a,td') = H(a,L'd) on node bases, hence for all
   a, d by linearity. With B(a,d) = 0 the integration-by-parts identity gives the bilinear four-entry identity
   H(a,d) - H(La,d) - H(a,L'd) = -kappa a'(0) d'(0). Correct; it needs neither distinct nodes nor 1 - lam - mu != 0.
2. If H is singular (a 2 x 2 matrix), there are nonzero a in U with H(a,.) = 0 on U' and d in U' with H(.,d) = 0 on U.
   Then the left side vanishes, so a'(0) d'(0) = 0 (kappa != 0). Correct.
3. "By reflection suppose a'(0) = 0": legitimate. The assumption is not that a'(0) = 0 a priori; step 2 gives a'(0) = 0
   or d'(0) = 0, and every input is symmetric in the two ends: H(a,d) = B(a,d') - kappa a'(0)d'(0) is the same form
   with the roles exchanged, the mutual moments are symmetric (B symmetric, B(a,td) = B(a,d) - B(ta,d),
   B(Ja,d) = B(a,Jd)), README Section 9 states the annihilator identity in both directions, the opposite node identity
   was checked above, and the consecutive-monomial argument applies at either end. If d'(0) = 0, run the argument with
   d as the null vector of the transposed form.
4. a' is in V_6 (degree <= 5, a'(0) = 0); B(a',g) = H(a,g) + kappa a'(0)g'(0) = 0 and B(a',Jg) = B(a,g) = 0 for g in U',
   so a' is in U by the annihilator identity. Correct.
5. B(a,tg') = H(a,L'g) = 0 for g in U' (a is a left null vector, L'g in U'); with B(a',g) = B(a,g) = 0 this gives
   B(ta',g) = 0; and B(ta',Jg) = B(ta,g) - B(Ja,g) = 0. t a' is in V_6, so t a' is in U. Correct.
6. a and a' are independent (a != 0 vanishes at 0, so a' != 0 has lower degree), so U = <a, a'> and
   t a' = alpha a + beta a'. With m = ord_0 a >= 2, the coefficient of t^(m-1) gives beta = 0, then a is a monomial
   t^m with 2 <= m <= 6, and U = <t^(m-1), t^m>. This contradicts the consecutive-monomial argument of Section 9.
   Correct.

**What it replaces.** README Section 9, paragraph "The two projective stage-nine rows determine all four bridge nodes
and both planes": invertibility of H was deduced there from the Cauchy form H_ij = -kappa a_i'(0) d_j'(0) /
(1 - lam_i - mu_j) in node bases, with determinant proportional to (lam_1 - lam_2)(mu_1 - mu_2), which needs all four
endpoint derivatives nonzero (the preceding paragraph), distinct nodes at each end, and 1 - lam - mu != 0 (spectral
disjointness, Section 5). The direct proof needs none of these three for invertibility; it still uses the annihilator
identity, the mutual moments, the node structure and the consecutive-monomial argument, i.e. the same chain as the
endpoint-derivative proof, applied to a null vector instead of a node eigenvector with a'(0) = 0. The replaced argument
had been checked twice (`o14_casesplit_a` 9.6-9.7, `o14_casesplit_b` item 21, cited as "README Sections 1-9 (checked
twice)" in FINDINGS 231; the algebra again in FINDINGS 236, both checks, with the stage-column steps quoted there).
So the gain is a shorter text, not the removal of an unchecked step.

**What it does not replace.** The lemma "all four endpoint derivatives are nonzero" is still needed wherever it is used
on its own: the two-end formulas z = F/H, w = (E - F)/H divide by H and use h = kappa f'(0) g'(0) != 0 (README Section 9),
and the project's earlier B-B systems normalized f_1 = 1 citing it (`realization/one_more/order14_24_branches/NOTES.md`,
branch 4; not used for any current claim). Spectral disjointness is used elsewhere as a guard. The README's sentence
"Retain any separate nonzero derivative and spectral disjointness requirements in subsequent guards" covers this. I did
not trace every guard of rounds 5-10 to decide whether the endpoint-derivative lemma can be dropped altogether.

**Remark (a further shortening, optional)** [P, X]. The consecutive-monomial contradiction also follows from the
four-column independence that proves the annihilator identity: README Section 9 shows that U', JU' are independent
modulo K (stage entries at the uncoupled input and simple stages, K'(0) = 1, injective polynomial identification), and
by reflection the same holds for U, JU. If U = <t^(m-1), t^m>, then J t^(m-1) = t^m / m lies in U, so the four
polynomials of U and JU have rank 3, with K adjoined rank 4 (`c2_pairing.py`, m = 2..6), contradicting independence
modulo K. So the stage-column argument with Cx = v, Cv = (m+1)Av is not needed either, given the four-column lemma.

## 3. Organization claims

**3(a) Branch 1 directly from the exact membership certificate, omitting the degree-5418 projection.**
The exclusion of the remaining branch-1 component needs: the Section 8 equations W = P21 = 0, D = E = D_Y(X) = Delta = 0
at admissible points (after excluding the quartic component F(c) = 0 and the 43 finite-shape orbits, which give
lc_Y(D) != 0); m = cY(Y - c) lc_Y(D) != 0; R1 = Res_X(D_Y(X), Delta) in <D_Y(X), Delta> (explicit cofactors, check B
of FINDINGS 208); e^2 m^6 in I' = <W, D, E, R1>; and the seven e-orbit exclusions (FINDINGS 208, third check 245).
Then every admissible point has e(b) = 0 and is excluded [P]. The projection H(b) = Res_c(P21, R) of degree 5418
(README Section 8, "The finite system at one endpoint": finiteness, the 2810 degrees at b = 9..12, the degree-2608
residual, the 26,080 candidate pairs, the modular layers) plays no role in this chain, so in that sense it can be
omitted [P].

Caveat: the certificate is not an explicit cofactor identity over Q. "e^2 m^6 in I'" was proved as e^2 m^6 in <Gr>
(check A of FINDINGS 208, exact) together with <Gr> contained in I', and the latter has two proofs:
(i) Singular's std over Q (29.4 h) with a Hilbert-function argument (FINDINGS 208; the std run itself was not
recomputed, only checked modulo fresh primes), or (ii) dim Q[x]/I' <= 510 by the properness argument of FINDINGS 245,
checked a second time in FINDINGS 249. Route (ii) uses u_b = det Syl_c(W, r; 21, 228), r = Res_Y(D, R1), which is the
same polynomial as README's H(b) = Res_c(P21, R) (`realization/checks/o14_qi_E/NOTES.md`, lines 32-35 and 135), with
degree bound 5418 and its leading coefficient nonzero modulo p = 1073741789, plus u_c of degree 7,396. So if the write-up
cites the Singular-free proof of the certificate, the degree-5418 resultant returns as an ingredient (only its weight
degree bound and its leading coefficient modulo p are used, not its factorization). The certificate is self-sufficient
for the exclusion only together with one of (i), (ii).

**3(b) Independent central columns imply w(1-w) != 0.** [P, X] Proof. In A2 the four columns (3) of README Section 6,
(t-w)f, t(t-w)f, (t-w)Jf, J^2 f, and the end column K lie in T_7(13), of dimension four, on which the polynomial map is
injective (README Sections 1, 6, checked twice). If the four are independent, they span U_7(13), which contains K. At
w = 0 the four are tf, t^2 f, tJf, J^2 f, all with zero coefficient of t (f in V_5), while K has coefficient 1: a
contradiction. So independence at the left end gives w != 0; the same argument at the right end, with node 1 - w in the
reflected time, gives w != 1. `code/c3_endpoint.py` checks the linear coefficients symbolically and, as a control, that
for a random f at w = 0 the four columns are independent (rank 4) but K is not in their span (rank 5), so the
contradiction comes from dim T_7(13) = 4, not from a dependence. README Section 6 (end of "Excluding the ten orbits")
already states "In particular w != 0, 1"; every A2 pair that survives the dependent-case exclusion of Section 6 has
independent columns at both ends, and all three A2 combinations of round 4 (common quartic / common quartic, common
quartic / regular, regular / regular) lie in this case (FINDINGS 234).
Consequence: in `cgpt/order14-24/quartic-certificate.md` the section "The endpoint fibres of the actual ideal" is
needed only for the stronger statement that the eleven generators have no common zero at all; the exclusion of
admissible pairs uses only the fibres with w != 0, 1 (residual curve, degree-910 norm, gcd A^10 B^2 and its charges),
and that part does not use the endpoint fibres [P]. The claim is correct. It does not extend to the other two A2
combinations: there the endpoint orders (gcds w^240 and w^833 (w-1)^833, from exact Puiseux orders) are what bound the
common roots away from 0, 1 (FINDINGS 215, checked twice), and must be kept.

**3(c) Corrected order of the gamma reduction; shorter dimension-four case** (`o14_qi_A_a/CHECK.md`, FINDINGS 241).
The corrected order (o14_qi_A_a Section 2, the repair first made in `order14_lower_closed/CHECK.md` item 14):
- Phase 1, at each end separately, using only that end's data (short-proof lemmas, O16E Section 3, K in U_7(s)):
  d_4 = 4 gives Piv F_7 = 2..10, so z = 10 (N1 Lemma 1, re-derived); d_4 = 3 alpha or beta gives z = 10 (O16E);
  d_4 = 3 gamma: faithfulness gives dim U_6(9) = 5, so q_9 = 0 would be "special", which is impossible; off the cubic
  18k^3 - 39k^2 + 25k - 3, either z = 10 or z = 11 with family P4. Hence z, z' <= 11 at both ends.
- Phase 2: only now use the other end (dim U_6(s) = 14 - s for s <= 13, U_5(12) = 0) and the type A / B analysis:
  z = 10 type A impossible, type B one node impossible, else Gb.
The original N5 order used dim U_6(10) = 4 (z' <= 14 at the other end) before z <= 11 had been shown at every end.
The shorter dimension-four case (o14_qi_A_a NOTES 2.4-2.5): d_4 = 4 is excluded with own-end data only, without
N1 Lemma 4 and N2 Proposition 2 (type A: A2 has rank 4 for all w, A1 forces {c_12, c_13} = {0, 1} and then a node-1 row
with an f''(1) term, excluded by E Section 6, which is re-derived for any such row; type B: two nodes give
(s,p) in {(2,1), (1,0)}, both excluded; one node reduces to type A).
Does o14_qi_A_b agree? It checked only item Q3 (test B, N3 Lemmas 1-2), did not read o14_qi_A_a, and did not examine the
step order of Q1 or the d_4 = 4 case. Where it touches the order it is consistent: it quotes Q1 only for z <= 12 at the
left end, uses only the right end's z' = 10, and notes that the circularity ("README Section 1's pivot sets use the
exclusions of gamma and d_4 = 4") does not arise (o14_qi_A_b NOTES Section 7). So it neither confirms nor contradicts
the corrected order; the order has been confirmed by two agents (order14_lower_closed item 14 and o14_qi_A_a). The
shorter d_4 = 4 route has been written and checked only by o14_qi_A_a; the statement "d_4 = 4 is impossible" is checked
twice, but by different routes (order14_lower_closed item 19 by the original route). If the write-up uses the shorter
route, it needs a second check.

## 4. Reproduction

From this folder: `sh code/run_all.sh` (Python 3, sympy 1.14; laptop, about 8 s). Outputs in `logs/`. Inputs read as
data: `cgpt/order14-24/bb/round10/checks.log`, `cgpt/order14-24/bb/round7/boundary.json`. No workstation jobs.

## 5. Open

- Whether the endpoint-derivative lemma of Section 9 can be dropped entirely (tracing every guard of rounds 5-10).
- A second check of the shorter d_4 = 4 route (o14_qi_A_a NOTES 2.4-2.5).
