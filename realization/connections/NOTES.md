# Connections to other fields, and open problems where the techniques may apply

Date: 2026-12-09. Written by a research agent for the supervisor.

**Revised after two checks (2026-12-09).** Two independent checks found one numerical claim false and several
attributions and wordings wrong: `../checks/connections_a/CHECK.md` (line by line) and
`../checks/connections_b/CHECK.md` (from the statements). The main correction: explicit methods with 7 stages, depth 6
and classical order 6 exist (found by checker b), so my earlier claim that depth 6 needs 8 stages at order 6 is
withdrawn. Section 10 lists all changes. Where a statement below rests on a check rather than on my own work, it says so.

This note continues `CONNECTIONS.md` in this folder (2026-12-07, checked in `../checks/CHECK_CONNECTIONS.md`), which
already treats tensor rank and online multiplication, continuous explicit methods, the Jordan plane, weak stage order,
and noncommutative realization / branching programs. Those topics are only summarized here; the new material is
Sections 1, 2.2-2.3, 3, 5 and the open problems.

**Current status (2026-12-12)** (later results; the text below is the survey of 2026-12-09): (a) Effective order (Sections 5.2 and 6, problem 1): `../effective_order/`. S_eff(6) = 6, with existence proved by interval arithmetic (FINDINGS 171, 194); S_eff(7) <= 8 numerically, and 7 stages at p = 7 are neither found nor excluded (FINDINGS 171, 185, 200); for linear problems S_eff^lin(7) = 7, S_eff^lin(8) <= 9 (FINDINGS 194) and S_eff^lin(9) <= 11 numerically (FINDINGS 175); D(1..n) subgroups: FINDINGS 172. (b) Parallel methods (problem 2): the papers were read (`../parallel/LITERATURE.md`, checked in `../checks/literature_a/CHECK.md`). P(7) = 2 exactly and P(8) = 2 numerically (FINDINGS 169, 204); P(9) <= 3 with an exact tableau (FINDINGS 201); P(p) <= ceil(p/4) for every odd p, so P(11) <= 3 (FINDINGS 204); order p at depth p + O(p^(1/2)) on O(p^(1/2)) processors (FINDINGS 214); `../parallel/`. (c) RKN (problem 3): `../rkn/`; lower bounds S_RKN(p) >= floor((3p-11)/2) for 11 <= p <= 100 (FINDINGS 180, 196); 9 stages at order 9 and 10 at order 10 numerically (FINDINGS 199). (d) Section 11's remark on fields of characteristic 0: `../order10_short/PROOF.md` was checked independently (`../checks/order10_short/CHECK_ORDER10_SHORT.md`; FINDINGS 41). (e) Papers 1-5 of Section 9 were obtained and read on 2026-12-09 (`../parallel/LITERATURE.md`, `../effective_order/LITERATURE.md`, `../rkn/LITERATURE.md`).

**Labels.** [Q] quoted, with a source I opened or whose bibliographic record I checked (Section 8 says which);
[P] proved here (short arguments, given in full); [N] numerical check; [H] heuristic, analogy or interpretation.
"Reformulation" means the same statement in another language; "new" means a statement that I did not find in the
literature and that does not follow by a change of words.

**Notation** (as in `writeup/proof/short_proofs.tex`). An explicit tableau has a strictly lower triangular s x s
matrix A, weights b, c = A1, C = diag(c). A *word* is a product of the letters A and C. J is integration from 0
(J f(t) = int_0^t f), and t acts by multiplication on polynomials. E_k is the span of the columns w1 with |w| <= k,
F_k its subspace of columns whose polynomial w(J,t)1 is zero (stage errors), d_k = dim F_k. The *caterpillar
conditions* of order p, b w 1 = int_0^1 w(J,t)1 for |w| <= p-1, are the order conditions for y' = M(t)y. S(p) is
the least number of stages of an explicit method of classical order p; S_lin(p) the same for the caterpillar
conditions only. Known: S(p) and S_lin(p) are Theta(p^{3/2}) (FINDINGS items 50-55; M. Moenius, Zenodo
doi:10.5281/zenodo.24887326, as cited in FINDINGS item 54; I did not open it).

---

## 0. Summary, ranked by promise

| # | Connection or problem | Kind | Promise | What it gives |
|---|---|---|---|---|
| 1 | Effective order = least length in the conjugacy class of the exact flow (Sections 1.4, 5.2) | open problem, Butcher-group language | high | Least stage count for effective order p lies between p and S(p) [P]; equals 5 at p = 5 [Q]. Whether it grows like p or like p^{3/2} is open |
| 2 | Parallel RK: least number of processors for order p in p sequential steps (Section 5.1) | open problem stated in 1990 | medium-high | (S(p)-1)/(p-1) <= P(p) <= ceil(p/2) [P; Q], and P(p) <= ceil((p+2)/4) for even p by extrapolation of the explicit midpoint rule (supervisor's correction, see Section 11), so P(p) is between about 0.236 p^{1/2} and about p/4. P(5) = 2 [Q]; P(6) = 2 numerically (a 7-stage method of classical order 6 and depth 6, found by checker b). Whether P(p) grows like p^{1/2} or like p is open |
| 3 | Explicit Runge-Kutta-Nystrom methods (Section 5.3) | open problem | medium-high | Same word/cut framework with A -> J^2; I found no published lower bound beyond trivial ones |
| 4 | Rank vs. border rank; tangent points of the moment curve (Section 3.1) | exact dictionary + interpretation | medium (explanatory) | RK length of the exact flow is Theta(p^{3/2}) while its "border" length is p: an unbounded gap like Waring rank d vs. border rank 2 of x^{d-1}y. The impossible fourth row in Lemma `lem:two` is a tangent vector of the moment curve |
| 5 | Butcher group / Connes-Kreimer: caterpillar Hopf subalgebra, length function, Rota-Baxter operators (Section 1) | reformulation | medium (explanatory) | Linear problems = a quotient of the Butcher group [P]; the Jordan relation tJ - Jt = J^2 is the weight-0 Rota-Baxter identity with one argument 1 [P]; three regimes: full A ~ p/2, triangular A ~ p^{3/2}, SDIRK ~ p^2/8 |
| 6 | Constrained partial realization (Section 2) | reformulation; analog in control theory known | medium | With A strictly lower triangular and C = diag(A1), S_lin(p) = Theta(p^{3/2}) stages are needed, against p without the diagonal constraint; for m(k), k+1 without triangularity and nilpotency against Theta(k^{3/2}) with them. Compare positive realizations, where the minimality problem is open [Q] |
| 7 | Certificates and arithmetic (Section 3.3) | standard theory applied | low-medium | Exact-arithmetic exclusions are degree-bounded Nullstellensatz certificates; only finitely many primes can carry tableaux that do not exist in characteristic 0 [P] |
| 8 | Quadrature and orthogonal polynomials (Section 4) | already used inside the proofs | low as a new direction | Dictionary only |
| 9 | IMEX/additive, Crouch-Grossman/commutator-free, splitting, stochastic RK (Section 5.4) | possible applications | low-medium | First steps listed; little checked |

I found no known question in the Hopf-algebra or realization-theory literature that our results answer. What our work
contributes there is quantitative information about one special element (the exact flow) with respect to one natural
length function; Sections 1 and 2 say which statements are reformulations.

---

## 1. Butcher group, Connes-Kreimer Hopf algebra, B-series

### 1.1 Dictionary [Q]

- H_CK: the polynomial algebra on rooted trees with the coproduct given by admissible cuts (Connes-Kreimer 1998).
  Its characters (algebra maps H_CK -> K) form the Butcher group G; composition of B-series methods is the
  convolution product (Butcher 1972; Brouder 2000; Chartier-Hairer-Vilmart 2010).
- An RK method gives the character alpha(tau) = b Phi(tau) (elementary weight). The exact flow is
  e(tau) = 1/gamma(tau). Order p means alpha = e on all trees with |tau| <= p, i.e. equality in the quotient
  G_p = G1/(1 + H_p) of Butcher's book (Butcher 2016, Subsection 387; I read it in `literature/`).
- Butcher 2016, Theorem 317A: for any finite set of trees and any prescribed values there is an RK method with these
  elementary weights. The proof combines tableaux by direct sums, scaling and appending one stage, so it stays within
  explicit methods (my reading of the proof, confirmed by both checks). Brouder 2000 writes that Butcher showed RK
  methods to be "dense" in the group of tree homomorphisms [Q].

### 1.2 Linear problems are a quotient group [P]

Let H_cat be the subalgebra of H_CK generated by the *caterpillars* (trees in which every vertex has at most one
child that is not a leaf).

**Proposition 1.** H_cat is a Hopf subalgebra of H_CK. Hence restriction of characters, G -> G_cat, is a
surjective group homomorphism onto the character group G_cat of H_cat.

*Proof.* An admissible cut of a caterpillar removes subtrees rooted at some vertices. A subtree of a caterpillar
rooted at any vertex is a caterpillar (a leaf, or the part of the spine below that vertex with its leaves). The
remaining trunk is a caterpillar, because removing descendants can only turn non-leaf children into leaves or delete
them. So Delta(H_cat) is contained in H_cat (x) H_cat; the antipode of a connected graded bialgebra preserves such a
subbialgebra. H_CK is a polynomial algebra on all trees and H_cat the polynomial algebra on a subset of the
generators, so every character of H_cat extends to H_CK (assign arbitrary values to the other trees). QED

The order conditions for y' = M(t)y are exactly the conditions on caterpillars (FINDINGS item 14;
`short_proofs.tex`, Section 1). The explicit lower bounds in `README.md` and `stage_bounds.md` use only these
conditions, so they are statements about G_cat. In degree n there are 2^{n-2} caterpillars (n >= 2): words in A, C of
length n-1 with the last letter identified, because A1 = C1. So G_cat truncated at order p has dimension 2^{p-1}.
G_cat is not commutative (H_cat is not cocommutative), as checker a notes.

### 1.3 Stage count as a length function on the truncated Butcher group

For alpha in G_p let **l_p(alpha)** be the least number of stages of an explicit tableau whose character agrees with
alpha on all trees of order <= p. By Theorem 317A it is finite. Then [P]:

1. *Subadditive under composition:* l_p(alpha beta) <= l_p(alpha) + l_p(beta) (concatenate the tableaux).
2. *Scaling:* l_p(e^theta) = l_p(e) for theta != 0, where e^theta(tau) = theta^{|tau|}/gamma(tau) (scale A and b).
3. *Generic elements are long.* An explicit s-stage tableau has s(s+1)/2 coefficients, and tableaux with fewer stages
   embed by adding zero stages. If s(s+1)/2 < N_p, the number of trees of order 1..p, the image of the coefficient map
   has dimension < dim G_p, so alpha outside a proper Zariski closed set has l_p(alpha) > s. The same with N_p
   replaced by 2^{p-1} in G_cat.
4. *The exact flow is short:* l_p(e) = S(p) = Theta(p^{3/2}) (FINDINGS 50-55).

| p | 10 | 12 | 15 | 20 | 31 |
|---|---|---|---|---|---|
| N_p (trees of order <= p) | 1205 | 7813 | 141083 | 2.0e7 | 1.5e12 |
| generic l_p >= | 49 | 125 | 531 | 6364 | 1759470 |
| generic length in G_cat >= | 32 | 64 | 181 | 1024 | 46341 |
| l_p(e) = S(p) (bounds) | 15 | 19 | 27-28 | 42-47 | 75-107 |

(Counts of trees: OEIS A000081, computed; they agree with the 1205 and 7813 conditions quoted in the project, and
both checks recomputed the table.)

So the exact flow is a very special element: its length is polynomial while a generic element needs exponentially
many stages. This is the same phenomenon as an explicit tensor of small rank in a space where generic rank is large.

5. *Border length.* Zhang's repository (`ai-generated/research/erk-near-order-p-stage-closure/README.md`, opened on
   GitHub 2026-12-09) shows: for every p and delta > 0 there is a real explicit p-stage tableau whose residuals on
   **all** trees of order <= p are below delta, with unbounded coefficients [Q]. So e lies in the closure of the image
   of p-stage tableaux. With fewer than p stages b A^{p-1} 1 = 0 identically, so the closure misses e [P]. Hence the
   "border length" of e_p is exactly p, while its length is Theta(p^{3/2}). The ratio is unbounded (Section 3.1). In
   Zhang's construction c_1 = 0 and c_i = eps^{2^{p-i}}, so all nodes tend to 0 as eps -> 0 [Q, README, pointed out by
   both checks].

**Is any of this new for Hopf algebraists?** Items 1-3 and 5 are elementary. Item 4 (with the exact values in
`stage_bounds.md`) is a nontrivial quantitative statement about the exact flow in the Butcher group, but it is our RK
result restated; I found no Hopf-algebra paper that asks for this length. The p^{3/2} growth and the fact that the
lower bounds need only the quotient G_cat seem worth stating in that language in a paper.

### 1.4 Effective order is a minimum over a conjugacy class

Butcher 2016, Subsection 388 [Q]: a method with character alpha has *effective order p* if beta alpha beta^{-1} = e
in G_p for some beta in G. So the least number of stages for effective order p is

  S_eff(p) = min { l_p(alpha) : alpha conjugate to e in G_p }.

**Proposition 2 [P].** p <= S_eff(p) <= S(p) for every p.

*Proof.* The upper bound takes beta = 1. For the lower bound, restrict to constant linear problems y' = My: only
the tall trees (chains) have nonzero elementary differentials, and a B-series becomes the power series
R_alpha(z) = 1 + sum_n alpha(t_n) z^n in z = hM. Composition of two methods multiplies these series. So
alpha -> R_alpha is a homomorphism into the commutative group 1 + zK[[z]], and R is constant on conjugacy classes.
Effective order p therefore needs R_alpha = exp(z) mod z^{p+1}, i.e. b A^{n-1} 1 = 1/n! for n <= p, and
b A^{p-1} 1 != 0 needs A^{p-1} != 0, hence at least p stages. QED

Butcher derives an explicit method with s = 5 and effective order 5 [Q, Butcher 2016, Subsection 388, "Deriving an
effective order five method using simplifying assumptions", tableau (388e)], so S_eff(5) = 5 < S(5) = 6. **Open:**
does S_eff(p) grow like p, like p^{3/2}, or in between? See open problem 1.

### 1.5 Operated algebras and the Rota-Baxter identity

- The stage weights of an s-stage method are obtained by evaluating trees in the commutative algebra K^s with
  componentwise product and the linear operator A: Phi([tau_1,...,tau_m]) = A(Phi(tau_1) ... Phi(tau_m)).
  This uses the following elementary fact [P]: rooted forests with the grafting operator B+ form the initial
  commutative algebra with one linear operator, i.e. for every commutative algebra R with a linear map L there is
  exactly one algebra map phi from forests to R with phi(B+(F)) = L(phi(F)), defined by recursion on the number of
  vertices (forests are monomials in trees, and each tree is B+ of a forest). (Connes and Kreimer 1998, Theorem 2,
  prove the stronger universal property among commutative *Hopf* algebras with a 1-cocycle; it is not the one needed
  here, since K^s with A is not a Hopf algebra.) The exact weights come from the same evaluation in K[t] with the
  operator J, followed by int_0^1.
- (K[t], J) is a Rota-Baxter algebra of weight 0: J(f)J(g) = J(f J(g) + J(f) g) (integration by parts; Guo 2009) [Q];
  both sides vanish at 0 and have the same derivative.

**Proposition 3 [P].** (a) With f = 1 the Rota-Baxter identity reads t J(g) = J(J(g)) + J(t g), i.e.
tJ - Jt = J^2: this is exactly the Jordan-plane relation of `CONNECTIONS.md`, Section 3. For a tableau, its failure is
the matrix R = CA - AC - A^2, which generates all stage errors F_k (`CONNECTIONS.md`, Section 3). With f = g = 1 the
identity reads c^2 = 2Ac; its failure is c^2 - 2Ac = -2 mu_2 1, that is, -2 times the first stage error
mu_2 1 = Ac - c^2/2 of `short_proofs.tex`.
(b) Let K have characteristic 0 or characteristic > s. If A is a weight-0 Rota-Baxter operator on K^s (componentwise
product) and A is nilpotent, then c = A1 = 0.
(c) Given A1 = c and characteristic 0, Butcher's condition C(xi) (A c^{k-1} = c^k/k for k <= xi) holds if and only
if the identity holds with f = 1 and g = c^j for 0 <= j <= xi-2.

*Proof.* (b) Induction on n with f = 1, g = c^{n-2} gives A(c^{n-1}) = c^n/n (this divides by n <= s), so
c^n = n! A^n 1. For n = s the right side is 0, so c^s = 0 componentwise and c = 0.
(c) If A c^j = c^{j+1}/(j+1), the identity with f = 1, g = c^j reads c^{j+2}/(j+1) = A(c^{j+1}/(j+1) + c^{j+1}),
i.e. A c^{j+1} = c^{j+2}/(j+2). Start from A1 = c and induct on j. QED

Consequences and interpretation. By (b), no explicit method of order >= 2 has a stage matrix that satisfies the
Rota-Baxter identity (order 2 needs b c = 1/2, so c != 0; the zero matrix does satisfy it). Butcher's C(xi) and D(xi)
are normal subgroups of G1 [Q, Butcher 2016, Theorems 387E and 387G], and (c) gives C(xi) in Rota-Baxter form.
**Interpretation [H]:** the linear (caterpillar) conditions involve the Rota-Baxter identity only through its
specialization f = 1 (the matrix R generates their stage errors), while the conditions for nonlinear problems involve
it with general arguments; the order conditions ask that the failure be invisible to the weights up to order p.

**Three regimes [P from the cited results].** Write m(k) for the least dim E_k among tableaux whose columns w1,
|w| <= k, have well-defined polynomials ("admissible at k", `cgpt/asymptotic-stage-growth.md`, with
S_lin(k+1) <= m(k) <= S_lin(2k) for explicit tableaux).

| constraint on A (C = diag(A1)) | least stages for linear order p | m(k) |
|---|---|---|
| none (implicit) | ceil(p/2) (Gauss) [Q, standard] | k+1 [P: collocation with k+1 distinct nodes realizes every word of length <= k exactly, and E_k maps onto the k+1 polynomials] |
| strictly lower triangular (explicit), or lower triangular (DIRK) | Theta(p^{3/2}) (FINDINGS 50-53, 58) | Theta(k^{3/2}) (FINDINGS 52, `realization/quadratic/lower/NOTES.md`) |
| lower triangular with constant nonzero diagonal (SDIRK) | between p(p+2)/8 and p^2/8 + 15p/8 (FINDINGS 57) | |
| explicit Euler chains with constant steps | 1 + p(p-1)/2 (`cgpt/asymptotic-stage-growth.md`) | |

In algebraic language: the least dimension of a representation (A, C) of the free algebra on two letters, with C
diagonalizable, A nilpotent, both triangular in one basis, and A1 = C1, whose cyclic module maps onto the polynomial
(Jordan-plane) module in filtration degree <= k, is Theta(k^{3/2}); if A may be any matrix (neither triangular nor
nilpotent; the collocation example has invertible A) it is k+1. This is a reformulation of project results, but as a
statement about the Jordan plane it may be new [H: I found no such statement; Iyudu 2014 classifies representation
spaces, not approximate modules].

---

## 2. Realization theory, iterated integrals and signatures

### 2.1 Dictionary [P]

Write M(t) = sum_k M_k t^k and give the letter x_k (for M_k) the weight k+1. The exact solution of y' = M(t)y over
one step [0,h] is sum over words x_{k_n}...x_{k_1} of h^{weight} I(k_1,...,k_n) M_{k_n}...M_{k_1} y_0, with the
iterated integral I = int_{0<t_1<...<t_n<1} t_1^{k_1}...t_n^{k_n} dt (Chen series; for Lie groups see Iserles-Norsett
1999 [Q, record checked]). Since dX^k = t^k dt for X^k(t) = t^{k+1}/(k+1), **I is the signature of the moment path
X(t) = (t, t^2/2, t^3/3, ...) on [0,1]**. An explicit RK method gives the coefficient b C^{k_n} A C^{k_{n-1}} A ... A C^{k_1} 1
for the same word. I checked the two shortest cases by hand: b c^k = 1/(k+1) and
b C^{k_2} A C^{k_1} 1 = 1/((k_1+1)(k_1+k_2+2)), both equal to I. So

> linear order p  <=>  the noncommutative series sum_w (b C^{k_n} A ... A C^{k_1} 1) x_{k_n}...x_{k_1} agrees with
> the signature of the moment path in all words of weight <= p.

This series is rational; a linear representation is written out in `CONNECTIONS.md`, Section 1 (one stage = one
rank-one term, letter x_k acting through C^k). Its state space there has dimension s+1 (the stages and y_0); below I
count stages, s.

The RK series is not group-like (for one letter it is the stability function R(z), not exp(az)), so this is not a
signature-matching problem between paths, as in cubature on Wiener space (Lyons-Victoir 2004 [Q, record checked]),
but a structured approximation of one signature by a rational series. Amendola, Friz and Sturmfels (2019) study
varieties of signature tensors of polynomial and piecewise linear paths; their Example 2.2, "The Canonical Monomial
Path" t -> (t, t^2, ..., t^d), gives the signature tensors of the moment curve in closed form [Q, opened]. Our moment
path differs from it by a diagonal rescaling of the coordinates. I did not see RK-type realizations there.

### 2.2 What is known in realization theory, and what we add

- Minimal realization dimension of a noncommutative rational series = Hankel rank (Fliess; Berstel-Reutenauer 2011)
  [Q via `CONNECTIONS.md` Section 5; book record checked]. For our truncated series the Hankel bound stops at p
  (`cgpt/rk-realization.md`, `CONNECTIONS.md` Section 5).
- Structured realizations can need much larger dimension than the Hankel rank. In the *positive realization problem*,
  Nagy and Matolcsi (2003) give a family H(z,m) of fourth-order transfer functions whose positive realizations all have
  order >= m+1, for any m >= 4; Benvenuti and Farina (2004) report this result and call the minimality problem "still an
  essentially open problem" [Q, Benvenuti-Farina opened (preprint version); Nagy-Matolcsi record only].
- **Our results in this language [reformulation, P with cited proofs]:** for the truncated signature of the moment
  path (weights <= p), a realization of RK form with A strictly lower triangular and C = diag(A1) needs
  S_lin(p) = Theta(p^{3/2}) stages, while without the diagonal constraint p dimensions suffice (polynomials modulo
  t^p with A = J and C = t; `short_proofs.tex`, Remarks) and the limit ("approximate realization") value with
  diagonal C is also p. Exact values: S_lin(p) for p <= 13 and the bounds in `stage_bounds.md`. I know of no other
  structured realization problem where the growth exponent between the Hankel rank and the structured dimension is
  determined (here 1 vs. 3/2) [H: based on the few searches listed in Section 8].

### 2.3 Why the triangular constraint costs p^{1/2} [H, summary of project proofs]

The lower bound uses only: (i) pivots of column spaces (explicitness), (ii) diagonalizability of C, through the lemma
"C diagonalizable, A nilpotent, CA - AC = A^2 implies A^2 = 0" (`realization/superlinear/PROOF.md`), which is a
finite-dimensional rigidity statement for the Jordan plane, consistent with Iyudu's description of its
representations [Q, Iyudu 2014 as summarized in `CONNECTIONS.md`]. The upper bound
(`realization/quadratic/lower/NOTES.md`, Lemma 1) adds stages one at a time, each realizing a functional nu with
nu(J .) and nu((t-x) .) already available: a new node x is an eigenvector of C modulo old rows.

---

## 3. Algebraic geometry and complexity

### 3.1 Rank, border rank and tangent points of the moment curve

`CONNECTIONS.md` Section 1 shows: one stage is one rank-one term whose third factor lies on the moment curve
(1, c_i, c_i^2, ...), and p stages suffice in the limit (border rank). New here:

- **The mechanism of Lemma `lem:two` is a tangent vector [P, reading of `short_proofs.tex`].** For a row r put
  nu_j(r) = r D^j z / j!. Evaluation at a node xi has nu_j = xi^j/j!: a point of the curve gamma(xi) = (xi^j/j!)_j.
  The rows r_1, r_2, r_3 of the proof realize the double integral, integral and evaluation at xi (Figure `fig:rows`).
  The hypothetical fourth row has nu_j = xi^{j-1}/(j-1)! = d/dxi (xi^j/j!), i.e. the functional P -> P'(xi): a
  **tangent vector of the curve gamma at xi**. The paper notes that it would require a Jordan chain of length two for
  the diagonal matrix D. So the final contradiction in the proof that dim F_k grows by at least two is the fact that
  diagonal C cannot produce tangent (confluent) functionals. This is the mechanism of the last step, not an equivalent
  form of the lemma.
- **The same mechanism in Waring rank [Q].** Landsberg and Teitler (2010), Proposition 10.1: a point on the secant
  variety sigma_2 of the Veronese variety has rank 1, 2 or d, with normal forms x^d, x^d + y^d, x^{d-1}y; the last
  ones are the tangent points and have rank d (via their Theorem 4.1). So border rank 2 and rank d: an unbounded gap
  caused by tangent points.
- **Our gap is also unbounded [P from 1.3(5) and FINDINGS 50]:** border length p, length >= 0.236 p^{3/2} - O(p).
  In Zhang's approximating family all p nodes tend to 0 (Section 1.3, item 5), so the limit is one p-fold confluent
  point, which fits the tangent-point picture in a stronger form than coalescence in pairs [Q for the formula; the
  interpretation is H]. Checker b observed the same behavior in unsuccessful searches at 7 stages and depth 6: two
  nodes coalesce while their weights grow with opposite signs [N, theirs].
- **Barrier [Q, `CONNECTIONS.md` 1b].** Any condition closed in the order-p weights cannot prove more than p stages.
  Our lower-bound proofs escape this because they use diagonal C (non-closed condition) through C^+ and through
  eigenvector bases, like the substitution method for tensor rank (analogy noted there).

### 3.2 Depth and number of stages [N, H]

In the stored minimal methods the longest dependency chain (depth) is close to the number of stages
(`depth_of_methods.py`; entries with |a_ij| < 1e-30 are treated as zero):

| method | stages | depth | width (largest number of stages on one level) |
|---|---|---|---|
| order 9 (`s13_p9_hpproj_khashin_j1`) | 13 | 13 | 1 |
| order 12 (`s19_p12_balanced`) | 19 | 16 | 2 |
| order 13 (`s22_p13_first`) | 22 | 18 | 2 |
| order 16 (`s31_p16_first`) | 31 | 24 | 3 |
| order 18 (`s39_p18_first`) | 39 | 28 | 3 |
| order 20 (`s47-p20`) | 47 | 41 | 2 |
| order 23 (`s60-p23`) | 60 | 47 | 3 |

Both checks obtained the same values for thresholds from 1e-60 to 1e-12. With an exact-zero test the last four files
give depths 28, 36, 43 and 55, because they contain entries of size 1e-172 to 1e-400 where the structure has zeros;
these are far below the stated precision, but for the two files of decimal approximations of algebraic numbers
(`s47-p20`, `s60-p23`) neither check could confirm that the exact entries are zero.

Euler extrapolation has depth p and 1 + p(p-1)/2 stages. At orders 5 and 6 methods with the least number of stages
also exist at depth p (Butcher's six-stage fifth-order method on two processors, quoted in Section 5.1, and checker
b's seven-stage sixth-order method). So stage-minimal methods are not necessarily deep; the stored ones are deep
because the searches did not ask for small depth. How depth and number of stages trade off at large p is open
(Section 5.1).

### 3.3 Certificates and arithmetic

- **Exclusions by exact linear algebra** (orders 17 and 18, FINDINGS 164 and 166: "one monomial that cannot vanish is a
  combination of the equations") are degree-bounded Nullstellensatz certificates in the localization at that monomial.
  The systematic version of this is the NulLA method of De Loera, Lee, Malkin and Margulies [Q, arXiv:0801.3788]:
  fix the degree of the multipliers and solve a linear system. The real (ordered-field) steps, e.g. a contradiction
  with -<sigma^2 theta^2> < 0 at order 9 or the inequality on r at order 10, are Positivstellensatz-type certificates
  [H: I did not write them in that form].
- **Spreading out [P].** Fix (p,s) and the system of order conditions with s stages (caterpillar or all trees),
  written as polynomials with coefficients in Z[1/p!] (gamma(tau) is a product of subtree sizes <= p).
  1. If the system has no solution over Q-bar (equivalently over C), then 1 is in the ideal over Q (Nullstellensatz);
     clearing denominators gives N = sum g_i f_i with N a nonzero integer and g_i with coefficients in Z[1/p!]. Hence
     for every prime l > p not dividing N there is no solution over the algebraic closure of F_l, so over no field of
     characteristic l. (For l <= p the conditions, written as gamma(tau) b Phi(tau) = 1, read 0 = 1 for a tree with
     l | gamma(tau).) So only finitely many primes carry a solution.
  2. Conversely, a solution over Q-bar lies in a number field and reduces to solutions over finite fields F_{l^f} for
     all but finitely many l; the degree f can be > 1.
  3. Hence a test of existence over the *algebraic closure* of F_l (e.g. a Groebner basis modulo l) agrees with
     characteristic 0 except at finitely many primes. These exceptional primes are not known in advance (N is
     unknown), so a single prime gives evidence, not a certificate; this is the caveat on msolve in the project
     `CLAUDE.md`. A search for points in F_l itself is not such a test, because reductions of characteristic-0
     solutions may lie only in extensions F_{l^f}.
  4. Instances in `short_proofs.tex`: at order 9 the proof divides by 4448 = 2^5 * 139, and there is a 12-stage
     tableau over the field with 139^2 elements (remark after the order-9 proof); at order 10 there are 14-stage
     tableaux over F_13, F_73, F_463 and F_1231 (remark after the order-10 proof). By item 1 the latter can occur only
     at finitely many primes, provided that 14 stages are impossible over C as well; the paper proves it over R and
     refers to `realization/order10_short/` for other fields of characteristic 0 (not checked by me or the checkers).
     It would be interesting to know whether these primes divide a resultant of the equations in the order-10 proof
     (e.g. of the cubic 126q^3 - 138q^2 + 51q - 5 with the other equations), as 139 does at order 9.

---

## 4. Quadrature and orthogonal polynomials (dictionary only)

All of this is already inside the proofs; I list it so the user can judge whether to present it as a connection.

- Cut pairings are moment matrices: <t^i, t^j> = 1/(i+j+1) is the Hilbert matrix (Hankel matrix of Lebesgue
  moments on [0,1]); uniqueness of polynomials (Lemma `lem:sep`) is its nonsingularity, also with the weights
  t^i(1-t)^j.
- The two-ends argument uses the form B(f,g) = int_0^1 f(1-t) g(t) dt. On t P_{k-1} x t P_{k-1} after removing the
  endpoint factors it is the moment form with weight t(1-t), i.e. Jacobi weight (1,1); the kernel polynomial
  t P_6^{(1,1)}(2t-1) appears in `cgpt/all-cuts-and-lobatto.md`. Lobatto nodes are the zeros of (1-t^2)P_n'(t), i.e.
  of the Jacobi (1,1) polynomial in the interior [standard].
- The opening lemma forces an embedded quadrature rule on [0, xi] with a double node (c_4 = c_5), like the classical
  four-stage methods; Butcher's "orthogonal cubic" at order 8 is a Gauss-type condition. Theorem J
  (`realization/one_more/pattern/NOTES.md`) states existence of a method from two halves as orthogonality of two
  families of residual polynomials under B; with reflected halves B is symmetric with signature (3,3) at order 13.
- The functionals a stage can add (evaluation at a new node, given integration and (t-x)-shifts) versus the forbidden
  derivative functionals resemble the incidence conditions of Birkhoff (Hermite-Birkhoff) interpolation, where only
  some derivative patterns are poised [H, no reference checked].
- `cgpt/all-cuts-and-lobatto.md` has an arithmetic statement about Legendre polynomials at prime-power degrees,
  P_{N+1}(y) = y^{N+1} mod l for N = l^h (via the generating function mod l). This is a Lucas-type congruence
  (checker a confirmed small cases); I did not search for it in the literature.

---

## 5. Other numerical-analysis problems where the techniques may apply

### 5.1 Parallel Runge-Kutta methods: processors needed for the least number of sequential steps

**The question in the literature [Q].** Van der Houwen and Sommeijer (1990), Introduction (opened): explicit RK methods
of order p need at least p *effective stages* (sequential function evaluations with enough processors), proved by
Iserles and Norsett (their ref. [9]); Norsett and Simonsen (1989, their ref. [12]) posed the question whether p
effective stages always suffice, and mentioned a fifth-order six-stage method of Butcher that runs on two processors
with five effective stages. Van der Houwen and Sommeijer show that parallel iteration (PIRK) with an s-stage corrector
of order p needs no more than p effective stages on s processors; with Gauss correctors (order 2s) s = ceil(p/2)
processors suffice. They state that "the next question is the least number of processors needed to implement an
optimal explicit RK method", and that they "did not succeed in answering" it. Kiehl (1995) proves lower bounds on the
number of parallel stages for several method classes [Q, zbMATH review only]. I found no lower bound on the number of
processors. (Norsett-Simonsen 1989, Iserles-Norsett 1990 and Jackson-Norsett 1995 are unread; see Section 9.)

**Definitions.** The level of a stage is the length of the longest dependency chain ending at it (stage 1 has level 0);
the depth is 1 + the largest level, the number of effective stages. A *schedule* with P processors evaluates at most P
stages in each sequential step, each stage after all stages it depends on. Let P(p) be the least number of processors
of a schedule with p steps for some explicit method of classical order p. The largest number of stages on one level
(the width of Section 3.2) can exceed the number of processors needed, because a stage may be scheduled later than
its level: Euler extrapolation has levels of sizes p-1, p-2, ..., 1 but runs in p steps on ceil(p/2) processors
(Ketcheson and bin Waheed 2014, Table 1 [Q, as reported by both checks; I saw only a search excerpt]).

**Bounds [P; Q].** In the first step only stages with c = 0 and a zero row can be evaluated, and they all equal f(y_0),
so a reduced method has one such stage; hence s <= 1 + (p-1)P for any schedule with p steps, and

  (S(p) - 1)/(p - 1) <= P(p) <= ceil(p/2)

(**Better upper bound for even p, added by the supervisor after `../parallel/LITERATURE.md` and its check `../checks/literature_a/CHECK.md`: extrapolation of the explicit midpoint rule without smoothing, step numbers 2, 4, ..., p, has (p^2+4)/4 stages, order exactly p, depth p, and a schedule in p steps on ceil((p+2)/4) processors [Q: Ketcheson-bin Waheed 2014, Table 1; Jackson-Norsett 1995, p. 58; P: schedule proved in the check; N: p = 6 rebuilt by the supervisor, 10 stages, order 6, depth 6]. So P(p) <= ceil((p+2)/4) for even p.** See Section 11.)

(lower bound [P] from our lower bounds on S(p); upper bound [Q] from PIRK with Gauss correctors, as above). With the
lower bounds of `stage_bounds.md` and `figures/lower_bounds.txt`: P(p) >= 2 for p >= 5, P(p) >= 3 for
18 <= p <= 100, P(p) >= 4 for 61 <= p <= 100, and P(p) >= about 0.236 p^{1/2} for large p. Both checks recomputed
these thresholds.

**Small orders.** P(5) = 2 by Butcher's example [Q, as quoted by van der Houwen-Sommeijer]. P(6) = 2 numerically:
checker b found explicit 7-stage tableaux of classical order 6 and depth 6 with levels [0,1,2,3,4,4,5]
(`../checks/connections_b/classical_p6_s7_depth6_1_1_1_2_1.txt`; all 37 trees of order <= 6 hold to 3e-61 at 60
digits; the supervisor confirmed this with two separate programs, all trees through order 6 to about 1e-47, and order
7 fails) [N, not mine]. So at orders 5 and 6 the least depth costs no extra stage (S(5) = 6, S(6) = 7). Existence of an
exact real tableau is not proved, and **I do not claim this method is new**: the literature on parallel RK methods
(Norsett-Simonsen 1989, Iserles-Norsett 1990, Jackson-Norsett 1995) has not been read.

**My numerical runs, and what was wrong with them [N].** With `depth_search.py` (caterpillar conditions only, LM from
random starts) I found 7-stage depth-6 tableaux of linear order 6 in none of 61 starts (11-14 per profile) and
concluded that 8 stages seem necessary. This was a sampling failure: checker b found solutions in the profiles
(1,1,1,2,1) and (2,1,1,1,1) (widths of levels 1..5) with success rates of about 7-10 % per start. Checker a showed that
47 of my 61 starts stopped at the evaluation cap with growing coefficients. By Zhang's theorem the residual can be made
arbitrarily small already with 6 stages at depth 6 (with unbounded coefficients), so small residuals (6e-8 to 1e-6)
carry no information about existence. In the 8-stage runs 10 of 15 profiles gave solutions; the profile (1,2,1,1,1,2)
that I listed as unsolved also has solutions (checker b), and every 8-stage profile that contains a solvable 7-stage
profile plus one stage is solvable by adding an unused stage. The small cases (orders 4 and 5) were reproduced by
checker a.

| order p | stages | profile (levels 0..p-1) | starts | solved | status |
|---|---|---|---|---|---|
| 4 | 4 | 1,1,1,1 | 20 | 9 | reproduced |
| 5 | 5 | 1,1,1,1,1 | 20 | 0 | correct (S(5) = 6) |
| 5 | 6 | 1,1,1,2,1 / 1,2,1,1,1 | 30 / 30 | 14 / 20 | reproduced (13 / 20) |
| 6 | 7 | five profiles with one level of width 2 | 11-14 each | 0 | **too few starts**: solutions exist (checker b) |
| 6 | 8 | fifteen profiles with two extra stages | 9-12 each | 10 of 15 profiles | at least 11 profiles are solvable |

**Why our tools fit.** Depth p makes A "graded": a word with m letters A gives a column supported on levels >= m, and
a row b u with m' letters A is supported on levels <= p-1-m'. Cuts by level, combined with the cut spaces E_k, F_k
and the pivot arguments of `realization/superlinear/PROOF.md`, give a two-parameter family of dimension counts. The
Euler-chain argument of `cgpt/asymptotic-stage-growth.md` (|H_t| >= p - t distinct steps at depth t, hence
1 + p(p-1)/2 stages) shows quadratic growth for one restricted class.

**Status of the earlier conjecture.** I had conjectured that depth p forces a number of stages quadratic in p. It has
no numerical support left: at p = 5 and 6 depth p costs nothing. Only the Euler-chain result remains, for a restricted
class. The open question is now: does P(p) grow like p^{1/2} (the lower bound) or like p (the PIRK upper bound), and
does the least number of stages at depth p exceed S(p) for some p?

### 5.2 Effective order

See Section 1.4. **First step:** write the effective-order conditions restricted to caterpillars. For y' = M(t)y the
group G_cat is noncommutative, so conjugation can change the conditions, but some functions are class functions
(for example the stability function of Proposition 2). Find the largest set of conjugation-invariant caterpillar
conditions; if it contains, say, all conditions b w 1 with w a word in A and C^{j} with fixed structure, the cut spaces
may survive. Then search numerically for effective order 6 with 6 or 7 stages and effective order 7 with 7 or 8 stages
(the conjugating beta can be taken as a free character on trees of order <= p, which enters linearly in some
conditions). Use many starts and record coefficient sizes (Section 5.1 shows how a small sample misleads).
Literature: Butcher (1969) introduced effective order [Q, record checked]; I did not find statements of minimal stage
counts beyond order 5 (one search).

### 5.3 Runge-Kutta-Nystrom (RKN) methods

For y'' = f(x,y) explicit RKN methods reach order 5 with 4 stages (Hairer-Norsett-Wanner, Vol. I, Section II.14, text
before (14.28) [Q, `literature/hairer vol1.pdf`]). For y'' = M(t)y the conditions are words in Abar (the RKN matrix) and
C with the polynomial rule Abar -> J^2, t -> t, and tJ^2 - J^2 t = 2J^3. The separation lemma, the growth lemma (via
the nilpotent C^+ Abar) and the opening lemma should have analogs. I found no published lower bound on stage counts
of explicit RKN methods beyond trivial ones (one search; the search found Sommeijer 1993 on RKN methods with few
"effective" stages, which I did not open). **First step:** define E_k, F_k for (Abar, C), prove the analog of
`lem:sep` and `lem:growth`, and compute the analog of Theorem `thm:count`; compare with the best known explicit RKN
methods of order 8-12.

### 5.4 Other classes (lower promise, little checked)

- **IMEX/additive RK.** For y' = (M(t) + N(t))y with M treated explicitly and N implicitly, the conditions are words in
  A, Ahat and C. The cut-space count applies verbatim to the explicit part (Ahat lower triangular). First step: the
  linear count for IMEX pairs with a DIRK implicit part, compared with the counts of Section 1.5.
- **Continuous (dense output) explicit methods.** `CONNECTIONS.md` Section 2 proves s >= p + dim F_{p-1} >= 2p-1 for
  p >= 6, sharp at p = 6. Minimal counts at p >= 7 are open as far as I know; the opening lemma and the growth-by-two
  lemma (Lemma `lem:two`, which needs 5 <= k <= p-5) apply to continuous methods with p replaced by the order at
  every theta, and could give about 5p/2 or more. First step: redo Theorem `thm:higher` with E_{p-1} in place of the
  cut, using only the left end (a continuous method has no reflected end).
- **Commutator-free / Crouch-Grossman Lie group methods.** A stage costs one exponential of a combination of
  M(c_j); the stage functionals are free (as in the relaxed model of `CONNECTIONS.md` 1c), and the product of
  exponentials is group-like. The cut-space argument does not transfer directly; counts in the literature are from
  equation counting (`CONNECTIONS.md` Section 6).
- **Splitting methods.** Order conditions live in the free Lie algebra; the barrier "order > 2 needs negative
  coefficients" (Blanes and Casas 2005 [Q, record and secondary statements]) is of a different nature. I see no
  direct use of our tools.
- **Stochastic RK (strong order).** Classical barriers exist (Rumelin 1982 [Q, record only]); conditions involve
  iterated stochastic integrals, i.e. signatures of Brownian paths, so Section 2's dictionary would extend, but I did
  not examine it.

---

## 6. Open problems where our techniques might apply

1. **Effective order (Sections 1.4, 5.2).** Is S_eff(p) = p for all p, or superlinear? *First step:* numerical search
   at p = 6, 7 with the conjugating element as unknowns, caterpillar conditions first, with many starts. *Promise:*
   high if S_eff(p) stays near p (a striking contrast with S(p)); medium otherwise.
2. **Processors at the least number of sequential steps (Section 5.1).** Determine the growth of P(p), now known to
   lie between (S(p)-1)/(p-1) (about 0.236 p^{1/2}) and ceil((p+2)/4) for even p (Section 11; question of van der Houwen-Sommeijer 1990), and
   whether the least number of stages at depth p exceeds S(p) for some p. *First steps:* read Norsett-Simonsen 1989
   and Jackson-Norsett 1995 for known small cases; search for 9-stage methods of order 7 at depth 7 and 11-stage
   methods of order 8 at depth 8 (many starts, record coefficient sizes, then check all trees as checker b did); for a
   lower bound, combine the level grading with the cut spaces and try to generalize the Euler-chain bound
   |H_t| >= p - t of `cgpt/asymptotic-stage-growth.md`. *Promise:* medium-high; the question is old and concrete, but
   the small cases show that the depth constraint is weaker than I first thought.
3. **Explicit RKN lower bounds (Section 5.3).** *First step:* the analog of the count theorem for (Abar, C).
   *Promise:* medium-high; likely new results at moderate orders.
4. **Continuous explicit methods of order >= 7.** *First step:* one-ended version of Lemma `lem:two` and the
   superlinear theorem. *Promise:* medium; the order-6 case is the only one known exactly.
5. **Approximate representations of the Jordan plane (Section 1.5).** State and prove in algebraic language: the least
   dimension of a triangular, C-diagonalizable representation of K<a,c> with nilpotent a whose cyclic module maps onto
   the polynomial module in degree <= k is Theta(k^{3/2}); determine the constant (now between 1/3 and 1.886 for
   m(k), FINDINGS 52). *First step:* write the lower bound proof without RK language (it uses only pivots, the lemma
   A^2 = 0, and injectivity of J). *Promise:* medium for a short algebra paper; low for new RK results.
6. **Exceptional primes (Section 3.3).** For (p,s) = (10,14) determine the primes at which tableaux exist over the
   algebraic closure (Groebner bases modulo l), and compare with the primes dividing resultants in the order-10 proof,
   as for 139 at order 9. *Promise:* low for RK, but it would show whether the characteristic-0 obstruction is
   "algebraic" or uses the ordered field.
7. **IMEX pairs for linear problems (Section 5.4).** *Promise:* medium-low; practical interest is higher than the
   mathematical novelty.

(The earlier open problem "do Zhang's p-stage limits have coalescing nodes?" is answered by his construction:
c_i = eps^{2^{p-i}}, all nodes tend to 0; Section 1.3, item 5.)

---

## 7. Reproduction

Run in this folder, single-threaded (`OMP_NUM_THREADS=1`). Each command takes under one minute.

    python3 depth_of_methods.py ../../search/solutions/s13_p9_hpproj_khashin_j1.txt ../../search/solutions/s19_p12_realization_balanced.txt
    python3 depth_search.py 5 1,1,2,1 30 0          # order, widths of levels 1..p-1, starts, seed
    python3 depth_search.py 6 1,1,1,2,1 15 1        # a profile in which seven-stage solutions exist (low success rate)

The logs `depth_search_p6_s7.log` (seed 1, 15 starts per profile) and `depth_search_p6_s8.log` (seed 2, 12 starts per
profile) have my seven- and eight-stage depth-6 runs; each run stops after 50 seconds, so the number of starts done
depends on the machine, and checker a found that counts can differ by one or two between runs with the same seed. The
seven-stage log is kept as a record of the sampling failure described in Section 5.1. The successful runs are in
`../checks/connections_b/` (`dsearch.py`, `p6_s7.log`, `classical_from_linear.py`, `verify_classical.py`).

---

## 8. References (verified as stated)

How checked: **opened** = I read the cited passage; **record** = authors, title, venue, year confirmed from a publisher,
arXiv or library record (web search or arXiv page), content only from abstract or secondary sources.

- J. C. Butcher, *An algebraic theory of integration methods*, Math. Comp. 26 (1972) 79-106,
  doi:10.1090/S0025-5718-1972-0305608-0. (record)
- J. C. Butcher, *The effective order of Runge-Kutta methods*, in: Conference on the Numerical Solution of Differential
  Equations, Lecture Notes in Math. 109, Springer, 1969, 133-139, doi:10.1007/BFb0060019. (record)
- J. C. Butcher, *Numerical Methods for Ordinary Differential Equations*, 3rd ed., Wiley, 2016 (project copy in
  `literature/`): Theorem 317A, Theorem 324C, Subsections 387 and 388. (opened)
- A. Connes, D. Kreimer, *Hopf algebras, renormalization and noncommutative geometry*, Comm. Math. Phys. 199 (1998)
  203-242, doi:10.1007/s002200050499, arXiv:hep-th/9808042. (record; Theorem 2 as reported by both checks)
- C. Brouder, *Runge-Kutta methods and renormalization*, Eur. Phys. J. C 12 (2000) 521-534,
  doi:10.1007/s100529900235, arXiv:hep-th/9904014. (record; the "dense" statement confirmed by both checks)
- P. Chartier, E. Hairer, G. Vilmart, *Algebraic structures of B-series*, Found. Comput. Math. 10 (2010) 407-427,
  doi:10.1007/s10208-010-9065-1. (record)
- L. Guo, *What is ... a Rota-Baxter algebra?*, Notices Amer. Math. Soc. 56(11) (2009) 1436-1437. (record; the
  identity itself is verified in Section 1.5)
- N. K. Iyudu, *Representation spaces of the Jordan plane*, Comm. Algebra 42 (2014) 3507-3540, arXiv:1209.0746. (record)
- J. Berstel, C. Reutenauer, *Noncommutative Rational Series with Applications*, Encyclopedia Math. Appl. 137,
  Cambridge Univ. Press, 2011 (2010 in some records), doi:10.1017/CBO9780511760860. (record)
- L. Benvenuti, L. Farina, *A tutorial on the positive realization problem*, IEEE Trans. Automat. Control 49 (2004)
  651-664, doi:10.1109/TAC.2004.826715. (opened, preprint version: Example 9, end of Section VI, Section VII)
- B. Nagy, M. Matolcsi, *A lower bound on the dimension of positive realizations*, IEEE Trans. Circuits Syst. I 50(6)
  (2003) 782-784. (record)
- A. Iserles, S. P. Norsett, *On the solution of linear differential equations in Lie groups*, Phil. Trans. R. Soc.
  Lond. A 357 (1999) 983-1019, doi:10.1098/rsta.1999.0362. (record)
- T. Lyons, N. Victoir, *Cubature on Wiener space*, Proc. R. Soc. Lond. A 460 (2004) 169-198,
  doi:10.1098/rspa.2003.1239. (record)
- C. Amendola, P. Friz, B. Sturmfels, *Varieties of signature tensors*, Forum Math. Sigma 7 (2019) e10,
  doi:10.1017/fms.2019.3, arXiv:1804.08325. (opened: Example 2.2)
- J. M. Landsberg, Z. Teitler, *On the ranks and border ranks of symmetric tensors*, Found. Comput. Math. 10 (2010)
  339-366, doi:10.1007/s10208-009-9055-3, arXiv:0901.0487. (opened: Proposition 10.1)
- J. A. De Loera, J. Lee, P. N. Malkin, S. Margulies, *Hilbert's Nullstellensatz and an algorithm for proving
  combinatorial infeasibility*, Proc. ISSAC 2008, 197-206, doi:10.1145/1390768.1390797, arXiv:0801.3788. (record;
  NulLA named in the arXiv text according to checker a)
- P. J. van der Houwen, B. P. Sommeijer, *Parallel iteration of high-order Runge-Kutta methods with stepsize control*,
  J. Comput. Appl. Math. 29 (1990) 111-127. (opened: Introduction and reference list)
- S. P. Norsett, H. H. Simonsen, *Aspects of parallel Runge-Kutta methods*, in: A. Bellen (ed.), Numerical Methods for
  Ordinary Differential Equations (L'Aquila 1987), Lecture Notes in Math. 1386, Springer, 1989, 103-117,
  doi:10.1007/BFb0089234. (record; content only as cited by van der Houwen-Sommeijer)
- A. Iserles, S. P. Norsett, *On the theory of parallel Runge-Kutta methods*, IMA J. Numer. Anal. 10 (1990) 463-488,
  doi:10.1093/imanum/10.4.463. (record)
- K. R. Jackson, S. P. Norsett, *The potential for parallelism in Runge-Kutta methods. Part 1: RK formulas in standard
  form*, SIAM J. Numer. Anal. 32 (1995) 49-82, doi:10.1137/0732002. (record)
- M. Kiehl, *Parallel one-step methods with minimal parallel stages*, Appl. Numer. Math. 17(4) (1995) 397-409,
  doi:10.1016/0168-9274(95)00071-2. (record; volume and issue from checker b's Crossref lookup)
- D. I. Ketcheson, U. bin Waheed, *A comparison of high-order explicit Runge-Kutta, extrapolation, and deferred
  correction methods in serial and parallel*, Commun. Appl. Math. Comput. Sci. 9 (2014) 175-200, arXiv:1305.6165.
  (record; Table 1 opened by both checks)
- E. Hairer, S. P. Norsett, G. Wanner, *Solving Ordinary Differential Equations I*, 2nd ed., Springer (project copy in
  `literature/`), Section II.14. (opened)
- S. Blanes, F. Casas, *On the necessity of negative coefficients for operator splitting schemes of order higher than
  two*, Appl. Numer. Math. 54 (2005) 23-37. (record)
- W. Rumelin, *Numerical treatment of stochastic differential equations*, SIAM J. Numer. Anal. 19 (1982) 604-613,
  doi:10.1137/0719041. (record)
- D. K. Zhang, RKResearch repository, `ai-generated/research/erk-near-order-p-stage-closure/README.md`
  (opened on GitHub 2026-12-09).
- References used through `CONNECTIONS.md` (verified there): Landsberg-Michalek arXiv:1504.03732; Bostan et al.
  cs/0604101; Duchamp et al. arXiv:2008.10872; Blaser et al. arXiv:2003.04834; He-Huang arXiv:2605.16995v2;
  Biswas et al. arXiv:2310.02817.

Searches with no relevant result: "Rota-Baxter" with "Runge-Kutta" or "B-series" (one web search); "caterpillar" trees
with Hopf subalgebra and linear nonautonomous order conditions (one web search); minimal stage counts for effective
order 6 and above (one web search); lower bounds on stages of explicit RKN methods (one web search). These are few
searches, so absence claims are weak.

## 9. Papers to ask the user for

1. S. P. Norsett, H. H. Simonsen, *Aspects of parallel Runge-Kutta methods*, LNM 1386 (1989) 103-117,
   doi:10.1007/BFb0089234 — origin of the question about p effective stages, and of Butcher's two-processor example;
   needed before any claim about depth-p methods at order 6 (open problem 2).
2. K. R. Jackson, S. P. Norsett, SIAM J. Numer. Anal. 32 (1995) 49-82, doi:10.1137/0732002, and A. Iserles,
   S. P. Norsett, IMA J. Numer. Anal. 10 (1990) 463-488, doi:10.1093/imanum/10.4.463 — known parallel methods and
   digraph methods for RK matrices (open problem 2).
3. M. Kiehl, Appl. Numer. Math. 17(4) (1995) 397-409, doi:10.1016/0168-9274(95)00071-2 — whether it bounds processors,
   not only parallel stages.
4. J. C. Butcher, *The effective order of Runge-Kutta methods*, LNM 109 (1969) 133-139, doi:10.1007/BFb0060019, and any
   later work on minimal stages for effective order (open problem 1).
5. B. P. Sommeijer, *Explicit, high-order Runge-Kutta-Nystrom methods for parallel computers*, Appl. Numer. Math. 13
   (1993) (citation from a search excerpt, not verified) — for known RKN stage counts (open problem 3).
6. L. Guo, *An Introduction to Rota-Baxter Algebra*, Higher Education Press / International Press, 2012 (citation not
   verified) — only if Section 1.5 is to be written up.
7. M. Moenius, Zenodo doi:10.5281/zenodo.24887326 — already checked in `../checks/moenius/`; listed only because I
   did not open it myself.

## 10. Changes after the two checks (2026-12-09)

1. **Depth 6 at order 6.** The claim that linear order 6 at depth 6 needs 8 stages is withdrawn: checker b found
   7-stage tableaux of depth 6 with linear order 6 (profiles 1,1,1,2,1 and 2,1,1,1,1) and with classical order 6
   (confirmed by the supervisor). Rewritten: summary row (now row 2), Section 5.1, Section 3.2, open problem (now 2).
   Added checker a's explanation (starts stopped at the evaluation cap with growing coefficients; by Zhang's theorem
   small residuals carry no information). The 8-stage profile (1,2,1,1,1,2) that I listed as unsolved has solutions;
   the sentence characterizing the unsolved profiles is removed. No novelty is claimed for the 7-stage method.
2. **Quadratic-growth conjecture** at depth p withdrawn as a conjecture; it lost its numerical support. "Depth-minimal
   methods are wide" removed (contradicted by the two-processor examples).
3. **Processors vs. width.** The bound is now stated for the processor count P(p) of any schedule with p steps; width
   (largest level) is defined separately and can exceed P(p). Added the upper bound P(p) <= ceil(p/2) from van der
   Houwen-Sommeijer (PIRK with Gauss correctors).
4. **Attributions.** The question whether p effective stages suffice is from Norsett-Simonsen 1989 (not
   Jackson-Norsett); Butcher's two-processor example is "mentioned" there. The H(z,m) family is due to Nagy and
   Matolcsi (2003), reported by Benvenuti-Farina. Kiehl: Appl. Numer. Math. 17(4) (1995) 397-409. Connes-Kreimer's
   universal property is among commutative Hopf algebras with a 1-cocycle; replaced by the elementary statement
   (forests with B+ are the initial commutative algebra with one operator) with its one-line proof.
   Amendola-Friz-Sturmfels: Example 2.2 does treat the moment path ("canonical monomial path"); absence claim removed.
   Lyons-Victoir and De Loera et al. records completed with DOIs.
5. **Proposition 3.** Factor fixed: the failure at f = g = 1 is -2 mu_2 1. Part (b) now states characteristic 0 or
   > s. "An explicit stage matrix can never satisfy it exactly" replaced by "no explicit method of order >= 2 has a
   Rota-Baxter stage matrix" (A = 0 satisfies the identity). Added part (c): the exact Rota-Baxter form of C(xi). The
   sentence about linear vs. nonlinear conditions is labeled as an interpretation [H].
6. **Primes (Section 3.3).** Precise hypotheses stated; a search over F_l itself is not a test of existence over the
   algebraic closure; exceptional primes are not known in advance; the order-9 instance (4448 = 2^5 * 139, a 12-stage
   tableau over the field with 139^2 elements) added.
7. **Open problem 7 (coalescing nodes in Zhang's limits)** removed: his construction c_i = eps^{2^{p-i}} answers it
   (all nodes tend to 0). Section 3.1 updated accordingly.
8. **Depth table.** Zero threshold stated (1e-30; same results from 1e-60 to 1e-12; with an exact-zero test four depths
   differ); column renamed "width".
9. **Wording.** Section references fixed (Section 8 for sources; Sections 2.2-2.3); state dimension s+1 in
   `CONNECTIONS.md` vs. stage count s made explicit; "precisely the statement" replaced by "the mechanism of the last
   step"; the collocation example drops nilpotency as well as triangularity; "every lower bound of this project" now
   refers to the explicit bounds that use only caterpillar conditions; the summary now ranks effective order first.

## 11. Correction by the supervisor after the literature check (2026-12-09)

The upper bound P(p) <= ceil(p/2) of Section 5.1 is not the best known: for even p, extrapolation of the explicit midpoint rule gives P(p) <= ceil((p+2)/4) (`../parallel/LITERATURE.md`, checked in `../checks/literature_a/CHECK.md`, item 3). Consequently P(6) = 2 already follows from a known 10-stage method; what the 7-stage example of checker b adds is that the least number of stages, S(6) = 7, is also reached at depth 6 on two processors. None of the papers read (Norsett-Simonsen 1989, Iserles-Norsett 1990, Jackson-Norsett 1995, Kiehl 1995) contains or excludes such a 7-stage method, and none gives a lower bound on processors.
