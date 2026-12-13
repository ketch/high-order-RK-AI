# Order 14 with 24 stages: the gamma family P4 fits no right end, in characteristic 0

Date: 2026-12-13. One author, not checked by anyone else. Linear problems only.

Labels: [P] proved here by hand; [X] exact computation over Q (no prime is used); [M] computation modulo a
prime only; [Q] quoted (location given); [H] heuristic. Notation of [N5] = `../order14_proof5/NOTES.md`,
Section 1, and [N3] = `../order14_proof3/NOTES.md`: V_j = tP_{j-1}, J = integration from 0, T = multiplication
by t, B(f,g) = int_0^1 f(1-t) g(t) dt (so B(t^i,t^j) = i! j!/(i+j+1)!), K = t - 27t^2 + 225t^3 - 825t^4 +
1485t^5 - 1287t^6 + 429t^7, U_k(s) / W_k(s) the column / row spaces of a cut, U = U_6(12), U_7 = U_7(12),
U' = W_6(12) (the right end's U, in the reflected variable), w* = the row of evaluation at Y (below).

## 0. Result

**[X, given Q] Every left half of family P4 fails all three right-end tests (testA, testB, testP) of [N5],
Section 6, at all 264 candidate planes over the algebraic closure of Q.** With the quoted inputs (Section 4)
this gives item 16 of `../../checks/order14_lower_closed/CHECK.md` ("P4 fits no right end") in characteristic 0;
until now it was known only modulo two primes [M].

The computation is exact over Q: it works in the number field L = Q(y, Y) of degree 24 and in finite
algebras over L, and never reduces modulo a prime. No factorization is needed for the proof; the Galois
orbits are computed only as a description (Section 3.4).

## 1. What P4 is [Q, rederived where stated]

Left end in opening II, state gamma (N_8(q) = 0), with k not a root of 18k^3 - 39k^2 + 25k - 3 and the last
pivot of F_7 at stage z >= 11 ([N5], Section 5, first bullet of "II, k not a root of the cubic"; checked with a
repair of the order of steps in CHECK item 14). In the unit variable s (c_4 = c_5 = 1):
q = s(s-1)(s-1/2)(s-k), V = U_5(9) = <Jq, (s-y)q>, c_9 = c_10 = y, N_9 = int_0^y, N_10 = f(y), so
int_0^y g = 0 for g in V + sV + JV. Eliminating k from these six equations gives [X] (sympy, `p4lib.setup`
asserts both forms of k; `orbit24.py`; y = 0 is excluded since N_9 = int_0^y is not the zero functional):

    8y^4 - 48y^3 + 109y^2 - 105y + 35 = 0,   7k = -(8y^3 - 36y^2 + 49y - 21)  (= [N5]'s 70k = -24y^5+96y^4-119y^3+21y^2+35y modulo the quartic).

The scale c is fixed by K(cy) = 0: Y = cy is a root of K/t. In the unscaled variable t = cs:
q(t/c), b = (t - Y) q(t/c), and w* in V_6 (right variable) spans the rows with B(f, w*) proportional to
f(Y) for f in V_7; w* is proportional to K/(t - (1-Y)) (asserted).

**The 24 pairs (y, Y) form one Galois orbit [X]:** the quartic and K/t are irreducible over Q, and
Res_y(quartic(y), K(theta - y)) is irreducible of degree 24 (`orbit24.py`, sympy; also for theta = 2y + Y, 3y + Y). So
L = Q(y)(Y) is a field of degree 24 and its 24 embeddings into the algebraic closure are the 24 pairs.

**The candidate planes** ([N5], Section 6; the column b starts at stage >= 11, so Zb = 0):
- **A'** (b_11 = 0): U = <Jb, (t-w)b>, U_7 = <Jb, tJb, J^2b, (t-w)b, t(t-w)b, K> (dimension 5), and w = c_12
  is a root of e0 + e1 w + e3 w^2, where K = (e0 + e1 t + e3 t^2) b + (e2 + e4 t) Jb + e5 J^2 b.
- **B1** (b_11 != 0, a_{12,11} = 0, so Jb is in U): U' = <w*, u2>, u2 orthogonal to Jb, tJb, J^2b, and
  dim(U' + tU' + JU') <= 5. u2 = S_a + mu S_b, mu in P^1.
- **B2** (b_11 != 0, c_12 = c_11 = nu, so (t-nu)b is in U): u2 orthogonal to (t-nu)b, t(t-nu)b, J(t-nu)b, J^2b,
  same rank condition; nu in P^1. For finite nu, u2(nu) is the cofactor vector of a 4x5 matrix (degree 3 in nu).
In B1 and B2, U = (U'+tU'+JU')^perp and U_7 = U'^perp. These are necessary conditions only, so the candidate
set may be larger than the set of genuine halves; this is harmless for an exclusion.

**"Fits a right end"** ([N5], Section 6, from Sections 4 and 5): a right end has z' = 10 and type A or B, or it
is a P4 end. Necessary conditions on the left data (U, U_7), all in the code `p4lib.py`:
- *testA* (right type A, U' = <Jv0', (t-w')v0'>): v0' = (U' cap t^2P)', and rank(U', v0', t v0') <= 3.
- *testB* (right type B, [N3] Lemmas 1, 2): y = 1 - x' is a root of the quadratic det[(t-y)u1, (t-y)u2, Ju1,
  Ju2, K] (coordinates in U_7); at each root (including y = infinity) the kernel a gives u_s, u_p; if they are
  independent, rank(u_p, J u_s, K, J u_p, t u_p) <= 4; if parallel, rank(Jw, u_s, K, J u_s) <= 3 for all w in U.
  Degenerate kernels (dimension > 1, u_s = 0 or u_p = 0, quadratic identically 0) are reported as EXAMINE.
- *testP* (right end in P4): K/(t - Y2) lies in U for some root Y2 of K/t.

## 2. What the two-prime computation showed, and what it did not

`../order14_proof5/p4.py` (and the checker's `../../checks/order14_lower_closed/gends.py`) work modulo
p = 1012993 and 3000929, where both polynomials split; they find 48 + 72 + 144 = 264 candidate planes and all
tests fail [M]. [N5] then states that "every point in characteristic 0 reduces to one of the points tested".
That sentence is plausible but was not argued: it needs (i) that every step of the modular computation (rref
pivots, perp dimensions, gcds of minors, the division by the content of the cofactors, the degree bounds used
for interpolation) is the reduction of the same step in characteristic 0, which holds only where the ranks
modulo p equal those in characteristic 0, and (ii) that a fit in characteristic 0 reduces to a fit modulo p,
which is true for closed conditions but needs checking for the branch "independent / parallel" in testB.
Neither was written out, so the result was [M] (CHECK item 16, case-split check A, Section 1, item 6).
The computation below replaces it.

## 3. The characteristic-0 computation [X]

### 3.1 Method: exact arithmetic in finite algebras without factoring ("dynamic evaluation") [P]

R1 = L = Q[y]/(quartic)[Y]/(K/t) (a field, Section 1). For each case the parameter (w, mu or nu) is a root of
a polynomial G over L computed exactly (the quadratic of A'; the gcd over L of the seven 6x6 minors of the
6x7 matrix of U'+tU'+JU' for B1 and B2). Let G0 be its squarefree part (gcd(G0, G0') = 1 checked) and
R2 = L[x]/(G0). R2 is a finite product of fields, and its ring homomorphisms to the algebraic closure are
exactly the candidate points: an embedding sigma of L (one of the 24 pairs) together with a root of sigma(G0).
Similarly, inside testB, R3 = R2[y]/(quadratic) when its discriminant is a unit.

All further linear algebra is done in R2 or R3 with this rule (`exring.py`): an element is "zero" only if it is
the zero element; a pivot or a divisor is used only if it is a unit (its inverse is computed by the extended
Euclidean algorithm against the modulus, which fails exactly when the element vanishes at some point); if a
needed element is neither zero nor a unit, the algebra is split along the factor found (gcd with the modulus)
and the computation is repeated on both factors. Then every decision holds at every point simultaneously:
- a homomorphism phi maps an rref computed with unit pivots to the rref of the image matrix, with the same
  pivots, so ranks, kernels and spans are the same at every point;
- phi maps a Euclidean remainder sequence with unit leading coefficients to the remainder sequence of the
  images, so a gcd equal to 1 stays 1 at every point (used in testP: gcd(K/t, residuals) = 1 means no root Y2);
- a "fail" verdict of a test is witnessed by a rank that is maximal with unit pivots, i.e. by a nonzero value
  at every point.
So "the test fails" is proved for every one of the points, over the algebraic closure of Q.
The degree bounds used for interpolation (minors of degree <= 3 resp. 9, cofactors of degree <= 3) are checked
at extra points; points at infinity (w, mu, nu, y = infinity) are treated separately.

### 3.2 Results [X] (`logs/exact_A_B1.txt`, `logs/exact_B2g.txt`, `logs/exact_B2h.txt`)

| case | polynomial over L | points | testA | testB (branch) | testP | control testP(U') |
|---|---|---|---|---|---|---|
| A' | quadratic in w, squarefree; e3 != 0 (no w = infinity) | 48 | fails | fails at both roots y (independent) | fails | fits |
| B1 | gcd of minors: degree 3, squarefree; mu = infinity is not a solution; R2 splits (zero divisor found) as 1 + 2 | 24 + 48 | fails | fails (independent) | fails | fits |
| B2 | gcd of minors: degree 8 = g h^2, deg g = 4, deg h = 2, coprime and squarefree; cofactor content constant; nu = infinity is not a solution | 96 (g) + 48 (h) | fails | fails (independent) | fails | fits |

Total 48 + 72 + 144 = 264 points, as modulo the primes. For the components of degree 24 (B1) and 96 (B2, g) the
quadratic of testB is irreducible over the component (one verdict for both roots); elsewhere it splits.

No EXAMINE case occurs: the quadratic of testB is never identically 0, the kernel is always a line, u_s and
u_p never vanish, and they are always independent, so Lemma 2 (i) of [N3] decides. In case A' the consistency
condition J(t-w)b in U_7 holds. The control "testP(U') fits" is the left P4 half seen from the other side (w* is
in U'); it holds at every point, so the gcd route of testP does detect a fit.

### 3.3 Controls

- **testB, positive [M]** (`controls.py`, `logs/controls.txt`): 2,877 genuine type-B halves built as tableaux
  over F_q (21 primes q from 19 to 107) by the checker's `halves.py` (`../../checks/order14_lower_closed/`, all four states,
  all dimensions verified from the words of length <= 7), put at the right end. testB of `p4lib` returns a fit
  at some root for 2,849 of them. The other 28 return EXAMINE at one root (u_s or u_p = 0, where Lemma 2 does not
  apply) and fail at the other; none is rejected outright. (P4 never reaches EXAMINE.)
- **testA [X]:** 50 of 50 planted planes <Jv, (t-w)v> over Q are recognized; 0 of 50 random planes.
- **testP [X]:** 10 of 10 planted planes <K/(t-Y2), r> over Q(Y2) are recognized; 0 of 10 random planes over Q.
- **Comparison with [N5] [M]:** the same code run over F_p for each of the 24 pairs (`p4run.py prime`,
  `logs/prime_1012993.txt`, `logs/prime_3000929.txt`) reproduces the counts 48 + 72 + 144 of `../order14_proof5/
  logs/p4.txt`, with every test failing and testB always in the independent branch.
- No random negative control for testB: a random plane does not give a 2-dimensional U with U + tU + JU + <K>
  inside U_7; the P4 planes themselves (all failing) and the 28 EXAMINE halves show that testB is not always True.

### 3.4 Galois orbits (description only) [X] (`norms.py`, `logs/norms.txt`)

Norms N(x) = Res_y(quartic, Res_Y(K/t, G(y, Y, x))) factored over Q with FLINT:
- A': N(w) irreducible of degree 48: one orbit of 48 points.
- B1: N(mu) = (irreducible, degree 48) * (irreducible, degree 6)^4: an orbit of 48 points, and 24 points (one
  per pair, the linear factor of G over L) whose mu lies in a field of degree 6.
- B2: N(nu) of degree 192 = (irreducible, degree 96) * (irreducible, degree 48)^2: g gives one orbit of 96 points,
  h one orbit of 48 points (h^2 is the double factor).
So the 264 planes form five Galois orbits (A': 48; B1: 48 and 24; B2: 96 and 48), in agreement with the splittings
of G over L met in the exact run (B1: 1 + 2; B2: 4 + 2). The proof does not use this.

## 4. What is quoted, and what remains

Quoted, not rechecked here:
- the reduction of a gamma end to the families P4 and Gb ([N5], Section 5; CHECK items 13, 14, checked with a
  repair of the order of steps), and the formulas of Section 1 above for P4 (rederived here only as far as the
  quartic and k);
- the three cases A', B1, B2 and the necessary conditions they impose ([N5], Section 6; the checker formulated
  them independently in `gends.py` and found the same 264 points modulo two primes, CHECK item 16);
- the list of right ends (z' = 10 with type A or B, or P4) and the necessity of testA, testB, testP ([N5],
  Section 6; [N3], Section 2, Lemmas 1, 2; CHECK item 16 "correct").
With these, **P4 fits no right end in characteristic 0 [X, Q]**. Together with Gb (CHECK item 15, one orbit of
degree 66 [X] plus tests at places [M]; not redone here), "no gamma end" no longer rests on P4 modulo primes.

Not done here: the Gb tests at places are [M] at 21 primes with a one-orbit argument; the same exact method
(`exring` over Q[k]/(R_66)) could make them [X] if wanted.

**Ready for two independent checks.** A checker should look at: (a) the translation of [N5], Section 6, into
`p4run.py` (cases A', B1, B2, the points at infinity, the content of the cofactors); (b) the tests in `p4lib.py`
against [N5] Section 6 and [N3] Lemmas 1, 2 (my testB returns EXAMINE where the lemma's hypothesis fails);
(c) the dynamic-evaluation rules in `exring.py` (only unit pivots, splitting on zero divisors, squarefree
moduli), on which "holds at every point" rests.

## 5. Files and how to reproduce

- `exring.py`: exact arithmetic in Q, F_p, Q[x]/(m), and towers B[x]/(m), with unit-checked inversion,
  splitting (`split_eval`), rref, kernels, division-free determinants, polynomial gcds.
- `p4lib.py`: the P4 data (`setup`, with all defining facts asserted) and testA, testB, testP.
- `p4run.py`: `python3 p4run.py exact [CASES] [polys.pkl]` (CASES among A, B1, B2, B2g, B2h, none);
  `python3 p4run.py prime P`.
- `orbit24.py` (sympy only): the quartic, k, irreducibility, one orbit of 24 pairs (`logs/orbit24.txt`).
- `norms.py polys.pkl`: Galois orbits (after `p4run.py exact none polys.pkl`).
- `controls.py HALVESDIR`: controls (HALVESDIR holds the checker's `halves.py` and `tmp/halves_*.json`).
- `logs/`: outputs (`exact_polys.txt` is the run that wrote `polys.pkl`, which is not kept: it is regenerated in seconds). Needs python-flint (0.9) and sympy. Run times on one core: A' about 2 minutes, B1 about
  10 minutes, B2: h about 3 minutes, g about 2.5 hours; peak resident memory about 300 MB. `logs/exact_firstversion.txt`
  is a first full run (an earlier version of `p4run.py` without case selection; same A' and B1 results, and the
  h part of B2 after splitting; stopped by hand during the g part, which is in `exact_B2g.txt`).
