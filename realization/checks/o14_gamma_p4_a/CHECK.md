# Check A: order 14 with 24 stages, the gamma family P4 fits no right end, exact over Q

Date: 2026-12-13. One checker (AI agent, "checker A"); a second checker (B) works independently. Not peer
reviewed, not formalized.

Scope: `../../one_more/order14_gamma_p4/` (NOTES.md, exring.py, p4lib.py, p4run.py, orbit24.py, norms.py,
controls.py, logs/), read against [N5] = `../../one_more/order14_proof5/NOTES.md`, Section 6 (and Section 5 for the
data of P4), and [N3] = `../../one_more/order14_proof3/NOTES.md`, Section 2 (Lemmas 1, 2). Version checked:
SHA-256 in `src_manifest.sha256`. Nothing in the author's folder was edited; all runs used copies.

Labels: [P] re-derived by hand; [X] exact computation over Q (rerun or own); [M] modulo a prime; [N] numerical
(100-digit floating point, evidence only); [R] program read line by line against the text; [Q] quoted, not
checked here (location given).

Notation as in the author's NOTES, Section 0: V_j = tP_{j-1} (polynomials of degree <= j without constant term),
J = integration from 0, T = multiplication by t, B(f,g) = int_0^1 f(1-t) g(t) dt, K = t - 27t^2 + ... + 429t^7,
U = U_6(12) and U_7 = U_7(12) of the left half, U' = W_6(12) (the right end's U, in the reflected variable),
w* = the row of evaluation at Y, b = (t - Y) q(t/c), Q_2(b) = <b, tb, t^2b, Jb, tJb, J^2b>. L = Q(y, Y). A
*point* of a finite Q-algebra R is a ring map R -> Qbar (Qbar = algebraic closure of Q).

## 1. Verdict

| item | verdict |
|---|---|
| 1. Translation of [N5], Section 6, into `p4run.py` (cases A', B1, B2; the polynomials G; points at infinity; content of the cofactors) | **Correct** [P, R]. Each case re-derived (Section 2); the code imposes exactly these necessary conditions and covers every parameter value. Two over-coverages (w, nu = infinity) and one unreached incomplete branch, all harmless (Section 2.5) |
| 2. testA, testB, testP in `p4lib.py` against [N3] Lemmas 1, 2 and [N5] | **Correct** [P, R]: each is a necessary condition for a right end of type A, type B, P4 respectively, including the independent / parallel branches of Lemma 2; EXAMINE is returned where Lemma 2 does not apply. One unreached gap in testB (Section 3.4) |
| 3. Dynamic evaluation in `exring.py`; "the verdict holds at every ring map to Qbar" | **Follows** [P], given that every modulus is squarefree at every point, which `p4run.py` ensures (Section 4.1). Seven tests on small algebras with known zero divisors: 0 failures [X] (Section 4.2) |
| 4. Reruns and controls | **Reproduced** [X]: every exact log, orbit24, norms and the controls agree line by line with the author's logs (time stamps aside); the prime logs agree except for one message line (Section 5). An instrumented rerun shows that testB always met a quadratic with unit leading coefficient and unit discriminant [X] |
| 5. Independent evaluation (own code written from [N5] and [N3], not from the author's code) | **Agrees** [N]: 48 + 72 + 144 = 264 candidate planes, B2 as 4 simple + 2 double roots per pair, testB always in the independent branch, and every test fails with relative margin >= 1.6e-12 against a noise level <= 1.6e-81 (Section 6) |

**Statement that holds** [X, given the inputs quoted in Section 7]: for each of the 24 pairs (y, Y), every
candidate plane of family P4 in the cases A', B1, B2 of [N5], Section 6 (264 points over Qbar: 48 + 72 + 144)
fails testA, testB and testP. Hence a left half of family P4 fits no right end (type A or type B with z' = 10, or
a P4 end) in characteristic 0. This replaces the two-prime [M] status of item 16 of
`../order14_lower_closed/CHECK.md`.

**Corrections:** none needed for the result. Remarks for the NOTES and code are in Section 8.

**Commit:** recommended (CHECK.md, NOTES.md, the scripts, `logs/`, `src_manifest.sha256`; all small text files).

## 2. Item 1: the translation of [N5], Section 6, into `p4run.py`

### 2.1 Data of P4 [R, X, N; Q]

`p4lib.setup` asserts at the generic point of R1 = Q[y]/(quartic)[Y]/(K/t): the two formulas for k agree modulo
the quartic; c, k, k - 1 are units and k is not on the cubic 18k^3 - 39k^2 + 25k - 3; K(Y) = 0; int_0^Y g = 0 for
g in V + tV + JV (V = <Jq(t/c), b>, the six defining conditions); w* spans the 1-dimensional space of rows with
B(f, w*) = 0 for all f in V_7 with f(Y) = 0, its t-coefficient is a unit, and w* is proportional to
K/(t - (1-Y)) [R]. Rerun of `orbit24.py` [X]: eliminating k from the six conditions (k != 0, 1, y != 0) gives the
quartic 8y^4 - 48y^3 + 109y^2 - 105y + 35 and 7k = -(8y^3 - 36y^2 + 49y - 21); the quartic and K/t are
irreducible; Res_y(quartic, K(theta - y)) is irreducible of degree 24. Own code [N]: with k solved from one of the six
conditions, all six hold at each of the 24 pairs (residual <= 1e-99), and k is not 0, 1 or a root of the cubic.

[P] R1 is reduced with exactly 24 points (the pairs (y, Y)), because the quartic and K/t are squarefree over Q;
this is all the proof needs. That R1 is a field (from the irreducible resultant) is used only for the
description of the Galois orbits.

[P] **w* is orthogonal to Q_2(b).** B(f, w*) is proportional to f(Y) for f in V_7, and every element of Q_2(b)
vanishes at Y: b, tb, t^2b because of the factor t - Y, and Jb, tJb, J^2b by the defining conditions
(int_0^Y b = int_0^Y Jb = 0). This is used below; own code confirms it [N].

That P4 is defined by these data (left end in opening II, state gamma, z = 11; N_9 = int_0^y, N_10 = f(y),
K(cy) = 0; b starts at stage >= 11) is [Q] ([N5], Section 5; `../order14_lower_closed/CHECK.md`, items 13, 14).

### 2.2 Case A' (b_11 = 0) [P, R]

b vanishes on the stages 1..11. If b_12 = 0 too, then b, tb, Jb would lie in U = U_6(12), of dimension 2 (z' <= 11
at the right end), against rank Q_2(b) = 6 (asserted). So b_12 != 0. Jb = Ab and (C - c_12)b vanish on 1..12 and
are independent, so U = <Jb, (t-w)b> with w = c_12. Then Jb, tJb, J^2b, (t-w)b, t(t-w)b, J(t-w)b and K lie in
U_7(12), which has dimension 5 (z = 11 < 12). Since rank Q_2(b) = 6, K has a unique expansion
K = (e0 + e1 t + e3 t^2) b + (e2 + e4 t) Jb + e5 J^2 b ([N5] numbering), and K in <(t-w)b, t(t-w)b, Jb, tJb, J^2b>
means that (t - w) divides e0 + e1 t + e3 t^2: **e0 + e1 w + e3 w^2 = 0**.
Code: `e = null([Q2 | -K])` with Q2 = (b, tb, t^2b, Jb, tJb, J^2b), so e[0], e[1], e[2] are [N5]'s e0, e1, e3 and
`Qa = e[:3]` is the quadratic. It has degree 2 (leading coefficient a unit after `sqfree_monic`, which inverts
it), so there is no w = infinity; [N] e3 != 0 at every pair. U and U7r are as derived; rank 5 of U7r (with K) is
asserted; J(t-w)b in U_7 is logged True and asserted again inside testB.

### 2.3 Case B1 (b_11 != 0, a_{12,11} = 0) [P, R]

Zb = 0 at stage 12 ([N5]: b starts at stage >= 11, so Zb = 0, [Q]): with b vanishing on 1..10 and A strictly lower
triangular, (A^2 b)_12 = 0 and (Ab)_12 = a_{12,11} b_11, so (A^2 - [C,A])b at stage 12 equals
(c_11 - c_12) a_{12,11} b_11 = 0. Hence a_{12,11} = 0 (case B1) or c_12 = c_11 (case B2); the two cases cover
b_11 != 0.
In B1, Ab vanishes on 1..12, so Jb is in U, and Jb, tJb, J^2b are in U_7 = (U')^perp. With w* in U' ([N5]: w*
spans W_6(10) = W_6(11), contained in W_6(12), [Q]) and dim U' = 2: U' = <w*, u2>, u2 orthogonal to Jb, tJb,
J^2b. Code: S1 = perp(Jb, tJb, J^2b) in V_6 (dimension 3, asserted) contains w* (Section 2.1), so subtracting
multiples of w* (its t-coefficient is a unit) keeps the vectors in S1, and the rref leaves a basis S1[0], S1[1] of
the 2-dimensional S1 cap t^2P. Every plane <w*, u2> corresponds to exactly one point (1 : mu) or (0 : 1) of P^1,
u2 = S1[0] + mu S1[1] or S1[1]; both charts are treated (`mu = infinity is a solution: False`).
The rank condition: W_7(12) contains U' + tU' + JU' and has dimension 7 - dim U_6(12) = 5 ([N1] duality of cuts,
[Q] in [N5], Section 2). The six words of (w*, u2) have rank <= 5 iff the seven 6x6 minors vanish; they have degree
<= 3 in mu (three rows linear in mu), interpolated from 4 values and checked at 2 more; G1 = their gcd over L. Since
Euclid over the field L commutes with every embedding of L into Qbar, the candidate mu at the pair sigma are the
roots of sigma(G1).
`finish` requires rank exactly 5 (else EXAMINE), then U = (U'+tU'+JU')^perp in V_6 (dimension 2, asserted; this
holds iff K lies in U'+tU'+JU', since K spans the kernel of B on V_7 x V_6), U_7 = (U')^perp and checks
(U_7)^perp = U'. U = (U'+tU'+JU')^perp is right because U_6(12) is the annihilator of W_7(12), which equals
U'+tU'+JU' when the rank is 5 [Q, same duality]. [P] Jb is then automatically in this U: B is symmetric, J is
self-adjoint for B, and T is adjoint to multiplication by 1 - t, so B(Jb, x) = 0 for x in U'+tU'+JU' follows from
u2, w* orthogonal to Jb, tJb, J^2b.

### 2.4 Case B2 (b_11 != 0, c_12 = c_11 = nu) [P, R]

(C - nu)b vanishes on 1..12, so (t-nu)b is in U and t(t-nu)b, J(t-nu)b are in U_7; A^2 b vanishes on 1..12
(computed above), so J^2b is in U_7. These are the four conditions on u2 in [N5]; w* satisfies them (they lie in
Q_2(b)), so u2 may be normalized to have t-coefficient 0: u2 = (0, u_2, ..., u_6), a 4x5 linear system `lin2(nu)`
(Gram entries B(t^{i+1}, t^j), j = 2..6, checked). Its signed 4x4 minors (cofactors) have degree <= 3 in nu
(three rows linear, one constant) and solve the system identically (checked at 5 values, enough since the products
have degree <= 4). Their gcd over L is a constant (`content ... degree 0`), so at every finite nu and every pair
the system has rank 4 and the cofactor vector spans its solutions: u2(nu) is the only candidate. The minors of the
six words then have degree <= 9 (interpolated from 10 values, checked at 2 more); their gcd G2 has degree 8 and
the code asserts G2 = g h^2 with g (degree 4), h (degree 2) squarefree and coprime. The candidate nu are the roots
of g h; the runs `B2g` and `B2h` treat the two factors separately, which together give the roots of g h.

### 2.5 Points at infinity and over-coverage [P, R]

- mu = infinity in B1 is a genuine point of P^1 and is tested (not a candidate).
- w = infinity (A') and nu = infinity (B2) are not needed: w = c_12 and nu = c_11 are nodes, hence finite. The code
  covers them anyway (A': not reached, the quadratic has degree 2; B2: the limit system has a 1-dimensional
  solution space whose u2 is not a candidate). If that space had dimension >= 2, the code would test only basis
  vectors (incomplete), but the branch is unreached and unnecessary.
- The conditions imposed are necessary, not sufficient, so the candidate sets may be larger than the set of
  genuine halves; this is harmless for an exclusion.
- y = infinity in testB is not needed (x' is a finite node) and is not reached (Section 3.4).

## 3. Item 2: the tests in `p4lib.py`

### 3.1 testA [P, R]

A right end of type A has U' = <J v0', (t-w') v0'> ([N3], Section 4; [N5], Section 6, [Q]). If U' is not inside
t^2P (first rref pivot in the t-column), U' cap t^2P is a line; it contains J v0' (nonzero, in t^2P), so the second
rref row e spans it and v0' is proportional to e'. Then (t-w')v0' lies in U' and in <v0', tv0'>, so
dim(U' + <v0', tv0'>) <= 3: a necessary condition. The index shift of the derivative (`[(i+1) e_i][1:]`) was
checked. If U' lies in t^2P the test returns a string (undecided); this never happens for P4.

### 3.2 testP [P, R]

A right P4 end has its own row w*_R in its U', which is our U; in the left variable w*_R is proportional to
K/(t - (1 - Y_R)) with Y_R a root of K/t ([N5], Section 6, [Q]). The roots of K/t are closed under Y -> 1 - Y
(asserted in `setup`, K(1 - Y) = 0 at the generic root), so it suffices to ask whether K/(t - Y2) is in U for some
root Y2 of K/t. Code: the coefficients of g(Y2) = K/(t - Y2) are polynomials in Y2 (synthetic division, checked);
their residuals modulo U (reduction against the rref of U, unit pivots) vanish at Y2 iff g(Y2) is in U; a common
root of K/t and all residuals exists iff their gcd is not constant. Correct.

### 3.3 testB [P, R]

[N3], Lemma 1: for a right end of type B, y = x~ = 1 - x' is a root of q(y) = det[(t-y)u1, (t-y)u2, Ju1, Ju2, K]
in coordinates of U_7 (dimension 5). Lemma 2: if the kernel of these five vectors is a line,
a(t-y)u_s + bJu_p = kK with u_s, u_p != 0, then (i) u_s, u_p independent: u_p, Ju_s, K, Ju_p, tu_p dependent;
(ii) parallel: Jw, u_s, K, Ju_s dependent for every w in U.
Code: the inclusions U + tU + JU + <K> in U_7 are asserted; q is computed from its values at y = 0, 1, -1 (checked
at 2); at a root, the kernel a of the five vectors gives u_s = a0 u1 + a1 u2, u_p = a2 u1 + a3 u2, so that
(t-y)u_s + Ju_p + a4 K = 0, as in the lemma; the independent branch tests rank(u_p, Ju_s, K, Ju_p, tu_p) <= 4 and
the parallel branch rank(Jw, u_s, K, Ju_s) <= 3 for w = u1, u2. For (ii) the basis suffices [P]: if u_s, K, Ju_s
are independent, the condition says Jw is in their span, which is linear in w; otherwise it holds for every w.
EXAMINE is returned where the lemma does not apply: q identically 0, kernel of dimension > 1, u_s = 0 or u_p = 0.
The quadratic is homogenized correctly for y = infinity (rows u1, u2).

Re-derivation [P] of what the lemmas need here. Lemma 2 (i) for x' != z': in S (stages 13..15 of the right half,
basis G, e*, F with Je* = G, JG = JF = 0, nodes x~, x~, z~) the kernel of U_7 -> S is 2-dimensional and contains K
and Jw (w in U with image in <G, F>); (t - z~)w and Ju_* (u_* with image in <G, e*>) are both multiples of G in S,
so a combination of them lies in <K, Jw>, a nontrivial relation among u_p, tu_p, Ju_s, K, Ju_p in every case.
If x' = z', (t - x~) kills S, so (t-x~)u1, (t-x~)u2, Jw and K all lie in the 2-dimensional kernel and the five
vectors have a kernel of dimension >= 2: the code returns EXAMINE there. So whenever testB returns a verdict, the
case x' != z' of the proof applies. Lemma 2 (ii) as in [N3]. Lemma 1 and the facts on S (A of rank 1 on S, the
kernel of dimension 2, U mapping injectively) are [Q] ([N3], Sections 1, 2; [N5], Section 8; item 18 of
`../order14_lower_closed/CHECK.md`).

### 3.4 An unreached gap in testB

If the quadratic has only a constant term (`len(qd) == 1`), the code tests y = infinity only and does not check
that this constant d0 is a unit; at points where d0 = 0 the quadratic would vanish identically (EXAMINE) and the
verdict "fails" would be wrong there. This branch is never reached for P4: in an instrumented rerun (Section 5.2)
every call of testB went to the branch "leading coefficient a unit, discriminant a unit" [X]. Suggested fix: invert
qd[0] in that branch (`R.inv(qd[0])`), as is done for qd[2] and the discriminant.

## 4. Item 3: dynamic evaluation (`exring.py`)

### 4.1 The argument [P]

Let R be a finite Q-algebra built as a tower Q -> Q[y]/(m_1) -> ... -> B[x]/(m), each m monic over the previous
ring and squarefree at every point of it. Then R is reduced (a product of number fields), and its points are the
sequences (point of B, root of the image of m). For a point phi:
1. phi(0) = 0 and phi(u) != 0 for a unit u. `iszero` tests the exact zero element; `inv` succeeds only for units.
2. `rref` takes a pivot only if it is a unit and skips a column only if all remaining entries are exactly 0;
   eliminations are ring operations. So phi maps the whole computation to a valid rref computation over Qbar with
   the same pivot columns; by uniqueness of the reduced echelon form, phi(rref(M)) = rref(phi(M)). Ranks, kernels
   (`null`), `perp`, `in_span` (when it returns True) are therefore the same at every point.
3. `det` is a polynomial (Laplace expansion), so it commutes with phi.
4. `pxgcd`/`pgcd`: every divisor's leading coefficient is inverted (so it is a unit), and every remainder that is
   not exactly 0 becomes a divisor. So phi preserves all degrees of the remainder sequence, which maps to the
   remainder sequence of the images; phi(gcd) = gcd of the images. In testP, gcd = 1 therefore means: no common
   root at any point.
5. `split_eval`: a nonzero non-unit a of R = B[x]/(m) gives g = gcd(a, m) (monic, nontrivial, computed by 4),
   m = g h exactly (asserted). Since m is squarefree at every point, g and h have no common root at any point, so
   (g, h) = (1) in B[x] and R = B[x]/(g) x B[x]/(h); the points of R are the disjoint union of the points of the two
   factors, which are again squarefree. Zero divisors of a lower level are passed up to the split_eval of that level.
6. The verdicts: testA "False" is a computed rank 4 (> 3); testB "False" (independent branch) is a computed kernel of
   dimension 1, u_s and u_p each with a unit coordinate, rank(u_s, u_p) = 2 and rank 5 of the five vectors; testP
   "False" is gcd 1. By 1-5 each holds at every point of the final ring, and the final rings together have exactly
   the points of the case (degrees add up to 48, 72, 144).
`Ext.isunit` returns False also when the inversion meets a zero divisor of a lower level, even if the element is a
unit (test 3 below). This is conservative: `rref` then calls `inv` on a candidate, which raises the lower-level
zero divisor and the lower ring is split. No decision is taken on a "False" from isunit alone.

Squarefreeness is a real precondition (test 7 below: in Q[x]/(x^2) the split rule counts x = 0 twice). In
`p4run.py` every modulus is squarefree at every point: the quartic and K/t (squarefree over Q); the parameter
polynomials (`sqfree_monic` = G / gcd(G, G'), which is the radical in characteristic 0, for A' and B1; g, h asserted
squarefree for B2); the quadratic of testB (discriminant a unit); and the factors of a split of a squarefree modulus.
So **"the verdict holds at every point" follows** [P].

### 4.2 Tests on small examples [X] (`test_exring.py`, `logs/test_exring.txt`)

Each test compares the exring result per final component with a separate computation at every point.
1. Q[x]/((x-1)(x-2)(x-3)(x+1)): 60 random matrices with entries made to vanish at some points; pivots, rref and
   kernel at each of the 4 points compared with sympy over Q. 38 needed a split; 0 differences.
2. Two levels, Q[s]/((s-1)(s-2)) and y^2 - s^2 over it: four matrices with rank drops at some of the 4 points
   (zero divisors at both levels); ranks per point correct.
3. A unit whose inversion meets a lower-level zero divisor (s y + 1 in B[y]/(y^2 - 2), B = Q[s]/(s(s-1))):
   isunit says False, inv raises the zero divisor of B, the nested split gives rank 1 on all 4 points.
4. gcd over Q[x]/((x-1)(x-2)(x-3)) of polynomials whose gcd degree differs between points (the testP mechanism):
   degrees per point 1, 0, 1 as expected.
5. Irrational points: Q[s]/(s^2 - 2), then (y - s)(y^2 - 3) over it (6 points), 40 random matrices; ranks per
   component compared with numerical ranks at the 6 points (50 digits). 31 needed a split; 0 differences.
6. `p4lib.testA` on a plane that is a planted type-A plane at x = 1 and generic at x = 2, in Q[x]/((x-1)(x-2)):
   True at x = 1, False at x = 2 (split found by testA itself).
7. Q[x]/(x^2) (not squarefree): rank of [[x]] is reported on two components of degree 1 (x = 0 counted twice), which
   shows the precondition.
Result: 0 failures.

## 5. Item 4: reruns and controls

### 5.1 Reruns of the author's scripts [X] (copies on the workstation, python-flint 0.9.0, sympy 1.14)

| run | result | compared with the author's log |
|---|---|---|
| `p4run.py exact A,B1` | A' 48, B1 24 + 48 (split 3 = 1 + 2); all tests fail; 12.5 min, 71 MB | identical (time stamps aside) |
| `p4run.py exact B2h` | 48 points; all fail; 3 min, 51 MB | identical |
| `p4run.py exact B2g` | 96 points (no split; the quadratic of testB irreducible over the component, "independent x2"); all fail; 2 h 34 min, 341 MB | identical |
| `p4run.py prime 1012993`, `prime 3000929` | 48 + 72 + 144 at each prime, all fail, independent branch | identical except one message line per pair (below) |
| `orbit24.py` | as in Section 2.1 | identical |
| `p4run.py exact none polys.pkl`, `norms.py` | norms of degree 48 (irreducible), 72 (48 + 4 x 6), 192 (96 + 2 x 48) | identical |
| `controls.py` (66 files of genuine halves) | testA 50/50 planted, 0/50 random; testP 10/10, 0/10; testB recognizes 2,849 of 2,877 genuine type-B halves, 28 EXAMINE (u = 0) at one root and False at the other, none rejected | identical |

The author's prime logs contain "(not squarefree: removing a factor of degree 2)" where the current `p4run.py`
prints "B2: G2 = g h^2 with deg g = 4, deg h = 2 (coprime, squarefree)": they were made with an earlier version of
`p4run.py`, before the B2 double factor was handled as g h^2. Every other line agrees, in the same order.

### 5.2 Instrumented rerun [X] (`instr_run.py`, `logs/instr_*.txt`)

`instr_run.py` runs the unchanged `p4run.py` with logging wrappers around `p4lib.testB` and around the
`split_eval` that testB uses for the quadratic in y (no decision is changed). A call of that split_eval happens
only after the leading coefficient and the discriminant of the quadratic have been inverted, i.e. when the
quadratic has two distinct finite roots at every point. Exact runs: A' and B1, 4 calls of testB and 4 of the
split_eval (one call was interrupted by the zero divisor that split the mu-algebra 3 = 1 + 2, as in the log), giving
R[y]/(quadratic) = two linear factors (A', and the degree-48 part of B1) or one quadratic factor (the degree-24 part
of B1); B2h, 1 call, two linear factors. B2g: the log entry "independent x2" means a component of degree 2 over
the ring, which only this branch produces. Prime runs (both primes): 168 calls of testB, 168 of the split_eval.
So y = infinity and the branch of Section 3.4 were never used.

### 5.3 Controls: assessment

The controls are adequate for what they are meant to show. The testB control is [M] (halves over small prime
fields), but testB is the same ring-generic code that runs over L; together with test 6 of Section 4.2 and the
built-in control (testP(U') is True at every point of every case, i.e. the gcd route does detect a fit) this
covers the risk that a test can never return True. The 28 EXAMINE cases among genuine halves are halves where Lemma
2 does not apply (u_s or u_p = 0); P4 never reaches EXAMINE.

## 6. Item 5: own independent evaluation [N] (`own_numeric.py`, `logs/own_numeric.txt`)

Written from the text of [N5], Sections 5, 6 and [N3], Lemmas 1, 2, without using the author's code: mpmath,
100 digits; k solved from the six defining conditions; w* solved from B(t^i, w*) = Y^i (i = 1..7); for B1 and B2
the candidates are the roots of one maximal minor (degree 3 and 9), kept if the sixth singular value of the six
words is below 1e-50 relative; null spaces and ranks by singular values; the decisions of all three tests and of
every precondition are recorded as relative singular values (threshold 1e-50). Results over the 24 pairs:
- A' 48 points (two finite roots w per pair), B1 72 (3 per pair; mu = infinity rejected at every pair), B2 144 (per
  pair 4 simple and 2 double roots of the minor, i.e. g and h^2; the ninth root of the minor is not a candidate,
  relative sigma_6 >= 1.5e-35; the cofactor vector does not vanish; nu = infinity is not a candidate).
- testB: the quadratic has two finite roots at every point, the kernel is a line, u_s, u_p are nonzero and
  independent at all 528 roots (independent branch everywhere).
- Smallest margins of the failing tests: testA 7.7e-8, testB 1.6e-12, testP 5.2e-7. Largest value that should be
  zero: 1.6e-81 (most below 1e-88). Control testP(U') fits at all 264 points (<= 5.8e-94).
This agrees with the exact computation in every count and branch.

## 7. What is quoted [Q]

- The data of family P4 and the reduction of a gamma end to P4 and Gb ([N5], Section 5; CHECK items 13, 14 of
  `../order14_lower_closed/CHECK.md`, correct after a repair of the order of steps).
- The list of possible right ends (z' = 10 with type A or B, or P4) ([N5], Sections 4-6).
- The cut dualities and dimensions (dim U_7(s), U_6(s), W_k(s); U_7(s) = annihilator of W_6(s), U_6(s) of W_7(s))
  ([N5], Section 2, from [N1]); w* spans W_6(10) = W_6(11); b starts at stage >= 11 and Zb = 0.
- Type A: U' = <J v0', (t-w') v0'>; [N3] Lemma 1 and the structure of S used in Lemma 2 (Section 3.3).

## 8. Remarks for the author's NOTES and code (no effect on the result)

1. NOTES 3.1: state that every modulus must be squarefree at every point (precondition of the split rule), and
   where this is ensured (Section 4.1 above).
2. NOTES 1 and 3.2: w = infinity and nu = infinity are not needed (finite nodes); only mu = infinity is.
3. testB: add `R.inv(qd[0])` in the branch `len(qd) == 1` (Section 3.4); unreached here.
4. B2 at nu = infinity: with a solution space of dimension >= 2 only basis vectors are tested; unreached and not
   needed.
5. The prime logs come from the version of `p4run.py` before the g h^2 handling of B2 (Section 5.1); say so in the
   NOTES, as is done for `exact_firstversion.txt`.
6. `Ext.isunit` is conservative (Section 4.1); a comment in the code would help a reader.

## 9. Files and reproduction

- `run_reruns.sh COPYDIR HALVESDIR PYTHON`: all runs below, in order (author's scripts on a copy, then own scripts).
- `test_exring.py AUTHORDIR` (python-flint, sympy, mpmath): tests of Section 4.2; output `logs/test_exring.txt`.
- `own_numeric.py` (mpmath only): Section 6; output `logs/own_numeric.txt` (76 s on one core).
- `instr_run.py AUTHORDIR exact A,B1` (and `exact B2h`, `prime 1012993`): Section 5.2; outputs `logs/instr_*.txt`.
- `logs/rerun_*`: reruns of the author's scripts on an unchanged copy (`p4run.py exact A,B1`, `exact B2h`,
  `exact B2g`, `prime 1012993`, `prime 3000929`, `orbit24.py`, `exact none polys.pkl` + `norms.py polys.pkl`,
  `controls.py HALVESDIR` with the checker's `halves.py` and its 66 files `tmp/halves_*.json`); `*.time`: run
  time and peak memory.
- `src_manifest.sha256`: the author's files checked.
