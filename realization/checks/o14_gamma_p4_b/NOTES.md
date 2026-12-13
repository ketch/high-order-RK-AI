# Checker B (independent recomputation): the gamma family P4 fits no right end, over Q

Date: 2026-12-13. Checks `../../one_more/order14_gamma_p4/NOTES.md` [G] (one author), which replaces the two-prime
[M] status of item 16 of `../order14_lower_closed/CHECK.md`. Own code; the author's scripts were run only at the
end, as a cross-check (Section 5). Verdict and what was not checked: `CHECK.md`.

Labels: [P] argued here by hand; [X] exact computation over Q or in a number field (no prime); [M] modulo a prime
only; [Q] quoted, not rechecked (location given). Notation of [N5] = `../../one_more/order14_proof5/NOTES.md`,
Section 1, and [N3] = `../../one_more/order14_proof3/NOTES.md`: V_j = tP_{j-1}, J = integration from 0, t =
multiplication by t, B(f,g) = int_0^1 f(1-t) g(t) dt, K = t - 27t^2 + 225t^3 - 825t^4 + 1485t^5 - 1287t^6 + 429t^7,
U = U_6(12), U_7 = U_7(12) (left end), U' = W_6(12) (the right end's U, in the reflected variable), w* = the
element of V_6 with B(f, w*) = f(Y) for f in V_7. L = Q(y, Y). A "component" is an irreducible factor g over L of a
parameter polynomial, with field F = L[x]/(g); its points are the [F:Q] embeddings of F into the algebraic closure.

## 1. Result

**[X, given Q] All 264 candidate planes of P4 (A' 48, B1 72, B2 144) fail testA, testB and testP of [N5],
Section 6, over the algebraic closure of Q.**

| case | parameter polynomial over L | components (degree over L: points) | testA | testB | testP | control: w* in U' found by testP |
|---|---|---|---|---|---|---|
| A' | e0 + e1 w + e3 w^2, e3 != 0 | 2: 48 | fails (rank 4) | fails | fails | yes |
| B1 | gcd of the 7 minors, degree 3; mu = infinity: dim(U'+tU'+JU') = 6 | 1: 24, 2: 48 | fails (rank 4) | fails | fails | yes |
| B2 | gcd of the 7 minors, degree 8 = g h^2; cofactor content constant; nu = infinity: dim 6 | h (2): 48, g (4): 96 | fails (rank 4) | fails | fails | yes |

At every component dim(U'+tU'+JU') = 5 and K lies in it, so dim U = 2; U' never lies in t^2P (testA never needs
EXAMINE); the quadratic of testB has degree exactly 2. In A', J(t-w)b lies in U_7.
The components are irreducible over L (norm to Q irreducible), so the 264 points form five Galois orbits
(48; 24, 48; 48, 96), as in [G], Section 3.4. Logs: `logs/final_A.txt`, `logs/final_B1.txt`, `logs/final_B2.txt`.

## 2. Construction (own derivation; [Q] where marked)

- **Left end [X]** (`left_end.py`, sympy, `logs/left_end.txt`). Opening II in the unit variable s, q = s(s-1)(s-1/2)(s-k),
  V = <Jq, (s-y)q>, and int_0^y g = 0 for g in V + sV + JV ([N5], Section 5, first bullet of "II, k not a root of the
  cubic" [Q]). A lex Groebner basis of the six equations, saturated by y (y = 0 excluded), is
  {7k + 8y^3 - 36y^2 + 49y - 21, 8y^4 - 48y^3 + 109y^2 - 105y + 35}; [N5]'s form of k agrees modulo the quartic.
- **The field L [X]** (`p4b.gp`, `setupL`). rnfequation of K/t over Q(y), then polredbest: a monic T24 of degree 24,
  irreducible over Q (PARI `polisirreducible`), with y, Y in Q[th]/(T24), f4(y) = 0, (K/t)(Y) = 0. Since
  [Q(y,Y):Q] = 24 = 4 * 6, the 24 embeddings of L are exactly the 24 pairs (y, Y) (one Galois orbit).
- **P4 data in L [X]** (`setupP4`): c = Y/y, b = (t-Y) q(t/c); the six P4 conditions hold in the unscaled variable; K
  annihilates V_6; w* exists, is proportional to K/(t-(1-Y)), and (K/t)(1-Y) = 0.
- **Candidate planes** (`caseA`, `caseB1`, `caseB2`; conditions from [N5], Section 6 [Q], each rederived as a necessary
  condition [P] from: b starts at stage 11 or later, Zb = 0, w* in U', U_6(s), U_7(s) closed under t and J into
  U_7(s), and A^2 b vanishing on 1..12):
  - A' (b_11 = 0): K = (e0 + e1t + e3t^2)b + (e2 + e4t)Jb + e5J^2b is solved exactly (the six vectors have rank 6);
    w is a root of e0 + e1w + e3w^2; U = <Jb, (t-w)b>, U_7 = <Jb, tJb, J^2b, (t-w)b, t(t-w)b, K> (rank 5 checked),
    U' = annihilator of U_7 in V_6 (dimension 2 checked).
  - B1 (Jb in U): the annihilator of Jb, tJb, J^2b in V_6 has dimension 3 and contains w*; u2 = Sa + mu Sb with
    <w*, Sa, Sb> that annihilator, so mu in P^1 runs over all planes <w*, u2> in it. Condition dim(U'+tU'+JU') <= 5:
    the seven 6x6 minors (degree <= 3 in mu); their gcd over L has degree 3. At mu = infinity the rank is 6.
  - B2 ((t-nu)b in U): u2 in the kernel of the 5x6 matrix of the functionals B(., f) for f = (t-nu)b, t(t-nu)b,
    J(t-nu)b, J^2b and the normalization B(., t) (B(w*, t) = Y != 0), taken as its cofactor vector (degree 3 in nu).
    The gcd over L of the six cofactors is constant, so for every finite nu the cofactor vector is nonzero, the 4x6
    matrix has rank 4 and U' = <w*, u2(nu)> is the only plane [P]. The gcd of the seven 6x6 minors has degree 8.
    At nu = infinity (vectors b, tb, Jb, J^2b) U' has dimension 2 and dim(U'+tU'+JU') = 6.
  - In B1, B2: U = annihilator of U'+tU'+JU' in V_6, U_7 = annihilator of U' in V_7 (dimensions checked at each
    component; a point with dim U != 2 would have no candidate, since the right U_7 contains U'+tU'+JU'+<K>).
  The planes are only necessary conditions; extra candidates are harmless for an exclusion.

## 3. Exclusion: computation in number fields, not dynamic evaluation [X]

Each parameter polynomial G is factored over L with PARI `nffactor`; the product of the factors is checked to equal G.
For each factor g of degree d >= 2, irreducibility over L is checked independently: the norm Res_th(T24, g) is
squarefree and irreducible over Q (if g = g1 g2 over L, the norm would factor). So F = L[x]/(g) is a field of degree
24d. All linear algebra is done in F with PARI (exact polmod arithmetic). Every embedding sigma of F into the
algebraic closure is an injective ring homomorphism, so a rank, a nonzero element or a nonzero resultant computed in F
is the same at every one of its 24d points [P]. No prime is used anywhere.

The tests (`p4b.gp`), with the certificate that decides "fails":
- **testA** (right type A, U' = <Jv0', (t-w')v0'>): if U' is not inside t^2P (checked), U' cap t^2P is a line <g> and
  v0' = g'; fit needs rank(U', v0', t v0') <= 3. Certificate: rank 4 in F. (If U' were inside t^2P the test returns
  EXAMINE; this never happens for P4.)
- **testB** ([N3], Lemmas 1, 2 [Q]): M(x) = [(t-x)u1, (t-x)u2, Ju1, Ju2, K] in coordinates of U_7 (projection to 5
  coordinates on which U_7 projects bijectively; all seven vectors u_i, tu_i, Ju_i, K are checked to lie in U_7),
  quad(x) = det M(x). a(x) = adj(M(x)) s for a random integer vector s (adj by cofactors, M adj = quad I checked);
  u_s = a1 u1 + a2 u2, u_p = a3 u1 + a4 u2; D(x) = a random integer combination of the 21 5x5 minors of
  [u_p, J u_s, K, J u_p, t u_p]. Certificate: quad has degree 2 and Res_x(quad, D) != 0 in F.
  Why this excludes a type-B partner [P]: at a root r, D(r) != 0 makes the five vectors independent, so a(r) != 0,
  hence rank M(r) = 4 and the kernel is the line <a(r)>; u_s, u_p are nonzero and independent (otherwise J u_s, J u_p
  or u_p would make the five vectors dependent), so Lemma 2 (i) applies and requires them to be dependent. By Lemma 1
  the node x~ of a right type-B end is a root. This covers the branches "parallel" and "degenerate" of [G] as well:
  in all of them the five vectors are dependent, so they can never yield the certificate.
- **testP** (right end in P4): K/(t-Y2) in U for a root Y2 of K/t. With P(x) = t((K/t)(t) - (K/t)(x))/(t-x), which
  equals K/(t-Y2) at x = Y2 (checked in Q[Y2]/(K/t)), D(x) = random combination of the 3x3 minors of [u1, u2, P(x)].
  Certificate: Res_x(K/t, D) != 0 in F.
- **Control at every component:** testP applied to U' (which contains w*, the row of the left P4 half itself) must and
  does fit: gcd(K/t, minors) has degree 1 (the root 1-Y).

Run times on one core (`/usr/bin/time -v`): A' 2.8 min, B1 5.6 min, B2 61 min (component h 4.5 min, component g of
degree 4 about 55 min); peak resident memory 85, 115 and 274 MB.
An attempt to redo the component g in an absolute field of degree 96 (`runabs` in `p4b.gp`, `run.py setup B2abs`)
was stopped by hand after 42 minutes in the change of variables (3.4 GB); it gave no result and is not used
(`logs/final_B2abs.txt`).

## 4. Controls

- **testA [X]**: 50 of 50 planted planes <Jv, (t-w)v> over Q fit; 50 of 50 random planes fail (`logs/controls.txt`).
- **testP [X]**: 10 of 10 planted planes <K/(t-Y2), r> over Q(Y2) fit; 10 of 10 random planes over Q fail.
- **testB on genuine type-B halves [M]**: 886 halves (states Ia 262, Ib 218, IIa 231, IIb 175; q = 19, 23, 29, 31, 37,
  41, 43, 47, 53), built over F_q by the first checker's `../order14_lower_closed/halves.py` (unchanged; all
  dimensions verified from the words of length <= 7), put at the right end (left data: U = annihilator of the half's
  U_7(12) in V_6, U_7 = annihilator of its U_6(12) in V_7). **None is rejected** by testB (no certificate in any case),
  as Lemmas 1, 2 require. `logs/controls.txt`, `logs/halves_gen.txt`.
- **Genuine type-A halves [M]** (`ctl_typeA.py`, same builder, the halves with dim U_5(11) = 1, q = 19 to 67): 53
  halves; testA fits for 50, and returns EXAMINE (U' inside t^2P, i.e. v0 in t^2P) for 3; it never fails. testB
  rejects the left data of those 3 and gives no certificate for the other 50; so testB can reject data that come
  from genuine halves (a weak negative control; no expectation is attached to type-A halves). `logs/controls_typeA.txt`.
- No random negative control for testB, as in [G]: a random plane does not satisfy U + tU + JU + K inside a 5-dimensional U_7.

## 5. Cross-check with the author's code (run last)

`cmp_author.py` (`logs/cmp_author.txt`): the author's `p4run.py exact none polys.pkl` was run and the norms to Q of
the author's parameter polynomials were compared with this checker's (`norms_b.py`, `logs/norms_b.txt`):
- A' (w = c_12) and B2 (nu = c_11 = c_12) are intrinsic parameters: **the norms are identical** polynomials of degree
  48 and 192 (primitive, positive leading coefficient) [X].
- B1: mu depends on the choice of basis; the norms differ, as expected, with the same factorization pattern
  (48^1 6^4) [X].
The factorization patterns (A' 48; B1 48 * 6^4; B2 96 * 48^2) agree with [G], Section 3.4.

## 6. Files and how to reproduce

Needs PARI/GP through cypari2 (pip `cypari2`, which bundles PARI), sympy for `left_end.py`; python-flint only for
the author's scripts.
- `left_end.py`: the quartic and k from the six P4 conditions (sympy, a few seconds).
- `p4b.gp`: all of the computation (field L, P4 data, planes, tests, components, controls).
- `run.py CASES` (CASES among A, B1, B2): the exact runs; `logs/final_*.txt` (with `/usr/bin/time -v`).
  `logs/exact_*.txt` are first runs of the same code without the check that the factors multiply back to G and
  without the functions appended at the end of `p4b.gp` (controls, `runabs`, `mapu`); their results are the same.
- `controls.py HALVESDIR`, `ctl_typeA.py HALVESDIR q1,q2,...`: controls; HALVESDIR holds a copy of
  `../order14_lower_closed/halves.py` and its output `tmp/halves_<state>_<q>.json` (`python3 halves.py q Ia,Ib,IIa,IIb`
  for the primes listed above).
- `norms_b.py OUTDIR`: norms of the parameter polynomials and their factorizations over Q.
- `cmp_author.py polys.pkl NORMDIR`: comparison with the author's polynomials.
