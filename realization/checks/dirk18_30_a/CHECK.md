# Check A of `realization/dirk/order18_30/NOTES.md` (DIRK order 18 with 30 stages: partial results)

Date: 2026-12-11. Independent checker A (one AI agent). Focus: the proofs, line by line. I did not read the other
checker's folder. Line numbers refer to the note as read on 2026-12-11 (311 lines).
Labels: [P] checked by hand here; [X] exact computation here; [N] numerical here; [Q] quoted (location given);
[H] judgment.

Sources compared: [D] = `realization/dirk/lower/NOTES.md` (Lemmas 1-4, B, E, Theorem 10); [L2] =
`realization/dirk/lower2/NOTES.md` (Theorem 2, Lemma 3, Section 5, Proposition 8); `realization/checks/dirk_lower2b/bounds2b.py`;
[16b] = `realization/one_more/order16_29b/NOTES.md` (the explicit ERK(16,29) proof, FINDINGS 151); [SP] =
`writeup/proof/short_proofs.tex`; `realization/zhang_review/DIRK.md`; FINDINGS 58, 70, 75, 76, 81, 93, 94, 167.

## Verdicts

| section | verdict |
|---|---|
| A (type O at both ends of minimal DIRKs) | **holds with corrections**: the counts are right [X]; the conclusion needs two qualifications (the field, and at p = 16 the difference between the minimum for linear problems and for classical order), and the remark at lines 62-64 claims more than is proved (c_1 = 0 "after reordering") |
| 1 (what 30 stages force) | **holds** (minor corrections: the log of `k9.py`, one sentence about explicit methods) |
| 2 (tools for DIRK tableaux) | **holds** (minor corrections: the range of (Mo), two citations inside Lemma 3_D, the scope of the negative control) |
| 3, 4 (open work) | **labeled as open, with corrections**: four statements are worded as facts but rest on [M] samples or are judgments |

The status line of the note (30 stages at order 18 is NOT excluded) is correct; nothing in the note claims the exclusion.

## Section A

**The counts [X].** `counts_check.py` (log `logs/counts_check.log`) recomputes OO, ON, NN for p = 6..22 directly
from the quoted dimension bounds, without `bounds2b.py`: type O d_k >= 2k-7 (k >= 6), d_3,d_4,d_5 >= 1,2,3 ([D] Lemma E);
type N d_5 >= 5, d_k >= 2k-5 (k >= 6) ([L2] Theorem 2, p >= 12); and the table in the proof of [D] Theorem 10
(even p: OO = q+1+d_q+dh_(q-1), ON = q+1+d_q(O)+dh_(q-1)(N), NN = q+d_q+dh_(q-1); odd p: OO with "+1", ON and NN
without). All values at p = 12..22 agree with `logs/typeN_bounds.log`. For p < 12 Theorem 10 (d_k >= k-2 for O,
k-1 for N) gives 3q-4, 3q-3, 3q-3 at even p >= 6 and 3q-2, 3q-2, 3q-1 at odd p, as the note says. Closed forms
(p >= 14 even, p >= 13 odd): OO = 5q-15, ON = 5q-13, NN = 5q-12 (p = 2q); 5q-12, 5q-11, 5q-9 (p = 2q+1). At p = 12
the ON value 17 uses d_5 >= 5 in type N ([L2] Theorem 2); with only [D] (d_5 >= 4) it would be 16, which is still > 15.

**The type definitions [P].** Lines 29-33 agree with [D] Lemma 2: an origin row u (uA = 0, uC = 0) is supported on
stages with c_i = 0, and its last stage l has a_ll = 0; T = identity with row l replaced by u is lower triangular,
commutes with C, makes row l of A zero, and stage l can then be moved to the front. "For c = A1 and c_1 = 0 the first
row of A is 0" is right (A lower triangular, so row 1 is (a_11, 0, ..., 0) and a_11 = c_1).

**The logic [P].** [D] Lemma 1 gives the spanning of the words only for a tableau with the fewest stages among DIRK
tableaux *for linear problems* over the given field; all counts ([D] Lemmas 3, 4, E, Theorem 10; [L2] Theorem 2) use it.
If such a tableau had an end of type N, then n >= min(ON, NN) > (stages of a known method) >= n. This is correct, with
two qualifications that the note does not state:
1. *The field.* The counts hold over every field of characteristic 0, but "minimal" depends on the field, and the
   known methods are real (Zhang's at p = 10, 12, 13 have coefficients in number fields of large degree; FINDINGS 70,
   75, 81 are real algebraic). At p = 10 rational methods need 12 stages [Q, `dirk/LEADS.md` footnote (*), and [D]
   line 97], which equals the type-N count 3q-3 = 12; so over Q nothing follows at p = 10. The statement holds over R
   (and over any field of characteristic 0 that contains the coefficients of the quoted methods, e.g. C or the real
   algebraic numbers).
2. *Linear minimum versus classical minimum.* For a method of classical order p with the fewest stages among
   *classical* methods, [D] Lemma 1 is available only if this number equals the minimum for linear problems (or if the
   words of its linear tableau span on both sides). At p = 6, 8, 10, 12, 13, 14, 15 the known classical methods attain
   the linear lower bound, so both minima are equal and the conclusion holds for classical methods too. **At p = 16 it
   does not follow for classical methods**: the linear minimum is 25 or 26, and 25-stage tableaux for linear problems
   exist numerically (FINDINGS 76; [L2] Section 6), while the classical minimum is 25 or 26 (FINDINGS 81). If it is 26,
   a 26-stage classical method of order 16 need not be minimal for linear problems, its linear words need not span,
   and the count does not apply to it (the reduced tableau of Lemma 1 has fewer stages, and its end types need not be
   those of the method). So at p = 16 the statement
   is proved for tableaux with the fewest stages for linear problems, and for classical methods only if the classical
   minimum is 25 (or for a method whose linear words span on both sides). The same remark applies to the p = 18
   bullet ("If the minimum is 30 or 31"): for 31 it holds for the linear minimum, not automatically for the classical
   one. Section 1 uses only the case of 30 stages, where 30 is the lower bound, so every 30-stage tableau is minimal
   and Section 1 is not affected.

**What Section A proves (precise statement) [P, given the quoted lemmas and methods].** *Let p be in {6, 8, 10, 12,
13, 14, 15, 16} and K = R (or a field of characteristic 0 containing the coefficients of the quoted methods). Every
DIRK tableau over K that has order p for linear problems y' = M(t)y and the fewest stages among such tableaux has an
origin row at both ends: a row u != 0 with uA = 0, uC = 0, and a column x != 0 with Ax = 0, Cx = x. For p <= 15 this
applies to every classical DIRK method of order p with the fewest stages.* Also: at p = 17 a minimal tableau with 28
stages and at p = 18 one with 30 stages has type O at both ends (over every field of characteristic 0, since these
are the lower bounds).

**Does Section A prove c_1 = a_11 = 0?** No. Type O gives a stage l with c_l = a_ll = 0, whose row of A is a combination
of the rows of the other stages in the support of u (all with node 0); it need not be a zero row.
`identities.py` (6) [X] checks the example of `zhang_review/DIRK.md`: A = [[1/3,0,0],[1,-1,0],[2,-2,0]], c = A1 =
(1/3, 0, 0), u = (0,-2,1): uA = uC = 0, no row of A is zero, and the only order of the stages that keeps A lower
triangular is the given one, whose first row is not zero. A zero first row is obtained only after the change of basis
of [D] Lemma 2, which preserves the conditions for linear problems but not those for nonlinear problems.

Sentences of the note about c_1 = 0:
- Line 31 ("After a lower triangular change of basis ... a_11 = c_1 = 0 and the first row of A is 0"): correct, since
  qualified.
- Line 60 ("optimal DIRK methods have an explicit first stage (after the change of basis of Lemma 2)"): correct as
  qualified, but it should say that this is a statement about an equivalent tableau for linear problems.
- **Lines 62-63 ("... which after reordering is c_1 = 0"): not proved, and false as a general statement about
  reordering** (the example above). This is the sentence flagged by `zhang_review/DIRK.md`.
- Line 64 ([Q] all stored record DIRK methods have a_11 = c_1 = 0 at stage 1): confirmed for our stored methods of
  orders 14-18 [N] (`stored_ends.py`, `logs/stored_ends.log`: first row exactly 0, a_ss = 0, c_s = 1 to 1e-56, and
  stage 1 is the only stage with c_i = a_ii = 0, so the origin row is e_1 there).
- Proposition 1(a) (line 76): qualified by "After the changes of basis of [D], Lemma 2"; correct.

Proposed wording for lines 60-64:
> So the statement "every optimal DIRK method has an origin row at both ends" is proved for p in {6, 8, 10, 12, ..., 16}
> over R, for tableaux with the fewest stages for linear problems (for p <= 15 this includes every classical method with
> the fewest stages; at p = 16 it includes classical methods only if their minimum is 25). It is open elsewhere.
> Remark. An origin row u gives a stage l with a_ll = c_l = 0 whose row of A is a combination of rows of other stages
> with node 0; it need not be a zero row (rows (1,-1,0) and 2(1,-1,0), c = 0, u = e_3-2e_2). Only after the change of
> basis of [D], Lemma 2, which preserves the conditions for linear problems but not those for nonlinear problems, is
> the first row zero (c_1 = a_11 = 0). So Section A does not prove that a minimal DIRK method has a literally zero first
> row. All stored record DIRK methods have one, and stage 1 is their only stage with c_i = a_ii = 0 [N].

## Section 1 [P]

Checked line by line against [D] and [L2] Proposition 8 (the same statement one degree lower, checked twice).
- (a) 30 is the bound of FINDINGS 58, so the tableau is minimal and [D] Lemma 1 applies. Type N at an end: ON = 32,
  NN = 33 [X] (hand version in the proof also correct: 10+11+11 and 9+13+11). The end normalization (identity with
  column j replaced by x, j = first nonzero entry of x): S is lower triangular; c_i = 1 on supp x, so CS = SC; column
  j of S^-1AS is 0, so stage j can be moved to the end; x_1 = 0 because c_1 = 0, so rows and column 1 of S and S^-1 are
  unit vectors and stage 1 is unchanged. Correct.
- (b) n >= dim E_9 + dh_8 (E_9 orthogonal to Fh_8 since 9+8 = 17 = p-1); dim E_9 = 10+d_9 ([D] Lemma 3(a): type O,
  2*9 <= 18); Lemma E: d_9 >= 11, dh_8 >= 9. Equality forces d_9 = 11, dh_8 = 9, E_9 = Ann(Fh_8); reflection gives
  dh_9 = 11, d_8 = 9; Lemma B(i) at k = 7 (7 <= k <= p-6 = 12, k+1 <= q) gives d_7 <= 7, Lemma E d_7 >= 7; d_6 in
  {5,6} by Lemma E and Lemma 4(d). Ann(F_8) has dimension 21 and contains Eh_9 (dimension 21). Correct.
- (c) v e = omega(1) b e by induction on words (Ae = 0 and (J*omega)(1) = 0; Ce = e). Fh_8 e = 0, so e is in E_9.
  b_30 != 0 because the rows bw span. P(0) = 0 (first entry of a column of E_9 is P(0) eta_1, and e_1 = 0).
  <t^a P> = b_30 for a <= 8, so P = tQ with Q orthogonal to P_7 for the weight t(1-t). Correct. `k9_check.py` [X]
  builds K9 independently from the Jacobi polynomial P_8^(1,1)(1-2t): it equals the printed K9; <t^a K9> = 1/90 for
  a = 0..8 (and not for a = 9); all coefficients of t^1..t^9 are nonzero; gcd(K9, JK9) = t; P_9(1) = 1 for the
  Legendre polynomial used in (d); Q(0) = 1 for the polynomial Q of (KK).
  **But** the note's own log `logs/k9.log` prints "coefficients of K9 all nonzero: False", because `k9.py` tests
  `all_coeffs()`, which includes the constant term 0. The statement in the note is true; the program's test is wrong
  (correction 5).
- (d) The annihilator formula of [16b] 2.2 (with 30 in place of 29) [P]; also tested on 200 random cases modulo 101
  [X] (`identities.py` (7)). First formula from E_9 = Ann(Fh_8). Second: Ann(E_8) (dimension 12) lies in Eh_9, its rows
  have a unique weight omega of degree <= 9 orthogonal to P_8, a multiple of the Legendre polynomial of degree 9,
  nonzero at 1; the entry at stage 30 is omega(1) b_30, so the rows vanishing at 30 are exactly Fh_9 (dimension 11),
  and for s <= 29 the rows vanishing after s lie in Fh_9. Third and fourth formulas: dim Eh_7 = 15, dim Eh_6 = 7+dh_6.
  Correct.
- "What is different" (lines 115-119): "(ii) ... explicit methods have d_5 = 5 always ([SP], cor:surplus)" is wrong as
  written: cor:surplus states d_5 >= 5 (`short_proofs.tex`, line 835). d_5 = 5 holds for explicit methods of order 16
  with 29 stages ([16b] 2.1). The intended contrast (DIRK allows d_6 = 6 at 30 stages, the explicit case has d_5 = 5
  at 29 stages) is correct (correction 6).

## Section 2 [P]

- (R): L = r(A-ka), M = r(C-y) are orthogonal to F_(k-1) (A F_(k-1), C F_(k-1) in F_k), end before m, act as stated.
  nu-formulas correct.
- (Z): identity checked symbolically for a general 5x5 lower triangular A with any diagonal [X] (`identities.py` (1));
  entry at stage m is a_mm^2 r_m; Z is lower triangular with diagonal a_ii^2 [X] (2). For ka = 0 it is (Z) of [16b].
- (X)(i) is [L2] Lemma 3 (rows of V_(j+2) with X_j(m) = 0) [Q, checked]. (X)(ii): Zx in F_(k+2), vanishes on 1..s-1,
  (Zx)_s = a_ss^2 x_s. Correct. (The restriction k <= 7 is not needed for the argument.)
- (K0) = [D] Lemma 4(b) for type O (F_3). (Fa): r(A-a_m'm'), r(C-c_m') act as 0 on T_(k-1) because Jf, tf, f lie in
  T_k; they lie in R_(k-1)(m'-1), a subspace of the faithful R_(k-1)(m-1); so rA = a r, rC = c r on H, and (K0) (needs
  k >= 3) gives r = 0. Correct, and indeed simpler than the explicit version.
- (D), exchange of stages (1 < i < 29, so stage 1 and stage 30 keep their normal form): correct.
- (KK): nu_(j+1)(g) = ka nu_j(g) for j = 1..8 from gA = ka g, so g acts as f -> gamma sum_j f_j j! ka^(j-1); g(K9) = 0
  (Prop. 1(c), m <= 29) gives gamma Q(ka) = 0, and Q(0) = K9_1 = 1. Correct. As the note says, this gives (KK) of [16b]
  only where the last stage of g is explicit (then ka = a_mm = 0).
- (Mo): y = Cx, z = Cy: Cy-(la+1)Ay = -la Zx [P; exact random example in `identities.py` (4)], and the same for z with
  ZCx = 0. At the first nonzero entry i of y: c_i = (la+1)a_ii = (la+2)a_ii, so a_ii = c_i = 0, contradicting
  y_i = c_i x_i != 0. Correct. The conclusion "the polynomial of x is 0" needs uniqueness of polynomials in E_(k+1),
  so (Mo) holds for k <= 8, not only k <= 7 (this matters for Lemma 3_D, below).
- Negative control [X] (`identities.py` (5)): A = [[0,0],[1,1]], C = diag(0,2), x = (1,1): Cx = Ax = (0,2), Zx = 0,
  ZCx = (0,2) != 0, c_2 = 2a_22. Correct. It refutes the linear-algebra step of [16b]'s (Mo) for DIRK tableaux; it is
  not a tableau of order 18, and "exactly the kind of stage 2 that DIRK ends have" (line 244) rests on the [M] samples.
- Lemma 3_D: compared step by step with [16b] Lemma 3 [P].
  - The column relation gives a(C)x+b(C)Ax+gA^2x in E_(k+2) with polynomial a u''+b u'+g u, unique for k+2 <= 9.
  - Monomial case: (H) gives Cx = (l+1)Ax; (Mo) needs Zx = ZCx = 0 (hypotheses). Correct.
  - Two powers: y = Cx-(m-1)Ax has polynomial m'(m'-m)t^(m'-1) != 0 (up to the constant of u), Cy-m'Ay equals the
    relation (uses Zx = 0), Zy = ZCx-(m-1)ZAx = 0, ZCy = ZC^2x-(m-1)ZCAx = 0. Correct. Here y is in E_(k+1), so for
    k = 7 (Mo) is used with k = 8, outside its stated range k <= 7; (Mo) does hold for k = 8 (correction 7).
  - a1 != 0: s1 explicit because (ZAx)_(s1) = a_(s1,s1)^2 (Ax)_(s1) and ZAx = 0. Then (A^2x)_(s1) = 0,
    (CAx)_(s1) = h(S0+Sz), (ACx)_(s1) = z Sz, (ZCx)_(s1) = -hzSz+z^2Sz: the formulas of [16b] hold verbatim, so h = z and
    b(z) = 0. The identity for multiplying the relation by A (A a(C)x = a(C)Ax - a'(C)A^2x + 2a2 A^3x + a1 Zx +
    a2(ZCx - AZx - ZAx + CZx), A b(C)Ax = b(C)A^2x - b1 A^3x + b1 ZAx) is checked symbolically [X] (`identities.py` (3));
    it needs exactly Zx = ZAx = ZCx = 0. s2 explicit from ZA^2x = 0; for j < s2 with (Ax)_j != 0, c_j = z; then
    (ZAx)_(s2) = (z-c_(s2))(A^2x)_(s2), and the new relation at s2 gives -a'(z)(A^2x)_(s2) = 0 with a'(z) = a1+2a2z =
    a2z = -a1 != 0. Correct.
  - The note says "s1 ... is explicit by (X)(ii)" and "s2 ... explicit by (X)(ii)": what is used is only the last
    sentence of (X)(ii) ((Zy)_s = a_ss^2 y_s for y vanishing before s) with the hypotheses ZAx = 0, ZA^2x = 0; the
    hypothesis of (X)(ii) about F_(k+2) is not needed and not verified (correction 8).
  - The proof uses u = J^2f with lowest power r >= 3 in [16b] (f in V_k). In Lemma 3_D f is not required to vanish at 0;
    the steps work with r >= 2 too (a0 = 0, b0 = -(r-1)a1 != 0), so this is harmless, but f in T_k should be stated
    or the remark added (correction 9).
  - The list of the six columns that Z must kill is right; ZA^2x, ZCAx, ZC^2x lie in F_(k+4), one degree more than
    [16b] uses. That ZA^2x = 0 is really needed at s2 is supported by [L2] Section 5 item 2 [Q, `special_steps.py`
    exact]; not re-run here.

## Sections 3 and 4 (open work)

Both are presented as a map and as experiments; the open items (O1)-(O3) are stated, and "None of (O1) to (O3) is
reduced to a finite polynomial system" is honest. I found these statements worded as facts without proof:
- Section 3 table, row "CE, Theorem 2": "no analog needed and none true in the same form" rests on the [M] random
  searches of Section 4 (which are not an enumeration) and on a proof that does not yet exist (correction 10).
- Summary table, line 15: "do not transfer" should be "have not been transferred" (no proof that they cannot be);
  line 16: "(so no local obstruction at stage 14)" is a heuristic conclusion from sampling frequencies ~1/P^2 in the v0
  model, i.e. [H] based on [M] (correction 11). The same for item 5 "exist on a set of codimension two in v0".
- Lines 213-214: the illustration "node sets {1,1,0} on 15,16,17 and {0,0,1} on 16,15,14", read in the listed order,
  gives c_15 = 1 and c_15 = 0. The claim that [16b] Step 5 does not apply is right [P]: e.g. c_15 = c_16 = z,
  c_17 = 0, c_14 = 1 with z' = 1-z satisfies both multisets {z,z,0} on {15,16,17} and {1-z',1-z',1} on {14,15,16}
  (correction 12). The placement of the triples is itself [H] (conditional on DIRK analogs of Prop. 5, 9), as labeled.
- Section 4 item 4: "these ends cannot occur there" is conditional on ze'_8 <= 11 at the other end, which is (O1);
  the sentence says "if", but the conclusion should repeat the condition (minor).
- Section 4 item 1: "the generic DIRK end behaves like a special (type A) explicit end" is an interpretation of [M]
  samples; label [M]/[H].
- Section 5: "python3 k9.py [P]" means an optional prime argument, not the label [P]; confusing next to the label
  scheme (write PRIME).
The [M], [C] and [H] labels elsewhere in Sections 3-4 are appropriate. I did not rerun the C++ searches.

## Numbered corrections

1. Section A, lines 47-51 and the summary table (line 12): state the field (R, or a field of characteristic 0
   containing the coefficients of the quoted methods); over Q nothing follows at p = 10, where rational methods need
   12 = 3q-3 stages.
2. Section A: at p = 16 the conclusion is proved for tableaux with the fewest stages for linear problems; for classical
   methods only if the classical minimum is 25 (FINDINGS 81: 25 or 26; FINDINGS 76: 25-stage linear tableaux exist
   numerically), or if the method's linear words span on both sides. Same remark for "31" in the p = 18 bullet.
   For p = 6, 8, 10, 12-15 the classical and linear minima coincide, so the classical statement holds there.
3. Lines 62-63: delete "which after reordering is c_1 = 0" (unproved; a reordering does not suffice in general, see the
   example). Use the proposed wording above, and in line 60 add that the change of basis gives an equivalent tableau
   for linear problems only.
4. Summary table line 12: "[P] for p = 12..16 (and p = 6, 8, 10), given the known methods": add "over R; for classical
   methods at p = 16 only if the minimum is 25".
5. `k9.py`: the test of "all nine coefficients nonzero" includes the constant term and prints False in `logs/k9.log`;
   test the coefficients of t^1..t^9 (true, `k9_check.py`) and rerun the log.
6. Lines 118-119: "explicit methods have d_5 = 5 always ([SP], cor:surplus)" -> "cor:surplus gives d_5 >= 5 for
   explicit methods, and d_5 = 5 at order 16 with 29 stages ([16b] 2.1)".
7. (Mo): state it for k <= 8 (the proof only needs unique polynomials in E_(k+1)); Lemma 3_D applies it to
   y = Cx-(m-1)Ax in E_(k+1), which is E_8 when k = 7. (Or restrict Lemma 3_D to k <= 6, which is enough for v in E_6.)
8. Lemma 3_D: "s1 is explicit by (X)(ii)", "s2 is explicit by (X)(ii)": replace by "(ZAx)_(s1) = a_(s1,s1)^2 (Ax)_(s1)
   and ZAx = 0" and "(ZA^2x)_(s2) = a_(s2,s2)^2 (A^2x)_(s2) and ZA^2x = 0"; the F_(k+2) hypothesis of (X)(ii) is
   not what is used.
9. Lemma 3_D: say f in T_k (f(0) = 0, x_1 = 0), as in the setting of Section 2, or note that the proof works with
   lowest power r >= 2 of u = J^2 f.
10. Section 3 table, row "CE, Theorem 2": replace "no analog needed and none true in the same form" by "not known
    whether an analog is needed; the [M] samples of Section 4 suggest that generic DIRK ends with d_9 = 11 are of type A".
11. Summary table lines 15-16: "do not transfer" -> "have not been transferred"; "(so no local obstruction at stage 14)"
    -> label [H] (from [M] sampling); Section 4 item 5 "exist on a set of codimension two" -> [H].
12. Lines 213-214: replace the node-set illustration by an explicit consistent assignment, e.g. c_15 = c_16 = z,
    c_17 = 0, c_14 = 1, z' = 1-z.
13. Section 5: write `python3 k9.py [PRIME]` instead of `[P]`.

None of the corrections affects Proposition 1 or the tools of Section 2 as used for a 30-stage tableau of order 18.

## Files and how to reproduce (laptop, each a few seconds; Python 3 with sympy, mpmath)

    python3 counts_check.py      logs/counts_check.log    Section A counts, independent of bounds2b.py [X]
    python3 k9_check.py          logs/k9_check.log        K9 from the Jacobi polynomial; moments, gcd, coefficients [X]
    python3 identities.py        logs/identities.log      (Z), Z diagonal, Lemma 3 multiplication identity, (Mo) chain,
                                                          negative control, origin row example, annihilator formula [X]
    python3 realization/checks/dirk18_30_a/stored_ends.py realization/dirk/order14_nonlinear/methods/s20_p14_first.txt \
        realization/dirk/order15/methods/s23_p15_second.txt realization/dirk/order16b/methods/s26_p16_small.txt \
        realization/dirk/order17/methods/s29_p17_first.txt realization/dirk/order18b/methods/s32_p18_small.txt
                                 logs/stored_ends.log     zero first rows of stored record methods [N]
(The first three are run from this folder; `stored_ends.py` from the repository root.) No workstation jobs were run.
