# Check A of `realization/erk_dirk_map/NOTES.md` (ERK(p, s) and DIRK(p+2, s+1))

Date: 2026-12-11. Independent checker A (focus: the arguments). One AI agent; I did not coordinate with checker B.
I did not edit `realization/erk_dirk_map/`. Labels as in the note: [P] proved by hand (here: checked line by line),
[X] exact computation, [M] modulo a prime, [N] numerical, [H] heuristic, [Q] quoted.

Notation as in the note: d_k = dim F_k (columns), dh_k (rows); I^be_xi = Riemann-Liouville integral of order be at xi,
acting on V_k (polynomials of degree <= k vanishing at 0); N^g_xi(t^j) = j! xi^j / Gamma(j+g+1) = xi^(-g) I^g_xi(t^j)
(the normalized functional, entire in g, used for the symbolic checks). "Explicit opening lemma" = Lemma "Opening"
(`lem:opening`) in `writeup/proof/short_proofs.tex`, Section "The first five stages".

## Verdicts

| # | claim of the note | verdict |
|---|---|---|
| 1 | Order-8 counterexample: ERK(8,10) excluded for linear problems over every char-0 field, Zhang's real DIRK(10,11) exists, profile 0,0,0,1,2,3,5,7,8,9; hence "ERK(p,s) excluded does not imply DIRK(p+2,s+1) excluded" | **holds** (strengthened: the DIRK is now checked exactly, see A1) with corrections 1, 2 |
| 2 | Same for ERK(10,14) vs Zhang's DIRK(12,15) | **holds with corrections** (3) |
| 3 | Lemma R: xi = c_m + be a_mm | **holds with corrections** (4, 5) |
| 4 | Consequence: a_44 = 0 forces be = 0 and c_4 = c_5; the explicit opening as special case | **holds with corrections** (6, 7, 8, 9) |
| 5 | Proposition J (classification of the operator maps) | **holds** for the stated ansatz (e in {0,1}); correction 10 for the summary's wording |
| 6 | Consequence of J: "no implicit stage" | **holds with corrections** (11): as written it needs an invertible L, i.e. equal stage numbers |
| 7 | "Removing the diagonal" [N] | **holds** for Zhang's (10,11) (order 4 only), own check |
| 8 | Labels of the family statements (dimensions, smooth vs singular, one obstruction per explicit stage) | **holds with corrections** (12-16): several [N] statements are upper bounds or [H] |
| 9 | Conclusions for DIRK(18,30) | **hold** (stated with the right strength) except two overstatements (17, 18) |

## A. The counterexamples

**A1. Zhang's DIRK(10,11), exact check [X].** `exact_cat.py` reads Zhang's exact coefficient file
(`realization/moderate/dirk/data/zhang_dirk10_11.json`) as elements of the ring Q[k, r8, r9] modulo the three monic
moduli given in the file (degrees 3, 3, 2) and checks identities in that ring with exact rationals. An identity in the
ring holds at every common root of the moduli, in particular at the real root selected by the brackets (no
irreducibility is needed for this direction). Results (workstation, one core; logs `exact_cat10.log`,
`exact_trees10.log`, `exact_cat11_negative_control.log`):
- A lower triangular, c = A1 equals the stored nodes, row 1 of A zero, column 11 zero, c_1 = 0, c_11 = 1 (type O at
  both ends); a_ii = 0 exactly for i = 1, 5, 7, 11 (implicit stages 2, 3, 4, 6, 8, 9, 10, as the note says).
- All 1023 caterpillar conditions through order 10 hold exactly (25 s), and **all 1205 rooted-tree conditions through
  order 10 hold exactly** (176 s).
- Negative control: through order 11 the 1024 caterpillar conditions of order 11 all fail (the program detects
  failures).
- Real root: the three brackets of the file show sign changes, |values| about 1e-5 at both ends of each bracket
  (printed at the top of `diag_check2.log` and the `cone_*.log` files) [N]; the first modulus has rational
  coefficients and an exact sign change, so k is real [X]; r8 and r9 are real by sign changes of polynomials whose
  coefficients are computed to about 118 digits, far below the 1e-5 values [N].
So DIRK(10,11) of classical order 10 exists over the reals [X for the identities, N for the reality of the root;
the note had Q + N]. Zhang's own claim agrees.

**A2. Numerical recomputation [N]** (`zhang10_check.py`, own code, 120 digits, log `zhang10_check.log`): all trees
through order 10 to 9e-118, order 11 fails (2e-6); d = dh = 0,0,0,1,2,3,5,7,8,9 (absolute Gram eigenvalue gaps:
accepted >= 3e-10 / rejected <= 2e-117 for columns, >= 6e-16 / <= 3e-125 for rows). This is the profile claimed.

**A3. The explicit exclusion [Q, checked].** `short_proofs.tex`, Theorem `thm:eight` ("Order 8 needs at least 11
stages"), uses only caterpillar conditions and is stated over any field of characteristic 0; I read the proof and the
note's summary of it (equality: b mu^_1 = 0 and d_j = j-1, j <= 4, at both ends; opening lemma; xi' and (1+xi')/2 both
roots of pi_3) and it is accurate. The count `thm:count` gives n >= 7 + d_4 + [b mu^_1 != 0], so equality at n = 10
requires exactly d_1..d_4 = 0,1,2,3 at both ends and D(1); the DIRK profile d_2..d_5 = 0,1,2,3 (both ends) with type O
is its shifted analogue, as the note says.

**A4. Logic.** With A1 and A3, "ERK(p, s) excluded => DIRK(p+2, s+1) excluded" is false for (p, s) = (8, 10) in every
reading: for linear problems (ERK excluded for linear problems; DIRK satisfies the linear conditions exactly) and for
classical order (ERK excluded already for linear problems, so also classically; DIRK has classical order 10
exactly). Over every field containing the real algebraic numbers involved. The conclusion follows. [P]

**A5. ERK(10,14) vs DIRK(12,15).** ERK(10,14) excluded: F 41 says over R, C and every char-0 field; `short_proofs.tex`
proves it over R and refers to `realization/order10_short/PROOF.md` for other fields. Zhang's DIRK(12,15): real, in a
degree-216 field (`realization/zhang_review/DIRK.md`, line 35 [Q]); modulo 131 all 7813 trees hold
(same file, [M]); profile 0,0,0,1,2,3,5,7,9,11 modulo 4 primes (`checks/dirk_lower/CHECK.md`, line 21 [Q, M]). So the
second counterexample holds over R, resting on Zhang's real-existence statement [Q] and modular evidence [M]; it is
not checked in characteristic 0 in this project.

**A6. Stage tables.** The best-known and lower-bound pairs in Section 3 agree with the README tables (explicit p =
10..20 against DIRK p+2).

## B. Lemma R and its consequence

**B1. The proof of Lemma R [P, checked line by line].** rA - a_mm r and r(C - c_m) end before m (A lower triangular,
C diagonal) and are orthogonal to F_(k-1) (since F_(k-1) is in F_k and A F_(k-1), C F_(k-1) are in F_k). On V_(k-1)
they act as f -> r(Jf) - a_mm r(f) and f -> r(tf) - c_m r(f) (f(C)1 is in E_(k-1) with polynomial f, A f(C)1 in E_k with
polynomial Jf, and r depends only on the polynomial since r is orthogonal to F_k). The identities I^be(Jf) =
I^(be+1)f and I^be(tf)(xi) = xi I^be f(xi) - be I^(be+1) f(xi) are correct; I checked them symbolically for monomials
of degree 0..5 with the normalized functional, which is valid for all real be including negative non-integers
(`symbolic_check.py`, [X]). The conclusion xi - c_m = be a_mm follows from comparing coefficients, *given* that
I^be and I^(be+1) are independent on V_(k-1).

**B2. A gap in the independence claim.** "I^be_xi and I^(be+1)_xi are independent on V_(k-1) (k-1 >= 2)" is false
when be = -k: then I^be_xi is (a multiple of) the k-th derivative at xi, which vanishes on V_(k-1), and on V_k it is
f -> f^(k), which does not depend on xi at all (so xi is not even defined). `symbolic_check.py` [X]: N^g and N^(g+1)
are dependent on V_q exactly when g is an integer <= -(q+1); with r nonzero on V_k this leaves only be = -k.
Correction 4. No stored case is affected (all observed be are far from -k).

**B3. Consistency with the data.** The hypothesis of Lemma R matters: at stage s-1 of the explicit (12,19) method the
row acts as I^2_1 although c_(s-1) = 0.72 != 1 (the note reports this without comment). I checked that there the rows
on stages 2..s-2 orthogonal to F_9 form a 2-dimensional space (`lastrow_check.py`, log `lastrow_check.log` [N]), so
the hypothesis fails and there is no contradiction. Correction 5 (add the remark).

**B4. Own recomputation of the openings [N]** (`rows_check.py`, 90 digits, log `rows_check.log`): DIRK(14,20) left:
stage 4 I^1, stage 5 I^0 at xi = c_5 = 0.37349245, c_4 = 0.22349245, a_44 = 0.15, a_55 = 0; right: I^1.2550422,
I^0.2550422 at 0.90424717. DIRK(16,26): left I^0.2513916 / I^-0.7486084, right I^-1.1071255 / I^-2.1071255.
ERK(12,19) both ends: I^1, I^0 with c_4 = c_5. Zhang (10,11): left I^5, I^4 at 0.6; right I^2.3307327, I^1.3307327 at
0.52616807. Lemma R residuals 1e-86 .. 1e-121. All agree with the note's table. Also: r_5A - a_55 r_5 and r_5(C - c_5)
are multiples of r_4 at Zhang's left end (deviation 1e-119), with ratio -4 = -be, as the proof of Lemma R predicts.

**B5. Remark: the RL form is automatic.** If r_5A - a_55 r_5 = al r_4 and r_5(C - c_5) = bt r_4 with al != 0 (which
is what the uniqueness hypothesis gives), eliminating r_4 gives m_(j+1)/m_j = (c_5 - th a_55)(j+1)/(j+1-th), th =
bt/al, for the moments of r_5 on V_k: r_5 is I^(-th)_xi with xi = c_5 - th a_55. This is `../dirk/lower/NOTES.md`
Section 4.1, equation (3) (xi = la - th ka), which the note quotes correctly. So Lemma R is essentially that equation,
and the fits "residual 1e-56" in Section 2 test the computation, not an extra property of the methods. (Also, with
a_55 = 0, the claim that the stage-4 row acts as I^(be+1) with the *same* xi follows from the proof, it need not be
"as observed".)

**B6. The consequence "a_44 = 0 forces be = 0 and c_4 = c_5" [P, checked]**, under these hypotheses, which the
note uses but the summary (item 3) omits: (i) a_55 = 0; (ii) the row of stage 5 (orthogonal to F_k) acts as I^be_xi,
xi != 0, be != -k; (iii) the uniqueness hypotheses of Lemma R for stages 5 and 4; (iv) no nonzero row on stages 2, 3
is orthogonal to F_(k-1). For an ERK, (iii) and (iv) are `lem:prefix`; for a DIRK they are properties of the
stored methods [N], not proved in general. Then: Lemma R at stage 5 gives xi = c_5; at stage 4, xi = c_4 + (be+1)a_44;
a_44 = 0 gives c_4 = c_5, so r_5(C - c_5) lives on stages 2, 3, is orthogonal to F_(k-1), hence 0 by (iv), so
be I^(be+1) = 0 on V_(k-1); I^(be+1) is not 0 there (else be <= -k-1 and r = 0 on V_k), so be = 0. Correct. Without
a_55 = 0 the argument breaks (the stage-4 entry of r_5(C - c_5) is r_54 be a_55). Correction 6.

**B7. Overstatements around the consequence.**
- "If a_44 != 0, c_4 != c_5": from c_5 - c_4 = (be+1) a_44 this holds unless be = -1. Correction 7.
- "The explicit opening is the special case 'be in Z, a_44 = 0'": the explicit case is a_44 = 0 (which forces be =
  0); integer be with a_44 != 0 occurs in the DIRKs (Zhang's left end be = 4; DIRK(14,20), (15,23), (18,32), (19,36)
  left ends be = 0). Correction 8.
- "the DIRK partner with the same profile has neither [equal nodes nor evaluation functionals]" (Section 2, last
  paragraph, labeled [P for the statement]): false for evaluation functionals. At the left ends of DIRK(14,20),
  (15,23), (18,32), (19,36) the stage-5 row is the value at xi = c_5 and the stage-4 row the integral over [0, xi],
  exactly as in the explicit opening (B4 for (14,20)); only c_4 != c_5. "No map that preserves ... the functionals of
  the rows can exist" is not a proved statement (the maps are not defined). Correction 9.
- Summary item 3, "In every explicit method the rows of stages 4, 5 act as ...": only when d_j = j-1 for j <= 4 and
  p >= 8 (hypothesis of `lem:opening`); true for all stored ERKs of orders 12-17. Part of correction 6.

## C. Proposition J and its consequence

**C1. Proof [P, checked].** With Phi(t^m) = ph_m t^(m+e): Phi J = (aJ + bt)Phi gives ph_(m+1)/ph_m = (m+1)(a/(m+e+1)
+ b), Phi t = (a'J + b't)Phi gives ph_(m+1)/ph_m = a'/(m+e+1) + b'. Clearing denominators gives polynomial identities in
m; the solutions are (e = 0) b = a' = 0, b' = a and (e = 1) b = 0, b' = a, a' = -a, as stated (sympy,
`symbolic_check.py` [X]). J t = (t - J) J is correct.

**C2. Scope.** The classification is within the ansatz "Phi maps monomials to monomials, raising the degree by e in
{0, 1}". For e = 2 there is also a solution (b = 0, b' = a, a' = -2a: Phi = J^2 up to scaling) [X]; in general Phi = J^e
up to scaling. I also checked (by hand, not written in the note) that the ansatz is not a restriction for injective
intertwiners of K[t]: Phi is determined by g = Phi(1); the relation Jt - tJ = -J^2 forces b = 0 (compare leading
coefficients in infinitely many degrees), and J'g = T'g then forces g to be a monomial t^e with a' = -e a. So the
correct summary is "a rescaling of time composed with J^e, e >= 0"; the conclusion b = 0 (A' a multiple of a
conjugate of A) holds for every e. Correction 10 (summary item 5 says "either a rescaling of time or J").

**C3. The consequence "no implicit stage".** It is written with L A L^-1, i.e. an invertible L, which requires the
two tableaux to have the same number of stages; the pairs of interest have s and s+1 stages. For an injective
L: K^s -> K^(s+1) with L A = (aA' + bC')L, L C = (a'A' + b'C')L and b = 0, A' is nilpotent only on the
s-dimensional invariant subspace im L, so A' (lower triangular) can have one nonzero eigenvalue, i.e. one nonzero
diagonal entry. Corrected statement: such a map can produce at most one implicit stage; since Zhang's (10,11) has 7
and the stored DIRKs have many implicit stages, the conclusion "no exact map of this kind exists between the stored
pairs" stands. Correction 11.

**C4. Removing the diagonal [N].** `diag_check.py` (log `diag_check2.log`): for Zhang's (10,11) with A' = A -
diag(A), weights b' exist through order 4 and not at order 5 (rank 11 vs 12 with the right side), with or without stage
1: confirms "4" in the note. (Orders 5, 5 for DIRK(14,20), (15,23) not rechecked.)

## D. Labels of the family statements

**D1. Low orders.** The summary's label "[X for the first three and ERK (4,4); N for DIRK (5,4), (6,5)]" is
self-contradictory: the third pair contains DIRK (5,4), which is [N] (dimension 2, 20 of 20 points); only with type O
at the end is it [X] (dimension 1). Also, the agreement 2/2 at (3,3)/(5,4) holds for DIRKs with a_11 = 0 only; with
type O at the end (the class of all stored partners) the DIRK dimension is 1 [X, as quoted]. Correction 12. I did not
rerun the Singular computations.

**D2. Tangent dimensions at the stored pairs are upper bounds.** The rank of the Jacobian gives the dimension of the
Zariski tangent space [N], which bounds the local dimension from above. "Smooth points of families of dimension 10,
13, 16, 17, 19" (summary item 4) needs more: the second-order test (rank [J | q] = rank J for three random kernel
vectors) is a necessary condition for smoothness, not a sufficient one, and no projection onto the solution set was
done for these methods (`proj.py` was used only for RK4 and failed for the DIRKs). So: tangent dimensions [N]; "equal
to the local dimension" [H, supported by the second-order test]. Section 4 itself says "very probably"; the summary
and the bold sentence "So [C] holds for the family dimensions at four of the five record pairs [N]" do not.
Correction 13.

**D3. Explicit stages cannot be made implicit to second order: confirmed at Zhang's (10,11) in a stronger form [N].**
A dimension count alone does not show this: the second-order cone {Phi = 0} could contain other components of the
same dimension on which the diagonal entries of explicit stages change. `cone_check.py` (own code: J from first-order
jets, the second-order terms from second-order jets, 110 digits) computes the
quadratic forms Phi in kernel coordinates and fits them by the products delta_i delta_j, where delta_i is the change of
a_ii at an explicit stage i:
- all a_ii free except a_11: kernel 8 (eigenvalue gap of J^T J: 4e-108 / 5e-20), image of the second-order map of
  dimension 3 (Gram eigenvalues 4e-11, 2e-23, 4e-25 against 7e-125), and each of the three forms is a combination of
  delta_5^2, delta_7^2, delta_11^2 alone (relative residual of the fit <= 1e-88; cross terms delta_i delta_j, i != j,
  below 1e-85 relative), with an invertible 3 x 3 coefficient matrix;
- keepO (a_nn = 0, c_n = 1): kernel 7, image 2 (Gram eigenvalues 1.2e-23, 2.2e-25 against 2e-134), the two forms are
  combinations of delta_5^2 and delta_7^2 (residual 6e-91) with an invertible 2 x 2 coefficient matrix
  ((7882, 22850), (89270, -13660) after normalization).
Hence {Phi = 0} = {delta = 0} as a set: a tangent vector extends to second order only if it leaves every explicit stage
explicit, and the cone has dimension 8 - 3 = 7 - 2 = 5, the dimension with the zeros fixed. These agree with the note's
numbers (kernel 8 and 7, 3 and 2 conditions, cone dimension 5), and they give a precise meaning to "one obstruction per
explicit stage": the obstructions span exactly the squares delta_i^2 of the explicit stages.
Control (keepO, explicit stages fixed explicit): kernel 5 (gap 3e-111 / 3e-20), image of the second-order map 0 (Gram
eigenvalues <= 6e-205): no second-order obstruction, tangent dimension 5, as in the note. In the all-free run the
three forms vanish on {delta = 0} to 3e-102 (log `cone_all_v2.log`; the first run `cone_all_v1_crashed_at_end.log` and
`cone_keepO_crashed_at_end.log` stopped after printing the forms, at a null-space step fixed afterwards).
At DIRK(14,20) and (18,32) the note shows only that the number of independent second-order conditions equals the
number of explicit middle stages (6 and 11; I confirmed from the files that the explicit stages 2..n-1 are 5, 7, 9, 12,
14, 16 and 5, 7, 9, 12, 17, 19, 21, 22, 24, 26, 28). There "one condition per explicit stage" is a count [N] and its
interpretation [H]; at (14,20) the cone dimension 10 by random slices is [N], with the caveat the note gives (one
11-dimensional point). Correction 14.

**D4. "[C] holds for the family dimensions at four of five pairs".** The equal numbers 10, 13, 16, 17 compare the
ERK tangent dimension with the tangent dimension of the DIRK with its explicit stages kept explicit. That the latter
is the dimension of the whole DIRK solution set near the point rests on the second-order cone, computed only at
(10,11) and (14,20); at (15,23), (16,26), (17,29) it is not computed. Correct statement: "the tangent dimensions of the
explicit method and of the DIRK partner with its explicit stages kept explicit agree at four of five pairs [N]; that
these are the local dimensions of the solution sets is [H]". Correction 15.

**D5. "al is a coordinate of the DIRK family" [N].** What `alphavar.py` shows is that al changes to first order along
kernel vectors of J (d al/d eps up to 1e-3 against noise 1e-34). That it changes along the family uses that the point
is smooth on the component with explicit stages kept explicit (D2: [H]). Label: [N] for the derivative, [H] for "a
coordinate of the family". Correction 16. The ERK control (al constant to 2e-24) is consistent with the opening lemma,
which forces al = 0 on the whole explicit family [P].

## E. Conclusions for DIRK(18,30)

The note's main conclusion, "the ERK(16,29) proof does not give DIRK(18,30) automatically; whether the DIRK statement
is true is open", is stated with the right strength and agrees with FINDINGS 212 (DIRK(18,30) not excluded). The
counterexample shows only that the implication fails in general, not that it fails at p = 16, and the note says so
("not valid in general"). Two overstatements:
- Section 6: "the counterexample at order 8 shows that the al-parameters can change the answer". The counterexample
  shows that the answer can change; that the al-parameters are the reason is the [H] of Section 3 ("Not worked out in
  detail"). Correction 17.
- Summary item 6 / Section 6: "statements proved only from the framework transfer with the index shift; statements
  that use integrality ... do not": the first half is a heuristic supported by examples (F 49 vs F 58), the second
  should read "need not" (order 8 shows that one such statement fails). Label [H]. Correction 18.
The remaining statements of Section 6 are fine: DIRK -> ERK has no map; ERK -> DIRK "consistent with all known pairs"
(checked against the README tables for p = 8, 10..20; not checked for p <= 9); an ERK -> DIRK construction would
transfer exclusions in the direction DIRK => ERK, which is correctly stated as not what DIRK(18,30) needs.

## Corrections (numbered)

1. Section 3: Zhang's DIRK(10,11) is now checked exactly: all 1205 trees through order 10 hold exactly in the ring of
   his coefficients [X] (this check, A1); the realness of the root rests on sign changes at 120 digits [N]. The
   counterexample can be labeled [P + X] instead of [Q + N].
2. Summary item 2: "(d_(k+1) = d_k = k-1 for k <= 4 at both ends)" mixes the two methods; write d_(k+1)(DIRK) =
   d_k(ERK-equality case) = k-1 for 1 <= k <= 4, at both ends.
3. Section 3, order 10: "existence in characteristic 0 is Zhang's [Q]": Zhang's DIRK(12,15) is real (degree-216 field,
   `realization/zhang_review/DIRK.md`, line 35) [Q]; ERK(10,14) is excluded over every char-0 field (F 41), not only
   over the reals. Neither change affects the conclusion.
4. Lemma R: add the hypothesis be != -k (equivalently: r does not vanish on V_(k-1)); for be = -k the independence of
   I^be and I^(be+1) on V_(k-1) fails and xi is undefined.
5. Section 2: add that the ERK stage s-1 (row I^2_1, c_(s-1) != 1) does not contradict Lemma R because its hypothesis
   fails there (2-dimensional space of predecessor rows, B3).
6. Summary item 3 and "Where integrality comes from": state the hypotheses (a_55 = 0; uniqueness of the rows at stages
   4, 5; no row on stages 2, 3 orthogonal to F_(k-1); for explicit methods: d_j = j-1, j <= 4, p >= 8). "In every
   explicit method" -> "in every explicit method whose opening is minimal (d_j = j-1, j <= 4), e.g. all stored ERKs
   of orders 12-17".
7. "If a_44 != 0, c_4 != c_5" -> "unless be = -1".
8. "The explicit opening is the special case 'be in Z, a_44 = 0'" -> "the special case a_44 = 0 (which forces be =
   0)"; integer be also occurs with a_44 != 0.
9. Section 2, last paragraph: delete "and the functionals of the rows" and "has neither": several DIRK partners have the
   evaluation and integral functionals at the left end (be = 0) with c_4 = c_5 - a_44 != c_5. The statement is
   informal (no notion of map is defined) and should not be labeled [P].
10. Summary item 5: "either a rescaling of time or J" holds only within the ansatz e in {0, 1}; in general Phi is a
    rescaling composed with J^e (e >= 0), and b = 0 in all cases.
11. Consequence of Proposition J: with s and s+1 stages L cannot be invertible; with an injective L the conclusion is
    "at most one nonzero diagonal entry of A'" (C3). Replace "never produce an implicit stage" accordingly.
12. Summary item 4, low orders: fix the labels (DIRK (5,4) is [N]; [X] only with type O at the end, dimension 1) and
    say that the agreement at (3,3)/(5,4) and (4,4)/(6,5) is for DIRKs with a_11 = 0 only, not for the type-O class of
    the partners at (3,3)/(5,4).
13. Summary item 4 and Section 4: "smooth points of families of dimension ..." -> "tangent dimension ... [N]; local
    dimension equal to it if the point is smooth [H] (no second-order obstruction found)".
14. Section 4: "explicit stages ... cannot be made implicit to second order" is established (in the strong form of
    D3) at Zhang's (10,11) [N]; at (14,20) and (18,32) "one condition per explicit stage" is a count [N] with an [H]
    interpretation.
15. Section 4 bold sentence and Section 6: replace "family dimensions" by tangent dimensions as in D4, label [N + H].
16. Section 2: "The order al is a coordinate of the DIRK family [N]" -> "al changes to first order along the tangent
    space [N]; a coordinate of the family if the point is smooth [H]".
17. Section 6: "shows that the al-parameters can change the answer" -> "shows that the answer can change; [H] the
    al-parameters are a likely reason (Section 3)".
18. Summary item 6 / Section 6: the transfer rule is [H]; "do not transfer" -> "need not transfer".

## Files

`zhang10_check.py` (+ `.log`), `exact_cat.py` (+ `exact_cat10.log`, `exact_trees10.log`,
`exact_cat11_negative_control.log`), `rows_check.py` (+ `.log`), `lastrow_check.py` (+ `.log`), `symbolic_check.py`
(+ `.log`), `diag_check.py` (+ `diag_check2.log`), `cone_check.py` (+ `cone_all_v2.log`, `cone_keepO_crashed_at_end.log`, `cone_keepO_fixzeros.log`, `cone_all_v1_crashed_at_end.log`). Run from the repository root
(`python3 realization/checks/erk_dirk_map_a/NAME.py`); `exact_cat.py` and `cone_check.py` ran on the workstation (one
core, 8 GB cap) with a copy of the JSON file next to them; all others run on the laptop in under a minute.
