# DIRK, order 18 with 30 stages: transfer of the ERK(16,29) exclusion

Date: 2026-12-11. One AI agent. Not peer reviewed, not formalized.
Checked twice (checks/dirk18_30_a, checks/dirk18_30_b); corrections applied 2026-12-11.
Corrections are marked with their source: A-n is correction n of `../../checks/dirk18_30_a/CHECK.md`, B-n is correction
n of `../../checks/dirk18_30_b/CHECK.md` (numbered as in those files; B-1 and B-3 there ask for no change).
Labels: [P] proved here by hand; [X] exact computation; [M] modulo a prime; [N] numerical; [Q] quoted (location given);
[H] hypothesis or heuristic; [C] count of parameters (heuristic).

**Status. The exclusion of 30 stages at DIRK order 18 is NOT proved.** The lower bound stays 30 (FINDINGS 58), the best
method has 32 (FINDINGS 94).

| item | result |
|---|---|
| Section A (supervisor's question): optimal DIRK methods have type O | **[P] for p = 12..16** (and p = 6, 8, 10), given the known methods, **over R** (or any field of characteristic 0 containing the coefficients of the quoted methods; over Q nothing follows at p = 10) (A-1, A-4), for tableaux with the fewest stages for linear problems; for classical methods at p = 16 only if their minimum is 25 (A-2, A-4); with an end of type N at least 17, 19, 22, 24, 27, 29, 32 stages at p = 12..18 |
| Section 1: what 30 stages force | **[P]**: type O at both ends (type N needs >= 32), d_6..d_9 = 5/6,7,9,11 at both ends, E_9 = Ann(Fh_8), e_30 in E_9 with polynomial 90 b_30 K9 (K9 of degree 9), rows on 2..29 orthogonal to F_9 kill K9, formulas for dim L_k(s); (c) holds numerically on the four stored 32-stage order-18 tableaux [N] (check B, B-9) |
| Section 2: tools of the explicit proof for DIRK tableaux | **[P]**: (Z) with the diagonal, explicit-stage lemmas, (K0), (Fa), (D), (KK) at explicit stages and, for real or rational tableaux, at every stage (Q has no real root [X], B-5), (Mo) with one more degree (k <= 8, A-7), Lemma 3 with Z on the six words of length <= 2 (one degree more than the explicit proof has) |
| Section 3: map of the ingredients | the openings (pivots, the explicit Section 3) and the middle (explicit Sections 4-7) **have not been transferred** (A-11): no classification of DIRK openings exists; Lemma 3 needs F_10; by the dimension formulas the two end structures of a 30-stage DIRK tableau meet in two stages, not one [H], so the final contradictions must be derived anew |
| Section 4: single ends modulo 17, 19 | [M]: ends with d_9 = 11 and 20 stages were found (reproduced by check B at P = 17, 19 with its own code: 7 of 7 14-stage ends extend to 20 stages with d_9 = 11, but 6 of 7 are degenerate (no v0, rows not faithful); one faithful end has the item-2 structure (B-7, CHECK.md Sec. 4)); in the samples, ends with d_9 = 11 have the explicit "type A" structure one stage later (U_6(12) = <v0>, U_8(12) = Q_2(v0)) (reproduced by check B at P = 17); the stages 13, 14 are governed by v0 alone (three possible nodes 0, y1, y2); K9 costs one condition per stage, and in the v0 model two stages killing K9 occur with frequency about 1/P^2 [M], so presumably on a set of codimension two and with no local obstruction at stage 14 [H] (A-11). K9 modulo 13 and 17 has lower degree (B-8) |

**Open (precisely):** (O1) the DIRK analog of [16b], Section 3: ze_8 <= 11 and ze_9 <= 13 at both ends, with the
faithfulness of R_6(9), R_7(10), R_8(11); this needs a classification of DIRK openings with d_6..d_8 = 5/6, 7, 9
(cases d_6 = 6, (d_3,d_4,d_5) in {(1,2,3),(1,2,4),(1,3,4)}, interleaved orders). (O2) Lemma 3 for the column v in L_6(12):
Z must kill A^2v, CAv, C^2v (columns of F_10), or the stage where A^2v starts must be shown explicit in another way.
(O3) The middle (stages 13 to 18): the analogs of [16b], Prop. 5 (planes in L_7(14), nodes of the stages 15, 16, 17),
Prop. 9 (dim L_6(12) = 1 at both ends) and Lemma 10 (stages 13..16 and, from the right, 18..15), with implicit stages
allowed wherever no Z-argument forces an explicit one, and the final contradiction with **two** common stages (15, 16).
None of (O1) to (O3) is reduced to a finite polynomial system here.

## A. Side question: are optimal DIRK methods of type O? (asked by the supervisor)

*Type O at an end* ([Q] `../lower/NOTES.md`, Lemma 2): there is an origin row u != 0 with uA = 0, uC = 0 (at the
beginning), or a column x != 0 with Ax = 0, Cx = x (at the end). After a lower triangular change of basis that commutes
with C the origin row is e_1^T, so a_11 = c_1 = 0 and the first row of A is 0. For a method with c = A1 and c_1 = 0 the
first row of A is 0, so e_1^T is an origin row; conversely an origin row u gives a stage l (the last one in its support)
with a_ll = c_l = 0. *Type N*: no origin row.

**Counts [P, given the quoted lemmas].** `typeN_bounds.py` (log `logs/typeN_bounds.log`) evaluates the count of
`../../checks/dirk_lower2b/bounds2b.py` (variant "all", which is the count behind FINDINGS 58/157/165 up to order 33) for
the three pairs of end types. The dimensions used are d_k >= 2k-7 (type O, k >= 6; `../lower/NOTES.md`, Lemma E) and
d_k >= 2k-5 (type N, k >= 6; `../lower2/NOTES.md`, Theorem 2, checked twice), with the growth rules for larger k. A
method with an end of type N needs at least min(ON, NN) stages (the count is symmetric under reflection). Linear problems
only, every field of characteristic 0, any diagonal of A; the method is taken with the fewest stages for linear problems,
as the counts require ([D], Lemma 1 gives the spanning of the words only for such tableaux). The counts hold over every
field of characteristic 0, but "fewest stages" depends on the field, and the known methods used below are real (A-1).
The counts were recomputed independently by both checks [X] (check A `counts_check.py`, check B `bounds_own.py`).

| p | 12 | 13 | 14 | 15 | 16 | 17 | 18 | 19 | 20 | 21 | 22 |
|---|---|---|---|---|---|---|---|---|---|---|---|
| general DIRK lower bound (both ends O) | 15 | 18 | 20 | 23 | 25 | 28 | 30 | 33 | 35 | 38 | 40 |
| lower bound with an end of type N | **17** | **19** | **22** | **24** | **27** | 29 | 32 | 34 | 37 | 39 | 42 |
| best known DIRK method [Q, README] | 15 | 18 | 20 | 23 | 26 | 29 | 32 | 36 | 39 | 43 | 47 |

**Consequence.** For p = 12, 13, 14, 15, 16 the bound with a type-N end exceeds the number of stages of a known method.
So **every DIRK tableau over R of order p for linear problems with the fewest stages for linear problems has type O at both
ends, for 12 <= p <= 16** [P, given the counts and the existence of the known methods: Zhang's at p = 12, 13 [Q];
FINDINGS 70, 75, 81 at p = 14, 15, 16]. The field (A-1): the statement holds over R, and over any field of characteristic 0
that contains the coefficients of the quoted methods (e.g. C, or the real algebraic numbers); Zhang's methods at p = 10, 12,
13 have coefficients in number fields of large degree, and FINDINGS 70, 75, 81 are real algebraic. Over Q nothing follows at
p = 10, where rational methods need 12 = 3q-3 stages (A-1). Classical methods (A-2): [D], Lemma 1 applies to a classical
method with the fewest stages only if that number equals the minimum for linear problems (or if the words of its linear
tableau span on both sides). At p = 6, 8, 10, 12, 13, 14, 15 the known classical methods attain the linear lower bound, so
the two minima are equal and the statement holds for every classical DIRK method of order p with the fewest stages. At
p = 16 the linear minimum is 25 or 26 (25-stage tableaux for linear problems exist numerically, FINDINGS 76) and the
classical minimum is 25 or 26 (FINDINGS 81); so the statement is proved for tableaux with the fewest stages for linear
problems, and for classical methods only if the classical minimum is 25 (or for a method whose linear words span on both
sides). Check B (B-1) found the wording correct as far as the counts and the quoted methods go; the two qualifications
above are check A's. More generally the statement holds for linear problems whenever the minimum for linear problems is at
most the number in the second row minus 1.
- p = 17: type N needs >= 29 = best known. If the minimum is 28, it is of type O; a 29-stage method of type N is not excluded.
- p = 18: type N needs >= 32 = best known. If the minimum is 30 or 31, it is of type O (this is used in Section 1 below).
  For 31 this holds for the linear minimum, not automatically for the classical one (A-2). For 30 it holds over every field
  of characteristic 0 and for classical methods too, since 30 is the lower bound (so Section 1 is not affected).
- p = 19..22: the type-N bound is below the best known method; nothing follows.
- Lower orders (count of `../lower/NOTES.md`, Theorem 10, d_k >= k-2 (O), k-1 (N)): for even p = 2q >= 6 the bound with a
  type-N end is 3q-3 against 3q-4 in general. Zhang's tables [Q, `../LEADS.md`] give methods with 5, 8, 11 stages at
  p = 6, 8, 10 (3q-4), so optimal methods are of type O at p = 6, 8, 10 too, given those methods [Q] (over R; over Q
  nothing follows at p = 10, A-1). For odd p <= 11 the
  three counts give 3q-2, 3q-2, 3q-1: no conclusion. At p = 2 the statement is false (implicit midpoint rule, 1 stage,
  c_1 = 1/2), and it is false at p = 1 as well (backward Euler: 1 stage, order 1, optimal and of type N) [X, check B
  `examples_exact.py`] (B-2).
So the statement "every optimal DIRK method has an origin row at both ends" is proved for p in {6, 8, 10, 12, ..., 16}
over R, for tableaux with the fewest stages for linear problems (for p <= 15 this includes every classical method with the
fewest stages; at p = 16 it includes classical methods only if their minimum is 25), given the quoted methods. It is open
elsewhere (p >= 17 and odd p <= 11). (A-2, A-3)
In the form "optimal DIRK methods have an explicit first stage" it is a statement about the equivalent tableau obtained by
the change of basis of [D], Lemma 2, which is equivalent for linear problems only (A-3).
Remark (A-3, wording of check A). An origin row u gives a stage l with a_ll = c_l = 0 whose row of A is a combination of
rows of other stages with node 0; it need not be a zero row (rows (1,-1,0) and 2(1,-1,0), c = 0, u = e_3-2e_2). Example
[X, check A `identities.py` (6)]: A = [[1/3,0,0],[1,-1,0],[2,-2,0]], c = A1 = (1/3,0,0), u = (0,-2,1): uA = uC = 0, no row
of A is zero, and no order of the stages that keeps A lower triangular has a zero first row. Only after the change of basis
of [D], Lemma 2, which preserves the conditions for linear problems but not those for nonlinear problems, is the first row
zero (c_1 = a_11 = 0). So Section A does not prove that a minimal DIRK method has a literally zero first row.
All stored record DIRK methods have one [N]: check B found that all 29 stored DIRK files of orders 14-22
(in `realization/dirk/*/methods/`, records and linear-only tableaux; the low-order files in `../low_c1/methods/`, added
later, are not among them) have a_11 = 0 written literally and no other entry in
row 1, stage 1 is their only stage with c_i = 0 (tolerance 1e-33) and the last stage their only stage with c_i = 1 (with
a_nn = 0), so the origin-row space {u: uA = 0, uC = 0} is exactly <e_1> and the origin-column space {x: Ax = 0, Cx = x} is
exactly <e_n>. Check A confirmed the same for the stored methods of orders 14-18 (`stored_ends.py`) [N].

## 1. What 30 stages force [P, given the quoted lemmas]

Notation as in `../lower/NOTES.md` ([D]) and `../../one_more/order16_29b/NOTES.md` ([16b]): A lower triangular, C = diag(c_i),
eta, b; E_k, F_k, d_k = dim F_k; hats for rows; T_k = polynomials of degree <= k with f(0) = 0 (dim k); R_k(m) = rows on the
stages 2..m orthogonal to F_k, acting on T_k by r(f) = r f(C)eta; U_k(m) = the f in T_k killed by R_k(m); L_k(m) = columns
of E_k that vanish on the stages 1..m (called T_k(s) in [16b]; I write L to avoid the clash with the polynomial space T_k);
Piv = set of pivots; ze_k = last pivot of F_k; Z = A^2-CA+AC. A prime marks the reflected (transposed and reversed) data,
stage i' = 31-i.

**Proposition 1.** *Let a DIRK tableau of order 18 for linear problems have 30 stages (any field of characteristic 0).*
*(a) It has the fewest stages, and both ends have type O. After the changes of basis of [D], Lemma 2: a_11 = c_1 = 0,
eta_1 != 0, and the last stage has c_30 = 1, a_30,30 = 0, A e = 0, C e = e for e = e_30; b_30 != 0.*
*(b) d_6 in {5,6}, d_7 = 7, d_8 = 9, d_9 = 11, and the same for the hats. dim E_9 = 21, dim E_8 = 18, dim E_7 = 15,
dim E_6 = 7+d_6. E_9 = Ann(Fh_8), Ann(F_8) = Eh_9.*
*(c) e is in E_9, with polynomial (90 b_30) K9, where K9 = t L_8(t), L_8 of degree 8 orthogonal to P_7 for the weight
t(1-t), L_8(0) = 1:*
    K9 = t - 44t^2 + 616t^3 - 4004t^4 + 14014t^5 - 28028t^6 + 32032t^7 - 19448t^8 + 4862t^9,  <K9> = 1/90
*(all nine coefficients of t^1..t^9 are nonzero; gcd(K9, J K9) = t; `k9.py` [X]; recomputed independently by both
checks [X]). Every row on the stages 2..29 that is orthogonal to
F_9 kills K9. The same holds for the reflected data.*
*(d) dim L_9(s) = 21-s+#(pivots of F'_8 that are > 30-s);  dim L_8(s) = 18-s+#(pivots of F'_9 that are > 30-s) (s <= 29);
the columns orthogonal to Eh_7 that vanish on 1..s form a space of dimension 15-s+dim L'_7(30-s); for Eh_6:
23-dh_6-s+dim L'_6(30-s). Every L_k(s+1) has codimension <= 1 in L_k(s).*

*Proof.* (a), (b): 30 is the lower bound of FINDINGS 58 ([D], Theorem 11), so the tableau is minimal and [D], Lemma 1
applies (the w eta span all columns, the bw all rows). With an end of type N at least 32 stages are needed (Section A:
ON = 32, NN = 33; by hand: n >= dim E_9 + dh_8 >= (10+11)+(2*8-5) with [L2] Theorem 2 for the type-N end, and
n >= 9+13+11 for N,N). For O,O: n >= dim E_9 + dh_8 = 10 + d_9 + dh_8 >= 10+11+9 = 30 ([D], Lemma 3(a): polynomials in
E_9 are unique since type O and 2*9 <= 18; Lemma E: d_9 >= 11, dh_8 >= 9). So d_9 = 11, dh_8 = 9, and E_9 = Ann(Fh_8)
(E_9 is orthogonal to Fh_8 since 9+8 = 17). The reflected count gives dh_9 = 11, d_8 = 9. Lemma B(i) of [D] (k = 7,
7 <= k <= p-6) gives d_8 >= d_7+2, and Lemma E gives d_7 >= 7, so d_7 = 7; d_6 >= 5 and d_7 >= d_6+1 ([D], Lemma 4(d)).
dim E_k = k+1+d_k for k <= 9. Ann(F_8) has dimension 21 and contains Eh_9 (9+8 = 17), which has dimension 21.
The normalization at the two ends: [D], Lemma 2, and for the end the transposed statement (a column x != 0 with Ax = 0,
(I-C)x = 0). The second change of basis is the identity with the column j replaced by x (j = first nonzero entry of x);
it is lower triangular, commutes with C, and leaves the first row and stage 1 unchanged (x_1 = 0 since c_1 = 0 != 1); stage
j is then moved to the end, as in situation (ii) of [SP] `writeup/proof/short_proofs.tex`, Section 8.
(c) For a word row v of weight omega: v e = omega(1) b e (induction on the word: Ae = 0 and (J*omega)(1) = 0; Ce = e and
(t omega)(1) = omega(1)). So Fh_8 e = 0 and e is in Ann(Fh_8) = E_9. Some bw has a nonzero entry at stage 30 (the rows bw
span), and bw e = omega(1) b_30, so b_30 != 0. The polynomial P of e has P(0) = 0 (e_1 = 0, and a column of E_9 has first
entry P(0) eta_1), and <t^a P> = b C^a e = b_30 for a <= 8 (8+9 = 17). So <t^a (1-t) P> = 0 for a <= 7, P = tQ with
<t(1-t) Q t^a> = 0 for a <= 7, Q = const L_8, and <P> = b_30 fixes the constant. e - P(C)eta is in F_9; a row on 2..29
orthogonal to F_9 kills e and this column, hence P(C)eta.
(d) As in [16b], 2.2: if X = Ann(Y), then dim{x in X: x = 0 on 1..s} = 30-s-dim Y+dim{y in Y: y = 0 after s}, and rows of
Fh_k (Eh_k) that vanish after s correspond to columns of F'_k (E'_k) that vanish on the first 30-s stages. E_9 = Ann(Fh_8)
gives the first formula. For the second: Ann(E_8) (dimension 12) lies in Ann(F_8) = Eh_9; a row in it has a unique weight
omega of degree <= 9 (lem:sep for rows, type O at the end) with <omega t^a> = 0 for a <= 8, a multiple of the Legendre
polynomial of degree 9, which is not 0 at 1; its entry at stage 30 is omega(1) b_30. So the rows of Ann(E_8) that vanish at
stage 30 are exactly Fh_9 (dimension 11; Fh_9 is orthogonal to E_8 and to e). The other two formulas are the definition.
QED

*Note on `k9.py` (A-5).* Before 2026-12-11 `logs/k9.log` printed "coefficients of K9 all nonzero: False", because the
test included the constant term 0. The program now tests the coefficients of t^1..t^9 only; the rerun log prints True.

**Numerical test of (c) on stored tableaux [N] (B-9; check B, `k9_stored.py`, mpmath with 100 digits).** Proposition 1(c)
uses only type O at the end and n = dim E_9 + dh_8. The four stored 32-stage order-18 tableaux (`../order18b/methods/
s32_p18_first, s32_p18_second, s32_p18_small`, `../order18/methods/lin18_s32_a`) satisfy this with equality at both ends
((d_9, dh_8) = (13, 9) and (dh_9, d_8) = (12, 10), each giving 32). On all four, at both ends, e_n lies in E_9 (distance
<= 7e-84), the polynomial of e_n equals 90 b_n K9 (relative difference <= 9e-83), and the rows on the stages 2..n-1
orthogonal to F_9 kill K9 (<= 7e-88), while the control polynomials t^9, the shifted Legendre polynomial P_9 and K9+t^9 are
not killed (smallest value 1.2e-10).

**What is different from [16b], Proposition 1 (explicit order 16 with 29 stages).** Everything has the same form with
every degree raised by one: K (degree 8) becomes K9 (degree 9), E_8 = Ann(hat-F_7) becomes E_9 = Ann(Fh_8), and the
dimensions d_5..d_8 = 5,7,9,11 become d_6..d_9 = (5 or 6),7,9,11. Two differences: (i) type O at both ends is not
automatic for DIRK methods; here it follows from the count (Section A); (ii) d_6 = 6 is allowed by the known lemmas
(growth by one at k = 6, [D] Lemma B(ii), families S1, S2); for explicit methods [SP], cor:surplus gives d_5 >= 5, and
d_5 = 5 at order 16 with 29 stages ([16b] 2.1) (A-6).

## 2. The tools of [16b] for DIRK tableaux [P]

Setting of Section 1 (type O at the end considered; rows are compared at the stages >= 2 and applied to columns that
vanish at stage 1; H = {x: x_1 = 0} is invariant under A and C because the first row of A is 0). nu_j(r) = r(t^j)/j!.

**(R) Rows.** Let r in R_k(m) end at m, ka = a_mm, y = c_m. Then L := r(A-ka) and M := r(C-y) are in R_(k-1)(m-1); rA acts
as f -> r(Jf), rC as f -> r(tf) on T_(k-1); nu_j(rA) = nu_(j+1)(r), nu_j(r(C-x)) = (j+1) nu_(j+1)(r) - x nu_j(r).
*Difference:* for explicit methods rA itself ends before m.

**(Z) The row identity.** With L, M as in (R):

    rZ = ka^2 r + L(C-y+ka) + (L-M)A + ka M,      rZ in R_(k-2)(m) acts as 0 on T_(k-2).

(Expand rA = ka r+L, rC = y r+M.) The entry of rZ at stage m is ka^2 r_m. For ka = 0 this is formula (Z) of [16b].

**(X) Explicit stages.** (i) *Rows* ([L2] = `../lower2/NOTES.md`, Lemma 3): if r in R_k(m) ends at m and R_(k-2)(m) is
faithful, then rZ = 0, so a_mm = 0 and L(C-y)+(L-M)A = 0. (ii) *Columns:* if x in E_k (k <= 7) vanishes on 1..s-1,
x_s != 0, and F_(k+2) has no column != 0 that vanishes on 1..s-1, then Zx = 0 and a_ss = 0 (Zx is in F_(k+2), Z is lower
triangular, and (Zx)_s = a_ss^2 x_s). (Check A: the restriction k <= 7 is not needed for the argument.) So in DIRK tableaux the role of strict triangularity in [16b] is taken over by Z:
wherever [16b] concludes "rZ = 0" or "Zx = 0", the stage where r ends or where x starts is explicit.

**(K0)** ([D], Lemma 4(b)): a row u with uA = ka u, uC = la u (on H), orthogonal to F_3, is 0. ([16b] needs F_2 only.)

**(Fa)** *If k >= 3 and R_(k-1)(m-1) is faithful, then R_k(m) is faithful.* Let r in R_k(m) act as 0, r != 0, ending at
m' <= m. r(A-a_m'm') and r(C-c_m') lie in R_(k-1)(m'-1) and act as 0, so they are 0, and r = 0 by (K0). (Simpler than the
explicit proof: no dimension argument is needed.)

**(D)** C is diagonal: if r ends at m, r(C-c_m) is 0 at every stage j with c_j = c_m. Unchanged.

**(KK)** *Let g in R_9(m), m <= 29, satisfy gA = ka g. If ka = 0, g acts as 0. If ka != 0, g acts as 0 unless
Q(ka) = 0, Q(x) := sum_(j=1..9) K9_j j! x^(j-1).* gA = ka g gives nu_(j+1)(g) = ka nu_j(g), so g acts as
f -> gamma sum_j f_j j! ka^(j-1) (ka = 0: gamma f_1), and g(K9) = 0 with K9_1 = 1. *So (KK) of [16b] holds whenever the
stage where g ends is known to be explicit, for instance by (X)(i).*
*Implicit stages (B-5).* Q(x) = 1764322560x^8 - 784143360x^7 + 161441280x^6 - 20180160x^5 + 1681680x^4 - 96096x^3
+ 3696x^2 - 88x + 1 is irreducible over Q and has no real root [X] (check B, sympy real-root isolation; its minimum on R is
about 0.0025 near x = 0.0715; rechecked with sympy while applying the corrections). So for a tableau over R (or Q), or over
any field in which Q has no root, Q(ka) != 0 for every diagonal entry ka, and (KK) holds at every stage, implicit or
explicit. Over C Q has roots, and so it has modulo some primes: the root 11 modulo 19, the roots 8 and 25 modulo 31; none
modulo 13, 17, 23 [X].

**(Mo)** *Let x in E_k, k <= 8, with Cx = la Ax, Zx = 0 and ZCx = 0. Then Cx = 0, so the polynomial of x is 0.*
(The conclusion uses only that polynomials in E_(k+1) are unique, which holds for k+1 <= 9; so (Mo) holds for k <= 8, as
Lemma 3_D needs (A-7).)
Proof: y = Cx and z = Cy satisfy Cy = (la+1)Ay and Cz = (la+2)Az (each step uses one of Zx = 0, ZCx = 0, as in [16b]).
If y != 0, let i be its first nonzero entry; y_i = c_i x_i, so c_i != 0, and z_i = c_i y_i != 0 is the first nonzero
entry of z. The two equations at i give c_i = (la+1)a_ii = (la+2)a_ii, so a_ii = 0 = c_i, a contradiction.
*Difference:* [16b] needs only Zx = 0 (C^+A is nilpotent). With Zx = 0 alone the DIRK argument gives only
c_i = (la+1)a_ii at the first entry of Cx; this is the obstruction (L1) noted in [L2], Section 5. One more degree (ZCx = 0)
is needed.

**Lemma 3_D (second-order relations).** *Let x in E_k, k <= 7, have the polynomial f != 0, f in T_k (so f(0) = 0 and
x_1 = 0, as in the setting of this section; A-9), let Z kill the six columns
x, Ax, Cx, A^2x, CAx, C^2x, and suppose (H): Cx = la Ax whenever tf = la Jf. Then there is no relation
a(C)x+b(C)Ax+g A^2x = 0 with deg a <= 2, deg b <= 1, not all coefficients 0.*
Proof: that of [16b], Lemma 3, with these changes. Monomials and the case a1 = 0 with two powers t^m, t^m' of u = J^2 f:
use (Mo) for x and for y = Cx-(m-1)Ax (Zy = ZCx-(m-1)ZAx = 0, ZCy = ZC^2x-(m-1)ZCAx = 0, Cy = m'Ay, and the
polynomial of y is a nonzero multiple of t^(m'-1)); y is in E_(k+1), so for k = 7 this uses (Mo) with k = 8 (A-7).
Case a1 != 0: s1 = first stage with Ax != 0 is explicit, since (ZAx)_(s1) = a_(s1,s1)^2 (Ax)_(s1) and ZAx = 0 (A-8; only
this last sentence of (X)(ii) is used, not its hypothesis about F_(k+2)); then every formula at s1 in [16b] holds verbatim ((A^2x)_(s1) = a_(s1,s1)(Ax)_(s1) = 0,
(A^2Cx)_(s1) = a_(s1,s1)(ACx)_(s1) = 0), giving c_(s1) = z and b(z) = 0. The identities used to multiply the relation by A
need Zx = ZAx = ZCx = 0. s2 = first stage with A^2x != 0 is explicit, since (ZA^2x)_(s2) = a_(s2,s2)^2 (A^2x)_(s2) and
ZA^2x = 0 (A-8); then
(ZAx)_(s2) = (z-c_(s2))(A^2x)_(s2) gives c_(s2) = z, and the new relation at s2 gives a'(z)(A^2x)_(s2) = 0 with
a'(z) = a2 z != 0. QED
(A-9: with f in T_k (f(0) = 0), u = J^2 f has lowest power r >= 3, as in [16b]. Check A notes that the steps also work
with r >= 2 (a0 = 0, b0 = -(r-1)a1 != 0) [P, check A], so the assumption f(0) = 0 is not essential.)
*Difference:* [16b] needs only Zx = ZAx = ZCx = 0; DIRK needs ZA^2x = 0 at s2 (a stage with a_(s2,s2) = X/c' != 0
satisfies all other equations: [L2], Section 5, item 2, `../lower2/special_steps.py`), and ZCAx = ZC^2x = 0 for the
two-power case. These columns lie in F_(k+4), one degree higher than anything [16b] uses.

**Exchange of stages.** If a_(i+1,i) = 0 (1 < i < 29), exchanging the stages i, i+1 (with their diagonal entries) gives a
DIRK tableau with the same words b w eta. Unchanged.

## 3. Map of the ingredients of [16b] and whether they transfer

[16b] = `../../one_more/order16_29b/NOTES.md` (checked three times), with CE = `../../checks/order16_end/CHECK.md`, Section 3
for the first ten stages. "Transfers" means: the same statement, with every degree raised by one, is proved here.

| ingredient of [16b] | DIRK(18,30) analog | status |
|---|---|---|
| Prop. 1: bA = b(1-C), reflection, dims 5,7,9,11, e in E_8, K | type O at both ends by the count; d_6..d_9 = 5/6,7,9,11; e in E_9, K9 | **transfers [P]** (Section 1) |
| 2.2: dims of L_k(s) from the pivots of the other end | same formulas, 21-s, 18-s, ... | **transfers [P]** (Section 1 (d)) |
| K: K_j != 0, gcd(K,JK) = t, K not in t^2 P | K9: the same | **[X]** (`k9.py`) |
| (K0) with F_2 | [D] Lemma 4(b) with F_3 | **transfers** (used only for k >= 7) |
| (Fa) | (Fa) | **transfers [P]**, simpler proof |
| (D), exchange of stages | same | **transfer** |
| Z = A^2-CA+AC strictly lower triangular | Z lower triangular, Z_ii = a_ii^2 | every use must be redone: rZ = 0 or Zx = 0 now also forces an explicit stage ((X) in Section 2); every support shift ("Ax vanishes one stage later") holds only at explicit stages |
| (KK): a row of R_8 with rA = 0 acts as 0 | rows of R_9 with rA = ka r: acts as 0 if ka = 0 or Q(ka) != 0 | **transfers at explicit stages [P]**; at implicit stages settled over R and Q, since Q has no real root [X] (B-5); open only over fields in which Q has a root (e.g. C) |
| (Mo) needs Zx = 0 | needs Zx = ZCx = 0 | **[P]**, one more degree (k <= 8, A-7) |
| Lemma 3 needs Zx = ZAx = ZCx = 0 | needs Z on x, Ax, Cx, A^2x, CAx, C^2x (columns of F_(k+4)) | **[P] with the stronger hypothesis**; for x = v in E_6 these are columns of F_10, which the count does not control: **open** |
| Section 3 (pivots): openings I, II, states alpha, beta, gamma, d_4 = 4; ze_7 <= 11, ze_8 <= 13 | ze_8 <= 11, ze_9 <= 13 at both ends | **open.** No classification of DIRK openings exists. More cases: d_6 = 6 (growth one at k = 6, families S1, S2 of [D], Lemma B(ii)); (d_3,d_4,d_5) in {(1,2,3),(1,2,4),(1,3,4)} for d_6 = 5, more for d_6 = 6; interleaved orders and implicit stages ([L2], Section 5, item 3) |
| CE, Theorem 2 (type B with d_7 = 9 has d_8 >= 12) | "type B" DIRK ends | **not known whether an analog is needed**; the [M] samples of Section 4 suggest that generic DIRK ends with d_9 = 11 are of type A [H] (A-10) |
| Lemma 4, Prop. 5, Cor. 6, Lemmas 7, 8, Prop. 9, Lemma 10, end of proof (the middle, stages 11 to 18) | stages 12 to 19 | **open.** See "the middle" below |
| type O / type N | | **settled**: type N is excluded at 30 stages by the count (Section A) |

**The middle does not transfer stage by stage** ([P] for the dimension formulas; the placement of v and of the planes
assumes that the DIRK analogs of [16b], Prop. 5 and Prop. 9 hold [H]; item 2 of Section 4 confirms the placement of v
for single ends [M]). With (T_D): ze'_8 <= 11, ze'_9 <= 13,
Section 1 (d) gives dim L_9(s) = 21-s (s <= 19) and dim L_8(s) = 18-s (s <= 17), and dim E_(k+1) = dim E_k(explicit)+1.
So dim L_(k+1)(s+1) (DIRK) has the formula of dim T_k(s) in [16b]: *on the left, the DIRK structure is the explicit one
moved by one stage* (v in L_6(12) starts at stage 13, not 12; the planes of Prop. 5 sit at the stages 15, 16, 17 instead of
14, 15, 16). *On the right the stage numbers from the end are the same*, so the right blocks sit at the same absolute
stages as in [16b] (31-i' = 30-(i'-1)). Hence the two blocks of Lemma 10 meet in the **two** stages 15, 16 (explicit: in
stage 15 only), and the triples of Prop. 5 are {15,16,17} (left) and {14,15,16} (right) instead of the same triple
{14,15,16}. The contradiction of Prop. 5, Step 5 ({z,z,0} against {1-z',1-z',1} on the same three stages) is therefore not
available as it stands: the multisets {z,z,0} on {15,16,17} and {1-z',1-z',1} on {14,15,16} can both hold, for example
with c_15 = c_16 = z, c_17 = 0, c_14 = 1 and z' = 1-z (A-12), or, with z = z' = 1 (the multisets {1,1,0} and {0,0,1}),
c_15 = 1, c_16 = 0, c_17 = 1, c_14 = 0 (B-6) [P]. (The earlier wording "{1,1,0} on 15,16,17 and {0,0,1} on 16,15,14", read
in the listed order, gave stage 15 the nodes 1 and 0; the node sets are multisets, placed "in some order" as in [16b],
Step 5.)
The end of the proof (Section 7 of [16b]) uses the common stage 15; with two common stages there are more equations, so
a contradiction is plausible, but it has to be derived anew.

## 4. Single ends modulo a prime [M]: what a DIRK end with d_9 = 11 looks like, and K9

Programs: `open_k.cpp` (a copy of `../lower2/open.cpp` with one added linear equation: rows of stages with target order
>= KO must kill K9; KDEG=8 uses the explicit K instead), `modtools.py`, `addstage.py`, `ustruct.py` (exact linear algebra
modulo P on dumped ends). open.cpp builds type-O ends stage by stage over F_P with prescribed orders, for all pairs
(a_ii, c_i), one random solution each, and keeps only ends whose words span all stages (minimal); it is a random search,
not an enumeration. "General position": orders 2,3,4,5,5,6,6,7,7,8,8 at the stages 2..12 and >= 9 afterwards, i.e.
Piv F_8 = {2..10}, Piv F_9 = {2..12} (the analog of the explicit ends with Piv F_7 = {2..10}, Piv F_8 = {2..12}).
All searches of this section used test (T) of `../lower2/open.cpp` (the polynomials not yet killed can still be killed by
the later stages), which `open.cpp` and `open_k.cpp` apply by default (TEST=1; TEST=0 switches it off) (B-7).
*Caveat on small primes (B-8) [X].* 4862 = 2*11*13*17 and 19448 = 2^3*11*13*17, and 13 divides the coefficients of
t^4..t^9 of K9. The programs reduce the integer coefficients of K9 directly, so K9 mod 17 has degree 7 and K9 mod 13 has
degree 3 (t + 8t^2 + 5t^3). The K9 runs at P = 13 and 17 (items 3, 4, 5 and F17 below) therefore test a polynomial of lower
degree: they are valid as necessary conditions for tableaux with good reduction, but their statements about structure and
frequencies concern the degenerate reduction. Also Q of (KK) has the root 11 modulo 19 (and 8, 25 modulo 31). K9
experiments should use P >= 23 (K9 keeps degree 9, and Q has no root modulo 23).

1. **Without K9, ends in general position with d_9 = 11 and 20 stages are easy to find** (6040 in 26 s modulo 17) [M].
   *Reproduced by check B (CHECK.md Section 4, added 2026-12-12) [M]: at P = 17 and 19, all 7 of its 14-stage ends
   extend to 20 stages with d_8 = 9, d_9 = 11; 6 of the 7 are degenerate (no v0, R_9 rows not injective) and fail the
   faithfulness filter at stage 14; one (P = 19) has exactly the structure of item 2 and extends faithfully to 20 stages.
   Explicit control with the faithfulness filter: no faithful explicit end reached 16 stages (one passed stage 14);
   the explicit control depends on the acceptance rule (test (T) here, the faithfulness filter in check B); small samples.*
   Explicit control (DIAG0=2, orders 1,2,3,4,4,5,5,6,6,7,7,8,...): no end gets past stage 14 in general position, as CE,
   Theorem 2 predicts for generic (type B) explicit ends. This control depends on test (T) (B-7): without it, check B's
   explicit general-position ends reach 20 stages easily, with d_8 = 11, but they are degenerate (rows of R_8 act as 0;
   dim U_8(m) stays 6-7); with a faithfulness filter (R_7, R_8 act injectively) instead, 2 of 2 explicit heads had no
   stage 13 [M, check B]. Interpretation [H, from these [M] samples] (A, Sections 3-4): the generic DIRK end behaves like a
   special (type A) explicit end, not like a generic one.
2. **Structure of general-position DIRK ends** (`ustruct.py` on dumps, P = 17, every sample looked at) [M]:
   dim U_6(m) = 2, 1, 1, 0 for m = 10, 11, 12, 13; U_6(11) = U_6(12) = <v0>; U_7(12) = Q_1(v0) = <v0, t v0, J v0>;
   U_8(12) = Q_2(v0) = <v0, t v0, t^2 v0, J v0, tJ v0, J^2 v0> (dimension 6); U_9(12) = T_9. So the column v of
   L_6(12) starts at stage 13: this is the explicit type-A structure of [16b], Sections 4 to 7 (v in T_5(11), dim Q_2 = 6),
   one stage later, as predicted in Section 3. Reproduced by check B at P = 17 with its own code (`endmod.py`,
   `structure.py`) [M]. Check B also found that 12-stage heads in general position often have U_6(12) = 0 (3 of 4
   samples) and then admit at most one stage 13 and no stage 14; so this structure describes the ends that can be
   extended, not every general-position head (the samples here were extendable 14-stage dumps).
3. **Stage 13 and 14** (`addstage.py`: all pairs (a_13, c_13); a stage is accepted only if the words still span) [M]:
   for the 13-stage truncations of 6 control ends (no K9), the stage 14 of order >= 9 is explicit and its node lies in a set
   of one or two elements, which contains the node of stage 13 when it has two (about 200 of the 289 pairs (a, c) solve the
   linear equations, but all except these make the words dependent, i.e. the tableau reducible). For 6 ends with K9
   imposed at stage 13, no stage 14 of order >= 9 exists (every candidate makes the words dependent), and the one
   candidate that exists without K9 does not kill K9. (These runs were at P = 17, where K9 has degree 7; B-8.) The node
   prediction was reproduced by check B [M] (stage 13 at (a,c) = (0,14) or (0,16) only, out of 289 pairs).
   *Negative control for (Mo) [X]:* A = [[0,0],[1,1]], C = diag(0,2), x = (1,1): Cx = Ax != 0 and Zx = 0, but ZCx != 0.
   So the argument of (Mo) of [16b] (Zx = 0 alone) fails for lower triangular A; this is not a counterexample inside a
   tableau of order 18 (checks A and B). The stage is an implicit midpoint stage (c_2 = 2a_22); that such stages are the
   kind of stage 2 that DIRK ends have rests on the [M] samples.
4. **Searches with K9** (workstation, 30 to 50 min per run): ends with K9 and 20 stages in general position exist modulo
   17, but all of them are degenerate: dim U_9(m) stays 7 from stage 14 on (the rows of the stages 15..20 act as 0 on
   T_9 modulo earlier ones), U_8 stays 5 from stage 13 on, and the stages 13..20 are implicit. In a method with 30
   stages, dim L_9(s) = 21-s for s <= 19 if ze'_8 <= 11 at the other end (Section 1 (d)), so U_9(s) = 21-s: if
   ze'_8 <= 11 at the other end (which is part of (O1), open), these ends cannot occur there (check A). With the necessary
   conditions "R_8(m) faithful for m <= 18 and R_9(m) faithful for m <= 20"
   (KZERO): no end gets past stage 13 modulo 17 (several runs, see the log list below), while without K9 the same
   conditions give 14185 complete ends in 30 s (control). All these K9 runs were at P = 17, where K9 has degree 7 (B-8).
   Not rechecked by check B.

**Conjecture G, and why the evidence for it is weak.** *Statement:* a type-O DIRK end in general position, with stages 13,
14 of order >= 9, R_8(14), R_9(14) faithful and rows of R_9(14) killing K9, does not exist. In a 30-stage tableau whose
left end is in general position the hypotheses hold if the other end has ze'_9 <= 16 and ze'_8 <= 16 (Section 1 (d):
dim L_8(14) = 4, dim L_9(14) = 7, and L_k(14) = U_k(14) since 14 >= ze_k). The searches of item 4 support it, **but the
following model suggests [H] that the obstruction at stage 14 is only one of codimension two, not a structural one** (A-11):

5. **The v0 model** (`vnodes.py`, `vmodel.py`) [M]. Suppose U_8(12) = Q_2(v0) and U_9(12) = T_9 (item 2). An explicit stage
   of order >= 9 with node y after stage 12 has a functional f on T_9 with f(Jw) = 0 and f(tw) = y f(w) for w in Q_2(v0).
   For the dumped ends this predicts the nodes exactly: such f exists (and is unique) for exactly three nodes 0, y1, y2,
   the stages 13 and 14 of the control ends have their nodes among y1, y2, and the K9 ends of item 3 use the one of y1, y2
   whose f kills K9 (12 of 12 ends). For random v0 in F_P^6 (P = 13, 17, 31; 3000-4000 samples each): among the v0 with
   two nonzero nodes in F_P, a given one kills K9 with frequency about 1/P, and **both kill K9 with frequency about
   1/P^2** (5 of 1012+189+5 at P = 13, 7 of 1364 at P = 17) [M]. (At P = 13, 17 K9 has degree 3 and 7, B-8.) Check B,
   with its own code (`v0model.py`, 4000 random v0 per prime), found among the v0 with nodes {0, y1, y2} both f killing K9
   in 11/1167 (P = 13), 5/1326 (17), 10/1438 (19), 2/1532 (23), 1/1602 (31), and one or more in about 2/P, consistent
   with about 1/P^2 [M]; with a random v in place of v0 the model gives only the node 0 (negative control). So in the v0
   model two explicit stages 13, 14 that both kill K9 presumably exist on a set of codimension two in v0 [H, from the [M]
   frequencies] (A-11) (and for the degenerate v0 with dim Q_3(v0) < 9, at every node). The
   searches of item 4 sampled too few ends on which the first condition holds (about 15) to meet a set of codimension
   two. Whether the v0 that come from actual openings meet this set is not known; the openings have several parameters,
   so I expect that they do, and that the obstruction (if any) appears only at the stages 15 to 20, as the count of
   [C] (explicit: "overdetermined by one") suggests. **Conjecture G is therefore not recommended as the next step.**

6. **Count [C]** (rule of `../../moderate/explicit18two/NOTES.md`, Section 5: an explicit stage of order j has
   u_j-2u_(j-1)+u_(j-2) parameters, u_j = dim U_j). After stage 12 in general position (u_7, u_8, u_9 = 3, 6, 9) the
   stages 13, 14, 15, 16 have 0 parameters each (finitely many nodes; item 5), so K9 costs one condition on the opening at
   each of them; the stages 17 to 20 have free nodes. A general-position opening has about 6 visible parameters after
   stage 12 (`../order18/NOTES.md`, Section 1, for ends with d_8 = 9). So **single ends with K9 are expected to exist in a
   family of dimension about 2** [C], and an exclusion of 30 stages needs both ends, as in [16b]. (For explicit order 16
   the corresponding single ends are "overdetermined by one" according to `../../one_more/order16_30/`; the two counts
   disagree, so the correspondence [C] of explicit18two does not hold here in this crude form, or one of the counts is
   off. Not resolved.)

## 5. Files, how to reproduce, jobs

Laptop (each under one minute unless stated), from this folder:

    python3 typeN_bounds.py                       logs/typeN_bounds.log     Section A (imports ../../checks/dirk_lower2b/bounds2b.py)
    python3 k9.py [PRIME]                         logs/k9.log               K9, <K9>, gcd(K9, JK9) (sympy; log: PRIME = 1009) (A-13)
    clang++ -O2 -std=c++17 open_k.cpp -o OUT/open_k    (build outside the repository)
    KO=9 KZERO=8:13,...,9:20 DUMP=f OUT/open_k 17 SEED SECONDS 2 3 4 5 5 6 6 7 7 8 8 9 9 9 9 9 9 9 9
    python3 ustruct.py DUMP N                     Section 4, item 2
    python3 addstage.py DUMP 9 [1] [13]           Section 4, item 3 (all pairs (a,c) for one more stage)
    python3 vnodes.py DUMP N;  python3 vmodel.py P N        Section 4, item 5
    python3 g_test.py DUMP N 0|1                  stages 13 and 14 for 12-stage ends (workstation)
    python3 realization/dirk/order18_30/dims_stored.py   (from the repository root; logs/dims_stored.log)   dims of stored DIRK methods, orders 18-22

`dims_stored.py` [N]: no stored DIRK method of order 18 to 22 has d_9 = 11 at an end (smallest d_9 = 12), while stored
explicit methods of orders 20 to 23 have d_8 = 11 at the right end (CE, Section 6). `logs/dims_stored.log` covers 10 of
the 16 stored files of orders 18-22: it omits the three record order-18 tableaux in `../order18b/methods/`,
s36_p19_second and s43_p21_second. Check B (`stored_methods.py`, all 16 files) found that the claim holds for all 16
(smallest d_9 = 12) and that its values agree with this log on the 10 files listed there [N] (B-4).
Workstation folder `rk_dirk18_30` (cores 22, 23, 24; open_k jobs with a 4 GB cap): logs `logs/*.log`, dumps `dumps/`,
PIDs in `pids.txt`. Runs: k17, k19, c17 (PRE=11, stopped by PID after 15 min: PRE=11 rarely completes the random part);
K17b, K19b, K23b (dumps of K9 ends without faithfulness; stopped by PID; K17: 523 degenerate ends, item 4);
F17, F19 (K9 and faithful R_8, R_9; F19 stopped by PID); pats.sh (non-general order patterns, K9 and control) and gt.sh
(g_test at P = 17, 19, 23). Results of the last ones [M], all weak:
- F17 (K9, faithful R_8(13..18), R_9(13..20), P = 17, 17 min): no end past stage 13 (K9 mod 17 has degree 7, B-8); F19
  was stopped after 15 min.
- gt.sh: P = 17: control (no K9) 40 ends, 10 with a faithful genuine stage 13, **0** with stages 13 and 14; with K9 80
  ends, 5 with stage 13, 0 with 13 and 14. P = 19: control 11/40 and **1**/40; K9 0/80 and 0/80. The control reaches
  stage 14 so rarely (two nodes in F_P are needed) that the K9 result says nothing; see item 5. (At P = 17 K9 has degree
  7, and at P = 19 Q has the root 11; B-8.)
- pats.sh: stopped during its first pattern (no output). The non-general order patterns were not tested.
All jobs were stopped by their recorded PIDs at 22:44 (workstation time); none is running. Cores 22, 23, 24 are free.
Not done: an exhaustive enumeration of ends (as in `../../one_more/order16_30b/`), a search for joined pairs of ends,
any msolve computation (no finite polynomial system was reached).
