# Explicit order p with s stages and DIRK order p+2 with s+1 stages: is there a map between the tableaux?

Date: 2026-12-11. One AI agent.
Checked twice (checks/erk_dirk_map_a, checks/erk_dirk_map_b); corrections applied 2026-12-12.
(`../checks/erk_dirk_map_a/CHECK.md`, arguments, corrections 1-18, cited as [A-n]; `../checks/erk_dirk_map_b/CHECK.md`,
recomputation with independent code, corrections C1-C4, cited as [B-Cn]; other statements of the checks are cited by
section, e.g. [A, D3], [B, claim 4].)
Labels: [P] proved here by hand; [X] exact computation; [M] modulo a prime; [N] numerical; [Q] quoted (location given);
[H] hypothesis or heuristic; [C] the correspondence of `../moderate/explicit18two/NOTES.md`, Section 5.

Notation as in `writeup/proof/short_proofs.tex` and `../dirk/lower/NOTES.md`: A, b, c = A1, C = diag(c); J = integral
from 0, t = multiplication by t; F_k = columns of words of length <= k with polynomial 0, d_k = dim F_k; Fh_k, dh_k the
same for rows (computed as F_k of the reflected tableau). ERK = explicit method; DIRK = A lower triangular, any diagonal.
*Type O* at the start: a_11 = c_1 = 0; at the end: a_nn = 0, c_n = 1. V_k = polynomials of degree <= k that vanish at 0.
*Combined order* of stage i (`figures/structure/rkstruct.py`): the largest j such that some row ending at stage i is
orthogonal to F_j (i is not a pivot of F_j). *Riemann-Liouville integral* I^al_xi: f -> int_0^xi f(t)(xi-t)^(al-1)dt/Gamma(al);
al = 1 is the integral over [0, xi], al = 2 the double integral, al = 0 (limit) the value f(xi). A row r acts on V_k by
f -> r f(C) 1; its moments are r(t^j) = sum_i r_i c_i^j. For I^al_xi, r(t^(j+1))/r(t^j) = xi (j+1)/(j+1+al).

## 0. Summary

1. **Profiles [N].** d_k(ERK) = d_(k+1)(DIRK) and dh_k(ERK) = dh_(k+1)(DIRK) for all k <= p-1 hold exactly for the
   pairs (12,19)/(14,20), (13,22)/(15,23), (14,25)/(16,26), (16,31)/(18,32) (two or three files each); for
   (15,28)/(17,29) and (17,35)/(19,36) they differ at one degree on each side; the sums of d and dh together are equal,
   the sums of d alone and of dh alone differ by one (in opposite directions at the two pairs) [B-C1]. Stage by stage,
   the left ends match with the **same** stage index (ERK stage i of combined order j, DIRK stage i of combined order
   j+1), the right ends with the same distance from the end. Exceptions: swaps of two stages (neighbors, or stages i
   and i+2 with stage i+1 matched), and at the two pairs with unequal profiles one unpaired mismatch at each end, which
   is the profile difference itself [B-C2]. Matched in this way, all s explicit stages are paired, and the unpaired
   DIRK stage is the last one from the left and the first one from the right; that "the extra DIRK stage sits in the
   middle" is an interpretation [H], not shown by these lists [B-C3]. (Section 1.)
2. **No tableau map in the direction DIRK -> ERK, and no transfer of exclusions ERK -> DIRK in general [P + X]
   [A-1].** Explicit order 8 with 10 stages does not exist, already for linear problems, over every field of
   characteristic 0 ([Q] `short_proofs.tex`, Theorem "Order 8"; proof read by check A [A, A3]), while Zhang's real DIRK
   method of order 10 with 11 stages exists: all 1205 rooted-tree conditions through order 10 hold exactly in the ring
   of his coefficients [X] (check A, A1); the root is real by an exact sign change for k [X] and by sign changes at
   about 118 digits for r8, r9 [N]; independently, at 300 digits all 1205 hold to 7.5e-298 and all 1842 of order 11
   fail [N] (check B). It has type O at both ends and exactly the dimension profile that equality in the explicit
   (8, 10) count requires (d_(k+1)(DIRK) = d_k(ERK, equality case) = k-1 for 1 <= k <= 4, at both ends [A-2]). So the
   counting correspondence holds, but the explicit exclusion does not transfer: "ERK(p, s) excluded => DIRK(p+2, s+1)
   excluded" is false at (p, s) = (8, 10) both for linear problems and for classical order [P + X] (A, A4). The same
   happens at explicit order 10 with 14 stages (excluded over every field of characteristic 0, F 41) against Zhang's
   real DIRK of order 12 with 15 stages (degree-216 field, [Q] `../zhang_review/DIRK.md`, line 35; all 7813 trees
   modulo 131 [M]; not checked in characteristic 0 in this project) [A-3]. (Section 3.)
3. **What differs at the tableau level [P + N].** In every explicit method whose opening is minimal (d_j = j-1 for
   j <= 4, p >= 8, the hypothesis of the opening lemma; e.g. all stored ERKs of orders 12-17) the rows of stages 4, 5
   act on polynomials as the integral over [0, xi] and the value at xi, with c_4 = c_5 = xi (the opening lemma)
   [A-6]. In every stored DIRK
   partner the rows of the same stages 4, 5 act as **Riemann-Liouville integrals** I^(al+1)_xi and I^al_xi with the
   same xi = c_5, but with a free order al, often not an integer (left/right ends: 4 / 1.33 at order 10, 0 / 0.26 at
   order 14, 0 / 0.28 at 15, -0.75 / -2.11 at 16, 0.27 / 0.98 at 17, 0 / 4.50 at 18, 0 / 2.91 at 19), and then
   **c_4 + (al+1) a_44 = c_5** instead of c_4 = c_5. A short computation (Lemma R) gives xi = c_m + al a_mm for a row of
   stage m acting as I^al_xi (k its combined order; needs al != -k [A-4] and the uniqueness hypothesis of the lemma);
   with (D) it shows that a_44 = 0 forces al = 0, which is the explicit case, under these hypotheses: a_55 = 0; the
   rows at stages 5 and 4 are unique as in Lemma R; no nonzero row on stages 2, 3 is orthogonal to F_(k-1) [A-6]. For
   an ERK they follow from `lem:prefix`; for a DIRK they are properties of the stored methods [N], not proved in
   general. In the DIRK families al changes to first order along the tangent space at (10,11) and (14,20) (at (14,20)
   independently at the two ends), while it stays 0 along the explicit (12,19) family [N]; that al is a coordinate of
   the family holds if these points are smooth on the component with the explicit stages kept explicit [H] [A-16].
   [H] This extra freedom is what removes the arithmetic contradiction of the explicit proof at order 8. (Section 2.)
4. **Dimensions of the solution sets mostly agree [X, N, H].** At low orders, where all solutions can be
   computed, the dimensions agree: 0/0, 1/1, 2/2, 2/2 for (1,1)/(3,2), (2,2)/(4,3), (3,3)/(5,4), (4,4)/(6,5) [X for
   the pairs (1,1)/(3,2), (2,2)/(4,3) and for ERK (3,3), (4,4); N for DIRK (5,4), (6,5)], for DIRKs with a_11 = 0. With
   type O at the end as well (the class of all stored partners) DIRK (5,4) has dimension 1 [X], so the agreement at
   (3,3)/(5,4) does not hold for that class; DIRK (6,5) with type O at the end has dimension 2 [N] [A-12]. At the
   paired records (linear problems) the explicit methods have tangent dimension 10, 13, 16, 17, 19 (orders 12-16) [N]
   and show no obstruction at second order; that these are the dimensions of the families near the points (smooth
   points) is [H] [A-13]. The DIRK partners are singular points [N], because their explicit stages cannot be made
   implicit to second order: at Zhang's (10,11) and at DIRK (14,20) the second-order conditions are exactly
   x_i^2 = 0, one for each explicit middle stage i (x_i the speed of a_ii; mixed terms vanish), so the second-order
   tangent cone is the tangent space of the family with these stages kept explicit [N] (both checks at (10,11), check
   B at (14,20); [A, D3], [B, claim 4]); at (18,32) only the number of conditions (one per explicit middle stage) is
   known [N], its interpretation is [H] [A-14]. Keeping the explicit stages explicit, the DIRK tangent dimensions are
   10, 13, 16, 17 (equal to the ERK ones) and 18 (one less than 19) [N] (Section 4). So the tangent dimensions of the
   explicit method and of the DIRK partner with its explicit stages kept explicit agree at four of five pairs [N]; that
   these are the local dimensions of the solution sets, i.e. that the parameter count of [C] holds for actual families,
   is [H] [A-15].
   At (8,10)/(10,11) the DIRK family has tangent dimension 5 (second-order cone of dimension 5, [N]) and the explicit
   one is empty.
5. **Exact operator maps are impossible [P].** A map that identifies the polynomials of the two methods so that J and t
   go to linear combinations of J and t is, up to scaling, a rescaling of time composed with J^e for some e >= 0
   ("DIRK polynomial = J^e of explicit polynomial"), and in all cases J goes to a multiple of J (b = 0) [A-10]; for
   e = 1, t goes to t - J. (Section 5 proves this for e in {0, 1}; check A checked the general case by hand, not written
   out here [A, C2].) Realized by an invertible matrix on the stages (equal numbers of stages), these maps keep A
   nilpotent; between s and s+1 stages (an injective L) they allow at most one nonzero diagonal entry of A', i.e. at
   most one implicit stage [A-11]. Since the stored DIRKs have many implicit stages (7 at (10,11)), no exact map of
   this kind exists between the stored pairs. Removing the diagonal of a stored DIRK does not give an explicit method
   of order p either (at most order 5, i.e. nothing beyond the trivial count) [N]. (Section 5.)
6. **Implications (Section 6).** The correspondence [C] is one between the counting frameworks (dimensions of F_k,
   pivots, rows of each order, the moment recursions), not between tableaux. [H] Statements proved only from the
   framework appear to transfer with the index shift (supported by examples, F 49 against F 58); statements that use
   integrality (C diagonal with A nilpotent: node equalities, evaluation functionals, "monomial" arguments, the final
   arithmetic) need not transfer, and order 8 shows that such a statement can be true for ERK and false for DIRK
   [A-18]. **So the ERK(16,29) proof does not give DIRK(18,30) automatically;** each
   step that uses explicitness must be redone with the al-deformed functionals (being done in `../dirk/order18_30/`).
   DIRK records do not give explicit methods. The direction ERK(p,s) -> DIRK(p+2,s+1) is not contradicted by any known
   pair (every known explicit (p, s) with p <= 19 has a known DIRK partner with s+1 or fewer stages), but no
   construction was found.

## 1. Task 1: dimension profiles and per-stage orders of the stored pairs [N]

Program `profiles.py` (uses the fixed-point linear algebra of `figures/structure/rkstruct.py`, 800 bits; ranks with a
gap of at least 1e10 between accepted pivots and rejected numbers; the gaps are printed). Log `logs/profiles_3.log`.
Files: ERK (12,19) `search/solutions/s19_p12_realization_{smallcoef,balanced}.txt`; (13,22)
`search/solutions/s22_p13_realization_first.txt`; (14,25) `search/solutions/s25_p14_realization_{small,first}.txt`;
(15,28) `search/solutions/s28_p15_realization_first.txt`; (16,31) `search/solutions/s31_p16_realization_first.txt`; (17,35)
`search/solutions/s35_p17_realization_first.txt`. DIRK (14,20) `dirk/order14_nonlinear/methods/s20_p14_{first,second}.txt`;
(15,23) `dirk/order15/methods/s23_p15_{first,second}.txt`; (16,26) `dirk/order16b/methods/s26_p16_{first,small}.txt`;
(17,29) `dirk/order17/methods/s29_p17_first.txt`; (18,32) `dirk/order18b/methods/s32_p18_{first,second,small}.txt`;
(19,36) `dirk/order20/methods/s36_p19_first.txt`. All DIRKs have type O at both ends (a_11 = c_1 = 0, a_nn = 0, c_n = 1);
all explicit methods have c_s = 1.

| pair | d_0..d_(p-1) (ERK) | d_1..d_p (DIRK) | dh | extra DIRK value d_(p+1) |
|---|---|---|---|---|
| 12,19 / 14,20 | 0,0,1,2,3,5,7,10,12,14,16,17 | same | same | 18 = 17+1 |
| 13,22 / 15,23 | 0,0,1,2,3,5,7,10,13,15,17,19,20 | same | same | 21 |
| 14,25 / 16,26 | 0,0,1,2,3,5,8,10,13,16,18,20,22,23 | same | same (dh: ..,5,7,9,13,..) | 24 |
| 15,28 / 17,29 | 0,0,1,2,3,5,**7**,10,13,16,19,21,23,25,26 | d_7 = **8** | dh_8 = 13 vs dh_9 = **12** | 27 |
| 16,31 / 18,32 | 0,0,1,2,3,5,7,10,13,16,19,22,24,26,28,29 | same (all three DIRK files) | same | 30 |
| 17,35 / 19,36 | ..,7,**10**,13,17,.. | d_8 = **9** | dh_9 = 16 vs dh_10 = **17** | 34 |

In the header, p is the *explicit* order: "d_1..d_p (DIRK)" are the DIRK values shifted by one degree, and the extra
DIRK value d_(p+1) is d_(p_DIRK - 1), p_DIRK = p+2 [B-C3]. All values of this table were recomputed with independent
code by check B (rank gaps: accepted >= 5e-15, rejected <= 4e-82) [N] [B, claim 1].

So the profiles of the DIRK partner are the explicit profiles shifted by one degree, with one more value at the top
(d_(p+1) = d_(p-1)+1, i.e. one more stage), exactly for four pairs and up to one exchange of a unit between neighboring
degrees for the other two. The direction of the exchange differs [B-C1]: at (15,28)/(17,29) the DIRK has one more at
the left (d_7 = 8 against 7) and one less at the right (dh_9 = 12 against 13); at (17,35)/(19,36) it is the opposite
(d_8 = 9 against 10 at the left, dh_10 = 17 against 16 at the right). So the sums of d alone (171 against 172, 250
against 249) and of dh alone (170 against 169, 247 against 248) differ by one; only the sums of d and dh together are
equal [B-C1]. At the cut through that degree the slack s - dim E_k - dh_(p-1-k) is 1 in both methods (not rechecked
by either check).

**Orders 18 to 21, where the DIRK record has as many stages as the explicit one** (`profiles_high.py`, log
`logs/profiles_high.log`): ERK (18,39) and DIRK (20,39): d_k(ERK) = d_(k+1)(DIRK) for k <= 8, and from k = 9 on the
DIRK value is one less (d_9 = 17 against 16, dh_9 = 16 against 15). ERK (19,43) and DIRK (21,43): equal for d_k, k <= 10,
and dh_k, k <= 8; then one less in the DIRK. So the DIRK records save their stage at the middle degree (9 or 10), on
the row side first; this is where `../moderate/explicit18two/NOTES.md` Section 5 locates the hidden parameters of the
explicit right ends. (This paragraph was not rechecked by either check.)

**Per-stage orders.** Combined order of each stage, from the left (pivots of F) and from the right (pivots of Fh):

    ERK  (16,31) left : 99,1,2,3,4,4,5,5,6,6,6,7,7,7,8,8,9,8,9,10,9,10,10,11,11,12,12,13,13,14,99
    DIRK (18,32) left : 99,2,3,4,5,5,6,6,7,7,7,8,8,8,9,9,10,9,10,10,11,11,11,12,12,13,13,14,14,15,16,99

ERK stage i of order j and DIRK stage i of order j+1, for the **same index i** (not i+1: stage 1 is explicit in both,
and the shift by one degree is not a shift by one stage). From the right the same holds with the same distance from the
end. (99 marks a stage that is not a pivot up to the largest k used here; check B, going to k = p+1 and p+2, finds
orders 15 for the last ERK stage and 17 for the last DIRK stage [B, claim 1].) The first version of this note said
that the DIRK stage of combined order p from the left (order p from the right as well) is the extra stage, "the stage
that the explicit method does not have". Correction [B-C3]: with k allowed up to p, the last ERK stage s also gets an
order (p-1) and matches DIRK stage s (order p), so the matching from the left pairs all s explicit stages and leaves
the last DIRK stage unpaired; from the right it leaves the first one unpaired. Which DIRK stage is "extra", and that it
sits in the middle of the tableau, is an interpretation [H], not shown by these lists.
Mismatches (pattern `xx` in the log), e.g. at stages 20, 21 the ERK (16,31) has orders
10, 9 (plus one: 11, 10) and the DIRK (18,32) has 10, 11, are not all swaps of two neighbors [B-C2]. Check B's list
of the stages where "ERK order + 1 = DIRK order" fails, given as (stage, ERK order + 1, DIRK order), right ends by
distance from the end [N]:

| pair | left | right |
|---|---|---|
| (12,19)/(14,20) | none | (11, 8, 7), (12, 7, 8) |
| (13,22)/(15,23) | none | none |
| (14,25)/(16,26) | (14, 9, 8), (15, 8, 9) | (14, 8, 9), (15, 9, 8) |
| (15,28)/(17,29) | (9, 7, 6), (17, 10, 9), (18, 9, 10) | (13, 8, 9), (16, 9, 10), (18, 10, 9) |
| (16,31)/(18,32) | (20, 11, 10), (21, 10, 11) | (16, 9, 10), (18, 10, 9) |
| (17,35)/(19,36) | (11, 7, 8), (24, 12, 11), (25, 11, 12) | (18, 10, 9), (21, 11, 10), (22, 10, 11) |

So the swaps at the right ends of (15,28)/(17,29) and (16,31)/(18,32) are between stages 16 and 18 (stage 17 matches),
and the two pairs with unequal profiles have in addition one unpaired mismatch at each end (stage 9 left and 13 right
at (15,28); 11 left and 18 right at (17,35)), which is the profile difference itself [B-C2].
The "own" stage orders (stage values of order q for linear
problems) are 1,2,2,.. (ERK) against 2,2,2,5,.. (DIRK): every DIRK stage has stage order >= 2, as d_2(DIRK) = 0 requires.

## 2. Rows as Riemann-Liouville integrals: the tableau-level difference [P, N]

Program `rows.py` (log `logs/rows_1.log`). For each stage m that is not a pivot of F_k (k its combined order) the row
r on stages 2..m, ending at m, orthogonal to F_k, is unique up to a factor. Its moments r(t^j), j = 1..k, are fitted
by I^al_xi (two unknowns, k-1 ratios: k-3 independent checks). Same at the right end with the reflected tableau.

**Observed [N]** (residual of the fit 1e-56 or smaller in every case below; at stage 4 one check, at stage 5 two):

| method | end | stage 4 row | stage 5 row | xi | c_4 + (al+1) a_44 - xi |
|---|---|---|---|---|---|
| ERK (all of 12..17) | both | (order 3: no check; integral by the lemma) | **I^0 = value at xi** | c_4 = c_5 | 0 (a_44 = 0) |
| DIRK (10,11) Zhang | left / right | I^5 / I^2.3307 | I^4 / I^1.3307 | 0.6 / 0.5262 | 1e-60 |
| DIRK (14,20) | left / right | I^1 / I^1.2550 | I^0 / I^0.2550 | c_5 | 1e-60, 3e-57 |
| DIRK (15,23) | left / right | I^1 / I^1.2789 | I^0 / I^0.2789 | c_5 | 4e-62, 1e-56 |
| DIRK (16,26) | left / right | I^0.2514 / I^-1.1071 | I^-0.7486 / I^-2.1071 | c_5 | 7e-60, 2e-60 |
| DIRK (17,29) | left / right | I^1.2693 / I^1.9800 | I^0.2693 / I^0.9800 | c_5 | 9e-60, 7e-61 |
| DIRK (18,32) | left / right | I^1 / I^5.5037 | I^0 / I^4.5037 | c_5 | 6e-60, 3e-60 |
| DIRK (19,36) | left / right | I^1 / I^3.9111 | I^0 / I^2.9111 | c_5 | 4e-60, 4e-58 |

Also: the row of stage n-1 of every DIRK acts as I^2_1 with c_(n-1) + 2 a_(n-1,n-1) = 1; in the explicit methods the
row of stage s-1 acts as I^2_1 too, but c_(s-1) is not 1. In all DIRKs a_55 = 0, so xi = c_5.
Check B recomputed the whole table with its own code (fits to relative misfit <= 2e-89, one-dimensional row space in
every case) and the stage n-1 statement at Zhang (10,11), DIRK (14,20), DIRK (16,26) and the control ERK (12,19)
(c_(s-1) = 0.7203) [N] [B, claim 3]; check A recomputed the openings of DIRK (14,20), (16,26), ERK (12,19) and Zhang
(10,11) [N] [A, B4].
The explicit stage s-1 (row I^2_1 with c_(s-1) != 1) does not contradict Lemma R below: its hypothesis fails there,
since the rows on stages 2..s-2 orthogonal to F_9 form a 2-dimensional space (ERK (12,19), check A, [N]) [A-5].

**Lemma R [P].** Let r be a row ending at stage m, orthogonal to F_k (k >= 3), acting on V_k as a nonzero multiple of
I^be_xi (xi != 0, **be != -k**, equivalently r does not vanish on V_(k-1)) [A-4]. Suppose the rows that end before m
and are orthogonal to F_(k-1) act on V_(k-1) as multiples of one functional. Then **xi = c_m + be a_mm**.
(For negative integer be, I^be_xi is read as the normalized functional f -> sum over j of the coefficient of t^j
times j! xi^(j+be)/Gamma(j+be+1) = I^be_xi(t^j), which is entire in be (1/Gamma = 0 at the poles) [A, notation].
The moment-ratio formula r(t^(j+1))/r(t^j) = xi (j+1)/(j+1+be) used in the fits needs r(t^j) != 0, i.e. no pole of
Gamma(j+1+be) for 1 <= j <= k; true for all values in this note [B, claim 3].)
*Proof.* rA - a_mm r and r(C - c_m) end before m and are orthogonal to F_(k-1) (AF_(k-1) + CF_(k-1) is in F_k). The
row rA acts as f -> r(Jf) and rC as f -> r(tf). For Riemann-Liouville integrals I^be(Jf) = I^(be+1)f and
I^be(tf)(xi) = xi I^be f(xi) - be I^(be+1) f(xi). So the two rows act on V_(k-1) as I^(be+1) - a_mm I^be and
(xi - c_m) I^be - be I^(be+1). I^be_xi and I^(be+1)_xi are independent on V_(k-1) (k-1 >= 2, be != -k), so the first is
not 0, and the second is a multiple of it: xi - c_m = be a_mm. QED
(Independence fails exactly for be = -k: then I^be_xi is a multiple of the k-th derivative, which vanishes on V_(k-1),
and on V_k it does not depend on xi, so xi is undefined; the normalized functionals of orders g and g+1 are dependent
on V_q exactly when g is an integer <= -(q+1) [X] (check A, `symbolic_check.py`) [A-4]. No stored case is near
be = -k. The proof was checked line by line by both checks [A, B1], [B, claim 3].)
For an explicit method a_mm = 0, so xi = c_m: a stage whose row is a Riemann-Liouville functional is centered at its
own node. For a DIRK the same recursion holds with a free order (`../dirk/lower/NOTES.md` Section 4.1, case al = 1:
(j+1-th) x_(j+1) = xi x_j with th arbitrary [Q]; th = -be here).
The order be is not forced to be an integer: the stored DIRKs have be = -0.7486, 0.2693, 0.2550, ... [N].
Remark [A, B5]: if r_5 A - a_55 r_5 = u r_4 and r_5(C - c_5) = v r_4 with scalars u != 0 and v (which the
uniqueness hypothesis gives), eliminating r_4 shows that r_5 acts as I^(-th)_xi with th = v/u and xi = c_5 - th a_55;
this is equation (3) of `../dirk/lower/NOTES.md` Section 4.1. So Lemma R is essentially that
equation, and the fits of the table above (residual 1e-56) test the computation rather than an extra property of the
methods.
*Where integrality comes from [P].* Hypotheses [A-6]: (i) a_55 = 0; (ii) the row of stage 5 orthogonal to F_k acts
as I^be_xi with xi != 0 and be != -k; (iii) the uniqueness hypotheses of Lemma R hold at stages 5 and 4; (iv) no
nonzero row on stages 2, 3 is orthogonal to F_(k-1). For an explicit method (iii) and (iv) follow from `lem:prefix`
when the opening is minimal (d_j = j-1, j <= 4, p >= 8); for a DIRK they are properties of the stored methods [N]
(checked in all files by check B [B, claim 3]), not proved in general. Without a_55 = 0 the argument breaks (the
stage-4 entry of r_5(C - c_5) is then r_54 be a_55). Apply Lemma R to the rows of stages 5 and 4 (orders k and k-1):
with a_55 = 0, Lemma R at stage 5 gives xi = c_5; then r_5 A ends before stage 5, is orthogonal to F_(k-1) and acts as
I^(be+1)_xi, so by (iii) the row of stage 4 acts as I^(be+1) with the same xi (this follows from the proof; it need
not be taken from the observations [A, B5]), and Lemma R at stage 4 gives xi = c_4 + (be+1) a_44. If a_44 = 0 (always
for an ERK), then c_4 = c_5, so by (D) (C is diagonal) the row r_5(C - c_5) vanishes at stage 4 and ends at stage 3 or
before; it is orthogonal to F_(k-1), and in these openings (F_(k-1) has the pivots 2, 3: d_3 = 2 for ERK, d_4 = 2 for
DIRK) no nonzero row on stages 2, 3 is orthogonal to F_(k-1), so r_5(C - c_5) = 0, i.e. -be I^(be+1) = 0 on V_(k-1);
I^(be+1) is not 0 there (else be <= -k-1 and r = 0 on V_k), so be = 0 (argument checked by check A [A, B6]). If
a_44 != 0, then c_4 != c_5 unless be = -1 [A-7], and nothing forces be. So the evaluation functional and the equal
nodes of the explicit opening are exactly the consequence of a_44 = 0 (under (i)-(iv)); one implicit stage (stage 4)
frees the order be.

**The order al changes to first order along the tangent space [N]; it is a coordinate of the DIRK family if the
point is smooth [H] [A-16].** `alphavar.py`: at the stored method (explicit stages kept explicit, so that it is very
probably a smooth point [H], Section 4) move by 1e-24 along each basis vector of the kernel of the Jacobian and
recompute al. This measures the derivative of al along kernel vectors of the Jacobian (first order); that al changes
along the solution set uses smoothness [A, D5]. Logs `logs/alphavar_*.log`.
- Zhang (10,11), tangent dimension 5: d al/d eps = -1e-3 .. -6e-4 at the left end and +1e-3 .. +3e-3 at the right end
  in four of the five directions (noise 1e-34); the ratio right/left is -1.6296 in all four, so to first order al_left
  and al_right move together, along one direction. Check B, with its own orthonormal kernel basis (dimension 5):
  the 2 x 5 matrix of derivatives of (al_left, al_right) has rank 1 (singular values 0.046 and 1e-58), ratio
  right/left -1.6295921 in all five directions [N] [B, claim 3]; the individual derivatives depend on the basis, so
  "four of the five directions" is not a basis-independent statement.
- DIRK (14,20), tangent dimension 10: d al/d eps of order 1e-7 at both ends in eight directions (noise 1e-31), with
  ratios right/left between -0.15 and -0.48: al_left and al_right vary independently. The value al_left = 0 of the
  stored method is not forced.
- Control ERK (12,19), tangent dimension 10: d al/d eps <= 2e-24 in all directions (noise level), i.e. al stays 0, as
  the opening lemma requires (it forces al = 0 on the whole explicit family [P] [A, D5]).
(The (14,20) and ERK (12,19) parts were not rechecked by check B.)

**Consequence [N for the examples; an informal statement, since no notion of map is defined, so not labeled P]
[A-9].** The explicit opening is the special case a_44 = 0 (which forces be = 0) of the DIRK opening, but at one
degree less [A-8]. Integer be also occurs with a_44 != 0: be = 4 at Zhang's left end, be = 0 at the left ends of
DIRK (14,20), (15,23), (18,32), (19,36) (table above). The DIRK opening has one more continuous parameter (be) at each
end. No map that preserves nodes or node equalities can exist between the two: the explicit method has c_4 = c_5
(equal nodes), while in the DIRK partner c_4 = c_5 - (be+1) a_44, which differs from c_5 when a_44 != 0 and be != -1
(e.g. DIRK (14,20) left: c_4 = 0.2235, c_5 = 0.3735, a_44 = 0.15 [A, B4]). The functionals of the rows do not always
distinguish the two: at the left ends with be = 0 listed above, the rows of stages 5 and 4 act as the value at
xi = c_5 and the integral over [0, xi], exactly as in the explicit opening; only c_4 != c_5 [A-9].

## 3. Existence: the order-8 and order-10 counterexamples [P, X, Q, M, N]

- [Q] `writeup/proof/short_proofs.tex`, Section "Order 8" (Theorem `thm:eight`; it uses only caterpillar conditions;
  check A read the proof and this summary of it [A, A3]): no explicit method of order 8 has 10 stages, already for
  linear problems, over any field of characteristic 0. The proof: equality in the count gives b mu^_1 = 0 and
  d_j = j-1 (j <= 4) at both ends; the opening lemma gives c_4 = c_5 = xi and c_6 = c_7 = xi', with rows acting as
  value and integral at xi, xi'; then xi' and (1+xi')/2 must both be roots of the cubic orthogonal to P_2 for the weight
  t(1-t), which is impossible.
- Zhang's real DIRK method of order 10 with 11 stages (exact coefficients in
  `../moderate/dirk/data/zhang_dirk10_11.json`, from his repository; all 1205 trees hold numerically, F 59).
  **[X] (check A, A1; corrections [A-1]):** read as elements of Q[k, r8, r9] modulo the three monic moduli of the file,
  all 1205 rooted-tree conditions through order 10 (and all 1023 caterpillar conditions) hold exactly in that ring,
  hence at every common root of the moduli, in particular at the real root selected by Zhang's brackets; A is lower
  triangular, c = A1, row 1 and column 11 of A are 0, c_11 = 1, a_ii = 0 exactly for i = 1, 5, 7, 11; negative
  control: all 1024 caterpillar conditions of order 11 fail. The root is real: k by an exact sign change [X], r8 and
  r9 by sign changes of polynomials with coefficients computed to about 118 digits, values about 1e-5 at the bracket
  ends [N]. Check B, independently at 300 digits [N]: all 1205 conditions through order 10 hold to 7.5e-298, all 1842
  of order 11 fail (largest 2.2e-6), type O at both ends, the same profile and implicit stages; its tests detect
  perturbations of single entries of size 1e-30.
  [N] here (`zhang10.py`, 80 digits, own evaluation of the caterpillar conditions): largest defect through order 10
  is 5.4e-78 (before printing); type O at both ends (a_11 = c_1 = 0; column 11 of A is 0, c_11 = 1);
  d = 0,0,0,1,2,3,5,7,8,9, dh the same (confirmed by both checks); implicit stages 2,3,4,6,8,9,10. Stored as
  `methods/zhang_dirk_s11_p10.txt`, printed to 75 digits: its entries differ from the exact values by up to 4.5e-74
  (a_11,7), and evaluated as stored its defects are up to 1.5e-74, not 5.4e-78 [B-C4] (rooted-tree defects as stored,
  1.48e-74 [N], recomputed when applying the corrections). Check B's 120-digit version is stored as
  `methods/zhang_dirk_s11_p10_exact120.txt` (defects as stored 8.9e-120 through order 10 [N]); use it in preference.
- So the DIRK (10, 11) has the profile d_(k+1)(DIRK) = d_k(ERK, equality case) = k-1 for 1 <= k <= 4, at both ends
  [A-2]: precisely the equality case of the explicit (8, 10) count. Its openings (Section 2) are I^5, I^4 at 0.6 (left) and I^2.33, I^1.33 at
  0.526 (right) instead of the integral and the value. **The counting correspondence holds and the explicit exclusion
  fails to transfer [P + X]** [A-1]: "ERK(p, s) excluded => DIRK(p+2, s+1) excluded" is false at (p, s) = (8, 10) for
  linear problems (the ERK is excluded for linear problems; the DIRK satisfies the linear conditions exactly) and for
  classical order (the ERK is excluded already for linear problems; the DIRK has classical order 10 exactly) [A, A4].
- [H] Why: in the explicit proof the two ends contribute xi and xi' and the final step gives three conditions (two
  roots of pi_3 and their relation) on two unknowns. In the DIRK version each end has one more parameter (al, al'),
  and the analog of the cubic depends on them; the system is no longer overdetermined. Not worked out in detail.
- The same at the next even order: explicit order 10 needs 15 stages, over every field of characteristic 0 ([Q] F 41;
  `short_proofs.tex` Section "Order 10" proves it over R and refers to `../order10_short/PROOF.md` for other fields),
  and Zhang's DIRK of order 12 has 15 stages: real, in a degree-216 field ([Q] `../zhang_review/DIRK.md`, line 35),
  all 7813 trees through order 12 hold modulo 131 ([M], same line), type O,O and d = 0,0,0,1,2,3,5,7,9,11 modulo 4
  primes ([Q, M] `../checks/dirk_lower/CHECK.md`, line 21) [A-3]. So this second counterexample holds over R, resting
  on Zhang's real-existence statement [Q] and modular evidence [M]; it is not checked in characteristic 0 in this
  project. Neither change affects the conclusion.
- Minimal stage counts in the README tables, explicit p against DIRK p+2: 15/15, 17/18, 19/20, 22/23, 25/26, 28/29,
  31/32, 35/36, 39/39, 43/43, 47/47 for p = 10..20 (best known), so DIRK(p+2) = ERK(p) + 1 exactly for p = 11..17 and
  DIRK is one stage better at p = 8, 10, 18, 19, 20. Lower bounds 15/15, 17/18, 19/20, 22/23, 24/25, 27/28, 30/30,
  33/33, 36/35, 39/38, 42/40. (Agrees with the README tables, check A [A, A6].)

## 4. Dimensions of the solution sets (linear problems)

**Low orders, all solutions [X, N].** `gen_sing.py` writes the caterpillar conditions (c = A1 substituted, A strictly
lower for ERK; lower with a_11 = 0 for "dirkO"; option endO: also c_n = 1, a_nn = 0) for Singular; Krull dimension and
minimal primes over Q on the workstation (`sing/*.out`). `vardim2.py`: numerical local dimension by random complex
linear slices (a component of dimension d is met when d slices are added) [N].

| ERK (p,s) | dim | DIRK, a_11 = 0 (p+2, s+1) | dim |
|---|---|---|---|
| 1,1 | 0, one point [X] | 3,2 | 0, one point [X] (c = (0, 2/3), a_21 = a_22 = 1/3, b = (1/4, 3/4)) |
| 2,2 | 1, irreducible [X] | 4,3 | 1, irreducible [X] (stage order 2 at both stages, c_3 rational in c_2) |
| 3,3 | 2, irreducible [X] | 5,4 | 2 [N, 20 of 20 points]; with type O at the end: 1, irreducible [X] |
| 4,4 | 2 [X] (components not computed: minAssGTZ stopped by me after 14 min) | 6,5 | 2 [N]: no solution with 3 slices; the tangent space has dimension 3 at every point found (12 runs), so the solution set is not reduced or the points are singular; with type O at the end: 2, tangent 2 [N] |

The agreement at (3,3)/(5,4) and (4,4)/(6,5) is for DIRKs with a_11 = 0 only. With type O at the end as well (the
class of all stored partners), DIRK (5,4) has dimension 1 [X], not 2, so the agreement at (3,3)/(5,4) fails for that
class; DIRK (6,5) with type O at the end has dimension 2 [N] [A-12]. (Neither check reran the Singular computations.)

Both curves at (2,2)/(4,3) are rational, so they are birational to each other in many ways; equal dimensions at low
order are therefore no evidence for a *natural* map.

**At the stored pairs [N].** `tangent.py`: rank of the Jacobian of the caterpillar conditions at the stored method
(rows: gradients of b M_1..M_(p-1) 1 with random M_k = al A + be C + ga I, which span all words; 800-bit fixed point;
gap between accepted and rejected pivots printed). Tangent dimension = unknowns - rank; it is the dimension of the
Zariski tangent space, an upper bound for the local dimension of the solution set [A-13]. Positive control: RK4 gives 2
(= the Singular dimension). Option keepO: a_nn = 0 fixed and c_n = 1 added. Logs `logs/tangent_laptop.log`,
`logs/tanA.log`, `logs/tanB.log`. Check B recomputed the rows (12,19)/(14,20) with all 2^p - 1 words enumerated and
found the same numbers (ERK 190, 180, 10, also with keepO; DIRK 229, 212, 17, keepO 228, 212, 16) [N] [B, claim 4];
the other rows were not rechecked.

| pair | ERK: unknowns, rank, tangent dim | DIRK: unknowns, rank, tangent dim (keepO) | smallest pivot / largest rejected |
|---|---|---|---|
| 12,19 / 14,20 | 190, 180, **10** (both files; keepO 10) | 229, 212, **17** (16) (both files) | 1e-10 / 1e-105; 1e-13 / 1e-86 |
| 13,22 / 15,23 | 253, 240, **13** | 298, 277, **21** (20) | 6e-13 / 2e-106; 5e-18 / 2e-103 |
| 14,25 / 16,26 | 325, 309, **16** | 376, 351, **25** (24) | 2e-17 / 1e-104; 2e-14 / 1e-103 |
| 15,28 / 17,29 | 406, 389, **17** | 463, 435, **28** (27) | 1e-23 / 7e-130; 2e-20 / 2e-99 |
| 16,31 / 18,32 | 496, 477, **19** | 559, 529, **30** (29) | 2e-22 / 5e-109; 2e-25 / 8e-95 |

**Smooth or singular? [N]** `second.py`: for three random v in the kernel of J, the second-order terms q(v) of all rows
must lie in the column space of J if the solution set is smooth at the point (a curve x + e v + e^2 u + ... exists).
(q was checked against finite differences in 120 digits, option `check`.) RK4, ERK (12,19), (13,22), (14,25), (15,28), (16,31):
rank [J | q] = rank J (8, 180, 240, 309, 389, 477): no obstruction at second order. This test is necessary for
smoothness, not sufficient, and no projection onto the solution set was done for these methods (`proj.py` failed for
the DIRKs); so that the tangent dimension is the local dimension (a smooth point) is [H], supported by the test
[A-13]. DIRK (14,20) (with and without keepO), (15,23), (16,26) and Zhang's (10,11): rank J + 3 (e.g. 212 -> 215,
gap 1e-16 against 1e-88): **the stored DIRKs are singular points**, and the tangent dimension overstates the local
dimension.

**The cause: the explicit stages of the DIRKs [N].** Option `fixzeros` keeps every diagonal entry that is 0 in the file
at 0 (the stages that are explicit stay explicit). Then:

| pair | ERK tangent dim (passes the second-order test) | DIRK tangent dim, keepO + fixzeros | second-order test (DIRK) |
|---|---|---|---|
| (8,10) / (10,11) | no ERK exists | **5** (Zhang) | passes |
| (12,19) / (14,20) | **10** | **10** (both files) | passes |
| (13,22) / (15,23) | **13** | **13** | passes |
| (14,25) / (16,26) | **16** | **16** | passes |
| (15,28) / (17,29) | **17** | **17** | passes |
| (16,31) / (18,32) | **19** | **18** (all three files) | passes |

At Zhang's (10,11) the full second-order tangent cone (`cone.py`, log `logs/cone_zhang10.log`: with all a_ii free the
kernel of J has dimension 8 and there are 3 independent quadratic conditions; with keepO, 7 and 2; in both cases the
cone {Phi = 0} has dimension 5 by random slices; control RK4: no condition, cone = kernel) has the same dimension 5 as
the component with the explicit stages kept explicit. So near the stored DIRK the solution set is (to second order)
just the component on which its explicit stages stay explicit: **explicit stages of these DIRKs cannot be made implicit
to second order** [N]. A dimension count alone does not show this (the cone could contain other components of the same
dimension on which some a_ii of an explicit stage changes); it is established at Zhang's (10,11) by both checks in a
stronger form [A-14]: in kernel coordinates the second-order conditions are combinations of the squares x_i^2 alone
(x_i the change of a_ii at an explicit stage i: stages 5, 7, 11 with all a_ii free, 5, 7 with keepO), with an
invertible coefficient matrix; mixed terms x_i x_j (i != j) and terms involving the kernel with the zero diagonal
entries fixed vanish (check A: fit residual <= 1e-88 relative; check B: largest mixed term 8e-240) [N] [A, D3],
[B, claim 4]. So to second order the conditions are exactly x_i^2 = 0, one per explicit stage, and the second-order
tangent cone is the kernel with the explicit stages kept explicit (dimension 5). Controls: with the explicit stages
fixed, no second-order condition (both checks).
For DIRK (14,20) (keepO, log `logs/coneB.log`): kernel 16, the second-order map has a 6-dimensional image (one
condition per explicit stage among 2..n-1: stages 5, 7, 9, 12, 14, 16; relative sizes 3e-12 down to 2e-22 against noise
8e-51), and the cone has dimension 10 = the dimension with the explicit stages kept explicit (found with 0 to 10 slices;
one point with 11 slices and local dimension 11 is attributed to the weakest form, of relative size 2e-22, being near
the tolerance of the numerical solver). Check B established the strong form here too [N] [B, claim 4]: kernel 16 =
10 (explicit stages fixed) + 6 directions x_i; projected onto the cokernel of J, all second derivatives except the six
f''(x_i, x_i) vanish (largest 1.6e-95), and these six are linearly independent (smallest accepted 3e-10 against largest
rejected 2.5e-90): the conditions are exactly x_i^2 = 0 for i = 5, 7, 9, 12, 14, 16, and the second-order tangent cone
is the 10-dimensional kernel with these stages explicit. At DIRK (18,32) (below) "one condition per explicit stage" is
a count [N] and its interpretation [H] [A-14].

**So the tangent dimensions of the explicit method and of the DIRK partner with its explicit stages kept explicit
agree at four of the five record pairs [N]; that these are the local dimensions of the solution sets, i.e. that [C]
holds for the family dimensions, is [H] [A-15]:** the tangent dimensions are 10, 13, 16, 17 at orders 12-15 / 14-17,
once the DIRK's explicit stages are counted as explicit (the DIRK points then pass the second-order test, and at
(10,11) and (14,20) the full second-order cone is the tangent space with the explicit stages kept explicit [N]). That
the DIRK tangent dimension with the explicit stages kept explicit is the dimension of the whole DIRK solution set near
the point rests on the second-order cone, computed only at (10,11) and (14,20); at (15,23), (16,26), (17,29) it is not
computed [A, D4]. At (16,31) / (18,32) the tangent dimensions are 19 and 18 (the three stored
DIRK files agree; with all a_ii free the second-order map at DIRK (18,32) has an 11-dimensional image, one per explicit
stage among 2..n-1, smallest accepted pivot 2e-35 against 1e-91, log `logs/secM18.log`, so the full cone has
dimension 29 - 11 = 18 if it is a complete intersection as at (10,11) and (14,20) [H]). Why this pair differs was not
examined. At order 8/10 the DIRK family has tangent dimension 5 (second-order cone of dimension 5 [N]) and the
explicit one is empty.

## 5. Exact operator maps and "removing the diagonal" [P, N]

**Proposition J [P].** Let Phi be a linear map on K[t] with Phi(t^m) = phi_m t^(m+e), all phi_m != 0, e in {0, 1}, and
suppose Phi J = (a J + b t) Phi and Phi t = (a' J + b' t) Phi. Then e = 0: b = a' = 0, a = b' and Phi(t^m) = a^m phi_0 t^m
(a change of time scale); e = 1: b = 0, b' = a, a' = -a and Phi(t^m) = phi_0 a^m t^(m+1)/(m+1), i.e. Phi is J composed
with a change of time scale (for a = 1: Phi = J, and J t = (t - J) J).
*Scope [A-10].* The classification is within the ansatz "monomials to monomials, degree raised by e in {0, 1}". For
e = 2 there is also a solution (b = 0, b' = a, a' = -2a: Phi = J^2 up to scaling) [X] (check A, `symbolic_check.py`).
Check A also showed by hand (not written out here) that the ansatz is no restriction for injective intertwiners of
K[t]: Phi is determined by g = Phi(1); J t - t J = -J^2 forces b = 0, and then g must be a monomial t^e with a' = -e a
[A, C2]. So in general Phi is a rescaling of time composed with J^e, e >= 0, and b = 0 in all cases. Both checks
confirmed the coefficient comparisons for e = 0, 1 and J t = (t - J) J [A, C1], [B, claim 5].
*Proof.* Compare coefficients of t^(m+1+e) on t^m. e = 0: r_m = phi_(m+1)/phi_m = (m+1)(a/(m+1) + b) = a + b(m+1) and
r_m = a'/(m+1) + b'; so (a + b(m+1))(m+1) = a' + b'(m+1) for all m, hence b = 0, a' = 0, a = b'. e = 1:
r_m/(m+1) = a/(m+2) + b and r_m = a'/(m+2) + b'; so (m+1)(a + b(m+2)) = a' + b'(m+2) for all m, hence b = 0, b' = a,
a' = -a; and r_m = a(m+1)/(m+2). QED
*Consequence [P].* If an invertible matrix L on the stage space realizes such a Phi exactly (L A L^-1 = a A' + b C',
L C L^-1 = a' A' + b' C' for the two tableaux), then, since b = 0, A' is a multiple of a conjugate of A, so A' is
nilpotent when A is: no implicit stage. An invertible L requires equal numbers of stages; the pairs of interest have s
and s+1 stages [A-11]. For an injective L: K^s -> K^(s+1) with L A = (a A' + b C') L, L C = (a' A' + b' C') L and
b = 0, A' is nilpotent only on the s-dimensional invariant subspace im L, so the lower triangular A' can have one
nonzero eigenvalue, i.e. **at most one nonzero diagonal entry: at most one implicit stage** [P] [A, C3]. Since Zhang's
(10,11) has 7 implicit stages and the stored DIRKs have many, no exact map of this kind exists between the stored
pairs. These are the maps suggested by "DIRK stage vectors = J of explicit stage
vectors". The correspondence of the counts holds only modulo the defect spaces F_k, where any filtered isomorphism of
the graded pieces E_k/F_k = P_k exists; it carries no information about the tableau.

**Removing the diagonal [N].** `diagtest.py`: for A' = A - diag(A) of DIRK (14,20), (15,23) and Zhang's (10,11) (with or
without stage 1) the caterpillar conditions are solvable for some b' only up to order 5, 5, 4 (that is, only as far as
the number of weights allows), against the target orders 12, 13, 8. Positive control: the explicit partners give their
full orders 12, 13. Confirmed by both checks [N]: check A for Zhang's (10,11) (order 4, not 5) [A, C4]; check B for
Zhang (10,11), DIRK (14,20), (15,23), (16,26) (orders 4, 5, 5, 5 with nodes C' = diag(A'1), as here; with the nodes C
kept, one order less for Zhang and DIRK (14,20); residuals < 1e-90 where solvable, >= 1e-3 where not) [B, claim 5].

## 6. Implications

- **Transfer of exclusions ERK(p, s) -> DIRK(p+2, s+1): not valid in general** (order 8 and 10 counterexamples, Section 3).
  A transfer must go through the proof: steps that use only dimensions, pivots, orthogonality and the moment recursions
  appear to transfer with the index shift [H] (this is how the general bounds 5q-11 / 5q-15 correspond, F 49, 58); steps that use that
  C is diagonal *and* A nilpotent (node equalities from (D), evaluation functionals, Lemma 3 "monomials" with C^+A
  nilpotent, the final arithmetic) need not transfer: they must be redone with the Riemann-Liouville functionals of
  free order al, and may fail [A-18].
  The ERK(16,29) proof (`../one_more/order16_29b/NOTES.md`) uses (D), Lemma 3 (C^+A nilpotent) and rows acting as
  f(w), int_0^w, so it does not transfer verbatim to DIRK(18,30); whether the DIRK statement is true is open. This is
  the subject of `../dirk/order18_30/` (other agent); the counterexample at order 8 shows that the answer can change;
  [H] the al-parameters are a likely reason (Section 3) [A-17].
- **DIRK records -> explicit methods: no.** There is no map, and at orders 8, 10 (and 18-20 among the best known) the
  DIRK has fewer stages than the shifted explicit count.
- **Explicit -> DIRK:** consistent with all known pairs (checked by check A against the README tables for p = 8,
  10..20; not for p <= 9), but no construction found; Proposition J rules out the linear ones of its kind, since
  they allow at most one implicit stage (Section 5) [A-11]. If one existed, it would transfer exclusions in the other
  direction (DIRK(p+2, s+1) impossible => ERK(p, s) impossible), which is not what is needed for DIRK(18,30).
- **What does hold beyond the counts [N, H]:** the tangent dimensions at paired records (the DIRK's explicit stages
  kept explicit) are equal at four of five pairs [N]; that the solution sets have equal dimension there is [H]
  (Section 4) [A-15]; and the stage-by-stage combined orders match, with the exceptions listed in Section 1 [B-C2].
  Equal dimension is necessary for a local bijection, so these data do not exclude local maps between the families at
  orders 12-17; but the families are coordinatized differently (al_left, al_right change to first order along the
  tangent spaces of the DIRK families [N], and are coordinates of them if the points are smooth [H] [A-16]; they are
  constant 0 on the explicit families [P]), and no natural map was found.
- [H] A cleaner formulation of [C]: both are "representations of (J, t) with a flag", and every lemma of the counting
  framework has a version for which the explicit case is be in Z, a_mm = 0 and the DIRK case is be free with
  xi = c_m + be a_mm. A systematic list of which ERK lemmas survive the deformation would tell which ERK exclusions can
  transfer.

## 7. Files and how to reproduce

All from the repository root, laptop, each under a minute unless noted.
- `profiles.py` > `logs/profiles_3.log` (10 s): Section 1.
- `rows.py NAME` (NAME as in `profiles.FILES`, or zhang10), log `logs/rows_1.log`: Section 2.
- `zhang10.py`: Section 3; writes `methods/zhang_dirk_s11_p10.txt` if missing (75 digits; its header now records
  that 5.4e-78 is the defect before printing [B-C4]). `methods/zhang_dirk_s11_p10_exact120.txt`: check B's 120-digit
  version (copied from `../checks/erk_dirk_map_b/methods/`), the preferred file.
- Checks: `../checks/erk_dirk_map_a/` (arguments; exact check of Zhang's (10,11), `exact_cat.py`; second-order cone,
  `cone_check.py`) and `../checks/erk_dirk_map_b/` (recomputation with independent code, `rkb.py`, `t1`-`t6`).
- `gen_sing.py KIND P S [endO] [decomp]`, inputs `sing/*.sing`, outputs `sing/*.out` (workstation, Singular 4 in
  `rk_proofcheck/sing/bin`); `vardim.py`, `vardim2.py KIND P S NSTARTS KMAX [endO]` (DIRK (6,5): 15 min, workstation,
  logs `logs/d65*.log`): Section 4, low orders.
- `profiles_high.py` > `logs/profiles_high.log`: Section 1, orders 18-21.
- `tangent.py NAME [keepO] [fixzeros]` (10 s at 19 stages, minutes at 30 stages; the larger ones ran on the
  workstation in a copy of the needed files, logs `logs/tanA.log`, `logs/tanB.log`, `logs/tanZ.log`; laptop logs
  `logs/tangent_laptop.log`, `logs/tangent_fixzeros_laptop.log`): Section 4.
- `second.py NAME [keepO] [fixzeros] [check] [single] [nv=K]` (logs `logs/second_laptop_*.log`, workstation
  `logs/secA.log`, `logs/secB.log`, `logs/tanZ.log`, `logs/coneB.log`), `cone.py NAME [keepO] [fixzeros]`: Section 4.
- `alphavar.py NAME [keepO] [fixzeros]` (logs `logs/alphavar_*.log`): Section 2.
- `proj.py`: projection onto the solution set by Gauss-Newton; works for RK4, did not converge for the DIRKs (Section 4);
  kept for the record, not used for any result.
- `diagtest.py`: Section 5. `launch.sh`, `tq.sh`, `sq.sh`, `gq.sh`, `runsing.sh`: workstation launchers (one core,
  16 GB virtual memory). Workstation logs copied to `logs/` (`tan*.log`, `sec*.log`, `coneB.log`, `d65*.log`); PIDs of
  all workstation jobs in `logs/workstation_pids.txt`. Workstation folder `rk_erk_dirk_map` (with a copy `repo/` of
  the files the programs need).
