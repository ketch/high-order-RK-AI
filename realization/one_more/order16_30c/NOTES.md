# Order 16 with 30 stages: list of the open cases, the case bA != b(1-C), and an independent enumeration check

Date: 2026-12-18. Not checked by anyone else, not peer reviewed, not formalized. Continues `../order16_30/NOTES.md`
(O30) and `../order16_30b/NOTES.md` (O30b). Linear problems y' = M(t)y only (a method for all trees solves them too).
Labels: [P] proved here; [Q] quoted (location given); [X] exact over Q; [M] modulo primes, **not** a statement in
characteristic 0; [N] numerical; [C] heuristic count; [H] hypothesis.

**State.** Order 16 needs 30 or 31 stages: at least 30 (FINDINGS 151), and a 31-stage method exists (FINDINGS 95,
137). **Whether 30 stages suffice is still open**, also for linear problems. No 30-stage tableau was found.

**Results of this session.**
1. [P, from quoted lemmas] **The case bA != b(1-C) is reduced to the case already studied** (Section 2). Without an end
   column 30 stages are impossible (n >= 31). With an end column the left end is a (9,11) end whose rows of order 8
   kill K, the class of ends enumerated in O30b. This closes the item "the statement about K if bA != b(1-C)" of O30b,
   Section 5, at the same level of evidence as class II ([M] completeness, [X] for the two kinds found). One caveat:
   the normalization makes eta != 1 (Section 2, last paragraph).
2. [M] **The plane list of O30 (`planes.cpp`), on which the class I evidence rested, is incomplete**: at q = 17,
   40,108 of the 71,132 (9,12) ends found by the independent stage-by-stage enumeration are not in it (Section 4).
   With all ends, no pair of class I or I' ends exists at q = 17 (Section 4c). The present version of `planes.cpp`
   (node 0 in coupled blocks, type A over V = <f,tf>) finds no new pair for q = 19..67.
3. Section 3 is the list of all cases with their status; Section 5 the plan for the rest.
4. [X] Class II, type A: for the openings with stages of orders 7, 8, 8, 8 over four curves of v0 (the six isolated
   openings of explicit20to22 and eleven more points), no scale makes the rows of order 8 kill K (Section 4b).
5. [M] Class I, type A at both ends over five curves of v0 with rational parametrizations: all 15 pairs of families
   are empty modulo one large prime (msolve, Section 4d). This also corrects the six A-A equations stated in O30.
6. The independent check of the plane list (O30, Section 4, "missing check") and the pairs of class I' ends at
   q = 17: Sections 4, 4c.

## 1. Notation

As in O30, Section 1, and `../../growth/PROOF.md`: d_k = dim F_k (columns, left end), dh_k = dim Fh_k (rows, right
end), h = bA - b(1-C); an *end column* is x != 0 with Ax = 0, Cx = x. E_k: columns of words of length <= k,
dim E_8 = 9 + d_8 (lem:sep). K: the polynomial of V_8 = tP_7 with B(V_7, K) = 0, B(g,f) = int_0^1 g(1-t)f(t)dt.
A *(d_7,d_8) end* is the first (or, reflected, the last) 15 stages. R_8(m): rows on stages 2..m orthogonal to F_8.

## 2. The case bA != b(1-C) [P, from the quoted facts]

Facts used:
- (Q1) h != 0 implies dh_5 >= 6, with or without an end column [Q, `../../order12/NOTES.md`, Section 2; checked in
  `../../checks/order12/CHECK_ORDER12.md`, Section 4].
- (Q2) lem:two (`../../growth/PROOF.md`, Lemma 2): dh_(k+1) >= dh_k + 2 for 5 <= k <= p-5, for rows of types II, III.
- (Q3) Without an end column: dh_4 >= 5 (lem:typezero), and lem:two also holds for k = 4 (the moments start at
  j = 0) [Q, `../../growth9b/NOTES.md`, Section 6, "Right end"; redone in `../../checks/growth9b/CHECK.md`,
  Section 6, and `../../checks/order17_32a/CHECK.md`, 2.1].
- (Q4) n >= dim E_8 + dh_7 (Fh_7 annihilates E_8: 7 + 8 + 1 <= 16), and d_8 >= d_7 + 2 >= 11.
- (Q5) lem:end (b), first part, which holds for every q: for a word row v with row polynomial w, vx = w(1) bx; and
  bx != 0 (cor:common-eigenvectors) [Q, `../../../writeup/proof/short_proofs.tex`, lem:end].
- (Q6) If there is an end column, a lower triangular change of basis that commutes with C and a reordering make it
  e_n, with c_n = 1; A eta = C eta, h != 0 and all dimensions are unchanged [Q, `../../order12/NOTES.md`, Section 2,
  "Normalization"].

**No end column.** By (Q3) dh_5 >= 7, by (Q2) dh_7 >= 11, and by (Q4) n >= 9 + 11 + 11 = 31. **Impossible with 30.**

**With an end column.** By (Q1), (Q2) dh_7 >= 10, so (Q4) forces d_7 = 9, d_8 = 11, dh_7 = 10 and dh_8 = 12 (class II
of O30 with the (9,11) end on the left), and E_8 = Ann(Fh_7), since both have dimension 20 = 30 - 10.
Normalize by (Q6): x = e_n. By (Q5) every row of Fh_7 (row polynomial 0) annihilates e_n, so **e_n is in E_8**. Let
P be its polynomial. P(0) = 0, since e_n and all columns of words of positive length vanish at stage 1 and the
column 1 is the only one with a constant term. For 0 <= a <= 7 the pairing (a + 8 + 1 <= 16) and (Q5) give
int t^a P = b C^a e_n = b_n. Differences: int t^a (1-t) P = 0 for 0 <= a <= 6, that is B(V_7, P) = 0, so P = mu K.
b_n = b e_n != 0 by (Q5), and int P = b_n, so mu != 0. A row r in R_8(m), m <= 29, is orthogonal to F_8 and
vanishes at stage n, so 0 = r e_n = mu r(K): **the rows of order 8 of the left end kill K.**
(At p = 16 lem:end (b) itself does not apply to E_8, since 2q = 16 > p - 1; this is why e_n can lie in E_8 here.)

So this case is the class II left end of O30, Section 5, with the condition on K, and the exclusion of O30b
(Sections 2-5: enumeration over 17 primes [M]; kinds A and B have no solution over Q [X]) applies unchanged. That
exclusion is about the (9,11) end alone and does not use the other end.

*Caveat [H].* After (Q6) eta is no longer the vector of ones (only A eta = C eta). The lower-bound framework
(`short_proofs.tex`) is stated for such generalized tableaux, and `halves8/halves9` carry r eta as free affine
parameters (header of `halves9.cpp`), so I expect the O30/O30b analysis to hold for them; I did not check every step
of O30b, Sections 3-4, for this. Without (Q6): if the support of the end column x starts at a stage >= 16, all rows
of the first 15 stages kill K without any normalization (same argument with x in place of e_n).

## 3. All cases for 30 stages, with status

Up to reflection, the counts allow (O30, Section 2 [P]): class I (9,12)|(9,12); class I' (9,11)|(9,11) or
(9,11)|(9,12); class II (9,11)|(10,12). With h != 0 only class II (Section 2).

| case | status | where |
|---|---|---|
| h != 0, no end column | **impossible** [P] (n >= 31) | Section 2 |
| h != 0, end column | reduced to class II, left end with K [P]; then as the class II row | Section 2 |
| class II, left (9,11) end with K, type B uncoupled | impossible [P] (if dim(U+JU+tU) = 5) | O30, Section 5 |
| class II, type B coupled | end alone -1 [C]; no such end found [M] | O30, Section 5; O30b, Section 2 |
| class II, type A, orders 7, 8, 8, 8 at stages 12-15, v0 on the curves I beta F4, II alpha F4 (the six openings of explicit20to22), I alpha F2 (eight points), I beta F4h (one point, p = w) | **K is not killed for any scale [X]** | Section 4b |
| class II, type A over I alpha F4, orders 7, 8, 8, 8 or 7, 8, 8, 9 at stages 12-15 | impossible, even without K [Q] | explicit20to22, Section 2 |
| class II, type A, the other curves of v0 (I beta F2, II alpha F2, II beta F4 and F2, the components I beta F2h, II alpha F2c) | end alone -2 [C]; no such end found [M] | O30, Section 5; O30b, Section 2 |
| class II, special ends kind A (q = 17, 37, 41, 73) and kind B (q = 23, 59) | no solution over Q [X, for equations derived by hand] | O30b, Sections 3, 4 |
| class II, other kinds | not seen for 17 primes 17..83, dim F_4 = 3 (dim F_4 = 4: 19..53) [M] | O30b, Section 2 |
| class II with I alpha at the right | impossible [Q] | O30, Section 2 |
| class I, the planes of the list of O30 (types A, Ax, B00, B10, B01, B11; states I/II alpha/beta, gamma, D) | -2 [C]; one pair in 12 primes (q = 61) [M], also with node 0 and V = <f,tf> | O30, Sections 3, 4; Section 4 here |
| **class I, all (9,12) ends** | **the list of O30 misses about 56% of the ends at q = 17** [M]; with all ends: no pair at q = 17 [M]; q = 19 needs more than 28 GB | Sections 4, 4c |
| class I, stages 15, 16 coupled with equal nodes | -3 [C], same planes as the row above | O30, Section 3 |
| class I, symmetric (equal ends) | [C]; contained in the enumeration (pairs W = W' are not excluded there) [M] | O30, Section 3 |
| class I, node 0 in a block | now in the 12-prime enumeration [M] (before: q = 19 only) | Section 4 |
| class I, type A over V = <f,tf> | now in the 12-prime enumeration [M] | Section 4 |
| class I, planes V with dim(V+JV+tV) < 5 (curves: state I alpha at n_2 = 2, I beta at s = 1; a few points of the other states) | **not in the plane list**; only the independent enumeration of Section 4 covers them | Section 4 |
| class I, II beta with s = 1 or s = k | **not in the plane list**; as the row above | O30b, Section 5 |
| class I', the (9,11) end kills K (e_n in E_8) | as class II: the (9,11) end alone is excluded at the level of O30b [M + X] | Section 3, remark |
| class I', e_n not in E_8 (the (9,11) end need not kill K) | O30: "the same planes or fewer" [C]; (9,11) ends without K are few (11, 2, 7, 3, 10 different W for q = 17..31 [M], O30b); no pair of two such ends at q = 17, 19, 23, 29, 31 [M] | Section 4c |
| coupled nodes outside F_q | not seen by any enumeration; irrelevant for the heuristic (a set defined over a number field has points over F_q for a positive proportion of primes) [C] | |

*Remark on class I' [P].* Here h = 0, so e_n is an end column, and by (Q5) of Section 2 it lies in Ann(Fh_7), of
dimension 30 - 9 = 21, while E_8 has dimension 20 at a (9,11) end. Either e_n is in E_8, and then the argument of
Section 2 shows that the rows of order 8 of that end kill K; or Ann(Fh_7) = E_8 + <e_n>.

What has an exact proof: the two rows h != 0 (given the caveat of Section 2), type B uncoupled, the type A rows
marked [X] or [Q], and the two special kinds over Q. Everything about class I and I' rests on counts [C] and
enumeration modulo primes [M]; the pilot of Section 4d adds [M] modulo one large prime for 15 pairs of type A families.

## 4. Computations of this session

*Plane list, present version* (`planes.cpp` of O30, unchanged; `planes.sh`). The O30 runs predate node 0 and type A
over V = <f,tf>. Rerun for q = 19..67:

| q | 19 | 23 | 29 | 31 | 37 | 41 | 43 | 47 | 53 | 59 | 61 | 67 |
|---|---|---|---|---|---|---|---|---|---|---|---|---|
| different W, O30 / q^3 | 16.5 | 18.1 | 20.7 | 20.8 | 21.7 | 22.9 | 22.8 | 22.4 | 23.6 | 23.6 | 23.9 | 25.1 |
| different W, now / q^3 | 25.1 | 28.0 | 32.0 | 32.3 | 35.0 | 36.5 | 36.1 | 36.0 | 37.7 | 38.7 | 38.2 | 39.8 |
| expected ordered matches, 8 equations: W^2/q^8 | 1.75 | 1.48 | 1.22 | 1.09 | 0.89 | 0.79 | 0.70 | 0.59 | 0.50 | 0.43 | 0.39 | 0.35 |
| found (ordered) | 0 | 0 | 0 | 0 | 0 | 0 | 0 | 0 | 0 | 0 | 2 | 0 |

[M] The planes added by node 0 and by type A over V = <f,tf> raise the number of different W by about 55%, and no
new pair appears: in total 10.2 ordered matches would be expected for random planes and 8 equations, and 2 (one
pair, the same as in O30) were found; with 7 independent equations several hundred would be expected. The number of
different W per q^3 grows slowly with q (25 to 40); I did not find out why.
The pair at q = 61: type A over I beta, v0 from F4, against type A over II alpha, v0 from F2 (Section 4d).
`planes.cpp` still omits the planes V with dim(V+JV+tV) < 5 (coupled blocks and type A over them) and II beta at
s = 1, s = k. Cost: under 4 minutes and under 4 GB per prime (q = 67 needs more than 2 GB).

*Independent check of the plane list* (O30, Section 4, "missing check"). `halves9` (O30b) with N7 = 3 lists all
(9,12) ends with 15 stages over F_q stage by stage (merged pass, then exact pass), without the theory of O30,
Section 3; `planes q OUT FILE:0` tests whether every end is in the plane list.

**Result at q = 17 [M]: the plane list is far from complete.** `halves9` (N7 = 3, dim F_4 = 3) gives 69,598 ends
in the exact pass (dim F_4 = 4: none, at q = 17 and 19). With the scales recorded by `halves9`, 71,132 points have
(dim U_7(15), dim P) = (2,2), the shape of a (9,12) end; only 31,024 of them are in the list of `planes.cpp`, and
**40,108 are not** (`logs/after17.log`):

| orders of the stages 5..15 | in the list | not in the list |
|---|---|---|
| 4 4 5 5 6 6 7 7 7 8 8 (the generic order of O30, Section 3) | 30,978 | 20,047 |
| 4 4 5 5 6 6 7 7 8 7 8 | 45 | 17,445 |
| 4 4 5 5 6 6 7 7 8 8 7 | 1 | 2,003 |
| 4 4 5 5 6 7 6 7 7 8 8 | 0 | 613 |

(158 further points have other shapes, none in the list.) With all scales instead of the recorded ones
(`logs/planes17_allc.log`) the other scales give dim P = 1, so the mismatch is not a matter of the scale convention.
Examples of missing ends have a node 0 at a stage of order 5 in the opening (`5:0`), or the orders 7, 8 in another
sequence than the generic one; I did not classify them further. By opening (orders:nodes of stages 5-8, unit c_4 = 1; `logs/planes17_missing.log`, from a copy
`planes_pa.cpp` that prints every missing point): two openings give 11,500 of the missing points and are almost
never in the list: 4:1 4:15 5:15 5:0 (5,757 of 5,879 missing) and 4:1 4:5 5:14 5:13 (5,741 of 5,749), the second
being the opening of kind A of O30b, Section 3 (dim U_6(12) = 3, an accident of small primes there). The other
28,600 missing points are spread over many openings, each with a third to three quarters of its ends missing (for
example 4:1 4:2 5:5 5:3: 876 of 1,208). 8,439 missing points have a node 0 at one of the stages 5-8.
The missing ends were not checked one by one (for example by building the 15 stages
exactly); the exact pass of `halves9` is exact for the conditions it models (O30b, Section 2). **So the 12-prime evidence for class I (O30,
Section 4, and the table above) covers only part of the ends, and the [C] count of O30, Section 3 rests on an
incomplete list of planes.** This does not show that pairs exist: see Section 4c, where the complete list is joined.
Caveat: the list comparison of `planes.cpp` (its third argument) had not been run before at order 16; the
positive part (31,024 found) shows that it works for the generic ends. q = 17 is a small prime where accidents are
more frequent, so the proportions may differ at other primes. Cost at q = 17: about 42 minutes, peak resident memory
about 14 GB (observed); q = 19 was stopped by the memory cap twice, at 16 GB and at 28 GB (OOM kill at stage 15
of the merged pass, after 56 minutes; `logs/h19_3_cap16.log`, `logs/h19_3_cap28.log`): **a job to rerun with a
higher cap** (`N7=3 ./halves9 19 8 15 3 enum/h19_3.txt`, then `./after19.sh`).

### 4c. Pairs from the complete lists at q = 17 (classes I and I') [M]

The independent check that does not use the plane list: `pairs30` (equality of planes, O30) and `pairsinc.cpp`
(new: inclusion U(right) in P(left) and U(left) in P(right), the necessary conditions B(U_7^L, U_8^R) = 0 =
B(U_8^L, U_7^R) for a 15 + 15 split, which allow for the spare dimension of class I') on
A = all (9,12) ends of the exact pass (71,290 points with scales) and N = all (9,11) ends without the condition on K
(O30b, merged pass, a superset; 148,112 points with all scales).
**No candidate pair at all, in A-A, A-N or N-N** (`logs/after17.log`). For random planes at most 71,132^2/17^8 = 0.7 ordered
A-A matches would be expected, so this is weak evidence by itself, but it is the first check of class I that uses
all ends. N-N alone (class I' with two ends without K) at q = 17, 19, 23, 29, 31:
no candidate (`logs/nn.log`).
Control of `pairsinc`: order 12 with 19 stages at q = 31 (`ctl12.sh`): the same 15 pairs as `pairs30` (and O30).
Not covered: class I' with the (9,11) end with K is covered by O30b (Section 3, remark); ends with dim F_4 = 4
(none at q = 17, 19 for (9,12) and for (9,11) without K).

### 4b. Class II, type A: K is not killed on four curves of v0 [X]

`../../moderate/explicit20to22/NOTES.md`, Sections 2, 3 [Q]: for a type A opening (11 stages, U_5(11) = <v0>)
followed by stages of orders 7, 8, 8, 8, six polynomials of degrees 3..8 must be dependent (one equation Delta(v0) = 0
on each curve of v0, `openA.py` there), and then after 15 stages U(8) = <u, t u, J u, b, t b>, u = J^2 v0, b = g v0,
g = (t-p)(t-w) quadratic with g(t v0 - 2 J v0) in <u, t u, J u>. This is a (9,11) end (d_8 = 11 there). Its rows of
order 8 kill K iff K(gam t) lies in U(8), gam the true c_4 (unit c_4 = c_5 = 1). Three functionals vanish on U(8);
on K(gam t) they give polynomials in gam, from which all factors gam are removed (gam = 0 is excluded). `kopen.py`
does all arithmetic in Q[x]/(m), m the minimal polynomial of the point, so each statement holds for all roots of m,
real or not. Points (curves of v0 from `../order14_proof3/NOTES.md`, Section 4):
- I beta F4 and II alpha F4: the two quintics of explicit20to22, Section 3 (its six real openings and the four
  complex roots). Check: P, M of g agree with `data/openings.json` there (0.47140, -1.38467 at x = -0.6035).
- I alpha F2 (curve of `../order14_proof3/f2curves.py`: v_j = e (j+1)/(j-1)(h_j - g h_(j+1)),
  e = 6(2g-1)(3g^2-3g-2)/(g^2(12g^2-25g+11))): Delta factors as (2g-1)^5 (3g^2-3g-2)^4 (cubic)(quintic); the first
  two give e = 0. Cubic 18g^3-51g^2+49g-20 and quintic 432g^5-2250g^4+3993g^3-1830g^2-1609g+1184 tested.
  (I alpha F4 is impossible already without K [Q, explicit20to22, Section 2].)
- I beta F4h (x = 1/2, e free): Delta = 0 only at e = 12 (and e = 0), where v0 = t(t-1)^3(3t-1) and g = (t-1)^2,
  so p = w = 1. The derivation in explicit20to22 assumes p != w; with p = w the form of U(8) may differ, so this
  point is excluded only for the U(8) above.

**Result [X]** (`logs/kopen.log`): on all these points dim U(8) = 5, the three pairwise resultants in gam are
nonzero modulo m and the leading coefficients do not vanish. So no scale gam makes these ends kill K: they cannot be
the (9,11) end of class II, nor that of the case h != 0 with an end column (Section 2). Before, this was a count
(-2) [C]. Positive control (`python3 kopen.py control`, `logs/kopen_control.log`): with t b replaced by K(3/2 t),
all resultants vanish. A first version removed only one factor gam; at I beta F4h, where all three polynomials have
the factor gam^2, it reported vanishing resultants, which came from gam = 0.
Not treated: the curves I beta F2, II alpha F2 (plane curves of degrees (11,7)), II beta F4 and F2, and the
components I beta F2h, II alpha F2c; and type A ends whose stages 12-15 have other orders.

### 4d. Class I, type A at both ends over five rational curves of v0: a pilot modulo one large prime [M]

*The equations.* `aa61.py` recomputes, as `planes.cpp` does, the pair found modulo 61 (O30, Section 4): left end
type A over I beta with v0 from **F4** (x = c_8 = 47, d = 39, c = 58, node 35), right end type A over II alpha with v0
from **F2** (k = 46, n_1 = 12, c = 6, node 27). The twelve join numbers B(w', h), w' in W', h in {w, Jw, tw : w in W}
vanish there, as they must.
**Correction to O30, Section 3** ("type A at both ends: J om' is orthogonal to om, t om, t^2 om, J om, tJ om,
J^2 om"): at this pair B(J om', J om) = B(J om', tJ om) = B(J om', J^2 om) = 0, but B(J om', om), B(J om', t om),
B(J om', t^2 om) = 19, 55, 34 (mod 61), not 0. Only the combinations with the node x of (t-x) om vanish. The count
-2 is not affected (eliminating x, x' from the twelve numbers leaves six equations in four unknowns), but the six
equations listed there are not the right ones.

*Pilot.* `aa.py` writes the twelve equations for type A ends over five curves of v0 with rational parametrizations,
in the unknowns (parameter, gam = 1/c, node x) at each end, with z gam gam' (denominators) (e-factors) = 1:
I alpha F4 (e), I beta F4 (x = c_8), II alpha F4 (k = c_6), I alpha F2 (g), I beta F4h (e, x = 1/2). Check:
`aa_ctl.py` compares the twelve polynomials of `aa.py` at an I beta F4 point modulo 61 with `aa61.py`: proportional.
msolve (current build) modulo 1073741827, all 15 unordered pairs of families (the join conditions are symmetric in the
two ends, by B(Jg,f) = B(Jf,g) and B(w, t w') = B(w', w) - B(w', t w)):

| pair of families | IaF4 | IbF4 | IIaF4 | IaF2 | IbF4h |
|---|---|---|---|---|---|
| IaF4 | [1] 0.03 s | [1] 0.9 s | [1] 1.8 s | [1] 1.9 s | [1] 0.06 s |
| IbF4 | | [1] 12 s | [1] 29 s | [1] 29 s | [1] 2.6 s |
| IIaF4 | | | [1] 67 s | [1] 65 s | [1] 5.5 s |
| IaF2 | | | | [1] 67 s | [1] 5.5 s |
| IbF4h | | | | | [1] 0.2 s |

**[M] For all 15 pairs the reduced Groebner basis modulo 1073741827 is [1]**: no pair of type A ends over these
five curves fits, with nonzero scales, away from the poles of the parametrizations and from e = 0 (peak memory
under 240 MB). The same 15 results modulo a second prime, 1073741789 (`aa_all.sh` with P, PRE; similar times). Modulo primes
only, so not a statement in characteristic 0 (CLAUDE.md, msolve caveats); a certificate over Q is the next step.
Positive control: the first run (below) found solutions where they exist (degenerate ones); a separate control
with 5 of the 12 equations did not finish within its memory cap of 1.2 GB. These are 15 of the many pairs of
families of class I; the pair that occurs modulo 61 involves II alpha F2, a plane curve without a rational
parametrization, and is not among them.

*Degenerate solutions.* The first run excluded only poles and gam = 0. It found solutions for 7 of the 15 pairs, e.g.
I alpha F4 / I beta F4 with x' = 0, x = 1 and c_8 a root of 2x^2-2x-1. There e(c_8) = 0, so v0 = t and W' has
dimension 1. With the factors of e also excluded these pairs became [1] (inputs and outputs of the first run:
workstation folder, `ms_v1/`).

### 4e. Class II, type A, without parametrizations of the curves: msolve modulo 1073741827 [M]

`cls2.py STATE VARIANT MODE` writes the conditions with auxiliary unknowns: v0 = t + v_2 t^2 + .. + v_5 t^5 in V(a,b)
(moments of `planes.cpp`), the relation t v_t + J v_J + v = 0 in V with v0 = v_t, v = lam v0 (F4) or v0 = v_J and
J^2 v_t in Q_2(v0) (F2); Delta (orders 7, 8, 8, 8) with g = t^2 + g_1 t + g_2; and K(gam t) in U(8) (MODE K).
MODE noK drops the K block and is the positive control. Results (`logs/c2_*.log`, workstation `ms2/`):

| state, variant | without K (control) | with K |
|---|---|---|
| I alpha F4 | solutions (34 elements) | **[1]** |
| I beta F4 | solutions (138) | **[1]** (32 s) |
| II alpha F4 | solutions (87) | **[1]** |
| II beta F4 | solutions (831) | did not finish (cap 2 GB or 1800 s) |
| I alpha F2 | solutions (321) | **[1]** (6.7 min) |
| I beta F2, II alpha F2, II beta F2 | did not finish | did not finish |

So, modulo one prime, the K condition excludes type A (orders 7, 8, 8, 8) over I alpha F4/F2, I beta F4 and II alpha
F4 for every v0 on these curves, which agrees with Section 4b. Not covered: v0 in t^2P (v_1 = 0), type A over
V = <f,tf> (v0 = (t-g)f), the states gamma and D, other order sequences, and the unfinished rows. Next: rerun the
unfinished inputs with a larger cap and time, then the same for type B coupled.

### q = 19 job (still running at 03:25)

`halves9` for (9,12) ends at q = 19 with a resident cap of 96 GB (allowed by the supervisor), started 02:24 on one
core by `run96.sh`; when it ends it runs `after19.sh` (plane-list check and pairs). PID file
`~/rk_order16_30c/pid_h19.txt` on the workstation (stop only that PID's process group). Result: `logs/h19_3.log`
("points after the exact pass") and `logs/after19.log` (lines "in the list / not in the list", and any
"one-sided"/"candidates" lines = pairs; none means no pair).

## 5. Plan for the rest

Ordered by expected cost; everything in class II also serves the case h != 0 (Section 2).

1. **Class II, exactly** (one (9,11) end whose rows of order 8 kill K; no join needed). Cheapest of the three classes,
   since the end alone is overdetermined (O30, Section 5) and the 17-prime enumeration of O30b sees only kinds A and B,
   which have no solution over Q.
   - Type A: extend `kopen.py` to the remaining curves of v0 (I beta F2, II alpha F2 and II beta F4 are plane curves of
     degrees (11,7), `../order14_proof3/genF2.py`, `genIIbF4.py`; II beta F2; the components I beta F2h, II alpha F2c):
     resultant of the curve equation with Delta, then the K test over each factor. Prove that stages 12-15 must have
     orders 7, 8, 8, 8 (or treat the other orders) and treat p = w separately. Small exact computations.
   - Type B, coupled second block: "6 equations in a, b, c, p, q" (O30, Section 5) for each state; write them as
     polynomials (from `planes.cpp`, mode K11, function `block`) and eliminate over Q. Uncoupled: done [P].
   - The special ends (dim(W+JW+tW) = 4): kinds A, B are done [X]; a proof that there are no other kinds would replace
     the enumeration (O30b, Section 5).
   - dim F_4 = 4 and gamma: check whether `../order16_29b/NOTES.md`, Section 3 (pivots) carries over to one end.
   - Caveat of Section 2 (generalized tableaux after the normalization): check O30b, Sections 3-4, for eta != 1.
2. **Class I'** (spare dimension). Split as in Section 3: if e_n is in E_8 the (9,11) end kills K and item 1 applies;
   otherwise Ann(Fh_7) = E_8 + <e_n>, and the (9,11) end is one without K. Those are few, isolated up to the scale
   [M] (O30b, Section 5). Classify them exactly (the analogue of item 1 without K), then the join with a (9,12) end
   (3 visible parameters, 8 or more equations) or with another (9,11) end is very overdetermined. Evidence so far:
   Section 4c.
3. **Class I** (the main case; generic count -2, [M] only). Two parts:
   - (a) **the plane list is incomplete** (Section 4: 56% of the ends at q = 17 are missing, among them whole order
     patterns of the stages 12-15 and openings with a node 0). First classify the missing ends (from `enum/h17_3.txt`
     on the workstation: orders, nodes, opening state), extend O30, Section 3 to them, and rerun `planes.cpp` as a
     test. Until then the best evidence for class I is the complete enumeration joined with `pairs30`/`pairsinc`
     (Section 4c), which costs about 14 GB at q = 17 and more than 28 GB at q = 19, so only a few small primes are
     affordable; reducing the memory of `halves9` (stage 15 of the merged pass) would allow more primes.
   - (b) for each pair of families of planes (types B00, B10, B01, B11, A, Ax over the states and the F2/F4 curves),
     show that the 8 join equations in 6 unknowns have no solution over Q. The pilot of Section 4d (type A over five
     rational curves of v0, 15 pairs) took seconds to a minute per pair modulo a prime with `aa.py` + msolve, after
     excluding e = 0; next: the F2 plane curves (with auxiliary variables for V, v_t, v_J instead of a
     parametrization), so that the pair found modulo 61 (I beta F4 / II alpha F2) serves as a positive control modulo
     61, then the type B families, then certificates over Q (resultants, or certified homotopy continuation as in
     `../../strategy_review/NEW_APPROACHES.md`, idea 1). This only makes sense after (a).
   This is a case analysis of the size of the order-14 effort (`../../strategy_review/REVIEW.md`, T10); its pieces
   are small, so it may split well between agents.
4. Rerun with a higher memory cap: `halves9` for (9,12) ends at q = 19 (more than 28 GB), then `after19.sh`
   (planes check and pairs at q = 19). Worth doing before item 3, since it tells whether the missing ends at q = 17
   are an accident of that prime.
5. A direct search for a 30-stage tableau is not recommended: the random-start searches of O30, Section 7 did not
   even find planted zeros.

## 6. Files and commands

Laptop folder (this one): `NOTES.md`; `kopen.py` (Section 4b; `python3 kopen.py`, `python3 kopen.py control`, under a
minute each); `aa.py`, `aa_all.sh`, `aa61.py`, `aa_ctl.py` (Section 4d); `pairsinc.cpp` (Section 4c); `run.sh`
(detached job on one core with memory cap and time limit); `logs/` (copies of the workstation logs); `ms/` (msolve
inputs). Workstation folder `~/rk_order16_30c/`: the same programs, `planes.cpp` and `halves9.cpp` (unchanged copies
from `../order16_30/`, `../order16_30b/`), `planes_pa.cpp` (prints every missing point), `planes.sh`, `msq.sh`,
`ms0.sh`, `nn.sh`, `ctl12.sh`, `after17.sh`, `after19.sh`, and the lists `enum/h17_3.txt` (69,598 ends, exact pass)
and `enum/h17_3.txt.merged`.

    g++ -O3 -march=native -std=c++17 planes.cpp -o planes; ./planes.sh 19 23 29 31 37           (Section 4, table)
    N7=3 ./halves9 17 8 15 3 enum/h17_3.txt                                                      (all (9,12) ends; ~14 GB)
    ./after17.sh        (planes 17 OUT enum/h17_3.txt:0; pairs30 and pairsinc on A = h17_3, N = ends without K)
    ./nn.sh 17 19 23 29 31                                                                         (Section 4c)
    ./ctl12.sh                                                                                     (control of pairsinc)
    P=1073741827 PRE= ./aa_all.sh; ./msq.sh ms/*.ms                                               (Section 4d)
