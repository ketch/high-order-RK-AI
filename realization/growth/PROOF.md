# The columns with polynomial zero grow by at least two dimensions per degree

Date: 2026-12-07. Status: **proof by hand by the supervisor; checked independently in `../checks/growth/CHECK.md` (no error found).**
Not peer reviewed, not formalized in Lean. Only the caterpillar conditions are used, over any field K of characteristic 0.
Labels: [P] proved here; [Q] quoted from `writeup/proof/short_proofs.tex`.

**Current status (2026-12-12):** the bounds of the table are superseded from order 16 on: 30, 33, 36, 39, 42 at orders 16 to 20 (FINDINGS 151, 166, 164, 153, 163), with further improvements at higher orders in FINDINGS 160, 161, 173 and 205. Current values: `../../stage_bounds.md` and `../../figures/lower_bounds.txt`.

**Theorem [P].** Order p needs at least
 5q - 11 stages if p = 2q >= 12,  5q - 8 stages if p = 2q+1 >= 11.

| order p | 11 | 12 | 13 | 14 | 15 | 16 | 17 | 18 | 19 | 20 |
|---|---|---|---|---|---|---|---|---|---|---|
| previous bound here | 17 | 19 | 21 | 22 | 25 | 26 | 28 | 29 | 31 | 32 |
| **this theorem** | 17 | 19 | **22** | **24** | **27** | **29** | **32** | **34** | **37** | **39** |

So the bound grows like 5p/2 instead of 3p/2. Orders 12 and 13 no longer need arguments about the last stages.

**Idea.** Suppose F_k grows by only one dimension from k to k+1. Then F_k and F_{k+1} are determined by their values on the first stages (Lemma 1). So there are rows ending at each of the next stages that are orthogonal to F_{k+1}. Order conditions determine how these rows act on polynomials, one row after the other: the second integral up to xi, the integral up to xi, the value at xi,
and then necessarily the derivative at xi. The value and the derivative at xi would give C a Jordan block, but C is diagonal.

## 1. Setting

Notation of `short_proofs.tex`: (A, C, eta, b) is a generalized tableau with the fewest possible stages n; E_k, F_k: columns of words of length <= k, and those with polynomial zero; Eh_k, Fh_k (hats there): the same for rows; h = bA - b(I-C); an *end column* is e != 0 with Ae = 0, Ce = e. Write d_k = dim F_k, dh_k = dim Fh_k.

To treat columns and rows together, consider (A, D, z): A strictly lower triangular, D = diag(c_1,...,c_n) (in types II and III these are not the nodes of the method), z a column, and F_k, E_k formed from the columns w(A,D)z. Three cases:

- **Type I:** the method itself, D = C, z = eta. All columns in F_k vanish at stage 1.
- **Type II:** h != 0 and there is an end column. The transposed and reversed tableau, after the change of basis in the proof of lem:hsix that makes the end column the last unit vector [Q]. Then F_k corresponds to Fh_k. c_1 = 0, z_1 != 0, and all columns in F_k vanish at stage 1.
- **Type III:** h != 0 and there is no end column. The transposed and reversed tableau, as in the proof of lem:typezero [Q]. F_k corresponds to Fh_k. Columns in F_k may be nonzero at stage 1.

(If h = 0, the transposed and reversed tableau is the reflection, which is of type I.)

*Stages and rows.* Put o = 1 for types I and II, and o = 0 for type III. All rows below are supported on stages > o, and equations between rows hold at the stages > o. In types I and II these rows are applied only to columns that vanish at stage 1; A and D map such columns to such columns. "The first m stages" means the stages o+1,...,o+m.

Facts used:

(F1) *If y in F_k, k <= p-1, satisfies Ay = 0 and Dy = la y, then y = 0.* Type I: bwy is a multiple of by, and by = 0, so y = 0 by lem:min. Types II, III: in the original tableau y is a row in Fh_k, up to the change of basis; it annihilates eta, hence all w eta, and y = 0.

(F2) *If a row u is orthogonal to F_2 and satisfies uA = 0 and uD = la u, then u = 0.* Type I: eq:kill. Type II: (a) in the proof of lem:hsix. Type III: (a) in the proof of lem:typezero (orthogonality to F_1 is enough).

(F3) *If k <= p-1, the zero column of E_k does not have the polynomial t^l, 0 <= l <= k.* Type I: pairing with b gives 0 = <t^l> = 1/(l+1). Types II, III: the same, pairing with eta. (This replaces lem:sep, which needs 2k <= p; suggested by the checker.)

(F4) AF_k + DF_k is contained in F_{k+1}, and (j+1)AD^j z - D^{j+1}z is in F_{j+1} for j >= 1.

(F5) *If k <= p-5, p >= 7, the rows orthogonal to F_{k+1} form a space of dimension at least 3.* Type I: the four rows bC^a, a <= 3, are linearly independent because their weights are and 2*3 <= p-1; they are orthogonal to F_{k+1} since 3+k+1 <= p-1. At most one combination of them, up to a factor, vanishes at all stages >= 2. Types II, III: the same with the columns C^a eta, a <= 3 (2*3 <= p).

## 2. Growth by one dimension

For a space F of columns, a *pivot* is the stage of the first nonzero entry of some y != 0 in F. The number of pivots is dim F, and the number of pivots <= m is the dimension of the restriction of F to the stages <= m.

**Lemma 1 [P].** *Let 2 <= k <= p-2, d_k >= 1 and d_{k+1} = d_k + 1. Then F_k restricts isomorphically to the first d_k stages, and F_{k+1} to the first d_k + 1 stages.*

*Proof.* Let tau be the largest pivot of F_k, and y in F_k with first nonzero entry at tau. Ay and (D - c_tau)y are in F_{k+1} and vanish on the stages <= tau. By (F1) they are not both 0. So F_{k+1} has a pivot tau' > tau, and since d_{k+1} = d_k + 1, the pivots of F_{k+1} are those of F_k and tau'.

Let W be the space of rows on stages o+1,...,tau'-1 that are orthogonal to F_k. F_k and F_{k+1} have the same pivots < tau', so their restrictions to the stages < tau' have the same dimension and are equal. So the rows in W are orthogonal to F_{k+1} too. If u is in W, then uA and uD are supported on the same stages and orthogonal to F_k by (F4), so they are in W. Suppose W != 0, and let u != 0 in W
have the smallest possible last stage l. Then uA and u(D - c_l) are in W and end before l, so they are 0, and u = 0 by (F2), a contradiction. So W = 0, and F_k takes all values on the stages o+1,...,tau'-1. Their number is the number of pivots of F_k, which is d_k. So tau' = o + d_k + 1, the pivots of F_k are the first d_k stages and those of F_{k+1} the first d_k + 1 stages. QED

(This generalizes Step 1 in the proof of lem:eight, where d_k = k.)

## 3. Main lemma

**Lemma 2 [P].** *Let 5 <= k <= p-5. Then d_{k+1} >= d_k + 2.*

*Proof.* d_{k+1} > d_k >= 1 by lem:growth. Suppose d_{k+1} = d_k + 1. Put m = o + d_k. By Lemma 1, F_k restricts isomorphically to the stages o+1..m and F_{k+1} to o+1..m+1. By (F5), n >= m+4. So for i = 1, 2, 3, 4 the rows on stages o+1..m+i that are orthogonal to F_k form a space R_i of dimension i, and for i = 2, 3, 4 those orthogonal to F_{k+1} form a subspace of dimension i-1. Choose
- r_1 in R_1, r_1 != 0. Its entry at stage m+1 is not 0.
- r_2, r_3, r_4 orthogonal to F_{k+1}, with r_i on stages o+1..m+i and a nonzero entry at stage m+i.

Then r_1,...,r_i is a basis of R_i. For i >= 2, r_iA and r_i(D - c_{m+i}) are in R_{i-1} by (F4).   (1)

*Moments.* For a row r put nu_j(r) = r D^j z / j!. If r is orthogonal to F_{k+1}, then by (F4), for 1 <= j <= k,
 nu_j(rA) = nu_{j+1}(r),  nu_j(r(D-c)) = (j+1) nu_{j+1}(r) - c nu_j(r).   (2)
Let a_j = nu_j(r_1), 1 <= j <= k.

**Step 1: no two consecutive ones of a_1,...,a_k are zero.** For 1 <= l <= k let y_l be D^l z minus the column in F_k that agrees with it on stages o+1..m. Then y_l is in E_k, has polynomial t^l, vanishes on all stages <= m (also at stage 1), and a_l = 0 implies that it vanishes at stage m+1. Let a_l = a_{l+1} = 0. Then Dy_l - y_{l+1} and Dy_{l+1} - (l+2)Ay_{l+1} are in F_{k+1} and vanish on the stages <= m+1, so they are 0.
The first gives (y_{l+1})_i = 0 where c_i = 0. The second then gives y_{l+1} = (l+2) D^+ A y_{l+1}, where D^+ inverts the nonzero c_i, and D^+A is nilpotent. So y_{l+1} = 0, but it has polynomial t^{l+1}, contradicting (F3).

**Step 2: the row r_2.** Put xi = c_{m+2}. By (1), r_2 A = al r_1 and r_2(D - xi) = th r_1. By (2), nu_{j+1}(r_2) = al a_j and (j+1)nu_{j+1}(r_2) - xi nu_j(r_2) = th a_j for 1 <= j <= k. If al = 0, then nu_j(r_2) = 0 for j >= 2, so th a_j = 0 for 2 <= j <= k, and th = 0 by Step 1. Then r_2 = 0 by (F2), a contradiction. So we can scale r_1 such that al = 1. Then
 (j+1-th) a_j = xi a_{j-1}, 2 <= j <= k.   (3)
If xi = 0, at most one of a_2, a_3, a_4, a_5 is nonzero, so two consecutive ones are zero, a contradiction. So xi != 0. If a_j = 0 with j >= 2, then a_{j-1} = 0 by (3), a contradiction. So **a_2,...,a_k != 0**, and by (3) j+1-th != 0 for 3 <= j <= k.

**Step 3: the row r_3.** Put c = c_{m+3}. By (1), r_3A is a combination of r_1 and r_2. Subtracting a multiple of r_2 from r_3, we may assume that r_3 A = la r_2, and r_3(D - c) = la' r_2 + mu r_1. By (2), nu_{j+1}(r_3) = la nu_j(r_2) for 1 <= j <= k, and nu_j(r_2) = a_{j-1} for 2 <= j <= k+1. So for 3 <= j <= k
 (j+1) la a_{j-1} - c la a_{j-2} = la' a_{j-1} + mu a_j.
Insert a_{j-2} = (j-th) a_{j-1}/xi and a_j = xi a_{j-1}/(j+1-th) from (3), divide by a_{j-1} and multiply by j+1-th:
 [ la (j+1) - la (c/xi)(j-th) - la' ] (j+1-th) = mu xi for j = 3, 4, 5.   (4)
Both sides are polynomials in j of degree <= 2, so this is an identity in j.
- If la = 0, then la' = mu = 0, so r_3A = 0 and r_3D = c r_3, and r_3 = 0 by (F2), a contradiction.
- So la != 0, and we scale r_3 such that la = 1. The coefficient of j^2 gives c = xi. Then the bracket is 1+th-la', a constant, so la' = 1+th and mu = 0.

Hence **c_{m+3} = c_{m+2} = xi** and r_3(D - xi) = (1+th) r_2. At stage m+2 the left side is (r_3)_{m+2}(c_{m+2} - xi) = 0, and the entry of r_2 is not 0. So **th = -1** and r_3 D = xi r_3.

**Step 4: the moments.** By (3) with th = -1, (j+2)a_j = xi a_{j-1} for 2 <= j <= k. Since a_2 != 0, after a common scaling of r_1, r_2, r_3,
 nu_j(r_1) = xi^{j+2}/(j+2)!, nu_j(r_2) = xi^{j+1}/(j+1)!, nu_j(r_3) = xi^j/j!, 1 <= j <= k.   (5)
(For r_2 and j >= 2: nu_j(r_2) = a_{j-1}. For j = 1: 2a_1 - xi nu_1(r_2) = th a_1 = -a_1. For r_3 and j >= 2: nu_j(r_3) = nu_{j-1}(r_2). For j = 1: r_3D = xi r_3 gives 2nu_2(r_3) = xi nu_1(r_3).)
So on polynomials f with f(0) = 0, r_3 is the value f(xi), r_2 the integral from 0 to xi, and r_1 the second integral. Also r_3A = r_2, r_2A = r_1.

**Step 5: the row r_4.** Put c = c_{m+4}. By (1), r_4A is a combination of r_1, r_2, r_3. Subtracting multiples of r_2 and r_3 from r_4, we may assume that r_4A = la r_3, and r_4(D - c) = x r_3 + y r_2 + w r_1. By (2) and (5), nu_{j+1}(r_4) = la xi^j/j! for 1 <= j <= k, and for 2 <= j <= k
 (j+1) la xi^j/j! - c la xi^{j-1}/(j-1)! = x xi^j/j! + y xi^{j+1}/(j+1)! + w xi^{j+2}/(j+2)!.
Multiply by (j+2)!/xi^{j-1}:
 [ la xi (j+1) - la c j - x xi ] (j+1)(j+2) - y xi^2 (j+2) - w xi^3 = 0 for j = 2, 3, 4, 5.   (6)
The left side is a polynomial in j of degree <= 3, so it is zero identically.
- If la = 0, then x = y = w = 0, so r_4A = 0 and r_4D = c r_4, and r_4 = 0 by (F2), a contradiction.
- If la != 0, the coefficient of j^3 gives c = xi. Then (la - x) xi (j+1)(j+2) - y xi^2(j+2) - w xi^3 = 0 identically, so x = la and y = w = 0: r_4(D - xi) = la r_3. At stage m+3 the left side is (r_4)_{m+3}(c_{m+3} - xi) = 0, but la (r_3)_{m+3} != 0. Contradiction. QED

(With r_4A = r_3 and r_4(D - xi) = r_3, r_4 would be the derivative f'(xi). This is consistent with all moments. It is excluded only because C is diagonal: if D may have a Jordan block, such a row exists in the checker's examples, `../checks/growth/test_extend.py`.)

## 4. Dimensions

**Corollary 3 [P].** *Let p >= 11, and let q be the integer part of p/2.*
(a) d_k >= 2k-5 for 5 <= k <= q.
(b) If h = 0, also dh_k >= 2k-5 for 5 <= k <= q, by reflection.
(c) If h != 0, then dh_k >= 2k-5 for 5 <= k <= q. If moreover there is no end column, then dh_k >= 2k-4 for 5 <= k <= q.

*Proof.* Lemma 2 is used for k+1 <= q, and k <= q-1 <= 2q-5 <= p-5 because q >= 4. Start at k = 5: d_5 >= 5 (cor:surplus) [Q]; for h != 0, dh_5 >= 5 (lem:growth) [Q]; without an end column dh_4 >= 5 (lem:typezero, p >= 9) and so dh_5 >= 6 [Q]. QED

## 5. Proof of the theorem

*p = 2q, q >= 6.* Fh_{q-1} is orthogonal to E_q, and dim E_q = q+1+d_q (lem:sep). Since q-1 >= 5, n >= (q+1) + (2q-5) + (2(q-1)-5) = 5q-11.

*p = 2q+1, q >= 5.* Fh_q is orthogonal to E_q and to every end column, and an end column is not in E_q (lem:end). If h = 0, e_n is an end column.
- With an end column: n >= (q+1) + (2q-5) + 1 + (2q-5) = 5q-8.
- Without: n >= (q+1) + (2q-5) + (2q-4) = 5q-8. QED

What is used from `short_proofs.tex`: Sections 2 to 5 and cor:surplus, lem:typezero, and from the proof of lem:hsix the change of basis and (a). lem:eight, lem:seven, lem:noendsix, the last steps at order 12 and all of order 13 are not used.

## 6. Tests

`python3 test_growth.py` (7 s, exact modulo primes, from the definitions):
1. The stored 14-stage tableaux of order 10 over prime fields have dimensions 0,1,2,3,5,7,9,11 for F_1..F_8, for columns and rows. Lemma 2 with k = 5 predicts d_6 >= 7, and equality holds. Wherever a space grows by one dimension, Lemma 1 was verified.
2. Lemma 1 on random systems with few distinct nodes (more than 3000 instances).
3. On openings with dim F_6 = 6 on stages 1..8 a ninth stage raises dim F_6 to 7. If C is allowed to have a Jordan block, dim F_6 = 6 remains possible. This tests Step 3 (the row r_3, with th = 0), not Step 5.

The checker's tests (`../checks/growth/`, own code): no violation of Lemma 2 in Euler extrapolation methods of orders 10-16 and Picard iteration methods of orders 10-14 (exact modulo large primes; their rows cover types II and III), nor in the stored methods of orders 9 to 11 whose ranks could be decided (numerical); and a test of Steps 3 and 5 on 18 openings of all three types, adding stages one at a time.

## 7. Remarks

- The bounds at orders 12, 13 and 14 (19, 22, 24) are below the numbers of stages 20, 23, 26 of the methods stated in D. K. Zhang's repository (not checked here), so there is no conflict.
- Lemma 2 fails for k = 2, 3 (dimensions 1,2,3,5). For k = 4 the proof does not apply: (6) is then available only for j = 2, 3, 4, which leaves the node c_{m+4} free.
- Lemma 2 holds beyond k = p/2, but this does not improve the count: for k > q the bound for dim E_k loses more than the growth gains.
- (Answered later: yes, `../superlinear/PROOF.md`.) Open: whether d_{k+1} - d_k is unbounded. If it is, the number of stages grows faster than linearly in p. Growth by a fixed number g of dimensions would have to be excluded for all large k.
