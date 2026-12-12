# Independent check of `realization/growth/PROOF.md`

Date: 2026-12-07. Checked by an AI agent that did not write the proof. The proof was derived by hand first; the author's script
`test_growth.py` was read and run only at the end. Not peer reviewed, not formalized in Lean.

## Verdict

**The proof is correct.** I found no error and no gap in Lemma 1, Lemma 2, Corollary 3 or the final count. So, given the quoted parts
of `short_proofs.tex`, over every field of characteristic 0 the caterpillar conditions of order p need at least 5q-11 stages for
p = 2q >= 12 and 5q-8 stages for p = 2q+1 >= 11 (17, 19, 22, 24, 27, 29, 32, 34, 37, 39 for p = 11,...,20).

One sentence about a test is inaccurate (Section 6, item 3; see "Corrections"). It does not affect the proof. One hypothesis of Lemma 2
(2k <= p-1, or 2k <= p) is not needed.

## Step by step

Labels: **proved** = I rederived it by hand; **exact** = computed exactly; **quoted** = taken from `short_proofs.tex`.
Notation as in PROOF.md: o = 1 for types I and II, o = 0 for type III; m = o + d_k; stages o+1,...

| Step | Verdict | What was checked |
|---|---|---|
| Quoted lemmas | correct, proved again | lem:min, lem:sep, lem:growth, lem:end, lem:prefix, lem:opening, lem:six, cor:surplus (p >= 8), lem:typezero (p >= 9), and from lem:hsix the change of basis and (a). Of the minimality of n only the two spanning statements of lem:min are used. |
| Type II setting | correct | T commutes with C and is lower triangular, T^{-1}AT is strictly lower triangular with column j zero, so stage j can be moved to the end. Minimality, h != 0 and all dimensions are unchanged. After transposition d_1 = 0, z_1 != 0, so columns of words of length >= 1 vanish at stage 1. |
| F_k = transpose of Fh_k | correct | Words in A, C of length <= k and words in A, I-C of length <= k span the same rows; the weight in the variable 1-t is the polynomial. |
| (F1) | correct | Type I: by = 0 for k <= p-1. Types II, III: the row annihilates eta since k+0 <= p-1. Also exact on examples. |
| (F2) | correct | Types I and II: uDz = 0 from the element of F_2, then uAz = uDz because Az-Dz is in F_1 (zero in type I). uA is known only at stages >= 2, but it is applied only to columns that vanish at stage 1. Type III: la uz = 0; la = 0 would give an end column. Also exact on examples. |
| (F3), (F4) | correct | In types II and III, (F4) also holds for j = 0; this is not used. |
| (F5), n >= m+4 | correct | 3+(k+1) <= p-1 is k <= p-5. Independence needs 6 <= p-1 for rows and 6 <= p for columns. Dropping stage 1 loses at most one dimension. So n-o-d_{k+1} >= 3. |
| Lemma 1: pivots | correct | Ay and (D-c_tau)y are in F_{k+1}, vanish through stage tau, and are not both 0 by (F1). The only new pivot tau' is larger than every pivot of F_k. |
| Lemma 1: equal restrictions | correct | Both restrictions to stages < tau' have dimension d_k and one contains the other. |
| Lemma 1: W = 0 | correct | W is invariant because rows in W are orthogonal to F_{k+1}; the entry of uA at stage 1 may be dropped in types I and II. (F2) needs k >= 2. Then tau'-1-o = d_k. |
| Lemma 2: r_1,...,r_4 | correct | Dimensions i of R_i and i-1 of the subspace orthogonal to F_{k+1}; last entries not zero; (1). |
| (2) | correct for 1 <= j <= k | Needs (F4) up to F_{k+1}. j >= 1 makes D^j z vanish at stage 1 in types I and II. |
| Step 1 | correct | The two columns use F_{l+2} with l+2 <= k+1 and vanish through stage m+1, so they are 0 by Lemma 1. D^+A is nilpotent. (F3) can be replaced by a simpler argument, see Remark 1. |
| Step 2, (3) | correct for 2 <= j <= k | If al = 0, then th a_2 = th a_3 = 0. If xi = 0, at most one of a_2,...,a_5 is not zero; this needs k >= 5. a_1 may still be zero here (th = 3), and the proof does not divide by it. |
| Step 3, (4) | correct for 3 <= j <= k | nu_j(r_3) = la a_{j-2} needs j >= 3. Divisors a_{j-1} (j-1 >= 2), xi and j+1-th (j >= 3) are not zero. j = 3, 4, 5 are available for k = 5. Exact: the 3 by 3 system for (la c/xi, la', mu xi) has determinant 2, with the stated solution. |
| th = -1 | correct | Uses c_{m+2} = c_{m+3} and the nonzero entry of r_2 at stage m+2. Both stages are > o. |
| Step 4, (5) | correct, also for j = 1 | Exact. |
| Step 5, (6) | correct for 2 <= j <= k | j = 2,...,5 are available for k = 5. Exact: the 4 by 4 system for (c, x, y, w) has determinant 12 la xi^6, with the stated solution. la = 0 gives r_4 = 0 by (F2). |
| Final contradiction | correct | Entry at stage m+3: zero on the left since c_{m+3} = xi, and not zero on the right. |
| Corollary 3 | correct | Lemma 2 is applied for 5 <= k <= q-1, where 2k <= p-2 and k <= p-5. Starting values at k = 5: 5 (cor:surplus), 5 (lem:growth, h != 0), 6 (no end column). |
| Theorem | correct | Even p: q-1 >= 5 is exactly q >= 6. Odd p: q >= 5; the end column is not in E_q since 2q <= p-1. All sums checked for p = 11,...,40. For q = 5, p = 11 Lemma 2 is not used, and the bound 17 is the earlier one. |

The proof uses characteristic 0 in the quoted lemmas and in the polynomial identities.

## Tests

All run from this directory, one core, memory below 50 MB where measured. The code is my own. It asserts (F1), (F2), (F5), lem:growth,
Lemma 1 for every k <= p-2 with growth by one, Lemma 2 for **all** 5 <= k <= p-5, Corollary 3 and the theorem, for columns and for rows.
Each method is first reduced to a minimal realization (both spanning properties of lem:min), and all words of length <= p-1 are checked.
The lemmas use only these two properties, so they apply to methods that do not have the fewest possible stages.

1. `python3 algebra.py` (exact over Q): relations (4), (5), (6) rederived from (2) with k = 5; the linear systems; the count.
2. `python3 test_exact.py` (4 s, exact modulo primes near 2^24 to 2^25): Euler extrapolation of orders 10 to 16 (46 to 121 stages), also
   with shared nodes at orders 10 to 12; Picard iteration (deferred correction) on Lobatto nodes (orders 10, 12, 14) and Radau nodes
   (orders 11, 13). The columns are of type I. The rows are of type III (extrapolation, Radau) and type II (Lobatto), with h != 0.
   No violation. For example, extrapolation has dim F_k = k(k-1)/2 for columns and k(k+1)/2 for rows. ((F1) and (F2) were not asserted
   for extrapolation at p >= 14 and for shared nodes at p = 12.)
3. `python3 test_stored.py ff` (exact): the seven 14-stage tableaux of order 10 over prime fields have dimensions
   0,1,2,3,5,7,9,11,12 for F_1,...,F_9, columns and rows. Lemma 2 at k = 5 is sharp here.
4. `python3 test_stored.py hp` (8 s, numerical, 40 to 300 digits): ten stored methods. Every pivot is above 5e-4 and every number treated
   as zero is below 1e-28. Dimensions of F_1, F_2, ... (columns; rows):
   - 17 stages, order 11 (Zhang): 0,1,2,3,5,8,10,12,14,15 for both
   - 18 stages, order 11: 0,1,2,4,6,9,11,13,15,16; 0,1,2,3,5,8,11,13,15,16
   - 15 stages, order 10 (Stepanov): 0,1,2,4,6,8,10,12,13; 0,1,2,3,5,8,10,12,13
   - 16 stages, order 10 (Zhang, two methods): 0,1,2,4,6,9,11,13,14 for both
   - also two methods with 20 and 21 stages of order 11, and three 13-stage methods of order 9.
5. `python3 test_stored.py float 9` (also 10, 11; 8, 20, 42 s; numerical, 30-digit arithmetic, mostly double
   precision data): 100 stored methods with a clear gap (24, 42, 34; two are also in test 4), no violation. Eight more have no reliable rank decision in double precision and are not counted; the script lists them.
6. `python3 test_extend.py` (10 s, exact): a direct test of Steps 3 and 5 that does not use the moment formulas. An opening with rows
   r_1, r_2 is extended by one stage with node c, and the linear system for a further row orthogonal to F_{k+1} is solved. Openings: the 14
   order-10 columns/rows of test 3 (type I, k = 8), and rows of Picard methods (type II with k = 6, 8 and type III with k = 5, 7).
   Result in all 18 cases: r_3 exists only for c = xi; after adding it, r_4 exists for no c; if D may have a Jordan block, r_4 exists, for
   c = xi only. All nodes of the field were tried for the primes 13, 73, 251, 463, 563; otherwise all old nodes and 60 to 300 random ones.
7. The author's `test_growth.py` runs in 7 s and all its assertions hold.

All stored real methods that could be decided have h = 0, so types II and III were tested only on methods with many stages.

**Comparison with known methods** (`stage_bounds.md`): order 11 has 17 stages = the bound; order 12 has 25 (20 claimed), bound 19; order 13
has 35 (23 claimed), bound 22; order 14 has 35 (26 claimed), bound 24. No conflict. The claimed methods are in D. K. Zhang's
repository. Their coefficients, and those of Feagin's methods, are not in this project, so I did not compute their dimensions.

## Corrections (not affecting the proof)

- Section 6, item 3 says that the Jordan block example has "exactly the data r_4A = r_3, r_4(C - xi) = r_3 of Step 5". For those
  openings k = 5, d_5 = 5 and m = 6, so stage 9 is stage m+3 and the new row is r_3. The data are r_3A = r_2, r_3(C - xi) = r_2, which is
  Step 3 with th = 0. So that test covers Step 3 and not Step 5. Test 6 above covers Step 5.
- Section 7 says that for k = 4 both (4) and (6) need j = 5. For (4) this can be avoided when xi, a_1 != 0, see Remark 3.

## Remarks and possible simplifications

1. **(F3) is not needed [proved].** At the end of Step 1 the zero column has the polynomial t^{l+1}, with l+1 <= k <= p-1. Pairing it with b
   (types II, III: with eta) gives 0 = 1/(l+2), a contradiction. So Lemma 2 holds for all 5 <= k <= p-5, without 2k <= p. The count does not
   improve by this: for k > q the bound on dim E_k from this argument loses more than the growth gains.
2. **Types I and II can be treated as one [proved].** With Az-Dz in F_1 (zero in type I), the proof of (a) in lem:hsix covers eq:kill. Then
   there are two cases: z_1 != 0, d_1 = 0 (o = 1), and no end column (o = 0). They differ only in (F2) and in dropping stage 1.
3. **k = 4.** The relation j = 1 for r_2 gives nu_1(r_2) = (2-th)a_1/xi, so (4) also holds for j = 2 if xi, a_1 != 0 [exact]. But (6) is
   available only for j = 2, 3, 4, and these leave c free: with la = 1, x = 13 - 12c/xi, y = 60(c-xi)/xi^2, w = -120(c-xi)/xi^3 [exact].
   So this proof does not give k = 4, and I did not find a replacement for cor:surplus. If d_5 >= d_4 + 2 held in general,
   cor:surplus would follow from lem:growth. No stored method violates it, but I have no proof.
4. If h != 0 and there is an end column, lem:hsix gives dh_5 >= 6, one more than used. The case h = 0 determines the bound.

## Not checked

- Sections of `short_proofs.tex` that the proof does not use (the theorems for orders 8, 9, 10, 12, 13 and lem:eight, lem:seven,
  lem:noendsix).
- Methods of orders 12 to 14 with few stages (not available here), and methods of order >= 10 with h != 0 and few stages.
- `search/solutions/s18_p11_nsgeo_lob18_k.txt` (removed 2026-12-12; see realization/cleanup/METHODS.md) contains only a header and no coefficients; it was skipped.
