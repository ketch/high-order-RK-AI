# Check B of `realization/rkn/bounds/NOTES.md` (Lemma G and the bound floor((3p-11)/2))

Date 2026-12-11. Checker B. Labels: [P] proved by hand, [X] exact computation, [N] numerical, [Q] quoted.
Context read: `rkn/NOTES.md` (Sections 3.1-3.6: Lemmas 1-3, Theorems 2, 3), `rkn/count_bound.py`,
`rkn/count_superlinear.py`, `writeup/proof/short_proofs.tex` (`lem:min`, `lem:two`, the RK model of the argument),
`superlinear/PROOF.md`, FINDINGS 180, `stage_bounds.md`. Order of work as requested: I read only Sections 0-1 of the
note (statement, definitions, normalization), proved Lemma G myself, then read Sections 2-3; I wrote `recount.py`
before reading `count_G.py`.

## Verdict

**Holds, with minor corrections (wording only; no statement and no number changes).**

1. Lemma G [P]: I proved it independently (proof below). The author's proof (Sections 2-3) is also correct; I checked
   it line by line. The two proofs share Step 0 (the pivot argument of `lem:two`) and differ in the final steps.
2. The count [X]: my own program `recount.py` reproduces `table_G.txt` exactly (both the "old" and the "new" column,
   p = 3..100), and the new column equals floor((3p-11)/2) for 11 <= p <= 100. **For p <= 100 the new bound does not
   use Theorem 3 at all** (the same numbers come out with Theorem 3 switched off); Theorem 3 first changes the new
   count at p = 108. So the claimed bound rests only on Lemmas 1-3 (checked twice, FINDINGS 180) and Lemma G.
3. Consistency [X, using quoted upper bounds]: every new lower bound is <= every known upper bound for p = 3..100
   (`consistency.py`): 9 <= 11 at p = 10, 11 <= 17 at p = 11, 12 <= 17 at p = 12, 14 <= 22 at p = 13, 42 at p = 32,
   144 at p = 100, far below (2/3)p^(3/2) + 4p.

## 1. Lemma G: my proof (type 1, columns)

Notation as in `rkn/NOTES.md` 3.1 and `bounds/NOTES.md` 1: minimal generalized tableau (A, C, eta, d, b), after the
START/END normalization; H' = span{w eta : |w| >= 1}; relevant stages; M(r)_j = r C^j eta / j! for j >= j0;
K_l := (l+1)(l+2). Assume dim F_(k+2) = dim F_k + 1 =: m + 1 with j0+3 <= k <= p-4.

Facts used (the same as the author's (a)-(d); I derived each before reading them):
(a) y in F_k, k <= p-2, Ay = 0, Cy = x y imply y = 0 (all d w y, b w y are multiples of d y = b y = 0; row spanning).
(b) a row u on the relevant stages, orthogonal to F_3, with uA = 0, uC = x u, is 0. Under START this needs F_3, not
    only F_2: u A eta is not determined by uA = 0 on H' (eta is not in H'), so one first gets x^2 u(C eta) = 0 from
    nu_1 eta, then u(A eta) = 0 from nu_0 eta. The author's (b) does exactly this.
(c) C^l eta is not in F_k (l <= k <= p-1): d C^l eta = 1/(l+1).
(d) d and dC are orthogonal to F_(k+2) (k <= p-4) and independent on H'.

Step 0 (pivots), as in `lem:two`/`lem:onestep`: F_k restricts bijectively to the first m relevant stages and F_(k+2)
to the first m+1. Rows r_1 (orthogonal to F_k, ending at the (m+1)-th relevant stage), r_2, r_3 (orthogonal to
F_(k+2), ending at the (m+2)-th and (m+3)-th) exist by (d). a_j, b_j, e_j = M(r_1)_j, M(r_2)_j, M(r_3)_j.
For a row r orthogonal to F_(k+2): M(rA)_j = M(r)_(j+2) for j0 <= j <= k. An eigenrow r C = x r has M(r)_j = kappa x^j/j!
for j > j0 (or 0 for j > j0 if x = 0).

Columns y_l = C^l eta - (element of F_k agreeing on the first m relevant stages), j0 <= l <= k; y_l vanishes at the
(m+1)-th relevant stage iff a_l = 0. If a_l = a_(l+1) = 0, then C y_l - y_(l+1) (in F_(k+1), vanishing on m+1 stages)
is 0. If a_(l+2) = 0 (l+2 <= k), then A y_l - y_(l+2)/K_l (in F_(k+2)) is 0. Exclusion lemma: if y = C y' and
A y = C^2 y / K, the first nonzero entry i of y has c_i^2 y_i = 0, so c_i = 0 and y_i = c_i y'_i = 0; hence y = 0.

Case F_(k+1) = F_k. Then r_1 C is orthogonal to F_k, so r_1 (C - w) = 0 with w := c at the (m+1)-th relevant stage,
and C y_l = y_(l+1) for all l < k. A zero a_(l+2) with j0+1 <= l <= k-2 gives A y_l = C^2 y_l/K_l with y_l = C y_(l-1),
so y_l = 0 against (c). Hence a_(j0+3) != 0, so w != 0 and a_j = kappa w^j/j!, kappa != 0. Ladder: r_2 A = alpha r_1,
r_2 (C - xi) = theta r_1. If xi = w then r_2 (C - w)^2 = 0 gives theta = 0; otherwise r_2 = r_2' + theta r_1/(w - xi)
with r_2' C = xi r_2'. In both cases b_(j+2) = alpha a_j (j0 <= j <= k) reads
  kappa' xi^(j+2) + [theta kappa/(w - xi)] w^(j+2) = alpha kappa w^j (j+1)(j+2)
(first bracket absent if xi = w) on the 4 consecutive values j = j0..j0+3. The sequences xi^j, w^j, j w^j, j^2 w^j are
independent there (w != 0, xi != w), so alpha kappa = 0, hence alpha = 0 and then theta = 0; r_2 = 0 by (b).
Case F_(k+1) = F_(k+2). Then F_(k+1) is C-invariant, so r_2 (C - xi) = 0 (theta = 0) and r_3 (C - chi) = beta r_2;
alpha != 0 by (b). If b_j = 0 for j > j0 (xi = 0 or kappa_2 = 0), then a_j = 0 for j0 <= j <= k, all y_l vanish on
m+1 stages, C y_l = y_(l+1), A y_(j0+1) = C^2 y_(j0+1)/K with y_(j0+1) = C y_(j0): contradiction with (c).
Otherwise b_j = kappa_2 xi^j/j!, xi kappa_2 != 0. Make r_3 A = lambda r_2 (subtract a multiple of r_2). If chi = xi,
r_3(C - xi)^2 = 0 gives beta = 0; otherwise r_3 = r_3' + beta r_2/(xi - chi), r_3' C = chi r_3'. Then
e_(j+2) = lambda b_j (j0 <= j <= k) gives kappa_3 chi^(j+2) + beta' kappa_2 xi^(j+2) = lambda kappa_2 xi^j (j+1)(j+2) on
j = j0..j0+3, so lambda = 0, then beta = 0, and r_3 = 0 by (b). QED [P]

Ranges used: (a) at k <= p-2, (c) at k <= p-1, (d) at k <= p-4, four consecutive moments j0..j0+3 <= k. These are the
author's ranges. Type 2 (Fhat): the mirror image (pivots from the right, C replaced by I - C, generators d and b with
delta = bhat in F_1, dual generator eta). I checked the four facts and the zero-polynomial relations
d (I-C)^j A - d (I-C)^(j+2)/K_j in Fhat_(j+2) and the exclusion lemma (last nonzero entry) in this setting [P].

## 2. Comparison with the author's proof

Step 0 and facts (a)-(d) are the same as mine. The author's Step 1 is stronger than what I used: a single zero
a_l already gives A y_l = C^2 y_l/K_l, by taking z = K_l A y_l - C^2 y_l (which vanishes on m+1 stages when a_l = 0)
instead of A y_l - y_(l+2)/K_l; so no two consecutive a_l vanish. I verified this. The author's Cases (their II = my
first case, their I = my second) substitute the A-relation into the C-relation and get a quadratic in j on the
k - j0 >= 3 values j0+2..k+1; I verified the identities alpha[(j+1) j xi_1 - xi j(j-1)] = theta xi_1^2 and
lambda[(j+1) j xi - chi j(j-1)] = beta xi^2 and the conclusions. My version uses the A-relation alone on four values
j0..j0+3 with an eigenrow decomposition. Both need exactly k >= j0+3, which is consistent with the author's report
that k = j0+2 is open.

Corrections and clarifications (none changes a statement or a number):
- C1 (notation). In the type-2 brackets of facts (a), (c), (d) and in Section 1 ("dual element: the original
  column 1"), the dual generator of a *generalized* tableau is eta, not the column 1: (a) should read "y w eta is a
  multiple of y eta = 0", (c) "pair with eta", (d) "eta and C eta". The arguments are unchanged.
- C2 (definition of j0). Lemma G with j0 = 0 needs H' = K^n, which holds only after the normalization of Section 1.
  A tableau with c_1 != 0 can have H' != K^n (a node-0 stage with a zero row of A later in the order); for it the
  statement must be applied to the normalized tableau, which is in the START branch. The count is unaffected: Lemmas
  1-3 hold for the normalized tableau, the dimensions do not change, and every branch is minimized over. Suggest
  stating Lemma G for the normalized tableau (START := H' != K^n, END := the type-2 analog).
- C3 (Section 5, item 1). "Lemma G at k = j0+1 is false in general: Hairer's order-10 method has d_2 = 0, d_4 = 1."
  Hairer's 11-stage tableau is not known to be minimal (S_RKN(10) is 9 to 11), so it does not refute Lemma G as stated.
  What it shows: its columns w 1 and rows d w, b w span R^11 [N, `span_check.py`: smallest relative singular values
  1.1e-5 and 7.7e-4 at 20-digit data], and spanning plus the order conditions is all the proof of Lemma G uses; so no
  argument of this kind can reach k = j0+1. I reproduced d = 0,0,0,1,1,3,4,7,8 and dh = 0,0,0,1,2,4,5,7,8 with
  `rkn/cutspaces.py ... 8 15` [N]; at k = 2 = j0+1, d_4 - d_2 = 1. Suggested wording: "cannot be proved by the same
  argument: Hairer's order-10 tableau, whose columns and rows span, has d_2 = 0, d_4 = 1".
- C4 (Section 4, remark on the old column). See Section 3 below: the old column exceeds `count_superlinear.py` by up to
  3 (p = 82, 90, 98), not "one more", and part of the difference is not about START/END.
- C5 (Section 0, "Lemma G is larger for all p up to about 160"). With Lemmas 1-3 in both counts, the count with
  Theorem 3 and without Lemma G first exceeds the count with Lemma G and without Theorem 3 at p = 177 [X]. "Up to about
  160" is not wrong as an understatement; "up to 176" is the computed value.

## 3. The count

`recount.py` (written independently of `count_G.py`; least dimension vectors by relaxation of a list of difference
constraints; all cuts with k + l <= p-1, not only k + l = p-1). Ingredients per branch (START, END), applied to the
normalized minimal generalized tableau: d_0 = d_1 = 0, dh_0 = 0; monotone; Lemma 2 (d_2 >= 1 unless START, dh_2 >= 1
unless END); Lemma 1 (x_(j+2) >= x_j + 1, 1 <= j <= p-1); Lemma G (x_(k+2) >= x_k + 2, j0+3 <= k <= p-4);
Theorem 3 (x_(j+4) >= x_j + delta_min(j) with (delta+1)(delta+6) >= j+1, for 2(j+4) <= p-1, or <= p under START for
columns / END for rows); cuts (I), (II) with the uniqueness ranges and the extra e_n, e_1^T of Lemma 3; minimum over
branches; running maximum in p.

Results [X] (`recount_out.txt`):
- Positive control: with Lemma G and Theorem 3 off, the bound is exactly p - 1 for 3 <= p <= 100 and equals
  `count_bound.py` at every p.
- `table_G.txt`: both columns agree with mine at all p = 3..100 (no mismatch).
- New column = floor((3p-11)/2) for 11 <= p <= 100; nothing changes for p <= 10 (p - 1).
- Hand check at p = 11 (q = 5): branch (not START, END), cut l = k = 5: 6 + d_5 + dh_5 = 6 + 3 + 2 = 11 (d_5 >= d_3 + 2 by
  Lemma G at k = 3; no e_n since 2l = p-1 without START). Branch (START, END): 6 + 2 + 1 + 2 = 11 (e_n by Lemma 3(c)).
  In general (not START, END), p = 2q+1: (q+1) + (q-2) + (q-3) = 3q - 4 = (3p-11)/2.
- Theorem 3 is not needed for p <= 100: the new column is the same with Theorem 3 off; it first matters at p = 108.
  The START/END extension of Theorem 3's range first matters for the new bound at p = 108 as well.

**The "old" column against `count_superlinear.py`** [X]. The old column (Lemmas 1-3 + Theorem 3, no Lemma G) first
exceeds p - 1 at p = 57, as `count_superlinear.py` does, and differs from it from p = 57 on, by 1 at most orders and
by 2 at p = 58, 66, 74 and by 3 at p = 82, 90, 98. Decomposition:
- (i) START/END refinements of Lemmas 2 and 3 (d_2 >= 1 without START, e_n, e_1^T, the wider uniqueness range) in the
  branch count, combined with Theorem 3's increments: this is the +1 at p = 57 and most orders. `count_superlinear.py`
  uses none of the branch refinements.
- (ii) Theorem 3 with the range extended to 2(j+4) <= p under START (columns) or END (rows): +1 exactly at
  p = 58, 66, 74, 82, 90, 98.
- (iii) `count_superlinear.py` uses one cut for even p and is not monotone in p (it gives 89 at p = 81 and 88 at
  p = 82). A branch-free count (no START/END refinement at all, Theorem 3 without extension) over all cuts already
  gives one more than `count_superlinear.py` at p = 82, 90, 98 and agrees with it elsewhere.

**Is the combination justified?** Yes [P].
- (i): Lemmas 1-3 and Theorem 3 are inequalities on the same numbers d_l, dh_k of the same (normalized, minimal
  generalized) tableau; Theorem 3 holds in every branch, so its increments may be combined with the branch-specific
  Lemmas 2-3. Theorem 3's proof uses no property of the first or last stage.
- (ii): in the proof of Theorem 3 (and of Theorem 1 of `superlinear/PROOF.md`, which it follows), the order p enters
  only through the uniqueness of column polynomials on E_i, i <= j+4 (the map phi with kernel F_i, |D_i| = i+1, and
  formula (1) for dim A_s(i)); the relation R x in F_(j+4) and Steps 2-6 are algebra. Lemma 3(a) gives uniqueness for
  2l <= p under START, Lemma 3(b) for rows for 2k <= p under END. So Theorem 3 holds for 2(j+4) <= p in those branches.
- The author's sentence "that combination is not part of Theorem 3 as checked" is accurate as a description of what
  was checked before; the combination itself is valid. In any case it does not affect the new bound at p <= 100.

## 4. Consistency with known upper bounds

`consistency.py` [X on the numbers; the upper bounds are quoted from the notes]: no violation for p = 3..100. Upper
bounds used: RKN methods at p = 3..8 (2, 3, 4, 5, 7, 8), S_RKN(9) <= 11, S_RKN(10) <= 11, S_RKN(12) <= 17 (`rkn/NOTES.md`
Sections 1, 5); S_RKN <= S_RK with the exact upper bounds of `stage_bounds.md` for p <= 31 and (2/3)p^(3/2) + 4p beyond;
monotonicity in p. Smallest gaps: 0 at p = 3..6 (exact values), 1 at p = 7, 8; 2 at p = 10; 6 at p = 11; 5 at p = 12.

## Files (this folder)

- `recount.py`: independent count; `python3 recount.py 100` writes the table (`recount_out.txt`: p, new, raw new,
  old with the Theorem-3 extension, old without it, new without the extension, floor((3p-11)/2), worst branch/cut).
- `consistency.py`: lower bounds against the upper bounds listed above.
- `span_check.py`: rank of the columns w 1 and rows d w, b w of a stored RKN tableau (used for C3).
- No workstation jobs were run; core 50 was not used.
