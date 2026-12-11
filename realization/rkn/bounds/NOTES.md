# RKN stage lower bounds: growth by two over two degrees (Lemma G)

Date 2026-12-11. One research agent, reporting to the realization supervisor. **Checked twice**
(`realization/checks/rkn_bounds_a/CHECK.md`, `realization/checks/rkn_bounds_b/CHECK.md`): both find that Lemma G and the
bound hold; check B proved Lemma G independently, and both recomputed the table independently. Their wording corrections
are applied and marked inline "[corrected, check A/B]" or "[added from check A/B]". Labels: [P] proved by hand here,
[X] exact computation, [M] modulo a prime, [N] numerical, [H] hypothesis.

## 0. Result

**Lemma G [P].** Let (A, C, eta, d, b) be a generalized RKN tableau of order p with the fewest stages, normalized as in
Section 1 [corrected, check B: the lemma is stated for the normalized tableau], and let F_k be the column spaces of
`../NOTES.md` Section 3.1 (or the row spaces Fhat_k). Put j0 = 1 under START and j0 = 0 otherwise, where START means
H' != K^n, H' = span{w eta : |w| >= 1} (after the normalization: c_1 = 0); for rows, j0 = 1 under END, meaning some
x != 0 has Ax = 0, Cx = x, bx = 0 (after the normalization: c_n = 1 and b_n = 0) [corrected, check B: before, START and
END were defined by c_1 = 0 and by c_n = 1, b_n = 0, which is right only after the normalization; a tableau with
c_1 != 0 can have H' != K^n]. If j0 + 3 <= k <= p - 4, then dim F_(k+2) >= dim F_k + 2, and the same for Fhat.

[Added from check A] Minimality is used only through the two spanning properties of Section 1 (the columns w eta span
K^n; the rows d w, b w span the row space). So Lemma G holds, with the same proof, for every normalized generalized
tableau with both spanning properties [P, check A remark 2]. This makes the lemma testable on methods that are not known
to have the fewest stages (Section 5, item 5).

Lemma 1 of `../NOTES.md` gives only + 1 over two degrees. With Lemmas 1-3 and Theorem 3 of `../NOTES.md`, `count_G.py`
[X, the count] gives

**S_RKN(p) >= floor((3p - 11)/2) for 11 <= p <= 100** (11, 12, 14, 15, 17, ... ; 54 at p = 40, 144 at p = 100), against
p - 1 before for p <= 56 and 116 at p = 100 (FINDINGS 180) [corrected, from check B's C4: was "117", the old column of
`table_G.txt`, which includes refinements that are not in the checked count of FINDINGS 180; see Section 4].
Nothing changes for p <= 10. Full table: `table_G.txt` (columns: p, old bound, new bound, worst branch and cut).
[Added from checks A and B] For p <= 107 (so for the whole stated range) the bound rests on Lemmas 1-3 and Lemma G alone:
`count_G.py` gives the same values with Theorem 3 switched off, and both checks' independent counts reproduce the new
column [X]. Theorem 3, with the START/END extension of its range (Section 4), first changes the bound at p = 108 (157
against 156).
Asymptotically the bound is still 0.118 p^(3/2) (Theorem 3). The count with Lemma G and without Theorem 3 is larger than
the count with Theorem 3 and without Lemma G for 11 <= p <= 176; at p = 177 Theorem 3 first gives more (263 against 260 for
`../count_superlinear.py`, check A) [X, checks A and B] [corrected, checks A and B: was "for all p up to about 160"].

Consistency: all new values are below the known upper bounds (S_RKN(10) <= 11, S_RKN(11), S_RKN(12) <= 17, and
S_RKN <= S_RK).

## 1. Setting and notation

As in `../NOTES.md` Section 3. A = abar (strictly lower triangular), C = diag(c), deg A = 2, deg C = 1.
nu_j = A C^j - C^(j+2)/((j+1)(j+2)). *Generalized tableau*: (A, C, eta, d, b) with d w eta = <Q_w> (deg w <= p-1) and
b w eta = <(1-t) Q_w> (deg w <= p-2); no condition on A eta (`../NOTES.md`, Lemma 6). Among these, take one with the
fewest stages n; an RKN method of order p with s stages has s >= n.

*Two kinds of system.* Type 1 (columns): generator eta with polynomial 1; E_l = span{w eta : deg w <= l};
F_l = span{u nu_j eta : deg u + j + 2 <= l}; dual rows d w (polynomial from 1) and b w (from 1 - t).
Type 2 (rows, reflected): transpose and reverse the stages, C -> I - C, t -> 1 - t (J* becomes J); generators
eta = d^T (polynomial 1) and beta = b^T (polynomial t); delta := beta - C eta (this is bhat); F_l = span{u nu_j eta}
+ span{u delta : deg u + 1 <= l} (these are the Fhat_l); dual element: the column eta (the column 1 for a method)
[corrected, check B: was "the original column 1"; for a generalized tableau it is eta].
In both types every word column of degree <= l equals Q(C) eta + (element of F_l), Q its polynomial, by reduction at the
rightmost A (and w beta = w C eta + w delta). **No uniqueness of polynomials is used in this note.**

*Moments.* For a row r (type 1) put M(r)_j = r C^j eta / j!. If r is orthogonal to F_(k+2) and j <= k, then
r A C^j eta = r C^(j+2) eta/((j+1)(j+2)) + r nu_j eta = r C^(j+2) eta/((j+1)(j+2)), since nu_j eta is in F_(j+2), so

  (M-A)  M(rA)_j = M(r)_(j+2)   for j <= k, if r is orthogonal to F_(k+2).

A row identity r C = x r gives (j+1) M(r)_(j+1) = x M(r)_j for **all** j (pure algebra, no orthogonality needed).

*Spanning* [P]: in a minimal generalized tableau the columns w eta span K^n and the rows d w, b w span the row space
(proof of `lem:min` of `writeup/proof/short_proofs.tex`, transcribed: an invariant subspace or row space gives a smaller
generalized tableau after choosing a basis of C-eigenvectors with distinct pivots; no condition A eta = C eta is needed).

*Normalization of the ends* [P]. Type 1: let H' = span{w eta : |w| >= 1}. Either H' = K^n, or H' is a hyperplane with
annihilator u0, and then u0 C = 0, u0 A = 0 (C H', A H' lie in H', and u0 C eta = 0, u0 A eta = 0 because C eta, A eta
are in H'). Let i0 be the last index in the support of u0 (all of it has c_i = 0). T = identity with row i0 replaced by
(e_(i0) - sum_(i != i0) u0_i e_i)/u0_(i0) is lower triangular, commutes with C (it mixes only stages with node 0), and
u0 T = e_(i0)^T. Replacing (A, eta, d, b) by (T^-1 A T, T^-1 eta, dT, bT) keeps all conditions and the triangular form;
then row i0 of A is zero, so stage i0 can be moved to the front. After this, START (c_1 = 0) holds iff H' != K^n, and then
H' = {x : x_1 = 0}. Type 2: the same with the transposed roles gives END (c_n = 1, b_n = 0) iff some x != 0 has Ax = 0,
Cx = x, bx = 0, and then such x is e_n (proof as situation (ii) of `sec:higher` in `short_proofs.tex`: T = identity with
column j replaced by x). [Added from check A] Such an x exists iff the rows d w(A, I - C), |w| >= 1, and b w do not span
the row space: the type-2 analog of H' is built with the letters A and the reflected I - C, not A and C (d C e_n = d_n
!= 0). Both normalizations can be made together (one touches only node-0 stages, the other node-1
stages). *Relevant stages*: all stages, or all but stage 1 (type 1 under START) or all but stage n (type 2 under END).
Rows on relevant stages act on H'; A and C act on H' by restriction. j0 = 1 exactly when a stage is irrelevant: then
moments are used only for j >= 1 (the columns C^j eta, j >= 1, lie in H').
[Added from check A] In Sections 2 and 3, stage indices count relevant stages only: "the first m relevant stages",
"ends at m+1", (r_1)_(m+1), c_(m+2), c_(m+3) refer to the (m+1)-th, (m+2)-th, ... relevant stage; under START the
(m+2)-th relevant stage is stage m+3.
[Added from checks A and B] The normalized tableau is again a minimal generalized tableau, with the same dimensions d_l,
dh_k, and Lemmas 1-3 of `../NOTES.md` hold for it with START/END as defined here (check A, Section 4; check B, C2): this
answers the question in the caveat of Section 4.

## 2. Four facts

Write the proof for type 1; the type-2 changes are given in brackets.

(a) *If y is in F_k, k <= p-2, Ay = 0 and Cy = x y, then y = 0.* Every d w y and b w y is a multiple of d y or b y, or 0,
and d y = b y = 0 (d is orthogonal to F_l for l <= p-1, b for l <= p-2). So y is orthogonal to all rows; spanning gives
y = 0. [Type 2: y is a row in Fhat_k with yA = 0, yC = x y; y w eta is a multiple of y eta = 0 (k <= p-1), or 0, so
y = 0 by column spanning.] [corrected, check B: was "y w 1", "y 1"]

(b) *A row u on relevant stages, orthogonal to F_3, with uA = 0 and uC = x u, is zero.* The column nu_1 eta = A C eta -
C^3 eta/6 is in F_3 and C eta is in H', so 0 = u(A C eta) = u(C^3 eta)/6 = x^2 u(C eta)/6. If x = 0, then uC = 0 on the
relevant stages, and u(C eta) = sum over relevant i of u_i c_i eta_i = 0. So u(C eta) = 0 in either case. From
nu_0 eta in F_2: u(A eta) = u(C^2 eta)/2 = x u(C eta)/2 = 0. Every column w eta with |w| >= 1 ends (on the right) in
C eta or A eta; a word applied after that contributes x^a or 0 (u C^a A = x^a uA = 0 on H'). So u vanishes on H', i.e.
u = 0 on the relevant stages. [Type 2: also delta in F_1 gives u(beta) = u(C eta), and the columns w beta are covered
the same way.]

(c) *C^l eta is not in F_k for 0 <= l <= k <= p-1*: d C^l eta = <t^l> = 1/(l+1) != 0, while d is orthogonal to F_k.
[Type 2: pair with eta: <(1-t)^l> != 0.] [corrected, check B: was "the original column 1"]

(d) *Rows orthogonal to F_(k+2).* d and dC (type 1) are orthogonal to F_(k+2) if k <= p-4, and they are independent on
the relevant stages: x d + y dC = 0 on H' gives x/(j+1) + y/(j+2) = 0 for j = j0, j0+1, so x = y = 0. [Type 2: the
columns eta and C eta; corrected, check B: was "the original columns 1 and C1".] Hence the rows on relevant stages
orthogonal to F_(k+2) form a space of dimension >= 2.

## 3. Proof of Lemma G

Suppose dim F_(k+2) = dim F_k + 1 =: m + 1, with j0 + 3 <= k <= p - 4. (F_k != 0 because k >= 3 and d_3 >= 1.)

**Step 0 (one step) [P].** Pivot = first nonzero relevant stage. Let tau be the last pivot of F_k and y in F_k with pivot
tau. Ay is in F_(k+2), (C - c_tau) y in F_(k+1), which is in F_(k+2); both vanish up to tau and not both are zero by (a).
So F_(k+2) has a pivot tau' > tau, and piv(F_(k+2)) = piv(F_k) + {tau'}. Let W be the rows on relevant stages before tau'
orthogonal to F_k. On the stages before tau' the restrictions of F_k and F_(k+2) are equal (same pivots there, F_k in
F_(k+2)), so W is orthogonal to F_(k+2); hence WA and WC are orthogonal to F_k (A F_k in F_(k+2), C F_k in F_(k+1)), and
they are supported before tau'. If W != 0, a row u in W with earliest last nonzero entry, at i, has uA = 0 and
u(C - c_i) = 0, so u = 0 by (b) (F_3 is in F_k). Thus W = 0: **F_k restricts bijectively onto the first m relevant stages
and F_(k+2) onto the first m+1.** Consequently: rows on relevant stages orthogonal to F_k (resp. F_(k+2)) and vanishing
after the (m+i)-th relevant stage form a space of dimension i (resp. i - 1). Let r_1 != 0 be orthogonal to F_k and end at
m+1, r_2 orthogonal to F_(k+2) ending at m+2 (exists by (d)), and r_3 orthogonal to F_(k+2) ending at m+3 (exists by (d)).
Since r_2 A, r_2(C - xi) (xi := c_(m+2)) end before m+2 and are orthogonal to F_k:

  r_2 A = alpha r_1,  r_2 (C - xi) = theta r_1.                                  (1)

Moments: a_j = M(r_1)_j, b_j = M(r_2)_j, e_j = M(r_3)_j (j >= j0).

**Step 1 (no two consecutive zeros) [P].** For j0 <= l <= k let f_l be the column of F_k that agrees with C^l eta on the
first m relevant stages and y_l = C^l eta - f_l (in E_k, zero on the first m relevant stages, and at stage 1 under START
since l >= 1). r_1 f_l = 0, so l! a_l = r_1 y_l = (r_1)_(m+1) (y_l)_(m+1); hence a_l = 0 iff y_l vanishes at m+1.
If a_l = 0: z = (l+1)(l+2) A y_l - C^2 y_l = (l+1)(l+2) nu_l eta - (l+1)(l+2) A f_l + C^2 f_l is in F_(k+2) (l <= k) and
vanishes on the first m+1 relevant stages, so z = 0: A y_l = C^2 y_l/((l+1)(l+2)). If moreover a_(l+1) = 0 (l+1 <= k):
C y_l - y_(l+1) = f_(l+1) - C f_l is in F_(k+1), vanishes on the first m+1 relevant stages, so y_(l+1) = C y_l. Let i be
the first nonzero entry of y_(l+1); then (A y_(l+1))_i = 0 gives c_i^2 (y_(l+1))_i = 0, so c_i = 0, but then
(y_(l+1))_i = c_i (y_l)_i = 0. So y_(l+1) = 0 and C^(l+1) eta = f_(l+1) is in F_k, against (c). **Hence (a_l, a_(l+1))
!= (0, 0) for j0 <= l < k.**

**Step 2 (the middle space).** F_k is in F_(k+1) in F_(k+2), so either F_(k+1) = F_k (Case II) or F_(k+1) = F_(k+2) (Case I).

**Case II [P].** C F_k is in F_(k+1) = F_k, so r_1 C is orthogonal to F_k; r_1 (C - c_(m+1)) ends before m+1, so it is 0:
r_1 C = xi_1 r_1, xi_1 := c_(m+1). Hence (j+1) a_(j+1) = xi_1 a_j for all j >= j0. If xi_1 = 0 or a_(j0) = 0, then
a_(j0+1) = a_(j0+2) = 0, against Step 1 (k >= j0+2). So a_j = a xi_1^j/j! with a xi_1 != 0; normalize a = 1.
From (1): b_(j+2) = alpha a_j for j0 <= j <= k (M-A), and (j+1) b_(j+1) - xi b_j = theta a_j for all j >= j0. For
j0+2 <= j <= k+1 both b_(j+1) = alpha a_(j-1) and b_j = alpha a_(j-2) are known, so
  alpha [(j+1) a_(j-1) - xi a_(j-2)] = theta a_j;  times j!/xi_1^(j-2):  alpha [(j+1) j xi_1 - xi j (j-1)] = theta xi_1^2.
This holds for the k - j0 >= 3 values j = j0+2, ..., k+1, so the quadratic in j vanishes identically:
alpha (xi_1 - xi) = 0, alpha (xi_1 + xi) = 0, theta xi_1^2 = 0. Then theta = 0, and alpha != 0 would give xi_1 = 0;
so alpha = theta = 0, i.e. r_2 A = 0 and r_2 C = xi r_2, and r_2 = 0 by (b). Contradiction.

**Case I [P].** C F_(k+1) is in F_(k+2) = F_(k+1), so the rows orthogonal to F_(k+1) = F_(k+2) are mapped into themselves
by right multiplication with C. r_2 (C - xi) ends before m+2 and is orthogonal to F_(k+2); such rows are 0, so theta = 0:
r_2 C = xi r_2. If alpha = 0, then r_2 = 0 by (b); so alpha != 0, normalize alpha = 1 (scale r_1). Then
(j+1) b_(j+1) = xi b_j for all j >= j0, and a_j = b_(j+2) for j0 <= j <= k (M-A). If xi = 0 or b_(j0) = 0, then
b_j = 0 for j >= j0+1, so a_(j0) = a_(j0+1) = 0, against Step 1. So b_j = xi^j/j! (normalized), xi != 0.
r_3 A ends before m+3 and is orthogonal to F_k, so r_3 A = lambda r_2 + mu r_1; replacing r_3 by r_3 - mu r_2 (allowed:
r_2 A = r_1) gives r_3 A = lambda r_2. r_3 (C - chi) (chi := c_(m+3)) is orthogonal to F_(k+2) by the invariance just
shown and ends before m+3, so r_3 (C - chi) = beta r_2. Hence e_(j+2) = lambda b_j for j0 <= j <= k (M-A) and
(j+1) e_(j+1) - chi e_j = beta b_j for all j >= j0. For j0+2 <= j <= k+1:
  lambda [(j+1) b_(j-1) - chi b_(j-2)] = beta b_j;  times j!/xi^(j-2):  lambda [(j+1) j xi - chi j (j-1)] = beta xi^2,
at k - j0 >= 3 values of j, so lambda (xi - chi) = lambda (xi + chi) = 0 and beta = 0; as xi != 0, lambda = 0. Then
r_3 A = 0 and r_3 C = chi r_3, so r_3 = 0 by (b). Contradiction. QED

Ranges used: Step 0 needs (a) at k (k <= p-2); Step 1 needs (c) (k <= p-1); r_3 needs (d) (k <= p-4); the polynomial
identities need k - j0 >= 3. [Type 2: identical with the bracketed facts; (b) needs F_3 = Fhat_3 in Fhat_k.]

## 4. The count (`count_G.py`)

Per branch (START, END), lower bounds for d_l and dh_k: d_0 = d_1 = 0, monotone, d_2 >= [not START], Lemma 1
(d_(j+2) >= d_j + 1), Lemma G (d_(k+2) >= d_k + 2 for j0+3 <= k <= p-4), Theorem 3 (only where 2(j+4) <= p-1, or
<= p under START); the same for dh with END. Cuts (I) and (II) with the uniqueness ranges and the extra e_n / e_1^T of
Lemma 3, exactly as in `../count_bound.py`; the bound is the minimum over the four branches of the best cut, then made
monotone in p (an order-p method has order p-1). `python3 count_G.py 100 v` prints the branch details.
Check against the old scripts [X]: with Lemma G switched off, `count_G.py` gives exactly p - 1 for 3 <= p <= 56 and,
for 3 <= p <= 100, never less than `../count_superlinear.py`. [Corrected, check B: the note said "one more at some
orders"; the old column exceeds `../count_superlinear.py` from p = 57 on, by 1 at most orders, by 2 at p = 58, 66, 74
and by 3 at p = 82, 90, 98 (117 against 116 at p = 100).] The difference has three sources (check B, Section 3):
(i) the START/END refinements of Lemmas 2 and 3 in the branch count, combined with the increments of Theorem 3 (+1 at
p = 57 and most orders); (ii) Theorem 3 with its range extended from 2(j+4) <= p-1 to 2(j+4) <= p under START (columns)
or END (rows) (+1 exactly at p = 58, 66, 74, 82, 90, 98); (iii) `../count_superlinear.py` itself uses a single cut for
even p and is not monotone in p (89 at p = 81, 88 at p = 82), so a count over all cuts without any branch refinement
and with Theorem 3 in its checked range already gives one more at p = 82, 90, 98. Sources (i) and (ii) are not part of
Theorem 3 as checked in FINDINGS 180; check B argues that both are valid [P, check B
only: Theorem 3 uses no property of the first or last stage, and the order enters its proof only through the
uniqueness of column polynomials, which Lemma 3(a), (b) give for 2l <= p under START, 2k <= p under END].
They do not affect the new bound for p <= 107 (Section 0).

Caveat for the checkers: Lemma G is stated for **minimal generalized** tableaux; `../NOTES.md` proves Lemmas 1-3 for
methods with the fewest stages, and its Lemma 6 notes (checker A, correction 1) that they hold for minimal generalized
tableaux with eta_1 != 0. The START/END normalization of Section 1 is used here to identify START/END with "H' is a
hyperplane"; this should be checked against Lemma 2 of `../NOTES.md` (d_2 >= 1 if not START: first entry of
A eta - C^2 eta/2 is -c_1^2 eta_1/2, nonzero when c_1 != 0 and eta_1 != 0).
[Added from checks A and B] Both checks confirm this [P]: eta_1 != 0 follows from column spanning, d_n != 0 and the
deletion of stage n in Lemma 3 from row spanning; after the normalization, "not START" means H' = K^n and c_1 != 0, and
START/END in Lemmas 2-3 and j0 in Lemma G refer to the same normalized tableau (check A, Section 4; check B, C2).

## 5. Open

1. **Lemma G at k = j0 + 2** (e.g. d_5 >= d_3 + 2 under START). Not proved. The arguments above leave two free equations
   in each case, and three rows do not close it. By the count, extending Lemma G there (in the START branch) would add one
   stage at every p >= 9, giving S_RKN(9) >= 9 and S_RKN(10) >= 10. Known methods (Hairer 1977, order 8; Hairer 1982,
   order 10) satisfy it [N]; so does every tableau in check A's tests (item 5 below) [M, N] [added from check A].
   The hypotheses used in the proof do not give Lemma G at k = j0 + 1: Hairer's order-10 method, whose columns and rows
   span and which is in the START branch, has d_2 = 0, d_4 = 1 [N, `../cutspaces.py`; reproduced by both checks], and so
   do the 8-stage order-8 methods of Hairer 1977 and Dormand-El-Mikkawy-Prince 1987 [M, two primes, check A]. None of
   these is known to have the fewest stages (S_RKN(8) in {7, 8}, S_RKN(10) in {9, 10, 11}), so they do not refute
   Lemma G at k = j0 + 1 for minimal tableaux; that case is open. [Corrected, checks A and B (C3): was "Lemma G at
   k = j0 + 1 is false in general".]
2. **Goal (a), S_RKN(7), S_RKN(8)**: nothing new here; Lemma G does not reach k <= 4 at these orders.
3. **The constant 0.118 in Theorem 3.** Not improved. The block argument needs a degree-4 window because the first
   relation among t and J^2 has degree 4; on a block of window 4 the quotient T satisfies A^2 = 0 and AC = CA, which also
   passes J^3 U_j into V_(j+3), but this changes only lower-order terms of the count. A larger constant needs a per-block
   bound better than f(s) - 1 or a window of 2 or 3; no route found.
4. **Next lemma** (d_(k+2) >= d_k + 3 for large k) would raise the slope from 3/2 to 2 per order; not attempted.
5. Data check [N]: Hairer's order-10 method (`../methods_known/hairer1982_o10_s11_table2.txt`): d = 0,0,0,1,1,3,4,7,8,
   dh = 0,0,0,1,2,4,5,7,8 (singular-value gaps >= 1e14), consistent with Lemma G.
   [Added from check A, Section 6] Tests of Lemma G on tableaux reduced to both spanning properties (independent code,
   `realization/checks/rkn_bounds_a/lemG_test.py`): 172 tableaux (known RKN methods, orders 3-10 [M or N]; exact RK
   methods of orders 8 and 10-14 used as RKN methods [M]; 115 RK methods of orders 8-45 built modulo 2147483579 [M];
   26 affine combinations of exact methods, reduced [M]) give 4,749 Lemma-G cases (k in [j0+3, p-4], columns and rows)
   and no violation. The smallest increment in the range is 3, so the tests do not probe the boundary of the lemma
   closely: they check the statement, while the proof is checked by hand.

## 6. Files

`count_G.py` (the count), `table_G.txt` (output for p = 3..100), `explore_step3.py` (exploration, not used in the proof).
No workstation jobs were run; core 43 was not used.
