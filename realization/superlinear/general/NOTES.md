# The columns with polynomial zero grow faster than linearly

Date: 2026-12-07. Status: **proofs by hand; checked independently in `../../checks/superlinear/CHECK.md` (no error found).** Not formalized. The final version of the main result, with a better constant, is `../PROOF.md`.
Only the caterpillar conditions are used, over any field K of characteristic 0.
Labels: [P] proved here; [X] computed exactly; [Q] quoted; [C] conjecture or open.

**Answers to LEADS.md.** With d_k = dim F_k, order p, and 2(k+1) <= p:
- (Q1) yes [P]: d_{k+1} >= d_k + g as soon as k >= 6g^2 + g - 1 (Theorem 2).
- (Q2) yes [P]: growth by exactly two is impossible for k >= 56 (Theorem 2 with growth 2).
- (Q3) yes [P]: d_k >= (k-2)^{3/2}/3 - 5k/4 (Corollary 3).
- (Q4) no such family exists [P].

So the number of stages divided by p is unbounded: at least (2/3)(q-3)^{3/2} - 3q/2 stages, q = floor(p/2) >= 3. This is
p^{3/2}/(3 sqrt 2) = 0.2357 p^{3/2} to leading order.

## 1. Setting

P_k: polynomials in t of degree <= k. J: integration from 0. A *system* is (A, C, z): A an n x n strictly lower triangular matrix, C diagonal,
z a column. E_k is the span of the columns w(A,C)z over words w of length <= k. We say that *polynomials are well defined
up to degree k* if there is a linear map phi: E_k -> P_k with phi(w(A,C)z) = w(J,t)1 for |w| <= k. Then for x in E_{k-1}

  phi(Ax) = J phi(x),  phi(Cx) = t phi(x).   (1)

phi is onto, since phi(C^i z) = t^i. For i <= k put F_i = {x in E_i : phi(x) = 0}, e_i = dim E_i, d_i = dim F_i. So e_i = i+1+d_i, and
AF_i + CF_i is contained in F_{i+1} for i < k.

Two systems are used [Q, `short_proofs.tex`, lem:sep and the section on reflection]:
- *columns* of a generalized tableau of order p with the fewest stages: z = eta; polynomials are well defined up to degree k if 2k <= p;
- *rows*: transpose and reverse the order of the stages, replace C by I - C, take z = b^T reversed, and write weights as polynomials in 1-t. Then J* becomes J.
  Weights are well defined up to degree k if 2k <= p-1, and F_k corresponds to Fh_k. (h = 0 is not needed: A eta = C eta is not used below.)

**Pivots.** For a space U of columns, piv(U) is the set of first nonzero positions of its nonzero elements; |piv(U)| = dim U. M_s is the space of columns that
vanish at the stages 1..s. Then dim(U cap M_s) is the number of pivots > s, and for s < s' the restriction of U cap M_s to the stages
s+1..s' has dimension |piv(U) cap (s,s']|, because its kernel is U cap M_s'.

D_i = piv(E_i) \ piv(F_i). Since F_i is in E_i, **|D_i| = e_i - d_i = i+1**.

**Polynomials that occur after stage s.** A_s(i) = phi(E_i cap M_s), a subspace of P_i. Its dimension is
  alpha_s(i) = |piv(E_i) cap (s,n]| - |piv(F_i) cap (s,n]|.   (2)

**Lemma 1 [P].** *Let T be a finite-dimensional space, C diagonalizable on T with eigenvalues in K, A nilpotent on T, and CA - AC = A^2. Then A^2 = 0.*

*Proof.* [C, A^m] = m A^{m+1}. If A^2 != 0, let N >= 2 be largest with A^N != 0. Then [C, A^{N-1}] = (N-1)A^N != 0, but
[C,[C,A^{N-1}]] = (N-1)N A^{N+1} = 0. The map X -> [C,X] is diagonalizable on End(T), so its square and the map itself have the same kernel. Contradiction. QED
(Zhang's remark, quoted in `connections/CONNECTIONS.md`. **This is where diagonal C is used.**)

## 2. Two steps

**Theorem 1 [P].** *Let polynomials be well defined up to degree j+2, and delta = d_{j+2} - d_j. Then j+1 <= delta^2 + 5 delta + 3.*
*Equivalently d_{j+2} - d_j >= (sqrt(4j+17) - 5)/2.*

*Proof.* Let N_E = piv(E_{j+2}) \ piv(E_j) and N_F = piv(F_{j+2}) \ piv(F_j), the new pivots. |N_F| = delta and |N_E| = e_{j+2} - e_j = delta + 2. The stages in N_E or N_F cut
{1..n} into *blocks*: maximal (possibly empty) intervals I = (s,s'] without new pivots. Put f(s) = alpha_s(j+2) - alpha_s(j). By (2), f(s) = |N_E cap (s,n]| - |N_F cap (s,n]|.

*Claim: |D_j cap I| <= f(s) for every block I = (s,s'].*
For i = j, j+1, j+2 let R_i and G_i be the restrictions of E_i cap M_s and F_i cap M_s to the stages in I. They increase with i. Their dimensions are the numbers of pivots
of E_i and F_i in I, which are the same for i = j and i = j+2. So R_i = R and G_i = G do not depend on i.

Let A_I, C_I be the diagonal blocks of A, C on I. If x is in E_j cap M_s, then Ax and Cx are in E_{j+1} cap M_s, and their restrictions to I are A_I x_I and C_I x_I,
because x vanishes before I and A is lower triangular. So A_I and C_I map R = R_j to R_{j+1} = R, and in the same way G to G. Let T = R/G. On T, C_I is
diagonalizable and A_I is nilpotent. For x in E_j cap M_s the column (CA-AC-A^2)x is in E_{j+2} cap M_s, and its polynomial is 0 because tJ - Jt = J^2. So it is in F_{j+2} cap M_s,
and its restriction is in G. Hence CA - AC = A^2 on T, and A^2 = 0 on T by Lemma 1.

So for x in E_j cap M_s there is y in F_{j+2} cap M_s that agrees with A^2x on I. Then A^2x - y is in E_{j+2} cap M_s', and J^2 phi(x) is in A_s'(j+2). Thus
  J^2 A_s(j) is contained in A_s'(j+2), which is contained in A_s(j+2).
J is injective, so dim A_s(j+2) - dim A_s'(j+2) <= alpha_s(j+2) - alpha_s(j) = f(s). By (2) the left side is |piv(E_{j+2}) cap I| - |piv(F_{j+2}) cap I| = |D_j cap I|. This proves the claim.

*Sum.* D_j contains no stage of N_E. Let a = |N_F \ N_E| and c = |N_F cap N_E|, so a + c = delta and |N_E \ N_F| = a+2. Then
 j+1 = |D_j| <= a + (sum of f(s) over all blocks).
From left to right, f starts at f(0) = 2. It increases by 1 at a stage in N_F only, decreases by 1 at a stage in N_E only, and does not change at a stage in both. The sum is largest if the stages in N_F only come first and
those in N_E only come last. It is then (2+3+...+(a+2)) + c(a+2) + ((a+1)+...+0) = (a+2)^2 - 1 + c(a+2). With c = delta - a, the bound a + (a+2)^2 - 1 + (delta-a)(a+2) increases
with a, and at a = delta it is delta^2 + 5 delta + 3. QED

## 3. One step

Theorem 1 does not exclude that small and large growth alternate. The next theorem does, with a worse constant.

**Lemma 4 [P].** *Let C be diagonal and A strictly lower triangular, of size m, let rho be the rank of L = CA - AC - A^2 and r = m - rank A. Then m <= 2(rho+1) r.*

*Proof.* L is strictly lower triangular. Let I_1 be the longest initial interval of indices whose diagonal block of L is zero, I_2 the longest interval after it with this property, and so on: I_1,...,I_q. (Blocks of size one are zero, so this is possible.) Let i_l be
the first index of I_{l+1}. The block on I_l and i_l is not zero, so L has a nonzero entry at (i_l, j_l) with j_l in I_l, for l = 1..q-1. If l' > l then j_l' >= i_l, so the entry at (i_l, j_l') is 0. So this (q-1) x (q-1) submatrix is triangular
with nonzero diagonal, and q-1 <= rho. On an interval the diagonal block of A^2 is the square of the diagonal block of A. So each diagonal block satisfies Lemma 1 and has square zero. Hence A^{2q} = 0, and a nilpotent matrix with r Jordan blocks of size <= 2q has m <= 2qr. QED

**Theorem 2 [P].** *Let polynomials be well defined up to degree j+1, and g = d_{j+1} - d_j. Then j+1 <= 6(g+1)^2 + g.*

*Proof.* Now let N_E, N_F be the new pivots from degree j to j+1: |N_F| = g, |N_E| = g+1. Define blocks as before, and f(s) = alpha_s(j+1) - alpha_s(j) = |N_E cap (s,n]| - |N_F cap (s,n]|. For a block I = (s,s'], R and G are the same for i = j, j+1, so they are invariant under A_I and C_I. Let T = R/G; dim T = |D_j cap I|.

*Basis.* T has a basis in which C_I is diagonal and A_I strictly lower triangular. (As in lem:min: R is the sum of its C-eigenspaces. Take in each eigenspace a basis with distinct pivots, with an element of G at each pivot of G. A column with eigenvalue la has its pivot at a stage with node la, so all pivots are distinct. A moves
an element with pivot i into the span of the basis elements with pivots > i. Drop the elements of G.)

*Corank of A on T.* T is isomorphic to A_s(j+1)/A_s'(j+1), and the image of A contains the image of J A_s(j). So dim T/AT <= alpha_s(j+1) - alpha_s(j) = f(s).

*Rank of CA - AC - A^2 on T.* Let Y = {x in E_j : Ax and Cx are in E_j}. It is the kernel of a map E_j -> (E_{j+1}/E_j)^2, so its codimension in E_j is at most 2(g+1). For x in Y cap M_s the column (CA-AC-A^2)x is in E_{j+1} cap M_s, and by (1), applied to x, Ax and Cx in E_j, its polynomial is 0.
So its restriction to I is in G. The restriction of Y cap M_s to I has codimension y_I = |(piv(E_j) \ piv(Y)) cap I| in R. So the rank is at most y_I, and the sum of y_I over all blocks is at most 2(g+1).

By Lemma 4, |D_j cap I| <= 2(y_I+1) f(s). As in Theorem 1, now with f(0) = 1, the sum of f(s) over the blocks is at most (a+1)^2 + c(a+1) = (a+1)(g+1) <= (g+1)^2, and f(s) <= g+1. So
 j+1 <= g + 2(g+1)^2 + 2(g+1) * 2(g+1) = 6(g+1)^2 + g. QED

## 4. Consequences

**Corollary 3 [P].** (a) If polynomials are well defined up to degree k >= 2, then d_k >= (k-2)^{3/2}/3 - 5k/4.
(b) Order p needs at least (2/3)(q-3)^{3/2} - 3q/2 stages, q = floor(p/2) >= 3.
(c) A continuous explicit method of order p >= 3 needs at least p + (p-3)^{3/2}/3 - 5(p-1)/4 stages.

*Proof.* (a) Sum Theorem 1 over j = k-2, k-4, ... >= 0. There are at most k/2 terms, each at least sqrt(j) - 5/2, and sqrt(j) is at least half the integral of sqrt(x) from max(j-2,0) to j.
(b) For p = 2q, Fh_{q-1} is orthogonal to E_q, so n >= q+1 + d_q + dim Fh_{q-1}. For p = 2q+1, n >= q+1 + d_q + dim Fh_q. Apply (a) to columns and rows (2(q-1) <= p-1 and 2q <= p-1 respectively).
(c) s >= p + d_{p-1}, and polynomials are well defined up to degree p-1 [Q, `connections/CONNECTIONS.md`, Section 2]. QED

**Numbers [X]** (`bound.py`; d_5 >= 5 and growth >= 2 from `growth/PROOF.md`, with Theorems 1 and 2; even p):

| p | 80 | 90 | 100 | 200 | 500 | 1000 | 2000 | 5000 |
|---|---|---|---|---|---|---|---|---|
| 5q-11 | 189 | 214 | 239 | 489 | 1239 | 2489 | 4989 | 12489 |
| now | 189 | 219 | 249 | 639 | 2473 | 7056 | 20209 | 81015 |

The first improvement among even orders is at p = 82. Nothing changes at the orders of practical interest.

## 5. Where the hypotheses are used, and tests

- *Diagonal C:* only in Lemma 1. For K[t]/t^m with C = t (nilpotent), F = 0 and all of D_j lies in one block. The claim is false there.
- *Well-defined polynomials:* |D_i| = i+1, and G consists exactly of the restrictions of columns with polynomial zero. For Euler's method with constant step polynomials are well defined only up to degree 1. The same holds for the grids q^i with
  Jackson's integral: J_q t = t^2/(1+q), so AC eta - C^2 eta/2 is a nonzero multiple of C^2 eta, which would have both polynomials 0 and t^2 (q != 1). These systems are not covered, and |D_i| = i+1 fails for them.
- *Extrapolation:* dim F_k = k(k-1)/2 in the examples computed, as long as polynomials are well defined.
- *Growth by one:* Theorem 2 excludes it only for j >= 25; `growth/PROOF.md` excludes it from degree 5. No conflict.
- *One operator C:* the relaxed model of CONNECTIONS.md (free functionals) has O(p log p) stages, which is less than p^{3/2}. There is no conflict, since the relation tJ - Jt = J^2 is used for a single diagonal C.

`python3 test_blocks.py` (2 s, exact modulo primes, from the definitions) checks the block inequalities |D_j cap I| <= f(s) and |D_j cap I| <= 2(y_I+1) f(s), and both theorems, for Picard iteration and extrapolated Euler methods (also with the stages renumbered at random),
the stored 14-stage tableaux of order 10 over prime fields (columns and rows), and 1500 random systems: no violation. The controls behave as stated above. **These tests are weak:** the blocks in the examples contain at most two elements of D_j, and the theorems themselves say little at such small j.
They test the bookkeeping, not the asymptotic statement.

## 6. The leads in LEADS.md, item 5

None of this is needed for the proofs above.

- *Limit module M.* Right. For the bound on dim E_k one needs d_k <= Bk for all k <= p/2 along a sequence p -> infinity. C is diagonalizable on M/M_m because M/M_m is an invariant space of columns on finitely many stages. The set of pivots can have any countable order type a priori.
  By Theorem 1 no such M with linear growth exists.
- *M/(intersection of M_m) is infinite-dimensional and has growth at least one.* Right: it maps onto the columns on the first r stages for every standard r, and the filtration of a cyclic module grows strictly until it stops.
- *Submodules of K[t] are 0 and t^j K[t].* Right. A nonzero submodule is an ideal (u). On K[t]/(u), J is nilpotent (finite dimension, tJ - Jt = J^2, characteristic 0). t has only the eigenvalue 0 on K[t]/((u) + J K[t]), because J K[t] = t K[t]. By the filtration with powers of J, t has only the eigenvalue 0 on K[t]/(u). So u = t^j up to a factor.
- *phi(Q') contains t^{j+1}K[t].* Right, with the proof given there. The local form of this argument, with finitely many stages far from the beginning, is the proof of Theorem 1; there the conclusion is J^2 A_s in A_s'.
- *Relations sum q_i(C)A^i x = 0.* Right, by counting the columns C^a A^i x. If q_0 = 0, use the relation for A^i x with the smallest i for which q_i != 0. It determines x only up to its entries at the stages where q_0(c) = 0, and there may be infinitely many of these.
- *Linear growth bounds the number of pivots with the same node.* **Wrong as stated.** The pivots of (C-la)E_k avoid the node la, so at most e_{k+1} - e_k + dim(E_k cap ker(C-la)) pivots of E_{k+1} have node la. The last term, the torsion over K[C], is not bounded by the growth:
  for C = 0 and A a single nilpotent chain the growth is one and all nodes are equal. The bound holds if there is no torsion.

## 7. What is open, and why this argument stops at k^{3/2}

- Open: the smallest possible growth of dim F_k. The lower bound here is of order k^{3/2} [P]; the construction of He and Huang, as quoted in CONNECTIONS.md, has dim <= k(k-1)/2 [Q, not reread here]. I do not know whether either order of growth is right.
- In Theorem 1 there are about 2 delta blocks, each with up to about delta elements of D_j. An exponent 2 would follow if the number of elements of D_j per block were bounded. In all examples computed it is at most 2, but I have no proof and the examples are small.
- Lemma 4 is sharp up to the factor 2 [P, X]: take q layers of r stages, all nodes distinct, with a_il = u_i u_l/(c_i - c_l) between neighboring layers (an invertible Cauchy matrix if all u_i != 0) and a_il = (A^2)_il/(c_i - c_l) between layers further apart. Then m = qr, A has corank r, and CA - AC - A^2 has rank q-1.
  So linear algebra on one block cannot give more. One would have to use that T is a quotient of spaces of polynomials.
- At practical orders, a better version of the claim for small f would be needed. For example f(s) = 0 implies that the block contains no element of D_j, and f(s) = 1 at most one.

Reproduction: `python3 test_blocks.py` (2 s), `python3 bound.py` (30 s).
