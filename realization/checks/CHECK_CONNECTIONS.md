# Check of realization/connections/CONNECTIONS.md

Date: 2026-12-07. The document was not edited. `connections.py` was written and run before I opened the author's scripts. I then read
`five_products_order_five.py` and the start of `vgen.py` and `truncated_algebra.py`, and ran the first of these and
`functional_model.py dc`; their output agrees with mine.

Labels: **[P]** re-derived by hand; **[E]** computed exactly with my own code; **[N]** numerical; **[Q]** compared with the source.

## Verdict

**Correct after small fixes.** Every statement marked [P] or [X] that I was asked to check is right. The corollary s >= 2p-1 (p >= 6) for continuous
methods can drop its condition, because the surplus lemma is correct (`CHECK_THREE_HALVES.md`) and applies here. One citation points to the wrong version of a
paper (fix 2). The main interpretive claim of Section 1c was not proved in the document; I prove it below. Open question 5 has an immediate answer.

## Status

| Item | Status | What was checked |
|---|---|---|
| 1, dictionary; 2^p - 1 conditions | ok [P] | One stage gives one rank-one term. The phrase for the state is loose: fix 4. |
| 1a, s >= 2p-1 for truncated series | ok [P] | See below. |
| 1a, attained with 2p-1 stages | ok [P,E] | Rational arithmetic, p = 1..4, all words of length <= p+2 in M_0..M_{p-1}. The description needs one more detail: fix 5. |
| 1a, Zhang's p-stage weights tend to 0 above order p | ok [Q] | Stated and proved in his `erk-near-order-p-stage-closure/README.md`. It is true of that family, not of `erk-near-order-three-fixed-stages`. |
| 1c, five-stage scheme | ok [E,N] | See below. |
| 1c, five is optimal | ok [P] | b A^4 1 = 1/120 needs five stages. |
| 1c, table of random searches | **not rechecked** | The author already says that the zeros at (6,6) and (7,8) are not evidence. |
| 1d, recursion, table, explicitness | ok [P,E] | See below. |
| 2, s >= p + dim F_{p-1} >= 2p-2 | ok [P] | See below. |
| 2, corollary 2p-1 for p >= 6 | ok [P], now unconditional | See below. |
| 2, eight-stage order-5 example | ok [E] | All 16 caterpillar conditions hold for every theta; dim E = 1,2,4,6,8; dim F_4 = 3. |
| 2, values 1,2,4,6,8 at orders 1-5 | ok [Q] | Owren-Zennaro 1992, Section 1. |
| 3, generation of F_k by R | ok [P,E] | See below. |
| 3, h2 = -bR - h1 A + h1 Y | ok [P,E] | Expand with C = I - Y. It is for m = 0. |
| 3, Vfull_j: range and dimensions | ok [P,E,N] | See below. |

## Details

**1a, the subquotient step [P].** Let V = K^{1+s} with maps N_k of total tensor rank at most s, let Q be the reachable subspace and U its unobservable part.
Choose a linear section sigma: Q/U -> Q and a linear map pi: V -> Q/U that extends the quotient map on Q. Then the maps of the minimal
realization are pi N_k sigma. Applying pi and sigma to each rank-one term gives at most s rank-one terms. The individual terms need not preserve Q, and this
does not matter. The minimal realization has dimension p+1, but t^p is never a useful input and t^0 never an output, which leaves the p x p x p
tensor of K[t]/(t^p). The cited rank is over C; the finitely many entries of a tableau generate a field that embeds in C, so the bound holds over every K of characteristic 0.

**1c, the scheme [E].** I expanded one step as a noncommutative polynomial in M_0,...,M_4, with no use of caterpillar formulas, and compared it with the Taylor recursion
m y_m = sum M_k y_{m-1-k}. From the A, b, c and t^2 values printed in the document I solved for my own functionals on t^3 and t^4. All 31 words
of weight at most 5 agree. D(1) holds. With point values instead of the functionals, 4 words are wrong.
Convergence on my own 3x3 problem, M(t) = cos(3t)P + exp(-t)Q + S/(1+t), with 40-digit arithmetic and steps 1/10 to 1/160: observed
orders 4.980, 5.004, 5.006, 5.004 [N].

**1c, is t^2 really the cause? [P,E]** The scheme shows that freeing the functionals on t^2, t^3, t^4 together is enough. The document concludes that t^2 is
responsible, which needs the converse: with functionals 1, c = A1, c^2 on 1, t, t^2 and *free* functionals on t^3, t^4, five stages are still impossible. This is true
(`free_t2.py`). All caterpillar conditions except the word C^4 remain, since bC^3 1 and bAC^3 1 are the words M_2 M_0 and M_0 M_2 M_0.
Zhang's path identities give c_2(c_4-1) = 0 and c_3(c_5-1) = 0, so c_4 = 1. If c_5 = 1, then b(C-I)A^3 1 = 0, not -1/120. So c_3 = 0 and c_5 != 1. The row bA
on nodes 0, c_2, 0, 1 gives c_2 = 2/5, (bA)_4 = 1/36 and (Ac)_4 = 9/10. Then b_4(1-c_5) equals both 7/36 - 2c_5/9 and
1/9 - 5c_5/36, so c_5 = 1, a contradiction. My first version of this test wrongly dropped C^3 and AC^3 and seemed to refute the document; the correct
count above supports it.

**1d [P,E].** The contribution of n1 known coefficients to the next n2 is a Toeplitz matrix with n1+n2-1 different M_k, hence n1+n2-1 products. Each product uses
only coefficients from the finished half, so the scheme is explicit. My own construction has S(p+1) = 1, 3, 5, 8, 11, 14, 17 products for p = 1..7, asserts that each input uses only
earlier products, and has all 2^p - 1 words exact. The closed form S(2^r) and both rows of the table are right.

**2 [P].**

- *Theorem.* Two polynomials for one vector would have equal integrals over [0,theta] for all theta. So separation holds through degree p-1, not only p/2. The growth argument uses only
  that c is not in F_j.
- *Irreducible tableaux.* The reduction carries over. Deleting a stage that depends on earlier ones changes the weights by b_j(theta) + b_m(theta) kappa_j, with kappa independent of theta. All
  positive-length conditions are kept for every theta, and b_1(theta) is reset to give b(theta)1 = theta. The reduced method has fewer stages, so a bound for it bounds s.
- *Surplus lemma.* Its proof uses an irreducible tableau, c not in F_j for j <= 4, and separation through degree 4. It uses no output row. All this is available when p-1 >= 5. Hence
  dim F_5 >= 5, strict growth gives dim F_{p-1} >= p-1, and s >= 2p-1 for p >= 6.

**3 [P,E].** The kernel of (words) -> (polynomials) is a graded left ideal. It contains the two-sided ideal of R and the left multiples of A - C. Since the Jordan plane is a domain
with n+1 monomials in degree n, the quotient has dimension 1 in each degree, which is the dimension of the image. So the kernel is exactly this ideal. Checked on random tableaux with 6, 9, 12 and 30 stages, some with many zero
entries, k = 2..5 (dimensions 1, 4, 11, 26 for 30 stages).
Vfull_j uses words of length at most j+1, so it annihilates E_k for (j+1)+k <= p-1, as stated. The generic dimensions are 2^{j+2} - j - 3 for Vfull_j and 3*2^j - 2 for V_j, that
is, 1, 4, 11, 26 and 1, 4, 10, 22.

On stored methods the orthogonality range and V_j inside Vfull_j hold in every case. For the nine (9,13) files dim V_j = dim Vfull_j for j <= 3 and dim E_4 + dim Vfull_3 = 12, as
stated. **New [N]:** for the seven `hpproj` files dim Vfull_4 = 6 but dim V_4 = 5. So the enlargement is strict for real methods, although it does not improve a count there (dim E_3 + dim Vfull_4 = 12).
For the (6,7), (10,15) and (11,18) methods [E] the dimensions agree for all j computed.

**Open question 5 has an immediate answer [P].** Equality at (10,14) does force Vfull_j = V_j for j <= 3. Both lie between V_j and the annihilator of E_{8-j}, and equality makes
that annihilator equal to V_j, of dimension j (`CHECK_THREE_HALVES.md`, last section). So b u R v lies in V_j whenever |u| + |v| + 2 <= j+1. These are consequences of the order conditions and the
stage count, so they can be used as constraints in a search.

## Sources

| Source | Status [Q] |
|---|---|
| arXiv:1504.03732, Prop. 6.3 | Accurate: a regular nilpotent centralizer has rank 2m-1 and border rank m; the lower bound is by the substitution method. |
| arXiv:2310.02817, Lemma 2.2, Thm. 2.3 | Accurate, with the hypothesis order p > 1 (it gives q < number of distinct abscissas). The proof is in their Section 6. |
| arXiv:2605.16995, Section 5.1 and eq. (18) | Accurate **for version 2**: s(p) = (p^2-2p+8)/4 for even p, "well believed" quadratic growth, s >= dim D_n + dim Q_m, dimensions at most i(i-1)/2. See fix 2. |

Not opened: arXiv 1209.0746, 1710.09502, cs/0604101, 2003.04834, 2008.10872, 2007.09526, 1102.5071, 2112.01608, 2204.03603, and the items marked [Q*]. Sections 5-7 were read but not checked against sources.

## Corrections

1. Section 2. Replace "**Corollary (conditional).** If the surplus theorem of that note (dim F_5 >= 5) is correct, then s >= 2p-1 for all p >= 6." by "**Corollary.** s >= 2p-1 for all p >= 6.
   *Proof.* Removing redundant stages preserves the conditions for every theta, so assume the tableau irreducible. Separation holds through degree p-1 >= 5, so the surplus lemma
   of that note gives dim F_5 >= 5, and strict growth gives dim F_{p-1} >= p-1. QED" Change the matching line of the summary table.
2. He and Huang. The current version (v3, 6 July 2026) has a different title ("... Several Construction Details") and does not contain the stage estimate or the quoted equation. Cite
   "[arXiv:2605.16995v2](https://arxiv.org/abs/2605.16995v2)" in Sections 1d and 4.
3. Section 1c. After "So **the order-five barrier is caused by ...**" add: "With functionals 1, c, c^2 on 1, t, t^2, five stages are impossible even if the functionals on t^3 and t^4 are free (`realization/checks/free_t2.py`)."
4. Section 1, dictionary. Replace "standing for `a y_0 + sum kappa_i k_i`, where `k_i` are the stage derivatives" by "the coefficients of one word in `y_0` and in the stage derivatives `k_1,...,k_s`".
5. Section 1a, attainment. Replace "evaluate M(t)y(t) at 2p-1 points, interpolate, and truncate" by "evaluate M(t)y(t) at 2p-1 points, with y truncated to degree p-1 in the stages, interpolate, and truncate". With y of
   degree p the product has degree 2p-1 and 2p-1 points do not determine it. The author's script already does this.
6. Section 3. After "the two spaces have equal dimension for j <= 3" add "(at j = 4 they are 5 and 6 for the seven `hpproj` files)".
7. Section 8, item 5: mark as answered (above).

## Scripts (run from `realization/checks/`)

- `python3 -B connections.py PREFIX.json` (about 7 s). `PREFIX.json` is the file named in Section 10 of the document; it stores the derivative of b(theta).
- `python3 -B free_t2.py` (a few seconds).
