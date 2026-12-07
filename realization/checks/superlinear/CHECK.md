# Check of `superlinear/general/NOTES.md`

Date: 2026-12-07. Labels: [P] proved here by hand; [X] computed exactly (modulo primes or over Q); [Q] quoted. Notation is that of the notes; in
addition U_i = A_s(i) and V_i = A_s'(i) for a block I = (s,s'].

## Verdict

**Theorems 1 and 2, Lemmas 1 and 4 and Corollary 3 are correct. I found no error and no gap that needs repair.** I rederived every step by hand. The table is reproduced
exactly by separate code. No test contradicts any step, including systems built so that one block contains two or three elements of D_j.

Consequence [P]: order p needs at least (2/3)(q-3)^{3/2} - 3q/2 stages, q = floor(p/2) >= 3, over every field of characteristic 0, already for y' = M(t)y.
The proof uses only the caterpillar conditions, lem:min and lem:sep. It does not use the opening lemmas, d_5 >= 5 or growth >= 2; those enter only the numbers in the table.

Theorem 1 can be improved slightly: **j+1 <= delta^2 + 3 delta + 1** (proof below; by the checker, so it needs a second reader).

This is a check by hand, not a formalization. Because the statement is strong and the proof short, a Lean proof of Theorem 1 is worthwhile.

## Step by step

| Step | Verdict | What was checked |
|---|---|---|
| phi and (1) | correct | phi is defined on E_k by well-definedness; (1) holds for x in E_{k-1}. phi(E_i) = P_i, so e_i = i+1+d_i. |
| Range for columns, 2k <= p | correct | lem:sep: if the zero column has polynomial P, then P(0) eta_1 = 0, so P = tQ, and the rows bC^a, a <= k-1, need k+(k-1) <= p-1. This uses eta_1 != 0 and c_1 = 0, hence the minimal generalized tableau. A method with s stages has s >= n, so this loses nothing. |
| Range for rows, 2k <= p-1 | correct | Pairing with C^a eta, a <= k. No condition at the first stage, and h = 0 is not used. After transposing, reversing and C -> I-C, A is strictly lower triangular, C is diagonal, and J* becomes J in 1-t. If h != 0, then d_1 = 1; nothing in the proofs needs d_1 = 0. |
| Pivots, (2), abs(D_i) = i+1 | correct | piv(F_i) is contained in piv(E_i); the kernel of E_i cap M_s -> P_i is F_i cap M_s. |
| Lemma 1 | correct | ad C is diagonalizable on End(T), and (ad C)^2 A^{N-1} = 0 while (ad C) A^{N-1} != 0. Needs characteristic 0 (or larger than N). |
| Thm 1: R_i, G_i constant and invariant | correct | Nested spaces with equal numbers of pivots in I. Invariance uses degree j -> j+1 and R_j = R_{j+1}. The stages <= s do not contribute, since x vanishes there. |
| Thm 1: C on T | correct | C_I is diagonal, and R and G are invariant, so C is diagonalizable on R/G with eigenvalues in K. |
| Thm 1: CA-AC-A^2 = 0 on T | correct | Applied to x in E_j cap M_s, whose restrictions are all of R; the result has degree j+2, where phi is still defined. |
| Thm 1: A^2x - y, J^2 A_s(j) in A_s'(j+2) | correct | y is in F_{j+2} cap M_s because G = G_{j+2}. So A^2x - y is in E_{j+2} and vanishes on 1..s'; its polynomial is J^2 phi(x). |
| Thm 1: sum | correct | D_j is disjoint from N_E, and D_j cap N_F = N_F \ N_E has a elements. f >= 0 always. Empty blocks, the first block (f(0) = 2) and the last one (f = 0 after the last new pivot if all are passed) fit the formula; they can only be overcounted. Maximum 3a+3+a delta+2 delta, increasing in a. |
| Lemma 4 | correct | q-1 <= rho by the triangular submatrix; A^2 is strictly block lower triangular, so A^{2q} = 0; r is the number of Jordan blocks. |
| Thm 2: basis | correct | Pivots for different eigenvalues lie at stages with different nodes, and those of G can be taken from G. |
| Thm 2: corank | correct | T = A_s(j+1)/A_s'(j+1), and AT is the image of J A_s(j). |
| Thm 2: Y, rank | correct | For x in Y, Ax and Cx are in E_j, so all three terms are in E_{j+1} and (1) applies to each. codim Y <= 2(g+1), and the y_I add up to at most that. |
| Thm 2: sum | correct | Sum of f <= (a+1)(g+1), f <= a+1. |
| Cor. 3(a) | correct | floor(k/2) terms; sum of sqrt(j) >= half the integral from 0 to k-2 = (k-2)^{3/2}/3. |
| Cor. 3(b) | correct | Fh_{q-1} is orthogonal to E_q for p = 2q (q-1+q = p-1), Fh_q for p = 2q+1 (2q = p-1). Even p: the constants leave 5/4 + 1 to spare; q >= 3 is needed so that (a) applies to q-1. |
| Cor. 3(c) | correct | CONNECTIONS.md, Section 2, reread: order p at every theta gives uniqueness to degree p-1 without minimality, and s >= dim E_{p-1}. "Continuous" must mean order p at every theta in [0,1]. |
| Q1, Q2, Q4 | correct | Growth 1, 2, 3 is excluded from k = 25, 56, 99 [X]. |
| Table | correct | Same numbers [X]; first improvement at p = 82 (even) and, not stated in the notes, p = 83 (odd). The inputs d_5 >= 5 and growth >= 2 are quoted; I did not check their proofs again. |
| Sections 5-7 | correct, with the remarks below | Controls, Lemma 4 example [X]; the submodules of K[t] [P]. |

## Tests [X]

Run in this directory, one core, each under 15 s (set `OMP_NUM_THREADS=1`). `lib.py` was written before reading the author's scripts. For every block it asserts not only the final
inequalities but the intermediate statements: R and G constant and invariant, CA-AC-A^2 = 0 and A^2 = 0 on T, J^2 A_s(j) in A_s'(j+2), corank, y_I, both sums.

    python3 table.py            # table, closed formulas, comparison with upper bounds
    python3 test_methods.py     # methods, random systems, controls
    python3 test_big_block.py   # blocks with several elements of D_j
    python3 test_misc.py        # Lemma 4, relaxed model

1. *Methods, columns and rows, to degree at most 8:* extrapolated Euler with six step sequences, each in six kinds of stage order (by run, by step, by time, random); Picard iteration with a fixed
   and with a growing number of nodes; the four 14-stage tableaux of order 10 over prime fields; Stepanov's 15-stage method modulo a prime that splits its field. The Euler and Picard rows have h != 0. No violation. In all of them the two-step
   blocks contain at most one element of D_j, so these tests say little about the claim.
2. *1500 random systems* (4749 instances): no violation; no two-step block contains an element of D_j.
3. *Constructed blocks.* Choose word combinations x_1..x_m of length j with given polynomials; require them to vanish at many stages (linear equations for each row of A), prescribe their values on a few stages (the block), and add
   random stages until all words of length <= j+2 are independent.

   | case | j | stages | block | abs(D_j cap I) | f(s), two steps |
   |---|---|---|---|---|---|
   | overlap | 5 | 263 | polynomials t^2, t^5; node 0 | 2 | 4 |
   | distinct | 6 | 519 | g, tg; two different nodes | 2 | 7 |
   | square | 6 | 519 | g, Jg; A != 0 on T | 2 | 7 |
   | monomials | 6 | 520 | 1, t^3, t^6; node 0 | 3 | 6 |

   Here the hypotheses of Lemma 1 are tested nontrivially. These systems have very large delta, so the final inequality is far from sharp.
4. *Controls.* K[t]/t^10 with nilpotent C: polynomials are well defined, the relation holds on T, and one block has abs(D) = j+1 with f = 2. Only A^2 = 0 on T fails. The checker reports the violation if C is declared diagonal.
   Euler with constant step: (2AC-C^2)z = -hCz, so polynomials are well defined only to degree 1.

**Not tested:** the asymptotic statement itself. Exact examples reach j = 6, where Theorem 1 gives only delta >= 1.

## Known upper bounds

- The smallest general count I know of is (p^2-2p+8)/4 for even p >= 4 (He and Huang, arXiv:2605.16995v2, abstract, (18) and Section 5.1 [Q, opened]). They write that at least quadratic growth is "well believed".
  The bound from the recursions is below this for all even p from 10 to 5000 [X], and p^{3/2}/(3 sqrt 2) is of lower order. The bounds for particular orders in `stage_bounds.md` (p <= 14) are not affected, since nothing changes below p = 82.
- I know of no Runge-Kutta construction, for y' = M(t)y or nonlinear problems, with fewer than order p^2 stages. I did not make a new literature search.
- *The O(p log p) scheme.* It would contradict the bound if it were covered: from p = 1942 on the new bound exceeds its count S(p+1) (81015 against 56822 at p = 5000) [X]. It is not covered. Each product there uses its own functional on 1, t, t^2, ...,
  so multiplication by t^k is a diagonal matrix C_k, and C_2 != C_1^2. The exactness conditions contain one C_k between two factors A. So phi(C_1 x) = t phi(x) is available for x = z or x = Ay, but not for x = C_1 y, and words with CC have no prescribed
  value. In the implementation of orders 6, 8 and 16 (14, 21, 54 products) the conditions of the scheme hold (all of them for orders 6 and 8, a sample for 16), b C_1^2 z != 1/3, and for (A, C_1, z) polynomials are well defined only to degree 2 [X]. For the
  five-product scheme of order 5, exactly four words of length <= 4 in A, C_1 fail, ACCA, ACCC, CCCA and CCCC [X].
  The notes say "the relation is used for a single diagonal C". More precisely, the hypothesis that fails is (1), that polynomials are well defined for *all* words in A and one C. I suggest saying so.
  Also, "which is less than p^{3/2}" should be read asymptotically.

## Improvements and simplifications

**1. A strict claim [P].** *If A_s(j) != 0, then abs(D_j cap I) <= f(s) - 1. Hence j+1 <= delta^2 + 3 delta + 1, or d_{j+2} - d_j >= (sqrt(4j+9) - 3)/2.*

*Proof.* We know J^2 U_j is contained in V_{j+2}. Suppose they are equal. Let m be the smallest order of vanishing at t = 0 in U_j; all elements of V_{j+2} then have order >= m+2. Take u in U_j of order m. Decomposing its class in T = U_j/V_j into eigenvectors of C, write
u = v + sum u_la with v in V_j and u_la in U_j, (t-la)u_la in V_{j+1}. Since V_j and V_{j+1} are contained in V_{j+2}, v has order >= m+2, and u_la has order >= m+2 if la != 0 and >= m+1 if la = 0. So u has order >= m+1, a contradiction.
Therefore dim V_{j+2} >= dim U_j + 1, which is the claim. If A_s(j) = 0, then D_j has no element after s. The sum of max(f-1,0) over the blocks is at most (a+1)^2 + c(a+1), and
a + (a+1)(delta+1) <= delta^2 + 3 delta + 1. QED

The strict claim is asserted in all tests above. It gives d_k >= (k-2)^{3/2}/3 - 3k/4 and at least (2/3)(q-3)^{3/2} - q/2 stages. With the recursions [X]:

| p | 80 | 100 | 200 | 500 | 1000 | 2000 | 5000 |
|---|---|---|---|---|---|---|---|
| notes | 189 | 249 | 639 | 2473 | 7056 | 20209 | 81015 |
| strict claim | 199 | 267 | 701 | 2673 | 7494 | 21127 | 83397 |

The first improvement over 5q-11 and 5q-8 moves from 82 and 83 to p = 62 and 63. The leading constant does not change. The remark in Section 7 that f(s) = 1 allows one element can be sharpened: f(s) = 1 allows none, and f(s) = 2 at most one.

**2. Theorem 2 without Lemma 4 and without the basis [P].** Cut also at the pivots of E_j that are not pivots of Y. On an interval without any cut, Y cap M_s restricts onto R, so the relation holds on all of T. Then A^2 = 0 by Lemma 1, and the corank bound gives dim T <= 2f(s).
With y = codim Y this gives j+1 <= g + 2(g+1)^2 + (2g+3)y, slightly worse than the notes because the extra cuts may be in D_j.

**3. Better codimension of Y [P].** E_{j-1} is contained in Y, so also codim Y <= d_j - d_{j-1} + 1. If the previous growth is at most g, Theorem 2 becomes j+1 <= 4(g+1)^2 + g.

**4. Growth like p^2?** If each block had at most B elements of D_j, then j+1 <= delta + B(2 delta + 3), and d_k would grow at least quadratically [P]. The examples in the notes suggest B = 2. The case "monomials" has 3, so B = 2 is false [X].
The same construction with 1, t^3, ..., t^{3(m-1)} and j = 3(m-1) should give m elements for every m; I verified only m = 3 and have no general proof. If so, no bound per block holds.
What would still suffice is a bound for the sum, sum abs(D_j cap I) <= const * delta. In these examples delta is very large, so they do not contradict that. One more fact for this [P]: dim T <= min(f_1,f_2) + rank(A on T), where f_1, f_2 are the increments of
dim A_s in the two steps. So abs(D_j cap I) <= f/2 on blocks where A = 0 on T.

## Smaller remarks on the text

- Section 6, last item: the counterexample (C = 0, A a chain) has no well-defined polynomials. It shows that linear growth alone does not bound the number of pivots with one node, not that this fails for the systems considered.
- Section 7: "has dim <= k(k-1)/2" is a requirement that He and Huang impose, their (18), on spaces that include componentwise products.
- Corollary 3 could say explicitly that it applies to the minimal generalized tableau, and that a method of order p has at least that many stages.

## Not checked

The proofs of d_5 >= 5 and of growth >= 2 (table only); He and Huang's construction (only the statements were read); the literature on continuous methods quoted in CONNECTIONS.md; systems with j > 6 in which a block contains many elements of D_j.
No paper that I could not access is needed for this check.
