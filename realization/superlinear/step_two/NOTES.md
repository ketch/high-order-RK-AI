# Two consecutive steps of growth two are impossible from degree 14 on

Date: 2026-12-07. Status: **proof by hand, with a computed count for Theorem B; checked independently in `../../checks/step_two/CHECK.md` (no error found).** The checker sharpened Lemma 3 from 3 to 2; the supervisor checked this, and it is included below. Not formalized. Only the caterpillar conditions are used, over any field K of characteristic 0.
Labels: [P] proved here; [X] computed exactly; [Q] quoted; [C] conjecture or open.

**Current status (2026-12-12):** the stage-bound table below is superseded: current bounds are 78 at order 32, 106 at order 40 and 351 at order 100, and the bounds at orders 12 to 31 changed too (FINDINGS 153, 160, 161, 163, 173, 205; `../../../figures/lower_bounds.txt`). Theorem A holds from k = 9 (`../../growth10/NOTES.md`, Theorem 1; FINDINGS 160) and at k = 8 (`../../growth12/NOTES.md`, Theorem 2; FINDINGS 163). With more checked rules the counts N(g,h) of `count.py` were lowered: N(2,4) = 18 (FINDINGS 173, `../../growth13/`), N(3,3) = 27, N(3,2) = 20, N(4,2) = 34 (FINDINGS 205, `../../h1_lemmaIprime/`).

d_k = dim F_k; types I, II, III, the triple (A, D, z), the number o and the facts (F2), (F4) are those of `../../growth/PROOF.md`. So everything holds for the method and for the rows when h != 0.

**Theorem A [P].** *If 14 <= k <= p-14, then d_{k+2} >= d_k + 5.*

**Theorem B [P].** *If 29 <= k <= p-29, then d_{k+1} >= d_k + 3.*

**Stage bounds [X, from Theorem A, `../../growth/PROOF.md` and `../PROOF.md`; `count.py`].** For 12 <= p <= 31 nothing changes (5q-11 for p = 2q, 5q-8 for p = 2q+1).

| p | 32 | 33 | 34 | 35 | 36 | 37 | 38 | 39 | 40 | 50 | 60 | 80 | 100 |
|---|---|---|---|---|---|---|---|---|---|---|---|---|---|
| before | 69 | 72 | 74 | 77 | 79 | 82 | 84 | 87 | 89 | 114 | 139 | 199 | 267 |
| **now** | 70 | 74 | 76 | 79 | 82 | 86 | 88 | 91 | 94 | 127 | 164 | 238 | 326 |

For p <= 45 only N(2,2) = 13 (below) is used, which is counted by hand. The last four columns also use other values N(g,h), which are computed with `count.py`. The first improvement in `../PROOF.md` is at p = 62.

**Not settled [C]:** whether a single step of growth two is possible for some k with 5 <= k < 29, and whether Theorem A holds for smaller k.

## 1. Rows, functionals, kinds of stages

Fix k. V_j: the rows on the stages > o that are orthogonal to F_j. V_{j+1}A and V_{j+1}D are contained in V_j (F4). V_j(s): the rows in V_j supported on stages <= s. *Last stages* of V_j: the last nonzero positions of its nonzero rows. They are the stages that are not pivots of F_j, and dim V_j(s) is the number of last stages <= s.
g = d_{k+1} - d_k and h = d_{k+2} - d_{k+1}. (This h is not the residual in D(1).)

nu_j(r) = r D^j z/j!. For w in V_{k+1} and 1 <= j <= k: nu_j(wA) = nu_{j+1}(w), nu_j(wD) = (j+1)nu_{j+1}(w).   (1)
X: the rows r in V_k with nu_1(r) = ... = nu_k(r) = 0. X(s) = X cap V_k(s).
Z_s in K^k: the image of V_k(s) under (nu_1..nu_k). W_s in K^{k+1}: the image of V_{k+1}(s) under (nu_1..nu_{k+1}). By (1) there are maps S, T: W_s -> Z_s that describe multiplication by A and D.
**kappa_s = dim Z_s - dim W_s.**

Kinds of last stages of V_k:
- *free*: not a last stage of V_{k+1}. There are g of them. New (Z grows, kappa increases by 1) or old (Z does not grow).
- *not free*: then V_k(s) = V_k(s-1) + V_{k+1}(s), so if Z grows, W grows. *Regular new*: both grow. *Down*: only W grows, kappa decreases by 1. Otherwise nothing changes.
- A *b-stage* is a last stage of V_{k+1} that is not one of V_{k+2}. There are h of them. They are not free, but can be of any of the other kinds.

N = dim Z_n is the number of stages at which Z grows. **N >= min(k, p-k) [P]:** in type I the rows bC^a, a <= p-1-k, are in V_k (without stage 1), and act on f with f(0) = 0, deg f <= k as the integral of t^a f. The Gram matrix of t^a, a < M, and t^j, 1 <= j <= M, is nonsingular, M = min(k,p-k). Types II, III: the same with the columns C^a eta.

**Dual description.** T_k: polynomials f with f(0) = 0, deg f <= k. U_k(s) in T_k: the polynomials killed by Z_s (a sequence nu acts on t^j as j! nu_j); U_{k+1}(s) in T_{k+1}: those killed by W_s. Then U_k is contained in U_{k+1}, tU_k + JU_k is contained in U_{k+1} (J: integral from 0), dim U_k(s) = k - dim Z_s and
 dim U_{k+1}(s) - dim U_k(s) = kappa_s + 1.   (2)
kappa_s >= 0 if U_k(s) != 0, since tU_k is not contained in U_k.

A *block* (a,b] is an interval of stages without free and down stages. The inclusion gives an isomorphism W_b/W_a -> Z_b/Z_a =: Q (it is onto, and the dimensions agree). So S and T act on Q. S is nilpotent. T is diagonalizable: it is a quotient of V_k(b)/V_k(a), on which D is diagonal in the entries at the last stages of V_k in (a,b]. The dual of Q is U_k(a)/U_k(b) = U_{k+1}(a)/U_{k+1}(b), with the actions of J and t.
A block is *exact* if it has no b-stage either. Then V_k(b) = V_k(a) + V_{k+2}(b). For w in V_{k+2}, (1) gives nu_j(w(DA - AD - A^2)) = 0 for 1 <= j <= k. So DA - AD = A^2 on Q, and **S^2 = 0 on Q** (Lemma in `../PROOF.md`).

## 2. Lemmas on blocks

**Lemma 1 [P].** *In an exact block, dim Q <= 2 kappa + 1. If X(b) = 0, then dim Q <= 2 kappa.*

*Proof.* The kernel of S on Q is {w in W_b : Sw in Z_a}/W_a. Its dimension is at most kappa + e, where e <= 1 is the dimension of the kernel of S on W_b (sequences with only nu_1 != 0). Since S^2 = 0, dim Q <= 2(kappa+e).
If X(b) = 0 and w in V_{k+1}(b) has only nu_1(w) != 0, then wA and wD are in X(b), so they are 0, and w = 0 by (F2). So e = 0.
In general let dim Q = 2f, f = kappa + 1, Q != 0. Write U_i = U_i(a), U_i' = U_i(b), i = k, k+1, and R = U_{k+1}/U_{k+1}' for the dual. dim R/JR <= dim U_{k+1}/(JU_k + U_{k+1}') <= f by (2). As J^2 = 0 on R, equality holds, U_{k+1}' is contained in JU_k, and ker J = JR on R. Let y in U_{k+1}', y = Jx with x in U_k. Then x is in ker J = JR, so x is in JU_k + U_{k+1}' = JU_k. So U_{k+1}' is contained in J(JU_k).
Let m be the smallest order of vanishing at t = 0 in U_k (U_k != 0 because Q != 0). All of U_{k+1}' has order >= m+2. Take u in U_k of order m. Since t is diagonalizable on R, u = v + sum u_la, with v in U_k' and u_la in U_k, (t-la)u_la in U_{k+1}'. So v has order >= m+2 and all u_la have order >= m+1, a contradiction. (The last step is Step 4 of `../PROOF.md`, for one degree.) QED

**Lemma 2 [P].** *If kappa_s = 0 and U_k(s) != 0, then U_k(s) = t^d P_m for some d >= 1, m >= 0. In a block with kappa = 0 (exact or not), dim Q <= 1.*

*Proof.* U_{k+1} = U_k + tU_k has one dimension more than U_k. So the degrees in U_k form an interval [e, e+m], and U_k consists of the elements of U_{k+1} of degree <= e+m. Let u in U_k have degree e. Then tu, ..., t^m u are in U_k, so U_k = uP_m and U_{k+1} = uP_{m+1}. For p in P_m write J(up) = uq, deg q <= m+1. If u vanishes at rho to order mu >= 1, then J(up) = uq vanishes there and its derivative up vanishes to order >= mu, so uq vanishes to order >= mu+1 and q(rho) = 0.
With r distinct roots of u in an algebraic closure this gives m+1 <= m+2-r. So r = 1, and the root is 0 because t divides u.
In a block let U_k(a) = t^dP_m != 0.
If U_k(b) = t^d'P_m' != 0, then U_k(a) cap U_{k+1}(b) = U_k(b) forces d'+m' = d+m, so Q* = t^dP_m/t^d'P_m'. Multiplication by t is nilpotent with one Jordan block, and diagonalizable, so d' <= d+1.
If U_k(b) = 0, then U_{k+1}(b) is spanned by t^d G, deg G = m+1. With M = m+1, on the basis t^d,...,t^{d+m} of Q*, J is t^{d+i} -> t^{d+i+1}/(d+i+1), reduced modulo t^dG. Its characteristic polynomial is x^M + sum c_i G_i x^i with c_i != 0 and G_i the lower coefficients of G (G monic). J is nilpotent, so G = t^M, and M = 1 since t is diagonalizable. QED

## 3. Lemmas for the first stages, where X(s) = 0

(a) *Before the first free stage V_k(s) = 0.* There V_k(s) = V_{k+1}(s), and (F2) applies to a row with the smallest last stage.
(b) *The first last stage of V_{k+1} is a b-stage.* A row w in V_{k+2} ending there has wA = 0 and w(D-c) = 0, since these are in V_{k+1} and end earlier. (This does not need X = 0.)
(c) *If X(s-1) = 0 and X(s) != 0, then s is an old free stage or a down stage.* If s is not free and W does not grow, there is w != 0 in V_{k+1}(s) with nu_1..nu_{k+1} = 0. Then wA and w(D-c) are in X(s-1) = 0, so w = 0.
(d) Let X(s) = 0. *A is injective on V_{k+1}(s)*: if wA = 0, then nu_j(w) = 0 for 2 <= j <= k+1, so wD is in X(s) = 0. *For w in V_{k+2}(s), wDA = wAD + wA^2.*   (3)

**Lemma 3 [P].** *If X(s) = 0 and there is only one b-stage <= s, then dim V_{k+1}(s) <= 2.*

*Proof.* Let s_1, s_2, ... be rows of V_{k+1}(s) with successive last stages; s_1 ends at the b-stage, and s_2, s_3 are in V_{k+2}. s_iA is in V_{k+1} and ends earlier (i = 2, 3). By (d), after subtracting multiples of rows of V_{k+2} and scaling, s_2A = s_1, s_3A = s_2. Let rho = s_1A != 0. It ends before s_1, so it is independent of the s_i. s_2D = xi s_2 + theta s_1, s_3D = c s_3 + y s_2 + x s_1 (both in V_{k+1}).
(3) for s_2: s_1D = s_2DA - s_2A^2 = xi s_1 + (theta-1) rho. So the node at the last stage of s_1 is xi, the entry of s_2(D-xi) = theta s_1 at this stage is 0, and theta = 0.
(3) for s_3: c s_2 + y s_1 + x rho = xi s_2 + (theta+1) s_1. So c = xi, y = theta+1, x = 0. The nodes at the last stages of s_2, s_3 are equal, so the entry of s_3(D-xi) = y s_2 at the last stage of s_2 is 0, and y = 0, that is, theta = -1. Contradiction. QED

**Lemma 4 [P].** *Let k >= 5, X(s) = 0 and only one free stage <= s. If the first four rows r_1, s_1, s_2, s_3 of V_k(s) exist (by last stage), then s_1, s_2, s_3 all end at b-stages. So with h <= 2, dim V_k(s) <= 3.*

*Proof.* r_1 is free and s_1 ends at a b-stage by (b). After scaling s_1A = r_1; s_1D = xi s_1 + theta r_1.
*Case (a): s_2 is in V_{k+2}* (no condition on s_3). s_2A is in V_{k+1}, so s_2A = s_1 after scaling, and s_2D = c s_2 + y s_1. (3) gives c = xi, y = theta+1, and y = 0 as above (equal nodes). So s_2D = xi s_2, s_1D = xi s_1 - r_1, and nu_j(s_2) is a multiple of xi^j/j!, 1 <= j <= k+1 (if xi = 0 then nu_j(s_2) = 0 for j >= 2 and nu(s_1) = 0, contradicting X(s) = 0). This is (5) of `../../growth/PROOF.md`, and Step 5 there excludes s_3 for k >= 5.
*Case (b): s_2 ends at a b-stage, s_3 = w is in V_{k+2}.* wA is in V_{k+1} and ends before w, so wA = la s_2 + la' s_1. Here la != 0: s_1A is a multiple of r_1, and s_2A = al s_1 + al' r_1 with al != 0 (A is injective), so s_1 = (a combination of s_1 and s_2)A, and la = 0 would make w a combination of s_1 and s_2. Replace s_2 by tau = wA. Then tau A = s_1 + mu r_1 after scaling, tau D = c tau + y s_1 + x r_1, wD = d w + e tau + f s_1. (3) for w gives d = c, e = y+1, f = x + mu - e mu. w and tau have equal nodes, so e = 0, **y = -1** and f = x + mu. Also **c != xi**: otherwise the entry of tau(D-xi) at the last stage of s_1 is 0, and y = 0.
Put b_j = nu_j(s_1), 1 <= j <= k+1. Then nu_j(r_1) = b_{j+1} and (j+1-theta)b_{j+1} = xi b_j, 1 <= j <= k.   (4)
t_j = nu_j(tau): t_{j+1} = b_j + mu b_{j+1}, and (j+1)t_{j+1} - c t_j = -b_j + x b_{j+1}, 1 <= j <= k. So for 2 <= j <= k
 (j+2)b_j + ((j+1)mu - x)b_{j+1} = c b_{j-1} + c mu b_j.   (5)
X(s) = 0 says that the sequences of r_1, s_1, tau, w in degrees <= k are independent.
- *xi != 0.* By (4), b_{j+1} = 0 implies b_j = 0. Let j_0 <= k be the first index with b_j != 0.
  If j_0 <= k-1: for j = k-2, k-1, k insert b_{j-1} = (j-theta)b_j/xi, b_j = (j+1-theta)b_{j+1}/xi in (5) and divide by b_{j+1}. A polynomial in j of degree <= 2 with leading coefficient (1-c/xi)/xi vanishes at three points, so c = xi, a contradiction.
  If j_0 = k: by (5) for j = k-1, x = k mu. tau has t_j = 0 for 2 <= j <= k-1 and t_k = mu b_k, and 2t_2 - c t_1 = -b_1 + x b_2 gives c t_1 = 0. If t_1 = 0, tau and s_1 are dependent in degrees <= k. If c = 0: wD = f s_1 gives 2nu_2(w) = f b_1 = 0, and nu_2(w) = t_1, so again t_1 = 0. Contradiction.
- *xi = 0.* Then c != 0. By (4) at most one b_l with l >= 2 is not 0, and one is, since r_1 is not in X. (5) for j = l+1 gives c b_l = 0 if l <= k-1. If l = k: (5) for j = 2 gives b_1 = 0, then t_1 = 0 and t is a multiple of b in degrees <= k, a contradiction. If l = k+1: b_1 != 0 since s_1 is not in X, but (5) for j = 2 gives c b_1 = 0. QED

(`check_lemma4.py` confirms case (b) for k = 5, 6 by Groebner bases over Q [X]. A first version of this case had a sign error, which that computation found.)

## 4. The count

**Proposition 5 [P].** *Let k >= 5, g = h = 2. Then N <= 13.*

*Proof.* While kappa = 0, a block has at most 1 new stage (Lemma 2); exact blocks have at most 2kappa+1, and 2kappa while X = 0 (Lemma 1). Blocks are separated by 2 free stages and down stages, and exact blocks also by 2 b-stages.

*Both free stages new, no down stage between them.* Let X(s) = 0 up to a stage s_X - 1, where s_X is the first down stage.
- First part, s < s_X. If both b-stages are after the second free stage: before the second b-stage there are 2 free rows and at most 2 rows of V_{k+1} (Lemma 3); then the b-stage, and an exact block with kappa = 2, at most 4. Together at most 9. If the first b-stage is before the second free stage and the second after it, the same count holds. If both are before the second free stage: at most 3 (Lemma 4), 1, 4; together 8. With one b-stage only: at most 4. With none: 2. (A b-stage at which neither Z nor W grows only separates blocks, so a new one is at least as good.)
- Second part, kappa = 1, until the next down stage: 3 if both b-stages have been used, at most 3+1+3 if one is left. With no b-stage in the first part, s_X itself is a b-stage by (b), so also at most 7.
- Third part, kappa = 0: at most 1.
Total: at most max(9+3, 4+7, 2+7) + 1 = 13.

*Other cases.* (i) New, then old: if the first part (kappa = 1, X = 0) has 3 stages, it contains a b-stage, and then 3+1+3 and 1 follow: 11. If it has 1 stage, the first later row of V_{k+1} is a b-stage: 1+(1+3+1+3)+1 = 10. With 2 stages: 10. New, down, old: at most 3+1+1 = 5. (ii) New, down, new: 3, 1, 1, then 3+1+3, 1: 13. (iii) The first free stage old: kappa = 0, at most 1; second new: 1; then at most 1+3+1+3, or 3+1+3 if a b-stage was used; then 1: at most 10. Second also old: at most 2. QED

`count.py` runs through all orders of events with these rules and finds 13 for (2,2) as well [X]. It also gives N(g,h) for other g, h: N(2,3) = 18, N(2,4) = 23, N(2,5) = 28, N(3,2) = 25.

*Proof of Theorem A.* By `../../growth/PROOF.md`, g, h >= 2 (k+1 <= p-5). If d_{k+2} <= d_k + 4, then g = h = 2 and 14 <= min(k,p-k) <= N <= 13. QED
*Proof of Theorem B.* Let g = 2. F_{k+2} = F_{k+1} + AF_{k+1} + DF_{k+1} + one column, and AF_k + DF_k is contained in F_{k+1}, so h <= 2g+1 = 5. With h <= 5, N <= 28 (`count.py`), but min(k,p-k) >= 29. QED

## 5. What is possible

**Seven functionals with two free rows [X]** (`example7.py`, over Q, k = 16). Let E_i be the i-fold integral of f from 0 to xi = 1 (E_0 the value f(1)), x_l the coefficient of t^l in f, up to a factor. Rows in this order, with their nodes: E_4 (free); E_3 (1); x_1+E_2 (free); -x_1/c + E_2/(1-c) (c arbitrary); x_2 (0); E_1 + const x_1 (1); E_0 (1).
A is strictly lowering and injective on the span of the five rows that are not free, D is diagonalizable, and (1) holds for all j <= 16. So **a chain of five integrals at one node is possible**, although growth one allows only three: the free row and the row with arbitrary node c split a Jordan block.
This is a system of functionals at a single degree k. It is *not* an opening of a method, and I did not realize it by stages. It shows that an argument that uses one degree and only these relations cannot exclude growth two for min(k,p-k) <= 7.

**Actual systems [X].** The stored 14-stage tableaux of order 10 have d_k = 3,5,7,9,11 for k = 4..8: four steps of growth two, at min(k,p-k) <= 5. I did not find, or systematically search for, longer runs, and I know no structure that continues for ever; Theorem A excludes one inside 14 <= k <= p-14.

**[C]** A partial analysis of one step (g = 2) suggests that 7 is the maximum, which would give d_{k+1} >= d_k + 3 for 8 <= k <= p-8. It is not a proof: the case in which all functionals are windows of one sequence has additional solutions (for example x^beta e^{al x}(1-la x)^gamma as generating functions) that I did not treat completely.

## 6. Tests and limits of the tests

- `python3 test_onestep.py` (3 s): from the definitions, modulo primes: Euler extrapolation (p = 8, 10, 11, columns and rows), the seven stored 14-stage tableaux (columns and rows), 4000 random systems. Lemmas 1-4, (b) and N <= N(g,h) hold. **Weak test:** exact blocks in these data have at most one new stage, so the bounds 3 and 4 are never approached.
- `python3 test_interval.py` (2 s): the two-step block argument in general. I found this independently of `../general/NOTES.md`; the version there and in `../PROOF.md` is better, and nothing from it is claimed here.
- `python3 check_lemma4.py` (20 s), `python3 example7.py`, `python3 count.py` (1 s each).
- An earlier form of Lemma 2 (d+m = k always) was wrong; the test found a counterexample. The bound was not affected.

## 7. Next

- The value 13 is reached in the count by two orders of events (both free stages first; new, down, new), so more than one estimate would have to be improved. Lowering N(2,2) by one lowers the first improved order by two.
- A complete treatment of one step, see [C] in Section 5.
