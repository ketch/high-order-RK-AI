# The exponent 3/2 is optimal for the caterpillar conditions

Date: 2026-12-07. Status: proof by hand and exact computations; **checked by the supervisor and independently in `../../checks/quadratic/CHECK.md` (no error found).** That file also has a shorter version of the proof. Not peer reviewed, not formalized.

**Current status (2026-12-12):** for nonlinear problems the growth is also p^{3/2} (FINDINGS 54, 55), so the remark on a quadratic lower bound for nonlinear problems below is moot. The upper constant 1.886 (Corollary 2 and Section 7) was lowered to 2/3 (FINDINGS 53, `../construct/NOTES.md`).

Labels: [P] proved here; [X] computed exactly; [Q] quoted; [C] conjecture or open.

**The answer to the question is no: dim E_k need not grow like k^2.** The lower bound k^{3/2} of `../../superlinear/PROOF.md` has the right exponent.

**Theorem 1 [P].** *Let K be a field of characteristic 0, M >= 1 and k = M(M+1)/2. There is a strictly lower triangular matrix A over K with*
 **n = 1 + M(M+1)(4M-1)/6** *stages, with c = A1 and all nodes c_i distinct, that is admissible at k. So m(k) <= n and S(k+1) <= n.*

Here m(k) and S(p) are as in `../LEADS.md`, item 3: A is admissible at k if sum a_w w(A,C)1 = 0, |w| <= k, implies sum a_w w(J,t)1 = 0, with C = diag(c) and J the integral from 0; m(k) is the least dim E_k for such A; S(p) is the least number of stages that satisfy the caterpillar conditions (the order conditions for y' = M(t)y) of order p.

**Corollary 2 [P, with the quoted lower bound].** n = (4 sqrt2/3) k^{3/2} + O(k), and 4 sqrt2/3 = 1.886. So
 0.333 k^{3/2} - O(k) <= m(k) <= 1.886 k^{3/2} + O(k),  0.236 p^{3/2} - O(p) <= S(p) <= 1.886 p^{3/2} + O(p).

| p (even) | 12 | 20 | 40 | 50 | 52 and up | 100 | 200 | 1000 |
|---|---|---|---|---|---|---|---|---|
| stages, this construction (`count.py`) | 60 | 139 | 433 | 611 | | 1773 | 5133 | 58674 |
| (p^2-2p+8)/4 [Q, He and Huang, not checked here] | 32 | 92 | 382 | 602 | larger than ours | 2452 | 9902 | 249502 |
| Euler extrapolation, p(p-1)/2+1 | 67 | 191 | 781 | 1226 | larger | 4951 | 19901 | 499501 |

[X: the formula was evaluated for p < 5000. Systems were built and tested up to k = 55.]

**What this does not say.** Only the caterpillar conditions are treated. Nothing is claimed about the order conditions with branching trees, that is, about nonlinear problems. A proof of quadratic growth for nonlinear problems must use branching trees. The methods with 23 and 51 stages tested in the check have nonlinear order 4. With random parameters the coefficients are large (weights up to 4e11 for order 11).

## 1. Rows with an order

P_j: polynomials in t of degree <= j. All words act on polynomials by A -> J, C -> t, and tJ - Jt = J^2.
I use systems (A, C, z) with A strictly lower triangular, C = diag(c), Az = Cz and all z_s != 0. At the end A is replaced by DAD^{-1}, D = diag(1/z_s); this gives z = 1 and A1 = c, and changes neither C nor admissibility.

A row r has *order j* and *functional nu* in P_j^* if r w(A,C)z = nu(w(J,t)1) for all words with |w| <= j. Then r has also every smaller order, with the restricted functional.
**Fact.** A is admissible at e if for every functional on P_e there is a row of order e with this functional: if sum a_w w(A,C)z = 0, then all functionals vanish on sum a_w w(J,t)1. (The converse also holds.)

**Lemma 1 (adding a stage) [P].** *Let nu in P_j^*, j >= 1, and let x be in K, different from all nodes of the present system O. Suppose O has rows g and m' of order j-1 with the functionals f -> nu(Jf) and f -> -nu((t-x)f) on P_{j-1}. Let m = m'(C_O - x)^{-1}. Add a stage s with*
 c_s = x, row s of A equal to g + mA_O, z_s = nu(1) + mz.
*Then Az = Cz still holds, and the row r = delta_s - m (delta_s: unit row at stage s) has order j and functional nu.*

*Proof.* rA = g. rC = x delta_s - mC_O = x r - m(C_O - x) = x r - m'. rz = z_s - mz = nu(1). Induction on |w| <= j: r Aw z = g w z = nu(Jw1), and r Cw z = x nu(w1) + nu((t-x)w1) = nu(t w1), where w1 is the polynomial of w.
(Az)_s = gz + mA_Oz = nu(t) + mC_Oz, because A_Oz = C_Oz and J1 = t. Also mC_Oz = x mz + m'z = x mz - nu(t) + x nu(1). So (Az)_s = x z_s. QED

*Where diagonal C enters:* a new stage is an eigenvector of C modulo the old rows. If x is an old node, m' must in addition vanish at the stages with node x.

*In terms of the spaces U_s(j)* of LEADS.md, item 5 [P]: the functionals of the rows of order j-1 supported on the stages of O are exactly the functionals on P_{j-1} that vanish on U(j-1), the polynomials of the columns in E_{j-1} that vanish on O. So with a new node any functional nu on U(j) that vanishes on JU(j-1) + (t-x)U(j-1) is realized by a stage. **With distinct nodes there is no further obstruction besides the polynomial spaces**, and minimizing stages becomes a problem about such spaces only, for systems (A, C, z). (Whether z_s != 0 can always be arranged as well was not examined; the theorem does not use this remark.)

## 2. One functional and its successors

Let O be admissible at e in the form of the Fact, with rows B_0..B_e of order e, B_d giving the coefficient of t^d. Let its nodes be distinct. Let h >= 1 and let nu be in P_{e+h}^*.

**Lemma 2 [P].** *One can add h(h+1)/2 stages, with new distinct nodes, such that for a = 1..h there are rows of order e+a with the functionals*
 f -> nu(J^l q(t) f), l + deg q <= h - a.

*Proof.* Layers l = h-1, h-2, ..., 0 are added in this order. Layer l has n_l = h - l stages i = 1..n_l with nodes x_1, x_2, ... (depending on l). Put p_i = product of (t - x_u) over i < u <= n_l, so deg p_i = n_l - i. Stage i is added by Lemma 1 with node x_i, order e+i and functional nu_i(f) = nu(J^l p_i f). The degrees fit: for f in P_{e+i}, J^l p_i f has degree <= l + n_l + e = e+h. Let r_i be the row obtained.
The rows needed for Lemma 1, of order e+i-1:
- *-nu_i((t-x_i)f) = -nu(J^l p_{i-1} f).* For i >= 2 take -r_{i-1}, which has order e+i-1. For i = 1 any functional on P_e is available.
- *nu_i(Jf) = nu(J^l p_i J f).* For i = 1 it is again available on P_e. Let i >= 2. From tJ^m = J^m t + mJ^{m+1} we get p_i(t)J = sum over u >= 0 of J^{1+u} q_u(t), deg q_u <= n_l - i - u. In layer l' = l+1+u the rows r_{i'} with i' >= i-1 have order >= e+i-1, and their polynomials p_{i'} span all polynomials of degree <= n_l' - (i-1) = n_l - i - u.
  So nu J^{l'} q_u is available with order e+i-1. (If q_u != 0, then u <= n_l - i, so l' <= l+1+n_l-i = h+1-i <= h-1, and the layer exists.)
After the last layer, the rows r_{i'} with i' >= a in layer l give nu J^l q for deg q <= h - l - a. QED

So the stages of layer l belong to K[t]/(product of (t-x_u)), and A leads from layer l to the deeper layers.

**Lemma 2a [P].** *For suitable nodes and all nu outside finitely many proper linear subspaces of P_{e+h}^*, all new z_s are nonzero.*

*Proof.* Let nu_top be the value of nu at t^{e+h}. In layer l, r_1 = delta_1 + rho(C-x_1)^{-1} with rho = sum over d <= e of nu(J^l p_0 t^d)B_d, and r_i = delta_i + r_{i-1}(C-x_i)^{-1}, and r_i z = nu(J^l p_i). The numbers nu(J^l p_i), i >= 1, do not contain nu_top. rho contains it only as kappa nu_top B_e, with a rational number kappa != 0.
Solving for z_i, the coefficient of nu_top in z_i is -kappa F(x_i) / product over u < i of (x_i - x_u), where F(x) = B_e(C_O - x)^{-1}z = sum of (B_e)_v z_v/(c_v - x) (partial fractions, induction on i). B_e != 0, the nodes c_v are distinct and z_v != 0, so F is not the zero function. Choose new nodes with F != 0. Then each z_s is a nonzero linear form in nu. QED

## 3. The functionals span

**Lemma 3 [P].** *Let h >= a >= 1 and D = e + a <= (h-a+1)(h-a+2)/2. For nu outside a proper algebraic subset, the functionals nu J^l q, l + deg q <= h - a, and f -> f(0) span P_{e+a}^*.*

*Proof.* Let nu(t^d) = nu_d. For l + b = s the functional nu J^l t^b has at t^d the value nu_{d+s}/((d+b+1)...(d+s)) = nu_{d+s} (d+1)...(d+b)/((d+1)...(d+s)). For fixed s and b = 0..s these span the functions nu_{d+s} g(d)/((d+1)...(d+s)), g a polynomial in d of degree <= s.
f(0) takes care of t^0. It remains to find a nonzero D x D determinant for d = 1..D. Choose numbers mu_s <= s+1, 0 <= s <= h-a, with sum D, and for each s the polynomials g = d^b, b < mu_s. By Laplace expansion the determinant is a sum over the maps sigma: {1..D} -> {0..h-a} that take the value s exactly mu_s times. The term of sigma is
 (sign) * product over d of nu_{d+sigma(d)}/((d+1)...(d+sigma(d))) * product over s of the Vandermonde determinant of sigma^{-1}(s).
Put nu_x = eps^{x^2}. The term is a nonzero rational number times eps to the power sum (d+sigma(d))^2 = const + 2 sum d sigma(d), where const does not depend on sigma. By the rearrangement inequality this exponent is smallest for exactly one sigma, the weakly decreasing one. So the determinant is a nonzero polynomial in eps, hence a nonzero polynomial in nu. QED

## 4. Proof of Theorem 1

Start with one stage, A = 0, c = 0, z = 1. Its row delta_1 has every order, with the functional f(0). So it is admissible at e = 0, and f(0) is always available.
*Step m, m = 1..M:* e = m(m-1)/2, a = m, h = 2m-1. Then (h-a+1)(h-a+2)/2 = m(m+1)/2 = e+a, so Lemma 3 applies. K is infinite, so nu can be chosen as in Lemmas 2a and 3. After adding h(h+1)/2 = m(2m-1) stages, all functionals on P_{e+a} belong to rows of order e+a. So the system is admissible at e+a = m(m+1)/2, in the form of the Fact.
The sum of m(2m-1) over m <= M is M(M+1)(4M-1)/6. Normalize z to 1.
*Weights:* let b be the row of order k with the functional "integral over [0,1]". Then b w(A,C)1 is the integral of w(J,t)1 for |w| <= k. This is order k+1. QED

*Corollary 2.* With M = sqrt(2k) + O(1), n = (2/3)M^3 + O(M^2) = (2/3)(2k)^{3/2} + O(k). For other orders use the next larger k of this form; this changes the bound by O(p). The lower bounds are Corollary 2 of `../../superlinear/PROOF.md` and its version for admissible systems.

*General steps* (`count.py`): from e to e+a at cost h(h+1)/2 whenever Lemma 3 applies, or from e to e+1 at cost e+1 (h = 1, with e+1 functionals nu). The second kind alone gives k(k+1)/2+1, the count of Euler extrapolation. **The gain:** h(h+1)/2 stages with h about 2 sqrt(2e) raise the degree by about sqrt(2e), because one functional nu of order e+h has (h-a+1)(h-a+2)/2 independent successors of order e+a.

## 5. What this says about Theorem 1 of `superlinear/PROOF.md`

- Nothing is lost there as far as the exponent is concerned. Several blocks contain more than one element of D_j at the same time, although they are far from full. For M = 7 (`blocks.py` [X]) at j = 21: delta = 19, and the blocks contain 1,1,2,3,4 elements of D_j with f = 2,7,9,11,13. At M = 7, j = 26: 1,1,2,3,4,2 with f = 2,8,10,12,14,16.
  No bound of the form (sum over blocks) <= const*delta can hold for all j, since it would imply quadratic growth, which Theorem 1 excludes. (The data for M = 7 alone do not show this: at j = 21 the sum is 11 and delta = 19.)
- The extra hypotheses suggested (distinct nodes, boundedly many stages per node) do not help: all nodes are distinct here.
- Amortization over degrees cannot help either. Every stage s lies in D_j for a possibly empty interval of degrees j (the degrees at which s is a pivot of E_j but not of F_j). The sum over j <= k of |D_j| is (k+1)(k+2)/2, so few stages means long intervals. In the family the mean length is of order sqrt(k).
- *Euler chains* need p(p-1)/2+1 stages (LEADS.md, item 4). The systems here are not of that kind; A connects a layer with all deeper layers and with the previous steps.

## 6. Tests [X]

All from the definitions; one core, a few seconds each, under 200 MB.

    python3 test_family.py 10     # M = 1..10, modulo 2^31-1
    python3 test_rational.py 3    # M = 3 over Q, second implementation; M = 2 with argument 2
    python3 blocks.py 7           # pivots, blocks, intervals of degrees, negative control
    python3 count.py              # table
    python3 test_path.py 49       # a mixed sequence of steps: 611 stages, k = 49 (also run for k = 7, 9, 19)

- `verify.py` uses only A. It computes c = A1, closes the stacked columns (w(A,C)1 | coefficients of w(J,t)1) under both operators, and tests whether the polynomial part adds to the rank. For M = 1..10: admissible at k, dim E_k = n, all nodes distinct, **not** admissible at k+1. So the test can fail. After a change of one entry of A (M = 7) it also fails at k.
- M = 10: k = 55, **716 stages, order 56**; Euler extrapolation has 1541, (p^2-2p+8)/4 = 758. Weights b were computed from the stacked columns, and the order conditions were tested on random words of every length <= k, 30 more of length k and four special words.
- `test_rational.py` finds the rows g, m' by solving linear systems and asserts that they exist. With M = 3 (23 stages) all 127 words of length <= 6 are checked over Q: order 7.
- The inequality j+1 <= delta^2 + 3 delta + 1 was asserted for all j in all members of the family.

A computation modulo a prime is a test of the construction, not of the statement in characteristic 0. That rests on the proof and, for M <= 3, on the computation over Q.

## 7. Open

- The constant: between 0.333 and 1.886 for m(k), 0.236 and 1.886 for S(p). After each step, rows of order higher than e+a remain and are not used in the next step, so 1.886 can probably be lowered [C].
- Nonlinear problems. The Fact and Lemma 1 have analogues in which componentwise products of columns are also allowed; I have not studied whether any part of the saving survives.
- Size of the coefficients over the real numbers, and useful choices of nu and the nodes.
