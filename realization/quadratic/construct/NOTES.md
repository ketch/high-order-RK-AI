# Fewer stages for the caterpillar conditions: pipelines and joining

Date: 2026-12-07. **Theorems 1 and 2, Corollary 3 and the tables were checked by the supervisor (the two theorems, by hand) and independently in `../../checks/quadratic_construct/CHECK.md` (no error in the proofs).** Not peer reviewed, not formalized. Labels: [P] proved here; [X] computed exactly (modulo the prime P = 2147483579 unless stated otherwise); [N] numerical; [Q] quoted; [C] conjecture or open.

**Current status (2026-12-12):** for nonlinear problems the constant 2/3 was reached by another route, linearization about a dense predictor (FINDINGS 55, `../../nonlinear/PROOF.md`); this does not decide the conjecture "What might survive" of Section 7.

This builds on `../lower/NOTES.md` (below: LOWER), in particular its Lemma 1 (adding a stage) and Lemma 3 (the functionals span). Notation from there and from `../LEADS.md`: P_j, polynomials of degree <= j; J, integral from 0; a word w(A,C) acts on polynomials by A -> J, C -> t, and w^ = w(J,t)1; <f> = integral of f over [0,1], <f,g> = <fg>; T(m) = m(m+1)/2; r_i = least integer with T(r_i) >= i, about sqrt(2i).
m(k): least dim E_k of a system admissible at k. S(p): least number of stages for the caterpillar conditions of order p.
A *system* is (A,C,z) with A strictly lower triangular, C = diag(c), Az = Cz. If all z_s != 0 it is rescaled to z = 1, c = A1 (an *ordinary* tableau). A row r has *order j* and functional nu if r w(A,C)z = nu(w^) for |w| <= j.

## Results

1. **Pipeline (Theorem 1).** A system admissible at k with N1(k) = 1 + (r_1 + ... + r_k) + T(r_k - 1) stages, about **(2 sqrt2/3) k^{3/2} = 0.943 k^{3/2}**, half the count in LOWER (1.886).
2. **Joining (Theorem 2).** A system admissible at e and a system admissible at e' give a method of order **e+e'+2** whose number of stages is the sum. So with 1. order p needs at most about **(2/3) p^{3/2}** stages instead of 1.886 p^{3/2}. The lower bound is 0.236 p^{3/2} [Q].
3. He and Huang's count (p^2-2p+8)/4 is the count for joining two Euler extrapolations, 2(1 + q(q-1)/2) with p = 2q [P; their own construction was not read].
4. Table of methods built and tested, orders 4 to 60 [X]. Fewer stages than Euler extrapolation from p = 4 on, and than (p^2-2p+8)/4 from **p = 8** on (equal at 4 and 6; LOWER: from p = 52 on).

| p | 8 | 10 | 11 | 12 | 13 | 14 | 16 | 18 | 20 | 24 | 30 | 40 | 50 | 60 |
|---|---|---|---|---|---|---|---|---|---|---|---|---|---|---|
| joined, best sequences [X] | 12 | 18 | 21 | 24 | 27 | 32 | 41 | 51 | 61 | 82 | 118 | 184 | 258 | 338 |
| (p^2-2p+8)/4 [Q] | 14 | 22 | | 32 | | 44 | 58 | 74 | 92 | 134 | 212 | 382 | 602 | 872 |
| Euler extrapolation | 29 | 46 | 56 | 67 | 79 | 92 | 121 | 154 | 191 | 277 | 436 | 781 | 1226 | 1771 |

 For p <= 11 the methods in the literature have fewer stages (11, 15, 17 at p = 8, 10, 11). At p = 12 there is also a real example with **22 stages** [N], Section 5; the lower bound is 19 [Q, `short_proofs.tex`].

dim E_k (= number of stages) of the best systems admissible at k [X]:

| k | 2 | 3 | 4 | 5 | 6 | 7 | 8 | 9 | 10 | 12 | 15 | 20 | 25 | 29 |
|---|---|---|---|---|---|---|---|---|---|---|---|---|---|---|
| here | 4 | 6 | 9 | 12 | 15 | 20 | 26 | 31 | 36 | 47 | 65 | 99 | 137 | 169 |
| Euler, 1+k(k+1)/2 | 4 | 7 | 11 | 16 | 22 | 29 | 37 | 46 | 56 | 79 | 121 | 211 | 326 | 436 |

**What "[X]" proves.** The parameters (nodes and functionals) are integers modulo P. Lifted to characteristic 0 they give the same construction, and the only things to verify, that certain determinants and the z_s are not zero, follow from the result modulo P. So the entries of the tables hold in characteristic 0, and over the reals. (Added after the check: for the starting systems taken from known methods one also needs that the ranks used are the same in characteristic 0 as modulo P. The checker verified this exactly over the number fields, `lift_bases.py`.)

## 1. The problem in terms of polynomial spaces

(Found independently of LOWER; the same statement as its remark after Lemma 1.) Let U(j) be the polynomials of the columns of E_j that vanish on the present stages. Start: U(j) = P_j. Always tU(j), JU(j), U(j) are in U(j+1).
*Move:* choose an order H, a new node x and a hyperplane K of P_H that contains JU(H-1) + (t-x)U(H-1); replace U(j) by its intersection with K for all j <= H. Each move is a stage. *Goal:* U(k) = 0 (admissible at k), or <f> = 0 on U(k) (order k+1).
A move is useful at order j if U(j) changes. To reach U(k) = 0 the total number of useful pairs (move, order) is (k+1)(k+2)/2, so few stages means that a move is useful at many orders, about sqrt(k) on average. The order *f* is the *front* if U(f) = 0 and U(f+1) != 0. Every functional of order <= f is available.

## 2. The pipeline

**Theorem 1 [P].** *For every k >= 1 there is a system (A,C,z) with distinct nodes, admissible at k, with N1(k) = 1 + sum_{i<=k} r_i + T(r_k - 1) stages.* For k = T(R): N1 = 1 + R(R+1)(2R+1)/6 + R(R-1)/2 (R = 4: k = 10, 37 stages).

*Proof.* Let h = k + r_k - 1 and let nu be a generic functional on P_h. Layer n = 1..h has the functional psi_n = nu J^{h-n} on P_n. So psi_n J^u = psi_{n-u}.
Put f_0 = 0 and let f_n be the number of i >= 1 with i + r_i - 1 <= n. Since i + r_i increases strictly with i, f_n <= f_{n-1} + 1; and f_h = k.
*Claim: after layer n all functionals on P_{f_n} belong to rows of order f_n.* For n = 0 this is the first stage (c = 0, z = 1), whose row has all orders and the functional f -> f(0).
Layer n has the stages i = f_{n-1}+1, ..., n with new nodes x_i. Stage i has order i and functional psi_n p_i, p_i = product of (t - x_u) over i < u <= n. It is added by Lemma 1 of LOWER, which needs rows of order i-1 with two functionals:
- psi_n p_i (t-x_i) = psi_n p_{i-1}. If i-1 = f_{n-1}, the claim for n-1 gives it. Otherwise it belongs to stage i-1.
- psi_n p_i J. If i-1 = f_{n-1}, it is again given by the claim. Otherwise p_i J = sum over u >= 0 of J^{1+u} q_u(t), deg q_u <= n-i-u, so the functional is the sum of psi_{n'} q_u, n' = n-1-u. Layer n' contains all orders i' from f_{n'-1}+1 <= f_{n-1}+1 <= i-1 up to n'. Its rows of order i' >= i-1 have the functionals psi_{n'} p_{i'}, deg p_{i'} = n'-i', and these polynomials span degree <= n'-i+1 = n-i-u.
*Claim for n:* only f_n = i := f_{n-1}+1 needs a proof. Then i + r_i - 1 <= n, so T(n-i+1) >= i. All layers n' <= n contain the orders from i on (if n' >= i), so there are rows of order i with the functionals psi_n J^l q, l + deg q <= n-i. By Lemma 3 of LOWER they span P_i^* together with f(0), for psi_n outside a proper algebraic subset. psi_n(t^d) is a nonzero multiple of nu(t^{d+h-n}), so this holds for generic nu. There are finitely many conditions.
*Count:* order i <= k occurs in the layers n = i, ..., i + r_i - 1; order i > k in the layers i, ..., h. QED

**Where the factor 2 comes from.** LOWER builds h(h+1)/2 stages on a fixed front e. As soon as a few layers are finished the front has moved, and the later layers can start at the moved front. With this the steps can be merged into one, and r_i instead of about 2 r_i stages have order i.

**The numbers z_s.** For an ordinary tableau all z_s must be nonzero. [X] This holds for k = 1..10, 15, 21, 28, 36 (`check_pipeline.py`), so there generic parameters give ordinary tableaux. For all k [P]: a proof is in the check, and a shorter one with at most k more stages in `ORDINARY.md`. Lemma 2a of LOWER does not apply directly, since the rows at the front now depend on nu. A stage with z_s = 0 can always be repaired by one auxiliary stage (Section 4), so without the conjecture the proved count for ordinary tableaux is at most twice as large.

## 3. Better sequences for moderate k

General layers [P, same argument]: a layer has a functional psi on P_v and a real top order tau <= v. Its stages have the orders f+1, f+2, ..., tau, tau, ..., tau (v - f stages) and the functionals psi p, with v-i+1 of them of order >= i for i <= tau. Either tau = f+1 and psi is arbitrary, or psi J must be a sum of psi' q with earlier layers (tau', v', psi'), tau' >= tau-1, deg q <= v'-v+1. So the real and the virtual top rise by at most one per layer.
If the functionals are independent, the front is at i when the sum of (v-i+1) over the layers with tau >= i is >= i. `layers_opt.py` minimizes the stages under this count (shortest path; for k > 5 only the last 5 orders are optimized in the stored file; a complete search for k <= 16 gives the same counts).
- The best sequences follow the pipeline and differ only in the last steps. From one stage the count is N1(k) for k = T(R); between T(R-1) and T(R) it increases by R and then by R+1 each time. dim E_k of the plain pipeline has the same values at the k tested (k <= 10).
- *The count can be too optimistic:* for k = 17, 18, 23, 24, 30 the first sequence found gives dependent functionals [X]. `repair_sequences.py` finds another sequence with the same count in all five cases.
- *Starting systems:* the columns E_e of known methods of order 2e, compressed as in `cgpt/asymptotic-stage-growth.md`: 6 stages at e = 3 (Butcher, order 6), 9 at e = 4 (Cooper and Verner, order 8), 12 at e = 5 (Stepanov, order 10) [X, `bases.py`]. They have repeated nodes, and some rows of higher order, which are used. This saves only 1 stage for k >= 10, and more for k = 3..8 (15 instead of 18 at k = 6).
- In the class of layers the cost per order is sqrt(2k) to leading order: a layer that lives for m orders costs m stages and gives T(m) useful pairs, and the tops rise by at most one per layer, so T(m) >= k with one layer per order. [Heuristic count, not a proof of optimality.] The lower bound (Theorem 1 of `../../superlinear/PROOF.md`) is sqrt(k)/2 per order.

*Other variant tried on paper:* functionals f^(b)(lambda_i), i <= g, b < L, with g and L about sqrt(k). For these t has a Jordan block at each lambda_i, which a diagonal C cannot represent. Chains of w stages of the type (sum over i of pi(lambda_i) f^(b)(lambda_i)) repair one layer b over w orders. This also gives k^{3/2}, with the constant 2.28. Not pursued.

## 4. Joining two systems

**Theorem 2 [P].** *Let (A1,C1,1) be admissible at e with n1 stages and (At,Ct,1) admissible at e' with n2 stages. Then there are a system (A,C,z) with n1+n2 stages and weights b with b w(A,C) z = <w^> for all |w| <= e+e'+1, that is, order e+e'+2.* The first n1 stages are (h1 A1, h1 C1), and the last n2 are the reflection of (h2 At, h2 Ct) (transposed, stages in reverse order, c replaced by 1-c), with any h1, h2 for which the two parts have no common node.

*Proof.* hA1, hC1 with h != 0 is again admissible; so let h1 = h2 = 1. Admissibility gives a linear map phi: K^{n1} -> P_e with phi(w1) = w^ for |w| <= e. Let A2, C2 = reflection of At, 1-Ct, and b2 = the row of ones. For a word u let u^ be its row polynomial (read from the left, starting with 1; J* = integral from t to 1 for A, and t for C). Admissibility of At says in the reflected form: for every polynomial q there is a column y(q) on the second part, linear in q, with
 b2 u(A2,C2) y(q) = <u^, q> for |u| <= e'. (1)
On K^{n1} + K^{n2} define, for L = A, C with exact operators L^ = J, t,
 L'(x,s) = (L1 x, y(L^ phi(x) - phi(L1 x)) + L2 s), z' = (1,0), b'(x,s) = <phi(x)> + b2 s.
*(a)* v(A',C')z' = (v(A1,C1)1, 0) for |v| <= e, because L^ phi(x) = phi(L1 x) for x = v'1, |v'| <= e-1.
*(b)* b' u(A',C')(x,s) = <u^, phi(x)> + b2 u(A2,C2) s for |u| <= e'+1 and all (x,s). Induction: for u = u'L with |u'| <= e', apply the statement for u' to L'(x,s) and use (1):
 <u'^, phi(L1 x)> + <u'^, L^ phi(x) - phi(L1 x)> + b2 u' L2 s = <u'^, L^ phi(x)> + b2 u s = <u^, phi(x)> + b2 u s.
A word w with |w| <= e+e'+1 is uv with |v| <= e, |u| <= e'+1. By (a) and (b), b'wz' = <u^, v^> = <w^>.
A'z' = C'z', because A1 1 = C1 1 and the second components differ by y(J1 - t) = 0.
C' is lower triangular with the diagonal blocks C1, C2, which have no common eigenvalue. So C2 W - W C1 = R (R: the lower left block of C') has a solution W, and the block change of coordinates s -> s + Wx makes C' diagonal. It keeps A' strictly lower triangular. QED

*Remarks.*
- The theorem was found by solving the linear equations for the block A[O',O] and the weights (`glue_linear_test.py` [X]): for e, e' <= 3 they are solvable up to |w| = e+e'+1, with a unique solution there, and not for e+e'+2.
- *z.* After the change of coordinates z = (1, W1). If the unit column e_s of the second system lies in F_{e'} (zero polynomial), then z_s = 0 [P: then y(q)_s = 0 for all q]. This happens for systems taken from known methods. *Repair:* if an earlier stage q has the same node and z_q != 0, replace the value x_s by x_s + x_q (no extra stage); otherwise insert first an Euler stage with the node c_s (one extra stage). In this case R has a zero row s, so the node c_s may also coincide with nodes of the first part, and h1, h2 can be chosen so that up to two such nodes coincide. In all entries of the table no auxiliary stage is needed.
- The second system does not need At 1 = Ct 1.

**Corollary 3.** *(a)* [P] S(e+e'+2) <= m(e) + m(e') if S counts systems (A,C,z,b) with Az = Cz. Ordinary tableaux: if no z_s vanishes; in the table this holds.
*(b)* [P from quoted facts] For these systems S(2q) >= dim E_q + dim Fh_{q-1} >= m(q) + m'(q-1) - q, and S(2q) <= m(q-1) + m'(q-1), where m and m' are minima over systems (A,C,z), m' without the condition Az = Cz. (Fh: rows with weight zero; the first inequality is in `../../superlinear/PROOF.md`.) The two bounds differ by q - (m(q) - m(q-1)) < q. **So up to an error of at most p/2 the stage problem is the problem of the smallest dim E_k at k = p/2**, for systems with Az = Cz (m) and without (m'). Whether m' = m is not known.
*(c)* [P with Theorem 1] S(p) <= (2/3) p^{3/2} + O(p) for systems (A,C,z,b); for ordinary tableaux by `ORDINARY.md`.

## 5. An example at order 12 [N]

Zhang's method (order 11, 17 stages, `search/solutions/s17_p11_zhang_rkresearch.txt`, 35 digits, AI-generated source, see its header) has dim E_5 = 11. Two copies joined give a real tableau with 22 stages. All 4095 conditions with |w| <= 11 hold with residuals below 2e-28, and |w| = 12 fails. With another choice of the scales the checker obtains max |a_ij| = 53.7 and max |b_i| = 1.0 (`order12.py` there). The coefficients are large (|a_ij| up to 7.7e6, |b_i| up to 5.8e3; nothing was optimized) (`join_numeric.py`). With the exact bases of Section 3 the count is 24.
The same method compressed at e = 6 has 14 stages and lacks one functional of order 6 (`ranks_numeric.py` [N]). So better starting systems than those in Section 3 exist.

## 6. Known constructions in terms of dim E_k [X, `known_constructions.py`, k <= 8]

- *Euler extrapolation:* k step sizes are needed for admissibility at k, also with long chains, and dim E_k = 1 + k(k+1)/2.
- *Explicit midpoint rule with Gragg's starting step:* ceil(k/2) step sizes suffice if the chains are long, **but dim E_k is the same, 1 + k(k+1)/2.** The expansion in h^2 halves the number of step sizes, and the parity function (-1)^n (from the starting step) doubles the dimension per step size. In the terms of LEADS.md, item 10: B = 2, r = 2. The advantage of midpoint extrapolation (1 + p^2/4 stages at even order p) is of the same kind as in Theorem 2: it concerns the rows, not the columns.
- Explicit Adams formulas (item 11) [argument, not a proof]: each application of A extends the perturbation from the starting values by r grid points, so B = r and B/r = 1. For multistep formulas with several characteristic roots B is the number of roots. I found no family of this type with B/r -> 0. The pipeline is not of this type.
- Picard and deferred correction, and geometric grids, were not computed.

## 7. Branching trees

`nonlinear_test.py` [X] tests all rooted trees up to order 9.

| joined e,e' | caterpillar order | stages | first base | classical order |
|---|---|---|---|---|
| 2,2 | 6 | 8 | one stage | 4 |
| 3,3 | 8 | 12 | Butcher | 6 |
| 4,4 | 10 | 18 | Butcher | 6 |
| 5,5 | 12 | 24 | Cooper-Verner | 8 |
| 8,8 | 18 | 52 | Stepanov | at least 9 (not tested further) |
| 10,10 | 22 | 72 | Butcher | 6 |

- In these examples the classical order is at least that of the method from which the first system was taken, and the added layers do not raise it (10,10). [Observation in these six examples. It does not hold in general: the checker's 22-stage method of linear order 12, built from a method of order 11, has classical order 6.]
- *What fails* [argument]: with branching trees the diagonal matrix of every column of a subtree is another letter. The proof of Theorem 2 would need (1) for these letters, that is, the subtree columns on the second part would have to be prescribed. But they are W x, where W comes from the joining. For Lemma 1 of LOWER, r = delta_s - m would have to satisfy r(xy) = nu(x^ y^) for products xy of columns, while delta_s(xy) = delta_s(x) delta_s(y). This is a quadratic condition, which holds if m kills the columns with polynomial zero, and then delta_s is evaluation at the node. I see no way to keep generic functionals; this is not a proof that it is impossible.
- *What might survive* [C]: joining two systems that are admissible for all trees, if the subtree columns that occur have their polynomial values on the second part. He and Huang's count for full order is exactly the sum in Theorem 2, which suggests this.

## 8. Files and commands

Run in this directory; one core, each under a minute and 300 MB. `tools.py`: arithmetic, layers, joining, tests. It reads `realization/checks/lib.py` and `data/stepanov15_order10.txt`.

    python3 bases.py; python3 test_small.py          # starting systems, small joins
    python3 layers_opt.py 30 5                       # writes sequences.json (stored file: after the next command)
    python3 repair_sequences.py 5
    python3 check_family.py 1 29                     # admissibility from the definition; joins; Theorem 1 of superlinear/PROOF.md asserted
    python3 check_table.py                           # every order 4..60 of the table
    python3 check_pipeline.py 1 2 3 4 5 6 7 8 9 10 15 21 28 36
    python3 words_test.py                            # every word separately, orders 8, 10, 11, 12
    python3 glue_linear_test.py; python3 join_numeric.py; python3 ranks_numeric.py
    python3 known_constructions.py; python3 nonlinear_test.py; python3 count_table.py

The tests `profile` and `check_order` use only A (and b): c = A1, closure of the stacked columns under both operators. Every method was also tested one order higher, where it fails.

## 9. Open

- The constant: 0.333 to 0.943 for m(k), 0.236 to 0.667 for S(p). By Corollary 3 only m(k) and m'(k) matter.
- m(k) for small k: m(4) <= 8, m(5) <= 11 [N], m(6) <= 15 [X]; inside methods of sufficiently high order the lower bounds are 8, 11, 14 [Q: d_4 >= 3, d_5 >= 5, d_6 >= 7]. I did not check whether these bounds hold for all admissible systems.
- Size of the coefficients.
