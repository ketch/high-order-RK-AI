# Check of `quadratic/lower/NOTES.md` (exponent 3/2 for the caterpillar conditions)

Date: 2026-12-07. Labels: [P] proved here by hand; [X] computed exactly (over Q, or modulo the prime 2147483629 where stated); [N] numerical; [Q] quoted.
Notation is that of the notes. "Order" of a method means the order for y' = M(t)y unless "nonlinear" is stated.

## Verdict

**Theorem 1 and Corollary 2 are correct. I found no error and no gap in the proof (Fact, Lemmas 1, 2, 2a, 3, theorem, corollary).** I rederived every step by hand.
An implementation written from the text, before I read the author's code, gives systems that pass a test using only A, for M = 1..8 (up to 373 stages, order 37).
With the lower bound of `superlinear/PROOF.md` [Q, checked in `../superlinear/CHECK.md`], the least number of stages for the caterpillar conditions of order p lies between two positive multiples of p^{3/2} for large p.

Three statements outside the proof need a small correction or qualification (none affects the theorem):
1. Section 5, "every stage s lies in D_j for an interval of degrees": the interval can be empty. For M = 7, 72 of 253 stages are in no D_j, j <= k [X]. The sum formula and the mean over all stages are right.
2. Section 5, "blocks with large f can be filled at the same time": the blocks are far from full. At M = 7, j = 21 they hold 1,1,2,3,4 elements, while the bound f-1 is 1,6,8,10,12; the other 11 of the 22 elements of D_j are in N_F, and the sum over the blocks (11) is smaller than delta = 19. So these data do not show the sum over blocks exceeding a multiple of delta. That no bound const*delta holds for all j follows from Theorem 1, as the notes also say.
3. Section 1, the reduction to the spaces U(j) ("no further obstruction besides the polynomial spaces"): correct for systems (A, C, z), but nothing is said there about z_s != 0, which is needed for z = 1. I did not decide whether this can always be arranged. The remark is not used in the proof.

The scope is as stated in the notes: nothing is shown for nonlinear problems. The M = 3 and M = 4 methods tested here have nonlinear order exactly 4.

## Step by step

| Step | Verdict | What was checked |
|---|---|---|
| Fact, and its converse | correct [P] | w1 has degree abs(w), so the combination is in P_e, and a polynomial on which all functionals vanish is 0. Converse: x -> polynomial is a linear map on E_e, and a functional on E_e extends to a row. |
| Lemma 1, rA = g, rC = xr - m', rz = nu(1) | correct [P] | The rows of the old stages cancel in rA. m exists because x is not an old node. |
| Lemma 1, induction | correct [P] | Words are peeled from the left. g and m' are supported on O, and A is lower triangular, so g w(A,C)z is computed in O alone; this is where "restriction to the old stages" enters. g and m' are needed for abs(w) <= j-1 only. Rows of earlier stages keep their order when a stage is added. |
| Lemma 1, (Az)_s = x z_s | correct [P] | Uses gz = nu(J1) = nu(t) and m'z = -nu(t) + x nu(1), both at order 0, so j >= 1 suffices. |
| Lemma 2, degrees | correct [P] | J^l p_i f has degree <= l + (h-l-i) + e+i = e+h. For i = 1, J^l p_0 f with f in P_e also has degree <= e+h. |
| Lemma 2, p_i(t)J | correct [P], [X] | Explicitly **p(t)J = sum over u of J^{1+u} p^{(u)}(t)** (p^{(u)}: u-th derivative), by induction from tJ^m = J^m t + mJ^{m+1}. So q_u = p_i^{(u)}, of degree n_l - i - u. |
| Lemma 2, layers and orders | correct [P], [X] | For i >= 2, u <= n_l - i gives l' <= h+1-i <= h-1 and n_l' >= i-1 >= 1. The polynomials p_i', i-1 <= i' <= n_l', are monic of degrees 0..n_l-i-u, so they form a basis. Every row tested on all words of its order for ten pairs (e,h), over Q, including pairs not used in the theorem. |
| Lemma 2a, coefficient of nu_top | correct [P], [X] | For i >= 1, J^l p_i has degree h-i < e+h. J^l p_0 t^d has degree e+h only for d = e; kappa = 1/((e+h)(e+h-1)...(e+h-l+1)). Expanding r_i and using partial fractions gives the stated formula. It holds exactly in the ten cases above. |
| Lemma 2a, F is not zero | correct [P] | The residues of F are (B_e)_v z_v up to sign, at distinct points; B_e != 0 because its functional is not zero; z_v != 0 for old stages, by induction over the steps. B_d and the nodes are fixed before nu, so each z_s is a linear form in nu. |
| Lemma 3, functions for fixed s | correct [P] | (d+1)...(d+b), b = 0..s, is a basis of the polynomials in d of degree <= s. Indices d+s <= e+h, so nu_{d+s} is defined. |
| Lemma 3, f(0) and d >= 1 | correct [P] | f(0) is the first unit vector, so the (D+1) x (D+1) determinant reduces to d = 1..D. Without f(0) one would need one more functional. |
| Lemma 3, Laplace expansion and minimum | correct [P], [X] | Sum of (d+sigma(d))^2 = const + 2 sum d sigma(d), since all sigma have the same multiset of values. The rearrangement inequality is strict unless sigma is weakly decreasing, because the d are distinct; there is one such sigma. Characteristic 0: the Vandermonde determinants of distinct integers and the factors 1/((d+1)...(d+s)) are nonzero. Determinants computed as polynomials in eps for m = 1..4: lowest exponents 1, 22, 147, 601 as predicted, coefficients nonzero. |
| Theorem, step m | correct [P] | e+a = m(m+1)/2 = (h-a+1)(h-a+2)/2 for a = m, h = 2m-1. delta_1 has every order with functional f(0), since row 1 of A and c_1 are zero. |
| Theorem, choice of nu | correct [P] | The bad set is a finite union of hyperplanes and the zero set of one nonzero polynomial. Over an infinite field its complement is not empty, so Q and the reals are covered. Nodes: finitely many values are excluded at each choice, so all nodes are distinct and can lie in [0,1]. Lemma 3 does not depend on the nodes. |
| Count | correct [P] | 1 + sum of m(2m-1) = 1 + M(M+1)(4M-1)/6: 2, 8, 23, 51, 96, 162, 253, 373. |
| Normalization | correct [P] | With D = diag(1/z): DAD^{-1} 1 = DAz = DCz = C1 = c, and w(DAD^{-1},C)1 = D w(A,C)z. |
| Weights | correct [P] | Words of length <= k are the caterpillar conditions of orders 1..k+1. They need c = A1, which holds. |
| Corollary 2 | correct [P], lower bounds [Q] | (2/3)(2k)^{3/2} = (4 sqrt2/3)k^{3/2}. For other k, take the next M: k changes by at most M, n by O(M^2) = O(k). The error is at most 3.0 k for k < 200000 [X], and 3k is the asymptotic value of its supremum. The lower bound for m(k) holds: the proof in `superlinear/PROOF.md` for d_k uses only unique polynomials up to degree k and diagonal C, not a minimal tableau. 0.236 = 1/(3 sqrt2). |
| S(k+1) <= m(k) <= S(2k) | correct [P]; right side uses lem:sep [Q, proof read] | Reread. The right inequality uses c_1 = 0 (the polynomial of the zero column vanishes at 0). **Neither inequality is needed for the bounds on S(p)**: the theorem gives weights directly, and the lower bound on S(p) is a separate statement. |
| Table and "general steps" | correct [X] | All numbers reproduced by separate code, for p < 5000: below (p^2-2p+8)/4 for all even p >= 52, below Euler extrapolation for all p >= 7. The formula (p^2-2p+8)/4 itself is quoted in the notes and was not checked here either. The theorem's own family beats Euler extrapolation from M = 4 (51 against 56); for M = 2, 3 it needs one stage more. |
| Section 5 | correct, except items 1 and 2 of the verdict | Block data for M = 7, j = 21 and 26 reproduced exactly by my own code and different random parameters. A bound (sum over blocks) <= C delta would give d_{j+2}-d_j >= (j+1)/(C+1), hence quadratic growth, which Theorem 1 excludes. Sum of abs(D_j) = (k+1)(k+2)/2 and n about 1.886 k^{3/2} give a mean interval of about 0.265 sqrt(k) [P]. |

## Tests

One core, each run under 10 s. Run in this directory.

| Command | Result |
|---|---|
| `python3 run_mod.py 8` | [X, mod prime] M = 1..8: polynomials unique through degree k, not at k+1; dim E_k = n; nodes distinct; c = A1 recomputed from A. After a change of one entry of A the test fails at or before degree k for M = 3..8 (for M = 1, 2 the changed matrix is still admissible at k). |
| `python3 words_mod.py 4` (also 2, 3) | [X, mod prime] No closure argument: all 2047 columns of length <= 10 listed, rank X = rank (X stacked on H) = 51. Weights solved from A. **All 2047 conditions of orders 1..11 hold**, none of the 2048 of order 12. |
| `python3 rational.py` | [X, over Q] M = 2 (8 stages, order 4, 15 words) and M = 3 (23 stages, order 7, 127 words); none of the conditions of the next order holds. Writes `method_M2_order4.txt` (b, A, c). |
| `python3 check_file.py` | [X, over Q] Reads that file and evaluates the 8 conditions. They are also all conditions of nonlinear order 4. Also tests the short proof of Lemma 2a below. |
| `python3 lemmas.py` | [X, over Q] p(t)J; Lemma 2 and the formula in Lemma 2a for (e,h) = (0,1..4), (1,1), (1,2), (1,4), (3,1..3); Lemma 3 for m = 1..4. |
| `python3 lower_bound.py 7` | [X, mod prime] j+1 <= delta^2 + 3 delta + 1 for all j <= k-2, M = 2..7, with much room: at M = 7, j = 26, delta = 18 and 27 <= 379. Also abs(D_j cap I) <= f-1 on every block, and d_k >= (k-2)^{3/2}/3 - 3k/4. |
| `python3 count_table.py` | [X] Table. |
| `python3 numeric.py 3 2000`, `4 400`, `2 2000` | [N] Next section. |

The author's scripts all run and pass: `test_family.py 8` and `10 9` (M = 1..10, 716 stages, 196 MB), `test_rational.py 2` and `3`, `blocks.py 7`, `count.py`, `test_path.py` 7, 9, 19, 49.

### Numerical order, 120 digits [N]

Nodes in [0,1]; nodes and nu chosen at random, and the choice with the smallest max(abs(a_ij), abs(b_i)) kept.
One step for y' = M(t)y, M(t) = M0 + tM1 + t^2M2 (3 x 3, noncommuting), from t = 0.3; nonlinear: x' = yw, y' = -xw + x^2, w' = xy/2. Reference: Taylor series. Last exponent: between h = 2^-12 and 2^-14.

| M | stages | order | max abs(a) | max abs(b) | error at h = 2^-14 | last exponent, linear | last exponent, nonlinear |
|---|---|---|---|---|---|---|---|
| 2 | 8 | 4 | 1.9 | 1.4 | 1.2e-22 | 5.0001 | 4.9999 |
| 3 | 23 | 7 | 514 | 1.3e4 | 7.9e-35 | 7.99996 | 4.9999 |
| 4 | 51 | 11 | 167 | 3.6e11 | 1.4e-50 | 12.0006 | 4.99995 |

So the linear error behaves like h^{p+1}. The nonlinear order is 4: all trees with at most four vertices are caterpillars, so it is at least 4 [P], and b.(Ac)^2 = 1/20 fails (by 101 for M = 3 and 8.0e9 for M = 4 [N]; also fails over Q in the M = 2 and M = 3 examples [X]).
**The coefficients are large for random parameters.** For M = 4 the median of max abs(b) was 1.6e15, the best of 400 was 3.6e11. These methods are not usable in double precision. I did not optimize the parameters, so this says nothing about the best possible size.

## Shortest self-contained proof [P]

Two simplifications: the formula for p(t)J, and a proof of Lemma 2a without the function F. The reduction S(k+1) <= m(k) is not needed.

*Setting.* Systems (A, C, z): A strictly lower triangular, C = diag(c) with distinct entries, Az = Cz, all z_s != 0. Stage 1 has c_1 = 0, z_1 = 1. A row r *has order j for nu* in P_j^* if r w(A,C)z = nu(w(J,t)1) for all words with abs(w) <= j. The system is *complete at e* if each functional on P_e has a row of order e.

1. *Adding a stage.* Lemma 1 as in the notes.
2. *One functional.* Let the system O be complete at e, h >= 1, nu in P_{e+h}^*. For l = h-1,...,0 and i = 1,...,h-l add a stage with a new node x_{l,i} and the functional nu J^l p_{l,i} of order e+i, p_{l,i} = product of (t - x_{l,u}) over i < u <= h-l. Lemma 1 needs rows of order e+i-1 for nu J^l p_{l,i-1} and nu J^l p_{l,i} J = sum over u of nu J^{l+1+u} p_{l,i}^{(u)}. For i = 1 use completeness at e. For i >= 2 the first is the previous row; the others are combinations of rows of layer l+1+u with index >= i-1, because these have monic polynomials of all degrees 0..h-l-i-u.
   Result: rows of order e+a for all nu J^l q, l + deg q <= h-a, at the cost of h(h+1)/2 stages.
3. *z_s != 0.* With nodes fixed, the new z_s are linear in nu. So it is enough to find nodes for which they are all nonzero for one nu. Take nu = coefficient of t^{e+h}. Then nu J^l p_{l,i} 1 = 0 for i >= 1, and z_{l,i} = -r_{l,i-1}(C - x_{l,i})^{-1}z, where r_{l,0} is a nonzero multiple of the row of O for the coefficient of t^e, independent of the nodes. The row r_{l,i-1} is not zero and does not depend on x_{l,i}. As a function of x_{l,i}, the right side has simple poles at the nodes v with (r_{l,i-1})_v != 0, since z_v != 0. So it is not the zero function, and all but finitely many x_{l,i} are suitable.
4. *Spanning.* Lemma 3 for a = m, h = 2m-1, e = m(m-1)/2, with mu_s = s+1.
5. *Conclusion.* Put nu(t^d) = eps^{d^2}. The exponents are distinct, so each nonzero linear form in nu, and by step 4 the determinant, is a nonzero polynomial in eps. All but finitely many eps work for steps 3 and 4 together. Iterate m = 1..M, take b = row for the integral over [0,1], and normalize z.

This is about one page. The statement to put in a paper is directly about methods: *for p = M(M+1)/2 + 1 there is an explicit method with 1 + M(M+1)(4M-1)/6 stages, distinct nodes and order p for every problem y' = M(t)y.* Inhomogeneous problems y' = M(t)y + g(t) are included, by adding the component 1 to y [P].

Remark [P]: step 3 is needed only for the standard form of a Runge-Kutta method. With z_s = 0 allowed, the scheme Y_s = z_s y_0 + h sum a_sj M(t_j)Y_j has the same order for linear problems.

## Not checked

- He and Huang's formula, and whether the theorem is new in the literature.
- The lower bound in `superlinear/PROOF.md` was not rechecked in full; I reread its proof only to see that it applies to admissible systems and to compare.
- The reduction of Section 1 to polynomial spaces with the condition z_s != 0 (item 3 of the verdict).
- The conjecture that 1.886 can be lowered. Good parameters for small coefficients.
- My own code was run for M <= 8 and only for the steps of the theorem; M = 9, 10 and mixed steps were run only with the author's code. No Lean formalization.
