# Check of `realization/nonneg/construct/NOTES.md`

2026-12-08, independent checker. The proofs were rederived; `../../nonneg/structure/NOTES.md` was not read. The code here imports nothing from
`nonneg/construct`; it only reads the files in `methods/` and the numbers p, s, L, q in `data/`.
Labels: **proved** (in this file), **computed exactly** (integers or rationals), **numerical**, **quoted**.

## Verdicts

| Item | Verdict |
|---|---|
| Lemma 4 | correct; proved, and tested |
| Contraction test and bound for G'' in `certify.py` | correct; proved |
| Theorem 5, p = 6, 7, 8 (10, 14, 20 stages) | **confirmed** with a different enclosure; computed exactly |
| Theorem 5, p = 9 (32 stages) | the same argument covers it; the computation was not repeated |
| Lemma 1, Lemma 2, Theorem 2 | correct; proved. Bernstein's inequality in L^1 is now proved, not quoted |
| Theorem 3 | correct, all constants in steps 1-5; proved. The inequality for Legendre zeros is proved below and has a reference |
| Section 3, reduced system | correct for distinct c_3, c_5, c_7. "**All** these methods are parametrized rationally" is too strong: see E1, E2 |
| Section 6, gamma >= 3886468/25572179 | **confirmed**, computed exactly from Definition 1 of the paper; improved to gamma > 0.3199, and gamma < 0.384 |
| Confluence c_2 = c_5 | does not matter for Definition 1 and Theorem 1 of the paper; it matters for Theorem 2 and Corollary 1. A nonconfluent method with gamma > 0.385 is given here |

## Errors and corrections (none affects a theorem)

- **E1, Section 3, "The conditions are".** Necessity of e = lambda psi(c), g = mu psi(c) needs c_3, c_5, c_7 distinct (and nonzero). If two of them coincide, the
  nodes are those of the 3-point Radau formula, psi(c) = 0 at all of them, and the stated form would force e = g = 0, which is stronger than be = bce = bg = bcg = 0. Add "with distinct nodes c_3, c_5, c_7".
- **E2, Section 3, "So all these methods are parametrized rationally".** The linear steps have unique solutions (with one parameter for rows 6 and 7) only if their
  determinants do not vanish. Replace by "all these methods with distinct c_3, c_5, c_7, outside the zero sets of the determinants of the linear systems for rows 5, 6, 7". Two further
  conditions are automatic: psi(c_3) != 0, since otherwise g_3 = -a_32 c_2^2/2 = 0, but d_3 = 0 gives a_32 c_2 = c_3^2/2 > 0; and a_76 > 0, since otherwise stage 6 is not used and 6 stages would suffice (this uses the quoted bound s_+(5) >= 7).
- **E3, Section 6, "remove one stage of a cell that contains a stay".** The first stage i_0 of the chain must not be removed when the chain has more stages, because b_2 = b_4 = b_6 = 0. This is always possible, see 4b.
- **E4, Section 1, table, p = 6.** The node 0.785 is 0.78446, so 0.784.
- **E5, references.** Section 2, Theorem 3: the inequality is Theorem 6.21.2 in Szego, Orthogonal Polynomials, and formula (18.16.2) in the NIST Digital Library of Mathematical Functions (DLMF; page read), which cites Szego's Theorems 6.21.1-6.21.3.

## 1. Theorem 5

**Lemma 4 [proved].** gamma(t) is the product of the sizes of the subtrees at all vertices. If a subtree sigma, |sigma| >= 2, is replaced by |sigma| leaves at the same parent, the sizes at all other vertices stay the same, so gamma(t) = gamma(sigma) gamma(t').
In (A Phi_tau)_i a vertex at depth l runs over stages k < i that are reached from i by l+1 nonzero entries. Either k = 1, or L_k <= L_i+1+l by the zero pattern, so q_k >= M(L_i+1+l). (Once stage 1 is reached at a vertex, every child of it gives the factor 0.)
If |sigma| <= M(L_i+1+l), the induction on i gives (A Phi_sigma)_k = c_k^|sigma|/gamma(sigma); for k = 1 both sides are 0. So (A Phi_tau)_i = (A Phi_tau')_i / gamma(sigma), and tau' has fewer vertices that are not leaves and the same size, hence still |tau'| <= q_i. The induction ends at trees in (S) or at the one-vertex tree, where the condition is the definition of c_i.
For the output, depth 0 runs over stages with b_k != 0 (k = 1 or L_k = 0), and depth l over L_k <= l. The inequality q_i >= m(L_i) is not needed for this direction.
*Tests* (`lemma4_test.py`). Exact: reduction of all trees for p = 5..8, (T) has 13, 22, 35, 57 equations with forced orders, as in the notes. Numerical: at the three certified points the gradients of all 44, 112, 286 conditions (all trees up to p, and all stage conditions) lie in the span of the gradients of the 29, 41, 65 reduced equations up to 2e-14. Control: if any single equation is left out, the others can be solved with order p violated (135 of 135 cases), so no equation is redundant.

**Zeros of the pattern [proved].** The unknowns V are positive entries. All other entries, including all zeros, are constants in G. So the zeros are exact, and positivity on the box follows from rho < min of V.

**Contraction test [proved].** Let F(x) = x - B G(x). On the box |F'| <= |1 - B G'(x0)| + |B| sup|G''| rho <= q + K rho < 1 in the max norm, and |F(x) - x0| <= eta + (q + K rho) rho <= rho. So F has exactly one fixed point in the box. q < 1 implies that the square matrix B is invertible, so fixed points are the zeros of G.
For a polynomial f with nonnegative coefficients and z >= 0, f(z+e) = sum of all Taylor terms >= (1/2) sum_jk d_j d_k f(z), and d_j d_k f is increasing in z. This gives the bound 2(f+g)(x0+rho+1); the shift by 1 is needed only in the variables V, as in the code. The code's rounding allowance `slack` is larger than needed. The nonsingular zero of a square system over Q is algebraic.
`second_derivative.py` recomputes K = 1.1e9, 1.1e11, 3.6e13 (same as the notes); the exact sums of second derivatives are at most 0.95 times the bound for every equation.

**Own certification [computed exactly]** (`certify_own.py`). Different method: no second derivatives. Each equation is f - g with f, g increasing together with all derivatives on x >= 0, so f'(lo) - g'(hi) <= G' <= f'(hi) - g'(lo) on the whole box [lo, hi], rho = 10^-40. Derivatives by a backward pass through the tree (the notes use forward differentiation).

| p, stages | equations (T)+(S) | fixed decimals | eta | max of norm(1 - B G') on the box | conditions of order p+1 that fail on the whole box |
|---|---|---|---|---|---|
| 6, 10 | 22 + 7 | 13 | 8.1e-78 | 6.2e-11 | 48 of 48 |
| 7, 14 | 21 + 20 | 18 | 5.5e-78 | 7.9e-9 | 115 of 115 |
| 8, 20 | 23 + 42 | 25 | 6.1e-77 | 1.9e-7 | 286 of 286 |

Also, all order conditions up to p, evaluated directly without Lemma 4, have enclosures that contain the exact value, with width at most 2e-38.
Negative controls, all rejected as they should be: one unknown, one fixed decimal, or one right-hand side changed by 1e-30; an entry outside the pattern; one equation replaced by a copy of another.
Inputs taken from the authors: the layers L and the prescribed orders q. A wrong choice could only make the test fail, since the pattern and the equations are rebuilt from them here.
**Order 9:** Lemma 4 and the contraction argument do not depend on p or s. With the authors' values q = 1.5e-3, K = 5.0e16, rho = 1e-40, least entry 1.5e-7, all inequalities hold. I did not recompute these values.

## 2. Theorem 2

**Lemma 1 [proved].** For |tau| <= q all subtrees sigma at the root have |sigma| <= q-1, so Phi_tau = c^(|tau|-1)/prod gamma(sigma) on the support, and the quadrature formula gives x^|tau|/gamma(tau).

**Bernstein's inequality in L^1 [proved].** Let U be a trigonometric polynomial of degree <= n. The function equal to y on [-n, n] and extended by psi(y+2n) = -psi(y) has the absolutely convergent series psi(y) = (8n/pi^2) sum_{r>=0} (-1)^r sin(alpha_r y)/(2r+1)^2, alpha_r = (2r+1)pi/(2n). With y = j, |j| <= n, for each exponential e^{ij theta}:
U'(theta) = (4n/pi^2) sum_r (-1)^r (2r+1)^-2 [U(theta+alpha_r) - U(theta-alpha_r)]. The absolute values of the coefficients sum to (4n/pi^2) * 2 * pi^2/8 = n. So norm(U') <= n norm(U) in every translation invariant norm, in particular in L^1 over a period. For U odd, |U| and |U'| are even, so the inequality holds on [0,pi].

**Lemma 2 [proved].** t = x(1 - cos theta)/2, dt = (x/2) sin theta dtheta, so int_0^x P = (x/2) int_0^pi U, and U = P sin theta is odd of degree <= n+1. For a cell J = [a,b] containing theta_j,
int_{theta_j}^b |U - U(theta_j)| <= int_{theta_j}^b (b-s)|U'(s)| ds, and the same on the left; so the cell contributes at most (1/(2(n+1))) int_J |U'|. The sum is at most (1/2) int_0^pi |U|. The rest is as in the notes: U(theta_j) >= 0 since P(t_j) >= 0 and sin >= 0, Q >= (1/2) int|U|, int U >= Q - (1/2) int|U| >= 0. Farkas' lemma is used correctly (finite set of nodes, finite-dimensional space of polynomials).

**Grid [proved].** For x in group q (or x = 1, q = p) and S = {0} and the nodes of groups q-1, q below x: stages of these groups have order >= q-1; n+1 = q.
First gap: xi_{q-1} <= sigma_q xi_q <= sigma_q x, so sin(theta/2) <= sin(1/(2q)), theta <= 1/q. Other gaps: with theta(t) = 2 arcsin sqrt(t/x), theta'(t) = 1/sqrt(t(x-t)), and
d/dt [theta(t) - theta(rho t)] = t^(-1/2) [(x-t)^(-1/2) - rho^(1/2) (x - rho t)^(-1/2)] > 0 for 0 < t < x. So the gap is at most its value at t = x, pi - theta(rho x) = 2 arccos sqrt(rho) = 1/(2q) for rho = rho_q; larger ratios give smaller gaps. This holds for every x, not only for x = xi_q, and it includes the last step to x. theta = 0 is a node.
**Count [proved].** -log cos u >= u^2/2; -log(sin v / v) <= v^2/5 for v <= 1, from sin v/v >= 1 - v^2/6. So K(m) <= 32 m^2 (log 2m + 1/(20 m^2)) + 1 = 32 m^2 log(2m) + 2.6. Then sum m^2 <= (p+1)^3/3 and 1 + 3(p-1) <= 3p.
*Tests [numerical]* (`theorem2_test.py`): N = 180, 697, 1763, 3606 for p = 2..5; N(p) <= bound for p <= 20000 (largest quotient 0.97); the complete methods with 180, 697, 1763 stages were built by linear programming: entries >= 0, residuals up to order p at rounding level, order p+1 fails.
The numbers 2, 3, 7, 15, 46, 139 of the construction without sharing are correct.

## 3. Theorem 3

**Zeros of Legendre polynomials [proved; also quoted, E5].** Let phi_1 < ... < phi_k be the zeros of P_k(cos phi), h = pi/(k+1/2). Then (i-1/2)h < phi_i < ih, 1 <= i <= k.
Proof. u = sqrt(sin phi) P_k(cos phi) satisfies u'' + ((k+1/2)^2 + 1/(4 sin^2 phi)) u = 0. Compare with sin((k+1/2)(phi - phi_0)), whose equation has the smaller coefficient (k+1/2)^2. Sturm's theorem: between two zeros of the sine there is a zero of u. With phi_0 = phi_i: phi_{i+1} - phi_i < h. With phi_0 = 0: phi_1 < h; the boundary term u's - us' (s the sine) at 0 vanishes because u = O(phi^(1/2)), u' = O(phi^(-1/2)), s = O(phi). So phi_i < ih. By symmetry phi_i = pi - phi_{k+1-i} > (k+1/2)h - (k+1-i)h = (i-1/2)h. QED

**Steps 1-5 [proved].** Put the output at distance -1.
1. (A c^{i-1} - c^i/i)^2 under bA^l involves trees with l + 1 + 2i <= L + 1 + 2m <= p vertices, its exact value is 0, and (bA^l)_j > 0 for dist(j) = l. So the row is exact to degree m-1 >= 2k-2. Correct.
2. deg P = 2 + 2(k-2) = 2k-2, the k-point Gauss formula is exact to degree 2k-1, P > 0 outside the closed interval except at the other xi_j. Correct, also for nodes larger than x.
3. xi_1 > x sin^2(h/4) >= x (h/(2 pi))^2 > x h^2/40 by sin y >= 2y/pi; xi_2 < x sin^2 h < x h^2. Correct.
4. If x - tau > x h^2, then xi_{k-1} = x cos^2(phi_2/2) > x(1 - sin^2 h) > tau, so an index i <= k-1 with xi_i >= tau exists. For the least one, the angle of x' is < (i+1)h and that of tau is > (i-3/2)h (or >= 0 if i = 1, difference < 2h). So the difference is < 2.5h. With psi = pi - theta: x' - tau = x sin((psi_tau+psi')/2) sin((psi_tau-psi')/2) <= x * delta * 1.25h, and delta = 2 arcsin sqrt((x-tau)/x) <= pi sqrt((x-tau)/x). The constant is 1.25 pi = 3.93 < 4. (Numerically 1.92 for k <= 300.)
 E' <= 4h sqrt(E(1+E)). From E <= 1/h: E <= 4 sqrt(1+h) <= 5; E <= 4h sqrt(30) < 22h; if 22h <= 5/4, E' <= 6h sqrt(E). Then log(E/(36h^2)) is halved in each step, so E <= 72h^2 after ceil(log2 log2(22/(36h))) further steps. First alternative: E <= h^2(1+E), so E <= 2h^2. If x' = tau, stop. Every step raises the distance by at most 1. Correct.
5. Start: E = z_j/tau_i - 1 <= 1/(2h). For one j the intervals are disjoint because 72 < 73. All points for j lie in [2h z_j, (1+72h^2) z_j/2], and z_{j+1}(1+72h^2)/2 < h^2 z_j < 2h z_j, so different j are separated, also j and j+2 etc. Number of i: floor(log(1/(4h))/log(1+73h^2)) + 1 >= log(1/(4h))/(73h^2).
 Distance budget: z_j is at distance <= j-1, the rows used are at distance <= j-1+J_0-1 <= L-3 for j <= L-J_0-1. The budget is kept with room to spare. Different nodes are different stages. Correct.
**Explicit form [proved].** All conditions on h hold for h <= 1/18, that is, for p >= 453. With J_0 = 2 + ceil(log2 log2(22/(36h))):
 s_+(p) >= (L - J_0) (floor(log(1/(4h))/log(1+73h^2)) + 1). The constant tends to 1/(9344 pi^2) = 1.08e-5; the quotient bound/(p^3 log p) is 3.7e-6 at p = 1000 (bound 25740) and 5.4e-6 at p = 10^4.
*Tests [numerical]* (`theorem3_test.py`): steps 3 and 4 for all k <= 300; step 2 by linear programming for k = 3, 4, 6 with nodes in [0, 1.5], infeasible, and feasible if the gap is shortened by 5 percent at both ends (control).

## 4a. Section 3: order 5

**Derivation [proved].** b(d*d) = 0 is a combination of conditions with at most 5 vertices, so d = 0 where b > 0. With this, the 17 conditions are equivalent to: five quadrature conditions; d_3 = d_5 = d_7 = 0; be = bce = 0 (from bAc^2, bcAc^2); bg = bcg = 0 (from bAAc, bcAAc); uc^3 = 1/20; u(cd) = 0; ue = 0; ug = 0 (from bAAc^2 and bAAAc).
For distinct nonzero c_3, c_5, c_7 the two equations be = bce = 0 have a one-dimensional solution space, which contains psi(c) since int psi = int t psi = 0 and the formula has degree 4; psi(c) != 0 since psi has only two nonzero zeros. Finally u psi(c) = 1/20 - (6/5)(1/12) + (3/10)(1/6) = 0, so ue = 0 is equivalent to u(e - lambda psi(c)) = 0, and the same for g. c_7 = (12 - 15S + 20P)/(15 - 20S + 30P), S = c_3+c_5, P = c_3 c_5. Unknowns minus equations: row 5: 3 - 3; row 7 with a_76(d_6, e_6, g_6): 8 - 7; row 6: 4 - 3.
**Computed exactly** (`order5_check.py`): both rational methods satisfy the 17 conditions and all reduced equations, and violate all 20 conditions of order 6. Own solution of the linear steps reproduces both tableaux; all determinants are nonzero there.

## 4b. Section 6: gamma

**Definition (quoted; paper read: Sections 1, 2, 5, 6).** Definition 1: gamma(A,b) = sup{delta >= 0: P_i(xi) >= 0 for 0 <= i <= m and all xi in [0,delta]^(m(m+1)/2)}, m stages, P_i from (12) and (14), the variables xi_{k-l}^j being independent. It uses only the polynomials of the new solution, not those of the stages, and A, b but not c.
**Divisors [proved].** A monomial of P_i is a chain i_0 > i_1 > ... with cells; each stage but the last passes to the next one in the same cell ("stay", sign -) or the next cell ("move"), the last one also stays or moves. The cells fix all steps but the last, and i fixes the last one. So each monomial occurs once, with coefficient +-b_{i0} a_{i0 i1} ... .
A negative monomial has a stay. Take a cell with a stay. If it holds two or more stages, remove one that is not i_0; if it holds one, this is the last stage of the chain and it stays; remove it (if it is i_0, the divisor is 1, in P_0). The number of moves is the same, the number of stays drops by one, and the coefficient is positive because all a_ij > 0.
**Lower bound.** If C_m is split into parts f(m,n) over divisors n, P >= sum_n xi^n (C_n - delta sum_m f(m,n)) on [0,delta]^N.

**Results [computed exactly]** (`gamma_own.py`, `gamma_more.py`; polynomials expanded directly from (12), without chains; 28 variables, P_0..P_7, 1641 monomials):

| method | lower bound, equal parts | lower bound, parts from a linear program, then exact | upper bound (exact sign at a vertex) |
|---|---|---|---|
| `s7_p5_positive_rational.txt` | **3886468/25572179 = 0.15198...**, as in the notes | gamma > 0.3199 | P_2 < 0 at delta = 0.384 |
| `nonconfluent.txt` (here; c_2 = 29/100, other nodes and parameters unchanged) | 761797286624/3711190751383 > 0.2052 | gamma > 0.385 | P_4 < 0 at delta = 0.495 |

Controls: P_3 of RK4 agrees with the polynomial printed in the proof of Proposition 8 of the paper, and the program stops at the monomial used there. For `s7_p5_rational.txt`, P_2 restricted to xi^7_k, xi^6_k, xi^5_{k-1} is the single term -155/5544, so gamma = 0 as stated. Proposition 1 gives the weaker upper bound gamma <= R(phi) = 1.23 (numerical).
The paper also asks for nonnegative stage values. The polynomials of all stages of `s7_p5_positive_rational.txt` are nonnegative on [0, 0.654]^N, so the stages give no further restriction below gamma.

**Confluence (c_2 = c_5 = 3/10).**
- Definition 1 and Theorem 1 (the new solution stays in the interval of the initial data if 0 <= dt q_k/dx <= gamma) have no assumption on c. So the positive result holds for this method as it stands.
- Theorem 2 and Corollary 1 (the restriction is sharp, with q = q(t)) assume distinct nodes: with c_2 = c_5, a function q(t) gives xi^2 = xi^5. So they do not apply to this method; sharpness with q = q(u,t) would need a construction as in their Proposition 8. They do apply to `nonconfluent.txt`.
- Theorem 3 (a negative coefficient implies gamma = 0) also assumes distinct nodes, for the construction of q(t). **The conclusion gamma = 0 in the sense of Definition 1 does not need it [proved]:** follow a path of nonzero coefficients from the output to a negative one (it exists for DJ-irreducible methods) and stop at the first negative coefficient. Let only xi^{i_0}_k, xi^{i_1}_{k-1}, ..., xi^{i_r}_{k-r} be nonzero. Then P_{r+1} needs r+1 moves, so it is the single term b_{i_0} a_{i_0 i_1} ... a_{i_{r-1} i_r} times the variables, which is negative. With their Proposition 6 (RK4 is the only nonnegative ERK(4,4) method) and Proposition 8 this gives gamma = 0 for every ERK(4,4) method, confluent or not.

**What is new compared with the paper.** The paper defines gamma, has gamma > 0 for methods of order 2 and 3, gamma = 0 for all nonconfluent ERK(4,4) methods (Proposition 7) and for the classical RK4 (Proposition 8), and says that ERK(5,7) methods with nonnegative tableau were constructed but that their polynomials were "practically unmanageable". It has no example of order 5 with gamma > 0 and no statement that such methods do or do not exist. So the existence of 7-stage nonnegative methods of order 5 is not new; an order-5 method with proved gamma > 0 is new relative to this paper. I made no wider literature search.

## Not checked

Sections 7 and 8 (searches), the numerical remarks in Section 2 (`grid_test.py`, 0.12 p^3 log p), chain methods, the lower bounds quoted from `../../nonneg/structure/`.

## Commands (in this directory; each under 10 seconds; output in the `.log` files)

`M=../../nonneg/construct`
- `python3 certify_own.py 6 $M/methods/s10_p6_certified.txt $M/data/s10_p6_start.jsonl`; the same with 7 and `s14_p7`, 8 and `s20_p8`
- `python3 lemma4_test.py`, `python3 second_derivative.py`, `python3 theorem2_test.py`, `python3 theorem3_test.py`
- `python3 order5_check.py` (also writes `nonconfluent.txt`)
- `python3 gamma_own.py RK4 $M/methods/s7_p5_rational.txt $M/methods/s7_p5_positive_rational.txt nonconfluent.txt`, `python3 gamma_more.py`
- `rk.py`: trees, reduced equations, derivatives
