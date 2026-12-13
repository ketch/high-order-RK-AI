# Notes: check B of ChatGPT's round 7, ordinary II-beta / II-beta (order 14, 24 stages)

Checker B (independent recomputation), 2026-12-13. Verdicts: `CHECK.md`. This file: method, results with labels,
reproduction, what is open.

Inputs (read only): `cgpt/order14-24/bb/round7/README.md` (SHA-256 20dba596...), `boundary.json` (75732e8b...),
the pilot files `points-1000003.json` (3eb504ab...), `points-1000033.json` (743dacc0...), `char-1000003.npy`
(2a3966d9...), `char-1000033.npy` (60e3d8da...), identical on the laptop (`/tmp/rk7`, `SHA256SUMS`) and on the
workstation (`rk_o14_round6_iib/work`). No code of ChatGPT was run or imported. Our code: `code/`.

Notation. k opening parameter, X opening node (unit scale), D double node, T simple node, c scale, s, beta the
local constants; n_1..n_6 the normalized opening moments (m_j(f) = B(Jf, t^j) = c^j n_j), theta = n_0 = m_0(f);
E = (D_y + 1)(D_z f + s f) - beta f the local-identity residual (y = 1 - cD, z = 1 - cT); rho_j = m_j(E)/c^j the
regular rows; tau = det(tr(LS) I - tr(S) L) the reflected trace; p = 1,000,003 unless stated.

## Common code

- `code/core.jl`, `code/iibtest.jl`: our round-5/6 checker code (pairing, K, D_z, six-moment inverse, local
  identity, reflected plane, L, S, tau; II-beta opening tests), copied unchanged from
  `realization/checks/cgpt_o14_round6_b/code/`.
- `code/iib7.jl`: II-beta source moments from the opening definition (main README Section 3 [Q]):
  N((t-X) t^i) = lam (k^i - k^3 phi), i = 1..5, phi = 6k^2 - 15k + 10, and 4n_6 - (9+6k)n_5 + (5+15k)n_4 -
  10k n_3 = 0; n = (L b) a - (L a) b. This is k(k-1) times the README's primitive formula (our code never uses
  the README formula). Also rows 4-6 solved for (T, s, beta), the 7x7 Jacobian by dual numbers, and the r, q test
  on a whole residue algebra (unit X^3 coefficient of r and unit norm of q mod r, i.e. no common root on any
  factor).
- `code/dual.jl` (dual numbers), `code/ps.jl` (truncated Laurent series in c over a residue algebra or number
  field, with precision tracking; inversion only of series whose leading coefficient is a unit, so every reported
  valuation holds on every factor).
- `code/d2_derive.py` (SymPy, log `logs/d2_derive.log`): own derivation. [X] rho_j = m_j(E)/c^j is a polynomial
  in c (degree 7, 6, 0, 0, 0, 0 for j = 1..6) and equals exactly the README's recurrence
  j D r_{j-1} - (j+1) r_j - beta n_j with r_0 = cT Jf(1) + (s-2) theta + (1-cT) f_1/56, r_j = jT n_{j-1} +
  (s-2-j) n_j; m_j(u) = c^j r_j. At c = 0: rho_1 = -n_1 (beta + 2s - 6) and rho_2..rho_6 are the general rows
  with theta = 0. The c-derivative of rho at c = 0 vanishes when n_1 = 0, and the second derivative vanishes when
  n_1 = n_2 = 0. Scaled identities: B(a, t^k) = k B(Ja, t^(k-1)); for g = t^j, H(g, a) = j(j-1) c^(j-2) v_(j-2)
  (j >= 2), H(t, a) = Ja(1) - a_1/56 (O(c)), T(g, a) = j^2 c^(j-1) v_(j-1), with v = n for a = f and v = r for
  a = u; theta = 54c n_1 - 675c^2 n_2 + 3300c^3 n_3 - 7425c^4 n_4 + 7722c^5 n_5 - 3003c^6 n_6.

## Task 1: the 13,829-point layer

`code/t1_layer.jl` on the workstation (logs `logs/ws/t1_layer_1000003.log`, `..._1000033.log`; 6 min, 1.0 GB
each). Work in A = F_p[k]/h, deg h = 13,829, with X, D, c from the points file (coordinate order X, D, c as in
`round6/iib/fit.py`).

- [X] h is squarefree, so A is a product of fields.
- [X] With (T, s, beta) from rows 4-6 (affine pivot a unit), the residual polynomial E vanishes identically in
  A[t] (all eight coefficients zero): the source equations hold on every factor.
- [X] tau = 0 in A; reflected-plane membership holds; kernel pivot columns (5, 6).
- [X] Units in A: k, k-1, X, delta, D, T, c, D-T, D-X, T-X, n_6, L a, L b (= n_1 in our normalization), the
  affine pivot, f_1, u_1, the 4x4 kernel pivot minor, det H, tr S.
- [X] Jacobian criterion: the 7x7 Jacobian of (E_1, ..., E_6, tau) (coefficients of t^1..t^6 of E) in
  (k, X, D, T, s, beta, c), computed exactly by dual numbers over A, has unit determinant (Gaussian elimination
  with unit pivots). This replaces ChatGPT's modulo-h^2 tangent step by a direct computation of the full
  Jacobian, including the k-direction. With h squarefree, each of the 13,829 geometric points is a simple zero
  of a square system with p-integral coefficients, so it lifts uniquely (Hensel) to a simple zero in
  characteristic 0, where tau restricted to the (smooth) curve has a simple zero [P]; distinct residues give
  distinct points.
- [X] Both eigenline assignments: w = tr(LS)/tr(S) satisfies the characteristic polynomial of L; the two
  eigenvalues differ by a unit; the eigenvector (M_21, -M_11) of L - mu I is nonzero on every factor (M_21 a unit);
  for both assignments r has a unit X^3 coefficient and the norm of q modulo r is a unit: r and q have no common
  root on any factor, so the II-beta opening is excluded. Since r is monic after division by a unit, any
  characteristic-0 opening node would be integral and reduce to a common root, so this exclusion holds for the
  lifted points [P].
- [X] Deletion control: without the opening test, the assignment w = tr(LS)/tr(S) passes the plane membership,
  all twelve joint moments and the opposite scalar rows; the other assignment passes the twelve joint moments and
  fails the opposite scalar rows.
- [X] Negative controls: X + 1, D + 1 or c + 1 (one coordinate perturbed) gives six nonzero coefficients of E.
- [X] Positive controls: five planted II-beta openings over F_p have norm(q mod r) = 0 and survive our full
  II-beta test (`iibtest.jl`); dual-number unit test.
- [X] At the one F_p-rational root of h (k = 171228 at p = 1,000,003; k = 125428 at p = 1,000,033) our full
  II-beta opening test (minors in (c, Y), both cases) also excludes both assignments.
- The same results hold for the second point file (p = 1,000,033), which round 7 does not use.

## Task 2: boundary contributions

### Scale zero: arcs and orders

`code/t2_boundary.jl` (log `logs/ws/t2_boundary.log`, 33 s, 0.8 GB), `code/t2_extra.jl` (`logs/ws/t2_extra.log`),
`code/t2_third_xk.jl` (`logs/ws/t2_third_xk.log`). For each group: the residue algebra F_p[w]/h from
`boundary.json` (parameter w = k, k, k + D, D + 5X + 95k), the regular rows rho_j via the recurrence (identical to
m_j(E)/c^j by `d2_derive.py`), the 6x6 Jacobian of rho at c = 0 in (k, X, D, T, s, beta) by dual numbers, the
formal arc by Newton iteration in c (precision 24), tau along the arc twice: (a) with the unscaled code
(`core.jl`, Laurent series), (b) with our scaled computation in the basis e_j = c^(-b_j) t^j using only pivots
that are units at c = 0, giving tau = c^2 tauhat; consistency tau - c^2 tauhat = 0 to precision.

| Group | Points (deg h) | rho = 0 at c = 0 | 6x6 Jacobian | first variation | b | (a) val tau [M] | (b) tauhat(0) | Order |
|---|---:|---|---|---|---|---:|---|---:|
| n_1 != 0 (zero0) | 110 | yes | unit | c^1 | (1,2,3,4,5,6) | 2, unit | unit | 2 |
| n_1 = 0, n_2 != 0 (zero1) | 80 | yes | unit | c^2 | (3,2,3,4,5,6) | 2, unit | unit | 2 |
| s = 0 (zero2) | 12 | yes | unit | c^1 | (1,2,3,4,5,6) | 2, unit | unit | 2 |
| n_1 = n_2 = 0 (third) | 24 | yes | unit | c^3 | (4,5,3,4,5,6) | 2, unit | unit | 2 |
| cubic 10k^3-7k^2+7k-1, s = 7 | 3 | yes [X over Q] | nonzero | c^1 | - | 2 [X over Q] | det Hhat(0) = 0 | 2 |
| cubic 6k^3-9k^2-3k+1, s = 9 | 3 | yes [X over Q] | nonzero | c^1 | - | 3 [X over Q] | det Hhat(0) = 0 | 3 |

- Guards at c = 0 (all groups): k, k-1, X, delta, D, T, D-X, n_6, L a, the affine pivot are units; D - T is a
  unit except for the cubics (D = T = 1/2); T - X is a unit except at 2 of the 24 points of the third group, where
  T - X has order exactly 3 along the arc (unit coefficient); X - k is a unit except at 2 other points of the third
  group, where X - k has order 3 along the arc. Case data as stated: zero0, zero2 and the cubics have
  beta + 2s - 6 = 0 with n_1 a unit; zero1 has n_1 = 0, beta + 3s - 12 = 0, n_2 a unit; third has n_1 = n_2 = 0,
  beta + 4s - 20 = 0, n_3 a unit; zero2 has s = 0.
- k-supports [M]: zero0 and zero1 have k-supports of degree 110 and 80; zero2's k-support is the sextic
  360k^6 - 918k^5 + 585k^4 + 66k^3 - 9k^2 - 6k + 1 (two points per k); third's is (2k-1)(3k^2-3k-1). The supports
  of the groups and both cubics are pairwise coprime modulo p, and each parameter separates its points (h
  squarefree). The 13,829 layer has c a unit, the boundary points c = 0.
- The cubics modulo p (`t2_extra.log`): squarefree, unit Jacobian, valuations 2 and 3 as over Q.

Why the orders are characteristic-0 statements [P, our argument]. (i) The arcs: the 6x6 Jacobian is a unit at
c = 0, so each residue point lifts to a characteristic-0 point and a unique arc in W[[c]] (W the unramified
extension), reducing to our modular arc; c is a local parameter of a smooth branch. (ii) Lower bound: in the
basis e_j = c^(-b_j) t^j all kernel rows and the rows of c^2 H and c T are polynomials in c and the arc
coordinates times c^(j - b_j) (identities in `d2_derive.py`). For b_j = j no negative power occurs. For zero1
(b_1 = 3) the entries with negative powers are c^(-2) n_1, c^(-2) theta, c^(-2) r_0, c^(-2) r_1 and
c^(-1)(Ja(1) - a_1/56); they are regular in characteristic 0 because the arc has V = V_0 + O(c^2) (the c-derivative
of rho vanishes at n_1 = 0, `d2_derive.py`, and the Jacobian is invertible), so n_1 = O(c^2), f = O(c^2), u = O(c^2).
For the third group (b_1 = 4, b_2 = 5) the same argument with the vanishing second derivative gives V = V_0 + O(c^3),
n_1, n_2, theta, r_0, r_1, r_2, f, u = O(c^3). The shifts in the S formula are nonnegative for all three b. With
the kernel pivot minor and det Hhat units at c = 0, L = c Lhat and S are regular, so tau = c^2 tauhat with tauhat
in W[[c]]: order >= 2. (iii) tauhat(0) is a unit modulo p, hence a unit in W: order exactly 2. (iv) The cubics are
computed exactly over Q[k]/(cubic) (Laurent series with exact coefficients): orders 2 and 3 [X].

Totals [X arithmetic]: 110*2 + 80*2 + 12*2 + 3*2 + 3*3 = 419 on 208 branches; plus 24*2 = 48 gives 467.

### Scale zero: the residue systems, independently (msolve)

`code/gen_msolve.py` writes the c = 0 systems in the unknowns (k, X, D, T, s) over F_p (beta eliminated by the
case equation; fully expanded, coefficients reduced modulo p, no parentheses), with a saturation variable z:
case A (n_1 != 0, beta = 6 - 2s, rows 2-6), case B (n_1 = 0, beta = 12 - 3s, n_1 and rows 3-6), case C
(n_1 = n_2 = 0, beta = 20 - 4s, n_1, n_2 and rows 4-6). msolve (current-source build) under a 24 GB cap; each run
under 6 s and 1.3 GB. Outputs `logs/ws/msolve/`.

| Case | Saturation z * (...) = 1 | Result [M] |
|---|---|---|
| A | k(k-1) X D T n_1 n_6 | positive dimension |
| A | ... times affine pivot and delta ("p") | positive dimension |
| A | ... times (X - k) ("q") | zero-dimensional, degree 128 |
| B | k(k-1) X D T n_2 n_6 (with or without pivot, delta, X-k, D-T) | degree 80; k separating |
| C | k(k-1) X D T n_3 n_6 pivot delta ("p") | degree 27 |
| C | ... times (D - T) ("r") | degree 24 |

Identification [M, our argument]: every point of the relevant groups satisfies the case equations and all the
saturating factors are units there (`t2_extra.log`), each point is a simple zero (unit Jacobian; eliminating beta
by the case equation and adding z preserve simplicity) and the points are distinct. So they contribute exactly
their number to the degree, and the degree leaves no room for other points:
- case A ("q"): 128 = 110 (zero0) + 12 (zero2) + 3 + 3 (cubics), so the saturated case-A system consists exactly of
  these points;
- case B: 80 = zero1; moreover the eliminating polynomial in k equals zero1's k-support coefficient for
  coefficient;
- case C ("r"): 24 = third. (With (X - k) instead of (D - T) the degree is also 24, but two of the third group's
  points have X = k, so that set is a different one; the 27 of variant "p" are the 24 plus three points with D = T.)

The positive-dimensional part of case A [X, `code/xk_component.py`, `logs/xk_component.log`]: slicing with msolve
showed solutions only over finitely many (k, X) with X = T = k and D free; exactly over Q: for k a root of
6k^2 - 15k + 10 (that is phi = 0), X = T = k, s = 3, beta = 0, all five rows 2-6 at c = 0 vanish for every D, and
n_1, n_6 are nonzero there. So the scale-zero system has a line of solutions over each root of 6k^2 - 15k + 10, one
of the fibres to which the fitted pattern assigns 42 unexplained zeros. Round 7 does not mention this component; it
does not affect the 419 and 467 (which are lower bounds from simple points), but it is likely relevant for the
unexplained 42 + 42 [H].

### Infinite scale: centres only

`code/t2_infinity_centres.py` (SymPy, `logs/t2_infinity_centres.log`) [X]:
- the four (p, q) groups: P(k) irreducible over Q; with s = p+q+3, beta = -(p+1)(q+1) the diagonal coefficient
  (j+1)(j+2-s) - beta equals (j-p)(j-q); with the stated X(k), the two other high moments vanish modulo P and n_p,
  n_q do not;
- X = 0 at k = 5/3 and 3/2: n_j is divisible by X^min(2, j-1) and only A_5 (k = 5/3), only A_4 (k = 3/2) vanishes;
- k = 3/2, X = 2: L a = L b = 0 (the primitive formula vanishes) and the stated central moments
  (13/8, 3/4, 0, 0, 9/4, 81/8) satisfy n_{i+1} - 2 n_i = (4/3) F_i (one common lam) and L n = 0.

Not done: the formal arcs at infinite scale (the ramified parametrizations, the quartics in d, the branch counts
1, 1, 2, 2 per root, 12 per fibre at X = 0, and 2 at X = 2) and the orders of tau (1, 2, 4, 4, 2, 4). So the
infinite-scale total 88 = 2 + 6 + 16 + 8 + 48 + 8 is checked only as arithmetic and for consistency with the
fitted zero-section multiplicities (task 3) [M], not independently.

## Task 3: the fitted zero section

`code/npy2bin.py`, `code/t3_fitted.jl` (logs `logs/ws/t3_fitted_*.log`, 6 s, 0.6 GB each) [M at each prime]:
- both arrays: 325 x 14,758, maximal base degree e = 14,757, gcd of all 325 rows 1, gcd(row 0, row 324) = k^28,
  deg row 0 = 14,721, so 36 at k = infinity;
- row 0 is divisible by h exactly once and then, each exactly (no further common factor), by: sextic^4, (10k^3 -
  7k^2 + 7k - 1)^2, (6k^3 - 9k^2 - 3k + 1)^3, ((2k-1)(3k^2-3k-1))^16, (6k^2 - 7k - 6)^1, (22k^3 - 23k^2 - 11k - 13)^2,
  (18k^2 - 17k - 17)^8, (3k - 5)^32, (2k - 3)^32: degree 175;
- p = 1,000,003: then by the squares of the degree-110 and degree-80 residue supports of `boundary.json` (exactly
  twice each); the remainder of degree 337 is exactly k^140 (k-1)^104 (k-2)^9 (6k^2-15k+10)^42 times a constant;
- p = 1,000,033: the remainder of degree 717 has squarefree decomposition {2: 190, 9: 1, 42: 2, 104: 1, 140: 1};
  removing k^140 (k-1)^104 (k-2)^9 (6k^2-15k+10)^42 leaves Q^2 with Q squarefree of degree 190, coprime to h.
- Totals: 13,829 + 175 + 380 + 337 = 14,721, plus 36 = 14,757, at both primes.

These multiplicities agree with every stated boundary contribution over a rational k-value (scale zero and infinite
scale), which is a consistency check of the 88 [M], not a proof.

## Reproduction

Workstation, Julia 1.10 with Nemo 0.57.2 (environment `env/` copied from our round-6 check), msolve current-source
build, Python 3 with SymPy 1.12 and NumPy. In a work folder with `code/`, `data/`:

    python3 code/json2txt.py POINTS.json data/points-P.txt          # also for boundary.json -> data/boundary.txt
    julia --project=env code/t1_layer.jl data/points-1000003.txt 10
    julia --project=env code/t2_boundary.jl data/boundary.txt 24 all 14
    julia --project=env code/t2_extra.jl data/boundary.txt 20 none msolve/scalezero_Bq.out
    julia --project=env code/t2_third_xk.jl data/boundary.txt 10 none
    python3 code/gen_msolve.py msolve [p|q|r]; msolve -t 1 -f msolve/scalezero_Xv.ms -o ...
    python3 code/npy2bin.py char-P.npy data/char-P.bin
    julia --project=env code/t3_fitted.jl P data/char-P.bin data/points-P.txt [data/boundary.txt]

Laptop: `python3 code/d2_derive.py`, `python3 code/t2_infinity_centres.py`, `python3 code/xk_component.py`
(each under 10 s). `SUBALG=1` makes `t1_layer.jl` use only the factors of h of degree <= 2 (quick test).
All jobs single-threaded with a memory cap (16 GB Julia, 24 GB msolve); none came near it.

## Open

- Infinite-scale arcs and orders (88) not reproduced; see above.
- That each scale-zero branch lies on the moving component (README "At each lift ...") is quoted, not checked; we
  checked only the guards at c = 0.
- The upper bound 14,757 (degree.md) is not addressed by this check.
