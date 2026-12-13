# Task E (quoted inputs Q23, Q24 of the order-14 / 24-stage proof): notes

Date: 2026-12-13. One checker. Verdicts: `CHECK.md`. This file gives the argument, the computations and how to
reproduce them.

Labels: [P] proved here by hand, [X] exact computation (over Q, over Z, or over a prime field used inside a proved
inequality), [M] modulo a prime as evidence only, [Q] quoted (location given), [R] rerun of someone else's program.

Notation (as in `realization/one_more/order14_24_branches/NOTES.md`, "Branch 1: exact chain completed"):
x = (Y, c, b); W, D, E = lines `W`, `Ds`, `Es` of `b1/b1_polys.txt`; R1 = `R1_Q.txt` (Res_X(D_Y(X), Delta));
I' = <W, D, E, R1> in Q[Y,c,b]; Gr = the author's reduced basis of I' (96 elements, `b1_Ip_redGB.txt`);
G = the author's homogeneous basis (776 elements); S0 = G at h = 1; e = `b1/b1_e.txt`; m = c Y (Y-c) lc_Y(D).
Z_(p) = rationals with denominator prime to p. For a polynomial f and a variable v, deg_v f is its degree over Z.

## Part 1 (Q23): dim Q[x]/I' <= 510 without the homogeneous basis G

### 1.1 Why not redo step (1) as written

Step (1) of the author's chain proves J = <G> for the homogenized ideal J by a Hilbert-function comparison with a
basis modulo p, plus Singular's `std(G)` over Q (29.4 h) and `reduce(J, G)`. The obstruction found by check A
((b) 4 of `o14_branch1_a/CHECK.md`) is that the top-degree forms of W, D, E, R1 all vanish on the lines b = 0 and
c = 0 at infinity, so <homog(F) mod p> has a curve at infinity and its Hilbert function grows linearly. I confirmed
the structure [X]: the top forms are the monomials b^21 c^21 (W), Y^3 c^6 b^9 (D), and multiples of Y^2 c^4 b^4 (E)
and Y^12 c^34 b^44 (R1) (`code/newton.py`). For every positive weight vector the initial forms of W and D are the
same monomials, so no weighted homogenization removes the problem either.

Instead of the homogeneous J, I compare Q with F_p through a finite Z_(p)-algebra, after controlling the two ways in
which points can escape to infinity under reduction modulo p: b or c unbounded, and Y unbounded.

### 1.2 The argument [P]

Fix a prime p. Let r = det Syl_Y(D, R1; 3, 18) be the Sylvester determinant in Y with formal degrees 3 and 18
(the true Y-degrees of D and R1), and let

    u_b = det Syl_c(W, r; 21, 228) in Z[b],     u_c = det Syl_b(W, r; 21, 258) in Z[c].

(The formal degrees 228 = bound for deg_c r and 258 = bound for deg_b r are justified in 1.3 (a).)

Let Z be the closed subscheme of P^1_Y x A^2_{c,b} over Z_(p) defined by W and the Y-homogenizations
D^h = Y0^3 D(Y1/Y0), E^h, R1^h (homogenized with their Y-degrees 3, 3, 18 over Z). Its two charts are
Y0 = 1, with coordinate ring A = Z_(p)[Y,c,b]/<W, D, E, R1>, and Y1 = 1 (z = Y0), with ring
Z_(p)[z,c,b]/<W, Dz, Ez, R1z>, where Dz = z^3 D(1/z), Ez = z^3 E(1/z), R1z = z^18 R1(1/z).

1. u_b and u_c vanish on Z (in both charts). For binary forms f, g of degrees m, n, Res(f, g) times every monomial
   of degree m+n-1 in (Y0, Y1) lies in the ideal (f, g) (adjugate of the Sylvester matrix); taking the monomials
   Y0^20 and Y1^20 gives r in <D, R1> and r in <Dz, R1z> with integer cofactors. The univariate Sylvester identity
   (valid for formal degrees at least the true ones) gives u_b, u_c in <W, r>.
2. If u_b and u_c have leading coefficients prime to p, then S' = Spec Z_(p)[b,c]/(u_b, u_c) is finite (free) over
   Z_(p), Z is closed in P^1 x S', hence Z -> Spec Z_(p) is proper.
3. If the special fibre Z_{F_p} is finite, so is the generic fibre Z_Q: a whole P^1 in Z_Q over a point (b0, c0)
   (all Y-coefficients of D, E, R1 vanishing there) would reduce, at a prime above p ((b0, c0) is integral by 2),
   to a P^1 in Z_{F_p}. Proper with finite fibres implies finite (EGA III 4.4.2; Stacks Project, Tag 02OG), so
   Z = Spec B with B a finite Z_(p)-algebra.
4. B = Z_(p)^s + (torsion), so dim_Q B (x) Q = s <= dim_{F_p} B/pB.
5. B (x) Q and B/pB are the coordinate rings of the finite schemes Z_Q and Z_{F_p}, i.e. the products of the local
   rings at their points. Points with Y finite lie in the chart Y0 = 1; points with Y = infinity are the points
   with z = 0 of the other chart. Hence

       dim Q[x]/I' + mult_Q(inf) = dim_Q B (x) Q <= dim_{F_p} B/pB = dim F_p[x]/<F mod p> + mult_p(inf),

   where mult(inf) is the sum of the local multiplicities at the points with Y = infinity.
6. Upper bound for mult_p(inf): if z^N lies in <Wz-chart generators mod p> + (z^(N+1)), then z^N(1 - z a) = 0 in
   every local ring at a point with z = 0, so z^N = 0 there, and mult_p(inf) = dim F_p[z,c,b]/(<W,Dz,Ez,R1z> + z^N).
7. Lower bound for mult_Q(inf): Q[z,c,b]/(<W,Dz,Ez,R1z> + z^N) is a quotient of the product of the local rings at
   the points with z = 0 (z is nilpotent there), so its dimension is <= mult_Q(inf). If a number field K and
   b(z), c(z) in K[z]/(z^N) with b(0) generating K satisfy W = Dz = Ez = R1z = 0 mod z^N, then the map
   Q[z,c,b] -> K[z]/(z^N) kills that ideal and is onto (its image contains z and maps onto K = K[z]/(z), so it is
   everything by induction on the z-adic filtration); hence mult_Q(inf) >= N [K:Q].

With the numbers of 1.3: dim F_p[x]/<F mod p> <= 510, mult_p(inf) <= 120, mult_Q(inf) >= 120, hence

    **dim Q[x]/I' <= 510.**

No luckiness of p is assumed anywhere; every step is either a proved inequality or an exact identity.

### 1.3 The computations (p = 1073741789; workstation; logs in `logs/`)

(a) [X] Degree bounds from the exact supports (`code/weights.jl`, `logs/weights.log`). Every term of a Sylvester
determinant with formal degrees m, n in v has weight at most n A + m B - m n w_v (A, B the maximal weights of the two
inputs). This gives deg_c r <= 228 (weights (Y,c,b) = (0,1,0)), deg_b r <= 258 ((-1,0,1)), deg_b u_b <= 5418
((-1,-1,1)), deg_c u_c <= 10206 ((0,1,0)).

(b) [X] u_b mod p by an own evaluation-interpolation code, no resultant routine (`code/ub_modp.jl`,
`logs/ub_modp.log`): r(b0, c0) as 21 x 21 Sylvester determinants at c0 = 0..228, interpolation in c, u_b(b0) as
249 x 249 Sylvester determinants at b0 = 0..5418, interpolation in b. Since determinants commute with specialization
and reduction, this is u_b reduced mod p. **The coefficient of b^5418 is 254935937, nonzero**; with (a), deg u_b = 5418
and its leading coefficient is prime to p. FLINT's resultant gives the same polynomial (up to sign).

(c) [X, given FLINT] u_c: the weighted bound 10206 is not attained (deg (u_c mod p) = 7396; the gap 2810 comes from
the zeros of lc_c(W) = (b-12)^3 (b-11)^6 (b-10)^7 (b-9)^4 (b-8), where c is unbounded on W = 0). The top coefficients
were therefore shown to vanish over Z by a Chinese-remainder argument (`code/uc_crt.jl`, `code/crt_check.py`,
`logs/uc_bound.log`, `logs/uc_crt_a.log`, `logs/uc_crt_b.log`, `logs/crt_check.log`): every coefficient of u_c is
bounded by H with log2 H <= 47177.9 (l1 norms are submultiplicative: ||r||_1 <= ||D||_1^18 ||R1||_1^3,
||u_c||_1 <= ||W||_1^258 ||r||_1^21); at 774 distinct primes q > 2^61 (sum of log2 q > log2 H + 1) the formal
degrees are attained mod q and u_c mod q has degree 7396. So the coefficients of c^k, k > 7396, are divisible by a
number larger than 2H and vanish. At p, the coefficient of c^7396 is 117090861, nonzero (own
evaluation-interpolation code `code/uc_modp.jl`, 6 min, `logs/weights.log` third part; FLINT gives the same
polynomial up to sign). So deg u_c = 7396 with leading
coefficient prime to p. The mod-q resultants rely on FLINT (`fmpz_mod_mpoly_resultant`), cross-checked against
own code at p only.

(d) [X] Special fibre, Y finite (`code/mk_lift.py` writes Singular scripts that compute a basis G_p of <F mod p> and
cofactors T with F T = G_p; `code/verify_modp.jl` rebuilds F from the input files with its own parser and checks
F T = G_p with Nemo, `logs/verify_p1.log`): 96 elements, the identity holds (29.4 million cofactor terms), and
<LM(G_p)> has exactly 510 standard monomials. Since G_p lies in <F mod p>, dim F_p[x]/<F mod p> <= 510. Singular
only proposes the certificate; nothing it reports is used.

(e) [X] Special fibre, Y = infinity (same programs): for <W, Dz, Ez, R1z, z^10> mod p, 45 elements with verified
cofactors and 120 standard monomials; and z^10 = (verified combination of W, Dz, Ez, R1z, z^11). So
mult_p(inf) <= 120 by 1.2 (6). [M] (`logs/explore4.log`) the dimensions with z^N are 12 N for N <= 8 and 120 for
N >= 12: twelve points (the reductions of the points below) of multiplicity 10.

(f) [X] Generic fibre, Y = infinity (`code/branch_Q.jl`, `logs/branchQ.log`). The points with Y = infinity are over
W = lc_Y(D) = lc_Y(E) = 0 (lc_Y(R1) = 19 c^2 lc_Y(D)^4 lc_Y(E)^2 by factoring, `logs/explore3.log`). A lex basis
(Groebner.jl, used only as a proposal) gives b in the roots of an irreducible degree-12 polynomial mu and
c = c0(b); in K = Q[beta]/(mu) it is checked exactly that W, lc_Y(D), lc_Y(E), lc_Y(R1) vanish at (beta, c0) and that
the Jacobian of (W, lc_Y D) in (b, c) is invertible there. Hensel lifting of (W, Dz) gives b(z), c(z) in
K[z]/(z^10), and then W, Dz, Ez, R1z are all zero mod z^10 (exact arithmetic in K). Hence
mult_Q(inf) >= 10 * 12 = 120. Control: with N = 11 the same lifting leaves R1z of z-order exactly 10
(`logs/weights.log`, second part), so the local algebra along the branch is K[z]/(z^10), as modulo p.

(g) Consequences, with check A's exact results [Q: `realization/checks/o14_branch1_a/CHECK.md` (a), (b)]: I' is
contained in <Gr> and Gr is a Groebner basis with dim Q[x]/<Gr> = 510, so with (1.2) **I' = <Gr>** [X, P];
every element of S0 lies in <Gr> (check A, phi(S0_i) = 0), hence **S0 lies in I'**; and e^2 m^6 lies in <Gr>
(check A, two evaluation orders; the author's python-flint run), hence in I'. Equality must hold throughout 1.2 (5):
dim Q[x]/I' = 510, mult_Q(inf) = 120, and B is torsion-free.

What this does not show: that G is a Groebner basis of the homogenized ideal J = <homog(W), ..., homog(R1)>
(equivalently S0 in I' via J). That statement is stronger than what the proof uses, and it is not needed once
I' = <Gr> is known.

### 1.4 Exploration that did not enter the proof
* `code/explore1.jl`: Res_Y(D, E) is divisible by W (as README Sec. 8 says), so it gives no eliminant.
* `code/explore2.jl`, `logs/explore2.log` [M]: with r_E = Res_Y(E, R1) the weighted bounds are not attained; with D
  the bounds 228, 258, 5418 are attained mod p (5418 is README Sec. 8's degree of H(b) = Res_c(P21, R)).
* `code/explore6.jl`: Groebner.jl's `groebner_with_change_matrix` on <F mod p> did not finish in 6 minutes (stopped);
  Singular's `lift` took 4.7 min and 5.0 GB.
* `code/explore7.jl`, `logs/explore7.log` [M]: compactifying c as well does not work, because at c = infinity the
  special fibre contains lines (Y free over the roots 8..12 of lc_c(W)); this is why u_c is needed.
* Tool note: Singular 4.4.1's `write(":w file", T)` for a matrix T wrote only part of the entries (a 3 x 1 test
  matrix gave one entry); `mk_lift.py` writes every entry with a loop.

## Part 2 (Q24): the seven orbits fail all eight opening tests at the opposite end

Third implementation, written from README Secs. 6-8 only (`code/opening_tests.py`, `code/run_q24.py`; pure Python,
arithmetic mod p; no code of the author or of check B was read or imported).

* [X] Orbits (`code/orbits_setup.jl`, `logs/orbits_setup.log`, Nemo): e(5) = e(6) = 0; e factors over Q into
  irreducible factors of degrees 1, 1, 3, 10, 12, 22, 48, each of multiplicity one. P_1(b,k) rebuilt from the 5 x 5
  middle-moment determinant (rows (a,d) = (0,1),(1,1),(0,2),(1,2),(0,3), entries B(t^a J^d f, t^j)), which factors
  as k^6 (b-10) (b-9)^2 P_1; P_1 has total degree 10, deg_k 10, leading coefficient 37102665600 in k, and **equals
  the author's P1 exactly**. For each factor a, Res_b(a, P_1) has a single irreducible factor of degree 10 deg a
  and multiplicity one besides constants, so the pairs (beta, kappa) of each factor form one Galois orbit (pairs are
  in bijection with the simple roots kappa; for linear a, P_1(beta,k) itself is irreducible).
* [X] Places (`logs/q24_main.log`): two per orbit at primes 20011-20071 (not used before: the author used
  1009-1031 and 3001-3023, check B 5003 and 5011): beta a simple root of the factor mod p (p not dividing its
  leading coefficient), kappa a simple root of P_1(beta,k) mod p, kappa != 0, 1 (p does not divide 37102665600);
  f_1 f_5 != 0 mod p. At all 14 places the six middle rows B(Jq, t^j), q in Q_2(f), have rank 4 mod p and the
  partner g0 is their kernel; [v, tv, Jv] (v = g0) has a nonzero 3 x 3 pivot minor, which defines pi.
* [X] Tests: for each of I/II x alpha/beta x F2/F4 the generators of README Sec. 6 (rank minors of
  [pi h, pi th, pi Jh (, pi J^2 q)], pi Jh = 0 (F4), the 2 x 2 minors of [pi h, pi th] and B(J^2 h, J F_phys) = 0
  (F2), the stage-seven equation (II)), homogenized to the prescribed multidegrees (2,1,1) for h, (2,1,0) for q,
  sums for minors, (5,3,0) for the stage-seven equation (the code asserts the bounds). **At every place, all eight
  tests have a Macaulay matrix of full column rank mod p**, at multidegrees (6) for I-alpha, (6,3) in (c,X) for
  I-beta and in (c,Y) for II-alpha, (7,4,3) for II-beta F2 and (7,3,3) for II-beta F4 (the first full-rank
  multidegree found in a search over multidegrees up to 6 above the generator degrees; check B reports (6), (6,3),
  (7,4,3), (6,3,4)). With the lifting argument of README Sec. 6
  [Q; re-derived in `o14_branch1_b/CHECK.md` Sec. 4] this excludes every orbit over its number field.
* Controls:
  - [M] Planted zero: for each of the 112 full-rank tests, shifting every generator so that a random point of
    (P^1)^3 is a common zero makes the same Macaulay matrix rank deficient (`logs/q24_main.log`).
  - [M] Actual zero: at p = 20023, with b = 4076 a root of the degree-10 factor and k = 13202 a root of P_1, the
    branch-1 system W = D = E = D_Y(X) = Delta = 0 has the F_p-point (c, Y, X) = (11163, 7681, 4750) in units of k.
    At the physical nodes (kc, kY, kX), all II-beta F2 generators of the endpoint end (v = f, without the pairing
    row) vanish, as README Sec. 8 requires; the other states have nonzero generators there (`logs/q24_control.log`).
  - [M] The endpoint end (v = f) with the F4 tests reproduces the split reported by the author and by check B:
    all four F4 tests excluded at b = 5 and at the orbits of degrees 12, 22, 48; not excluded: I-beta and II-beta at
    b = 6, II-alpha and II-beta at degree 3, II-beta at degree 10 (`logs/q24_control.log`). The endpoint-end F2
    tests were run without a pairing row (the README specifies the F2 row only for the opposite end), so they are
    weaker and are not compared.

## Reproduction

Workstation, folder `~/rk_o14_qi_E/` (inputs in `in/`: `b1_polys.txt`, `b1_e.txt`, `lcD.txt` copied from the author's
folder `rk_o14branches/`, `R1_Q.txt` from check A's folder; md5 of `b1_polys.txt` and `b1_e.txt` equal to the
repository copies). Julia 1.10 with Nemo 0.57 and Groebner 0.10 (environment copied from an existing project one),
Singular 4.4.1 (only to generate the mod-p certificates), python3. One core per job, memory capped.

```
julia weights.jl                         # degree bounds                         (seconds)
julia ub_modp.jl 1073741789              # own u_b mod p, lc nonzero            (2.7 min)
julia uc_crt.jl bound                    # log2 H                                (seconds)
julia uc_crt.jl primes 1 400; julia uc_crt.jl primes 401 774                    # (about 50 min each)
python3 crt_check.py uc_bound.log uc_crt_a.log uc_crt_b.log
julia uc_modp.jl 1073741789              # own u_c mod p (cross-check of FLINT)
python3 mk_lift.py 1073741789 ../lift; Singular lift_Y_1073741789.sing; Singular lift_Z_1073741789.sing
julia verify_modp.jl 1073741789 ../lift  # cofactor certificates, 510 and 120   (2 min, 3.2 GB)
julia branch_Q.jl 10; julia branch_Q.jl 11   # K[z]/(z^10)-point; control at 11  (30 s)
julia orbits_setup.jl                    # Q24: factors of e, P_1, orbits        (1 min)
python3 run_q24.py ../data 20000 2       # Q24: 14 places, 112 tests             (11 s)
python3 control_q24.py ../data 20000     # Q24: endpoint-end controls            (about 20 min)
```
(`control_q24.py` needs `b1_polys.txt` in the data folder.) The large certificate files (`lift_Y_*_T.txt`,
694 MB) stay on the workstation.
