# Second check of o14_qi_E, Part 1 (Q23: dim Q[x]/I' <= 510 without the homogeneous basis G): notes

Date: 2026-12-13. One checker. Verdicts: `CHECK.md`. This file gives the audit in detail, the recomputations, and
how to reproduce them.

Labels: [P] proved here by hand, [X] exact computation (over Z or Q, or over a prime field inside a proved
inequality), [M] modulo a prime as evidence only, [N] numerical, [Q] quoted (location given), [R] rerun of
someone else's program. Nothing here is [N] or [R]: every recomputation uses code written for this check.

Notation as in `../o14_qi_E/NOTES.md`: x = (Y, c, b); W, D, E = lines `W`, `Ds`, `Es` of
`realization/one_more/order14_24_branches/b1/b1_polys.txt`; R1 = `R1_Q.txt` (workstation copy in the author's
folder, not in the repository; md5 6b94e81785f2791d9cd6e46039809032, the same in the author's folder, in the
folders of checks A and B and of o14_qi_E); I' = <W, D, E, R1> in Q[Y,c,b]; F = (W, D, E, R1);
p = 1073741789; r = det Syl_Y(D, R1; 3, 18), u_b = det Syl_c(W, r; 21, 228), u_c = det Syl_b(W, r; 21, 258);
z = 1/Y and Dz = z^3 D(1/z), Ez = z^3 E(1/z), R1z = z^18 R1(1/z); J_z = <W, Dz, Ez, R1z>. Syl(f, g; m, n) is the
Sylvester matrix of f and g with formal degrees m and n: n rows of coefficients of f, then m rows of g.
||f||_1 is the sum of the absolute values of all coefficients of f.
mult(inf) = sum of the local multiplicities of the points with Y = infinity (o14_qi_E, 1.2 (5)).

## 1. Audit of the argument (o14_qi_E NOTES 1.2, 1.3, CHECK.md "Q23 in brief")

### 1.1 Resultants lie in the ideal in both charts (1.2 (1)) [P]
Correct. For binary forms f, g of degrees m, n in (Y0, Y1), the Sylvester matrix S maps the column of monomials
of degree m+n-1 to the column (Y0^(n-1-i) Y1^i f, Y0^(m-1-i) Y1^i g); multiplying by adj(S) gives
det(S) * (every monomial of degree m+n-1) in (f, g), with cofactors in Z[coefficients, Y0, Y1]. Y0^20 and Y1^20
give r in <D, R1> and r in <Dz, R1z> (D^h, R1^h have the same coefficient list as D, R1 with formal degrees 3, 18,
which are the true Y-degrees over Z). The univariate identity (the same argument with one variable, valid for
formal degrees at least the true ones) gives u_b, u_c in <W, r>, so u_b, u_c lie in the ideal of both charts.

### 1.2 Properness (1.2 (2)) [P]
Correct, given that u_b (in Z[b]) and u_c (in Z[c]) have leading coefficients prime to p. Then
Z_(p)[b,c]/(u_b, u_c) = Z_(p)[b]/(u_b) (x) Z_(p)[c]/(u_c) is free of finite rank, Z is a closed subscheme of
P^1 x S', and P^1 x S' is proper over Z_(p). What is needed for "leading coefficient prime to p" is the **true**
degree over Z: deg u_b = 5418 (weight bound + nonzero coefficient of b^5418 mod p) and deg u_c = 7396 (CRT bound
+ nonzero coefficient of c^7396 mod p). Both are recomputed below (Sections 2.2-2.4).

### 1.3 Finiteness (1.2 (3)) [P, with one standard theorem quoted]
Correct. Since S'_Q is finite, a component of Z_Q of positive dimension is a whole P^1 over a closed point s of
S'_Q, so W and all Y-coefficients of D, E, R1 vanish at s; the coordinates of s are roots of u_b, u_c, which are
monic up to p-units, so they are integral over Z_(p) and s reduces at a prime above p to a point of the special
fibre over which the same polynomials (integer coefficients) vanish: a P^1 in Z_{F_p}, contradicting finiteness.
The special fibre is finite by 1.3 (d), (e) of o14_qi_E (rechecked in Section 2.5): the chart Y0 = 1 has
dim <= 510 and the points with z = 0 lie in Spec F_p[z,c,b]/(J_z + z^10), of dimension <= 120. "Proper and
quasi-finite implies finite" is standard [Q: EGA III 4.4.2 and Stacks Project Tag 02OG as cited by o14_qi_E;
I did not look up the numbering; the statement is also Hartshorne, Exercise III.11.2].

### 1.4 The comparison inequality (1.2 (4), (5)) [P]
Correct. B is a finitely generated module over the discrete valuation ring Z_(p), so B = Z_(p)^s + (torsion),
dim_Q B (x) Q = s <= dim_{F_p} B/pB. Z affine gives Z_{F_p} = Spec B/pB and Z_Q = Spec B (x) Q. A finite scheme is
the disjoint union of the spectra of its local rings; the open set Y0 != 0 is a union of some of these points,
with coordinate ring Q[x]/I' (resp. F_p[x]/<F mod p>), and the remaining points are those with z = 0. Hence
dim Q[x]/I' + mult_Q(inf) <= dim F_p[x]/<F mod p> + mult_p(inf). Only the p-integrality of the generators is
needed to define Z over Z_(p): W, D, E, R1 have integer coefficients (parsed here; check A found the same for R1).

### 1.5 Upper bound at infinity modulo p (1.2 (6)) [P]
Correct. From z^N in J_z + (z^(N+1)) mod p: z^N (1 - z a) is in J_z, 1 - z a is a unit in every local ring at a
point with z = 0, so z^N = 0 there; the points with z != 0 contribute nothing to (F_p[z,c,b]/J_z)/(z^N), so
mult_p(inf) = dim F_p[z,c,b]/(J_z + z^N). This uses the finiteness of the chart Y1 = 1 of Z_{F_p}, which holds
(Section 1.3).

### 1.6 Lower bound at infinity over Q (1.2 (7)) [P]
Correct. (Q[z,c,b]/J_z)/(z^N) is the product over the points of the chart of O_P/(z^N), and O_P/(z^N) = 0 at points
with z != 0, so its dimension is at most mult_Q(inf). A point b(z), c(z) in K[z]/(z^N) with b(0) generating K
gives a surjection onto K[z]/(z^N) (descending induction on the power of z). Remark: K need not be a field; the
argument needs only K = Q[beta]/(mu) generated by beta, so irreducibility of mu is not used (it holds anyway).

### 1.7 Degree bounds (1.3 (a)) [P, X]
The weight formula is right. Proof: in Syl(f, g; m, n), row i (0 <= i < n) of f has the coefficient f_(m+i-j) in
column j, of weight at most A - (m+i-j) w_v; row i' (0 <= i' < m) of g has g_(n+i'-j), weight at most
B - (n+i'-j) w_v. A term of the determinant takes one entry from each row and column; summing,
weight <= nA + mB - w_v (nm + n(n-1)/2 + mn + m(m-1)/2 - (m+n)(m+n-1)/2) = nA + mB - mn w_v. This holds for every
sign of w_v. Recomputed from the exact supports with my own parser (`code/bounds.py`, `logs/bounds.log`) [X]:
deg_c r <= 228 (weights (Y,c,b) = (0,1,0)), deg_b r <= 258 ((-1,0,1)), deg_b u_b <= 5418 ((-1,-1,1)),
deg_c u_c <= 10206 ((0,1,0)), each the best among the weight vectors with entries in (1/2)Z tried. The degrees
of the inputs: W (0, 21, 21), D (3, 6, 9), E (3, 5, 4), R1 (18, 40, 44) in (Y, c, b).

### 1.8 Coefficient bound (1.3 (c)) [P, X]
Right. ||det S||_1 <= sum over permutations of the products of the ||entries||_1 <= product over rows of the row
sums of ||entries||_1 (permanent bound, l1 submultiplicative), and each row sum is ||f||_1 or ||g||_1. So
||r||_1 <= ||D||_1^18 ||R1||_1^3 and |each coefficient of u_c| <= ||u_c||_1 <= ||W||_1^258 ||r||_1^21 =: H.
Recomputed exactly with integers (`code/bounds.py`): H has bit length 47178, log2 H = 47177.92 [X]
(log2 ||W||_1 = 85.6948, log2 ||D||_1 = 36.0126, log2 ||R1||_1 = 181.8398, as in o14_qi_E).
o14_qi_E compared floating-point logarithms (sum log2 q = 47214.0 > 47178.9), with a margin of 35 bits, so
rounding cannot matter; here the comparison prod q > 2H is done exactly.

### 1.9 FLINT at the 774 primes (1.3 (c))
o14_qi_E's `uc_crt.jl` checks that the Y-degrees 3, 18 of D, R1 and the b-degrees 21, 258 of W, r are attained
mod q before calling FLINT's resultant, so FLINT's resultant (true degrees) equals the formal Sylvester
determinant mod q. This is correct. The dependence on FLINT is removed by the independent CRT in Section 2.3.

### 1.10 Combination with check A (1.3 (g)) [P, Q]
Correct. Check A [Q: `../o14_branch1_a/CHECK.md` (a) and (b) 1, 2]: I' is contained in <Gr>, Gr is a Groebner basis
of <Gr> with dim Q[x]/<Gr> = 510 (commuting multiplication matrices), every element of S0 lies in <Gr>
(phi(S0_i) = 0 for all 776), and e^2 m^6 lies in <Gr>. With dim Q[x]/I' <= 510, the surjection
Q[x]/I' -> Q[x]/<Gr> is between spaces of dimension <= 510 and = 510, so I' = <Gr>; hence S0 is in I' and e^2 m^6 is
in I'. Consequences stated by o14_qi_E (equality throughout, mult_Q(inf) = 120, B torsion-free) follow.

## 2. Recomputations (own code; software different from o14_qi_E's where possible)

o14_qi_E used Julia with Nemo/FLINT (resultants mod q, polynomial products, number fields), Groebner.jl and
Singular. Here: C (gcc, own Montgomery arithmetic, own formal-degree resultant, own interpolation), Python 3 with
its integers and fractions, sympy only to propose mu. Inputs: the repository copies of `b1_polys.txt`, `lcD.txt`
and the workstation copy of `R1_Q.txt` (md5 above), parsed by my own parser (`code/polys.py`).

### 2.1 Degree and coefficient bounds [X]
`code/bounds.py` (Python integers and fractions; `logs/bounds.log`): see Sections 1.7, 1.8. Also checked:
lc_Y(D) equals `lcD.txt`; lc_c(W) = (b-12)^3 (b-11)^6 (b-10)^7 (b-9)^4 (b-8) and lc_b(W) = c^21 (sympy factor,
command in the reproduction list), as o14_qi_E states. Since lc_b(W) = c^21, W(0, b) has b-degree < 21: the
formal-degree treatment below is needed at c = 0.

### 2.2 The modular resultant engine (`code/resmod.c`)
C, own Montgomery arithmetic (R = 2^64, moduli odd and < 2^62), no library. Formal-degree resultants by a Euclidean
recursion, not by determinants (o14_qi_E's own code used Gaussian elimination on Sylvester matrices). The rules,
for Res(f, g; m, n) = det Syl(f, g; m, n) [P]:
* n = 0: g_0^m; m = 0: f_0^n (the matrix is diagonal);
* g_n = 0: f_m Res(f, g; m, n-1) (the first column has the single entry f_m in row 1; deleting row 1 and column 1
  leaves Syl(f, g; m, n-1));
* f_m = 0: (-1)^n g_n Res(f, g; m-1, n) (the first column has the single entry g_n in row n+1);
* m < n: (-1)^(mn) Res(g, f; n, m) (row permutation);
* m >= n, g_n != 0: (-1)^(mn) g_n^(m-n+1) Res(g, f mod g; n, n-1), from Res(g, f; n, k) = g_n^k prod f(theta_i)
  over the roots theta_i of g (k any formal degree of f) and f(theta_i) = (f mod g)(theta_i).

Interpolation at the points 0, 1, ..., N by Newton divided differences, then conversion to the monomial basis.
Self-test (`logs/resmod_selftest.log`, at p and at a 62-bit prime): 4000 random pairs with formal degrees up to 8,
about three quarters with a vanishing formal leading coefficient, compared with Gaussian elimination on the
Sylvester matrix: 0 mismatches; interpolation of a random degree-300 polynomial: exact; Montgomery products against
128-bit remainders: 0 mismatches.

u_b mod q: for b0 = 0..5418, r(c, b0) from its values at c0 = 0..228 (each a formal (3, 18) resultant in Y),
then u_b(b0) = Res(W(c, b0), r(c, b0); 21, 228); interpolation in b. u_c mod q: for c0 = 0..10206, r(c0, b) from
b0 = 0..258, u_c(c0) = Res(W(c0, b), r(c0, b); 21, 258); interpolation in c. The interpolation degrees are the
proved bounds of 1.7. Since determinants commute with specialization and reduction mod q, the result is the
reduction of u_b (resp. u_c) mod q, without any assumption on the degrees mod q.

### 2.3 Leading coefficient of u_b mod p [X]
`resmod ub` (`logs/ub_modp.log`, 5 s): u_b mod p has degree 5418 and **coefficient of b^5418 = 254935937**, equal
to o14_qi_E's value (same sign). With the bound deg u_b <= 5418, deg u_b = 5418 and lc(u_b) is prime to p.

### 2.4 deg u_c = 7396 by an independent CRT [X]
* At p (`logs/uc_modp.log`, 12 s): u_c mod p has degree 7396, **coefficient of c^7396 = 117090861**, equal to
  o14_qi_E's value.
* Own primes: the 765 largest primes below 2^62 (`code/mk_primes.py`, deterministic Miller-Rabin; disjoint from
  o14_qi_E's 774 primes, which are the first primes above 2^61). For each, u_c mod q computed by `resmod ucprimes` (`logs/uc_crt_0.log` ... `uc_crt_6.log`, 17 s per
  prime, about 3.7 core-hours, 2 MB): **degree 7396 at all 765 primes**.
* `code/crt_combine.py` (`logs/crt_combine.log`): all 765 numbers prime (Miller-Rabin with bases up to 41,
  deterministic below 3.3e24), distinct, below 2^62; the exact product has bit length 47430 > bit length of 2H
  (47179), so prod q > 2H, checked as an integer comparison. Hence every coefficient of c^k, k > 7396, of u_c is
  an integer of absolute value <= H divisible by a number larger than 2H: it is 0. With 2.4 first item,
  **deg u_c = 7396 and lc(u_c) is prime to p** [X]. Nothing here uses FLINT.
* Controls: [X] with W replaced by W + c^21 (which removes the roots 8..12 of lc_c(W)), the same code finds
  u_c mod p of degree 10206, the weighted bound (`logs/uc_modp.log`): the code does see top coefficients when they
  are there. The combination script on three of the seven logs (329 primes) reports prod q < 2H and refuses the
  conclusion (`logs/crt_combine_partial_control.log`).

### 2.5 Special-fibre certificates [X]
Files: o14_qi_E's `lift_Y_1073741789_G.txt`, `lift_Y_1073741789_T.txt` (694 MB), `lift_Z_1073741789_G.txt`,
`lift_Z_1073741789_T.txt`, `lift_Z_1073741789_stab.txt` on the workstation (read only).
* `code/certcheck.c` (own parser of Singular's output, dense accumulation mod p, no library; generators rebuilt from
  the input files by `code/mk_input.py`, z-chart forms with the Y-degrees over Z):
  - Y-chart (`logs/cert_Y.log`): 4 x 96 cofactors, 29,438,146 terms, 8.57e9 term products, 27 s, 1.4 GB:
    **G_j = W T_1j + D T_2j + E T_3j + R1 T_4j mod p for all 96 j**.
  - z-chart (`logs/cert_Z.log`): **all 45 identities with (W, Dz, Ez, R1z, z^10)** hold, and
    **z^10 = combination of (W, Dz, Ez, R1z, z^11)** holds.
* `code/stdmon.py` (own Python parser, leading monomials under degrevlex Y > c > b resp. z > c > b, which is
  Singular's dp; `logs/stdmon.log`): the 96 leading monomials are distinct and minimal, with pure powers Y^13, c^13,
  b^14, and leave **510** monomials; the 45 leave **120** (pure powers z^8, c^8, b^8).
* Hence [X]: dim F_p[x]/<F mod p> <= 510, the points of Z_{F_p} with z = 0 lie in a scheme of length <= 120,
  and, with z^10 in J_z + (z^11), mult_p(inf) <= 120.
* Controls: synthetic certificates with known products (`code/mk_synth.py`: random cofactors, products computed in
  Python) pass, and changing one coefficient makes them fail (`logs/certcheck_synthetic.log`); changing one coefficient of the last target makes the real Y-chart, z-chart and z^10 checks fail
  (`logs/cert_Y_perturbed.log`, `logs/cert_Z.log`); `stdmon.py` gives 24 and 3 on two small ideals with known
  answers.

### 2.6 The K[z]/(z^10)-point at Y = infinity [X]
`code/series.py` (Python integers; sympy only to propose mu; `logs/series_N10.log`, 15 s):
* gcd(Res_c(W, lc_Y D), Res_c(W, lc_Y E)) = (b-12)^3 (b-11)^10 (b-9)^12 (b-10)^17 mu(b) (up to a constant), mu of
  degree 12 with leading coefficient 19246, irreducible by sympy (not needed: Section 1.6). K = Q[beta]/(mu).
* c0 = the root of gcd(W(c, beta), lc_Y D(c, beta)) in K[c] (degree 1, own Euclid). Exactly: W, lc_Y D, lc_Y E,
  lc_Y R1 vanish at (c0, beta); the Jacobian of (W, lc_Y D) in (b, c) is invertible in K.
* Method different from o14_qi_E's direct substitution: the Taylor coefficients of each z-chart polynomial at
  (z, c, b) = (0, c0, beta) up to total order 9, composed with the series. Hensel lifting of (W, Dz) gives
  b(z), c(z) in K[z]/(z^10); then **W, Dz, Ez, R1z all vanish mod z^10** (exact). So
  mult_Q(inf) >= 10 * 12 = 120 (Section 1.6).
* N = 11 (`logs/series_N11.log`): W, Dz, Ez vanish mod z^11 and R1z has z-order exactly 10, as in o14_qi_E.
* Controls: (i) the first version of the code (K with Fractions) and the final one (K with integer vectors) give
  byte-identical series files at N = 4; (ii) [M] direct substitution of the exact series, reduced at the three
  roots of mu modulo 10009, into W, Dz, Ez, R1z (no Taylor expansion): all zero mod z^10; (iii) adding 1 to the
  coefficient of z^9 in b(z) makes W, Dz, Ez nonzero of order 9 in both evaluations (`logs/series_N10_perturbed.log`,
  `logs/series_ctrl.log`; R1z stays 0, since its first derivatives vanish at the point).

### 2.7 Conclusion
dim Q[x]/I' + mult_Q(inf) <= 510 + 120 and mult_Q(inf) >= 120, so **dim Q[x]/I' <= 510** [P, X]; with check A
[Q], I' = <Gr>, S0 is in I', e^2 m^6 is in I'.
What is trusted: gcc and this checker's code (C and Python), Python's integers, and sympy only for proposals that
are verified. Not trusted or not used: FLINT, Nemo, Singular, Groebner.jl.

## 3. Reproduction
Laptop (each under 1 minute) and workstation (folder `~/rk_o14_qi_Q23_b/`; inputs `in/b1_polys.txt`, `in/lcD.txt`
from the repository, `in/R1_Q.txt` copied from the author's workstation folder, md5 above).
```
python3 code/bounds.py in out/H.txt                 # degree bounds, H (hex)                (10 s)
python3 code/mk_input.py in out/polys_in4.txt        # W, D, R1, E for the C programs
gcc -O2 -o out/resmod code/resmod.c; gcc -O2 -o out/certcheck code/certcheck.c
out/resmod selftest 1073741789; out/resmod selftest 4611686018427387847
out/resmod ub out/polys_in4.txt 1073741789           # lc(u_b) mod p                         (5 s)
out/resmod uc out/polys_in4.txt 1073741789 [perturb] # u_c mod p; control W + c^21           (12 s)
python3 code/mk_primes.py out/H.txt 7 out/primes_    # 765 primes below 2^62, 7 files
out/resmod ucprimes out/polys_in4.txt out/primes_K.txt   # K = 0..6, one core each             (31 min each)
python3 code/crt_combine.py out/H.txt logs/uc_crt_*.log
out/certcheck out/polys_in4.txt Y LIFT/lift_Y_1073741789_G.txt LIFT/lift_Y_1073741789_T.txt       (27 s, 1.4 GB)
out/certcheck out/polys_in4.txt z LIFT/lift_Z_1073741789_G.txt LIFT/lift_Z_1073741789_T.txt 10
out/certcheck out/polys_in4.txt zstab 10 LIFT/lift_Z_1073741789_stab.txt 11
PERTURB=1 out/certcheck ...                          # negative controls
python3 code/stdmon.py LIFT/lift_Y_1073741789_G.txt Ycb; python3 code/stdmon.py LIFT/lift_Z_1073741789_G.txt zcb
python3 code/mk_synth.py in Y 5 syn; out/certcheck out/polys_in4.txt Y syn_G.txt syn_T.txt   # synthetic control
python3 code/series.py in 10; python3 code/series.py in 11; python3 code/series.py in 10 perturb   (15-18 s)
python3 code/series_ctrl.py in series_N10.txt
```
(LIFT = `~/rk_o14_qi_E/lift`; `resmod` reads only the blocks W, D, R1 of `polys_in4.txt`. The workstation CRT run
used `polys_in.txt`, the same file without the block E.) lc_c(W), lc_b(W): sympy `factor` of the coefficient of
c^21 (resp. b^21) of W.
