# Notes: check B of the quoted inputs of the B-B part (order 14, 24 stages)

Checker B (independent recomputation), 2026-12-13. Verdicts: `CHECK.md`. This file: method, results with labels,
reproduction, what is open.

Labels: [P] proved (argument re-derived here), [X] exact computation, [M] modulo a prime, [Q] quoted (location given),
[H] heuristic.

Notation (as in `cgpt/order14-24/README.md` Sections 1, 3, 9 and `bb/README.md`): B(f,g) = int_0^1 f(t) g(1-t) dt;
K = t - 27t^2 + ... + 429t^7, kappa = B(K,1) = 1/56; D_z v = (t - z) v' + z v'(0) K'; n_j the normalized moments of the
stage-nine row (m_j = c^j n_j, c the physical opening scale); a the opening parameter (X in I-beta, k in II-alpha);
D, T the normalized double and simple nodes (y = 1 - cD, z = 1 - cT); s, beta the scalars of the local identity
(D_y + 1)(D_z f + s f) = beta f; P(c), Q(c) the two scale polynomials (rows 0 and 1, degrees 6 and 7); C(a, D) the
source curve (bidegree (90, 54)); Sigma its normalization; W = <f, D_z f> the source plane, W' = Ann_{V_6}(f, v, Jf, Jv)
the reflected plane, H(g, h) = B(g', h) - kappa g'(0) h'(0) and T0(g, h) = B(t g', h) on W' x W, L = T0 H^{-1},
S g = t g' - (Lg)' + (Lg)'(0) K', S' = S + I, tau = det(tr(L S') I - tr(S') L) the reflected trace; U(a, D), H(a)
the round-5 identity tau U = H C_D; Delta the 4 x 4 pivot minor of the four rows (columns t^1..t^4), d = det H.
t, u: numerator and denominator of T on the generic chart (u is, up to a constant, the 3 x 3 determinant of rows
4, 5, 6 in (T, s, beta)).

## Code (own, in `code/`)

- `src_own.jl`: own source equations at a fixed opening parameter (high moments n_2..n_6 derived from the opening
  data of README Section 3 by a kernel computation; rows 2..6 and the two scale polynomials as derived and checked in
  `realization/checks/o14_round5_b/code/derive.py`); the first subresultant of P, Q; and a **division-free**
  reflected trace: kernel vectors of the four rows by the adjugate of the pivot block (entry Delta at the free
  columns), H, T0, L* = T0 adj(H), d * S on the kernel vectors, membership residuals, S* = d Delta S', and
  tau = det(tr(L* S*) I - tr(S*) L*) / (d^4 Delta^2). Uses only ring operations, so it runs in any commutative ring.
- `verify_fibre.jl` (item 3): exact verifier of tau U = H C_D on rational fibres. Reads C (first form of the round-5
  source table), H and U (identity file). Arithmetic in Q[D]/C(a0, D) (Antic number-field arithmetic with
  `check = false`; no inversion in the algebra is used). Unit certificates: an element x is a unit iff
  gcd(x, C) = 1 over Q; certified by gcd 1 modulo p = 2^62 + 135 with C keeping degree 54 (then Res(C, x) is
  nonzero mod p, hence nonzero).
- `degrees.jl` (item 2): counts of geometric points on level sets of a, D (or D, T), c modulo a prime.
- `irred_C.jl` (item 2): irreducibility certificate of C over Q.
- `guards.jl`, `opening_guards.py`, `h_invertible.py`, `ia_witness.jl` (item 1).
- `debug_modp.jl`, `test_antic.jl`: controls (own pipeline modulo a prime against the checked round-6 checker-B
  trace; Antic arithmetic with the non-monic fibre polynomial against remainders in Q[D]).

The round-6 checker-B code (`realization/checks/cgpt_o14_round6_b/code/`) was used only as a control in
`debug_modp.jl`. No code of ChatGPT (`cgpt/`) was run or imported. ChatGPT data used: the integer source table
(`work/Ib`, `work/IIa` of the round-5 runs; only its first form C(a, D)) and the identity files
(`mine/{Ib,IIa}.identity.gz`, built by our CRT script). SHA-256 of the uncompressed copies: identities
4720eaeb... (Ib), 258b52c5... (IIa), as in the run notes; tables 5ec805cf... (Ib), 9f0f887a... (IIa)
(`logs/input_sha256.txt`).

## Item 2: degrees of the coordinate functions on the source normalization

### What the proofs use

Round 6 (`bb/round6/README.md`, "A smaller global pole bound"; checked in `cgpt_o14_round6_a`, Section 2.1) uses
deg(a, D, c) = (54, 90, 72) for the I-beta and II-alpha sources, i.e. the degrees of the pole divisors
(a)_inf, (D)_inf, (c)_inf on Sigma, to get d_f <= 8*54 + 3*90 + 5*72 = 1062, d_z <= 5*54 + 2*90 + 72 = 522 and the
pole bound 9 p0. Round 5 (I-alpha, `round5.md`) uses deg(D, T, c) = (18, 36, 18) for the I-alpha source
(d_f <= 2*18 + 2*36 + 5*18 = 198, d_z <= 36 + 18 = 54). Only **upper bounds** are needed: larger degrees would raise
the pole bounds.

### Results

- [X] `code/irred_C.jl` on the table curve C (first form of each round-5 source table): exact bidegree (90, 54) in
  (a, D) for both states; the coefficients of C as a polynomial in either variable have gcd 1 over Q (no factor in
  one variable only); 40 specializations a = a0 and 40 specializations D = D0 modulo p = 2^61 - 1, each of full
  degree and squarefree, have factor-degree patterns whose subset sums intersect in {0, 54} and {0, 90}. Hence
  **C is irreducible over Q** (a factorization C = G H over Z keeps the degrees of both factors in such
  specializations). Logs `logs/irred_C_{Ib,IIa}.log`. Therefore deg a = [Q(C):Q(a)] = deg_D C = **54** and
  deg D = [Q(C):Q(D)] = deg_a C = **90** on Sigma, exactly, provided Sigma is the normalization of C, i.e. the source
  curve is birational to C. That holds because c = -S10/S11 is a rational function of (a, D) on C (S10 + S11 c the
  first subresultant of P, Q; S11 is not identically zero on C, it is a unit on every verified fibre of item 3), and
  T, s, beta, n_j are rational in (a, D) on the chart.
- [M] `code/degrees.jl` (own source equations; no table needed except for the comparison): for random values
  modulo p = 2^61 - 1 (3 per coordinate) and p = 2^62 - 57 (5 per coordinate) the number of geometric points of the
  guarded source on the level set is:

  | Source | fix a | fix D | fix c |
  |---|---|---|---|
  | I-beta | 54 (8 of 8) | 90 (8 of 8) | 72 (8 of 8) |
  | II-alpha | 54 (8 of 8) | 90 (8 of 8) | 72 (8 of 8) |

  | Source | fix D | fix T | fix c |
  |---|---|---|---|
  | I-alpha | 18 (11 of 11) | 36 (11 of 11) | 18 (11 of 11) |

  Each count is exact over F_p: the plane coordinate not fixed is eliminated by Res_c(P, Q) (or Res_D at fixed c),
  every irreducible factor of the resultant is examined over its residue field, the factors dividing a guard are
  discarded, the common scales are found by a gcd over that field (c = 0 removed), and the points are counted with
  the degree of their residue field. In every I-beta / II-alpha sample with a or D fixed, the product of the
  non-guard factors equals the table curve C at that value up to a constant, with multiplicity one: modulo p the
  only non-guard component of the source is C. Logs `logs/degrees_{Ia,Ib,IIa}_p61.log`, `logs/degrees_*_p62.log`.
- [P] Why the counts are the degrees. Let x be one of the coordinate functions. For x0 outside a finite set (branch
  values of x, and the values of x at the finitely many points of Sigma where another coordinate has a pole, a
  guard vanishes, or the scale gcd is not linear), the fibre x^{-1}(x0) consists of deg x distinct points, each an
  affine guarded solution of P = Q = 0 with x = x0; conversely each such solution lies on the only non-guard
  component C and carries a unique scale. So deg x is the count over Q-bar at a generic x0. The same holds modulo a
  prime of good reduction for this configuration at a generic x0 in F_p-bar. We did not certify good reduction at
  our two primes, so the counts are [M]; for c they are the only evidence we have for deg c = 72 (and for I-alpha
  deg c = 18). A rigorous upper bound deg c <= 72 would need an exact relation G(a, c) = 0 of a-degree 72 on Sigma
  (for instance the exact (72, 54) component of Res_D(P, Q) over Q); we did not compute it.
- For I-alpha, deg D = 18 and deg T = 36 are also exact consequences of the checked I-alpha curve C(D, T) of
  bidegree (36, 18), irreducible over Q (`realization/checks/o14_round5_b`, [X] there).

## Item 1: generic rank four, invertible H at physical points, and the guard exclusions

### What the proofs need

(a) **Generic rank four and generic invertibility of H on Sigma** (round-6 pole bound and membership argument,
`cgpt_o14_round6_a` Section 2.1; round 5 for I-alpha): the four rows f, v, Jf, Jv have rank four and det H != 0 at
the generic point of each source curve, so that W', L, S and tau are defined generically. One point of the
(irreducible) curve suffices, or one point on each geometric component.

(b) **Rank four and invertible H at every physical point** (round 6: tau regular at a physical source, so
tau U = H C_D and C_D != 0 give H(a) = 0; README Section 9). This is a universal statement, proved by hand in
README Section 9; it cannot be supplied by witnesses.

(c) **Guard exclusions**: every physical I-beta / II-alpha source lies on C (the step "C(a0, D0) = 0" of the round-6
C_D argument), i.e. no physical source has a guard factor zero. The guard factors of the generic chart are
(computed here, `logs/guards_{Ib,IIa}_sym.log`, [X]): the opening factors a, a - 1, 2a^2 - 6a + 5 (I-beta) or
6a^2 - 15a + 10 (II-alpha) (for II-alpha a(a - 1) is the content of the five high moments), the vertical 2a - 5
(I-beta) or a - 2 (II-alpha) (it divides the leading coefficients of P and Q in c), D, the numerator t of T
(bidegree (4, 2)) and its denominator u (bidegree (5, 2); u is the 3 x 3 determinant of rows 4-6 up to a constant
and is also the denominator of s and beta). The denominators of n_0, n_1 and the clearing factors of P, Q are
products of these. This matches ChatGPT's list a(a-1)(opening quadratic)(vertical) D t u (critical.py, quoted in
`cgpt_o14_round6_a` Section 3). The exclusions needed are therefore: the opening factors, the vertical, D = 0,
T = 0 (t = 0) and u = 0 (rank at most two of rows 4-6; at u = 0 with rank three there is no affine solution).

### Results

(a) [X] Every accepted fibre of item 3 certifies Delta (pivot columns 1-4) and det H as units at all 54 points of
the fibre (see item 3). Any one of them proves (a) for the I-beta and II-alpha sources; we have 54 points on each of
about 50 fibres per source. For I-alpha, `code/ia_witness.jl` (own I-alpha source equations in (D, T), the
own exact I-alpha curve of `realization/checks/o14_round5_b`, arithmetic in Q[T]/C(D0, T)) gives [X] at D0 = -5/2
and D0 = 7/3: C(D0, T) of degree 18 and squarefree, P(c) = Q(c) = 0 with S11 a unit, membership holds, and Delta,
det H and the trace numerator are units at all 18 points of each fibre (`logs/ia_witness.log`; D0 = 3 is a
degenerate fibre, C(3, T) not squarefree modulo p, and gives no witness). So rank four, invertible H and a nonzero
reflected trace hold generically on the I-alpha source too.

(b) [P, X] The hand proof of README Section 9 was re-derived and its polynomial identities checked with own SymPy
code (`code/h_invertible.py`, `logs/h_invertible.log`; generic a, d in V_6 with symbolic coefficients):
B(K, t^j) = 0 (j = 1..6), B(K, 1) = 1/56; B(a', d) = B(a, d'); B(K', d) = kappa d'(0); B(t a', d) + B(a, t d') =
B(a', d) - B(a, d); B(a', J d) = B(a, d); hence B(D_lam a, d) + B(a, D_mu d) + B(a, d) =
(1 - lam - mu) H(a, d) + kappa a'(0) d'(0) identically, which gives the four-entry formula
(1 - lam - mu) H(a, d) = -kappa a'(0) d'(0) when B(a, d) = B(D_lam a, d) = B(a, D_mu d) = 0 (the mutual equations,
since D_lam a is in the plane for a node eigenvector a). In node bases H = -kappa diag(a_i'(0)) C diag(d_j'(0)) with
C_ij = 1/(1 - lam_i - mu_j), and det C = (l1 - l2)(m1 - m2) / prod_{i,j}(1 - lam_i - mu_j) [X] (negative control:
dropping the B(a, d) term breaks the identity). So H is invertible at a physical point iff the two nodes of each
end differ, 1 - lam_i - mu_j != 0 (disjoint physical spectra, README Section 5 [Q]) and the four endpoint
derivatives are nonzero (README Section 9, the monomial argument: the polynomial step "a'(0) = 0, t a' in span(a, a')
forces a monomial" re-derived [P]; the stage-column argument that two monomials t^{m-1}, t^m cannot both lie in the
plane, and the annihilator identity U = Ann_{V_6}(U' + JU'), are quoted [Q]). Rank four at a physical point follows
from the same annihilator identity [Q].

(c) Own exact computations (`code/guards.jl`; logs `logs/guards_{Ib,IIa}_{zeroD,zeroT,vert,sing}.log`). In each case
all candidates (points satisfying the local rows 0-6 with c != 0) were found exactly over Q or a number field, and
at every candidate a pivot with Delta * det H a unit was found and tau != 0 (certified by gcd 1 of the trace
numerator with the defining polynomial of the candidate algebra); the local scalar identity holds at every candidate
(control). Since tau = 0 at every physical source (README Section 9 [Q]), none is physical, for any opposite state.

| Guard locus | I-beta | II-alpha |
|---|---|---|
| D = 0 (rows 3-6 in (T, s, beta, 1); det = const a^k (a-1)^m (opening quadratic) * B2) | B2 = 14a^2 - 30a + 19; rank 3, T != 0; 6 scales; tau != 0 at all [X] | B2 = 42a^2 - 79a + 39; same [X] |
| T = 0, D != 0 (rows 3-6 in (D, R = Ds, s, beta, 1); R = Ds on the cofactor line) | base 12a^5 - 68a^4 + 172a^3 - 225a^2 + 140a - 22; rank 4; 6 scales; tau != 0 at all [X] | base 108a^5 - 504a^4 + 1023a^3 - 1077a^2 + 553a - 87; same [X] |
| vertical (a = 5/2, resp. 2) | actual scale degrees 5, 6; Res_c of degree 65 in D = two linear factors dividing the chart guard (multiplicities 14 and 18) times an irreducible factor of degree 33; on the degree-33 field one common scale, tau != 0 [X] | same pattern, tau != 0 on the degree-33 field [X] |
| u = 0 with D T != 0 (rank <= 2 of rows 4-6) | base 7a^4 - 36a^3 + 67a^2 - 52a + 13, D linear over it, rank exactly 2; line of solutions; scale resultant in the line parameter: degree 32, squarefree part off T = 0 of degree 18; S11 a unit, no c = 0; tau != 0 at all 18 roots [X] | base 378a^4 - 1593a^3 + 2292a^2 - 1189a + 88, D linear, rank exactly 2; same degrees 32 and 18; tau != 0 at all 18 roots [X] |

The rank-deficient loci inside these computations (rank < 4 for T = 0, gcd of the cofactors) lie on the opening
factors only. The two linear factors on each vertical divide the chart guard (D and t or u) and are covered by the
other rows of the table. The degrees agree with ChatGPT's (degree 2 for D = 0, 5 for T = 0, 33 on the verticals,
quartic bases with a degree-18 relative resultant for the singular lines; ChatGPT's vertical resultant has degree 81
with different multiplicities of the two linear guard factors, a normalization difference that does not affect the
degree-33 factor).

Opening factors: the polynomial steps of the hand arguments of bb/README were checked (`code/opening_guards.py`,
`logs/opening_guards.log`) [X]: at a = 1 (I-beta) the five high moments are proportional to j(j-1), the rows 4-6 are
j(j-1) Q(j) with Q quadratic in j of leading coefficient (D - 1)(T - 1), so (three roots) D = 1 or T = 1, i.e. a
node equal to the adjacent stage-nine node X = 1, excluded by README Section 9 [Q]; L(P) = a^2(2a^2 - 6a + 5) and
gcd(L(P), L(W)) = 1, so on 2a^2 - 6a + 5 = 0 the moments are the pure direction a^{j-1}, where rows 3-6 equal
X^{j-3} q(j) with leading coefficient (D - X)(T - X) in j, again excluded by Section 9; for II-alpha the content of
the five moments is a(a - 1) (zero tuple at a = 0, 1) and on 6a^2 - 15a + 10 = 0 rows 3-6 are j X^{j-1} q(j) with q
quadratic in j. The remaining steps (zero high tuple and a = 0 in I-beta excluded by the rank-three opening; the
derivative-evaluation row in II-alpha violating the rank-three opening) rest on the opening classification and are
quoted [Q].

## Item 3: exact fibre verification of tau U = H C_D (I-beta, II-alpha)

### What the proofs need

Round 6 proves the identities in Q(C) from their vanishing at more distinct points of Sigma than the pole bound
allows (54 points per accepted rational fibre). The count used ChatGPT's verifier `round5/exact.cpp` on 3,876
(I-beta) and 3,806 (II-alpha) fibres (FINDINGS 229, quoted). This item checks a sample of those fibres with an
independent verifier; it does not replace the full count (see the verdict).

### Method (`code/verify_fibre.jl`, `code/src_own.jl`)

For a fibre index i: a0 = the i-th reduced fraction of the enumeration (m = 1, 2, ...; v = 1..m, gcd 1, m != v;
m/v, -m/v, v/m, -v/m), the same order as the verification runs (re-enumerated as in
`cgpt_o14_round6_b/code/counts.py`). Then, exactly over Q:

1. C0 = C(a0, D) from the table; accepted only if deg C0 = 54 and C0 is squarefree (modulo p, which implies it over
   Q); K = Q[D]/C0.
2. Own source at a0 as rational functions of D: high moments from the opening data (kernel computation), rows 4-6
   solved for (T, s, beta), rows 3, 2 for n_1, n_0, scale polynomials P (degree 6) and Q (degree 7) cleared; first
   subresultant S10 + S11 c. Units certified on the whole fibre: D, the numerator and denominator of T, the
   denominators of s, beta and of all moments, the clearing factors, S11.
3. In K: c = -S10/S11 kept homogeneous; checked P(c) = Q(c) = 0 exactly, so c is the unique common scale at each
   of the 54 points; f = (scaled) M^{-1}(c^j n_j), its rational content removed; v = zd D_z f with z = 1 - cT
   (content removed); the full local scalar identity (D_y + 1)(D_z f + s f) = beta f checked exactly (control on the
   source equations).
4. Division-free trace with pivot columns t^1..t^4: Delta and det H certified units; membership S g in W' checked
   exactly (all 8 coefficients); tau = taun / (d^4 Delta^2).
5. The identity: taun * U(a0, D) = d^4 Delta^2 * H(a0) * C_D(a0, D) in K, exactly. Since taud and all denominators
   are units at every point and C0 is squarefree (so C_D != 0 and each point of C is a smooth point with one point
   of Sigma above it), this proves tau U - H C_D = 0 at the 54 points of Sigma above a0.

Controls: (i) `debug_modp.jl` runs the same pipeline modulo 1,000,033 at a0 = -2 and compares with the checked
round-6 checker-B trace: c, T and tau agree and the identity holds (`logs/debug_modp_Ib_m2.log`); (ii) Antic
arithmetic with the non-monic C0 agrees with remainders in Q[D] (`code/test_antic.jl`, run once interactively at
a0 = -2: five random products and one 7th power agree; output not logged); (iii) **negative controls**:
with the constant coefficient of U_0 increased by 1 (I-beta, index 1) and of H increased by 1 (II-alpha, index 4),
the verifier reports a nonzero residual (`logs/neg_Ib_1_U.log`, `logs/neg_IIa_4_H.log`). A first version read the
identity rows shifted by one line; it failed the identity at a0 = -2 although the modular pipeline passed, and the
row offset was found and fixed (the corrected version is the one used for all results).

Cost: 450 to 1,250 s per fibre in the sample (about 200 s at index 1), single-threaded; the trace numerator has up
to about 12 million bits. About 14 core-hours per source. Peak resident memory 12.7 GB (cap 16 GB; `/usr/bin/time -v`
at the end of each log).

### Results [X]

Sample (`code/sample_plan.py`, `data/sample_plan.txt`): per source the 45 indices round(k * top / 44), k = 0..44
(top = 3879 for I-beta, 3809 for II-alpha), the 10 largest indices, and a few extra indices (I-beta 3869, 3868,
2000, 1000, 500; II-alpha 3799, 3798, 3797, 2000, 1000, 500). Logs `logs/sample_w{1..5}_{Ib,IIa}.log`,
`logs/extra_{Ib,IIa}.log`; earlier single-fibre tests `logs/test2_Ib_1.log`, `logs/opt_Ib_1.log`,
`logs/opt2_Ib_1.log` (index 1, verified).

| Source | Fibres run | Identity verified exactly | Not accepted | Residual nonzero | Largest indices verified |
|---|---:|---:|---|---:|---|
| I-beta | 59 | 58 (3,132 points of Sigma) | index 0 (a0 = 2/1: C(2, D) not squarefree) | 0 | 3868-3879, 3791 |
| II-alpha | 60 | 59 (3,186 points of Sigma) | index 0 (a0 = 2/1: same) | 0 | 3797-3809 |

The two rejected fibres are among the fibres skipped by `exact.cpp` (2/1 for both sources, FINDINGS 229). At every
verified fibre all unit certificates passed (including Delta and det H, item 1a), membership held, the local scalar
identity held, and the trace numerator was a unit on the whole fibre (tau has no zero above a0). The sample is
independent evidence that the verification runs of FINDINGS 229 are right; it is not a replacement for them: the
pole bound needs 3,031 / 2,963 accepted fibres, of which we recomputed 58 / 59.

## Reproduction

Workstation, Julia 1.10, Nemo 0.57.2 (environment copied from the round-6 checker-B environment), one thread per
job, memory cap per job (systemd scope, 8-16 GB):

```sh
julia --project=env code/degrees.jl Ib 2305843009213693951 3 11 data/Ib     # also IIa; Ia without table; p = 2^62-57, 5 samples, seed 23
julia --project=env code/irred_C.jl data/Ib 2305843009213693951 40 5        # also IIa
julia --project=env code/guards.jl Ib sym|zeroD|zeroT|vert|sing             # also IIa
julia --project=env code/ia_witness.jl data/Ia_curve_QQ.txt 3 1 -5 2 7 3
code/run.sh CPU LOG Ib INDICES [U|H]                                         # verify_fibre.jl; code/worker.sh runs data/sample_plan.txt
OLD6=<round-6 checker-B code> julia --project=env code/debug_modp.jl Ib data/Ib <Ib identity mod 1000033> 1000033 -2 1
```

Laptop: `python3 code/h_invertible.py`, `python3 code/opening_guards.py`, `python3 code/sample_plan.py 5`.
`data/` on the workstation holds copies of the round-5 tables and identities (not in the repository; 280 MB each).
Logs in `logs/superseded/` are from the first verifier version with the row-offset bug (not used).

## Open

- An exact characteristic-zero upper bound for deg c (item 2).
- The quoted hand steps of README Sections 3, 5, 9 (see CHECK.md).
- The full fibre count of FINDINGS 229 rests on `exact.cpp`; our sample agrees on every fibre we ran.
