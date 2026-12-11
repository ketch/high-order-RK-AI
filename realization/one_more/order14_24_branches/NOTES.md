# Order 14 on 24 stages: branches 1 and 4 of cgpt/order14-24

Date: 2026-12-09; branch-1 exact chain and corrections 2026-12-11.  The branch-1 exclusion was checked
independently twice on 2026-12-11 (section "Checks (2026-12-11)" at the end of branch 1); the rest of
this note is not checked by anyone else.

Labels: [P] proved by hand, [X] exact over Q, [M] modulo a prime, [N] numerical, [Q] quoted
(file and section), [H] heuristic.  README = `cgpt/order14-24/README.md` (ChatGPT, read 2026-12-09,
not committed at that time).  Copies of the ChatGPT programs used are in `cgpt_copy/`
(`SHA256SUMS` there); nothing in `cgpt/` was modified.

## Summary
* **Branch 1 (A1, one endpoint).** The system of README Sec. 8 has, after saturation by the proved
  nonzero quantities, a b-eliminant of degree 97 modulo every prime tried; its reconstruction e(b)
  splits over Q into factors of degrees 1, 1, 3, 10, 12, 22, 48, giving seven Galois orbits of
  (b, k).  **Each orbit is excluded over Q** [X]: the non-endpoint end fails all eight opening
  tests at a degree-one place.  The completeness of the list (that no other b occurs) was first
  shown only modulo primes [M] (45 primes, msolve and Singular); since 2026-12-11 it is exact [X]
  (e(b)^2 m^6 in I' over Q; section "Branch 1: exact chain completed (2026-12-11)"), checked twice
  (section "Checks (2026-12-11)").  So the remaining component of branch 1 is excluded over Q, given
  the hypotheses listed there; other parts of branch 1 rest on README Sec. 8 and are unchecked.
* **Branch 4 (B-B).** Handed over to ChatGPT by the coordinator; all B-B jobs here were stopped.
  The seven systems were built from README Secs. 3 and 9 with explicit sources and controls; the
  quoted case I-alpha/I-alpha is empty modulo two primes [M] (dropping one local row gives zeros);
  none of the seven open pairs finished within the limits used (up to 25.7 GB): not reached.
* **Branch 1, exactness of the list.** An exact route (Groebner basis of a homogenized ideal over Q,
  verified as in Singular's modStd, then exact saturation and FGLM) is set up and checked modulo a
  prime; the exact run was still going when this note was written (see the end).  **Superseded
  2026-12-11:** the list is exact; see "Branch 1: exact chain completed (2026-12-11)".

**Update 2026-12-11 (superseded later the same day: completeness is now [X], see "Branch 1: exact
chain completed (2026-12-11)" and "Checks (2026-12-11)")** (from `../../SUPERVISOR_STATE.md` and `../../../FUTURE_TASKS.md`): the 600-prime chain failed at the rational reconstruction and was rerun with 1200 primes; `b1_homog_Ip.sing` stopped at its 25 GB cap and was not rerun; Singular's `verifyGB` segfaulted three times on this input; the remaining test, `b1_gb_verify3.sing` (std(G) over Q, comparison of leading monomials), was still running on 2026-12-11 (FUTURE_TASKS.md, High item "Order 14 with 24 stages"). So the completeness of the branch-1 list is still [M].

* **msolve defect.** msolve 0.11.0 misreads integer coefficients of absolute value >= 2^31 (not only
  above 2^63, as first written here; supervisor's correction 2026-12-09) in input files over a
  prime field (demonstration in `b1/`).  ChatGPT's README results are not affected (FLINT reads them
  correctly), but any msolve run in the project with such coefficients is suspect.

## Branch 1: A1 with exactly one endpoint (README Sec. 8, "The finite system still open")

### Variables and equations
All from ChatGPT's own routines (copies in `cgpt_copy/`), written out by `b1/gen_b1.py` into
`b1/b1_polys.txt` (expanded integer polynomials):

| name | polynomial | source |
|---|---|---|
| W  | P21(b,c), primitive irreducible degree-(21,21) factor of Res_Y(D,E) | README Sec. 8 ("II-beta F2"); `ii_shape.determinant_data` |
| Ds | D(Y), cubic with roots Y, X, G | README Sec. 8; `ii_shape.initial` |
| Es | E(Y), stage-seven equation divided by Y c (Y-c) | README Sec. 8; `ii_shape.initial` |
| Xr | D_Y(X) = (D(X)-D(Y))/(X-Y) | README Sec. 8 |
| V  | Delta = A(F)H(v) - A(v)H(F) (stage-nine determinant) | README Sec. 8; `ii_shape.determinant_data` |
| P1 | P_1(b,kc), middle-moment curve, kc = physical central node | README Sec. 8; `endpoint_opening.curve(1)` |

b is the shape parameter of the endpoint-side quintic F (recurrence of README Sec. 8), c, Y, X are the
left opening nodes in units of the nonzero central node, kc the physical central node.
Nonzero divisors: Y c (Y-c) is already divided out of E in ChatGPT's construction (README Sec. 8:
nonzero by opening II); I = <W, D, E, D_Y(X), Delta> in Q[X,Y,c,b] is then saturated by
c Y (Y-c) lc_Y(D), see Results, item 1, for the sources.

### msolve defect: integer coefficients outside the 64-bit range (found here)
**Supervisor's correction (2026-12-09).** The defect starts at 2^31, not at 2^63. The supervisor's test:
`2147483647*b-2147483647, b^2-4*b+3` modulo 65521 gives b-1, but `2147483648*b-2147483648, b^2-4*b+3`
gives [1]. The msolve audit (`realization/checks/msolve_audit/AUDIT.md`) reproduced two wrong old results
by truncating coefficients >= 2^31 to signed 32 bits. The clamping at 2^63 described below happens too.
msolve PR #406 (merged 2026-11-24) fixes it; the project now uses builds from current source (CLAUDE.md).
The B-B inputs (coefficients below 10^8 < 2^31) are not affected. The rows "Ibi" and "IIai" below ran on
misread inputs (coefficients up to about 2^55); they were stopped without a result, so no claim depends on them,
but a rerun with the fixed msolve might finish.

* **What goes wrong.** msolve 0.11.0, in prime-field mode (second line of the input file a prime),
  reads an integer coefficient a with a >= 2^63 as 2^63 - 1 and one with a < -2^63 as -2^63
  (saturation as in C `strtol`), and then reduces modulo the prime.  No warning is printed.
  In characteristic 0 (second line 0) the same files are read correctly (mpz).
* **Minimal example** (`b1/demo/msolve_clamp_demo.sh`, log `b1/demo/msolve_clamp_demo.log`): the
  input `x - 100000000000000000000` modulo 65521 returns `[1*x^1+7448]`; the correct basis is
  `x + 21119` (7448 is -2^63 mod 65521).  Likewise `x - (2^64+1)` returns `x+7448` instead of
  `x+14895`; `x - (2^63-1)` and `x - 2^63` are read correctly.  Same at 1073741827.  Checked with the
  laptop build (Homebrew, 0.11.0) and the workstation build (`~/rk_msolve`, v0.11.0): 6 wrong of 10
  at both.
* **Larger example** (`b1/msolve_bigint_demo.py`): two univariate polynomials with coefficients up to
  3.3e21 and a common factor of degree 9 (over Q and modulo 65521); msolve returns [1] for the raw
  input and the degree-9 gcd when the coefficients are reduced modulo 65521 first.
* **Consequence here.** W has 25-digit coefficients, so every msolve run on the branch-1 system
  with unreduced input was wrong (an earlier version of this note reported a zero-dimensional
  ideal of degree 504 and an irreducible b-eliminant of degree 84 from such runs; those results
  are void and their files were removed).  msolve's "positive dimension" answer in characteristic 0
  was the correct one.  All msolve inputs below have coefficients reduced modulo the prime
  (`b1/mk_ms.py`); the B-B inputs have coefficients below 10^8.  Singular and FLINT read large
  integers correctly (checked: Singular in characteristic 65521).
* **Workaround.** Reduce every coefficient modulo the prime before writing an msolve input file.
  Other parts of the project that gave msolve coefficients of absolute value >= 2^63 over a prime
  field should be rechecked.

### Results
1. [M] Structure (Singular 4.4.1 modulo 536870909, `b1/sing_b1_modp2.sing`, `b1/sing_b1_sat.sing`,
   log `b1/logs/sing_b1_sat.log`; msolve with reduced coefficients modulo 1073741827 agrees):
   I itself has dimension 1 (a curve lying over finitely many (b,c); the b-eliminant of I has
   degree 139).  Saturating by the nonzero quantity c Y (Y-c) lc_Y(D) gives a zero-dimensional ideal
   I_sat of degree 252 (476 after saturating by c Y (Y-c) only).  Nonzero divisors used, with sources:
   c, Y, Y-c != 0 (opening II, README Sec. 8: "c, y, y-1 are nonzero by the opening");
   lc_Y(D) != 0 (README Sec. 8: "The result D(t) is cubic at an admissible point ... The content
   removed from this cubic must be nonzero at a method").  lc_Y(D) = (b-10)(b-11)(b-12) times a
   factor of bidegree (6,6) (`b1/lcD.txt`).  (Check B, 2026-12-11: lc_Y(D) != 0 follows from the F2
   inclusion and the rank-two condition, which holds only for b outside README Sec. 8's finite shape
   list; see "Checks (2026-12-11)".)
2. [M, reconstruction] The squarefree b-eliminant of I_sat (saturation by one variable T,
   `b1/b1_polys_sat.txt`) modulo 43 primes below 2^30 (`b1/b1_msolve_worker.py`, msolve -P 1 with an
   explicit linear form, then the characteristic polynomial of b; data `b1/elim/`, log
   `b1/logs/elim_workers.log`): degree 97 at every prime (ideal degree 252, none discarded).
   Chinese remaindering and rational reconstruction (`b1/b1_combine.py`) give e(b) of degree 97 with
   coefficients of at most 149 digits (`b1/b1_e.txt`), unchanged when the last two primes are added
   (1260 and 1290 bits).  Independent checks: e mod 536870909 and e mod 536869901 (primes not used
   in the reconstruction) equal the eliminants of I_sat computed there by Singular (logs
   `b1/logs/sing_b1_sat.log`, `b1/logs/sing_b1_sat_536869901.log`; same dimension data).
3. [X] e = (b-5)(b-6) e3 e10 e12 e22 e48 over Q (FLINT; subscripts are degrees, all irreducible).
   None of these b force F_5 = 0 (that happens only for b = 9..12, README Sec. 8).
4. [X] For each factor a(b), Res_b(a, P1(b,k)) is irreducible of degree 10 deg a with multiplicity
   one, so the compatible (b,k) form exactly seven Galois orbits (README Sec. 8, "Checking the finite
   orbits"; k = 0, 1 do not occur).
5. [X] Prefix tests at a degree-one place of each orbit (`b1/b1_orbits.py b1_e.txt`, log
   `b1/logs/b1_orbits.log`; places (p, b, k) = (1009, 6, 723), (1019, 5, 368), (1019, 582, 105),
   (1009, 932, 620), (1009, 424, 755), (1009, 712, 369), (1031, 749, 401); at each the six middle
   rows have rank 4, so the partner g0 is the reduction of the unique projective partner):
   **at every orbit the opposite (non-endpoint) end fails all eight opening tests** of README Sec. 6
   (I/II x alpha/beta x F2/F4, F2 row B(J^2 h, J F_phys)); each failure is full column rank modulo p
   of the projective Macaulay matrix in the printed multidegree, hence (README Sec. 6 lifting argument)
   no projective zero over the number field of the orbit.  The endpoint end fails all eight at four
   orbits; at the other three some II-beta (and alpha/I-beta) tests are not excluded there, as
   expected, since the system was derived from the endpoint end being II-beta F2.
   Repeated at second places (primes 3001-3023, `PSTART=3001`, log
   `b1/logs/b1_orbits_second_places.log`): the same outcome at every orbit, including which
   endpoint-end tests remain unexcluded.
6. Controls.
   * [M] Deletion controls for each of the 56 failed opposite-end tests (and the failed endpoint-end
     tests): ChatGPT's `diagnostics(..., controls=True)` prints a retained subset, one deleted
     generator and a zero of the rest modulo p (`b1/logs/b1_orbits.log`).
   * [M] Positive control (`b1/b1_control.py b1_e.txt`, `b1/logs/b1_control.log`): at points of I
     modulo 1009 with b a root of e, the endpoint end's II-beta F2 generators of `prefix.make`,
     evaluated at the physical nodes (ck, Yk, Xk), all vanish at the degree-10 orbit (b = 932, the
     orbit where the endpoint-end test is not excluded) and all but the partner row vanish at b = 6.
     So README Sec. 8's system, the endpoint-end test and our orbit computation agree.
   * [Q] ChatGPT's tests of the F2 hypotheses on the stored 25-stage methods (`tableaux.py`,
     README Sec. 11) are the only real-object controls for these opening tests.

### Status of branch 1
* Every (b,k) found is excluded over Q [X] (item 5).
* Completeness of the list of b (every admissible point has e(b) = 0): modulo primes [M] (items 1-2,
  45 primes, msolve and Singular).  Exact proof: **in progress, not finished at the time of writing** (route below; jobs left running on the workstation, see the end of this note).
  **Superseded 2026-12-11:** completeness is exact [X] (e(b)^2 m^6 in I'), see "Branch 1: exact chain
  completed (2026-12-11)" and "Checks (2026-12-11)" below.

#### Exact route to completeness (`b1/b1_homog_Ip.sing`, `b1/b1_post_sat.py`)
1. [X] R1(Y,c,b) = Res_X(D_Y(X), Delta) over Q (Singular `resultant`, 14631 terms).  R1 lies in
   <D_Y(X), Delta>, so every point of I gives a point of I' = <W, D, E, R1> in Q[Y,c,b] (X dropped).
2. Groebner basis of I' over Q: homogenize the four generators with h, `modStd` (Singular 4.4.1).
   For homogeneous input Singular states that the verified result is a standard basis of the ideal
   (modstd.lib: "If in addition the generators of I are homogeneous ... the result is a standard
   basis of I"; the inhomogeneous result is only verified to contain I, which is why the earlier
   inhomogeneous attempts were not enough).  Divide each element by the largest power of h (Bayer;
   degrevlex with h last) and set h = 1: a Groebner basis of I'.
3. Exact saturation by m = c Y (Y-c) lc_Y(D) (Singular `sat`), FGLM to lex with b last, the
   univariate element g(b) generates (I' : m^infinity) cap Q[b]; test that its squarefree part is a
   constant multiple of e(b).  An admissible point projects to a point of I' with m != 0, hence of
   I' : m^infinity, so then e(b) = 0 at every admissible point.
4. [M] The same pipeline modulo 536870909 (`b1/b1_homog_Ip_pw.sing`, post-processing modulo p):
   I' has degree 510, I' : m^infinity degree 208, g of degree 135 with squarefree part equal to e mod p.
   One standard basis computation of the homogenized I' modulo p takes 10 s (776 elements).
5. Because Singular's single-core `modStd` was slow, the same modular algorithm is run by hand:
   `b1/b1_R1.sing` (R1 over Q, file `R1_Q.txt`), `b1/b1_gbmodp_worker.sing` (reduced Groebner bases of
   homog(I') modulo 600 primes below 2^30, five workers, about 45 s per prime each; all 600 have the
   same leading monomials and the same supports), `b1/b1_gb_bits.py` (the three longest of the 776
   basis elements reconstruct from 275 primes, about 8250 bits, and stay unchanged up to 600 primes;
   log `b1/logs/gb_bits.log`), then `b1/b1_exact_chain.sh`: `b1/b1_gb_crt.py` (reconstruction of all
   coefficients from 600 primes, required unchanged over the last 25 primes), `b1/b1_gb_verify.py`
   (Singular's own final test of modStd: leading monomials as modulo a prime, J contained in <G>,
   `system("verifyGB", G)`; for homogeneous J these prove <G> = J), `b1/b1_dehom.sing`,
   `b1/b1_post_sat.py` (steps 2-3).  The chain prints CHAIN_DONE and the two divisibility tests at
   the end of its log.
Other exact attempts (same idea, larger ideals; running or stopped): inhomogeneous exact `std` of
the T-saturated ideal (`b1/b1_stdQsat.sing`), homogenized `modStd` of the T-saturated ideal with and
without X, homogenized `modStd` of I with the test e m^k in I.

### Branch 1: exact chain completed (2026-12-11)
Notation as above: J = homog(I') in Q[Y,c,b,h] (the four homogenized generators), G the basis
reconstructed from 1200 primes (`b1_homog_Ip_GB_rec.txt`, 776 elements; 600 primes were not
enough, log `b1/logs/b1_exact_chain_1200a.log`), S0 = G with h = 1 (`b1_Ip_dehom.txt`),
m = c Y (Y-c) lc_Y(D), e = `b1/b1_e.txt`.

**Result [X].** e(b)^2 m^6 lies in I' over Q.  So every complex point of V(I') with m != 0 has
e(b) = 0, and by step 3 of the exact route every admissible point of branch 1 has e(b) = 0: the
squarefree part of the b-eliminant g of I' : m^infinity divides e.  This is the direction needed for
completeness.  The converse (every root of e occurs, i.e. sqfree(g) = const * e) is only [M]
(step 4 above); it is not needed for the exclusion.  g itself (degree 135 modulo p), the degree 208 of
I' : m^infinity and the FGLM step were not computed over Q (see "Deviation" below).  What was
checked over Q: the leading ideal of I' has vdim 510, as modulo p.
Stronger form, from check A (exact, Julia/GMP, independent of `b1_cert_flint.py`): the multiplication
matrices of Gr on its 510 standard monomials commute (Mourrain's criterion), so Gr is a Groebner basis of
<Gr> and dim Q[x]/<Gr> = 510; W, D, E, R1 reduce to 0, so I' is contained in <Gr>; with S0 contained in
I' (step 1, which still rests on Singular's std over Q) and <LM(S0)> of colength 510, I' = <Gr>.
Then e^2 m^6 is in I' [X], and e m^6, e^2 m^5 and (e+1)^2 m^6 are **not** in I' [X] (these
non-memberships hold even without step 1, since I' is contained in <Gr>).

1. **Check of `b1_gb_verify3.sing` (it is a proof that G is the Groebner basis of J).**  The run
   (log `b1/logs/b1_gb_verify3.log`) establishes: (a) LM(G) = LM(Gp) elementwise, where Gp is the
   reduced basis of <F mod p>, F the four integer generators of J, p = 1073713441 (`gbp/`, written by
   `b1_gbmodp_worker.sing` from the same generators: the generator text in the worker, in
   `b1_gb_verify.sing` and in `b1_gb_verify3.sing` is identical, and `R1_Q.txt` has integer
   coefficients); (b) J contained in <G>: not recomputed in verify3 but taken from the first run
   (`b1_gb_verify.sing`, `reduce(J[i],G,1) == 0` for the four generators, 4193 s, same file
   `b1_homog_Ip_GB_rec.txt`, unchanged since); a zero remainder proves membership whatever G is;
   (c) std(G) over Q has the same leading monomials as G, so <LM(G)> = LT(<G>) and G is a Groebner
   basis of <G> (Singular's `std` recomputes even though G carries the attribute isSB: tested on a
   small non-basis marked isSB).  These give <G> = J without testing G in J: for every degree d,
   dim <F mod p>_d <= dim J_d (the reduction of the saturated lattice J_d cap Z_(p)[x]_d has dimension
   dim J_d and contains the degree-d part of <F mod p>, i.e. all degree-d multiples of F mod p;
   equivalently, rank mod p <= rank over Q of the matrix of these multiples), and the number of
   degree-d monomials of <LM(Gp)> is at most dim <F mod p>_d, which uses only Gp contained in
   <F mod p> (multiples of elements of Gp with distinct leading monomials are independent), not that
   Gp is a Groebner basis.  So the number of degree-d monomials of <LM(Gp)> = <LM(G)> = LT(<G>)
   is at most dim J_d, the number of degree-d monomials of LT(J) (J homogeneous, dp degree-compatible;
   every element of G is homogeneous, check A).
   With LT(J) contained in LT(<G>) (from J in <G>) the two leading ideals are equal, and J in <G>
   with equal leading ideals gives J = <G>.  Homogeneity of J is used; the prime need not be lucky.
   So the statement "VERIFIED" in the log is correct, given correct `std` over Q and modulo p and
   correct `reduce`.  Consequence used below: G in J, hence every element of S0 lies in I'
   (setting h = 1 maps J onto I'; dividing by powers of h first does not change the result).
2. Dehomogenization `b1/b1_dehom.sing` (input linked to `b1_homog_Ip_GB_mine3.txt`): 58 s, peak
   3.2 GB (log `b1/logs/b1_final_dehom.log`).  S0 has 776 elements, 467,698 terms, rational
   coefficients up to 2923-digit numerators and 2891-digit denominators; only 96 elements have
   minimal leading monomials, and their tails are not reduced.
3. **Deviation.** `b1_post_exact.sing` (generated by `b1/b1_post_sat.py`, identical to the 2026-12-09
   copy) was not run: its first command `std(S0)` repeats over Q a check of a basis already known to be
   a Groebner basis (Bayer), the same kind of computation that took 29.4 h in verify3, before an exact
   saturation over Q of unknown cost.  Instead the needed direction was proved by a membership
   certificate.  Modulo 536870909 the saturation exponent of I' by m is 6, I' cap Q[b] has degree 228,
   e^2 m^6 is in I' and e m^6, e^2 m^5 are not (`b1/b1_cert_gen.py` dry runs; Singular).
4. Certificate, three routes (supervisor's allocation; the first to finish counts):
   * **Counted route** (interreduction on core 48, certificate on core 46): `b1/b1_interred.sing` keeps the 96 elements of S0 with minimal
     leading monomials and reduces each by the other 95 (Singular `reduce`, a division, so each result
     lies in <S0>, whatever Singular's normalization), monic: the reduced basis Gr of I'
     (`b1_Ip_redGB.txt`, 262 MB, at most 511 terms per element, vdim of the leading ideal 510);
     356 s, peak 3.2 GB.  Then `b1/b1_cert_flint.py b1_Ip_redGB.txt 2 6` (python-flint fmpq, exact):
     normal forms by the division algorithm with Gr (126 normal forms of border monomials, then
     Horner's rule, multiplication by one variable at a time), so a final zero proves
     e^2 m^6 in <Gr>, contained in I'.  Output: "RESULT: e^2 m^6 in <Gr>: True" after 9213 s
     (times e: 1977 s and 3350 s; times m: 537-777 s each), peak 0.86 GB
     (log `b1/logs/b1_final_flint.log`).  Controls: the same program modulo 536870909 on Singular's
     reduced basis gives 0 for e^2 m^6 and 510 nonzero coordinates for e m^6 and e^2 m^5, as
     Singular does.
   * Singular on S0 (`b1/b1_cert_gen.py 0 b1_Ip_dehom.txt 2 6 1`, `b1/b1_final_cert.sh`, core 21,
     every step checked by a second `reduce`): the first multiplication by e took 14029 s; stopped
     after 4 h 52 min (log `b1/logs/b1_final_cert.log`, peak 3.2 GB).  Unchecked steps cost about
     70 s each, rising by 0.5 s per step (`b1/logs/steptime_c46.log`).
   * Singular on Gr (`b1/b1_final_red.sh`, core 48, checked steps): the first multiplication by e
     took 10100 s; stopped after 2 h 51 min (log `b1/logs/b1_final_red.log`, peak 0.78 GB).
5. **Status.**  The completeness of the branch-1 list of b is now [X]: every admissible point of the
   remaining component has e(b) = 0, and every root of e is excluded [X] (items 3-5 of Results).  So
   this component of branch 1 is excluded over Q.  This rests on (corrected after the checks):
   * the derivation of the branch-1 system (re-derived by check B, which needs only b outside the
     finite shape list and F(c) != 0);
   * c, Y, Y-c != 0 at admissible points by opening II (`../order14_proof/NOTES.md`, Lemma 2; README
     Secs. 3, 6);
   * lc_Y(D) != 0, which is not part of the opening: it follows from the F2 inclusion and the rank-two
     condition (README Sec. 8, "The result D(t) is cubic at an admissible point"), and that condition
     holds only for b outside the finite shape list.  So branch 1 also depends on ChatGPT's exclusion
     of the 43 finite-shape orbits (README Sec. 8), which is unchecked;
   * F(c) != 0, i.e. ChatGPT's exclusion of the quartic component (README Sec. 8), unchecked;
   * R1 in <D_Y(X), Delta> (step 1 of the exact route; explicit cofactors in check B);
   * the README Sec. 6 lifting argument used in item 5 (re-derived in check B);
   * the correctness of Singular 4.4.1 (`std` over Q in verify3 and modulo 1073713441, `reduce` in the
     J in <G> test; check A replaced the interreduction and the python-flint certificate by its own
     exact computation, so these are no longer needed).  The rational reconstruction itself needs no
     trust: its output is verified.
   Note (check B): the rational roots b = 5 and b = 6 of e are also finite shapes (F and JF share a
   nonzero root: they are roots of Res_t(F/t, JF/t^2)), so they are excluded twice,
   by item 5 and by the 43 finite-shape orbits.  At b = 5 and 6, I also has points with Y = X = 1
   (opening nodes equal to the central node).

### Checks (2026-12-11)
Two independent checks, both with verdict "holds" (corrections to the wording, applied above):
* **Check A** (`../../checks/o14_branch1_a/CHECK.md`): the membership certificate and the logic of the
  Groebner basis step.  Exact (Julia, GMP; no Singular, no python-flint): Gr is a Groebner basis with
  commuting multiplication matrices, dim Q[x]/<Gr> = 510, I' is contained in <Gr>, e^2 m^6 in <Gr> in
  two evaluation orders, and e m^6, e^2 m^5, (e+1)^2 m^6 not in <Gr> (hence not in I').  The
  Hilbert-function argument of step 1 is valid; its inputs (Singular's std(G) over Q, 29.4 h; reduce of J
  by G; std modulo 1073713441) were not recomputed, only checked modulo fresh primes [M] (G and Gr reduced
  modulo 2147483543 equal Singular's bases there; Groebner.jl gives the same 776 leading monomials).
  R1 = Res_X(D_Y(X), Delta) recomputed exactly; every element of G is homogeneous.
* **Check B** (`../../checks/o14_branch1_b/CHECK.md`): the mathematics around the computation.  Rebuilt
  W, D, E, D_Y(X), Delta independently from the README formulas (equal to `b1/b1_polys.txt` up to sign)
  and lc_Y(D) (equal to `b1/lcD.txt`); proved m != 0 at admissible points (with the corrected source
  for lc_Y(D), above); verified R1 in <D_Y(X), Delta> with explicit cofactors [X]; reproduced the
  modular picture at two new primes, 400000009 and 300000007 (vdim 510, saturation exponent 6,
  vdim 208, g of degree 135 with squarefree part e, e^2 m^6 in I' and e m^6, e^2 m^5 not) [M]; re-did
  item 5 with its own code at new places (primes 5003 and 5011), with one Galois orbit per factor of e
  proved by a Hensel argument, and planted-zero controls [X, M].
* **Still unchecked** (README Sec. 8 and following, by ChatGPT): README Secs. 6-10 apart from what
  check B re-derived; in branch 1, the central pair {0,1}, valuation two, F4, the other F2 states, the
  43 finite-shape orbits and the quartic component.
* **Open for order 14 with 24 stages:** A2 regular/regular and mixed common-quartic/regular ([M] only,
  `../order14_24_finish/NOTES.md`); B-B (seven state pairs).  Branch 2 (A1 with neither endpoint) and
  A2 common-quartic/common-quartic are claimed by ChatGPT (branch 2: README Sec. 10.2; A2
  common-quartic/common-quartic: a unit certificate in the README) but unchecked.

## Branch 4: B-B (README Secs. 3, 5, 9)

**Status (2026-12-09, afternoon): handed over.** By the coordinator's decision ChatGPT now treats
branch 4 (reducing it to finitely many small systems); all B-B jobs here were stopped by their
recorded PIDs.  What follows records what was built and tried.  None of the seven open pairs was
decided: every run of the seven full systems stopped at its memory or time limit (8 to 25.7 GB,
up to 100 min; table below).

### Variables (`bb/gen_bb2.py`)
At each end: the polynomial f = t + f2 t^2 + ... + f6 t^6 of the plane U = <f, D_z f> (README Sec. 9;
f'(0) != 0 by README Sec. 9 "All four of the endpoint derivatives ... are nonzero", so f_1 = 1 is a
normalization, not a chart), the simple node z, the double node y, the scalars s and beta of the local
identity, and the opening variables of the state of the stage-nine row N(u) = B(Jf, u) (README
Sec. 9): c = c'_4, Y = c'_6 (II), X = c'_8 = c'_9 (beta).  The other end: g, w, y2, s2, bg and its own
opening variables.  Moments n_j = N(t^j) = sum_i f_i i! j!/(i+j+2)!.

### Equations (sources)
* state relations, README Sec. 3, written with the opening variables (all necessary conditions;
  the proportionality factor may be zero):
  * I-alpha: m_j = n_j/(j(j-1)), j = 3..6, satisfy m_{j+1} = c m_j (from N(Jh) prop. h'(c)c + d c h'(0),
    d free).  This is the relation checked by ChatGPT's `tableaux.py` on the stored 25-stage methods.
  * I-beta: h_j = n_{j+1} - X n_j (j = 2..5): h_{j+1}/(j+1) = c h_j/j, and 2 n_6 - 6c n_5 + 5c^2 n_4 = 0
    (N(J^2 q) = 0, q = t^2 (t-c)^2).
  * II-alpha: m_j = n_{j+1}/(j+1) (j = 1..5): m_{j+2} = (c+Y) m_{j+1} - cY m_j (j = 1..3) and
    6 m_5 - 15 c m_4 + 10 c^2 m_3 = 0.
  * II-beta: the same two relations for h_j = n_{j+1} - X n_j (j = 1..5), and
    4 n_6 - (9c+6Y) n_5 + (5c^2+15cY) n_4 - 10 c^2 Y n_3 = 0 (README Sec. 3, verbatim).
  [X] `bb/check_state_identities.py`: on these relations README's own identities (Hankel minors for
  I-alpha, the degree-3 and degree-4 identities of the table for I-beta and II-alpha) vanish.
  Variants `Iai, Ibi, IIai` use README's implicit identities instead (no opening variables).
* local scalar identity, README Sec. 9 (six coefficient rows, degrees 2..7):
  t v + y (v'(0) K - v) + s t f + y s (f'(0) K - f) - beta J f = 0, v = D_z f; same at the other end.
* mutual equations, README Sec. 9: B(a,d) = B(ta,d) = B(Ja,d) = 0 for a in {f, D_z f}, d in
  {g, D_w g} (README: "all twelve equations ... must hold"), and B(a,td) = B(a,d) - B(ta,d),
  B(a,Jd) = B(Ja,d) (linear combinations of the twelve; 20 equations in all).  `mutual=9` keeps
  README's nine.  The 20 are not stronger than the twelve, but msolve is faster with them
  (Ia/Ia: 405 s with 20, not finished after 330 s with 9).
* No nonzero condition is imposed in the runs below (sat=none): the systems are empty without them.
  Available (README): c != 0; Y != 0, c; z != y; disjoint spectra (1-z-w)(1-z-y2)(1-y-w)(1-y-y2) != 0;
  u'(0) != 0; c_16 not in {y,z} (README Sec. 9; for beta c'_9 = X).

### Results
All runs: msolve 0.11.0, one thread, Groebner basis in grevlex modulo the prime (`bb/run_mod.py`,
which stops msolve at a time or memory limit), no nonzero condition imposed, 20 mutual equations,
variable order `order=fl` (opening and node variables first, coefficients of f and g last) unless
stated.  "EMPTY" = the reduced Groebner basis is [1], i.e. no zero over the algebraic closure of
F_p.  Logs: `bb/logs/`.

| system | prime | result | time | peak memory |
|---|---|---|---|---|
| I-alpha/I-alpha | 1073741827 | EMPTY (20 mutual; natural order) | 405 s | 2.8 GB |
| I-alpha/I-alpha | 1073741827 | EMPTY (order fl; also order rev: 272 s) | 278 s | 2.4 GB |
| I-alpha/I-alpha | 1073741789 | EMPTY | 337 s | 2.4 GB |
| I-alpha/I-alpha, drop localG0 | 1073741827 | NONEMPTY | 217 s | 1.0 GB |
| I-alpha/I-alpha, drop localF0 | 1073741827 | NONEMPTY | 158 s | 1.1 GB |
| I-alpha/I-alpha, drop mutual0 = B(f,g) | 1073741827 | EMPTY | 325 s | 2.4 GB |
| I-alpha/I-alpha, drop stateF0 | 1073741827 | stopped (1500 s) | | 5.2 GB |
| I-alpha/I-alpha, omit local G | 1073741827 | NONEMPTY | 127 s | 0.7 GB |
| I-alpha/I-alpha, omit both local identities | 1073741827 | NONEMPTY | 24 s | 0.2 GB |
| I-alpha/I-alpha, omit mutual | 1073741789 | NONEMPTY | 429 s | 2.4 GB |
| I-alpha/I-alpha, omit state G | 1073741789 | stopped (1500 s) | | 2.3 GB |
| I-alpha/I-alpha, 9 mutual (README's nine) | 1073741827 | stopped by me after 330 s | | |
| I-alpha/I-alpha with beta eliminated / extra consequences / saturation by (z-y)(w-y2) or the spectra product | 1073741827 | EMPTY | 867 / 351 / 300 / 297 s | 2.4-2.6 GB |
| **I-alpha/II-beta** | 1073741827 | stopped (time limit 6000 s); a rerun with a 6-hour limit was stopped by me after 6 min (change of plan) | 6001 s | 8.4 GB |
| **I-beta/I-beta** | 1073741827 | stopped (memory) | 756 s | 12.8 GB |
| I-beta/I-beta | 65521 | stopped (memory) | 486 s | 9.0 GB |
| I-beta/I-beta, implicit identities (Ibi) | 1073741827 | stopped (time, natural order) | 1501 s | 8.0 GB |
| I-beta/I-beta, implicit identities, order fl | 1073741827 | stopped by me after about 35 min (change of plan) | | 4.6 GB |
| I-beta/I-beta, saturation c | 1073741827 | killed at the 10 GB scope limit | | 10 GB |
| **I-beta/II-alpha** | 1073741827 | stopped (memory) | 670 s | 10.0 GB |
| **I-beta/II-beta** | 1073741827 | stopped (memory) | 350 s | 8.3 GB |
| **II-alpha/II-alpha** | 1073741827 | stopped (memory) | 842 s | 12.7 GB |
| II-alpha/II-alpha, limit 29.5 GB | 1073741827 | stopped by me after 92 min (change of plan), still growing | 5540 s | 25.7 GB |
| II-alpha/II-alpha, implicit identities | 1073741827 | stopped (time) | 1501 s | 8.0 GB |
| **II-alpha/II-beta** | 1073741827 | stopped (memory) | 421 s | 8.3 GB |
| **II-beta/II-beta** | 1073741827 | stopped (memory) | 2093 s | 12.5 GB |
| one state only: I-alpha/none, II-alpha/none, II-beta/none | 1073741827 | stopped (3000 s; 9.5 GB; 9.5 GB) | | |
| no state (local identities and mutual only), with and without saturation | 1073741827 | killed at the 30 GB scope limit | | 30 GB |

Reading of the table:
* [M] I-alpha/I-alpha (not one of the seven open pairs; README Sec. 10 quotes it as excluded by
  earlier closed systems [Q]) is empty modulo 1073741827 and 1073741789: a check that the encoding
  is not too weak to exclude anything, consistent with the earlier exclusion.
* [M] Deletion controls on I-alpha/I-alpha: dropping the single equation localG0 (degree-2 row of
  the second end's local identity) or localF0 gives zeros modulo 1073741827; dropping all of one end's
  local identity also gives zeros; dropping one mutual equation (B(f,g)) leaves the system empty (the
  20 mutual equations are linear combinations of README's twelve, so this redundancy is expected).
  So the exclusion of I-alpha/I-alpha depends on both local scalar identities of README Sec. 9.
* The seven open pairs: see the table; a pair is "not reached" when msolve stopped at the time or
  memory limit before finishing.

### Controls
* [M] `bb/control_bridge.py`: README's algebraic control (z = s = 0, y = 13 a root of K/t modulo 17,
  u = K/(t-y), f = J(u/t)): the six local rows vanish; the four-row kernel and the displacement
  matrices give the opposite eigenvalues 6 and 9 (as in README Sec. 9); for both assignments all 20
  mutual equations of gen_bb2.py vanish modulo 17.  This checks the local and mutual equations as
  encoded here, not the state relations.
* [M] `bb/control_random_local.py` (log `bb/logs/control_random_local.log`): modulo 10007, for
  random z, y, s and each eigenvalue beta in F_p of Phi = (D_y + 1)(D_z + s) on V_6, the eigenvector f
  (f_1 = 1) satisfies the six local rows of gen_bb2.py, and README's recovery from the plane alone
  (opposite plane U' = Ann(U + JU), matrices H, T of README Sec. 9) gives L = T H^-1 = diag(z, y) in
  the basis (f, u = D_z f + s f), as README Sec. 9 states.  So the local rows encode README's
  identity, also away from the special control z = s = 0.
* [X] `bb/check_state_identities.py` (above) for the state relations.
* [Q] The I-alpha relation m_{j+1} = c'_4 m_j holds numerically on the right stage-nine rows of the
  three stored 25-stage methods (ChatGPT's `tableaux.py`, `cgpt/order14-24/checks.log`, lines 43-70).
  Its encoding in gen_bb2.py is the same relation.
* No real object with two type-B ends of this shape is available: the three stored 25-stage
  methods have tight right ends of type A (I-alpha, F2) and non-tight left ends (ChatGPT's
  `tableaux.py`), and the 19-stage order-12 methods have different cuts (README Sec. 11).

## Workstation runs and resources
Workstation folder `~/rk_o14branches/` (cores 16-23 only, one thread per process; msolve under
`systemd-run --scope -p MemoryMax=...`, Singular under `ulimit -v`).  Peak memory per run is in the
tables and logs.  Python on the workstation: a venv with python-flint 0.9.0 and sympy 1.14.

## Files
* `cgpt_copy/`: copies of the ChatGPT programs used (unchanged; `SHA256SUMS`).
* `b1/gen_b1.py`: writes the branch-1 polynomials `b1/b1_polys.txt` with ChatGPT's routines.
* `b1/b1_polys_sat.txt`, `b1/lcD.txt`: the same with the saturation equation T c Y (Y-c) lc_Y(D) - 1.
* `b1/mk_ms.py`: msolve input with coefficients reduced modulo the prime.
* `b1/msolve_bigint_demo.py`, `b1/demo/`: the msolve big-integer defect.
* `b1/sing_b1_modp2.sing`, `b1/sing_b1_sat.sing`: Singular checks modulo 536870909 (dimension,
  saturation, b-eliminants of degree 139 and 97); log `b1/logs/sing_b1_sat.log`.
* `b1/b1_msolve_worker.py`, `b1/parse_short.py`, `b1/b1_combine.py`, `b1/elim/`: b-eliminant modulo
  43 primes and its reconstruction `b1/b1_e.txt`; log `b1/logs/elim_workers.log`.
* `b1/b1_orbits.py`: orbits and prefix tests; log `b1/logs/b1_orbits.log`.
* `b1/b1_control.py`: positive control; log `b1/logs/b1_control.log`.
* `b1/b1_stdQsat.sing`: exact standard basis over Q of the saturated ideal and the test e in I_sat
  (see Status of branch 1).
* `bb/gen_bb2.py`: the B-B systems; `bb/run_mod.py`: msolve runs modulo a prime with limits;
  `bb/control_bridge.py`, `bb/check_state_identities.py`: controls; `bb/gen_one.py`,
  `bb/oneend_elim.py`, `bb/loc_elim.py`, `bb/local_solve.py`, `bb/ms2sing.py`: exploratory tools
  (one-end systems, eliminations, Singular scripts); logs in `bb/logs/`.
* `run_all.sh`: reproduces everything (see the times there).

## Jobs left running (workstation `~/rk_o14branches/`, 2026-12-09 about 16:30 +03)

**Update 2026-12-11, same as in the Summary (superseded later the same day: completeness is now
[X], see "Branch 1: exact chain completed (2026-12-11)"; none of the jobs below is running)** (from `../../SUPERVISOR_STATE.md` and `../../../FUTURE_TASKS.md`): the 600-prime chain failed at the rational reconstruction and was rerun with 1200 primes; `b1_homog_Ip.sing` stopped at its 25 GB cap and was not rerun; Singular's `verifyGB` segfaulted three times on this input; the remaining test, `b1_gb_verify3.sing` (std(G) over Q, comparison of leading monomials), was still running on 2026-12-11 (FUTURE_TASKS.md, High item "Order 14 with 24 stages"). So the completeness of the branch-1 list is still [M].

* `b1_exact_chain.sh`, PID 1786170 (core 16, address space 32 GB): the exact completeness chain of
  branch 1 (reconstruction from 600 primes, then Singular's final test, dehomogenization,
  saturation, FGLM).  Log `b1_exact_chain.log`; success = the lines
  "VERIFIED: Groebner basis of homog(I) written", "e divides squarefree part: 1",
  "squarefree part divides e: 1" and CHAIN_DONE.  At 16:40 the Chinese remaindering over 600 primes
  (18000 bits, 467,698 coefficients) was done; the rational reconstruction runs in pure Python
  (estimated 1-3 hours, two passes); the duration of the exact verification (`verifyGB` on 776
  elements with coefficients of about 8000 bits) is unknown.  If the reconstruction were not
  stable over the last 25 primes the chain stops with an AssertionError (then more primes are
  needed).
* `b1_homog_Ip.sing`, PID 1628761 (core 21, `ulimit -v` 25 GB): Singular's own single-core `modStd`
  on homog(I'), then dehomogenization, the e m^k membership tests and the basis written to
  `b1_homog_Ip_GB.txt`.  If it finishes first, run `b1_post_sat.py` on its dehomogenized basis
  (as in the chain).
No B-B job is running.  All other jobs were stopped by their PIDs.

## Peak memory
msolve B-B runs up to 25.7 GB (II-alpha/II-alpha); the Singular combination with `chinrem` over 300
primes 27 GB (stopped; Singular forked about 60 helper processes, which were stopped too);
branch-1 msolve eliminant workers below 2 GB each; Singular modulo-p checks below 3 GB.
