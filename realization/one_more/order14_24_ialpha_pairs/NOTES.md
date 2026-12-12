# Order 14 with 24 stages: the B-B pairs I-alpha / I-alpha, I-alpha / I-beta and I-alpha / II-alpha

Date: 2026-12-12. One agent, for the realization supervisor. Not checked by anyone else yet.

**Result.** In ChatGPT's case split for order 14 with 24 stages (linear problems; `cgpt/order14-24/README.md`,
Section 10, item 4; B-B setup in `cgpt/order14-24/bb/README.md`), the three B-B state pairs
**I-alpha / I-alpha, I-alpha / I-beta and I-alpha / II-alpha are excluded over every field of characteristic 0**
[P, given the residue computations below and the quoted inputs of Section 5]. The argument is the one of round 5
(`cgpt/order14-24/round5.md`, FINDINGS 213), with the II-beta opening test replaced by the I-alpha, I-beta and
II-alpha opening tests. Until now these three pairs rested only on a computation in an older model that showed
emptiness modulo one prime and was never checked (`../order14_proof7/NOTES.md`, Sections 1 and 2b; flagged by
`../../checks/o14_casesplit_a/CHECK.md`, correction 2, and `../../checks/o14_casesplit_b/CHECK.md`, item 3).

Labels: [P] proved by hand here; [X] exact computation over Q; [M] exact computation in a finite field;
[Q] quoted (location given). Notation as in `cgpt/order14-24/README.md` Sections 1, 3, 9 and `bb/README.md`:
B(f,g) = integral of f(t) g(1-t) over [0,1], J = integration from 0, V_k = span(t, ..., t^k),
K = t - 27t^2 + 225t^3 - 825t^4 + 1485t^5 - 1287t^6 + 429t^7, D_z v = (t - z) v' + z v'(0) K'.
At the I-alpha source end: D, T = normalized double and simple bridge nodes, c = physical opening scale, s, beta =
scalars of the local identity (D_y + 1)(D_z f + s f) = beta f, f = the polynomial of the source plane;
L = the opposite node operator, S + I, t = tr(S + I), b = tr(L(S + I)), tau = det(bI - tL) (the reflected trace).
g = the polynomial of an opposite eigenline; m_j = B(Jg, t^j), j = 1..6, = the physical moments of the
opposite stage-nine functional up to one common factor. F = the degree-422 eliminant of round 5
(`cgpt/order14-24/bb/round5/ia-eliminant.txt`), p = 1,000,003, D0 = 522782.

## 1. Why the round-5 description of the I-alpha source does not depend on the opposite state [P, Q]

Put the I-alpha end on the side whose stage-nine functional N determines f by N = B(Jf, .) (reflection allowed,
README Section 9). The chain of round 5 is:

1. The I-alpha source curve C(D,T) (bidegree (36,18)) and the scale c come from the source recurrence with
   normalized moments n_j = j(j-1) (j = 3..6), n_2 = 2(1+d), d != 0, and DT(D-1)(T-1)(D-T) c != 0
   (`bb/README.md`, "I-alpha") [Q]. Only the source end enters.
2. Round 3 shows C_T != 0 and a single scale formula c = A/B, B != 0, at every admissible point
   (`round3.md`, "Both node projections on the I-alpha source" and the paragraph after it) [Q]. I read the
   verifier `bb/round3_singular_ia.py`: each critical orbit is excluded by a guard, by the section D + T = 1
   (excluded "for every opposite opening", `round3.md`, table of sections), by coprime scale rows, or by
   "trace a unit" (tau != 0). No opening test of the opposite end is used. Although the sentence in round3.md
   says "every surviving I-alpha/II-beta point", the argument applies verbatim to every opposite state.
   Check B of round 5 (`../../checks/o14_round5_b/CHECK.md`, Section 2) rechecked the critical fibres modulo two
   primes using only tau and the guards [M].
3. The identity tau U = H C_T in Q(C), the factorization of H, irreducibility of F, the small and multiple
   fibres of H (no admissible zero of tau), and the support identity (T - t*) U = (U_17/C_18) C over Q[D]/F
   (`round5.md`, first three sections; checked twice, FINDINGS 213) [Q]. They involve only C, tau, the scale and
   the source guards.
4. tau = 0 is necessary for every opposite state. It is the scalar identity of the **opposite B block** at its
   double eigenline (README Section 9, last part: "The opposite scalar identity admits a test before adjoining
   any eigenvalue"). Section 9 derives the plane U = T_6(12), the identities (C - D)W = M AW + vK and
   (C - D)AW = (I + M) A^2 W, the local scalar identity and the opposite plane U' = Ann_{V_6}(U + JU) for a B end
   using only: type B (T_5(11) = 0), the dimensions and pivots of Section 1 (d_4 = 3; Piv F_5, F_6, F_7 =
   2..6, 2..8, 2..10; dim E_5 = 11, dim T_5(9) = 2), which are the same for all four states I-alpha, I-beta,
   II-alpha, II-beta (README Section 1, [Q]), and T'_4(8) = 0, valid "in a non-gamma opening", that is in all four
   states. I found no step that uses the opening state of either end beyond this [P, reading of Section 9].
   The opening state of the opposite end enters **only** through README Section 3, as conditions on the
   opposite functional N' = B(Jg, .).

Hence [P, Q]: for every opposite state, every admissible source point of a B-B pair with an I-alpha end lies above
a root delta of F, with T = t*(delta) and c, s, beta, f, the opposite plane, L and both eigenlines defined over
the field K = Q[D]/(F) (D -> delta); tau = 0 there, t != 0, and the two eigenvalues w = b/t and Y = tr L - w are
distinct elements of K. The simple opposite node is w or Y (two assignments); its eigenline gives g, defined over
K up to a factor, and the opposite functional is B(Jg, .) up to a factor (Section 9). It remains to show that,
for both assignments, the moments m_j of g violate the opening conditions of I-alpha, of I-beta and of II-alpha.

## 2. The opening tests [X, P]

`code/derive_openings.py` (log `logs/derive_openings.log`, output `data/opening_relations.json`). From the
opening data of README Section 3 [Q] (opening I: F(h) = h'(1) + d h'(0); opening II: F(h) = h(k) - a h(1),
a = k^3(6k^2 - 15k + 10); alpha: N(Jh) = lam F(h) on V_5; beta: N((t - x)h) = lam F(h) on V_5 and N(J^2 q) = 0,
q = t^2(t-1)^2 in opening I) the script derives the normalized moments v_j = N(t^j), j = 2..6, at unit opening
scale, including lam = 0 and every value of x, k, d [P, X]:

- I-alpha: v_j = lam j(j-1) for j = 3..6, v_2 = 2 lam (1+d).
- II-alpha: v_j = lam j(k^{j-1} - a).
- I-beta: v_{j+1} = x v_j + j lam (j = 2..5) and 60 N(J^2 q) = 2v_6 - 6v_5 + 5v_4 = LP(x) v_2 + LD(x) lam with
  LP = x^2(2x^2 - 6x + 5)/60, LD = (2x - 1)(2x^2 - 2x - 1)/60, gcd(LP, LD) = 1 [X]; so at every x the solutions
  are (v_2, lam) proportional to (LD, -LP).

Physical moments are m_j = c'^j v_j up to a common factor (c' != 0 the opposite opening scale). A polynomial in
m_2..m_6 that is homogeneous of fixed degree and fixed index sum and vanishes on the normalized family vanishes on
every physical moment vector [P]. For degrees 2, 3, 4 the script computes the **complete** space of such relations
by a nullspace over Q: 51 relations for I-alpha, 7 for I-beta, 7 for II-alpha [X]. It also checks [X] that the
README Section 3 identities of degrees 3 and 4 for I-beta and II-alpha lie in these spaces, that the II-alpha
cubic equals 43200 times the Hankel determinant of m_j/j (j = 2..6) (two geometric sequences), and that the three
2x2 Hankel minors of e_j = m_j/(j(j-1)) (j = 3..6) vanish on I-alpha. Every relation is a necessary condition, so
**a nonzero value of any one of them excludes the state.** A second, direct I-beta test is used as a cross-check:
common roots c' != 0 of 2m_6 - 6c'm_5 + 5c'^2 m_4 and the four 3x3 minors of the linear system
m_{j+1} - X m_j - j c'^{j+1} H = 0 (j = 2..5) in (X, H, 1).

## 3. The computation at the degree-one place [M]

`code/ialpha_place.py` (pure Python, exact arithmetic modulo p; every division asserts a nonzero residue). It is
an adaptation of the checked Python place check of round-5 check A
(`../../checks/o14_round5_a/code/placecheck_py.py`), with the opposite plane computed from the one-end rows
B(f,.), B(tf,.), B(Jf,.), B(v,.) (README Section 9) and the new tests and controls. No ChatGPT code is used; data
used: the curve C as derived by check B (`../../checks/o14_round5_b/data/curve_QQ.txt`, equal to the curve of
`bb/ia.json`), the integer certificate U of `bb/round5/ia-inverse.txt.gz` (SHA-256 of the text as in round5.md;
only for t*) and F. Log: `logs/ialpha_place_1000003.log` (laptop, 0.1 s, 25 MB); the same run on the workstation
gives an identical log (`logs/ws/place_1000003.log`).

At p = 1,000,003, D0 = 522782: deg F = 422 with leading coefficient a unit, F(D0) = 0, F'(D0) = 297810 != 0;
t* = 50292 with C(D0,t*) = 0, C_T = 481575, U(D0,t*) != 0; s, beta, n_0, n_1, n_2 from the source rows (all
pivots units; d != 0); P of full degree 6 with nonzero constant, gcd(P,Q) linear, c = 667878; the source
identity holds; four-row rank 4, det H a unit, plane membership, tau = 0, t = 828861; w = 710653, Y = 556011
(distinct); spectral disjointness (1 - y - mu)(1 - z - mu) != 0; eigenvectors normalized at their t-coefficient
(a unit). These agree with round5.md and both round-5 checks.

| Assignment | D_mu g + s'g on the other eigenline, 12 joint moments | opposite scalar identity | I-alpha: 3 Hankel minors | I-beta: relations nonzero; direct test | II-alpha: relations nonzero; Hankel det | II-beta (round 5): deg r, gcd(r,q) |
|---|---|---|---|---|---|---|
| simple node w = b/t | pass | pass | 651961, 405922, 534494 | 7 of 7; gcd 1 | 7 of 7; 642149 | 3 (unit X^3 coefficient), 1 |
| simple node Y | pass | fail | 263846, 73706, 267516 | 7 of 7; gcd 1 | 7 of 7; 761717 | 3 (unit X^3 coefficient), 1 |

All 51 I-alpha relations are also nonzero on both assignments. **Every opening test fails on both assignments.**

**Controls** (same log): (i) the II-beta test reproduces round 5 (deg r = 3 with unit X^3 coefficient, deg q = 5,
gcd 1, on both assignments); (ii) five planted openings of each of the four states, with random parameters and
random scales, each passed through the inverse moment map and back, are accepted by their own test, and each
planted state is rejected by the other three tests; (iii) five random moment vectors are rejected by all four
tests; (iv) source self-control: the source functional B(Jf, .) passes the I-alpha test (all three minors and all
51 relations zero), which also confirms that the moment map is used with the orientation of the bridge;
(v) deletion control: without the opening tests, the w = b/t assignment passes every other test (plane, joint
moments, opposite scalar identity), so the opening tests are what exclude the point.

## 4. From the place to characteristic 0 [P]

F is irreducible over Q ([X], FINDINGS 213, both round-5 checks), so K = Q[D]/(F) is a field. Since D0 is a
simple root of F modulo p and p does not divide the leading coefficient of F, Hensel's lemma gives a root
delta in Z_p with delta = D0 mod p, hence a field embedding iota: K -> Q_p, D -> delta. Every quantity of
Section 1 is an element of K obtained by field operations whose divisors (C_18 U_17, the source pivot
determinant, DT, the 4x4 minor on the pivot columns of the four rows, det H, t, w - Y, the normalizing
coordinate of g) have nonzero residue at the place, so its image under iota lies in Z_p and reduces to the value
computed in Section 3. The scale needs the argument of round 5: P has full degree 6 with unit leading coefficient,
so every root of iota(P) is integral, and the char-0 scale (a common root of P and Q) reduces to the unique root
of the linear residue gcd. The kernel basis with the same free columns is unique, so it is the one reduced. Hence
each test value x in K (a Hankel minor, a relation value) satisfies iota(x) mod p = the nonzero residue printed,
so x != 0, and sigma(x) != 0 for every embedding sigma of K, that is at each of the 422 source points. Both
assignments are covered, since w, Y lie in K. With Section 1 this excludes the three pairs over every field of
characteristic 0 (a point over such a field has D algebraic over Q, a root of F). [P]

(The lifting for II-beta in round 5 needed an extra integrality argument for the opening node X; the three tests
used here are polynomial in the moments and need none.)

## 5. Further evidence [M] and the cross-check with ChatGPT's code

- **Own Julia implementation over every orbit** (`code/roots_open.jl` = check B's `roots.jl` with
  `code/opentests.jl`; check B's `iacore.jl`, `iibtest.jl` unchanged): for every irreducible factor of F modulo
  1,000,003 (degrees 1, 2, 4, 81, 128, 206), 998,244,353 (1, 2, 4, 6, 9, 31, 34, 37, 45, 253) and
  2,013,265,921 (3, 6, 22, 391), working in F_{p^k}: the source point is found as the linear gcd of C and tau in
  the fibre algebra (not from U), guards nonzero, scale gcd linear, membership, tau = 0, distinct eigenvalues,
  source self-control passes, and on **both assignments of every orbit the I-alpha, I-beta and II-alpha tests
  fail** (as does II-beta); planted controls for all four states pass. Logs `logs/ws/roots_F_*.log` (12-18 s each).
- **Second degree-one place**: at p = 998,244,353 F has the simple root 54952035 (`code/linroot.jl`,
  `logs/ws/linroot_998244353.log`); `ialpha_place.py` there gives the same verdicts with all controls
  (`logs/ws/place_998244353.log`).
- **ChatGPT's code as cross-check**: a modified copy of `bb/round5/eigenlines.py` (`code/eigenlines_open_cgptcopy.py`,
  diff `code/eigenlines_open.diff`; run in a copy of `cgpt/order14-24` on the workstation by `code/run_cgpt.sh`)
  evaluates the three I-alpha minors and the README identities of degrees 3 and 4 for I-beta and II-alpha on both
  assignments over all six residue orbits at 1,000,003: all nonzero (`logs/ws/cgpt_eigenlines.log`). Its
  unchanged assertions also passed, including equality of its recomputed data with `bb/round5/ia-roots-mod.json`
  and the round-5 deletion control (X = 958052, deleted minor 172801). (ChatGPT's file already contains an unused
  option `extra` that asserts the two cubic identities are nonzero.)

## 6. What this rests on, and what remains

- [Q] README Sections 1, 3, 9 (tight cuts and opening classification; the stage identities of the four states;
  the B-block normal form, opposite plane, node operator and opposite scalar identity), `bb/README.md` "Moments of
  the scalar identity" and "I-alpha", round 3 (C_T != 0, the global scale formula, the sections), round 5 (the
  identity tau U = H C_T, H, F irreducible, small fibres, support identity). Round 5 was checked twice
  (FINDINGS 213) with the same quoted inputs; Section 3 of the README was checked in
  `../../checks/o14_casesplit_b/` (item 5).
- New here: Section 1 (independence of the opposite state, by reading Section 9 and the round-3 verifier),
  Section 2 (opening relations), Section 3 (place computation), Section 4 (lifting, the same argument as round 5).
- Remaining for the B-B branch: ordinary II-beta / II-beta (open), and the five pairs of round 6 (conditional on
  exact fibre counts, FINDINGS 229).
- **Ready for two independent checks.** Suggested: one checker re-reads Section 9 for state independence and
  redoes the place computation with own code; one derives the opening relations independently and runs a
  different prime or place.

## Reproduction

```sh
python3 code/derive_openings.py data/opening_relations.json
gzip -dc ../../../cgpt/order14-24/bb/round5/ia-inverse.txt.gz > identity.txt   # 4 MB, not stored here
python3 code/ialpha_place.py ../../checks/o14_round5_b/data/curve_QQ.txt identity.txt \
    ../../../cgpt/order14-24/bb/round5/ia-eliminant.txt data/opening_relations.json [D0 [p]]
julia --project=<env with Nemo> code/roots_open.jl P curve_QQ.txt ia-eliminant.txt elim
```
The Julia environment is the one of round-5 check B (Nemo). `code/launch.sh` and `code/run_cgpt.sh` are the
workstation wrappers (single-threaded, memory capped at 16 GB). Cost: the Julia run at 1,000,003 took 19 s with
a peak resident set of 0.65 GB (Julia and Nemo included); the Python place check 0.1 s and 25 MB.
