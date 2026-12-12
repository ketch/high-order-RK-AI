# Check A: the B-B pairs I-alpha / I-alpha, I-alpha / I-beta, I-alpha / II-alpha (order 14, 24 stages)

Checker A, 2026-12-12. Claim checked (`realization/one_more/order14_24_ialpha_pairs/NOTES.md`, "the author's notes"
below): in ChatGPT's case split for order 14 with 24 stages (linear problems; `cgpt/order14-24/README.md`,
Section 10, item 4), the three B-B state pairs I-alpha / I-alpha, I-alpha / I-beta and I-alpha / II-alpha are
excluded over every field of characteristic 0. Checker B works independently; there was no contact with it.

Labels: [P] proved by hand (here: by my reading), [X] exact computation over Q, [M] computation modulo a prime,
[Q] quoted (location given). Notation as in the author's notes: B(f,g) = integral of f(t) g(1-t) over [0,1],
J = integration from 0, V_k = span(t, ..., t^k), K = t - 27t^2 + ... + 429t^7, D_z f = (t-z)f' + z f'(0) K',
kappa = B(K,1) = 1/56. Source (the I-alpha end): normalized double and simple nodes D, T, scale c, y = 1 - cD,
z = 1 - cT, scalars s, beta of the local identity (D_y + 1)(D_z f + s f) = beta f, u = D_z f + s f.
Opposite side: L = node operator on the opposite plane, S + I its displacement operator, t = tr(S + I),
b = tr(L(S + I)), tau = det(bI - tL) (the reflected trace). g = an opposite eigenline polynomial,
m_j = B(Jg, t^j) (j = 1..6) its physical moments. F = the degree-422 eliminant of round 5
(`cgpt/order14-24/bb/round5/ia-eliminant.txt`), K_F = Q[D]/(F), p = 1,000,003, D0 = 522782.

## Verdicts

| Item | Verdict |
|---|---|
| 1. State independence of the round-5 source description and of tau = 0 | [P] **Confirmed** by my own reading of README Sections 1, 5, 9, bb/README ("Moments of the scalar identity", "I-alpha"), round 3, round 4 ("An explicit trace divisor"), round 5 and the round-3 verifiers. No step uses a property of II-beta. One wording point, no error (see 1). |
| 2. Place computation at p = 1,000,003, D0 = 522782, own code | [M] **Confirmed.** Every number in the author's Section 3 table is reproduced: t* = 50292, c = 667878, tau = 0, t = 828861, w = 710653, Y = 556011, the six I-alpha minors, both II-alpha Hankel determinants; both assignments fail all three opening tests. t* is identified **without** the certificate U. Same result at the author's second place (p = 998,244,353, D0 = 54952035). Positive and deletion controls pass. |
| 3. Lifting to characteristic 0 | [P] **Confirmed**, given the quoted inputs (F irreducible; the support identity of round 5). All divisors that occur are listed below; every one has a nonzero residue at the place. The scale and t* are integral for reasons I state explicitly. |
| Overall | **The statement holds** as stated in the author's notes, with the same quoted inputs as round 5 (FINDINGS 213). No correction to the mathematics; two small wording points (below). |

Statement that holds [P, M, Q]: let a B-B pair have one I-alpha end. Every admissible point of the I-alpha
source that passes the reflected trace lies above a root of F, with all coordinates in K_F [Q, round 5]; at each
of the 422 such points both opposite eigenline assignments violate a necessary condition of each of the opening
states I-alpha, I-beta and II-alpha (the I-alpha Hankel minors, the II-alpha 3x3 Hankel determinant of m_j/j and
README identities, the README I-beta identities of degrees 3 and 4). Hence the pairs I-alpha / I-alpha,
I-alpha / I-beta and I-alpha / II-alpha have no point over any field of characteristic 0. The conclusion rests on the
inputs quoted in round 5 (README Sections 1, 3, 9, 11; bb/README; round 3: C_T != 0 and the global scale formula at
admissible points; round 5: tau U = H C_T, F irreducible, small fibres, support identity), as FINDINGS 213 does.

## 1. State independence [P]

I re-read the chain and asked at each step what is assumed about the **opposite** end.

- **Where f comes from.** README Section 9 (paragraph "Let f be the polynomial of W_z") identifies the
  projective class of the plane polynomial f with the stage-nine functional of the adjacent end, N = B(Jf, .),
  using only: AW_z in T_7(15) nonzero at 16, R'_6(9) one-dimensional (pivots of F_5, F_6, F_7 = 2..6, 2..8,
  2..10), and the injectivity of f -> B(Jf, .) on V_6. The pivot sets, d_4 = 3, dim E_5 = 11 and dim T_5(9) = 2 are
  stated in Section 1 for all four states I-alpha, I-beta, II-alpha, II-beta [Q]. "All conclusions apply after
  reflection", so in any pair with an I-alpha end one may place that end as the source.
- **The B-block normal form** (Section 5: double node with a length-two chain, simple node, disjoint spectra;
  Section 9: a_{16,15} != 0, c_16 != y, M_21 != 0, the plane <f, D_z f>, the opposite plane
  U' = Ann_{V_6}(U + JU), the node operator, the four-entry formula, nonzero endpoint derivatives) uses type B of both
  ends (T_5(11) = 0), the dimensions above, and T'_4(8) = 0 "in a non-gamma opening". All four states are non-gamma
  [Q, Section 1]. No other property of the opening state enters. In particular the chain argument for
  (y - c_16) a_{16,15} != 0 uses dim E'_4 = 8 and T'_4(8) = 0 only.
- **tau = 0.** It is the integrated scalar identity of the **opposite B block** at its double eigenline
  (Section 9, last part; bb/README "The opposite test used below is coordinate independent"). Its derivation is the
  same identity (C - D)W = M AW + vK that gives the source's own scalar identity, applied at the reflected block; it
  needs only that the opposite end has type B. So tau = 0 is necessary for every opposite state.
- **Round 3.** I read `bb/round3_singular_ia.py` and `bb/round3_node_sections.py`. Every critical orbit of C_D and
  C_T is excluded by a guard, by the section D + T = 1, by "C has degree 17 there and the derivative gcd is one", or
  by `test_scale`, which returns success only when plane membership holds and the **trace** is nonzero
  (`bb/exceptional_elim.py`, lines 44-65). The section D + T = 1 and the other I-alpha sections are excluded by the
  same `test_scale` (trace) or by coprime scale rows. No opposite opening test is called. The table heading in
  round3.md says "for every opposite opening". The sentence "On every surviving I-alpha/II-beta point ... both C_D and
  C_T are nonzero" (round3.md, "Both node projections on the I-alpha source") is narrower than what the verifier
  proves; the argument is the same for every opposite state.
- **Round 4** ("An explicit trace divisor", "Global sizes"): the section T and its degree bound count "source points
  after requiring the reflected trace, before imposing a particular opposite opening".
- **Round 5**, first three sections: tau U = H C_T in Q(C), the factorization of H, F irreducible, the small and
  multiple fibres (guard G = T(T-1)(T-D) A C_T^2, source guards only) and the support identity involve only C, tau,
  the scale and source guards. The II-beta test appears only in "Tests on both reflected eigenlines".

Conclusion [P]: the description "one admissible point above each root of F, coordinates in K_F, tau = 0, t != 0,
two distinct eigenvalues w = b/t, Y = tr L - w in K_F" holds for every opposite state. The opposite state enters only
through the conditions of README Section 3 on N' = B(Jg, .). Both assignments are tested, so it does not matter
which eigenline is the simple one.

Wording points (no change to the result): (a) the author's Section 1, item 2, already notes the round-3 sentence
"I-alpha/II-beta"; I agree with the reading. (b) The sources of lam != 0 in alpha (the normalization n_j = j(j-1) of
the source) and of d != 0 are the opening classification [Q, README Section 3: "The proportionality in beta may be
zero", implying not in alpha; bb/README "I-alpha"]. The opposite tests do not need either: they hold at lam = 0 and
every d, x, k (derive_a.py, item 4).

## 2. The place computation with my own code [X, M]

`code/derive_a.py` (SymPy, exact over Q; log `logs/derive_a.log`; 6 s, 100 MB) and `code/place_a.py` (pure
Python modulo p; logs `logs/place_a_1000003.log`, `logs/place_a_998244353.log`; 0.1 s, 22 MB each). Neither
imports or copies author or ChatGPT code. Inputs: the curve C(D,T) as reconstructed by round-5 check B
(`../o14_round5_b/data/curve_QQ.txt`, equal to `bb/ia.json`), used only to list the candidate T in the fibre over
D0, and F. The certificate U is not used.

From the definitions [X] (`derive_a.py`): K(1) = K'(0) = 1, B(K, t^j) = 0 (j = 1..6), kappa = 1/56,
B(K', g) = kappa g'(0) on V_6, B symmetric; moment matrix B(Jt^i, t^j) = i!j!/(i+j+2)!. I expanded
(D_y + 1)(D_z f + s f) - beta f with f = Mom^{-1}(c^j n_j), n_j = j(j-1) (j = 3..6), n_2 = 2(1+d), n_1 free, and
found: in moment rows divided by c^j, rows 3..6 are free of c, rows 5, 6 free of d and n_1, row 4 free of n_1 (these
four rows coincide with the bb/README recurrence, a side check); every monomial residual coefficient has formal
c-degree 8 and is divisible by c; the c^8 coefficient of the t^6 coefficient is -818113776480 DT. Opening tests
derived from README Section 3 definitions: I-alpha v_2 = 2 lam(1+d), v_j = lam j(j-1); II-alpha
v_j = lam j(k^{j-1} - a); I-beta v_{j+1} = x v_j + j lam (j = 2..5), 60 N(J^2 q) = 2v_6 - 6v_5 + 5v_4. On the
physical families m_j = mu c'^j v_j the following vanish identically [X]: the three Hankel minors of m_j/(j(j-1))
(j = 3..6); the 3x3 Hankel determinant of m_j/j (j = 2..6); the README identities of degrees 3 and 4 for I-beta and
for II-alpha; the direct I-beta system (rows m_{j+1} - X m_j - jH c'^{j+1}, j = 2..5, and
2m_6 - 6c'm_5 + 5c'^2 m_4). So each is a necessary condition, for every lam (including 0), d, x, k.

At the place (`place_a.py`) [M]:

- deg F mod p = 422, F(D0) = 0, F'(D0) = 297810. C(D0, T) has full degree 18, leading coefficient 792954, and is
  squarefree; its F_p-roots are T = 50292 and 620925.
- For each root, rows 6, 5 give (s, beta), row 4 gives d, row 3 gives n_1 (each by a nonzero pivot); the six
  residual coefficients, as polynomials in c, are interpolated at 12 points (checked at 3 more), divided by c, and
  their gcd is taken. Control: at three random T off the curve the gcd is 1.
- **T = 50292**: s = 823251, beta = 325495, d = 545976, n_1 = 136801; gcd linear, c = 667878 (y = 450867,
  z = 180392); the full identity (D_y + 1)(D_z f + s f) = beta f holds coefficient by coefficient. Source
  self-control: m_j(f)/c^j = j(j-1) for j = 3..6 and the three I-alpha minors of B(Jf, .) are 0 (orientation of
  the moment map confirmed). Opposite plane = kernel of the four rows B(f,.), B(u,.), B(Jf,.), B(Ju,.) on V_6,
  rank 4 (pivots on t..t^4). H(v,a) = B(v',a) - kappa v'(0) a'(0), T_0(v,a) = B(tv',a), L = T_0 H^{-1}
  (det H a unit); S maps the plane into itself; **t = 828861, b = 789143, tau = 0**; w = b/t = 710653,
  Y = tr L - w = 556011, w Y = det L, w - Y a unit; the four spectral differences 1 - lambda - mu are units. Each
  eigenline g is checked directly: D_mu g pairs to zero with f, u, Jf, Ju.
- **T = 620925**: all divisors are units and tau = 682753 != 0 (fails the reflected trace).

| Assignment | 12 joint moments | opposite scalar identity | I-alpha: 3 minors | I-beta: README identities; direct test | II-alpha: Hankel det; README identities |
|---|---|---|---|---|---|
| simple node w = 710653 | all 0 | pass | 651961, 405922, 534494 | 455480, 747867; no common c' (gcd 1, quadratic of degree 2) | 642149; 753580, 623867 |
| simple node Y = 556011 | all 0 | fail | 263846, 73706, 267516 | 704952, 839524; gcd 1 | 761717; 75682, 826819 |

Every opening test fails on both assignments [M]. The minors and Hankel determinants equal the author's values.

Controls [M]: (i) five planted points of each of I-alpha, I-beta, II-alpha (random parameters, random opposite
scale and factor, random m_1), each passed through the inverse moment map and back, are accepted by their own
test and rejected by the other two; (ii) five random moment vectors are rejected by all three tests; (iii) source
self-control above; (iv) deletion control: without the opening tests the assignment w passes plane membership, the
twelve joint moments and the opposite scalar identity, so the opening tests are what exclude the point.

Second place: at p = 998,244,353, D0 = 54952035 (simple root, F' = 77221945), C(D0, .) is squarefree of full
degree with F_p-roots 37858608 and 224714003; only the first has tau = 0, with c = 235186143, w = 440406021,
Y = 930313280, and all three tests fail on both assignments, with the same minors and Hankel determinants as the
author's `logs/ws/place_998244353.log` [M].

## 3. Lifting [P]

F is irreducible over Q [Q, FINDINGS 213; both round-5 checks], so K_F is a field. D0 is a simple root of F mod p
and p does not divide the leading coefficient, so D0 lifts to delta in Z_p and D -> delta embeds K_F in Q_p.

**t\* without U.** The admissible point above delta has T = t\* in K_F [Q, round-5 support identity]. C(delta, T)
has unit leading coefficient (792954), so iota(t\*) is integral and reduces to an F_p-root of C(D0, .), that is to
50292 or 620925. At 620925 all divisors of the opposite construction are units and tau = 682753; at the K_F point
tau = 0 [Q, round 5], whose residue would be 682753 if the point reduced there. So iota(t\*) reduces to 50292, as
the author obtained from U (t\* = 50292). This is an independent confirmation of the author's t\*.

**Divisors that occur** (each printed with its nonzero residue in `logs/place_a_1000003.log`): the source guards
D, T, D-1, T-1, D-T, d; the six pivots of the moment matrix (rational constants); the 2x2 pivot of rows 5, 6 in
(s, beta); the coefficient of d in row 4 and of n_1 in row 3 (these correspond to the author's "source pivot
determinant" and DT); the four pivots of the four-row kernel on columns t..t^4 (the 4x4 minor); det H; t; w - Y;
the eigenvector normalization (an entry of L - mu I) and the t-coefficient of g; integer constants 56, factorials up
to 13!, j, j(j-1), 5. The author lists the same set, with C_18 U_17 in place of my identification of t\* through
the trace.

**Scale.** The K_F scale c is a common root of the six residual coefficients divided by c. These have coefficients
in Z_p (all divisors above are units), formal degree 7 after the division, and the top coefficient of the t^6 one is
-818113776480 DT, a unit at the place. So iota(c) is integral and reduces to a root of the residue gcd, which is
linear with root 667878 != 0. (The author argues with the theta row P of degree 6; the two arguments are
equivalent.)

**Test values.** With these, s, beta, d, n_1, c, the kernel basis (identity on the free columns, unique given the
pivot set), H^{-1}, L, S + I, w, Y and the eigenvectors are elements of K_F whose images under iota lie in Z_p and
reduce to the residues computed. Each test value (a minor, a determinant, a README identity) is a polynomial with
p-integral rational coefficients in m_1..m_6, so its image reduces to the printed nonzero residue; it is nonzero in
K_F, and nonzero at every one of the 422 conjugate points (apply any embedding sigma of K_F: sigma(x) = 0 would give
x = 0). Since the tests are necessary conditions at every opposite parameter value, both assignments at every
admissible point fail I-alpha, I-beta and II-alpha. [P]

The I-beta direct test is used only as a cross-check; its lifting would also work (the quadratic
5c'^2 m_4 - 6c'm_5 + 2m_6 has unit leading coefficient 5m_4 = 239449 resp. 79564), but the two README identities
already suffice.

## Open items and what was not done

- The workstation was unreachable during this check, so I did not rerun the author's orbit-by-orbit Julia
  computations (all residue orbits of F at three primes) or ChatGPT's `eigenlines.py` copy. They are not needed for
  the proof (one simple place plus irreducibility of F), only as further evidence.
- I did not recheck the quoted inputs (README Sections 1, 3, 9, 11; bb/README; round 3's C_T != 0 and the global
  scale formula; round 5's identity tau U = H C_T and support identity). They are the same inputs as FINDINGS 213.
  Round 3's critical-fibre treatment remains [Q] in the project, apart from the modular recheck in
  `../o14_round5_b/CHECK.md`, Section 2.
- Not checked here: the author's complete relation spaces of degrees 2-4 (51, 7, 7 relations,
  `data/opening_relations.json`); I used only the relations named above, which suffice.

## Reproduction

From this folder (laptop, seconds):
```sh
python3 code/derive_a.py >| logs/derive_a.log
python3 code/place_a.py ../o14_round5_b/data/curve_QQ.txt ../../../cgpt/order14-24/bb/round5/ia-eliminant.txt \
    522782 1000003 >| logs/place_a_1000003.log
python3 code/place_a.py ../o14_round5_b/data/curve_QQ.txt ../../../cgpt/order14-24/bb/round5/ia-eliminant.txt \
    54952035 998244353 >| logs/place_a_998244353.log
```
Both scripts exit with status 0 only if every assertion holds (the last log line is "ALL CHECKS PASSED" or
"ALL DERIVATIONS OK"). Requirements: Python 3, SymPy (for `derive_a.py` only).
