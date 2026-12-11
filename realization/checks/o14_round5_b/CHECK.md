# Check B of round 5: I-alpha / II-beta for order 14 with 24 stages

Checker B, 2026-12-11. Claim checked (cgpt/order14-24/round5.md, README.md headline and Section 10.4,
bb/README.md table): **the B–B pair I-alpha / II-beta is excluded over every field of characteristic 0.**
Approach: independent computation with my own code (Julia/Nemo on the workstation, SymPy and a FLINT C
program on the laptop). No ChatGPT code was imported or run. ChatGPT's data files were used only for
comparison after my own results were computed (the curve string and moment formulas in `bb/ia.json`, the
eliminant `bb/round5/ia-eliminant.txt`).

Labels: [P] proved, [X] exact computation, [M] modulo a prime, [Q] quoted, [H] heuristic.
Primes used: p1 = 998,244,353 and p2 = 2,013,265,921 (both new; not 1,000,003 nor 1009..1031).

## Verdicts

| Claim (ChatGPT) | Verdict |
|---|---|
| Moment form of the local scalar identity (bb/README, rows j = 2..6 and row 1) | [X] **Confirmed.** Derived symbolically from the polynomial identity (D_y+1)(D_z f + s f) = beta f. |
| I-alpha source curve C(D,T) of bidegree (36,18), the only factor of the scale resultant off the guards | [X] **Confirmed over Q.** Res_c(P,Q) = const * C * D^21 T^21 (D-1)^7 (T-1)^6; C irreducible over Q, bidegree (36,18), equal (up to a scalar) to the curve in `bb/ia.json`; s, beta, n_0..n_6 also equal. |
| Admissible I-alpha points passing the reflected trace: 422 points above the degree-422 factor F, one unique T per root | [M] **Confirmed at p1 and p2** (independent eliminant, see 2). Independent of round 3: critical and singular fibres were rechecked mod p1, p2. |
| F agrees with `ia-eliminant.txt` | [M] **Yes**: F mod p divides my numerator to the exact power 1, at both primes. |
| Small factors (D-1)^3, 2D^2+3D+2, sextic^2 of H carry no admissible trace zero | [M] **Confirmed** (in my norm they occur, with different multiplicities, together with D^12 and (3D^2-3D-2)^2; every trace zero above them violates a guard). Not a contradiction: H and my norm are different objects (see 2). |
| F irreducible over Q (one Galois orbit of 422 points) | [X] **Confirmed** twice: degree patterns modulo 4 primes leave no proper factor degree; FLINT `fmpz_poly_factor` returns F irreducible. |
| At each root: one assignment passes the opposite scalar rows, the other fails; both fail the II-beta opening | [M] **Confirmed on every orbit at p1 (10 orbits) and p2 (4 orbits)**, with my own II-beta test and also with ChatGPT's two generators r, q recomputed by my code (whose necessity I verified symbolically). |
| Deletion control | [M] **Confirmed**: dropping the II-beta opening test, the assignment w = b/t passes the four-row rank, plane membership, all twelve joint moments and the opposite scalar rows on every orbit at both primes. |
| Characteristic-zero conclusion | **Not independently established by this check.** My evidence for the exclusion of the 422-point orbit and for completeness is [M] at two primes plus [X] irreducibility. The passage to characteristic 0 rests on ChatGPT's exact inverse identity tau U = H C_T (1,196 fibres) and its lifting argument at the place D = 522782 mod 1,000,003 [Q]; I did not check either. I reproduced the numerical inputs of the same kind of lifting argument at a new degree-1 place (p1 has a linear factor of F): unique T, unit denominators, the X^3 coefficient of r nonzero, gcd(r, q) = 1. |

No error was found in round 5. One point of wording: the II-beta test excludes the degenerate openings
k = c'_6/c'_4 in {0, 1} (where the stage-seven row vanishes on V_5 and the beta condition is empty).
These are excluded by the opening-II guard k(k-1) != 0 [Q] (interior/README.md, line 85: "with k≠0,1 in
II"). Without that guard every moment vector would pass (my first run showed this: 5 spurious roots
with Y = 0 or Y = c for random moments).

## 1. Source equations and curve [X]

Definitions used [Q]: README Sections 1, 3, 9 and bb/README.md: pairing B(t^i,t^j) = i!j!/(i+j+1)!,
K = t - 27t^2 + 225t^3 - 825t^4 + 1485t^5 - 1287t^6 + 429t^7, D_z v = (t-z)v' + z v'(0) K',
m_j(f) = B(Jf, t^j), I-alpha normalization n_j = m_j/c^j with n_j = j(j-1) (j = 3..6), n_2 = 2(1+d),
n_1 and n_0 = theta free (interior/README.md line 85 gives the same form), D = (1-y)/c, T = (1-z)/c.

- `code/derive.py` (log `logs/derive.log`): K(1) = K'(0) = 1, B(K,t^j) = 0 for j = 1..6, kappa = 1/56;
  m_j(E) for j = 2..6 equals the stated three-term recurrence exactly; row 1 equals the stated
  D[cT Jf(1) + (s-2)theta + (1-cT) kappa f_1] - 2T theta - [2(s-3)+beta] n_1 (times c); the weights of
  theta in m_1..m_6 are 54, -675, 3300, -7425, 7722, -3003.
- `code/curve.jl` over Q (log `logs/ws/curve_QQ.log`): rows 5, 6 solve for s, beta with denominator D-1;
  rows 4, 3, 2 give n_2, n_1, n_0 (denominators D T). P(c) has constant leading coefficient -90090 and
  Q(c) leading coefficient -4864860 D T, so the fixed-degree resultant has no degree drop off the guards.
  The exact factorization (FLINT) is
  Res_c(P,Q) = const * C(D,T) * D^21 * T^21 * (D-1)^7 * (T-1)^6, with C irreducible of bidegree (36,18).
  C equals ChatGPT's curve up to a scalar; s, beta and n_0..n_6 agree with `bb/ia.json`. The same holds
  mod p1 and p2. Stored: `data/curve_QQ.txt` (lines "i j coeff" for D^i T^j).

## 2. Independent eliminant for the reflected trace [M]

Method (different from ChatGPT's inverse C_T/tau): for random D0 in F_p, work in the fibre algebra
A = F_p[T]/C(D0,T) (degree 18, squarefree), solve the source there, get the scale c as the linear gcd of
P and Q by a Euclidean remainder sequence in A[c], reconstruct f from the moments, **check the polynomial
identity (D_y+1)(D_z f + s f) = beta f coefficientwise**, build the opposite plane Ann(f, u, Jf, Ju) in
V_6, H, T_0, L = T_0 H^{-1}, S + I, check plane membership, and form
tau = det(tr(L(S+I)) I - tr(S+I) L). Then compute N(D0) = Norm_A(tau) / Norm_A(tau - lam) (lam = 12345).
The numerator of the rational function N(D) is the product over all zeros of tau on the curve above
finite D (the random shift prevents cancellation of zeros against poles). N was recovered by rational
reconstruction (maximal-quotient variant).

- p1: 32,000 samples (no sample skipped, every identity and membership check passed), reconstruction with
  4,000 and with 31,499 points gives the same result, numerator degree 464, denominator degree 466,
  holdout 500/500 (`logs/ws/recon_full.log`; `logs/ws/recon.log` is an earlier run with an indexing bug
  in the reconstruction, superseded). p2: 6,000 samples, holdout 1000/1000 (`logs/ws_p2/chain_2013265921.log`).
- At both primes the numerator is
  **F · D^12 · (D-1)^10 · (2D^2+3D+2)^2 · (36D^6-60D^5-39D^4+20D^3+321D^2-470D+200)^2 · (3D^2-3D-2)^2**
  (degrees 422+12+10+4+12+4 = 464), where F is ChatGPT's degree-422 eliminant reduced mod p: it divides
  the numerator exactly once and is coprime to the denominator. F mod p1 is squarefree of degree 422 with
  factor degrees 1, 2, 4, 6, 9, 31, 34, 37, 45, 253; mod p2: 3, 6, 22, 391.
- Comparison with ChatGPT's H = (D-1)^3 (2D^2+3D+2)(sextic)^2 F: same F and same small factors, different
  multiplicities, and two factors (D and 3D^2-3D-2) that H lacks. H is the denominator of C_T/tau in the
  power basis, so zeros of tau at points with C_T = 0 do not appear in H; 3D^2-3D-2 is a critical-fibre
  factor already listed in round 3 ("Over 3D^2-3D-2=0 the only guarded common node satisfies D+T=1").
  I see no inconsistency.

**Zeros away from F** (`code/roots.jl` on the cofactor; `logs/ws/roots_cof.log`, `logs/ws_p2/chain_2013265921.log`):
over every irreducible factor (mod p) of D^12 (D-1)^10 (2D^2+3D+2)^2 (sextic)^2 (3D^2-3D-2)^2, every point of
the fibre was examined. Every point where tau vanishes has D in {0,1}, or T in {0, 1, D}, or c = 0 (where
the four pairing rows also have rank < 4). All of these violate the guards D T (D-1)(T-1)(D-T) c != 0
[Q: bb/README I-alpha section]. At every other point tau != 0. [M] at p1 and p2.

**Singular points of C** (`roots.jl sing`; `logs/ws/roots_sing.log`, `logs/ws_p2/roots_sing_p2.log`): the
norm covers all places of the curve, but an isolated extra common scale could sit over a singular point.
I took gcd(Res_T(C,C_T), Res_T(C,C_D)) (degree 1058) and at every common zero of C, C_T, C_D examined
every common root c of P, Q (including irreducible quadratic scale factors). Every such point violates a
guard or has tau != 0. [M] at p1 and p2. (The orbit degrees mod p1 match round 3's list: degree-196 base
with two distinct scales, here split as 130 + 56 + 3 + 3 + 3 + 1.)

## 3. Opposite tests at the roots of F [M]

`code/roots.jl` (logs `logs/ws/roots_F_rq.log`, `logs/ws_p2/roots_F_rq_p2.log`). For each irreducible factor
g of F mod p, work in F_{p^k} = F_p[D]/g. In every case: C(D0,T) has degree 18 and is squarefree, the
gcd of C(D0,T) with tau has degree 1 (one source point per root), the scale gcd is linear, all guards
c, D, T, D-1, T-1, D-T, d are nonzero, f_1, u_1 != 0, the polynomial identity holds, the four rows have
rank 4, H is invertible, membership holds, tau = 0, tr(S+I) != 0, and the eigenvalues w = b/t and
Y = tr L - w differ. For each assignment (simple node mu_s, double node mu_d):

- left eigenvectors checked; D_{mu_s} g lies in the plane; s' from v' = D_{mu_s} g + s' g on the other
  eigenline; beta' from the linear coefficient; full test (D_{mu_d}+1) v' = beta' g;
- twelve joint moments B(a,d), B(ta,d), B(Ja,d) for a in {f,u}, d in {g, v'};
- II-beta opening on m'_j = B(Jg, t^j), my own formulation from README Section 3: with physical X = c'x,
  Y = c'k, lam' = lam/c'^4, the five conditions N((t-x)t^i) = lam F(t^i) become
  m_{i+1} - X m_i = lam'[c^5 Y^i - c^i Y^3 (6Y^2 - 15cY + 10c^2)], i = 1..5, linear in (X, lam', 1);
  necessary: all ten 3x3 minors of the 5x3 matrix vanish; together with N(J^2 q) = 0, i.e.
  4m_6 - (9c+6Y)m_5 + (5c^2+15cY)m_4 - 10c^2 Y m_3 = 0, solved for Y. The test looks for common roots with
  c != 0 and k not in {0,1}, including the case where the q-equation degenerates (both coefficients zero).
  Positive control: 5 planted II-beta openings over F_p are found (one root each); random moments fail.
- ChatGPT's generators r = Dh h5 - S h4 + P h3 and q = AE - BG, recomputed by my code. Their vanishing on
  every II-beta opening is checked symbolically in `code/iib_rq_derive.py` (`logs/iib_rq_derive.log`; also
  A + cB = 0 and G + cE = 0). Positive control: gcd(r,q) has degree 1 on planted openings.

| Assignment, every orbit at p1 and p2 | rank, plane, twelve joint moments | opposite scalar rows | II-beta (own test) | II-beta (r, q) |
|---|---|---|---|---|
| simple node w = b/t | pass | pass | fail (no (c,Y)) | deg r = 3, X^3 coefficient nonzero, gcd(r,q) = 1 |
| other eigenvalue simple | pass | fail | fail | same |

Deletion control [M]: without the II-beta test, the w = b/t assignment passes every other test on every
orbit, so the opening test is what excludes the pair.

## 4. Irreducibility of F over Q [X]

`code/irred.c` (FLINT 3.6, laptop; `logs/irred_patterns_laptop.log`, `logs/irred_full_laptop.log`).
F: degree 422, content 1, largest coefficient 1486 bits. Modulo the primes 1100000009, 1100000017,
1100000051, 1100000059 (F squarefree of full degree), the intersection of the subset sums of the factor
degrees contains no proper degree, so F is irreducible over Q; 60 primes were used in all. Independently,
`fmpz_poly_factor` returns one factor of degree 422 with multiplicity 1 (under 60 s). (`code/irred.jl` is
a Nemo version of the same test; it was not run.)

## 5. What remains open for order 14 with 24 stages [Q]

From round5.md and README (statements quoted, not checked here). All other branches are excluded in
characteristic zero according to the README table (A–B; branch 1; branch 2; the three A2 cases;
B–B pairs with I-alpha). Six B–B pairs remain; each is finite and open:

| Pair | compact unknowns / equations | pivot choices | source bound | modular evidence |
|---|---|---|---|---|
| I-beta / I-beta | 6 / 13 | 1 x 1 | 68,796 | [M] both assignments rejected at 2,335 I-beta sources (mod 1,000,003) |
| I-beta / II-alpha | 6 / 13 | 1 x 1 | 68,796 | same 2,335 sources |
| I-beta / II-beta | 7 / 14 | 1 x 4 | 68,796 | same 2,335 sources |
| II-alpha / II-alpha | 6 / 13 | 1 x 1 | 68,796 | [M] at 2,301 II-alpha sources |
| II-alpha / II-beta | 7 / 14 | 1 x 4 | 68,796 | same 2,301 sources |
| II-beta / II-beta | 8 / 15 | 4 x 4 | 1,773,486 | ordinary sections k = 2X+3, 4, 5 excluded [P, X per ChatGPT] |

For I-beta and II-alpha the source curves C(a,D) have bidegree (90,54); the 2,335 / 2,301 tested
sources are those from fitted inverse traces of numerator/denominator degrees (2,501, 2,409) and
(2,433, 2,341) mod 1,000,003, with repeated factors, zero-denominator factors and critical fibres not
treated, so no whole-pair conclusion follows [Q]. ChatGPT's estimates for completing them: about 1–3
core-hours per source for a first modular reconstruction run, 11–160 core-hours per source for exact
verification, unknown cost for II-beta / II-beta (about six core-days per prime for 100,000 sample lines).
The method used here (norm of tau over fibre algebras plus rational reconstruction) is an inexpensive way
to get the complete modular eliminant for those sources as well: for I-alpha it needed 32,000 samples in
under 4 core-minutes, though the I-beta / II-alpha norms will have larger degree (bound 68,796) [H].

## Files

- `code/derive.py` – symbolic check of the moment recurrence, K, kappa, theta weights.
- `code/iacore.jl` – source equations, scale polynomials, opposite plane and trace (generic over rings).
- `code/curve.jl` – scale resultant and its factorization (over Q or mod p); comparison with ia.json strings (`code/ia_strings.txt`, extracted from `bb/ia.json`).
- `code/sample.jl`, `code/recon.jl`, `code/extra.jl` – norm sampling, rational reconstruction, cofactor.
- `code/roots.jl`, `code/iibtest.jl`, `code/iib_rq_derive.py` – point analysis, opposite tests, II-beta tests and their derivation check.
- `code/irred.c`, `code/irred.jl` – irreducibility.
- `code/launch.sh`, `code/chain_p2.sh` – workstation launch wrappers.
- `data/` – curve (exact and mod p1), reconstructed numerators/denominators, cofactors, PID record.
- `logs/` – laptop logs; `logs/ws/` workstation logs at p1 and over Q; `logs/ws_p2/` at p2. Superseded logs: `roots_F_beforeguardfix.log` (II-beta test without the k(k-1) guard), `recon.log` (reconstruction bug), `roots_cof_v1.log`, `roots_sing_firsttry.log`, `roots_sing_v2.log`, `roots_sing_v3_stopped.log` (earlier versions of the point analysis).
