# Check A: ChatGPT's explicit RK method of classical order 50 with 266 stages over Q

Date: 2026-12-14. Checker A, reporting to the realization supervisor. Check B worked independently (its folder was
not read). Not peer reviewed, not formalized. Method, notation and reproduction: `NOTES.md`. Inputs (untracked when
checked): `cgpt/order50/` and `search/solutions/s266_p50_rational_1.txt`, SHA-256 in `inputs.sha256`. The claim's
code was read, not run or imported; every computation below is my own code (`code/`) or the project's spancheck tool.

Labels: [P] proved (argument read and rederived here), [X] exact computation over Q, [M] computation modulo a prime,
[I] ball arithmetic, [N] numerical, [Q] quoted (location given).

## 1. Verdict

**The claim holds.** There is an explicit Runge-Kutta method with 266 stages and rational coefficients whose
classical order (all rooted trees, general nonlinear systems) is exactly 50; it is the method whose decimals are in
`search/solutions/s266_p50_rational_1.txt`, and every printed decimal v of a coefficient x satisfies
|x - v| < 1e-400 max(1, |v|) (in fact < 5e-430 max(1,|v|)). With the lower bound 143 (`figures/lower_bounds.txt`, line
45 [Q]) this gives **143 <= S(50) <= 266**, so S(p) <= 266 for p <= 50 as well (a method of order 50 has order >= p).

The evidence, by label:

1. [X] I rebuilt the claimed construction over Q with my own code (same seeds, random calls and canonical choices),
   checking exactly every hypothesis that the proof uses (Lemma A predecessor identities, degrees, valuations,
   2v >= k+1, nonzero normalizations, the dense minor, the chain giving H1/H2, H3).
2. [P] Given 1, Theorem E of `realization/nonlinear/build/NOTES.md` (checked in `realization/checks/nonlinear/CHECK.md`
   [Q]), together with Lemmas 0, A, B there, gives classical order >= 50 for the assembled method (n = e = 24, g = 20,
   I = 5, p = n + e + 2).
3. [I] The assembled exact tableau (enclosures at 8000 bits, radii < 2e-2256, from the exact data) agrees with all
   35,511 printed decimals: largest |x - v| / max(1,|v|) < 4.93e-430. [X] The whole tableau was then expanded over
   Q (`code/expand_all.py`, file of 3.1 GB on the workstation) and every one of the 35,511 coefficients was compared
   exactly with its decimal: all satisfy |x - v| < 1e-400 max(1,|v|) (`logs/expand_all.log`; the "0.000e+00" there is
   the float underflow of a ratio below 1e-400).
4. [M] spancheck on the exact tableau reduced modulo 1000000009, 998244353, 2^61 - 1 and 1000000007: all rooted-tree
   conditions through order 50 hold at each prime (22,483 candidates, 314 retained); modulo 1000000009 the first
   failure is at order 51. (The reductions are those of the exact rational tableau: all denominators of the exact
   data, the numerators of the z_sp and the Vandermonde determinant of the marks are units modulo each prime, so
   the assembly in F_p is the image of the assembly over Q.)
5. [X] Exact order is 50, not more: 51 b.c^50 - 1 is nonzero modulo 1000000009 (residue 387158414; also nonzero
   modulo the three other primes), hence nonzero over Q (the residue is that of the exact number with c = A1).
   The row sums A1 equal the intended nodes modulo each prime [M] and within the enclosures [I] (exactly [X] for
   the 138 rows of the predictor and its evaluations). [I] Its value is
   8.2458740031051307430e29 +/- 4.4e9, inside the README's interval (8.24587e29, 8.24588e29). [X] The bush conditions
   (k+1) b.c^k = 1, k = 0..49, hold modulo each of the four primes and [I] their enclosures contain 0.
6. [N, I] Taylor test of the printed decimals (own code, arb at 4096 bits): for three coupled nonlinear systems in
   dimension 3 (cubic polynomial; with 1/(1+y1+2y2) and 1/((1+y1+2y2)(1+y3)); with exp(y2) and 1/(2+y1^2)) the
   scaled errors of the coefficients of h^1..h^50 are at most 2.0e-167, 9.0e-169, 1.2e-171, and those of h^51 are
   4.5e237, 3.1e236, 2.5e234 (`logs/taylor_decimal.log`).

Not done: spancheck over Q, and spancheck run directly on the expanded exact file (3.1 GB). The connection to the
workstation was lost after the expansion finished; the script for both is `~/rk_cgpt_order50_a/run_exactfile.sh`
there. The direct modular run would add little to item 4 (it reduces the same rationals); over Q I expect spancheck to
be infeasible: the coefficients have up to about 7e5 bits, and the stage vectors of trees of order up to 50 are
products of up to 49 such factors (an estimate, not measured).

## 2. The README, claim by claim

| README statement | verdict |
|---|---|
| Rational explicit method, classical order exactly 50, 266 = 124 + 14 + 128 stages | holds [X, P, M, I] (Section 1) |
| 143 <= S(50) <= 266 in characteristic 0 | holds; 143 is the project's lower bound [Q] |
| 261-stage tableau only in finite fields; 261 over Q open | not checked here (consistent with `realization/nonlinear/build/NOTES.md` [Q]) |
| Predictor certificate: each stage has node, degree, rational moment row, two sparse combinations; the inequalities 2v >= k+1, v <= k+1; zero numerators at repeated nodes; normalizations nonzero | holds [X]: all rechecked exactly with own code |
| Eight rational seed stages; dense order 11 in 33 stages | holds [X] (33 rows, full on P_10) |
| At stage 114 the rows of valuation >= 12 have ranks 21 and 15 on degrees 22 and 23 | holds [X] |
| Five reusable evaluations with abscissae (978, 693, 22, 987, 379)/997, valuation >= 25 | holds [X] |
| "Waiting for full degree-22 rank ... gave 267 total stages" | not checked (history of the search) |
| Dense predictor from 24 coefficient functionals; selected minor full rank mod 1000000007, so nonzero over Q | holds [X]: I computed the determinant exactly (nonzero) |
| 14 evaluations, 20 distinct marks, each of valuation >= 25 | holds [X] |
| n = e = 24, I = 5, d = 23/25, moments eta(t^j) | holds [X] (same functional; chain check uses it) |
| Nine-stage rational correction seed (the origin and eight stages) and two short layers | holds [X] |
| Row 125 terminal; rows 120-125 a chain (degree 24, then 25 with multiplication predecessor the previous row, coefficient 1); this proves H1, H2 | holds [X] for the data; [P] for the deduction (R_i (C - x_i) = R_{i-1} for the chain rows, so rho times the monic suffix products of degree 0..5 are the rows 125..120, of orders 25,...,25, 24) |
| Three further rows give rank 25 on P_24 | holds [X] |
| Zero entries of rho exactly 2, 113-118, 126-128; pi(1 - d c_j) = 0 exactly there (H3) | holds [X] (exact rationals, not only enclosures) |
| Theorem E gives order >= n + e + 2 = 50 | holds [P] given the checked hypotheses |
| 51 b^T c^50 - 1 in (8.24587e29, 8.24588e29) | holds [I]; nonzero also [X] (Section 1, item 5) |
| Every input, solve and coefficient is rational | holds [X]: built over Q here |
| Decimal file one-based; each decimal within 1e-410 max(1,|v|) of the exact coefficient | holds [I] (largest ratio < 4.93e-430) |
| Largest magnitudes in A and b about 1.39e84 and 5.49e86 | holds [I] (1.3947020e84, 5.4904339e86) |
| Replay script (`run.sh`) and its Taylor test | not run (rules); replaced by own Taylor test [N, I] |

**Errors in the README:** none found. Remarks (not errors):

- R1. Theorem E sets z_s = 1 at stages with rho_s = 0, so the endpoint tableau depends on how the linear correction
  system is normalized at those stages; every normalization gives an order-50 method. The README does not say which
  normalization the printed tableau uses (it is the one with unit diagonal in the signed rows, zt = z). With the
  other natural choice (zt = 1) I obtained a different 266-stage rational tableau ("variant N"), also of order
  exactly 50 [M] (four primes, `logs/variantN_modp.log`), with max |a| about 1.19e130 and max |b| about 4.09e81
  [I]; it does not match the printed decimals (first mismatch at a_{139,1}, `logs/variantN_arb_compare.log`). The
  bush value 51 b.c^50 - 1 is the same for both [I].
- R2. "A characteristic-zero certificate ... [P, X, I]": the [I] part of the claim's own certificate is used for
  nonzero divisors and the decimal export. Here the nonzero-ness of every divisor was decided exactly over Q.
- R3. The exact coefficients are large: up to about 2.7e5 bits (numerator plus denominator) in the predictor rows,
  about 7e5 bits in the correction rows (Section 4). The README does not state their size.

## 3. Controls

- spancheck [X]/[M] on the rational order-8 method `realization/nonlinear/build/methods/order8_s11.txt`: order 8 holds
  over Q and modulo 1000000009, order 9 fails over Q; with a_{5,2} += 1/1000, a_{5,3} -= 1/1000 (row sum kept) the
  first failure is at order 3 (`logs/controls_spancheck_order8.log`).
- spancheck on the reduced 266-stage tableau with one entry changed (a_{200,100} += 1): first failure at order 2;
  with a_{200,100} += 1, a_{200,101} -= 1 (row sum kept): order 3; with a_{266,250} += 1, a_{266,10} -= 1: order 3
  (`logs/variantN_modp.log`; the same control for the claimed normalization in
  `logs/claimed_normalization_modp_arb.log`).
- Taylor test [N, I] on the order-8 method: first error at h^9; with a_{5,2} += 1/1000 at h^2
  (`logs/controls_taylor_order8.log`). On the printed decimals with a_{200,100} += 1e-10: errors of size 1e676 and
  more appear from h^2 on (`logs/taylor_perturb_rerun.log`).
- The reproduction itself is a strong positive control of the engine: an error in any random call or canonical choice
  would change the tableau, while all 35,511 decimals agree to 4.9e-430.

## 4. Cost and size of the heavy steps

| step | time | peak memory |
|---|---|---|
| exact construction to the checkpoint (`build.py`, one core) | 40 min | 3.2 GB |
| correction normalizations (`correction_z.py`) | 7.7 min | 1.8 GB |
| assembly modulo a prime (`ring_assemble.py modp`) | 2 min | 1.5 GB |
| spancheck order 50 modulo a prime | 21 s | 43 MB |
| ball assembly at 8000 bits and comparison of all decimals | 2.3 min | 1.6 GB |
| Taylor test, three systems, 51 coefficients, 4096 bits | 37 s | 0.2 GB |

A first exact assembly with dense rational matrix products (`fmpq_mat`) of the 266-column rows grew past 32 GB and was
stopped; the assembly was then factored through the 45 basis rows (Y_adj and F rows), see `NOTES.md`.

| full exact expansion and exact comparison with the decimals (`expand_all.py`, 7 worker cores) | 40 min | 3.8 GB (main process) |

Size of the exact data: the checkpoint (all exact ingredients, decimal strings) is 1.47 GB, the expanded exact
tableau (`a i j p/q` lines) 3.1 GB. Neither is in the repository: both are on the workstation
(`~/rk_cgpt_order50_a/out_v2/`), and the code regenerates them in about 1.5 hours.
