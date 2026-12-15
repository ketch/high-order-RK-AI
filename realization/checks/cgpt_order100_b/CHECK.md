# CHECK B: `cgpt/order100/README.md` (769 stages, classical order exactly 100, rational coefficients)

Date: 2026-12-15. Independent check B: own code; no cgpt code was run or imported; check A's folders were not read.
Method, the reduction argument and reproduction are in `NOTES.md`. Labels as there: [P] proof (a theorem applied after
its hypotheses were checked), [X] exact, [M] modulo a prime, [I] ball arithmetic, [N] numerical, [Q] quoted.

## Verdict

**The main claim holds.** The rational 769-stage explicit tableau defined by the README's recipe has classical order
exactly 100 [P, X]:
- Lemma A, Lemma B and Theorem E of `realization/nonlinear/build/NOTES.md` (n = e = 49, g = 40 marks, I = 10) apply,
  with every hypothesis checked (NOTES Section 3), including H1 through degree 10, H2 through degree 9 and H3.
- 101 b.c^100 - 1 != 0 [X] (nonzero residue modulo 1000003, 2147483647, 2147483629, 2147483579, 1000000007 and
  2^61 - 1, with every step p-integral).
- My own rebuild modulo 1000003 is byte-identical to the README's finite-field tableau (SHA-256 fa89378e...) [X].
- Span closure of all rooted-tree conditions: through order 100 modulo three primes; first failure at order 101 [M].

Hence S(100) <= 769 over Q, and S(p) <= 769 for every p <= 100. With the stage counts of the construction in
`figures/stage_bounds.py` (771 at p = 88, 761 at p = 87, 932 at p = 100), this improves the upper bound for
p = 88..100 [X, own evaluation of that function].

**The numerical representations are the weak part** (NOTES Section 5):
- The decimal file `search/solutions/s769_p100_rational_1.txt` (sha256 42c5e0fc...) is accurate entry by entry:
  within 4.6e-185 max(1,|v|) of the rational tableau [I], better than the 1e-180 it claims. But it is not a usable
  numerical form of an order-100 method. With its numbers taken as exact, 6 b.Ac - 1 = 1.5e1204 [I], and a Taylor test
  fails at h^3 [N]. It keeps the row sums (within 5e-851 of the nodes) and the quadrature conditions
  (|(k+1) b.c^k - 1| <= 1.7e-364 for k < 100) [I], as the README says.
- **I disagree with the README's numerical claim for the factor archive** `cgpt/order100/s769_p100_factors.zip`
  (sha256 05a8b11b...). Every stored number agrees with my rebuild to 800-1000 significant digits [I]. Applied in
  factored form by my own code, it reproduces the README's max |A1 - c| = 3.2e-762. But in a Taylor test on general
  nonlinear systems (three 3-dimensional systems and the README's own Riccati problem) the scaled error exceeds 1e-30
  from h^7 on [N]. My own factor rows to 4000 digits, in the same code, pass through h^100 (max 5.3e-1204) and fail at
  h^101. So the archive is too short. Its "< 5e-672 through order 100" tests only the trees b(c^k Ac) and
  b(c^k (Ac)^2).

## Claims of the README

| # | Claim | Verdict | Evidence |
|---|---|---|---|
| 1 | Rational explicit RK method, 769 stages, classical order exactly 100, general nonlinear systems | **holds** [P, X]; cross-checks [M] | NOTES 1, 3 |
| 2 | 351 <= S(100) | lower bound 351 quoted from `figures/lower_bounds.txt` [Q]; not rechecked | |
| 3 | Earlier finite-field construction: 769 stages, 377 + 37 + 355 | consistent with `realization/nonlinear/build/results.jsonl` (p = 100: dense 377, pool 37, second 355) [Q] | |
| 4 | Stage table 124 / +256 = 380 / +29 = 409 / +360 = 769 | holds [X] | `logs/claims100.log` |
| 5 | Seeds 3 (seed predictor), 23 and 17 (upper predictor), 29 and 31 (correction); pivots chosen modulo 1000003 | holds: with these seeds and pivot rule my code gives the README's tableau byte for byte modulo 1000003 [X] | `logs/select.log` |
| 6 | The arithmetic is rational constants, +, *, divisions and inverses of nonsingular rational matrices; minors chosen modulo 1000003 stay fixed in any arithmetic | holds; the reduction lemma (NOTES 2) makes "nonsingular modulo 1000003" imply "nonsingular over Q" | NOTES 2 |
| 7 | Predecessor identities (four ways) | (1) openings: exact over Q [X]; no coincident node lies in any m-support (so no ball certificate is needed) [X]; (2) full square moment minors: by construction [P, X]; (3) pipeline integration by parts: identity P J = sum J^{u+1} P^{(u)} [P] and all 1620 leading-term expansions exact over Q [X]; (4) preparations: the argument is valid over Q [P, X] | NOTES 3.1-3.3 |
| 8 | All square minors and normalizers are units modulo the prime; modular replay multiplies out both identities on every monomial | holds; I replayed all 1476 identities in six prime fields and in balls [M, I] | `logs/mod_*.log` |
| 9 | The 380-stage predictor spans the 49 coefficient functionals on P_48 (dense order 49); last ten evaluations at j/1033 | holds [X], [P] (Lemma B) | NOTES 3.5 |
| 10 | 29 further marks 52/55, 681/1009, j/1049 (j <= 27); pi monic on the 40 marks | holds [X] | `logs/claims100.log` |
| 11 | psi_10, psi_{j-1} = psi_j((t - j/1039) .); prefix of 339 stages; ten descending preparations and a base stage; ten ascending chain stages; full degree-49 minor | holds [X]; psi computed two ways | NOTES 3.4, 3.5 |
| 12 | H1 through degree 10, H2 through degree 9 | holds [P] (chain r_j (C - x_j) = r_{j-1}, chain rows of order 50, base row of order 49) | NOTES 3.5 |
| 13 | Terminal row zero exactly at one-based stages 2 and 349 (nodes 3/55, 328/1009); H3 | holds [X] (structural zeros; all other entries nonzero residues; 1 - c_s is a mark exactly there) | NOTES 3.5 |
| 14 | Theorem E with n = e = 49 gives order 100 | holds [P] | NOTES 3 |
| 15 | 101 b^T c^100 - 1 = 899504 mod 1000003, hence nonzero | holds [X] | `logs/select.log` |
| 16 | audit.py: three quadratic systems agree through degree 100 and fail at 101; a row-sum-preserving perturbation fails at degree 3 | not run (cgpt code); replaced by my span closure [M] and its perturbation controls | `logs/span*` |
| 17 | Factored form: two Taylor comparisons on triangular systems below 5e-672 through order 100 | true as computed, but `factored.py` applies A only once and tests only the trees b(c^k Ac), b(c^k (Ac)^2); my test reproduces 2e-655 at h^3, but the archive fails from h^7 in general tests [N] | NOTES 5 |
| 18 | Largest entry of the ordinary matrix about 3.29e1057 | holds [I]: 3.2877812e1057 | `logs/arb32768.log` |
| 19 | Decimal table preserves abscissae and quadrature moments; rounding destroys the cancellation in b^T A c | holds [I] (row sums within 5e-851, quadrature within 1.7e-364, 6 b.Ac - 1 = 1.5e1204) | `logs/decimals100.log` |
| 20 | "The factored form is the numerical representation to use" | **right in principle, but not with this archive**: the factored form works with about 4000 digits (own rows: order 100, fails at 101) [N]; the archive's 800-1000 digits suffice only up to h^6 [N] | NOTES 5 |
| 22 | `series.log`: Riccati errors below 1e-1130 through degree 42 | **not reproduced**: with the archive and my code the Riccati problem fails from h^7 [N]; the log's factors are unknown | `logs/riccati_archive.log` |
| 21 | SHA-256 of the finite-field tableau fa89378e... | holds [X] | `logs/select.log` |

## Recommendation for `search/solutions/`

- Do not keep `s769_p100_rational_1.txt` as the method's numerical representation; numerically its tableau has
  order 2. If it is kept, its header should say that it preserves only the quadrature conditions and the row sums.
- An ordinary decimal tableau would need far more than 180 digits per entry. I did not measure how many: my Taylor
  test of the exact-data ordinary tableau was stopped unfinished. If several thousand digits are needed, the file has
  hundreds of MB.
- Store the factored form with about 4000 significant digits: my factor rows `own_forward.moves` and
  `own_adjoint.moves` (workstation `~/rk_cgpt_order100_b/run32k/`, 83 MB, about 30 MB zipped; the archive's layout).
  Pair them with a loader that applies them as factors (`code/taylor100.py`, `FactoredMethod`). They pass a general
  Taylor test through h^100 and fail at h^101 [N].
- Alternatively, store only the exact recipe and the 661 recorded pivot decisions (`choices.json`, 138 KB), from
  which `build100.py` regenerates the rows in 37 min.
- Replace the archive in `cgpt/order100/`, or label it as good only up to order about 6.

## Not checked

- The explicit rational entries (heights too large; the exact object is the recipe plus the recorded decisions).
- The order conditions over Q without the theory (span closure only modulo three primes).
- cgpt's own scripts (`run.sh`, `audit.py`, `factored.py`, `factor_series.py`) were not run, by rule.
- The lower bound 351 and the earlier modular construction (quoted only).
