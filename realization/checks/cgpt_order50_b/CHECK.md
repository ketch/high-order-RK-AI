# CHECK B: `cgpt/order50/README.md` (266 stages, classical order exactly 50, rational coefficients)

Date: 2026-12-14. Independent check B (own code; no cgpt code run or imported; check A's folder not read).
Method and reproduction: `NOTES.md`. Labels: [P] theorem applied after all hypotheses were checked, [X] exact
(over Q, or a nonzero residue of a p-integral rational computation), [M] modulo a prime, [I] ball arithmetic,
[N] numerical, [Q] quoted.

## Verdict

**The claim holds.** The rational 266-stage explicit tableau defined by the README's recipe has classical order
exactly 50 [P, X]: Lemma A, Lemma B and Theorem E of `realization/nonlinear/build/NOTES.md` apply with every
hypothesis checked exactly, and 51 b.c^50 - 1 != 0 [X]. Independently of that theory, a span-closure test of all
rooted-tree conditions passes through order 50 and fails at order 51 modulo three primes [M]. The decimal file
`search/solutions/s266_p50_rational_1.txt` is within 10^-410 max(1,|v|) of this rational tableau in every entry [I],
and a Taylor test of the decimals gives order 50 on three nonlinear systems [N]. Hence S(50) <= 266 over Q, and so
S(p) <= 266 for every p <= 50.

No error found in the README or in Lemmas A, B and Theorem E. One unstated convention (item E4 below).

## Claims of the README

| # | Claim | Verdict | Evidence |
|---|---|---|---|
| 1 | Explicit RK method over Q, 266 stages, classical order exactly 50 | **holds** [P, X]; [M] and [N] cross-checks | NOTES 1, 3-6 |
| 2 | 124 predictor stages of dense order 24 + 14 evaluations + 128 correction stages | holds [X] | `logs/claims.log`, `logs/verify_mod_*.log` |
| 3 | 143 <= S(50) | lower bound 143 [Q, `figures/lower_bounds.txt`]; not rechecked | |
| 4 | Predecessor identities (g: nu(J .), m: nu((t-x) .)), support valuations >= v, 2v >= k+1, v <= k+1 | hold [X] | `code/verify.py` check_data |
| 5 | Repeated abscissae: divided row has zero numerator there | holds [X] (structural support) | `code/verify_gen.py` |
| 6 | All predictor normalizations nonzero | holds [X] (nonzero residues mod 3 primes) | `logs/verify_mod_*.log` |
| 7 | 8 seed stages; dense order 11 after 33 stages; at stage 114 ranks 21 and 15 on degrees 22, 23 (valuation >= 12) | hold [X] | `logs/claims.log` |
| 8 | Five reusable evaluations at (978, 693, 22, 987, 379)/997 with valuation >= 25 | holds [X] | `logs/claims.log` |
| 9 | "267 stages in the initial construction" (history) | not checked | |
| 10 | Dense solve: selected moment minor nonsingular, dense order 24 by Lemma B | holds [X] (inverted exactly over Q) | NOTES 3 |
| 11 | 20 distinct marks, each with valuation >= 25; Lagrange adjustment of Y | holds [X], [P] | NOTES 3, 4 |
| 12 | n = e = 24, I = 5, d = 23/25, eta(t^j) = d^{-j} int pi(1-s) s^j ds, j <= 29 | holds [X] (eta computed two ways) | `logs/chaincheck.log` |
| 13 | Linear correction: nine-stage seed, two short layers, terminal-functional layers | consistent: my reimplementation from the seeds reproduces all nodes and every entry [I] | NOTES 2 |
| 14 | Terminal row 125, chain 120-125 (degrees 24, 25 x5), unit multiplication predecessors; H1, H2 | hold [X] | `logs/chaincheck.log`, NOTES 3 |
| 15 | Three further rows give rank 25 on P_24 | holds [X] (22 -> 25) | `logs/claims.log` |
| 16 | rho zero exactly at 2, 113-118, 126-128; pi(1 - d c_j) = 0 exactly there; H3 | holds [X] (structural zeros, exact pi, nonzero residues elsewhere) | `logs/verify_mod_*.log` |
| 17 | Theorem E gives order >= 50; c = A1 for the assembled tableau | holds [P]; row sums equal the designed nodes [X mod p, I] | NOTES 3, 4 |
| 18 | 51 b^T c^50 - 1 in (8.24587e29, 8.24588e29) | holds [I]: 8.2458740031051307430e29 +- 4.4e9; nonzero [X] | `logs/verify_arb6000.log` |
| 19 | Decimal file: each entry within 1e-410 max(1,|v|) of the exact rational | holds [I] (all 35511 entries) | `logs/verify_arb6000.log` |
| 20 | Largest |a|, |b| about 1.39e84, 5.49e86 | holds [I]: 1.3947020e84, 5.4904339e86 | `logs/verify_arb6000.log` |
| 21 | Taylor test of the decimals through degree 51 | confirmed with my own test [N]: scaled errors <= 3.6e-159 through h^50, >= 1e238 at h^51 | `logs/taylor_*.log` |
| 22 | Replay `run.sh` reproduces the file byte by byte | not checked (no cgpt code run) | |

## Notes on the theory (`realization/nonlinear/build/NOTES.md`)

- E1. Lemma A (nonlinear and linear forms) and Lemma B are correct as stated and as used [P].
- E2. Theorem E with I > 0 (here I = 5) is correct [P]; I re-derived the two places where H1 and H2 enter
  (NOTES 4). The earlier check (`realization/checks/nonlinear/CHECK.md`) had read but not tested I > 0; this
  instance is a computational test of it ([M] span closure).
- E3. Remark 1 of the earlier check (dense output of degree <= n) is satisfied here.
- E4. **Unstated convention.** Theorem E sets z_s = 1 where rho_s = 0. The proof works for any nonzero z_s there,
  but the resulting tableau depends on the form of the linear system: z_s = 1 in the generalized form of Lemma A
  (zt = the stage z values) gives the decimal file; z_s = 1 in the normalized form (zt = 1) gives a different
  rational 266-stage tableau, which also has order exactly 50 ([P]; [M] modulo three primes). Neither the README nor
  the notes say which is meant. Suggest one sentence in the notes.

## Rational reconstruction

Failed after row 16 [X]: exact denominators reach 279 digits in row 17 and a 501-digit common denominator in row
20, beyond what 410 digits determine; heights grow to about 35000 digits by predictor stage 100. The exact tableau
was rebuilt with my own implementation of the recipe instead. It is stored as stage data (`data/*.json.gz`,
7.8 MB, regenerable in 4.3 minutes by `code/engine.py`) plus the assembly code; the explicit rational entries were
not written out (too slow over Q, NOTES 1 item 7).
