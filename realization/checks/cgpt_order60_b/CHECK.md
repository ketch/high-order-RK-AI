# CHECK B: `cgpt/order60/README.md` (348 stages, classical order exactly 60, rational coefficients)

Date: 2026-12-14. Independent check B: own code; no cgpt code was run or imported; check A's folders were not read.
Method and reproduction are in `NOTES.md`. Labels as there: [P] proof (a theorem applied after its hypotheses were
checked), [X] exact, [M] modulo a prime, [I] ball arithmetic, [N] numerical, [Q] quoted.

## Verdict

**The claim holds.** The rational 348-stage explicit tableau defined by the README's recipe has classical order exactly
60 [P, X].
- Lemma A, Lemma B and Theorem E of `realization/nonlinear/build/NOTES.md` (n = e = 29, I = 7) apply with every
  hypothesis checked.
- 61 b.c^60 - 1 != 0 [X].
- A span-closure test of all rooted-tree conditions passes through order 60 and fails at 61 modulo three primes [M].
- Every decimal of `search/solutions/s348_p60_rational_1.txt` is within 1e-650 max(1,|v|) of this rational tableau [I].
- A Taylor test of the decimals gives order 60 on three nonlinear systems [N].

Hence S(60) <= 348 over Q, and S(p) <= 348 for all p <= 60.

**The preparation certificate is valid over Q.** The pivots are chosen modulo 1000000007. A square rational matrix
whose reduction modulo p is nonsingular (entries p-integral, every earlier division by a unit) is nonsingular over Q.
Given nonsingular L_D and C_D', both predecessor identities hold over Q by construction. My replay of all 18
preparations in four primes and in 8192-bit balls confirms the invertibility and all residual equations.

**No error found** in the README or in the lemmas. The zero-weight convention of Theorem E is used as at order 50:
z_s = 1 in the generalized form. It is unstated in the README, as before.

## Claims of the README

| # | Claim | Verdict | Evidence |
|---|---|---|---|
| 1 | Rational explicit RK method, 348 stages, classical order exactly 60 | **holds** [P, X]; [M], [I], [N] cross-checks | NOTES 1, 3 |
| 2 | 178 <= S(60) | lower bound 178 [Q, `figures/lower_bounds.txt`]; not rechecked | |
| 3 | Earlier finite-field construction with 348 stages, split 186 + 162 | consistent with `results.jsonl` (348 stages, 162 in the second part) [Q] | |
| 4 | Stage table: 49 (dense order 14, marks 0, 1/31..4/31), +117 (dense order 29, marks 0, 1/37..7/37), +15 evaluations, +167 correction | holds [X] | `logs/claims60.log`, `logs/build60.log` |
| 5 | Signed-row predecessor identities; support valuation >= v; 2v >= k+1; v <= k+1 | hold: [X] over Q for the exact stages; for preparations by item 9; replayed in four primes [M] and balls [I] | `logs/verify60_*.log` |
| 6 | 15 starting rows, including an 11-stage dense-order-6 opening | holds [X] (rank 6 on P_5 after 11 stages) | `logs/claims60.log` |
| 7 | At stage 41: four preparations and four marked evaluations; degree-13 minor of rank 14 | holds [X] (full rank modulo p, hence over Q) | `logs/claims60.log` |
| 8 | Bridge: the 14 dense coefficient rows in 14 slots, marks with valuation >= 15, no new stages | holds; a correct use of Lemma A with Lemma B rows as k-rows [P, X] | NOTES 3 |
| 9 | Rational certificate for the preparations (complementary residual matrix, modular minors) | **valid over Q** [P, X]; my replay agrees in four primes and in balls | NOTES 1 item 5 |
| 10 | Upper extension: six layers, extension, seven preparations after stage 152, seven evaluations; degree-28 minor of rank 29 | holds [X] | `logs/claims60.log` |
| 11 | Coincident-node divisions, support restrictions, nonzero normalizations | hold [X] (structural support; nonzero residues) | `logs/verify60_mod_*.log` |
| 12 | n = e = 29, I = 7, d = 23/25, 23 marks, eta moments j <= 36 | holds [X] | `code/verify60.py` (chain check) |
| 13 | Chain nodes (3(i-1)+7)/89; correction prefix 152 stages with degree-28 codimension six; seven descending preparations; base stage psi_0 at degree 29; seven chain stages psi_i at degree 30; full degree-29 rank 30; H1, H2 | hold [X], [P] | NOTES 3 |
| 14 | Terminal signed row zero exactly at stages 2 and 159 (nodes 3/55 and 8/113); H3 | holds [X] (structural zeros, exact pi, nonzero residues elsewhere) | `logs/verify60_mod_*.log` |
| 15 | Theorem E gives order 60; c = A1 | holds [P]; row sums equal the designed nodes [X mod p, I] | NOTES 3 |
| 16 | -2.35501e23 < 61 b^T c^60 - 1 < -2.35499e23 | holds [I]: -235500660411473681324571.0 +- 0.03; nonzero [X] | `logs/verify60_arb8192.log` |
| 17 | Every decimal within 1e-650 max(1,|v|) of the exact coefficient | holds [I] (all 60726) | `logs/verify60_arb8192.log` |
| 18 | Largest |a| about 5.28e131, largest |b| about 2.46e123 | holds [I] | `logs/verify60_arb8192.log` |
| 19 | Taylor test of the decimals through degree 61 | confirmed with my own test [N]: <= 8.7e-180 through h^60, about 1e318 at h^61 | `logs/taylor60_*.log` |
| 20 | Replay reproduces the file byte by byte | not checked (no cgpt code run) | |
