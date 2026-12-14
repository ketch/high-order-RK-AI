# Check A of `cgpt/order60`: method and reproduction

Date: 2026-12-14. Checker A, reporting to the realization supervisor. Check B works independently; its folder was
not read. Verdicts are in `CHECK.md`. Labels: [P] proved (argument read and rederived here), [X] exact computation
over Q with own code, [M] computation modulo a prime, [I] ball arithmetic, [N] numerical, [Q] quoted.

Checked: `cgpt/order60/` (README.md, method.py, preparations.py, audit.py, open6.json, run.sh, verify.log) and the
decimal tableau `search/solutions/s348_p60_rational_1.txt`, both untracked when checked; SHA-256 in `inputs.sha256`
(with `cgpt/order50/initial.json`, which the correction uses and which is tracked and unmodified). The claim's code was
read to learn its choices; it was neither run nor imported. Its JSON seeds were read as data. The workstation was
unreachable during the whole check, so everything ran on the laptop; each run took under a minute and under 400 MB
(times and memory in `CHECK.md`, Section 4).

Notation as in `realization/nonlinear/build/NOTES.md` and `../cgpt_order50_a/NOTES.md`: P_k = polynomials of degree
<= k, J = integration from 0, a stage has node x, degree k, functional f on P_k, valuation bound v; n = e = 29,
g = 23 marks, I = n + 1 - g = 7, d = 23/25, pi = monic polynomial with the marks as roots,
eta(t^j) = d^-j int_0^1 pi(1-s) s^j ds. Correction stage j (one-based in the original order) appears reversed in the
final tableau with node 1 - d c_j.

## 1. Why the method is not expanded over Q

The construction uses 26 "preparations": square solves for the weights of a trial combination of functionals
(4 in the lower predictor, 7 in the upper predictor, 8 in the correction, plus the base stage). Their right-hand sides
involve the functionals of earlier preparations, and the exact heights triple from one preparation to the next. Over
Q (`ring60.py exactlower`), the prepared functionals of the lower predictor have 2.1e5 and 6.2e5 bits (largest
numerator plus denominator) in the first two preparations (`logs/exact_lower_partial.log`, stopped at the laptop's time
limit), and 1.9e6 bits in the third (an earlier diagnostic run of the same recipe, not logged) [X]. With 26 preparations the exact numbers would reach far beyond 1e8 bits (an
extrapolation), so an exact expansion of the tableau, and an exact rebuild of the preparations, are out of reach. The
coefficients are nevertheless rational and exactly defined, and every fact the proof needs can be decided rigorously
without them:

- **Modulo a prime p** (`ring60.py modp`). The whole construction is replayed in F_p with the pivot choices made modulo
  P0 = 1000000007 (as the claim does; `ring60.py choose` records them). If every division and every matrix inversion
  succeeds modulo p, then by induction every exact intermediate quantity lies in Z_(p) (Q's elements with denominator
  prime to p) and the computation in F_p is its image under the ring homomorphism Z_(p) -> F_p. Hence [X]: every
  matrix that is inverted is invertible over Q (its determinant is a p-unit), every normalization z_i is nonzero over
  Q, every divisor x - c_l is nonzero, and the reduced tableau is the reduction of the exact rational tableau, which
  spancheck then checks [M]. A residue that is nonzero modulo p proves that the rational number is nonzero [X].
- **In ball arithmetic** (`ring60.py arb`, 8192 bits). Rigorous enclosures of the exact quantities. An entry computed
  as the exact zero ball is exactly zero: this proves [I] the zero entries that Lemma A and H3 require (coincident
  nodes, low-valuation stages, the two zero weights of rho). A ball without 0 proves that the number is nonzero.

The engines (the layers, "extend" steps and seeds, which only use small functionals) are built exactly over Q
(`build60.py`), and all their predecessor identities are checked exactly [X].

## 2. What was built

`code/build60.py` (phase 1, exact): the three stage engines.
- lower: grid nodes i/181, `Random(3)`, the 14 stages of `open6.json` (the first 11 rows give dense order 6: the front
  is 5 after 11 rows [X]), nine layers with threshold 7, 41 rows;
- upper: nodes from 61/181, `Random(31)`; rows 1..48 stand for the lower stages (marks 45..48 as delta rows of degree
  14 and valuation 15; stages 1..14 as the 14 dense coefficient k-rows of degree 13; the rest inert); six layers with
  threshold 15 and "extend" to 152 rows;
- correction: `Random(29)`, nodes i/181, seed `cgpt/order50/initial.json`, four layers and "extend" until the rows
  of degree >= 28 have codimension 6 (152 rows).

`code/ring60.py` (phase 2, in F_p or balls): the preparations and evaluations (lower: four of degree 13 and four
evaluations at 1/31..4/31; upper: seven of degree 28 and seven evaluations at 1/37..7/37; correction: seven descending
preparations at (3j+5)/113, the base stage for psi_0 at 5/113, seven chain stages of degree 30 at (3i+7)/89 with the
previous stage as multiplication predecessor), the realization of every stage by Lemma A in normalized coordinates
(as in the order-50 check), the dense coefficient rows (lower 14, upper 29, correction 30), the 15 evaluations at the
non-reused marks, and the endpoint of Theorem E in both normalizations of the correction ("hat": unit-diagonal
signed rows, zt = z, which the claim uses; "N": zt = 1). Checked along the way: the predecessor identities of every
appended stage (exact equality modulo p, enclosure of 0 in balls; over Q they hold by construction, see CHECK.md),
v <= k+1 and 2v >= k+1, the support condition (combined multiplication predecessor zero on every stage of lower
valuation and on every coincident node: 6,449 entries, all exact zero balls), nonzero z_i, row sums equal to the nodes,
H3.

## 3. Results (verdicts in `CHECK.md`)

- [X] All 39 inverted matrices (largest 30 x 30) are invertible over Q; all z_i and divisors nonzero (modulo
  1000000007, 1000000009, 998244353 and 2^61 - 1).
- [I] In the claimed normalization the exact tableau agrees with all 60,726 printed decimals:
  |x - v| / max(1,|v|) < 4.99e-680 (enclosure radii < 6e-1413). Max |a| = 5.2835424e131, max |b| = 2.4596531e123.
  61 b.c^60 - 1 = -235500660411473681324571.0 +/- 0.03.
- [M] spancheck: all rooted-tree conditions through order 60 hold modulo 1000000009, 998244353, 1000000007 (claimed
  normalization; 37,926 candidates, 406 retained, 33 s, 70 MB each) and modulo 1000000009 for normalization N; order 61
  fails modulo 1000000009.
- [X] 61 b.c^60 - 1 is nonzero (nonzero residues modulo four primes); the bush conditions for k <= 59 hold modulo four
  primes and their enclosures contain 0.
- [N, I] Taylor test of the decimals (6144 bits) on three nonlinear systems: errors <= 4.4e-184 through h^60, about
  1e305 to 1e313 at h^61.
- Normalization N gives a different tableau (max |a| = 1.44e205), also of order 60 [M]; 651 printed decimals do not
  match it (the first mismatch is in row 190, the stage at the zero-weight node 1 - d 8/113 of the correction).

Open: spancheck modulo 2^61 - 1 (stopped at the laptop's one-minute limit; the residues were computed) and the full
exact run of the lower predictor (`exactlower`, stopped after three preparations). Both need the workstation.

## 4. How to reproduce

```sh
python3 code/build60.py DATA OUT                        # DATA: open6.json, initial.json; 21 s, 0.2 GB
python3 code/ring60.py OUT/engines60.pkl choose OUT/r   # pivot choices modulo 1000000007; 2 s
python3 code/ring60.py OUT/engines60.pkl modp P OUT/r.choices OUT/r          # writes OUT/r_{hat,N}_modP.txt; 2 s
python3 realization/checks/tools/spancheck/spancheck.py OUT/r_hat_modP.txt 60 P                   # 33 s
python3 code/ring60.py OUT/engines60.pkl arb 8192 OUT/r.choices s348_p60_rational_1.txt OUT/rb    # 34 s, 0.25 GB
python3 code/taylor.py s348_p60_rational_1.txt 6144 61 --systems S1                               # 24 s each
python3 code/ring60.py OUT/engines60.pkl exactlower OUT/r.choices      # exact lower predictor; heights per stage
```
