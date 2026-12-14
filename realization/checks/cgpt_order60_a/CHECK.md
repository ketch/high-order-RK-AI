# Check A: ChatGPT's explicit RK method of classical order 60 with 348 stages over Q

Date: 2026-12-14. Checker A, reporting to the realization supervisor. Check B works independently (its folder was not
read). Not peer reviewed, not formalized. Method, notation and reproduction: `NOTES.md`. Inputs (untracked when
checked): `cgpt/order60/` and `search/solutions/s348_p60_rational_1.txt`, SHA-256 in `inputs.sha256`. The claim's code
was read, not run or imported; every computation below is my own code (`code/`) or the project's spancheck tool.

Labels: [P] proved (argument read and rederived here), [X] exact (over Q, or a statement about Q proved by a
computation in F_p as explained in `NOTES.md`, Section 1), [M] modulo a prime, [I] ball arithmetic, [N] numerical,
[Q] quoted.

## 1. Verdict

**The claim holds.** There is an explicit Runge-Kutta method with 348 stages and rational coefficients whose classical
order (all rooted trees, general nonlinear systems) is exactly 60. Its coefficients are the ones printed in
`search/solutions/s348_p60_rational_1.txt`, to |x - v| < 1e-650 max(1,|v|) (in fact < 5e-680 max(1,|v|)). With the
lower bound 178 (`figures/lower_bounds.txt`, line 55 [Q]) this gives **178 <= S(60) <= 348** over Q.

The evidence:

1. [X] The stage engines (seeds, layers, "extend" steps) were rebuilt exactly over Q with my own code; all their
   predecessor identities, degree and valuation thresholds and 2v >= k+1 were checked exactly.
2. [X] The preparations, evaluations, chain and endpoint were replayed in F_p for four primes with the pivot choices
   made modulo 1000000007 (the claim's choices). Every division and all 39 matrix inversions (up to 30 x 30)
   succeeded at each prime. Hence every inverted matrix is invertible over Q, every z_i and every x - c_l is nonzero,
   and the reduced tableaux are the reductions of the exact rational tableau (`NOTES.md`, Section 1).
3. [P] The predecessor identities of each preparation hold over Q by construction: the weights solve a square system
   that contains every residual equation, and on the pivot columns the representation is forced. They were also
   rechecked modulo each prime (equality) and in balls (1,898 identities). The integration predecessors of the
   evaluations and chain stages follow by triangular substitution, checked the same way.
4. [I] The zero entries that Lemma A needs (support on low-valuation stages and on coincident nodes; 6,449 entries)
   and the two zero weights of rho are exact zero balls, i.e. exactly zero; every other entry of rho is a ball
   without 0. H3 holds: pi(1 - d c_j) = 0 exactly at the one-based correction stages 2 (node 3/55) and 159 (node
   8/113), and only there.
5. [P] Given 1-4, Lemmas 0, A, B and Theorem E of `realization/nonlinear/build/NOTES.md` (checked in
   `realization/checks/nonlinear/CHECK.md` [Q]) give classical order >= n + e + 2 = 60. H1/H2 come from the chain: the
   last seven stages have degree 30 and functionals psi_7 = eta, ..., psi_1, and the multiplication predecessor of
   each is the previous stage with coefficient 1, so R_j (C - x_j) = R_{j-1} down to the base stage (degree 29,
   psi_0). Hence rho times the monic suffix products of degree 0..6 has order 30, and of degree 7 order 29.
6. [M] spancheck on the reduced tableau (claimed normalization): all rooted-tree conditions through order 60 hold
   modulo 1000000009, 998244353 and 1000000007 (37,926 candidates, 406 retained); order 61 fails modulo 1000000009.
7. [X] Exact order is 60: 61 b.c^60 - 1 has nonzero residues modulo 1000000007, 1000000009, 998244353 and 2^61 - 1,
   so it is nonzero over Q. [I] Its value is -235500660411473681324571.0 +/- 0.03 (README: in (-2.35501e23, -2.35499e23)).
   The bush conditions k <= 59 hold modulo all four primes and their enclosures contain 0.
8. [I] All 60,726 printed decimals agree with the exact coefficients of the claimed normalization: largest
   |x - v| / max(1,|v|) is 4.99e-680 (8192-bit balls, radii < 6e-1413).
9. [N, I] Taylor test of the printed decimals (own code, 6144 bits), three coupled nonlinear systems in dimension 3
   (cubic; with 1/(1+y1+2y2) and 1/((1+y1+2y2)(1+y3)); with exp(y2) and 1/(2+y1^2)): scaled errors through h^60 at
   most 5.1e-185, 4.4e-184, 5.1e-194; at h^61 5.5e310, 2.6e313, 9.1e304 (`logs/taylor_decimal.log`).

**The point the supervisor asked about (preparation solves).** The claim selects minors modulo 1000000007 and encloses
the solves at 6144 bits. Validity over Q follows because a determinant that is nonzero modulo a prime, with all
entries p-integral, is nonzero over Q. My replay makes this rigorous in the stronger form needed: the entries
themselves come from earlier exact solves, and the induction in `NOTES.md` (Section 1) shows that every entry is
p-integral and every inverted matrix is invertible over Q. This holds at four primes. **Every inverse and every
division used is valid over Q [X].** The nonzero predictor normalizations, the nonzero rho entries and the divisors
x - c_l are covered by the same argument; the zero entries by exact zero balls [I].

## 2. The README, claim by claim

| README statement | verdict |
|---|---|
| Rational explicit method, classical order exactly 60, 348 stages | holds [X, P, M, I] |
| 178 <= S(60) <= 348 | holds; 178 is the project's lower bound [Q] |
| Earlier 348 in finite fields with 186 + 162 | consistent with `realization/nonlinear/build/results.jsonl` line 58 (second part 162, 348 stages) [Q] |
| 49 stages to dense order 14 with marks 0, 1/31..4/31 | holds [X] |
| 117 more stages to dense order 29 with marks 0, 1/37..7/37 (166 in all) | holds [X] |
| 15 evaluations at the other marks (181) and a 167-stage correction | holds [X] |
| 15 starting rows; an 11-stage dense-order-6 opening | holds [X] (the front is 5 after 11 rows) |
| Four preparations and four evaluations from stage 41; degree-13 minor of rank 14 | holds [X] (lower dense rows from stages 0, 33, 36, 37, 39..48) |
| 14 dense derivative rows used for integration, five marks of valuation >= 15, no new stages | holds [X] (bridge rows) |
| Six layers, integrated functionals, seven preparations after stage 152, seven evaluations; degree-28 minor of rank 29 | holds [X] |
| Replay verifies support restrictions, coincident-node divisions, nonzero normalizations | holds: zeros [I], nonzero-ness [X] |
| Preparation certificate (Section "Rational certificate"): both identities hold over Q by construction; minors from p = 1000000007; inverses checked modulo p and enclosed at 6144 bits | holds [P, X]; see the point above |
| n = e = 29, I = 7, d = 23/25, 23 marks, eta(t^j) for j <= 36 | holds [X] |
| Chain nodes (3(i-1)+7)/89; linear prefix of 152 stages with degree-28 codimension 6; seven descending preparations; base stage of degree 29; seven chain stages of degree 30; degree-29 minor of rank 30 | holds [X] |
| Suffix products give bases of P_6 and P_7, hence H1, H2 | holds [P] (Section 1, item 5) |
| Terminal row has exactly two zero entries, stages 2 and 159 (nodes 3/55, 8/113); H3 | holds [I, X] |
| -2.35501e23 < 61 b.c^60 - 1 < -2.35499e23 | holds [I]; nonzero [X] |
| Decimals within 1e-650 max(1,|v|) | holds [I] (< 4.99e-680) |
| Largest magnitudes about 5.28e131 (A) and 2.46e123 (b) | holds [I] (5.2835424e131, 2.4596531e123) |
| Seeds 3, 31, 29 | holds (the replay with these seeds reproduces every decimal) |
| `run.sh` replay and its Taylor test | not run (rules); replaced by own Taylor test |

**Errors in the README: none found.** Remarks:

- R1 (normalization, as at order 50). Theorem E puts z_s = 1 at the stages with rho_s = 0, so the endpoint tableau
  depends on the normalization of the correction at stages 2 and 159. **The decimals use the unit-diagonal
  normalization of the signed rows (zt = z)**, as at order 50. With zt = 1 one gets another rational 348-stage
  method of order 60 [M] (spancheck modulo 1000000009), with max |a| about 1.44e205; 651 printed decimals do not match
  it. The README does not say which normalization it uses.
- R2. The exact coefficients are not small: the heights of the prepared functionals triple with each preparation
  (2.1e5, 6.2e5, 1.9e6 bits in the first three), so the rational tableau cannot be written out. The README's "[X]" for
  the preparations refers to exact statements proved by modular and interval computations, not to exact arithmetic
  over Q. That is legitimate (Section 1), but the README does not say so.

## 3. Controls

- spancheck and the Taylor test on the rational order-8 method `realization/nonlinear/build/methods/order8_s11.txt`:
  order 8 holds (over Q and modulo 1000000009), order 9 fails; with a_{5,2} += 1/1000, a_{5,3} -= 1/1000 the first
  failure is at order 3; Taylor: first error at h^9, and at h^2 after a_{5,2} += 1/1000 (`logs/controls_*.log`).
- spancheck on the reduced 348-stage tableau with a_{300,150} += 1: failure at order 2; with a_{300,150} += 1,
  a_{300,151} -= 1, or a_{348,340} += 1, a_{348,20} -= 1 (row sums kept): order 3 (`logs/spancheck_modp.log`).
- Taylor test of the decimals with a_{300,150} += 1e-10: errors of 1e1804 from h^2 on.
- Reproducibility: phase 1 run twice gives byte-identical output; the choices made modulo 1000000007 replay at three
  other primes and in balls (each replay asserts the same sequence of matrix shapes).
- The ball replay reproduces all 60,726 decimals to 5e-680, which also tests the reimplementation of the recipe:
  an error in any random call, node or choice would show up there.

## 4. Cost (laptop, one core; the workstation was unreachable)

| step | time | peak memory |
|---|---|---|
| phase 1, exact engines (`build60.py`) | 21 s | 0.19 GB |
| replay modulo a prime incl. both endpoints (`ring60.py modp`) | 2 s | 0.05 GB |
| ball replay at 8192 bits and comparison of all decimals | 34 s | 0.24 GB |
| spancheck order 60 modulo a 30-bit prime | 33 s | 70 MB |
| Taylor test, one system, 61 coefficients, 6144 bits | 20-24 s | 0.33 GB |

Not run: spancheck modulo 2^61 - 1 (stopped at the one-minute laptop limit; its replay residues were computed), the
full exact run of the lower predictor, spancheck over Q (impossible here: the rational tableau cannot be written out).
