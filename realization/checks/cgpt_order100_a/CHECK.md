# Check A: ChatGPT's explicit RK method of classical order 100 with 769 stages over Q

Date: 2026-12-15. Checker A, reporting to the realization supervisor. Check B works independently (its folders
were not read). Not peer reviewed, not formalized. Method, notation and reproduction: `NOTES.md`. Inputs (untracked
when checked): `cgpt/order100/` and `search/solutions/s769_p100_rational_1.txt`, SHA-256 in `inputs.sha256`. The
claim's code was read, not run or imported; every computation below is my own code (`code/`) or the project's
spancheck tool.

Labels: [P] proved (argument read and rederived here), [X] exact (over Q, or a statement about Q proved by a
computation in F_p as explained in `NOTES.md`, Section 1), [M] modulo a prime, [I] ball arithmetic, [N] numerical,
[Q] quoted.

## 1. Verdict

**The claim holds.** There is an explicit Runge-Kutta method with 769 stages and rational coefficients whose
classical order (all rooted trees, general nonlinear systems) is exactly 100. It is the method defined by the
README's recipe with the pivots chosen modulo 1000003. With the lower bound 351 (`figures/lower_bounds.txt`, line 96
[Q]) this gives **351 <= S(100) <= 769**, and S(p) <= 769 for every p <= 100 (a method of order 100 has order >= p).

The evidence:

1. [X] **Rebuild.** My own implementation of the recipe (`code/o100.py`, with the order-50 seed engine `stages.py`
   of the earlier checks), run modulo 1000003, reproduces ChatGPT's finite-field tableau **byte for byte**: SHA-256
   `fa89378e...c40640`, the value printed in `cgpt/order100/verify.log` [Q]. 101 b.c^100 - 1 = 899504 modulo
   1000003, as in the README. Stage count 380 + 29 + 360 = 769; the tableau is strictly lower triangular (every
   entry on or above the diagonal is structurally zero, and was checked to be zero in every replay).
2. [X] **Exactness of the modular data.** The same program, with the 764 decisions recorded modulo 1000003, was
   replayed modulo 1000000007, 1000000009, 998244353 and 2^61 - 1 and in 20000-bit balls. Every division (99,242)
   and every matrix inversion (387, up to 50 x 50) succeeded in each ring. By the argument of `NOTES.md`, Section 1,
   every inverted matrix (every `fit` basis, every preparation minor, both dense-output selections) is invertible
   over Q, every forward z_i is nonzero, and the reduced tableaux are reductions of the exact rational tableau.
3. [X] **Seeds over Q.** The 124-row predictor seed and the 28-row linear opening were built exactly with my code,
   all their predecessor identities checked exactly, and both were realized exactly over Q (A entries up to 5.5e5
   bits): no coincident node lies in the support of a multiplication predecessor (so the claim's ball check of
   "exact zero numerators at coincident nodes" is vacuous; Lemma A allows equal nodes outside that support), no
   stage in the support of a forward signed row has smaller valuation than the row, and every z is nonzero.
4. [P] **Predecessor identities over Q.** Every identity is a square solve, a preparation solve (square system
   containing all residual equations), the moment chain, the integration by parts with exact leading-term subtraction,
   or an exact fit in the warm phase (`NOTES.md`, Section 1). All 46,548 identities were also rechecked modulo each of
   five primes (equality) and in balls (enclosure of 0) [M, I]. The Lemma A hypotheses checked in every replay:
   2v >= k+1 and v <= k+1 for every forward stage; every multiplication predecessor has valuation >= v and degree
   >= k-1; entries outside the support masks vanish structurally; all forward z_i nonzero ([X]; also [I], min |z| >=
   0.298).
5. [P, X] **Lemma B / dense order 49.** `coefficients(48)` of the forward block has a full minor of rank 49 [X], so
   the front is 48 and the predictor has dense order 49. The 11 existing marks (0 and j/1033, j = 1..10) have
   valuation >= 50 (the origin 66; the evaluations 50 = K + 2 with degree 49, m empty). The 40 marks are distinct.
6. [P, X] **Theorem E, n = e = 49, I = 10.** The correction is admissible at 49 (`coefficients(49)` has rank 50
   [X]). H1/H2: the base stage (zero-based 349) has degree 49 and functional psi_0; the ten chain stages 350..359 have
   degree 50, functionals psi_1, ..., psi_10 = psi (exact, from `stages.terminal` with d = 1), and multiplication
   predecessor exactly the previous chain stage with coefficient 1. Hence R_j (C - x_j) = R_{j-1} (unit-diagonal
   rows), so rho C^i is a combination of rho times the monic suffix products of degrees 0..i, which are R_10, ...,
   R_{10-i}; these have order 50 for i <= 9 (H2) and order >= 49 with functional psi(t^i .) for i <= 10 (H1) [P].
   H3: pi(1 - c_s) = 0 exactly at the one-based correction stages 2 (node 3/55) and 349 (node 328/1009) [X, exact
   rational evaluation]; at exactly these two stages the terminal row is structurally zero (outside its support
   mask; exact zero balls in the ball replay), and every other entry is nonzero modulo all five primes, hence nonzero
   over Q [X] (and certified nonzero in balls [I]). Theorem E (checked in `realization/checks/nonlinear/CHECK.md`
   [Q]) gives classical order >= 49 + 49 + 2 = 100.
7. [M] **spancheck** (all rooted trees, autonomous form c = A1): all conditions through order 100 hold modulo
   1000003, 1000000007 and 998244353 (182,377 candidates, 867 retained, 20-22 min and 0.24 GB each); with order 101
   modulo 1000000009 all conditions through order 100 hold and the first failure is at order 101 (a tree whose
   root has 8 subtrees of two vertices and 28 subtrees of three vertices, gamma 1.588e26).
8. [X] **Exact order 100.** 101 b.c^100 - 1 has nonzero residues modulo all five primes (e.g. 899504 modulo 1000003,
   39583143 modulo 1000000007), so it is nonzero over Q. [I] Its value: 2.755451120613939854337567e42 +/- 3.1e17
   (README's `verify.log`: 2.755451121e42 [Q]). The bush conditions k <= 99 hold modulo all five primes and their
   enclosures contain 0.

**What is [X] and what is [M] here.** Exact over Q: the seeds (built, checked and realized over Q); every
nonsingularity, nonvanishing and nonzero-ness statement (via p-integrality, Section 1 of `NOTES.md`); H3; the stage
count; explicitness (structural); exact order (101 b.c^100 - 1 != 0). The predecessor identities after the seeds are
[P] (they hold by construction) plus [M]/[I] rechecks; they were not recomputed over Q, because the exact functionals
are too large (Section 4). The order conditions themselves are [P] (Theorem E with the hypotheses above) plus [M]
(spancheck at four primes); there is no exact (over Q) evaluation of the 769-stage tableau, which cannot be written
out.

## 2. The README, claim by claim

| README statement | verdict |
|---|---|
| Rational explicit method, classical order exactly 100, general nonlinear systems, 769 stages | holds [X, P, M, I] (Section 1) |
| 351 <= S(100) <= 769 with the project's lower bound | holds; 351 is `figures/lower_bounds.txt` line 96 [Q] |
| Earlier finite-field construction: 769 = 377 + 37 + 355 | as in `realization/nonlinear/build/results.jsonl` line 98 (dense 377, pool 37, second 355) [Q] |
| Steps 124 / +256 = 380 / +29 = 409 / +360 = 769 | holds [X] |
| Seed: 33 rows for dense order 11, 114 rows before the last five preparations, 124 for dense order 24, six reusable marks | holds [X] (seed rebuilt exactly; ranks 21, 15 at 114 rows) |
| Pivots after reduction at 1000003; seeds 3 / 23, 17 / 29, 31 | holds: with these choices and seeds my code reproduces the claim's modular tableau byte for byte (SHA-256 equal) [X] |
| Arithmetic = rational constants, sums, products, divisions, inverses of nonsingular rational matrices; minors nonsingular because nonzero modulo the prime | holds [X]: all 387 inversions and 99,242 divisions are units modulo five primes; the induction of `NOTES.md` Section 1 makes this rigorous |
| Four ways to supply a predecessor (rational openings; square moment matrix; pipeline integration by parts P_i J = sum J^{u+1} P_i^{(u)}; preparations with residuals stacked on every complementary column) | holds [P]; identities rechecked modulo five primes and in balls [M, I]; the leading-term subtraction ends with remainder 0 in every replay |
| "The modular replay additionally multiplies out both predecessor identities on every monomial"; "vanishing residuals in a finite field alone would not establish the characteristic-zero result" | correct; my replays do the same (46,548 identities each); the characteristic-zero validity rests on the square-solve structure [P] |
| Coincident nodes: "the original opening is also assembled in ball arithmetic to certify exact zero numerators" | true but vacuous: realized exactly over Q, no coincident node lies in the support of any multiplication predecessor of either seed [X] |
| 380-stage predictor spans the 49 derivative functionals on P_48; last ten evaluations at j/1033; origin = 11th mark | holds [X] |
| 29 other marks: 52/55, 681/1009, j/1049 (j <= 27); pi = monic polynomial on the 40 marks | holds [X] |
| psi_10(p) = int_0^1 pi(1-t) p(t) dt, psi_{j-1}(p) = psi_j((t - j/1039) p) | holds [X] (by construction, exact functionals) |
| 339-stage prefix; ten descending preparations and one base stage; ten ascending stages; full degree-49 minor | holds [X] |
| Suffix products give a basis in each degree: H1 through degree 10, H2 through degree 9 | holds [P] (Section 1, item 6) |
| Terminal row has exactly two zeros, one-based stages 2 and 349, nodes 3/55 and 328/1009; support propagation incl. zero-reducing weights; other components nonzero modulo the prime; H3 | holds [X] (structural zeros; nonzero modulo five primes and in balls) |
| Theorem E with n = e = 49 gives order 49 + 49 + 2 = 100 | holds [P] |
| 101 b.c^100 - 1 = 899504 modulo 1000003, so nonzero over Q | holds [X]; value 2.7554511206139398543e42 [I] |
| audit.py: three quadratic systems exact through degree 100, fail at 101; row-sum-preserving control fails at 3 | not run (rules); replaced by spancheck at four primes and my own controls [M] |

## 3. The numerical files

All comparisons are against my ball replay (`code/ballrun.py`): at 40000 bits its enclosures of the ordinary tableau
have radius <= 2.8e-6551 (absolute) for every entry; at 20000 bits <= 1.1e-530 (`logs/ball40000.log`,
`logs/ball20000.log`).

**3.1 The decimal file `search/solutions/s769_p100_rational_1.txt`.**
- [I] All 296,065 printed numbers agree with the exact coefficients to |x - v| / max(1,|v|) <= 4.5e-185, within the
  header's 1e-180. The header's other statements also hold: row sums agree with the exact nodes within 5.0e-851
  (`logs/decrows.log`).
- [I] The README's statement that rounding destroys the third-order condition is correct, and the damage is total:
  with c = A1 from the decimals, b.1 - 1, 2 b.c - 1, 3 b.c^2 - 1, 4 b.c^3 - 1 are about 1e-364, but
  6 b.Ac - 1 = 1.52e1204, 8 b.(c o Ac) - 1 = 1.62e1204, 12 b.Ac^2 - 1 = 8.3e1203, 24 b.AAc - 1 = 2.05e1204. A
  Taylor test of the decimals on three nonlinear systems fails from h^3 on (scaled error 1e2049 at h^5)
  (`logs/taylor_decimal.log`). The relative accuracy 1e-180 of entries of size up to 3.3e1057 leaves absolute errors
  up to about 1e877. **The decimal file is not a usable numerical representation of the method** (only its bush
  conditions survive, since c and b are accurate).

**3.2 The factored archive `cgpt/order100/s769_p100_factors.zip`** (forward.moves, adjoint.moves: per stage the node,
f(1), the sparse integration and multiplication weights as balls, and the dense-output selection with its inverse).
- [I] Every stored stage number overlaps my enclosure: 8,201 forward and 7,778 adjoint numbers, largest relative
  difference bounds 6.6e-964 and 8.7e-1018 (these bounds are dominated by the archive's own radii and digits); the
  dense-output selections are equal and the stored inverses agree (bounds 5.2e-816, 1.9e-838).
- Using the stored balls *with their radii* gives useless enclosures of the ordinary tableau (row sums only to
  2e558): the radii are amplified by the realization. ChatGPT's `factored.py` therefore uses the midpoints.
- [I] The tableau defined by the archive's **midpoints** (my own reader, realization and join, 40000 bits, enclosure
  radius <= 5.7e-10227) has max |A1 - c| = 3.1575e-762 (the value printed in `cgpt/order100/portable.log` [Q]),
  101 b.c^100 - 1 equal to the exact value to 25 digits, max |b - b_exact| <= 1.5e-553, but entries of A that differ
  from the exact ones by up to 9.5e167 in absolute terms (6.5e-865 relative to max(1,|a|))
  (`logs/archmid40000.log`, `logs/cmp_archmid_vs_rebuild40000.log`).
- [N] Taylor tests (16384 bits, three coupled nonlinear systems in dimension 3, h^1..h^101): see 3.3.

**3.3 Taylor tests [N]** (16384 bits, h^1..h^101, systems S1-S3 of `code/taylor_series.py`; logs
`logs/taylor16k_*.log`).
- My 40000-bit rebuild (entry errors <= 2.8e-6551): S2 and S3 errors through h^100 enclose 0 (radii <= 4.3e-1760);
  first error >= 1e-60 at h^101 (3.2e2214, 4.5e2202). S1: errors through h^100 enclose 0 (radius <= 1.9e-1752), first failure at h^101 (2.5e2205).
- **ChatGPT's archive, midpoint tableau: fails from h^51** on all three systems (S1: 1.8e903, S2: 1.9e896, S3: 3.3e895 at h^100), although its order 1-4
  residuals are <= 1.3e-1244 and its row sums agree to 3.2e-762. Cause: its adjoint side carries only 2457 digits,
  which leaves absolute errors up to 9.5e167 in A (3.2). **The README's [N] statement (Taylor residuals below 5e-672
  through order 100 for the factored form) does not hold for the ordinary tableau of the archive's numbers on these
  coupled systems.** ChatGPT's own test used two scalar triangular systems and the factored action; I did not run
  it (rules) and did not test the factored action itself.

**3.4 Sensitivity [N].** The midpoints of my own 20000-bit enclosures (absolute error <= 1.1e-530 in every entry)
define a tableau that passes the conditions of orders 1-4 to 1e-488 but whose Taylor errors exceed 1e-60 from h^52 on
and reach 3.6e897 at h^100 on all three systems (`logs/taylor_rebuild20000_S*.log`). An ordinary decimal tableau of
this method therefore needs absolute accuracy far below 1e-1500, i.e. well over 2500 significant digits for the
largest entries (about 0.7 GB as text).

**3.5 Recommendation.** Do not keep `s769_p100_rational_1.txt` as the method's numerical representation: it fails
the order-3 conditions by 1e1204. A factored form is the practical representation: the archive's stage data (node,
f(1), sparse weights, dense-output selection and inverse; 18 MB zipped) define the method compactly, and the
ordinary tableau or the action of A can be computed from them at high precision. It must carry enough digits:
ChatGPT's archive has 2457 digits on the adjoint side, which gives the absolute errors of 1e167 in A noted above.
(The user's decision on a 4000-digit factored file is tested in Section 5.) For checks of the order conditions the
exact modular tableau (`r_mod1000003.txt`, 4 MB, SHA-256 equal to the claim's) is the useful artifact.

## 4. Cost

| step | time | peak memory |
|---|---|---|
| decisions modulo 1000003 incl. the exact seeds (`o100.py choose`) | 2 min 8 s | 0.16 GB |
| replay modulo a prime (`o100.py modp`) | 36 s | 0.23 GB |
| both seeds realized over Q (`o100.py exactseed`) | 17 min | 0.17 GB |
| ball replay + comparisons, 20000 bits (`ballrun.py`) | 16 min | 3.4 GB |
| ball replay + comparisons, 40000 bits | 51 min | 6.4 GB |
| tableau from archive midpoints, 40000 bits (`archmid.py`) | 46 min | 6.9 GB |
| spancheck through order 100 modulo a prime (s = 769) | 20-22 min | 0.24 GB |
| spancheck order 101 modulo 1000000009 | 21 min | 0.25 GB |
| Taylor test, one system, 101 coefficients, 8192 bits | 5 min | 0.9 GB |
| Taylor test, one system, 101 coefficients, 16384 bits | 17-20 min | 2.6 GB |
| ball replay at 40000 bits against the 4000-digit file | 1 h 29 min | 9.8 GB |
| exact functionals over Q (`exactfun`), stopped at its 3-hour limit | 3 h | 2.8 GB |

The exact replay of the functionals over Q (`logs/exactfun.log`) reached correction stage 173 of 360 in 3 hours:
functionals of 5.7e4 bits up to stage 65, then 6.7e5 to 8.6e5 bits after the fill preparations, weights up to 2.2e6
bits, and up to 40 min per stage. An exact rebuild of the stage data over Q is out of reach here, as at order 60; so
is any exact expansion of the tableau. The cost estimate for spancheck was made by extrapolation from the order-60
runs (about 11 min predicted, 20 min observed), not by a short run.

## 5. The 4000-digit factored file `search/solutions/s769_p100_factored_4000digits.zip` (2026-12-15)

The file was produced by another checker's code (not read here). SHA-256 92838dc8...cabc40. Its layout is that of
ChatGPT's archive (forward.moves, adjoint.moves), with plain decimals of about 4000 digits. It was tested only with my
own code: the reader and realization of `code/ballrun.py`, the join of `code/o100.py` and `code/taylor100.py`. The
reference is my 40000-bit ball rebuild (entry radius <= 2.8e-6551).

- **[I] Stage data against my enclosures** (`logs/ball40000new.log`). All 8,201 forward and 7,778 adjoint stage
  numbers agree with my enclosures to relative difference <= 4.75e-4000. They are not inside the enclosures (6,920
  and 6,359 are disjoint) because they are rounded decimals: the file carries 4000 digits, as stated. The
  dense-output selections are equal. The stored inverses agree to 4.6e-4000 and 4.5e-4000.
- **[I] Its ordinary tableau against my rebuild.** I built the tableau defined by the file's numbers in balls at
  40000 bits (radius <= 5.7e-10227) (`logs/archmid_new4000.log`). Against the 40000-bit rebuild:
  - max |a - a_exact| <= 4.2e-2903 (relative to max(1,|a|): 1.6e-3953);
  - max |b - b_exact| <= 1.9e-3023;
  - max |A1 - c| <= 6.4e-3873;
  - 101 b.c^100 - 1 equals the exact value to all 25 digits printed.
  The terminal row of the correction has exact zeros at one-based stages 2 and 349, as in the rebuild.
- **[N] Taylor test of that tableau** (16384 bits, systems S1-S3, h^1..h^101; `logs/taylor16k_archmid_new4000_S*.log`).
  - Scaled errors through h^100 are at most 4.7e-1217 (S1), 2.4e-1223 (S2) and 2.9e-1225 (S3).
  - The first error >= 1e-60 is at h^101 on all three systems (2.5e2205, 3.2e2214, 4.5e2202, the same values as for
    the exact rebuild).
  - The order 1-4 residuals enclose 0.
  **The file represents the order-100 method well: order 100 holds numerically, and h^101 fails as it should.**
- **[N] Control: the same file rounded to 1000 significant digits** (`code/truncate_moves.py`;
  `logs/archmid_cut1000.log`, `logs/taylor16k_archmid_cut1000_S*.log`).
  - Its tableau differs from the exact one by up to 1.3e98 in A (2.7e-953 relative) and 1.8e-23 in b.
  - Its order 1-4 residuals are still tiny (at most 7.5e-1412).
  - **The Taylor test fails from h^42 on all three systems**, with errors up to 4.3e1783 at h^100.

So 1000 digits are far too few and 4000 digits suffice, with a margin of about 1200 digits at h^100. This agrees with
3.3 and 3.4: ChatGPT's 2457-digit adjoint side fails from h^51, and 1.1e-530 errors in A fail from h^52.

## 6. Controls

- Known method: spancheck on `realization/nonlinear/build/methods/order8_s11.txt`: order 8 holds over Q and modulo
  1000003, order 9 fails; with a_{5,2} += 1/1000 the first failure is at order 2, with a_{5,2} += 1/1000,
  a_{5,3} -= 1/1000 (row sums kept) at order 3 (`logs/controls_spancheck_order8.log`).
- Rebuilt tableau modulo 1000003 with a_{500,250} += 1: failure at order 2; with a_{600,300} += 1, a_{600,301} -= 1,
  or a_{769,700} += 1, a_{769,20} -= 1 (row sums kept): failure at order 3 (`logs/span_control_*.log`).
- Construction: adding 1 to one integration weight (forward stage 300) or one multiplication weight (stage 250) is
  rejected by the exact predecessor identity check (`logs/control_perturb_*.log`).
- Reproducibility: the replays at four other primes and in balls follow the 764 recorded decisions in step (each
  replay asserts the kind and shape of every decision); the run modulo 1000003 reproduces the claim's file byte for
  byte, which tests every random call, node and choice of the reimplementation.
