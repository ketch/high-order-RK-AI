# Check A of `cgpt/order50`: method and reproduction

Date: 2026-12-14. Checker A, reporting to the realization supervisor. Check B works independently on the same claim;
its folder was not read. Verdicts are in `CHECK.md`. Labels: [P] proved (argument read and rederived here), [X] exact
computation over Q with own code, [M] computation modulo a prime, [I] interval (ball) arithmetic, [N] numerical,
[Q] quoted (location given).

Checked: `cgpt/order50/README.md` and the decimal tableau `search/solutions/s266_p50_rational_1.txt` (both untracked
when checked; SHA-256 of these and of the other files in `cgpt/order50/` in `inputs.sha256`). The claim's code
(`moments.py`, `predictor.py`, `method.py`, `tableau.py`, `audit.py`) was read to learn its choices (seeds, nodes,
layers, the order of random calls, the canonical linear-algebra choices); it was neither run nor imported. Its two
JSON seed files were read as data.

## Notation

As in `realization/nonlinear/build/NOTES.md` (Sections 1-3, checked in `realization/checks/nonlinear/CHECK.md`):
P_k = polynomials of degree <= k; J = integration from 0; a stage has a node x, a degree k, a functional f on P_k
(f[j] = value on t^j), and a valuation bound v; a *k-row* and a *good row* are as in Lemmas 0 and A there.
n = e = 24 (dense order of the predictor, degree of the correction system), g = 20 marks, I = n + 1 - g = 5,
d = 23/25 (scaling of the correction), pi(t) = product of (t - x) over the marks, eta(t^j) = d^{-j} int_0^1 pi(1-s) s^j ds.
"Reversed stage sp" (sp = 0..127) of the correction is its original stage j = 127 - sp, with node X_sp = 1 - d c_j.

## 1. What was built [X]

`code/stages.py` (Lemma A engine) and `code/build.py` rebuild the construction over Q:

1. **Predictor** (124 stages, dense order 24). Same recipe as the claim: `random.Random(3)`, the 8-stage seed
   `dense5.json`, eight layers with valuation threshold 6, the finish of order 10 (three prepared evaluations),
   eleven layers with threshold 12, the "extend" step that stops at 114 rows, and the final five preparations and
   evaluations of order 24. Canonical choices: the first independent subset of rows in index order, reduced
   row-echelon null-space bases, unique solutions of the predecessor systems (checked exactly as identities, also
   for square systems).
2. **Dense output.** 24 rows of degree >= 23 are chosen as the claim does (sorted by height, greedy independence
   modulo 1000000007); their 24 x 24 functional matrix has nonzero determinant over Q [X], so the k-rows B_d for the
   coefficients of t^d of y' (d = 0..23) are obtained by an exact solve. 14 evaluation stages Y(x) at the new marks.
3. **Correction** (128 stages, linear system admissible at 24): `random.Random(29)`, the seed `initial.json`, two
   short layers, the pipeline towards the terminal functional eta (`pipe_terminal`), and three further stages at
   1/991, 5/991, 9/991.
4. **Realization** of all stages by Lemma A in normalized coordinates: for stage i with combinations g, m of earlier
   good rows r_j: G = sum g_j r_j, M' = sum m_j r_j, m_l = M'_l / (x - c_l) (with M'_l = 0 checked where c_l = x),
   z_i = f_i(1) + sum m_l, a_i = (G + sum_l m_l a_l)/z_i, r_i = (-m, z_i). Every z_i is nonzero, and every row sum
   equals its node exactly.
5. **Endpoint** (Theorem E): `code/ring_assemble.py` (in F_p or in balls), `code/exact_rows.py` and
   `code/expand_all.py` (over Q), with the formulas written out in their docstrings: G_sp = z_sp (k_sp - Y'(X_sp) - F_pi(X_sp)),
   w = y(J F_pi) + A2 G, U_sp = Y(X_sp) + w_sp/z_sp, y1 = Y(1) + <F_pi> + b2 G, z_sp = rho_sp/pi(X_sp) or 1 where
   rho_sp = 0.

Exact checks made along the way (all in `logs/build_v2.log`):

- the predecessor identities of every stage (functionals of the g- and m-combinations on P_{k-1}), the degree and
  valuation thresholds of the rows used, 2v >= k+1 for every predictor row, the support valuations of every realized
  good row, and the zero entries of M' at repeated nodes;
- at 114 rows the ranks of valuation->=12 rows on degrees 22 and 23 are 21 and 15 (as the README states); the six
  marks of valuation >= 25 have nodes 0, 978/997, 693/997, 22/997, 987/997, 379/997;
- the 20 marks are distinct; the correction rows 120..125 (one-based) form the chain of the README (degree 24, then
  five rows of degree 25 whose multiplication predecessor is the previous row with coefficient 1), with functionals
  equal to eta and its successive suffix multiples; after the three extra stages the correction is full on P_24;
- H3: the zero entries of rho are exactly the one-based correction stages 2, 113-118, 126-128, and pi(1 - d c_j) = 0
  exactly there and only there.

## 2. Two normalizations of the correction (finding)

Theorem E sets z_s = 1 at the stages with rho_s = 0, so its output depends on the normalization of the linear system
(At, Ct, zt) at those stages; any normalization satisfies the hypotheses, so each gives a method of order 50. My first
assembly used the normalized system (zt = 1, rows r_i with r_i[i] = z_i); its tableau ("variant N") is a different
266-stage method from the claimed one. The claim uses the unit-diagonal normalization (signed rows R_i with
R_i[i] = 1, zt = z). `ring_assemble.py --hat` converts: At_hat = Z At Z^-1, rows R = r Z^-1, b2 = zt reversed, and
z_sp -> z_sp / z_j where rho_j != 0 (unchanged 1 elsewhere); `code/correction_z.py` supplies the z_j and rho.

## 3. Results (details and verdicts in `CHECK.md`)

- [X] Every hypothesis of Lemma A / Lemma B / Theorem E listed in Section 1 holds exactly over Q
  (`logs/build_v2.log`, `logs/claimed_normalization_modp_arb.log`).
- [I] In the claimed normalization the exact tableau agrees with all 35,511 printed decimals to
  |x - v| / max(1,|v|) < 4.93e-430 (8000-bit balls built from the exact data, radii < 2e-2256); max |a| = 1.3947020e84,
  max |b| = 5.4904339e86; 51 b.c^50 - 1 = 8.2458740031051307430e29 +/- 4.4e9.
- [X] b and rows 139 and 266 expanded exactly and compared exactly with the decimals (`logs/exact_rows.log`); sizes:
  b up to 1.1e5 bits per entry (1.5e7 bits in all), row 139 up to 6.2e5 bits (5.6e7 in all), row 266 up to 7.3e5
  bits (8.1e7 in all).
- [M] spancheck through order 50 holds modulo 1000000009, 998244353, 2^61 - 1 and 1000000007 for both
  normalizations; order 51 fails modulo 1000000009 (first failing tree printed in the logs).
- [X] 51 b.c^50 - 1 != 0 (nonzero residue modulo four primes); bush conditions k <= 49 hold modulo four primes.
- [N, I] Taylor test of the decimals on three nonlinear systems: errors <= 2e-167 through h^50, about 1e236 at h^51.

Open: spancheck directly on the expanded exact file (modulo primes, and over Q, which I expect to be infeasible);
not run because the workstation connection was lost (script `~/rk_cgpt_order50_a/run_exactfile.sh`).

## 4. How to reproduce (workstation, one core each unless noted)

```sh
python3 code/build.py DATA OUT          # DATA holds dense5.json, initial.json; writes OUT/checkpoint.pkl (40 min, 3.2 GB)
python3 code/correction_z.py DATA OUT/checkpoint.pkl OUT/correction_z.pkl        # 8 min
python3 code/ring_assemble.py OUT/checkpoint.pkl modp P OUT/modP.txt [--hat OUT/correction_z.pkl]   # 2 min
python3 realization/checks/tools/spancheck/spancheck.py OUT/modP.txt 50 P                          # 21 s
python3 code/ring_assemble.py OUT/checkpoint.pkl arb 8000 s266_p50_rational_1.txt --hat OUT/correction_z.pkl
python3 code/taylor.py s266_p50_rational_1.txt 4096 51                        # 37 s; --perturb i j delta for controls
python3 code/exact_rows.py OUT/checkpoint.pkl OUT/correction_z.pkl s266_p50_rational_1.txt 0,127   # 6.5 min
python3 code/expand_all.py OUT/checkpoint.pkl OUT/correction_z.pkl s266_p50_rational_1.txt OUT/exact.txt CPU_LIST  # 40 min with 7 workers
```

`code/analyze_sizes.py` prints the sizes of the exact data. `code/compare.py` holds the exact decimal parser used by
`exact_rows.py` and `expand_all.py` (its main program, for a pickled expanded tableau, was not used).
