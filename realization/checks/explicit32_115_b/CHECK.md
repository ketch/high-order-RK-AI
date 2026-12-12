# Check B of the 115-stage methods of order 32 (2026-12-11)

Checker B, reporting to the realization supervisor. Claim checked [N]: the tableaux
`realization/diag32/methods/erk32_115_Z32s_231d.txt` (removed 2026-12-12; kept copy `search/solutions/s115_p32_exactZ32s_231.txt`; see realization/cleanup/METHODS.md) and `erk32_115_Z32s_120d.txt` (removed 2026-12-12; kept copy `search/solutions/s115_p32_exactZ32s_120.txt`; see realization/cleanup/METHODS.md) (110 digits) are explicit
Runge-Kutta methods with 115 stages and classical order 32 (`realization/diag32/NOTES.md` Sec. 2; previous record 118,
FINDINGS 170).

Labels: [N] numerical; [X] exact (here: exact integer/structure checks of the files); [H] rough estimate.
Notation: h = step size; E(h) = error; "exponent" = log2(E(h)/E(h/2)), the observed order of the error
(about p+1 for the local error and p for the global error of a method of order exactly p). b, A, c = A1 as usual;
"relative defect" as defined in the two tools (forest: |(k+1) b.v - kappa| / max(|b_i v_i|, |kappa|); series:
|numerical - exact| / |exact| for the coefficient of h^k).

## Verdict

**Holds [N]**, for both files: order 32 to the accuracy of the stored digits, not order 33. Forest and series tests with
settings the author did not use, and an actual integration of three ODEs, all agree. One limitation of the ODE test,
not a problem with the claim: for the two nonlinear problems the errors in the range that 110 digits can resolve are
dominated by error terms of order h^35 (local), so those runs show exponents of 35 (local) and 34 (global), not 33/32.
The linear nonautonomous problem, whose error terms do not involve the large entries of A, shows exactly 33 and 32.

## 1. Files [X]

| file | md5 (repository = workstation copy tested) | a entries (nonzero) | nonzero b | max abs a | max abs b |
|---|---|---|---|---|---|
| erk32_115_Z32s_231d.txt (removed 2026-12-12; kept copy `search/solutions/s115_p32_exactZ32s_231.txt`; see realization/cleanup/METHODS.md) | 843571d07c5f1a05717b8edac721f1ca | 5550 of 6555 | 102 of 115 | 6.4e27 | 1.84e9 |
| erk32_115_Z32s_120d.txt (removed 2026-12-12; kept copy `search/solutions/s115_p32_exactZ32s_120.txt`; see realization/cleanup/METHODS.md) | aad6c2244e67611cc3acd87ae29dc94d | 5548 of 6555 | 102 of 115 | 4.95e26 | 2.62e8 |

(`structure_check.py`, `structure.log`; md5 sums also printed by the runs on the workstation, `runode*_*.out`.)

- Both are strictly lower triangular (every "a i j" line has 1 <= j < i <= 115; asserted while reading), with no
  duplicate entries and exactly 115 b entries. Stage 1 has an empty row. All 115 stages influence the output (each
  stage reaches a stage with nonzero b through nonzero entries of A), so the stage count is 115.
- Each has 10 pairs of stages with equal nodes c_i = c_k (the same index pairs in both files), but in every pair the
  rows of A differ (by 0.02 to 1e15), so no pair of stages is trivially the same.
- The files are distinct methods, not copies: max |a1 - a2| = 6.4e27, 5433 of 5553 entries differ by more than 1e-6,
  max |b1 - b2| = 1.8e9, max |c1 - c2| = 0.60. Their headers name different zeros (Z32s lines 231 and 120) and
  different hidden parameters.

## 2. Project tools with new settings [N]

Run on the workstation, one core each, 16 GB cap; peak memory 285 MB, 2.2 min (forest) and 11 s (series).

- `forest_random.py FILE 115 33 37 110`: seed 37 and 110 digits (the author used seed 4711 and 140 digits,
  `diag32/NOTES.md` Sec. 2).
- `series_789.py` = `realization/checks/tools/series_test_own.py` with the random systems 7, 8, 9 instead of 1, 2, 3
  (one-line change; the 118-stage check used 4, 5, 6).

| method | forest, orders 1-32 (largest relative defect) | forest, order 33 / 34 | series, systems 7, 8, 9, orders 1-32 (largest) | series, order 33 |
|---|---|---|---|---|
| 231d | 2.8e-76 (at order 31) | 7.9e-15 / 8.6e-14 | 1.8e-55, 8.6e-57, 1.3e-56 | 0.13, 0.044, 0.063 |
| 120d | 2.9e-78 (at order 16) | 4.7e-16 / 1.9e-15 | 8.3e-54, 2.5e-54, 5.1e-54 | 26, 1.8, 24 |

Through order 32 the defects are at the level of the stored digits; at order 33 the series defects are of order 1
(0.04 to 26), so neither method has order 33. The forest defect at order 33 is small only in relative terms
(it is divided by max |b_i v_i|, which is large here); it is still 60 orders of magnitude above the defects at
orders <= 32. Remark: for 231d the order-33 forest value 7.9e-15 coincides (to two digits) with the author's value
for seed 4711, while the values at orders 2-32 and 34 differ between the two seeds; I did not investigate this. Logs:
`forest_*_s37.log`, `series_*_789.log`.

## 3. Integration of actual ODEs [N]

`ode_test.py` (own code, mpmath): manufactured solutions in R^3, y' = g(t, y) - g(t, phi(t)) + phi'(t), exact solution
y = phi; c = A1 is used for the time argument. Two nonlinear problems (P1: g autonomous, sin/exp/rational terms; P2:
g depends on t inside cos, sin, exp) and one linear nonautonomous problem (P3: g = M(t) y with three noncommuting
3x3 matrices). For linear problems only the conditions b w 1 (words w in A and C) enter. Local test: one step from
t0 = 1/4 with h = 2^-1 .. 2^-11; global test: N = 2 .. 1024 steps on [0, 1]. Runs at 400 and 640 bits, and at 400 bits
with every coefficient first rounded to 100 or 90 significant digits. The script was validated on classical RK4
(exponents 5.00 local, 4.00 global). Full tables: `ode_*.log` (P1, P2), `ode3_*.log` (P3); `tabulate.py` prints them
side by side.

**Stage blowup.** For large h the stage values of these tableaux become large, although the vectors A^k 1 and
A c^k are of moderate size (at most about 100 for k <= 15, computed for 231d); the script stops a step when a stage value exceeds 1e3
(otherwise nested exp() never finishes; in a laptop scan the first values above 1e3 were 5e3 to 7e13). This happens
for h >= 1/8 (231d) and h >= 1/4 (120d) on P1/P2, and on P3 for h = 1/2 (and N = 4, h = 1/4, in the global run of
231d). All results below use smaller h.

Observed exponents (400 bits, stored coefficients), from the first usable h to the last h before the floor:

| problem | method | local: h = 2^-k, exponents | local error at last h before floor | global: N, exponents | global error before floor |
|---|---|---|---|---|---|
| P1 | 231d | 2^-5..2^-10: 39.1, 38.1, 35.8, 34.9, 34.9, 35.0 | 9.0e-84 (2^-10) | 32..1024: 38.0, 37.8, 35.5, 34.0, 34.0, 34.0 | 4.6e-80 (1024) |
| P1 | 120d | 2^-4..2^-9: 40.2, 38.9, 37.8, 35.9, 34.8, 34.9 | 3.6e-78 (2^-9) | 16..512: 40.1, 37.8, 37.5, 35.0, 34.0, 34.0 | 9.6e-75 (512) |
| P2 | 231d | 2^-5..2^-10: 38.3, 38.6, 38.4, 37.7, 36.4, 35.5 | 2.2e-85 (2^-10) | 32..1024: 37.9, 37.7, 37.2, 35.9, 34.8, 34.2 | 1.8e-81 (1024) |
| P2 | 120d | 2^-4..2^-9: 38.5, 38.7, 38.4, 38.3, 37.5, 36.3 | 1.1e-79 (2^-9) | 16..512: 45.7, 37.2, 37.5, 36.9, 35.7, 34.6 | 4.4e-76 (512) |
| P3 | 231d | 2^-3..2^-8: 33.15, 33.13, 33.07, 33.04, 33.02, 33.01 | 4.3e-83 (2^-8) | 16..256: 32.65, 32.27, 32.12, 32.06, 32.03 | 7.9e-80 (256) |
| P3 | 120d | 2^-3..2^-8: 32.15, 32.55, 32.78, 32.89, 32.95, (32.52) | 2.6e-82 (2^-8) | 8..256: 33.04, 32.32, 32.09, 32.04, 32.02, 32.06 | 1.2e-79 (256) |

(The P3/120d value 32.52 at 2^-8 is already affected by the floor.)

- **P3 (linear, nonautonomous): exponents 33.0 (local) and 32.0 (global)**, as expected for order exactly 32 on this
  class of problems: the order-33 error term is present (local error about 1.3e-3 h^33 for 231d), and all lower terms
  are below it.
- **P1, P2 (nonlinear):** the exponents decrease from 38-45 and reach about 35 (local) and 34 (global) just before the
  floor. The errors are consistent with order at least 32, but the h^33 term is not yet dominant at any resolvable h:
  the local error of P1 behaves like about 2e22 h^35 (231d), much larger than the h^33 term at these h. A rough
  estimate [H]: if the h^33 coefficient of P1 is of the size seen for P3 (about 1e-3), the h^33 term dominates only for
  h below about 1e-12, where the error is about 1e-420, far below the floor of 110-digit coefficients. So this test
  cannot show the asymptotic exponent 33/32 on nonlinear problems; that would need coefficients with several hundred
  digits. The forest and series tests (Sec. 2) cover the nonlinear conditions.
- **Precision floor.** The 400- and 640-bit runs agree in every printed digit, so the working precision does not limit
  the test. Rounding the coefficients to 100 or 90 digits raises the floor by about 10^10 and 10^20 (e.g. P3, h = 2^-11:
  3.6e-89, 2.3e-79, 6.9e-69 for 231d; 1.1e-84, 3.1e-75, 5.5e-65 for 120d), so the floor comes from the stored
  coefficients. On the floor the local error scales like h^2 and the global error like h, as expected from the
  order-2 condition: with the stored digits b.c - 1/2 = -8.6e-83 (231d) and -2.6e-78 (120d) (computed in mpmath at
  130 digits). The floor is about 1e-88 (local, h = 2^-10) and 1e-85 (global, N = 1024) for 231d, and 4e-84 and
  4e-81 for 120d.
- The P1/P2 logs were made with `ode_test.py` before P3 and the 5th argument were added (md5 223e9e32...); a rerun of
  P1/P2 at 400 bits with the final script (md5 b46486446f359e0efc60318b6df16f44) gave identical output
  (`odefinal_*_p400.log`).

## 4. Problems found

None in the claim. Remarks for the write-up:

1. The order-33 failure shows clearly in the series test (defects 0.04-26) and in the linear ODE test (exponents 33/32).
   For nonlinear ODEs, the large entries of A (up to 6e27) make higher-order error terms dominate over the resolvable
   range of h (Sec. 3). Anyone who integrates a nonlinear ODE with these tableaux in 110-digit arithmetic should expect
   observed exponents near 35/34, not 33/32.
2. The stage values blow up for h >= 1/8 (231d) or 1/4 (120d) on problems with derivatives of size 1; usable steps
   are smaller than for typical methods. This is not a defect of the order claim.
3. With the stored digits, b.c - 1/2 is -2.6e-78 (120d) and -8.6e-83 (231d) in absolute terms (relative to
   max |b_i c_i| about 1e-86 and 1e-91, in line with the forest test); this sets the floor of the ODE tests.

## Files in this folder

`CHECK.md`; scripts `series_789.py`, `ode_test.py`, `structure_check.py`, `tabulate.py`, `run.sh` (forest and series;
its first version also started ODE runs, which I stopped because of the stage blowup and replaced by `run_ode.sh`),
`run_ode.sh` (P1, P2), `run_ode3.sh` (P3); logs `forest_*_s37.log`, `series_*_789.log`, `ode_*.log`, `ode3_*.log`,
`odefinal_*_p400.log`, `structure.log`, `runode*_*.out` (md5 sums); `*.time` (time and memory from `/usr/bin/time -v`).
Work copy on the workstation: folder `rk_chk115_b` in the home directory. No job of mine is running.
