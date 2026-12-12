# Optimized explicit Runge-Kutta methods of order 12 with 19 stages

Date: 2026-12-08. The supervisor repeated the test of all order conditions and the comparison with Feagin's method with separate code (`../../checks/order12_opt/`), and read the argument of Section 6: correct. The rest was not checked by others. Labels: [N] numerical; [I] certified with ball arithmetic; [P] argument given here; [Q] quoted.
Notation as in `../../checks/one_more_order12_nonlinear/CHECK.md` ("CHECK"): a = c_4, x6 = c_6 = c_7, x8, x9, x10 = c_8, c_9, c_10; reflected nodes h_i = 1 - c_(20-i), d = h_4 = h_5; r_2 = h_2/d, r_3 = h_3/d; th = mixing parameter of stages 15, 16; kappa: Section 2.
Free parameters of a family: c_11, r_2, c_2/a.

## 1. Results

**Definitions.** C13 = 2-norm, over the 12,486 rooted trees t of order 13, of (b.Phi(t) - 1/gamma(t))/sigma(t) (gamma = density, sigma = order of the symmetry group).
E = s C13^(1/12), s = number of stages: for equal numbers of function evaluations the global error is, very roughly, proportional to E^12 (it ignores which trees matter for a given problem). "Real", "imag": largest x with |R| <= 1 + 1e-9 on [-x, 0] and on [0, ix], R = stability function.

| method | s | C13 | max abs a_ij | sum abs b_i | nodes in | E | real | imag |
|---|---|---|---|---|---|---|---|---|
| **`search/solutions/s19_p12_realization_balanced.txt`** | 19 | 6.66e-8 | 42.97 | 4.56 | [0, 1] | 4.79 | 4.20 | 2.74 |
| **`search/solutions/s19_p12_realization_minerr.txt`** | 19 | 5.63e-8 | 51.1 | 5.81 | [0, 1] | 4.73 | 4.20 | 2.74 |
| **`search/solutions/s19_p12_realization_smallcoef.txt`** | 19 | 1.38e-6 | **4.18** | 1.77 | [0, 1.0358] | 6.17 | 3.45 | 2.42 |
| previous best, `search/solutions/s19_p12_realization_small.txt` | 19 | 1.42e-7 | 137.5 | 3.99 | [0, 1.0693] | 5.11 | 4.63 | 2.89 |
| Feagin 12(10) [Q] | 25 | 1.37e-7 | 12.4 | 1.74 | [0, 1] | 6.70 | 3.01 | 1.06 |
| Ono 12(9) [Q] | 29 | 3.15e-8 | 212 | 3.94 | [0, 1] | 6.88 | 3.02 | 2.41 |

All numbers [N] (`logs/errnorm.log`, `logs/stability.log`). The coefficients of the published methods are those distributed with NodePy (`rk1210.txt`, 60 digits; `rk129hiroshi.txt`); only their weights of order 12 are used. They are not stored here (`published.py` converts them).

Fixed parameters (exact): balanced c_11 = 103/1000, r_2 = 3813/10000, c_2/a = 39/100; minerr 7/40, 421/1000, 193/500; smallcoef 93/250, 427/1000, 191/500.

**No method with max abs a_ij < 42.97 and all nodes in [0, 1] was found.** The small coefficients of `smallcoef` come with two nodes c_4 = c_5 = 1.0358 (and c_12 = 1.0267) outside the step. None of the 19-stage methods has an embedded method here.

Tests:
- `supervisor_alltrees.py FILE 19 12`: all 7813 conditions hold with |gamma b.Phi - 1| <= 1.9e-102 (balanced), 2.1e-102 (minerr), 2.4e-103 (smallcoef); order 13: not satisfied (0.35, 0.27, 2.1 among the first 3000 trees) [N, `logs/alltrees_*.log`].
- `refine.py`: both Krawczyk tests of CHECK pass, 131 numbers are certified nonzero, all 7813 residuals are enclosed in intervals that contain 0, with bounds below 1e-265 [I, `logs/refine_*.log`]. See Section 6 for c_8 = c_3.

## 2. Evaluation (`family.hpp`)

The linear problem of CHECK (9 equations, 9 unknowns) reduces to **5 equations for (a, x6, x8, x9, x10), without c_11** [P; agrees with F1 to F5 of `../order12_nonlinear/NOTES.md`]: E1, E2, E3 of CHECK, and two from the right half.
Let f_5 be the polynomial of CHECK, Section 2, phi(g) = int_0^1 g(1-t) f_5(t) dt, p_k = phi(s^(k+1))/(k(k+1)). Since int g(1-t)(Jf_5)(t) dt = phi(Jg), the orthogonality of Om to J f_5 says phi(Jg) = K(g'(d) + kappa g'(0)) for g in sP_4 (K a constant), that is p_3/p_2 = p_4/p_3 = p_5/p_4 = d, and kappa = p_1 d/p_2 - 1.
Then, with y = 1 - c_11: rho = -(1+kappa)/d, h_8 = d(d-y)/((d-y) - kappa y), and sigma solves one linear equation.

The nonlinear problem (3 equations) reduces to **2 equations for (r_3, h_6)**: t_19 = 0 and sum b_i (c_i - c_15) t_i^2 = 0 do not contain th, because c_15 = c_16. Then sum b_i t_i^2 = 0 is linear in th/(1-th).

Time (one core): middle equations 5 microseconds, (r_3, h_6)-equations 9 microseconds in 80-bit arithmetic (22 and 58 in quadruple precision), all trees through order 13: 0.65 ms in double precision. The middle equations are solved in quadruple precision, the rest in 80-bit arithmetic.
Control: for `search/solutions/s19_p12_realization_small.txt` C13 = 1.42205e-7 with `family.hpp` and with `errnorm.py` (no common code).

## 3. Solutions of the middle equations (`middle_search.cpp`) [N]

Random starts, damped Newton method, seeds 2, 3, 4 (2, 7 and 7 minutes; 164,215 starts for seed 3 in and around [-0.05, 1.15]^5, 161,094 for seed 4 in and around [-0.6, 2.5]^5; seed 2 was stopped early). Solutions that differ by exchanging stages 8, 9 or 9, 10 are listed once. "Left": max abs a_ij of stages 1 to 11 for c_11 = 0.37, c_2 = a/3.

| a | x6 | x8, x9, x10 (some order) | d | left | remark |
|---|---|---|---|---|---|
| **1.035807** | 0.180834 | **a/2**, 0.063813, 0.859428 | 0.655030 | **4.11** | new |
| **0.647195** | 0.071407 | **a/2**, 0.149552, 0.896879 | 0.540210 | **42.97** | new; all in [0, 1] |
| 0.500174 | 0.076167 | a/2, 0.096332, 0.943408 | 0.087709 | 1274 | new |
| 0.526859 | 0.124354 | 0.291005, 0.843936, 0.918231 | 0.694404 | 73.9 | known; all in [0, 1] |
| 0.581283 | 0.089571 | 0.274165, 1.069255, 0.907210 | 0.449155 | 137.5 | known, `small` |
| 0.172327 | 0.501699 | 0.175908, 0.904271, 0.905126 | 0.636470 | 170 | new; two nodes at distance 9e-4; not scanned |
| 0.430111 | 0.073662 | 0.218942, 0.828974, 0.947915 | 0.081526 | 622 | known; not scanned |
| 0.476843 | 0.116129 | 0.314198, 1.536440, 2.244451 | 0.333184 | 24197 | known, `first` |
| 0.169875 | 0.376598 | -1.475506, 0.185443, 0.937329 | 0.098938 | 2.2e4 | new; not scanned |
| 0.169816 | 0.466865 | -0.877175, 0.179330, 3.932147 | 0.312556 | 5.0e6 | new; not scanned |
| 0.460392 | 0.078616 | 0.955161, 0.240201, 4.348659 | 0.229695 | 8.2e7 | new; not scanned |

Four further solutions (a = 0.842928, 0.787803, 0.420354, 0.476583) have kappa = 0, and the left half cannot be built (singular system); not studied. The last three lines of the table and some others were found once or a few times only, so the list may be incomplete. In the two new solutions used below, x8 = a/2 to 33 digits; I have no proof of this identity.

## 4. Search in the free parameters [N]

`scan.cpp`: random (c_11, r_2), 60 random starts (r_3, h_6) for each; c_2 = a/3. c_11 in [-0.1, 1.1], then [0, 1]; r_2 in [-0.5, 1.5] (3/4 of the samples) or [-2, 3]. Kept: max abs a < 3000, tree residuals < 1e-5. Most zeros (about 90%) are rejected: nearly all starts converge to points where nodes coincide or the tableau is very large.
Samples/methods (both scans): a = 0.647: 6450/1205; a = 1.036: 6198/1129; a = 0.527: 5171/9; a = 0.581: 643/39 (first scan only).
`opt.cpp`: Nelder-Mead method in (c_11, r_2, c_2/a) with continuation of (r_3, h_6), from the best 25 (first round: 10) scanned methods in different places, for log10 C13 with penalties for the bounds on max abs a, sum abs b and the nodes.
Methods come in groups with equal C13 (exchange of h_6, h_7 or of c_11, c_12). Many starts reach the same minimum, and the second round improved the first by a few percent at most for equal bounds, so the search was stopped.

**Trade-off, a = 0.647195, nodes in [0, 1]** (C13; max abs a was never below 42.97, the value of an entry of the stage with node 0.896879 in all methods seen):

| sum abs b | max abs a <= 43 | 50 | 70 | 100 | 300 |
|---|---|---|---|---|---|
| <= 5 | 6.40e-8 | 6.26e-8 | 6.04e-8 | 5.88e-8 | 5.81e-8 |
| <= 20 (attained: 5.4 to 6.6) | 6.37e-8 | 5.63e-8 | 5.58e-8 | 5.54e-8 | 5.48e-8 |

Smaller weights (penalty, bound not attained): sum abs b = 4.56: 6.65e-8 (max abs a 43); 3.59: 1.22e-7 (43); 3.37: 1.37e-7 (43); 3.04: 8.5e-8 (300); 2.08: 1.13e-7 (300); 2.00: 6.4e-7 (98).

**Trade-off, a = 1.035807, nodes in [0, 1.0358]:**

| sum abs b | max abs a <= 4.2 | 5 | 7 | 10 | 30 |
|---|---|---|---|---|---|
| <= 2 | 1.38e-6 | 1.37e-6 | 1.37e-6 | 1.34e-6 | 1.34e-6 |
| <= 3 | 1.38e-6 | 1.37e-6 | 1.19e-6 | 1.19e-6 | 1.19e-6 |
| <= 5 | 1.38e-6 | 1.37e-6 | 1.14e-6 | 1.13e-6 | 1.05e-6 |

a = 0.526859: best C13 = 1.0e-6 with max abs a = 136, sum abs b = 10.4. a = 0.581283 (first round only): 8.0e-8 with 137.5 and 5; 9.7e-8 with 150 and 2.8.
These are the best values found, not proved minima. c_2/a near 0.38 to 0.39 is best nearly everywhere, and C13 depends on it only weakly.

## 5. Convergence tests (`conv.cpp`, `logs/convergence.log`) [N]

Constant steps, quadruple precision, equal numbers of function evaluations (up to rounding of the number of steps). K: two-body problem, eccentricity 1/2, one period (exact solution known). L: u' = u(2-v), v' = v(u-1), (1,3), t <= 5. P: x'' = -sin x + cos(t)/2, (1,0), t <= 10. For L and P the references of two different methods agree to 2e-34.
Errors (Euclidean norm at the end):

| problem, evaluations | balanced | minerr | smallcoef | small (previous) | Ono | Feagin |
|---|---|---|---|---|---|---|
| K, 950 | 1.1e-10 | 7.8e-11 | 1.8e-9 | 2.6e-10 | 2.6e-7 | 7.6e-8 |
| K, 3800 | 6.1e-18 | 5.6e-18 | 4.0e-17 | 1.5e-17 | 1.2e-15 | 2.0e-15 |
| K, 15200 | 3.6e-25 | 3.6e-25 | 7.5e-25 | 8.1e-25 | 3.1e-23 | 5.8e-23 |
| L, 950 | 5.8e-18 | 1.2e-17 | 8.1e-16 | 3.2e-17 | 8.7e-16 | 8.9e-15 |
| L, 3800 | 3.5e-25 | 7.7e-25 | 5.0e-23 | 2.0e-24 | 3.0e-23 | 1.1e-22 |
| L, 15200 | 2.0e-32 | 4.6e-32 | 3.0e-30 | 1.2e-31 | 2.4e-30 | 1.4e-30 |
| P, 950 | 1.7e-15 | 1.5e-15 | 3.6e-14 | 1.5e-15 | 1.7e-13 | 1.5e-13 |
| P, 3800 | 6.7e-23 | 5.1e-23 | 1.5e-21 | 4.4e-23 | 1.1e-22 | 1.2e-20 |
| P, 15200 | 3.5e-30 | 2.5e-30 | 8.0e-29 | 1.7e-30 | 1.3e-28 | 2.9e-28 |

- Observed orders between the last two columns of the log: balanced 12.00, 12.00, 12.06; minerr 11.96, 11.99, 12.11; smallcoef 12.82, 12.00, 12.06 (K, L, P). Feagin's method shows 12.5, 13.1, 12.7: its leading error term is not yet dominant or nearly cancels.
- `balanced` and `minerr` have smaller errors than both published methods in every case tested, by a factor of 29 to 1500 against Feagin's method in the table, and by 1.6 to 3400 against Ono's.
- Unfavorable: the previous method `small` is as good as or better than the new ones on P (factor up to 2 in the table, 6 at 380 evaluations). `smallcoef` is worse than both published methods on L at 15200 evaluations (factor 2.2 against Feagin), worse than Ono's on L from 1900 evaluations on and on P at 3800.
- Double precision, problem K: all methods reach errors between 4e-15 and 1e-13; `minerr` is the least accurate (3e-14 to 1e-13 at 1900 to 15200 evaluations), and Feagin's method reaches 1e-14. The larger coefficients of the 19-stage methods did no visible harm for `balanced` (1e-14 to 3e-14). One problem only, so no general conclusion.
- Not tested: step size control (no embedded method), long integrations, stiff or large problems. Three problems are a small sample.

## 6. c_8 = c_3 = a/2

In the new methods c_8 = c_3 (not certified different). CHECK certifies c_8 != a/2, but I see no place where its proof needs this [P, to be checked]: the rows of order >= 5 vanish at stage 3, stage 8 is built with tau = t_8 e_5, which needs only c_8 != c_5, and Section 2 uses that a/2, a, x6 are different.
`refine.py` omits this one test; the other conditions are the same as in `certify.py`. Independently of this argument, the 7813 residuals are below 2.2e-102 [N].

## 7. Files and commands

`family.hpp`, `t_small.cpp` (test), `middle_search.cpp`, `scan.cpp`, `opt.cpp`, `conv.cpp`: compile with `g++ -std=gnu++17 -O3 -march=native X.cpp` (gcc on x86, because of `__float128`; `conv.cpp` with `-lquadmath`). `middle_solutions.txt`: output of seed 2, each number as a sum of two doubles; line numbers (from 0) in the logs refer to it (0: a = 0.647, 1: 1.036, 7: 0.581, 10: 0.527).
`refine.py OUT c11 r2 c2/a a x6 x8 x9 x10 r3 h6` (7 s; uses `ball.py`, `halves.py` of the check). `errnorm.py FILE`, `stab.py FILE...`, `published.py FOLDER OUTFOLDER`.
`logs/`: all outputs quoted. `tmp/`: scratch, not to be committed.
