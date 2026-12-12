# Check B of the span-closure order verifier `realization/checks/tools/spancheck/`: independent testing

Date: 2026-12-12. Checker B (independent testing); checker A works separately. The tool's folder was not edited, and
no code of the tool is imported or copied here: the reference computations use this folder's own brute force
(`code/bf.py`, `code/bf_file.py`), and the tool is run as a black box (subprocess, command line as in its README).
Labels: [X] exact computation, [M] modulo a prime, [N] numerical, [Q] quoted (location given), [P] proved.

## Verdict

- **Correctness [X]: no disagreement found.** On 67 tableau files written here (none among the tool's own test inputs)
  and 128 runs (67 main runs, 65 of them with a failure at or below P, plus 61 "pass controls" of the same
  tableaux at P = first failing order - 1), the
  tool's verdict, first failing order, exit status (0/1) and reported tree agree with the all-trees brute force in
  every case; each reported tree was re-evaluated by the brute force and fails, with the reported order and gamma;
  for rational tableaux the printed residual equals the brute-force residual exactly. The same 128 runs modulo the
  automatically chosen prime ([M]) also agree, root by root, with the brute force of the factor of m that the root
  belongs to. The candidate counts are within the bound 1 + (s+P) + (s+P)(s+P-1)/2, and the retained counts within
  s + P, in all runs.
- **Large project certificates [X], by this folder's own brute force over the exact rings** (section 3): certify18
  (11,18) over Q(g) holds through order 11 and first fails at 12; Zhang's DIRK (10,11) in its tower holds through 10,
  fails at 11; Moenius's (9,13) in its tower holds through 9, fails at 10; in each case the tool's reported failing
  tree fails. All as the tool reports.
- **Workstation jobs 3-6 of the tool** (finished; section 4) [X]: s92_p20 holds through 20 and first fails at 21 in
  both implementations (same tree, 2585 candidates); the tool's brute force confirms Moenius (fails first at 10) and
  certify18 (fails first at 12); ChatGPT s56 holds through 21, fails at 22; s62 holds through 22, fails at 23.
- **Timing**: five of the README's times reproduced (laptop within 20%, workstation within 10% except the 0.5 s
  mod-P run, 1.05 s there; section 5).
- **Robustness**: 87 adversarial inputs (section 2): 81 behave as documented; the 6 exceptions are corrections 2,
  3, 5 and 6 below; corrections 4 and 7 also come from these tests and 1 from the comparisons. None of them gives a
  wrong verdict with exit status 0 or 1 in exact mode; 2 and 3 give the wrong exit status, and 4 is a trap in [M]
  mode with reducible m.

## Numbered corrections

1. **The approximate residual value "(about ...)" is evaluated at the midpoint of the root interval, not at the
   root** (`spancheck.py` lines 427-430: `mid = (T.root[0] + T.root[1]) / 2`), while the same line says "in
   particular at the root in [lo, hi]". With a wide interval the value is wrong in the third digit [X]:
   `inputs/sdirk2_sqrt2.txt` (root interval [1.41, 1.42]) prints "about 4.083e-02"; the residual at sqrt 2 is
   -2/3 + sqrt2/2 = 4.044e-02, and 4.083e-02 is its value at 1.415. Same in `colloc4_cbrt2_order4` (-1.671e-04 vs
   -1.6731e-04) and `colloc4_cbrt2_order5` (5.569e-05 vs 5.5769e-05). For the project's inputs (interval widths
   about 1e-27 or less) the printed values are correct to the digits shown. Fix: refine the root (bisection with the
   Sturm count already in `rings.py`) before evaluating, or print "at the midpoint of the root interval".
2. **Some errors end with a Python traceback and exit status 1 ("a condition fails") instead of 2**: a missing input
   file (`FileNotFoundError`), `--perturb` with an index outside the tableau (`--perturb 9 9 1` on RK4,
   `IndexError`), and `--perturb` with fewer than three arguments (`IndexError`). A script that trusts the
   documented exit status reads these as a failed order check. Fix: catch these in `main` (exit 2), check the
   indices against s.
3. **Integers with more than 4300 decimal digits** (Python's default limit for int-str conversion, Python >= 3.11):
   (a) after a completed check, printing a residual whose numerator or denominator has more than 4300 digits raises
   (`rings.py` line 294, `tostr` calls `str(v)` before the code that abbreviates long numbers), so the run ends with
   "error: Exceeds the limit (4300 digits) ..." and exit status 2 although the verdict is known; tested over Q
   (`adv/huge_exponent.txt`, entry 1e5000: with `python3 -X int_max_str_digits=0` the tool reports the correct
   "first failure at order 2", exit 1) and over Q[x]/(m) (`adv/nf_huge_residual.txt`). (b) An input integer with
   more than 4300 digits is rejected (exit 2, clear message; `adv/bigint_4400_digits_unused_stage.txt`). The
   ChatGPT inputs in `inputs/` have at most 2747 digits per integer, so no reported result is affected; exports of
   higher orders may exceed the limit. Fix for both: `sys.set_int_max_str_digits(0)` at the start (and in the
   converters), or abbreviate via `bit_length` without `str`.
4. **[M] mode with a reducible m and a root line can report results that concern only other factors of m.** The
   root line is not used with PRIME (every root of m mod p is checked; README: "default: every root"), and nothing
   is printed about it. If the factor that contains the selected real root has no root mod p, every printed line,
   and the exit status, belong to other factors [X]/[M]: `inputs/reducible_radau_lobatto_root_sqrt5.txt`
   (m = (x^2-6)(x^2-5); at sqrt 5 the tableau is Lobatto IIIA with 4 stages, order 6) gives exit 0 in exact mode at
   P = 6 ("all hold ... at the root in [2.2, 2.3]"), but with `auto` (p = 10^9+7, where 5 is not a square) it
   prints only the two roots of x^2 - 6 and "first failure at order 6", exit 1. The same with a pass: a pass mod p
   at roots of other factors says nothing about the selected root. The README's sentence on reducible m ("for a
   reducible m or a tower only at some point") covers failures, not this. Fix: with a root line and PRIME, warn
   that the root line is not used (or refuse unless `--root-mod` is given), and say which factor each root belongs
   to when m was split.
5. **`--root-mod r` without PRIME is silently ignored** (exit 0 on `adv/root_mod_without_prime.txt`). Fail fast:
   make it an error.
6. **A `field` line whose last coefficient is 0 is accepted** (`field -2 0 1 0` is read as x^2 - 2), although the
   README says "md != 0". Harmless (the polynomial is the same); reject it or change the README.
7. **Number syntax wider than documented** (minor): Python's `Fraction` accepts underscores and non-ASCII decimal
   digits, so `1_0/1_0` is read as 1 and the Arabic-Indic digit U+0661 as 1. Harmless; mention it or restrict the
   accepted characters.

Not corrections (as documented or as expected): duplicates are rejected also when the values are equal but written
differently (`1/2` and `0.5`) and for a repeated explicit zero; Miller-Rabin rejects 561, 41041, 2047, 3215031751,
the strong pseudoprime to all prime bases up to 41, 3317044064679887385961981, and the composite
(2^61-1)(2^89-1) above the deterministic bound, and accepts the primes 2^89-1 and 2^127-1; a prime <= P, a
non-P-integral entry, a field without a root mod p, a wrong `--root-mod`, malformed numbers, indices, keys, root
intervals (no root, two roots, a root at an endpoint, lo >= hi) and expressions (unknown or later variable,
division by a variable, negative or fractional powers, implicit products, unbalanced parentheses, constant or
non-monic relations, a redefined variable) all give exit 2 with a clear message. A tower whose first nonzero
residual is a zero divisor (`adv/tower_zerodiv_residual.txt`: Q[u,v]/(u^2-2, v^2-2); order 4 at v = u, first
failure at 3 at v = -u by the brute force) stops with exit 2 ("a nonzero element of the tower algebra is a zero
divisor"), as documented; it does not report a failure "at every point". The tool does not claim that a tableau is
explicit: any square A is accepted, the printed class (explicit / lower triangular / implicit) is only
descriptive, and entries above the diagonal are handled correctly (permuted RK4, Lobatto IIIB/IIIC, Radau IIA,
collocation methods all agree with the brute force).

## 1. Brute-force comparison (task item 1)

Code: `code/bf.py` (rings Q and base[x]/(f) with nesting for towers; rooted trees as sorted tuples of subtrees,
counts checked against OEIS A000081 through order 12; u(t), gamma(t), residuals b.u(t) - 1/gamma(t)), `code/cases.py`
(the tableaux), `code/run_compare.py` (writes `inputs/*.txt`, runs the tool, compares). Logs:
`logs/compare_exact.log` (exact mode), `logs/compare_prime_auto.log` (same runs with PRIME = auto).

How the comparisons are made: for one ring component (Q, a number field given by an irreducible m, the factor of a
reducible m that contains the selected root, or a tower that is a field), the brute force evaluates every rooted
tree through order P in that field and finds the first order with a nonzero residual. For a reducible m without a
root line, each factor is a component and the tool's output lines are matched to factors by the printed g; in [M]
mode by checking f(r) = 0 mod p for the printed root r. The tableaux:

| group | cases (files in `inputs/`) |
|---|---|
| rational, classical | Kutta order-3 family (2 parameter choices), 4-stage order-4 family with c4 = 1 (2), Dormand-Prince 5 and its embedded 4th-order weights, Fehlberg 4(5) both weights, Bogacki-Shampine both weights, Lobatto IIIB and IIIC (3 stages, implicit), RK4 with stages permuted (entries above the diagonal), Euler extrapolation (Aitken-Neville, n_j = 1..k) with k = 4, 6, 8 (7, 16, 29 stages; many repeated nodes) |
| rational, random | 2 random 5-stage ERK with b exact for degree 2 (first failure 3), 2 random 4-stage DIRK with sum b = 1 (first failure 2), 1 random 3-stage implicit (first failure 1) |
| planted failures | b += w with w orthogonal to all u(t), &#124;t&#124; <= q-1 (q = 3, 5, 6 on extrapolation k = 6; q = 8 on k = 8); DP5 with a32 += 1/1000, a31 -= 1/1000 (first failure 3); DP5 row 4 perturbed with A1 and Ac unchanged (first failure 4); the tool's own `--perturb 3 2 1/1000` on DP5 |
| degenerate | RK4 with a zero row and a duplicated stage (weights split; order 4); RK4 + two unused stages (b = 0, one depends on the other); b = 0; explicit Euler at P = 1 and P = 9; 1-stage implicit midpoint; b = 1/2; repeated nodes c = (0, 1/2, 1/2, 1/2) |
| Q(sqrt 2) | 2-stage SDIRK (gamma = 1 - sqrt2/2) with root sqrt 2, with root -sqrt 2, without root line; Kutta-3 and order-4 family with sqrt2 parameters; the same with every entry written as e + 3 m(x) (coefficient lists longer than deg m); non-monic field line 2x^2 - 4; planted b; random DIRK |
| Q(cbrt 2), real root | Kutta-3, order-4 family, two planted variants, random DIRK, collocation with 4 nodes (order 4; and order 5 with the last node from the orthogonality condition) |
| other fields | Radau IIA 3 stages over Q(sqrt 6) (order 5), Lobatto IIIA 4 stages over Q(sqrt 5) (order 6) |
| reducible Q[x]/(m) | m = (x^2-2)(x-3) (Kutta-3 at sqrt 2, order 2 at x = 3; built by CRT) with roots sqrt 2, -sqrt 2, 3 and no root line; m = (x^2-2)(x^3-2) (order 4 at sqrt 2, order 3 at cbrt 2) with each root and none; m = (x^2-6)(x^2-5) (Radau IIA padded with an unused stage at sqrt 6, Lobatto IIIA at sqrt 5) with each root and none |
| tower | Q[u,v]/(u^2-2, v^3-2) (a field of degree 6): order-4 family with c2 = u/4, c3 = v^2/3; planted b |

Results [X]: all 128 exact runs agree with the brute force on verdict, first failing order, failing tree (it
fails, with the stated order and gamma), exit status, and (rational) exact residual; the only reported problems are
the three approximate values of correction 1. [M]: all 128 runs with `auto` agree component by component (in the
reducible cases with a root line, the [M] lines are compared with all factors, see correction 4).

## 2. Adversarial inputs (task item 2)

Code: `code/run_adv.py` (87 inputs, written to `adv/`), `code/tower_zerodiv.py`. Logs: `logs/adversarial.log`,
`logs/tower_zerodiv.log`. Results: see "Numbered corrections" (2, 3, 5, 6, 7 come from this list) and the paragraph
after them. The expected exit status was set before running; "None" in the log means "no expectation, just record".

## 3. Own brute force of three project certificates over the exact rings

`code/bf_file.py` reads the files with its own parser (number-field layout; tower layout with its own expression
parser) and works in Q[x]/(m) with m made monic (as a ring: a residual is 0 iff the condition holds at every root)
or in the nested ring Q[y1]/(m1)[y2]/(m2)...; it also evaluates the tree that the tool reports. Workstation, core
19/20, single-threaded, 8 GB cap. Logs: `logs/bf_*.log`.

| tableau | ring | own brute force [X] | tool [X] (its logs) | agree |
|---|---|---|---|---|
| certify18 (11,18), `analysis/certify18/s18_p11_exact_lob18_k156A.txt` (removed 2026-12-12; see realization/cleanup/METHODS.md) | Q[x]/(m), deg 8 | all 3047 trees of order <= 11 hold; 3546 of the 4766 trees of order 12 fail; the residual of the first failing tree found is a unit of Q[x]/(m); the tool's tree [[*],[[*]],[[*],[[*]]]] fails; 447 s, 0.35 GB | order 11 holds, first failure 12 at that tree, unit residual (`logs/tool_ws/certify18.log`) | yes |
| Zhang's DIRK (10,11), tool's `inputs/zhang_dirk_s11_p10_tower.txt` | tower, degrees 3, 3, 2 | all 1205 trees of order <= 10 hold; all 1842 of order 11 fail; the tool's tree [[*],[*],[[*]],[[*]]] fails; 229 s, 0.09 GB | order 10 holds, first failure 11 at that tree (`logs/tool_ws/zhang_dirk_tower.log`) | yes |
| Moenius's (9,13), tool's `inputs/moenius_s13_p9_tower.txt` | tower, degrees 8, 2 | all 486 trees of order <= 9 hold; all 719 of order 10 fail; the tool's tree [[*],[*],[*],[[*]]] fails; 304 s, 0.07 GB | order 9 holds, first failure 10 at that tree (`logs/tool_ws/moenius_tower.log`) | yes |

The tool's own brute force (`tests/run_alg_brute.py`, run as `run_tower_brute.py` on the workstation) found the same
counts (certify18: 3546 failing trees of order 12; Moenius: 719; Zhang: all 1842; `logs/tool_ws/*_brute.log`).
These certify the tableau files as transcribed by the tool's converters; whether the converted files represent the
source methods was not checked here (the converters compare numerically with the decimal tableaux, [N], per the
tool's README). In the towers the brute force checks "residual 0 in the ring", which is the same as "holds at every
point of the tower"; units were tested only in the univariate case (certify18).

## 4. The tool's workstation jobs 3-6 (task item 3)

Copied logs (home paths replaced by `~`): `logs/tool_ws/`.

All six of the tool's jobs have finished (no process of `rk_spancheck/run/pids.txt` is running, checked
2026-12-12 05:20 workstation time). Results as printed in the copied logs [X] (exact, over Q or Q[x]/(g) with
g = m, no split):

| job | tableau, P | result | time | log |
|---|---|---|---|---|
| 3 | parallel s92_p20 (92 stages), P = 20 | all trees through 20 hold over Q (2584 candidates, 110 retained) | 56.4 s | `pipe_exact.log` |
| 3 | s92_p20, P = 21, new implementation | first failure at 21, tree [[*],[*],[*],[*],[[*]],[[*]],[[*]],[[*]]], gamma 435456, residual of 85/94 digits, 2585 candidates | 55.9 s | `pipe_exact.log` |
| 3 | s92_p20, P = 21, first implementation (`zhang_review_b/code/spancheck.py`) | first failure at 21, same tree, 2585 candidates | 54.0 s | `pipe_exact.log` |
| 4 | Moenius (9,13), the tool's brute force through order 10 | all 486 trees of order < 10 hold, all 719 of order 10 fail; AGREE with spancheck (fails at 10, tree [[*],[*],[*],[[*]]]) | 307 s | `moenius_tower_brute.log` |
| 5 | certify18 (11,18) over Q(g), the tool's brute force through order 12 | all 3047 trees of order < 12 hold, 3546 of order 12 fail; AGREE with spancheck (fails at 12, tree [[*],[[*]],[[*],[[*]]]]) | 455 s, 0.5 GB | `certify18_brute.log` |
| 6 | ChatGPT s56 (order 21), P = 21 | all trees through 21 hold (1141 candidates, 75 retained) | 598 s, 65 MB | `cgpt_s56_p21_exact_P21.log` |
| 6 | s56, P = 22 | first failure at 22 (unit residual), tree [[*],[*],[*],[[*]],[[*]],[[*]],[[*]],[[*]]], gamma 1368576, about 6.692e-09 at theta* | 598 s | `cgpt_s56_p21_exact_P22.log` |
| 6 | ChatGPT s62 (order 22), P = 22 | all trees through 22 hold (1373 candidates, 82 retained) | 476 s, 65 MB | `cgpt_s62_p22_exact_P22.log` |
| 6 | s62, P = 23 | first failure at 23 (unit residual), tree [[*],[*],[[*]],[[*]],[[*]],[[*]],[[*]],[[*]]], gamma 4292352, about 2.549e-01 at theta* | 474 s | `cgpt_s62_p22_exact_P23.log` |

So, by the tool [X]: s92_p20 has order exactly 20 (both implementations agree); Moenius's (9,13) and certify18 (11,18)
are confirmed by the tool's own brute force (and by this folder's, section 3); ChatGPT's 56-stage tableau has order
exactly 21 and the 62-stage tableau order exactly 22 at the real root theta* (and at every root of m), in their
`inputs/cgpt_*_nf.txt` transcriptions. Independent [N] check of the three printed ChatGPT residuals
(`code/numeric_tree.py`, 80 digits, theta* refined from the root interval; `logs/numeric_tree_cgpt.log`): the
reported trees give 6.69151e-9 (s56, order 22), 0.254922 (s62, order 23) and 9.85110e-8 (s58, order 22), equal to
the printed approximations; so each reported tree does fail at theta*. (The s62 residual is large for an order-23
tree, about 6e4 times 1/gamma; it is what the file gives, confirmed in two ways.)

## 5. Timing (task item 4)

Laptop (`logs/timing_laptop.log`, three runs each) and the workstation (`logs/timing_ws.log`).

| claim (README, "Measured times") | laptop (3 runs) | workstation |
|---|---|---|
| certify18 (11,18), P = 11, exact: 1.2 s | 0.98, 0.98, 1.06 s | 1.13 s |
| Zhang DIRK (10,11) tower, P = 10: 0.75 s | 0.61, 0.62, 0.64 s | 0.75 s |
| Moenius (9,13) tower, P = 9: 14 s | - | 13.9 s |
| s92_p20 pipe, P = 20, exact Q: about 1 min | - | 56.5 s |
| ChatGPT s58 order 21, exact / mod P: 157 s / 0.5 s | mod P: 0.59 s (x3) | exact 158.0 s (39 MB); mod P 1.05 s (all 8 roots of m mod p) |

All five claims are reproduced (times are "time" lines printed by the tool; wall times within 0.3 s of them). The
results of these runs equal those in the tool's logs (pass at the stated P; candidate and retained counts equal).

## How to reproduce

```sh
cd realization/checks/spancheck_tool_b/code
python3 bf.py                      # self-test (tree counts, RK4, Gauss 2, inverses in Q(cbrt2) and a tower)
python3 run_compare.py             # 128 runs, exact; seconds
python3 run_compare.py --prime     # the same with PRIME = auto
python3 run_adv.py                 # 87 adversarial inputs
python3 tower_zerodiv.py
python3 bf_file.py FILE PMAX [TREE]   # brute force of a tableau file (workstation for the large ones)
```
`run_compare.py` and `run_adv.py` refuse to overwrite an input file whose content differs from the generated text.
