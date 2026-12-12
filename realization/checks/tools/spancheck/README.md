# spancheck: exact order verification of Runge-Kutta tableaux by span closure

Checks all rooted-tree (classical) order conditions b.u(t) = 1/gamma(t), |t| <= P, of a tableau (A, b) with exact
entries, and reports the first failing order and a failing tree. It does not enumerate trees: it evaluates at most
1 + (s+P) + (s+P)(s+P-1)/2 tree candidates (s = number of stages), chosen by a span test. Explicit, DIRK and fully
implicit tableaux are all accepted.

The conditions checked are those of the autonomous form: the stage weights start from u(leaf) = 1, so the abscissae
are c = A1 (row sums of A). The program never reads c (a `c` line is an error). For a tableau whose intended c
differs from A1, the result concerns the autonomous conditions only.

Idea and first proof sketch: D. K. Zhang, `external/RKResearch/ai-generated/research/rk-filtered-exact-order-verification/`.
First implementation in this project: `realization/checks/zhang_review_b/code/spancheck.py` (check B). This folder is
the reviewed tool: complete proof, review of the first implementation, number fields and tower algebras, tests
(`NOTES.md`).

## Usage

```sh
python3 spancheck.py FILE P [PRIME] [--perturb i j delta]... [--root-mod r] [--dims] [--no-test]
```

- `FILE`: a tableau file (formats below). `P`: check all rooted trees of order 1..P.
- `PRIME` (optional): work modulo this prime instead of exactly; `auto` picks the first prime >= 10^9+7 at which the
  field polynomial (or every tower relation) has a root and all data are P-integral. The prime must exceed P.
- `--perturb i j delta`: add the rational `delta` to a_ij first (negative controls); 1 <= i, j <= s, else an error.
  `--root-mod r`: only for a number-field file with `PRIME`: use only the root r of m modulo PRIME (default: every
  root); with a rational tableau, a tower, or without `PRIME` it is an error. `--dims`: print the number of
  retained candidates of each grade (the dimension increments of the joint span). `--no-test`: build the span only.
- Exit status: 0 = every condition through order P holds (at every root or point checked); 1 = a condition fails
  (exactly this; for a number field without a root line, or modulo a prime, at the roots of at least one factor or
  at one point: the printed lines say which); 2 = any error (bad input or arguments, a missing file, a zero divisor
  in a tower, a root interval that does not isolate one root, an internal error, out of memory, ...). Every
  exception ends with status 2 and a line `error: ...`; status 1 is never used for an error by the program. (Only if
  the Python interpreter itself cannot start, e.g. under a memory cap below about 24 MB, does Python return its own
  status, 1 or 120, before the program runs: `logs/after_corrections/oom_exit_status.log`.) Errors stop the run
  (fail fast).
- Pure Python 3 (integers and `fractions.Fraction`); no packages needed. The converters in `convert/` that compare
  with decimal tableaux use `mpmath`. Integers of any length are accepted (the Python >= 3.11 limit of 4300 digits
  for int-string conversion is switched off).

Examples (from this folder):

```sh
python3 spancheck.py ../../../parallel/high_order/methods/s92_p20_d20_pipe_exact.txt 20     # [X] all hold over Q
python3 spancheck.py ../../../parallel/high_order/methods/s92_p20_d20_pipe_exact.txt 21     # [X] first failure at 21
python3 spancheck.py ../../../../analysis/certify18/s18_p11_exact_lob18_k156A.txt (removed 2026-12-12; see realization/cleanup/METHODS.md) 11       # [X] over Q(g), degree 8
python3 spancheck.py inputs/zhang_dirk_s11_p10_tower.txt 10                                 # [X] in Zhang's tower
python3 spancheck.py inputs/cgpt_s58_p21_nf.txt (removed 2026-12-12; see realization/cleanup/METHODS.md) 21 auto                                     # [M] modulo a prime
```

Typical output line:
`[X] first failure at order 5 over Q: tree [[*],[*]] (order 5, gamma 20), b.u(t) - 1/gamma(t) = 1/80 (9 candidates evaluated)`.
Trees are written by their root's subtrees: `*` is the leaf, `[[*],[*]]` is a root with two children that each have
one child. For a number field with a root line, a failure line also gives `(about X)`: the residual's value at the
real root theta* itself (the root interval is first narrowed by exact bisection until the value is certain to a
relative error of 1e-6; it is not the value at the midpoint of the given interval).

## Input formats

All numbers are read exactly: `0.1` is 1/10, `1.5e-3` is 3/2000, `-7/21` is -1/3. Accepted number forms (ASCII
only): an integer, `p/q`, or a decimal with optional exponent (`.5`, `1.`, `+10e-1`); underscores (`1_000`),
non-ASCII digits, `inf`, `nan` and hexadecimal are errors, and indices must be written with ASCII digits. Lines
starting with `#` and text after `#` are comments. Entries not given are zero. Duplicate entries, unknown lines and
indices < 1 are errors.

1. **Rational, 'a i j value' / 'b i value'** (1-based; the project's usual layout, `CLAUDE.md`, "Storing new
   methods"). Any square A.
2. **rkjit layout**: one number per line, the strict lower part of A row by row, then b (explicit methods only;
   the number of values must be s(s+1)/2). The layout is recognized by the count alone, and the first output line
   prints the count and s. A file holding only the strict lower part of A of an (s+1)-stage method, without b, has
   the same count s(s+1)/2 and is read, without an error, as an s-stage method whose b is the last row of A (for
   an FSAL method this happens to be the intended method; otherwise usually a low-order failure).
3. **Number field, coefficient lists** (the layout of `analysis/certify18/s18_p11_exact_lob18_k156A.txt` (removed 2026-12-12; see realization/cleanup/METHODS.md)):
   ```
   field m0 m1 ... md          # m(x) = m0 + m1 x + ... + md x^d, rationals, md != 0 (an error if md = 0; need not be monic)
   root lo hi                  # optional: rational interval containing exactly one real root theta of m
   a i j c0 c1 ... ck          # entry c0 + c1 theta + ... + ck theta^k (k may be >= d; reduced mod m)
   b i c0 c1 ...
   ```
   m need not be irreducible or squarefree: the program works in Q[x]/(g), g the squarefree part of m, and splits g
   when it meets a zero divisor (with a root line it keeps the factor that has the root; without one it checks every
   factor; NOTES.md, Section 3).
4. **Algebra / tower, expressions**:
   ```
   var k  k^3 - 4/5*k^2 - 87/125*k + 1314/125        # relation m1(k) = 0, monic in k
   var r  r^2 - (k^2 + 1/3)*r - 5                      # relation m2(k, r) = 0, monic in r, coefficients in k
   a 2 1  1/2 + 3*k*r - k^2/7                          # entries: + - * ^ (or **), parentheses, numbers, variables;
   b 1    (1 - k)/2                                    # '/' only by a number
   ```
   One `var` line is the same as a `field` line (a `root` line is allowed). Two or more give the tower algebra
   Q[y1..yn]/(m1(y1), m2(y1, y2), ..., mn(y1..yn)), each m_i monic in y_i; towers are not split (a zero divisor
   stops the run with an error; then convert to one variable or to the right component).

Converters (`convert/`): `zhang_tower.py` (Zhang's DIRK (10,11) export
`realization/moderate/dirk/data/zhang_dirk10_11.json` -> tower layout, with a numerical comparison against the
120-digit tableau), `moenius_tower.py` (Moenius's order-9 method, `data/moenius13_order9_tower.json` -> tower layout),
`cgpt_json.py` (ChatGPT's sparse JSON exports in `cgpt/order*/` -> number-field layout, with a numerical comparison
against the decimal tableau; it stops without writing a file if the largest relative difference exceeds 1e-30, if a
JSON value is a float rather than a string or an integer, or if a string is not an exact rational). Converted files
are in `inputs/` (the large ones are not meant to be committed; `convert/make_inputs.sh` regenerates them in about a
minute).

## What it certifies

- **[X] over Q** for rational tableaux: "all conditions through order P hold" or "the first failing order is q, and
  this tree of order q fails" (exact residual printed).
- **[X] in Q[x]/(g)** (number fields and products of number fields): a pass holds at every root of the final
  modulus g (printed; g is the squarefree part of m unless a split happened), in particular at the root in the root
  interval. A failure is reported only when the residual is a unit of Q[x]/(g), so it fails at every root of g: the
  first failing order is the same at every root of g. Without a root line, every factor found by splitting is
  checked and reported on its own line; exit status 1 then means a failure at the roots of at least one factor.
- **[X] in a tower algebra**: if no zero divisor is met, a pass holds at every point of the tower (every choice of
  complex roots, level by level), in particular at the real point the source means; a failure has a unit residual,
  so it fails at every point.
- **[M] modulo a prime P** (`PRIME` argument): the entries are reduced by a ring homomorphism to F_P (rationals
  reduced mod P; theta, or the tower variables, sent to a root, or point, mod P). A pass is evidence, not a proof.
  A failure proves that the residual is nonzero in the exact ring (this uses that every entry is P-integral and that
  the leading coefficient of m is not divisible by P; both are checked, NOTES.md Section 3); for a field (m
  irreducible) it then fails at every root; for a reducible m or a tower only at some point. Fast: the 58-stage
  order-21 tableau takes 0.5 s.
- **[M] with a root line**: modulo a prime the root line is not used, and the program prints a warning. Every root
  of m mod P is checked (or the one given by `--root-mod`), and the program cannot tell which of them belongs to the
  real root theta*. For an irreducible m this does not matter. For a reducible m the printed lines and the exit
  status may concern only factors of m other than the one that contains theta* (a factor with no root mod P is not
  checked at all; example in check B, `realization/checks/spancheck_tool_b/CHECK.md`, correction 4). Use the exact
  mode, which follows theta* through every split. With or without a root line, the program prints a note when m
  has fewer distinct roots mod P than the degree of its squarefree part (then, if m is reducible, some factor may
  not be checked at all).

The proof (NOTES.md, Section 1) needs 1, ..., P to be units: characteristic 0, or a prime > P.

## Limitations

- **Not for floating-point tableaux.** The method decides, for each candidate, whether its joint vector lies in the
  span of the vectors kept so far; that is a rank decision, and the soundness of the shortcut rests on it: a
  candidate that is wrongly judged to lie in the span is dropped together with all trees built from it, so a failing
  condition can be missed. With rounded entries every such decision needs a tolerance, and no tolerance is safe
  without a bound on the gap between "in the span" and "outside it". The order conditions themselves are also only
  approximately zero. Given decimal entries, the program checks the rational numbers written (exactly). It warns
  when a decimal number has 15 or more significant digits or more than 16 digits after the decimal point (as
  written by floating-point or high-precision output; e.g. `1.2345678901234567e-05`, `0.1234567890123456`); this is
  a heuristic, and the absence of a warning does not show that the entries are exact. For an approximation of an
  algebraic method the check normally fails at a low order, which is correct for those numbers and says nothing
  about the exact method. For floating-point or
  high-precision tableaux use residuals over all trees (`search/rkjit.py`, or an all-trees evaluation at high
  precision), or a span test in fixed point that reports the gap between accepted and
  rejected residuals ([N]; `realization/checks/zhang_review_b/code/rkcore.py`, `Span` and `check_gap`).
- Exact arithmetic in pure Python: fine for the project's certificates (seconds to a few minutes, see the table),
  slower for very large heights (ChatGPT's exports have coefficients of thousands of digits). Towers are not split.
- Only the rooted-tree (classical) order conditions; not linear-problem (caterpillar) conditions alone, effective
  order, or stage order.

## Measured times (single core)

| tableau | P | mode | time |
|---|---|---|---|
| RK4, Butcher 5, small cases | <= 7 | exact Q | < 0.01 s |
| 55-stage midpoint DIRK | 20 | exact Q / F_193 | 1.3 s / 0.12 s |
| s92_p20 pipe | 20 | exact Q | about 1 min |
| certify18 (11,18), Q(g) degree 8 | 11 | exact | 1.2 s |
| Zhang DIRK (10,11), tower 3,3,2 | 10 | exact | 0.75 s |
| Moenius (9,13), tower 8,2 | 9 | exact | 14 s |
| ChatGPT s58 order 21, Q(theta) degree 8 | 21 | exact / mod P | 157 s / 0.5 s |


## Files

- `spancheck.py`: the algorithm (`check`) and the command line; `rings.py`: Q[x]/(g) with splitting, F_P, roots mod
  P, Sturm counts, tower algebras; `tabio.py`: readers (four layouts, expression parser) and a writer.
- `convert/`: converters (above) and `make_inputs.sh`.
- `tests/`: `make_inputs.py` (40 test tableaux in `tests/inputs/`, plus 4 written by hand: two towers, two
  zero-divisor cases), `brute.py` (independent brute force over Q, Q(theta) and towers), `run_bruteforce.py`,
  `run_alg_brute.py` (earlier name on the workstation: `run_tower_brute.py`), `zhang_replay.py`, `test_formats.py`,
  `test_corrections.py` (the corrections of checks A and B), `ws_job*.sh` (workstation runs),
  `ws_rerun_corrections.sh` (rerun after the corrections).
- `logs/`: all test logs; `logs/after_corrections/`: the reruns after the corrections (NOTES.md, Section 6).
  `NOTES.md`: proof, review, results.

## For CLAUDE.md

Proposed paragraph (for the project's `CLAUDE.md`, section on checking methods):

> **Exact order checks: `realization/checks/tools/spancheck/spancheck.py`** (span closure; proof, review and two
> independent checks in its `NOTES.md`). Use it to check all rooted-tree order conditions through order P of a
> tableau with exact entries: rationals (`a i j value` / `b i value` lines or the rkjit layout), Q[x]/(m) with a
> `root lo hi` line that isolates the real root meant, or a tower of algebraic numbers (`var` lines). Run
> `python3 spancheck.py FILE P`; it reports "all hold" or the first failing order with a failing tree, labeled [X].
> With a third argument PRIME (or `auto`) it works modulo a prime: such results are [M] (evidence, not proof; a
> pass modulo a prime does not certify the order). The conditions checked are those of the autonomous form
> (c = A1, the row sums of A; c is never read). Exit status: 0 = every condition through order P holds, 1 = a
> condition fails (and nothing else), 2 = any error (bad input, a zero divisor in a tower, out of memory, ...).
> Read the printed result line as well as the exit status. Not for floating-point tableaux: the method rests on
> exact rank decisions, so decimal input is checked as the rational numbers written, which says nothing about the
> exact method they approximate (a warning is printed for float-like decimals); for floating-point tableaux use
> residuals over all trees (`search/rkjit.py`, or high-precision evaluation).
