# Explicit Runge-Kutta method with 769 stages and classical order 100

The method has rational coefficients. It was constructed by ChatGPT (`cgpt/order100/README.md`) with the
construction of `realization/nonlinear/build/NOTES.md` (Lemmas A, B and Theorem E, with n = e = 49). It was checked
twice: `realization/checks/cgpt_order100_a/` and `realization/checks/cgpt_order100_b/`, FINDINGS 267.

The ordinary tableau cannot usefully be written in decimals. Its entries reach 3.3e1057 and its weights 9.0e355, and
the order conditions hold only through cancellations among them. Rounding every entry to 185 correct digits
(ChatGPT's file `s769_p100_rational_1.txt`, not stored in the repository) leaves a method of order 2. Two forms are
stored instead.

## 1. The exact recipe: `s769_p100_choices.json`

The method is defined exactly by the recipe of `cgpt/order100/README.md` together with its pivot decisions, which
were made modulo 1000003. `s769_p100_choices.json` (138 KB) records these decisions in the format of check B's
implementation of the recipe, `realization/checks/cgpt_order100_b/code/build100.py`. With this file the program
replays the construction in any ring in which every division succeeds: modulo a prime (36 s) or in ball arithmetic.
Check B's `NOTES.md`, Section 4, gives the commands. The order-50 data the recipe starts from are in `cgpt/order50/`
(`dense5.json`, `initial.json`).

The replay modulo 1000003 gives ChatGPT's finite-field tableau byte for byte (SHA-256 fa89378e...c40640). Both
checks rebuilt it independently, each with its own code.

## 2. The factored form, 4000 digits: `s769_p100_factored_4000digits.zip`

The archive holds `forward.moves` (the 380-stage predictor block) and `adjoint.moves` (the 360-stage block that is
reflected into the correction). Each holds one JSON line per stage, `[x, f0, g, m]`:

- x is the node;
- f0 is the z-numerator;
- g and m are lists `[j, w]` of the integration and multiplication predecessors.

The last line, `[ids, inv]`, gives the rows and the inverse of the dense-output coefficient matrix. Every number is
the midpoint of a 32768-bit ball enclosure of the exact value, rounded to 4000 significant digits. The layout is that
of ChatGPT's `cgpt/order100/s769_p100_factors.zip`, which holds only about 800 to 1000 correct digits (see below).

To use it, apply the method in factored form, or assemble the ordinary tableau from it in high precision. An
ordinary tableau needs absolute errors far below 1e-1500 (check A), so assembling it in low precision loses the
cancellations. The factored application is in `realization/checks/cgpt_order100_b/code/taylor100.py`
(`load_fac`, class `FactoredMethod`). It computes the products A K and b K for a stage-by-column matrix K with triangular solves and Theorem E's
assembly. It needs python-flint and a working precision of at least about 16384 bits.

Accuracy. In check B, one step of the factored method was compared with the Taylor series of the exact solution
[N]. The test problems were three nonlinear 3-dimensional systems, computed in 16384-bit arithmetic:

- the scaled errors are at most 5.3e-1204 for h^1 through h^100;
- the error at h^101 is 1.1e2223, so the order is exactly 100;
- with the same numbers cut to 2000 digits the test fails from h^64, and cut to 1000 digits from h^42;
- ChatGPT's archive fails from h^7.

Check A tested the same file with its own code, against its own 40000-bit rebuild of the exact method:

- every stored number agrees with the enclosures to relative 4.75e-4000 [I];
- the ordinary tableau built from the file in 40000-bit ball arithmetic is within 4.2e-2903 of the exact entries [I],
  and its Taylor test on three nonlinear systems passes through h^100 (scaled errors at most 4.7e-1217) and fails at
  h^101 [N];
- cut to 1000 digits, the file gives a tableau whose Taylor test fails from h^42 [N].

So the ordinary tableau assembled from this file in high precision can also be used (check A used 40000 bits;
`realization/checks/cgpt_order100_a/code/archmid.py`).
