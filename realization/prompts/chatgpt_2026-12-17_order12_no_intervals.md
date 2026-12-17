# Order 12 with 19 stages: a proof of existence without interval arithmetic

Thank you for `cgpt/order12-exact/`. We checked it independently, without running your code:

- **[N]** Our own evaluator of `rk12_19_exact.txt`, at 140 digits, reproduces all 190 entries of
  `search/solutions/s19_p12_realization_smallcoef.txt` to within 5e-111.
- **[M]** We evaluated the same instructions over F_p and found 20 points (d, z, h) where `P`, `quadratic` and
  `tail` all vanish (p = 100019 and 100043).
  - `spancheck.py` reports at every point that all rooted-tree conditions through order 12 hold, and that a
    condition first fails at order 13. A control with one entry changed fails at order 2.
  - Modulo 100019, at the point (d, z) = (23224, 3089), rational reconstruction from 600 values of h gives `tail`
    as a ratio of two degree-8 polynomials in h.
  - At each (d, z) found, the roots of `tail` in F_p are the same for both values of z.

Our checking code is in `realization/checks/order12_cgpt_circuit/` (`evalc.py`, `modp.py`, `degh.py`).

## The goal

We want a proof that a real explicit Runge–Kutta method with 19 stages and classical order 12 exists, with **no
interval or ball arithmetic and no Krawczyk test**. The proof should rest only on exact arithmetic: rationals, and
arithmetic in explicitly given number fields or towers. The final aim is a proof in Lean 4 whose computations
the kernel checks (`decide +kernel`).

For comparison, our Lean proof for order 10 (`lean/RKShort/Attain/Spec10.lean`) works in Stepanov's degree-8
field Q(α, β), with α, β = √((7 ± 2√7)/21) and integer coefficients of moderate size, through span-closure
certificates. So the **degree of the field and the size of the coefficients both matter**. Rational coefficients
would be best. A few nested square roots would be fine.

Exact sign decisions at rational points are acceptable, for example to isolate the real root that is meant
(Sturm sequences, or signs of exact rational values). What we want to remove is ball arithmetic in floating
point, and especially the Krawczyk tests.

### Why the current construction still needs interval arithmetic

1. h is defined only implicitly, as a root of the circuit output `tail`. Without a defining polynomial there is
   no exact arithmetic in Q(d, z, h).
2. The proof of order 12 uses the argument of `realization/checks/one_more_order12_nonlinear/CHECK.md`,
   Sections 1–5: 12 equations, plus 131 quantities that must be nonzero. Your `check.py` gets the nonzero
   conditions by placing the root inside the certified Krawczyk boxes.

## What we ask, in order of preference

**A. A method over a small field.** Find a 19-stage method of order 12 whose coefficients lie in a number field of
small degree with small heights. Explain why the free parameters you choose give a small field.

Facts that may help:
- Free parameters on the branch c_8 = c_3: c_2/a, c_11, r_2 (in your parametrization), and h_6 in ours. Can they be
  chosen so that the last step, the `tail` equation (or the degree-4 step in our construction), has a rational
  root or factors?
- The degree-24 field Q(d, z) appears to be forced on the branch c_8 = c_3. Another agent of ours reports this as
  an exact computation in `realization/one_more/order12_exact/NOTES.md`. That folder is a draft and has not been
  checked.
- Other branches have not been studied:
  - the reflected end of type A-II (`realization/one_more/order12_nonlinear/NOTES.md`, Section 6);
  - the generic branch, whose defining polynomial for v_6 has degree 114. Modulo three primes its factorization
    patterns still allow factors of degree 3, 4, 6, 7 or 9 over Q.
  - the 336-point component of the linear problem on which c_11 is determined.
- If you can prove that every method on a branch needs a field of degree at least N, say so with the proof.
  That is a useful result too.

**B. An explicit tower for the present method.** Give monic defining relations for d, z and h in the tower layout
that `realization/checks/tools/spancheck/spancheck.py` reads. The layout:

    var d  <monic polynomial in d over Q>
    var z  <monic polynomial in z over Q[d]>
    var h  <monic polynomial in h over Q[d, z]>
    a i j <polynomial expression in d, z, h>
    b i  <polynomial expression>

Write expressions with + - * ^ and parentheses, and divide only by numbers. The format is described in the
docstring of `tabio.py` in that folder.

- The relation for h does not need to be irreducible. If all conditions vanish in the algebra Q[d, z, h]/(…),
  they hold at every point, the real one included. spancheck stops with an error if it meets a zero divisor.
- If the relation for h can be taken over Q[d] alone (the F_p evidence suggests that), do so.
- Give the isolating intervals with rational endpoints. Say how to show, with exact sign evaluations only, that
  the real point lies in them.
- Report the size of the file and the largest coefficient height. If the file is too large to be practical,
  say so and estimate its size instead of writing it.

**C. A proof that uses the 12 equations and the 131 nonzero conditions, in exact arithmetic.** If A and B are
out of reach, show the nonzero conditions exactly. For example, show that each quantity is a nonzero element of an
explicit number field (exact norm or resultant ≠ 0), instead of using the Krawczyk boxes. State which
quantities you checked and how.

## Rules for your answer

- Label each statement: [P] proved, [X] exact computation, [M] modulo a prime, [N] numerical, [H] heuristic,
  [Q] quoted from the project (with the path).
- Put new files in a new folder `cgpt/order12-exact-2/`. Do not change existing files outside `cgpt/`.
- Give a command that reproduces each computation. Name the packages and versions used, and give the runtime and
  peak memory.
- If a step fails or an assumption turns out false, say so plainly and stop that line. Do not work around it
  silently.
