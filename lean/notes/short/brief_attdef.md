# Brief: definition review for the attainment work (read-only check)

First read `lean/notes/short/ATTAIN_PLAN.md`. You write one file: `lean/notes/short/CHECK-attain-def.md`. Do not edit any
other file. Do not stage or commit.

## Task

Check that `RK.MHasOrder M b p` (`lean/RKBound/Matrix.lean`, with `RK.RTree`, `RTree.order`, `RTree.gamma`, `RK.mEw`,
`RK.mEwL` there and in `lean/RKBound/Order.lean`, and `RK.StrictLower`) is exactly the standard statement "the explicit
Runge–Kutta method with coefficient matrix M and weights b has order at least p", i.e. Butcher's order conditions
`b·Φ(t) = 1/γ(t)` for all rooted trees with at most p vertices. Compare with Butcher, *Numerical Methods for Ordinary
Differential Equations* (2016), Sections 30x–31x (`literature/Numerical Methods for Ordinary Differential Equations - 2016 -
Butcher.pdf`) and Hairer–Nørsett–Wanner I, Section II.2 (Theorem 2.13 and the definitions of Φ, γ; `literature/hairer
vol1.pdf`). Use `pdftotext -layout` to read them. Check in particular:

1. `RTree` (children as a list): every unlabeled rooted tree is represented, and the definitions of order, γ, Φ give the
   same value on every representative (independence of the order of children). Is quantifying over all list
   representatives equivalent to quantifying over unlabeled trees?
2. `γ` (density) and `Φ` (elementary weights with `c = M𝟙`, i.e. the autonomous form): agree with the books' recursive
   definitions; the role of `c` (the definition never reads a separate `c`; methods whose stated `c` differs from `M𝟙`).
3. Conventions: indexing (`Fin s`), `b ⬝ᵥ v`, strict lower triangularity (`StrictLower`), `1 / (γ : K)` in a field of
   characteristic 0, trees of order ≤ p (none of order 0).
4. The statement `IsLeast {s | ∃ (M : Matrix (Fin s) (Fin s) ℝ) (b : Fin s → ℝ), RK.StrictLower M ∧ RK.MHasOrder M b p} n`
   as "the minimal number of stages of a real explicit method of order p is n": anything that makes it easier or different
   (e.g. order exactly p vs at least p; real vs rational methods; the usual definition of stage counts).
5. `RK.MHasOrder.mCaterpillarOrder` (`Matrix.lean`) and how the lower-bound theorems of `RKShort` (`classical_stages_567`
   in `RKShort/Count.lean`, `classical_eight`, `classical_nine`, `classical_ten`) apply to an `MHasOrder` method.

Optionally, compile a scratch example in your copy (e.g. RK4 has `MHasOrder` 4, or γ of a few trees by `decide`) to test a
reading of the definitions; delete it afterwards.

Write `CHECK-attain-def.md`: a verdict per item, quotes of the definitions you compared (book section and page), and any
discrepancy with a concrete example. Final message under 200 words.

Workstation (only for optional scratch compiles): copy `~/rk_short_attR`, through
`ssh -o BatchMode=yes <user>@<workstation> '~/dh_lean/bin/check.sh ~/rk_short_attR Scratch.lean <cores>'`, cores in your
prompt. Never build Lean on the laptop.
