# Brief: part bpN (RKGen round 1): blueprint of the nonlinear part (M2): tree calculus, steps 1, 2, 4, 5

Rules: `lean/notes/gen/COMMON.md` (read its **Gaps** rule twice: your main job is to find out whether every line of
PROOF.md steps 1, 2, 4 and 5 translates into the tree calculus). Helper prefix `gN_`. Files you own:
`lean/RKGen/Series.lean`, `lean/RKGen/NonlinRows.lean`, `lean/RKGen/Dense.lean`, `lean/RKGen/Endpoint.lean` (split as you
see fit), blueprint `lean/notes/gen/nonlinear_blueprint.md`. Agent bpL designs the row interface and the pipeline at the
same time (`RKGen/Rows.lean`, `RKGen/Pipeline.lean`); you instantiate the interface in the nonlinear sense; until its
skeleton is announced, use `sorry`'d stand-ins with your prefix and list them.

## Scope

1. **Tree calculus** (GENERAL_PLAN.md 2(a)): "series" = coefficient functions on `RK.RTree` (planar), "mod h^m" = on
   trees of order < m, with polynomial-in-τ coefficients where PROOF.md has functions of t: h f(U), the exact solution and
   its derivative, the stage values U_s, stage errors e_s and their valuations v_s, J, C, words, the dense output Y,
   h f'(Y) Z, F = h f(Y) − Y'. Show that `RK.MHasOrder M b p` is exactly "y1 = y(1) mod h^{p+1}" in this model.
2. **Step 1** (rows in the nonlinear sense, (R1)–(R3), statement (1)) and **step 2** (adding a stage, nonlinear sense), as
   instances of bpL's interface.
3. **Step 4** (dense order; the predictor stages U_s = Y(x_s); the divided-difference null row; the construction of the
   dense output of order K'+1) as a construction plus induction on n giving D(n) stages (relate to `Ngen`'s dense counts).
4. **Step 5** (endpoint): the second system (bpL's pipeline in the linear sense), reflection, (2), the row ρ with ρ_s ≠ 0
   (genericity of the x_i, the nondegenerate pairing), the corrected stages, and the order argument ("insert w
   repeatedly"). Translate every line; for each, say which tree identity it becomes.
5. **Assembly**: `general_exact` from steps 4, 5 and the count.

For each step: Lean signatures, source line numbers, numbered proof steps, Mathlib lemmas (grep), estimated lines; then
risks. **If any line does not translate, report at once to the supervisor** (number it as a candidate gap, the
supervisor assigns G-numbers), and continue with the rest. Phase 1 ends with the blueprint and compiling skeletons of
`Series.lean` (definitions complete, no `sorry` in definitions) and statement skeletons of the rest; report (under 300
words) and wait.

Workstation copy `~/rk_gen_N`, cores in your prompt.
