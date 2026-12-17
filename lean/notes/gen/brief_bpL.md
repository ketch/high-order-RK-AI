# Brief: part bpL (RKGen round 1): blueprint and skeleton of the linear part (M1) and of the shared pipeline

Rules: `lean/notes/gen/COMMON.md`. Helper prefix `gL_`. Files you own: `lean/RKGen/Rows.lean`, `lean/RKGen/Lemma3.lean`,
`lean/RKGen/Pipeline.lean`, `lean/RKGen/Join.lean` (split as you see fit; tell the supervisor), blueprint
`lean/notes/gen/linear_blueprint.md`. Agent bpN works at the same time on the nonlinear side (B-series calculus, steps 1,
2, 4, 5) and will instantiate your row interface; coordinate interface questions through the supervisor.

## Scope (blueprint + compiling skeleton; `sorry` only in proof bodies)

1. **Systems and rows.** Systems built one stage at a time: use RKBound's infinite arrays (`RK.Tab K`, `RK.Vec K`) with a
   stage count, nodes c, and the start vector z (CONSTRUCT's systems (A, C, z), Az = Cz), and a conversion to RKShort's
   `GTab` / matrices at the end. Rows with an order j and a functional ν ∈ P_j^* (LOWER Section 1) in the **linear sense**.
2. **A row interface** ("row notion") general enough for both senses of PROOF.md step 1: δ_1 with every order and the
   functional f(0); sums; restriction to lower order; the adding-a-stage lemma (LOWER Lemma 1 = PROOF step 2, linear
   sense) as a field or a theorem schema; whatever else step 3/3' uses. bpN must be able to instantiate it in the nonlinear
   sense (rows satisfying (R1)–(R3)). Write it so that the pipeline is proved once.
3. **Lemma 3 of LOWER** (the layer functionals and f(0) span P_{e+a}^* for generic ν). Look first for a shorter proof than
   the Laplace/rearrangement argument (e.g. a special ν for which the matrix is triangular, then "nonzero polynomial in ν");
   explain the route; genericity as a nonzero `MvPolynomial` in the coordinates of ν.
4. **The pipeline**, PROOF.md step 3 and 3' (CONSTRUCT Theorem 1; ORDINARY for z ≠ 0): explicit index functions (h', f_n,
   r_i, layer stages, p_i, T), their lemmas, the induction claim, null rows ε (3': dimension count), free stages at
   triangular fronts, z ≠ 0 by the θ-slope, sequential choices of nodes/θ/β avoiding finite sets; the stage count
   Δ(q, K') + τ(q, K'). Test your index functions against the implementations in the two checks.
5. **Joining** (CONSTRUCT Theorem 2) and rescaling to c = A𝟙 (ORDINARY's last paragraph), giving the linear milestone
   statement `RK.MCaterpillarOrder` with an explicit stage count; propose that statement (the supervisor freezes it).

The blueprint gives for each lemma: Lean signature, source line numbers, numbered proof steps naming Mathlib lemmas
(checked by grep), an estimated line count; then risks and gaps. Report (under 300 words) when the skeleton compiles,
and wait.

Workstation copy `~/rk_gen_L`, cores in your prompt.
