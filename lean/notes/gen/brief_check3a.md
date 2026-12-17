# Brief: independent check of the algebraic ORDINARY argument (RKGen round 3, before the proofs)

Rules: `lean/notes/gen/COMMON.md` (you check, you do not prove). You write `lean/notes/gen/CHECK-join-ordinary.md` and
scripts under `lean/notes/gen/check3a/`; nothing else. The realization supervisor requires this check before any proof of
`gL_join_ordinary`.

Read: `lean/notes/gen/join_blueprint.md` (the section on `gL_join_ordinary`: closed form
`X^(e+1) η_s = y_s(t^(e+1)) + Σ_{d≤e} h^(e+1-d) y_s((t-X)t^d) Σ_v B_d[v] c_v^(e+1)/(X - h c_v)`, the polynomial
`P_s(h) = X^(e+1) ∏_v (X - h c_v) η_s`, `P_s(0) = X^N1 y_s(t^(e+1))`, the choice of null rows making `y_s(t^(e+1))` a
nonzero polynomial in μ = 1/h2, the lemma `⟨t^m (1-t)^d⟩ ≠ 0`, the order of the generic choices); the frozen statements in
`lean/RKGen/Join.lean`; the sources: CONSTRUCT Theorem 2 (`realization/quadratic/construct/NOTES.md`, Section 4),
ORDINARY (`realization/quadratic/construct/ORDINARY.md`), `realization/checks/quadratic_construct/CHECK.md` ("Joining"),
and the tests `lean/notes/gen/join/` (read them, do not edit).

## Items

1. Derive the closed form yourself from CONSTRUCT Theorem 2's construction (the change of coordinates that makes the
   joined system diagonal, and the resulting start vector η), by hand, and compare with the blueprint's. State every
   hypothesis it needs (h ≠ 0, no common node, X ≠ 0, ...).
2. The polynomial argument: P_s is a polynomial in h; P_s(0) is as stated; FrontB of the second system implies that the
   coefficient rows can be chosen (by adding null rows) so that `y_s(t^(e+1))` is a nonzero polynomial in μ for every s
   at once; the lemma `⟨t^m(1-t)^d⟩ ≠ 0`; the generic choices (μ first, then h1) each avoid a finite set. Is anything
   assumed that the frozen statement of `gL_join_ordinary` does not provide (its hypotheses: `FrontA` of both systems at
   e, e', `FrontB` of the second at e', `1 ≤ N1, N2`, characteristic 0)? Is the output (a `GTab` with all η_s ≠ 0 and
   `HasOrder (e+e'+2)`) what the argument gives?
3. An independent exact test (your own code, not `jlib.py`): one or two small joins with symbolic h1, h2 (sympy or
   fractions with random values for the other parameters): the closed form, P_s(0), nonvanishing; one negative control.
4. Verdict: does ORDINARY's joining claim hold as the frozen statement says? Any candidate gap: describe it with the
   evidence (the supervisor numbers it G1, …).

Workstation (only for heavier Python): copy `~/rk_gen_chk3`, cores in your prompt, `taskset` and a memory cap. Laptop
Python only for quick checks. Final message under 250 words.
