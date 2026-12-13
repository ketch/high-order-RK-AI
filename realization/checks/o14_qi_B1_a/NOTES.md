# Notes: check A of task B1 (II-beta/II-beta source cover, inventory items Q7-Q9)

Date: 2026-12-13. Results and verdicts are in `CHECK.md`; this file says how they were obtained and how to
reproduce them. Labels as in CHECK.md.

## What was done

1. Read the II-beta parts of `cgpt/order14-24/bb/README.md`, `bb/first-pivot-proof.md`, `round3.md` (component
   list) and `round4.md` (ordinary II-beta line, global sizes) as a cover of the parameter space, and re-derived the
   cover argument (CHECK.md Section 2) [P].
2. Reran all of ChatGPT's scripts for these sections on a manifest-checked copy (CHECK.md Section 3) [R].
3. Recomputed the decisive eliminations with own code (CHECK.md Section 4) [X], after re-deriving the equations
   from the definitions (`code/derive.py`).

## Main results

- [X] H = Res_D(E, Res_c(P, Q)) restricted to k = 2X + 3 is k^82 X^82 delta^50 L_11^7 L_22^7 L_25^19 L_3^3 F_612
  with F_612 irreducible of degree 612 (also on k = 3X + 7). With the re-derived lower bounds [P], the global
  residual is irreducible of degree 612 with multiplicity one.
- [X] Own opposite-plane test at (1009, X = 7, D = 463, c = 259): membership holds, trace determinant nonzero.
- [X] Cubic nonzero and rank three at every admissible ordinary shape (Groebner bases with radical-membership
  tests); the only exceptions are two shapes with a rank-deficient opening (q = 0).
- [X, P] Zero nodes: bases 21 and 52 with places and own trace failures at all six scale roots each.
- [X, P] Exceptional pencils: own projections reproduce 54; 126 and 1024a - 1005; (264,1), (2,3), (6,7), (12,7),
  (14,19); later pivots (12,14), (12), (12) (quadratic), none (5/6), one guard base (3/2). High orbits fail the own
  trace at a place; small orbits excluded exactly (see the status list below).
- [X] Later-pivot curves, node coincidences and opening lines reproduced with own code.
- Problems: stale text (three places), no archived log of round3_first_pivot.py, the role of the coincidence
  sections not stated, one implicit step (CHECK.md Section 1). None changes a conclusion.

## Status of the last exact tests (unit-ideal tests for small exceptional orbits)

All finished. Quadratic field: pivot 0 orbits of degrees 2, 6, 12, 14 and every orbit of pivots 1, 2, 3 give the
unit ideal; 3/2: every pivot-0 orbit except the high orbit 126 gives the unit ideal. Positive control with Q deleted:
solutions reported on every orbit with admissible nodes. The high orbits (126, 264) were not run to the end with
this test (stopped after 23 minutes); they are excluded by the trace at a place, as in ChatGPT's argument.
No workstation job of this check is running.

## Method notes

- Equations. `derive.py` (sympy, laptop, 6 s) derives K, kappa = 1/56, the moment formula for D_z, the six scalar
  rows (checked identically against a generic f in V_6), the theta, Jf(1) and f'(0) weights, the II-beta opening
  moments n_j = p A_j - e P_j (equal to systems.json up to a constant), the exceptional list (Res_X(e, p) and fibre
  gcds) and the opening-rank content r = X^2 k^7 (k-1)^3 with the quartic vector q (equal to systems.json).
- `iib_common.jl` implements the rows, the signed cofactors, N = 2 D t (n_0, n_1..n_6) with n_0 from row 2, the
  scale polynomials (Q is 56 times row 1 multiplied by u) and formal Sylvester resultants.
- `place_tools.jl` implements the opposite test of bb/README.md from its definitions, generic over the field
  (GF(p), GF(p^d), number fields): f from the inverse pairing, u = D_z f + s f, W' = annihilator of f, u, Jf, Ju in
  V_6, H and T_0, L = T_0 H^(-1), S, membership and the trace determinant. B is symmetric, so "annihilator" is
  unambiguous; the trace determinant does not depend on the row/column convention when L and S use the same one.
- `first_pivot_line.jl LINEPOINTS SLOPE INTERCEPT`: exact evaluation of H at 1642 integers on the line,
  Newton interpolation over Z, exact division by the restricted divisors, factorization (FLINT via Nemo).
- Groebner bases: Groebner.jl (F4 over Q with modular lifting and its own randomized correctness check). I use it
  only for unit-ideal and radical-membership tests and lex bases of zero-dimensional ideals.
- Places: as in ChatGPT's arguments, an exclusion at a residue point lifts when the node and scale polynomials keep
  unit leading coefficients (all characteristic-zero roots integral) and the tested residue roots exhaust the
  residue fibre; I checked degrees, simplicity and gcds at every place used.

## How to reproduce

Workstation folder ~/rk_o14_qi_B1_a (code in code/, logs in logs/, work files in w/). Julia 1.10 with the Nemo /
Groebner.jl environment of an earlier check (`~/rk_cgpt_o14_r10_b/env`, read only); python-flint 0.9 venv of
`~/rk_cgpt_o14_r8_a` for the reruns; FLINT 3.6.0 from `~/rk_msolve/env`.

    bash code/ws_rerun.sh build; bash code/ws_rerun.sh chainA CPU; bash code/ws_rerun.sh chainB CPU
    julia --project=ENV code/first_pivot_line.jl            # k = 2X+3, 47 s, 1.9 GB
    julia --project=ENV code/first_pivot_line.jl 0 3 7      # second line
    julia --project=ENV code/forced_facts.jl
    julia --project=ENV code/witness_612.jl; code/simple_place_612.jl
    julia --project=ENV code/ordinary_rank_own.jl cubic|rank2|zeroD|zeroT
    julia --project=ENV code/zero_node_place.jl D|T
    julia --project=ENV code/exceptional_own.jl 5/6|3/2|quad [PIVOT]   # quad pivot 0: 6 min
    julia --project=ENV code/exceptional_place.jl 5/6|3/2
    julia --project=ENV code/quad_places.jl PIVOT
    julia --project=ENV code/exceptional_small.jl 3/2 1005/1024 [PIVOT]
    julia --project=ENV code/quad_small_exact.jl PIVOT quad|3/2
    julia --project=ENV code/exceptional_rank_own.jl; code/exceptional_zero_own.jl; code/ordinary_special.jl
    python3 code/derive.py cgpt/order14-24/bb/systems.json   # laptop

Every run except quadratic.py prepare (2 min), exceptional_own.jl quad (6 min) and the unit-ideal tests took
under a minute; peak memory 1.9 GB, except the first unit-ideal attempt for the quadratic pivot-0 orbits, which
reached 17 GB in 2 minutes and was stopped (replaced by a two-stage version).

## Open

- Rounds 6-10 (zero count on S) and items Q10-Q12 were not in scope.
- The trace test is my own implementation of the bb/README.md definitions; it agrees with ChatGPT's verdicts at all
  places tested, but its conventions were not compared value by value with `paired.py`.
