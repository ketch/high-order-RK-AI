# Second exact computation of the 19 Newton records zeroX1-13, inf1, inf4-8 (lem:iib-special, order 14 / 24 stages)

Date: 2026-12-14. One agent, checker only. Task (from the realization supervisor): give the 19 Newton branch records
of `tab:iib-special` (writeup/order14, sec7_iib.tex) that `realization/checks/o14_iib_special_second` (FINDINGS 260)
did not finish a second exact computation, independent of `realization/checks/cgpt_o14_round10_b` and
`realization/checks/o14_qi_B2`. Per-record results: `CHECK.md`.

Labels as in Section 8 of the write-up and in o14_iib_special_second: [X] exact computation over Q or a number
field; [P] argument; [Q] quoted (location given). Nothing here is [M] or [XH]. Nothing in `cgpt/` was run or
imported; `cgpt/order14-24/bb/round10/checks.log` was read as data, and only for the comparison after the results
were final. The code and logs of round10_b and qi_B2 were not read until all 19 results were final.

## Result

[X] All 19 records now have a second exact computation by team code (the code base of o14_iib_special_second,
which is independent of round10_b and qi_B2), and all 19 agree with ChatGPT's records exactly: number of places,
ramification e, the ten orders (X, E3, n6, D, u, T, c, s, β, Δ), v(Ξ) and v(Ψ) (`logs/compare_newton.log`: 19 of 19).
The group rows of the table (places × orders, ℓ = places · v(Ξ), k = places · max(0, −v(Ψ))) are identical for all
19 (`logs/table_rows.log`); over the 19 records Σℓ = −1531, Σk = 22, as in the table. Every sheet at both centres
is accounted for (below). No disagreement with round10_b, qi_B2 or ChatGPT (CHECK.md).

Two entries had no exact team value before: round10_b gave the order of u at zeroX12 and at inf4 only as lower
bounds (≥ 12 and ≥ −56); ours are exact: v(u) = 12 at zeroX12 and −54 at inf4 per place (ChatGPT's values).

## Notation

As in o14_iib_special_second/NOTES.md: k = ϰ, X = χ, D = Ω₂, T = Ω₁, s = σ, β = φ, c = ξ, n6 = ν₆, E3 = leading
coefficient of the node cubic, u = υ, Δ, h = Ξ, τ = Ψ. v(·) is the order at a place in its local parameter π. A
branch over a field L of degree d with ramification e (t = const · π^e) gives d places and d·e sheets. Centres:
"zeroX" = (k, X) = (0, 5/4) (fibre multiplicity 132 of C(k, 5/4 + y) at k = 0); "inf" = (∞, ∞) with t = 1/k,
y = 1/X (multiplicity 133). C = 𝒞_IIβ(k, X), data file C.txt, SHA-256 46ae311d... (checked on the workstation copy).

## Method

The Newton–Puiseux driver of o14_iib_special_second (`code/newton.jl`, `puiseux_own.jl`, `series.jl`, `nfext.jl`,
`trace.jl`, `base.jl`, `loadC.jl`; described in its NOTES Section 9: Duval substitutions, Trager factorization over
number fields, certified Newton roots, exact Laurent series with precision tracking, own recovery of (D, c) from our
own rows, own h by elimination and own τ from the definitions of sec6), copied into `code/` and changed only as
follows (`code/CHANGES.diff`):

1. **Subtree selection** (ONLYPREFIX). Every factor of every edge polynomial gets an id (factor indices along the
   path, e.g. 3.2.1). A run follows only the subtree with a given prefix; every other factor is listed as SKIPPED
   with its sheet count. This only splits the tree among runs; the computation inside a followed subtree is
   unchanged.
2. **Cap before summing** in `transform`: each substituted coefficient is truncated at the precision cap w that the
   original code applied to the sums afterwards. Truncation commutes with sums and scalar multiples, so the output
   is identical [P]; it removes work on terms that were discarded anyway.
3. **y-degree truncation** (YTRUNC) after each step at a node of multiplicity μ > 1: keep the y-degrees below
   μ + qmax·pm (pm = largest finite precision among the coefficients of y⁰..y^μ, qmax = largest slope denominator at
   the next level) and move the least order of the dropped coefficients into the tail bound, which the code already
   propagates as a precision cap on every later coefficient. All coefficients of the normalized polynomial are
   integral, so this bound is valid [P]. It can only lower the tracked precision, never change a known coefficient.
4. **Simple roots** (`simple_root_ls`): the root y has v(y) = v(p₀) ≥ 1, so the terms p_i y^i with
   i ≥ L_k = ⌈target / v(p₀)⌉ + 1 are O(π^(L_k v(p₀))); they are dropped and that bound is added to the residual (the
   integrality of the dropped coefficients is asserted) [P]. With BRTRUNC (used for the inf runs only, value 130),
   the root is computed modulo π^130 instead of π^392; BRTRUNC is removed before the analysis, so the roots D, c
   there are computed as before.
5. Logging: one line per tree node, depth-0 factor list, skipped sheet counts.

Items 3 and 4 are fail-safe: a precision that is too low shows up as an unknown order ("?>="), an assertion, or
"no unique (D, c)", never as a wrong order, because every series carries its absolute precision and an order is
reported only from a known nonzero leading coefficient. No such output occurred in the final runs.

Why the earlier runs did not finish: at (∞, ∞) the original keeps all 325 y-degrees and 392 t-coefficients through
the whole tree and computes every simple root to π^392; at (0, 5/4) the work is dominated by exact arithmetic in the
fields of degree 6, 9 and 12. Splitting by subtree, item 2, and at infinity item 4 (BRTRUNC) brought every subtree
under 2.5 hours on one core.

## Controls

- Positive control [X]: the modified code at the known centre infX = (∞, 1) (`logs/controls/infX_ctrl.log`,
  `infX_ctrl2.log`, with YTRUNC on) reproduces o14_iib_special_second's infX results exactly (2 branches, 6 sheets,
  same orders, v(h) = −18, −26, v(τ) = 0, 4), which are also round 10's infX1, infX2.
- Negative control [X] (`code/make_perturbed.py`, `logs/controls/negctrl_infX.log`): the coefficient of k⁴¹⁵X⁰ of C
  increased by 1 (this adds t⁵ to the y⁰ coefficient at (∞, 1), keeping fibre multiplicity 6). Both branches of the
  perturbed curve are rejected: "no unique (D, c): 0 candidates" (no root c of row 2 annihilates row 1).
- Internal: "rows true" on every branch (all six rows vanish to the working precision); unique (D, c) on every
  branch; the depth-0 factor lists (`logs/controls/zeroX_list.log`, `inf_list.log`).

## Sheet accounting [X]

Each run reports followed sheets + skipped sheets = fibre multiplicity (`logs/table_rows.log`, all "ok").
- (0, 5/4), multiplicity 132: depth-0 factors 1 (6 sheets: zeroX1), 2 (18: zeroX3), 3 (18: zeroX2), 4 and 5 (24
  each: zeroX5, zeroX4), 6 (42: zeroX6-13, eight branches with 1, 2, 2, 20, 1, 5, 6, 5 sheets). Followed in total:
  6 + 18 + 18 + 24 + 24 + 42 = 132.
- (∞, ∞), multiplicity 133: depth-0 factors of degree 17 and 35 (simple, 52 sheets: the kxi and kxf chart places,
  not Newton records; computed in o14_iib_special_second Section 3 and o14_iib_special_third), the 78-sheet factor
  3z − 2 (X/k → 3/2) with children 3.1 (36 sheets: inf4) and 3.2 (42 sheets: inf5 24, inf6 6, inf7 6, inf8 6), and
  the slope-2/3 simple factor (3 sheets: inf1). Followed: 36 + 42 + 3 = 81 = 133 − 52.
This agrees with o14_iib_special_second Section 6 (over k = ∞: 3 sheets inf1, 78 inf4-8, 52 kx).

## Reproduction (workstation; Julia 1.10, the Nemo 0.57.2 environment of o14_iib_special_second; single-threaded)

Data: C.txt (SHA-256 46ae311d...). `code/launch.sh NAME CPU MEM CODEDIR "ENV" ARGS` starts one memory-capped,
pinned, detached job (systemd-run scope with MemoryMax, /usr/bin/time -v for peak memory). The zeroX runs used the
code in `code/version_zeroX_runs/` (= `code/` without items 4 and BRTRUNC); the inf runs used `code/`.

    # code_zeroX = code/ with newton.jl and puiseux_own.jl replaced by those in code/version_zeroX_runs/
    Z="TRUNCN=40 TPREC=180 DELTA=60 ATRUNC=100 YTRUNC=1 NODELOG=1"
    for p in 1 2 3 4 5 6; do launch.sh zeroX_p$p CPU 32G code_zeroX "$Z ONLYPREFIX=$p" zeroX 0,1 5/4; done
    I="TRUNCN=40 TPREC=250 DELTA=60 ATRUNC=100 BRTRUNC=130 SKIPDEG=16 YTRUNC=1 NODELOG=1"
    for p in 3.1 3.2 4; do launch.sh inf_p$p CPU 32G code "$I ONLYPREFIX=$p" inf inf inf; done
    python3 code/compare_newton.py .../round10/checks.log logs/newton > logs/compare_newton.log
    python3 code/table_rows.py .../round10/checks.log logs/newton > logs/table_rows.log

Costs (one core each, wall clock; peak resident memory): zeroX subtrees 1 min (3.7 GB), 51 min (5.0 GB), 88 min
(5.7 GB), 143 min (5.4 GB), 105 min (5.6 GB), 44 min (7.2 GB); inf subtrees 3.1: 23 min (10.2 GB), 3.2: 75 min
(7.9 GB), 4: 2 min (4.7 GB). All runs were capped at 32 GB resident; none came near the cap.

## The unmodified code (first try of the task)

The original driver was rerun unchanged at both centres with a 64 GB resident cap (systemd-run MemoryMax, no
`ulimit -v`) and the parameters of o14_iib_special_second's `jobs_parameters.txt` (zeroX: 40 180 60, ATRUNC 100; inf:
40 250 60, ATRUNC 140, SKIPDEG 16). Neither finished its branch search in 2 h 36 min; both were stopped after the
split runs had finished (`logs/other/zeroX_orig.log`, `inf_orig.log`). Peak resident memory 17.5 GB (zeroX) and
9.3 GB (inf); no memory-limited failure. The earlier crash of zeroX at a 24 GB `ulimit -v` cap was therefore a
virtual-memory cap, not a lack of resident memory at that point (17.5 GB after 2.6 h).
`logs/other/` also has the stopped first variant runs and one failed attempt (truncating the y-degree at infinity to
μ₀ + 60 at the start left too little precision: the code stopped with "p_0 not known", as designed).

## What is quoted, what is open

- Quoted [Q]: the curve C (lem:src-IIb, FINDINGS 237, 247), membership of the branches in 𝒮 by the first-pivot rule
  (round 10 README; F232, F237), the local rules turning (v(Ξ), v(Ψ)) into (ℓ, k) (sec6/sec7).
- Independence: this code base (o14_iib_special_second) shares nothing with round10_b and qi_B2 (both built on the
  round-8 check-B code), and our runs did not read their code or logs. It is the same code base that computed the
  other 59 records in F260, so the 78 records are now each computed exactly by two team code bases.
- Open: nothing for these 19 records.
