# Third exact computation for lem:iib-special (order 14 / 24 stages, IIβ source curve)

Date: 2026-12-14. One agent; own code only (Python, NumPy, SymPy, own exact number-field and Laurent-series
arithmetic; msolve modulo p for discovery only). Nothing in `cgpt/` was run or imported; ChatGPT's data files were
read as candidate data. Different software from the second check (Julia/Nemo). Labels: [X] exact over Q or a number
field, [XH] modulo p = 1,000,003 on the whole residue algebra with Hensel lifting, [P] argument, [Q] quoted.
Method, equations, controls and reproduction: `NOTES.md`; code `code/`; logs `logs/`.

## Results by group

| group | Σℓ, Σk (table) | this check | label | agreement with round 10 |
|---|---|---|---|---|
| A. Transverse centres ed, uc, ns, di, ti, dz, tz | −196, 0 | own equations and charts on the candidate supports: rows and boundary vanish, unit 7x7 Jacobian (dz, tz: block form, 6 simple scales per centre), opening varies, guards and non-boundary coordinates units, o_p = 0; places 1462, 1226, 423, 418, 1032, 126, 312 = 4,999; orders as listed; ℓ = 0, 0, 0, 2, −1, 0, 0; Σℓ = −196 | [XH] | agree |
| B. Moment charts af, onef, bXf, r0f, r1f, xxf, xxi, kif, kxf, kxi | −9582, 0 | exact chart expansions (m, leading moments, orders of X, E3, n6, Δ, u), unit 6x6 Jacobian at every candidate centre, o_p = m, all leading coefficients units (all orders exact, including u), v(1/D) = 1 in xxi, kxi; places 54, 54, 126, 132, 132, 212, 70, 185, 35, 17 = 1,017; Σℓ = −9582 | [X + XH] | agree |
| C. Arcs l = 1, 5, 6 and s = 11 | −621, 54 | own scaled systems, invertible Jacobian over the fields of degrees 9, 9, 18, 1 + 2, exact series, own Ξ and Ψ: v(Ξ) = −15, −18, −21, 18; v(Ψ) = −2, 0, −2, 0; places 9, 9, 18, 3; Σℓ = −621, Σk = 54 | [X] | agree |
| D. Other zeros of Δ | 792, 0 | new route: blow-up of the pure surface Δ = 0 (where the rows hold identically), Δ = t as parameter; 264 simple centres (msolve discovery, own verification), each a place with v(Δ) = 1 and X, E3, n6, D, u, T, c units; ℓ = 3 each by rule (iii) [P] | [XH, X, P] | agree: 264, Σℓ = 792 |
| F. Recurrence families Aj, Bj, Cj, Bpure, Cpure | (part of 1006) | own blow-ups at the j centre (r, S derived) and at the pure surface: places 72, 36, 18, 90, 48; v(E3) = 1, 1, 2 (j); v(u) = 1 (Bj, Bpure); v(Δ) = 1, 2 (Bpure, Cpure); v(u) ≥ 3 (Cj, Cpure). Orders of Ξ, Ψ and the savings ℓ: not recomputed | [XH, X, P] | agree on all computed counts and orders |
| E. Newton records zeroX1–13, inf1, inf4–8 | (part of 168, 54) | not done | – | – |

Totals over the places recomputed here: A 4,999 places, B 1,017, C 39, D 264, F 264 (counts only); Σℓ over A–D:
−196 − 9582 − 621 + 792 = −9607, Σk = 54. No disagreement with the table or with ChatGPT's per-place values.

## Comparison with `o14_iib_special_second/CHECK.md` (read after the results above were final)

| group | second check | this check | agreement |
|---|---|---|---|
| A | [XH] 1462, 1226, 423, 418, 1032, 126, 312; orders; Σ = −196 | [XH] same numbers and orders | agree entry by entry |
| B | [X + XH] places, all orders, ℓ, Σ = −9582 | [X + XH] same | agree entry by entry |
| C | [X] v(h) = −15, −18, −21, 18; v(τ) = −2, 0, −2, 0; places 9, 9, 18, 3 | [X] same | agree entry by entry |
| D | [X] Res_k(C, Δ) of degree 1278, multiplicity-one part one irreducible factor of degree 264 | [XH] 264 transverse crossings of the pure surface (different route) | agree (264) |
| F | not done for Aj, Bj, Cj, Cpure and 78 Bpure places (12 Bpure places exact) | [XH] counts 72, 36, 18, 90, 48 and the first-order orders | consistent; with `o14_qi_B2` [X] the five counts now have two exact team computations |
| E | 19 records not finished | not done | – |

The remark of the second check that the s = 11 "cubic" factors as (2k − 1)(3k² − 3k − 1) is confirmed (fields of
degree 1 and 2; the 3 places are 1 + 2).

## Status after this check (exact computations with own code by different agents)

| group | before | after |
|---|---|---|
| transverse centres | once (second check) | **twice** |
| moment charts | once (second check) | **twice** |
| four arcs | once (second check) | **twice** |
| the number 264 | once (second check, resultant) | **twice** (different routes) |
| counts Aj, Bj, Cj, Bpure, Cpure | once (`o14_qi_B2`) | **twice** (counts); orders of Ξ, Ψ there not recomputed; savings of recurrence.md checked twice as arguments [P] (unchanged) |
| Newton records zeroX1–13, inf1, inf4–8 | once (FINDINGS 240/246) | unchanged: once |

## Problems found

None in the mathematics. Remarks: (1) the u-orders of the chart table, given in round 10 as lower bounds, are
attained exactly (af 1, bXf/r 3, xxf −7, xxi −9, kif −7, kxf −11, kxi −13). (2) We have no copy of the plane curve
C_IIβ, so the control that our equations match ChatGPT's curve is on points (4,634 transverse centres, 1,017 chart centres and the
arc centres satisfy our rows in our charts; perturbed points do not), not a comparison of C itself. (3) The workstation was unreachable for the whole
session; group E and the Ξ, Ψ orders at the recurrence places remain open.
