# Check A of Task C (Q13-Q17): I-alpha, I-beta and II-alpha source inputs of order 14 / 24 stages

Checker A, 2026-12-13. Scope: items Q13-Q17 of `realization/checks/o14_quoted_inputs/INVENTORY.md` (Section 2) and
its Section 4 items 2 and 3, for ChatGPT's case split `cgpt/order14-24/` (read only). Independent of
`realization/checks/o14_qi_C_b/` (not read). Method, notation, numbers and reproduction: `NOTES.md`.

Approach: own derivation by hand of every hand step; own code (SymPy, Julia/Nemo/FLINT) for every computation; own
primes and places (none of ChatGPT's places reused). No code of ChatGPT or of other checks was run or imported.
ChatGPT's data were used only for comparison after my own results existed (curve of `bb/ia.json`, first form of the
round-5 source tables, coefficient counts of `bb/round5/ia-inverse.txt.gz`) and as positive controls (residues
recorded in `round5.md` and `bb/round6/README.md`).

Labels: [P] proved (re-derived here), [X] exact computation, [M] modulo a prime, [N] numerical, [Q] quoted (location
given), [R] rerun of someone else's code.

## Verdicts

| Item | Verdict |
|---|---|
| **Q13** I-alpha normalization n_j = j(j-1) (j = 3..6), n_2 = 2(1+d), d != 0, and the guards D T (D-1)(T-1)(D-T) != 0 (`bb/README.md` "I-alpha") | **Confirmed [P]** (symbolic steps checked, `derive_rows.py`). The normalization follows from N(Jh) = lambda F(h) with F(h) = h'(1) + d h'(0), lambda != 0 [Q: README Sec. 3, opening classification]. The moment rows of (D_y+1)(D_z f + s f) = beta f re-derived (m_j(D_z f) = j(1-z) m_{j-1} - (j+2) m_j). Guard argument re-derived case by case; it uses d != 0 [Q] and D != T [Q: README Sec. 9]. No gap. |
| **Q14** Res_T(C, C_T), Res_T(C, C_D) of the (36, 18) curve, factored; unique node, scale and unit trace at each large factor | **Confirmed [X, P]** with own curve (equal to `bb/ia.json`), own exact resultants over Z[D] (degrees 1260, 1259) and FLINT factorizations: four linear and two quadratic bases in each; large bases 36, 162, 196 (twice) for C_T and 196, 196 (twice) for C_D, as stated. Small bases exactly over Q or the quadratic field: every common node violates T(T-1)(T-D) != 0 except over 3D^2-3D-2, where the nodes satisfy T = 1 - D. Degree 36 = C_18(D): degree 17 and gcd one at two places. Large bases: at two own places each (p near 10^5), unique residue node, one scale (196 once, 162) or two distinct scales (196 twice, in F_p or F_(p^2)), all denominators units, tau a unit at every scale; lifting re-derived [P]. |
| Q14 sections D = 2, D+T = 0, T = 2D, D = 2T, D+T = 1 | **Confirmed [X, P]**: off-boundary orbits 18; 36; 36; 36; 45 and 2 (multiplicity 3), as stated. Large orbits: unit trace at the unique scale at an own place (p near 2 * 10^5). Quadratic orbit 3X^2-3X-2 on D+T = 1: c^3 divides both scale rows exactly and the reduced rows (degrees 3, 4) are coprime over Q[X]/(3X^2-3X-2) [X], so only c = 0. |
| Q14 global scale c = U/V, V != 0 | **Confirmed [X, P]**: U, V (first two signed maximal minors of the 11 x 12 multiple matrix) have common content (T-1)^5 T^21 D^22 (D-1)^8 and bidegree (24, 12) after removing it; U/V = 320 at (1009, 2, 802). Corank and kernel argument re-derived; it needs C smooth at the point (previous rows) and Res_c(P, Q) = const C D^21 T^21 (D-1)^7 (T-1)^6 [X]. Also deg c = 18 on the normalization from the (18, 18) model in (D, c) [X, P]. |
| Q14 coverage of every opposite state (FINDINGS 213, 230; INVENTORY Sec. 4 item 3) | **Settled [P]: yes.** My computations use only the I-alpha source equations, source guards, scale rows and the reflected trace tau (with four-row rank and det H), and tau = 0 is necessary for every B-B pair (README Sec. 9: integrated scalar identity of the opposite B block; no opening state enters). ChatGPT's verifiers call only `test_scale` (trace), no opening test. The round-3 sentence "On every surviving I-alpha/II-beta point" is narrower than what is proved; the use in FINDINGS 213 and 230 is correct. |
| **Q15** round-5 pole bound 20,898 | **Confirmed [P]**, inputs computed [X]: deg(D, T, c) = (18, 36, 18) (exact, own curve and (D, c) model), d_f <= 198 (moments cleared by D^2 T^2 of bidegree (2, 2), checked), d_z <= 54, the (26, 26) bidegrees of the trace section and of d^4 Delta^3 re-derived, so (tau)_inf <= 26(2*198+54) = 11,700; deg H <= 439 and deg_D U_j <= 477 (counted in `ia-inverse.txt.gz`); 11,700 + 18*477 + 36*17 = 20,898. |
| **Q16** round-6 global bound deg(tau)_inf <= 9 p0 = 23,814 with its geometric inputs | **Confirmed [P]**, inputs partly [X]: moments n_1..n_6 of bidegree (8, 3) and T = t/u with (5, 2) checked exactly in both states; d_f <= 1062, d_z <= 522, p0 <= 2 d_f + d_z = 2646 (f ^ v = f ^ tf' + z f ^ (f'(0)K' - f')), Pluecker degree of W' <= 2 p0 (minors bilinear in f ^ v and Jf ^ Jv), zeros of det H <= 3 p0, local pole order <= 3r (adjugate identity for 2 x 2 matrices) all re-derived; residual bounds 163,638 / 159,966 and 3,031 / 2,963 fibres recomputed. deg(a, D, c) = (54, 90, 72) quoted [Q: FINDINGS 236]. |
| **Q17** Res_D(C, C_D) of degree 9,305 for I-beta and II-alpha, its 17 factor classes, C_D != 0 at physical points, c = U/V | **Confirmed [X, P]**: own curves (equal to ChatGPT's tables); exact resultant by evaluation/interpolation modulo 874 / 915 primes below 2^31 with the proved bound ||C||_1^53 ||C_D||_1^54 (27,080 / 28,339 bits for twice the bound), validated at 126 / 85 further primes; degree 9305 in both states; FLINT factorization multiplied back, 17 classes with ChatGPT's degrees and multiplicities; large factors and the degree-70 factor irreducible also by degree patterns. Classification redone without ChatGPT's code: guards [Q]; small classes exactly over Q[a]/A (repeated roots only at D = 0, t = 0, u = 0 or zero-scale nodes; the zero-scale nodes have c^k dividing both rows and coprime reduced rows); degree 70 = C_54 factor (degree 53, squarefree at a place); four large factors at two own places each (unique node, one or two scales, unit traces). |

## Problems found

None that affects a conclusion.

1. (Wording, minor) `round3.md`, "Both node projections on the I-alpha source": the claim is stated for "every surviving
   I-alpha/II-beta point" but is used, and is true, for every opposite state (see the Q14 row). INVENTORY Section 4
   item 3 can be closed.
2. (Bookkeeping) INVENTORY Section 4 item 2: with this check, the round-6 global 9 p0 argument (Q16) and the
   C_D != 0 argument (Q17) have two checks (`cgpt_o14_round6_a` and this one), so the "checked twice" of FINDINGS 240 /
   `cgpt_o14_round10_a` is now correct for them, given the quoted inputs listed below.
3. (Observation) In the I-beta / II-alpha classification the quartic class of multiplicity 306 has candidate nodes on
   both t = 0 and u = 0; u = 0 lies outside the rank-three chart and rests on the separately quoted rank <= 2
   exclusion (FINDINGS 236). ChatGPT's `critical.py` labels this class "t=0" only; no consequence.

## Quoted, not checked here

- Opening classification: d != 0 in I, lambda != 0 in alpha, the I-beta and II-alpha high-moment formulas (README
  Section 3; `interior/README.md`).
- README Section 9: B-block normal form (D != T), the plane, the reflected plane, H invertible at physical points, and
  tau = 0 as a necessary condition.
- deg(a, D, c) = (54, 90, 72) for I-beta / II-alpha (FINDINGS 236; deg c exact in `cgpt_o14_round10_a`, `_b`).
- Exclusion of the guard loci (opening factors, verticals a = 5/2 and a = 2, rank <= 2 / u = 0, D = 0, T = 0) for I-beta
  and II-alpha (`bb/README.md`; FINDINGS 236).
- The fibre counts of the round-5 and round-6 identities (FINDINGS 213, 229) and the degrees deg H, deg_a U of the
  round-6 identity files.

## Files

`NOTES.md` (method and numbers), `code/` (own code: `derive_rows.py`, `src.jl`, `places.jl`, `controls_trace.jl`,
`ia_curve.jl`, `ia_crit.jl`, `ia_sections.jl`, `bwd_curve.jl`, `disc_crt.jl`, `disc_factor.jl`, `bwd_crit.jl`,
`run.sh`), `logs/` (laptop logs; `logs/ws/` workstation logs with home paths replaced), `data/C_ia.txt`,
`data/UV_ia.txt` (the I-alpha curve and scale minors). Recommendation: commit the folder.
