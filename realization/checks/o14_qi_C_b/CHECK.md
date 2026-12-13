# Check C-b: quoted inputs Q13-Q14 (order 14 with 24 stages, I-alpha source of the B-B bridge)

Checker C-b, 2026-12-13. Items Q13 and Q14 of `realization/checks/o14_quoted_inputs/INVENTORY.md` (never checked
before). Independent: own derivation and own code (sympy; python-flint 0.9.0); ChatGPT's code read, not run or
imported; `o14_qi_C_a/` not looked at. Details, proofs and reproduction: `NOTES.md`. Labels: [P] proved, [X] exact,
[M] modulo a prime, [Q] quoted (location given), [R] rerun of someone else's code (none here).

## Verdicts

| Claim | Source | Verdict |
|---|---|---|
| Q13: I-alpha normalization n_j = j(j-1) (j = 3..6), n_2 = 2(1+d) | bb/README "I-alpha" | **Confirmed** [P, X]: from N(Jh) = a F(h), F(h) = h'(1) + d h'(0) on V_5, a != 0 ([Q] `order16_end/CHECK.md` Sec. 3, checked twice) |
| Q13: d != 0 | same | **Confirmed** [Q]: d = -(1/c_6-1)(1/c_7-1) with c_6, c_7 != 1 (`order16_end/CHECK.md` Sec. 3, "Stage 7") |
| Q13: guards DT(D-1)(T-1) != 0 | same | **Confirmed** [P, X] (case analysis rederived; `code/q13.py`) |
| Q13: guard D != T | same | **Confirmed** [Q]: from the block structure (double and simple node differ; README Secs. 2, 5, checked twice), not from the recurrence argument (wording remark) |
| Moment recurrence and row 1 of bb/README (used to build C) | bb/README "Moments" | **Confirmed** [X] from the polynomial identity (`code/derive.py`) |
| Q14: source curve C(D,T), bidegree (36,18), the only factor of Res_c(P,Q) off DT(D-1)(T-1) | bb/README, round3.md | **Confirmed** [X]: Res_c(P,Q) = const (D-1) C D^15 T^15 (T-1)^6 in my normalization; C irreducible; equal to `o14_round5_b`'s and ChatGPT's curve |
| Q14: R_D, R_T have the same four linear and two quadratic base factors; large factors 196 (once) and 196 (twice) for C_D, 36, 162, 196 (twice) for C_T; the 36 factor is lc_T(C) | round3.md "Both node projections" | **Confirmed** [X] (exact resultants and factorization over Q) |
| Q14: small factors: every common node violates a guard, except over 3D^2-3D-2 where the guarded nodes satisfy D+T = 1 | same | **Confirmed** [X] (exact gcds over Q and Q[D]/(g)) |
| Q14: large factors: unique residue node, one (two for the singular factor) scale(s), trace a unit; the 36 factor: degree 17 kept, gcd one | same | **Confirmed** [X at residue points, P lifting] at two new places per factor (p about 10^5); ChatGPT's 1009 places also confirmed with my code |
| Q14: C_D != 0 and C_T != 0 at every admissible I-alpha point | same | **Confirmed** [P, X] |
| Q14: sections D = 2, D+T = 0, T = 2D, D = 2T, D+T = 1 excluded (orbit degrees 18; 36; 36; 36; 45, 2) | round3.md "The six finite B-B pairs" | **Confirmed** [P, X]; the quadratic orbit on D+T = 1 has only the scale c = 0 (exact gcd one after removing c^3) |
| Q14: global scale c = U/V, content on DT(D-1)(T-1), U, V of bidegree (24,12), V != 0 at admissible points | round3.md, last paragraphs | **Confirmed** [X, P]: C divides V^6 P(U/V) and V^7 Q(U/V) exactly; the corank argument rechecked |
| Round 3 covers every opposite state, as used in FINDINGS 213 and 230 | Inventory Sec. 4 item 3 | **Yes** [P]: only the reflected-plane test of README Sec. 9 (valid at every B end, no opening state) is used, both in ChatGPT's verifier (read) and in this check |

Controls: positive (tau = 0 at exactly one point of C above each of 7 sampled roots of round 5's F, at five primes),
negative (tau != 0 at 200 random points of C), and the small-factor routine detects the non-guard nodes over 3D^2-3D-2.

## Problems found

None that affects the results. Minor text points: (1) FINDINGS 213 says "(36,18) in (T, D)"; it is 36 in D and 18 in
T. (2) bb/README "I-alpha" says the recurrence argument "proves DT(D-1)(T-1)(D-T) != 0"; it proves the first four
factors, D != T is quoted from the block structure. (3) ChatGPT's residue test gives no verdict when plane membership
fails (more conservative than needed); membership held at every place used.

## Quoted inputs

README Sections 1, 2, 3, 5, 9 (definitions, pairing, K, D_z, the local scalar identity, the reflected-plane test and
its necessity, D != T); `realization/checks/order16_end/CHECK.md` Section 3 (opening I stage-seven row, d != 0,
alpha: rho A = a r_7 with a != 0); c != 0. All are listed as checked twice in the inventory, Section 1.

## Recommendation

Commit `CHECK.md`, `NOTES.md`, `code/`, `logs/`, and `data/PQ.txt`, `data/params.txt`, `data/C.txt` (18 KB).
`data/crit_factors.txt` (154 KB) is regenerated in 75 s and need not be committed. With this check, Q13 and Q14 have
one independent check each.
