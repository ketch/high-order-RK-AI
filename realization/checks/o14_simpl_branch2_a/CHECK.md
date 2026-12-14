# Check A: ChatGPT's shortened branch-2 argument (order 14, 24 stages)

Date: 2026-12-14. One checker (AI agent), independent of check B (its folder not read). Not peer reviewed.
Source: `cgpt/order14-24/simplifications/README.md`, "A1 with neither endpoint (branch 2)". No ChatGPT code was
run or imported. Details, proofs and reproduction: `NOTES.md`. Code: `code/`. Logs: `logs/`.

Labels: [P] proved by hand here; [X] exact computation (over Q, or in the finite fields where the statement lives);
[M] modulo a prime; [Q] quoted, with location.

## Verdicts

| # | Claim | Verdict | Label |
|---|---|---|---|
| 1 | nu(disc Phi) >= 10 h_6 + 2 sum_{j=1}^5 (6-j) r_j = 2 sum_{i=1}^5 h_i, hence nu(D_*) >= 2 sum h_i - 10 nu(v_1) - 5 nu(v_5) | **Correct.** Root order r_j = h_{6-j} - h_{7-j} right; ultrametric step valid for the extended valuation (ramified roots fine); identity right. Gaps in the text (no error): the convention h_i = +oo below the first nonzero cofactor is not stated, and the proof assumes m_6 != 0. Here m_6 is nonzero in the function field at every place used; the bound also holds when m_6 = 0 (proof in NOTES). Positive controls on 720 random and 5 known-answer sextics | [P], controls [X] |
| 1' | D_* is a form of degree 45; degree 45 * 123 = 5,535 on the normalization; not identically zero | **Correct.** Cofactor divisibility verified symbolically here; 123 checked twice before (FINDINGS 231). "The simple points witness that the discriminant is not identically zero" is true but needs an argument the text omits (isolation plus a unique repeated root); direct witnesses: H mod 65537 is nonzero here, and places with ord D_* = 0 in `o14_qi_Q19_b` | [X], [P], [Q] |
| 2 | Table: 100 / 2,711; 26 / 600; 8 / 16; 48 / >= 480; 1,728 / >= 1,728; total >= 5,535 | **Confirmed.** Recomputed from the 66 recorded leaves with own code: 100 places / 2,711, 26 / 600, 8 / 16 (sum 3,327); the hull bound equals the recorded ord D at **all 66** leaves; per-base root counts close. Groups disjoint; weights count each geometric place once and orders are in a uniformizer | [X] (on recorded jets), [P] |
| 2' | "First applicable reason" makes every counted place inadmissible | **Correct conclusion, imprecise reasons.** All 26 group-2 places, all 8 group-3 places and 40 group-1 places lie over points where the whole shape vector v vanishes. There the "rank loss" or "outer coordinate zero" of the limiting shape is not what excludes an actual end. The operative reason: no end with n != 0 sits there (v_5 = n identically). Ends with n = 0 are excluded by the one-end results (pencil bases Q18, FINDINGS 244/248; q = 0, FINDINGS 234), as FINDINGS 252 noted for the old fixed-fibre paragraph. The text should state this dependence | [X], [P], [Q] |
| 3 | 1,728 simple points mod 65537: equations, Jacobian (C_k Phi_x - C_x Phi_k) Phi_cc, extreme coefficients, C_x, guards, outer coordinates units, gcd(Phi, Phi') linear, P7 / P12 of degrees 7 / 12 with gcd 1; Hensel | **Confirmed.** Own H (raw cofactors): degree 42,490 = 41,910 + 580; multiplicity-one layer of degree 1,728 (factors 1,1,1,2,3,19,26,29,380,1,266). Every check passes at all 1,728 geometric points, including the full 3 x 3 Jacobian, which equals ChatGPT's formula. The Hensel argument is valid as stated, filled in here: p-integrality, isolation implies algebraic, distinct k-residues, unit and gcd transfer, resultant transfer for the prefix. Controls: own-normal prefix positive control (30 of 30), perturbed and off-curve negatives, Newton modulo p^16 at the three rational points, perturbed starts and a planted triple root | [M] for producing residues, [X] in the residue fields, [P] lifting |
| 4 | With these bounds branch 2 is excluded without the 26 projections, flags, Moebius inversion, extra-order bookkeeping and fixed-fibre exclusion | **Correct, given the inputs below**, with 2' made explicit | [P] |

## Inputs the shortened argument still needs

| Input | Where | Checked |
|---|---|---|
| Branch-2 scale equations Phi = Phi' = 0 and the A1 join | `interior/README.md` Branch 2 | twice (FINDINGS 231: `o14_branch2_a`, `o14_branch2_b`) |
| Opening charts, the regular curve and shape, chart guards; q = 0 exclusions | `end_checks/`, `remaining.json` | twice (FINDINGS 234; C and v rebuilt over Q in `o14_branch2_b`; compared again here) |
| One-end exclusions of all other components, incl. isolated pencil bases (needed for ends with n = 0) | `end_checks/README.md` (Q18) | twice (FINDINGS 244, 248) |
| Hyperplane degree 123; divisibility by v_1^10 v_5^5 (degree 45) | `last_pair/README.md` A1 | twice (FINDINGS 231); divisibility also here [X] |
| **Per-place exact orders and classes at the 134 counted places over the 16 bases and k = oo (total 3,327)**, with distinctness of places and precision | `o14_qi_Q19_b` logs (ChatGPT now cites them) | **once** exactly (FINDINGS 251). Per-base totals agree with the [M] table of `o14_branch2_b` and with ChatGPT's per-base additional orders, but modular orders are only upper bounds. The old route instead used inputs checked twice: global flags 2,066 from the d_I, additional 1,261, and the fixed-fibre exclusion (FINDINGS 252) |
| Degree-48 rank-loss orbit (>= 480) | `rank_locus.py`; `o14_qi_Q19_b` | twice (FINDINGS 251 with `o14_branch2_a`) |
| 1,728 simple points failing the opposite prefix | simplifications README | three times (FINDINGS 231 twice; here) |
| Necessity of the opposite-prefix equations (degrees 7, 12) and of S'_j = B(Jf, t'^j) | `end_checks/README.md` (Q20) | twice (FINDINGS 231, 244) |

No longer needed: the 26 hyperplane degrees d_I, the m_I, the weights e_I and the flag charge 2,066, the per-base
split into flag and additional orders, the per-fibre accounting, and the fixed-fibre exclusion (FINDINGS 252).

## Errors and gaps in ChatGPT's text

No mathematical error found. Gaps, all expository:
1. Claim 1: the convention for zero cofactors (h_i = +oo) is missing, and so is the case m_6 = 0 (not needed here,
   but the bound holds there too).
2. "The simple points also witness that the discriminant is not identically zero": no reason given. It is true (by
   isolation and the unique repeated root), but simpler witnesses exist.
3. The exclusion reasons for the 74 counted places over points where v = 0 (all of groups 2 and 3, 40 of group 1)
   concern the limiting shape. An actual end there has n = 0 and is excluded by the one-end results. The text
   should cite these, as FINDINGS 252 already asked for the old paragraph.
4. The shortened table depends on per-place data that were computed exactly only once (`o14_qi_Q19_b`). If the
   project requires every quoted input to be checked twice, either recompute the per-place orders independently or
   keep the old route (flags + additional + fixed-fibre exclusion) for groups 1-3.

## Recommendation

Commit this folder (code, logs, notes). The shortened argument is sound as an exclusion of branch 2, given the inputs
in the table above, once gap 3 is written into the text. Whether it replaces the old argument depends on gap 4.
