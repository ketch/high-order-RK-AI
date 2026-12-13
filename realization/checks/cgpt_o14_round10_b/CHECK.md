# Check B of ChatGPT's round 10: ordinary II-beta / II-beta (order 14, 24 stages)

Checker B (independent recomputation plus audit), 2026-12-13. Claim (`cgpt/order14-24/bb/round10/README.md`): on
the normalization of the moving curve, deg tau <= 3 * 4,883 + 108 = 14,757, which equals the number of inadmissible
zeros already excluded in rounds 7 and 8 (FINDINGS 232, 237), so no admissible zero remains; and deg c <= 72 for the
I-beta and II-alpha sources, exactly. Scope of round 9 checked: only the section "A pairing determinant with only one
power of the simple node" and the scale-zero table, as used by round 10.

Approach: own code only (Julia/Nemo/FLINT, our curve C from check B of round 8, our source equations); ChatGPT's code
was read, never run or imported; its data files were read only to pick sample points, which our code then verified on
our own curve. We did not look at check A. Labels: [P] our argument, [X] exact computation, [M] modulo a prime,
[Q] quoted input. Notation, method, logs and reproduction: `NOTES.md`.

## Verdicts

| # | Claim | Verdict |
|---|---|---|
| 1 | Main claim: deg tau <= 14,757, so ordinary II-beta / II-beta has no admissible point | **Correct as far as checked; no error found** [P, X, M, Q]. The argument is sound given the quoted inputs (items 2-9). Its data were confirmed exactly on most of the Newton groups and modulo primes on samples of every other family (except the 12-branch part of the 122 scale-zero group); all divisor counts that can be read from resultants of C were confirmed modulo 1,000,003. At every sampled place the local inequality (1) holds with equality, as the sharpness argument requires. |
| 2 | Round 9, as used: h = det[U, M, lU, lM, HU, HM]; p_tau <= 3 v(h_loc); the transformation for a pole of w = cT; the saving 2(-v(d)) for a pole of d = cD (w, s regular); the saving 3l for M proportional to U modulo t^l | **Correct** [P]. We rederived: the scalar rows are exactly d lV = (J+1)V + beta U with V = M + (s-2)U (slot 0 included, V_j = c^(j-1) r_j); JU, JV, JM lie in the row space of K; the stacked-determinant inequality det = det(KY) det(H restricted) (unimodular completion of a primitive kernel basis); the identities lM = wHU - (J-1)lU + (B.U)e_1, JM = wPU - J^2 U, dHV = PV + beta lU + (A.JV)e_1, dPV = J^2 V + JV + beta JU; and the determinant factors (h/w, h d^2, h t^(-3l)). The d-pole rule needs s regular but not beta (beta lU lies in the constraints). |
| 3 | Scale-zero table: o vectors and the raw bounds 9, 11, 15; the six cubic branches >= 10 | **Arithmetic correct** [X]: minimum permutation sums 9, 11, 15 recomputed (h_loc bounds 9, 5, 3). The o vectors rest on round 7's orders of n_1, n_2 on those arcs [Q]. Samples [M]: the 110 of the 122, the 80 and the 24 groups and the s = 7, 9 cubics have v(h) = 9, 11, 15, 10 exactly and v(tau) = 2 or 3 > 0. |
| 4 | Completeness of the special places (README steps 1-5) | **Correct** [P]. Logic: a polynomial in k, X is regular off the poles of k, X; listed lower bounds summing to 0 with all poles listed force exactness and no further zeros; the chain X, E3, n6 -> D (integral where E3 is a unit) -> u -> T, s, beta -> c (row 2 has leading coefficient 2DT A_6 n_6) -> delta is valid. Independent confirmations [M] (NOTES Section 3): all X-poles (lc_X(C) = (k-1)^6 xxf xxi), all k-poles (lc_k(C) = (X-1)^6 kif and the top form y^194 (2y-3)^78 kxf kxi), the complete finite zero divisors of E3 (degree 4,818) and n6 (degree 2,844) and the whole zero divisor of delta (degree 1,278, with exactly 264 simple "other pure" zeros) agree base by base with the listed orders. The identities modulo delta hold exactly with our polynomials [X] (beta's numerator even vanishes identically there). |
| 5 | Newton groups (exact branch certificates) | **Confirmed [X]** for 64 of ChatGPT's 78 groups, computed exactly with our own trees and series; none disagrees (`logs/compare.log`): same tree strings, residue degrees, ramification, orders of X, E3, n6, D, u, T, c, delta, the same v(h) (the README's normalization, our direct 6 x 6 determinant) and the same v(tau) (our independent tau). Of the other 14, p35 and p45 (8 groups), q1, q6 and the z quartic agree modulo primes [M]; only oneX1 (its tree structure is exact), zeroX1 and zeroX5 were not checked by us. |
| 6 | Transverse centres (ed, uc, ns, di, ti, dz, tz), moment charts (af, onef, bXf, r0f, r1f, xxf, xxi, kif, kxf, kxi), recurrences (Aj, Bj, Cj, Bpure, Cpure), arcs (l = 1, 5, 6 and s = 11), other pure zeros | **Confirmed on samples [M]** (NOTES Section 4, `logs/mod_summary.txt`): every sampled place (about 200 places at seven primes, every family except the 12-branch part of the 122 scale-zero group) has the README's orders and determinant bound, with 3 v(h) - p_tau = 3b - p exactly. Counts confirmed by resultants [M]: ed + di = 1,880 simple E3 zeros, ns 423, dz 21 x 6, tz 52 x 6, uc and ti simple, xxf + xxi 282, kif 185, kxf + kxi 52, af/onef/bXf/r0f/r1f/Aj/Bj/Cj/Aq/Cq/Bpure/Cpure through the E3, n6 and delta multiplicities. Exact tree structure [X]: af and onef 54 places each (one field of degree 54), bXf 126 places, over each root of q the 98 sheets split as q1 10 + Aq 40 + Cq 20 + q6 10 + q2/q4/q5 12 + q7 6 (Aq: 20 places, Cq: 10 places, ramification 2), kxf 35 and kxi 17 at k = infinity, oneX1 32 places, the origin node 96 sheets. |
| 7 | recurrence.md (the three special recurrences) | **Audit: correct** [P] for the parts we rederived: the expansion (L_j, L_0 = 1 - S), M + SU = O(t) in A and B (all slots, slot 0 through N_0 = L_0 + Delta) and hence the saving 3 v(t) (6 for Aq, where t = xi^2); in C, M + SU - alpha lU = O(epsilon) with alpha = c r w (slot 1 included: the difference is n_1 Delta), and the saving 2 (HU and PU vanish on the kernel modulo epsilon, since lM and JM are constraint rows). Branch counts and orders are consistent with our resultant totals (E3 at q: 98 and at j: 48 per root; delta multiplicities 6 and 12 at 15 and 8 X-values) [M] and with our samples of Aj, Bj, Cj, Aq, Cq, Bpure, Cpure [M]; the q-tree structure (Aq 40, Cq 20 branches) is exact [X]. The initial-system determinants of geom.py and profiles.py were not recomputed. |
| 8 | Scale boundaries (README section) | **Correct** [P, X, M, Q]: the scaling argument c^(-9) h integral is right (column factors c^(1-j), l rows c, H rows c^2: total c^(-15+6)); the arcs at the cn and ct supports and at s = 11 sampled with the stated v(h), v(tau) [M]. |
| 9 | Sharpness (4,883 ordinary poles of order exactly 3; equality in every local inequality) | **Correct logic** [P]; sampled [M]: two of the 4,883 points (main.json) give v(h) = 1, v(tau) = -3 with our code. The 108 exceptional poles are among the exactly confirmed Newton groups (zero4, zeroX2, z3, inf1, inf7) and the sampled arcs (arc1, arc6) and the z quartic (sampled [M]). |
| 10 | deg c <= 72 for I-beta and II-alpha (replaces the [M] step in FINDINGS 236) | **Confirmed exactly [X, P]** with our own source equations (src_own.jl): R(a, c0) = Res_D(P, Q) has a-degree 219 at each of 97 integer scales, gcd of degree 147, so a-degree <= 72 off the fixed content; the corank argument is correct (distinct common roots D give independent Vandermonde vectors in the kernel of the Sylvester matrix; ord of det >= corank; a generic scale avoids the finitely many exceptional and fixed-content points). Same numbers 219 / 147 / 72 as ChatGPT's from different equations and code. |

## Problems found

None. No statement we checked is false, and no step we audited has a gap that affects the result.

Remarks (no action needed for the proof):
- The README's v(h) values depend on the normalization of the moments (primitive n_j of the round-8 input `iib`);
  we confirmed that these n_j equal ours up to the constant 1/120, so the values are reproducible. Only the sum and
  the inequality (1) matter, and both are normalization-free.
- In step 5 the README derives beta = 0 modulo delta "from a high row"; with our polynomials the numerator of beta
  vanishes identically on delta = 0, a slightly stronger and simpler fact.
- count.py's "poles" bookkeeping (raw degree 18,552 of h) is not used by the proof.

## Quoted inputs (not checked here)

- The first-pivot proof and the identification of admissible candidates with points of the moving curve (round 4,
  `first-pivot-proof.md`); the generic rank and pairing invertibility (FINDINGS 236).
- Round 6's adjugate argument p_tau <= 3r (checked in `cgpt_o14_round6_a/`, FINDINGS 229).
- Round 7: the 13,829 simple zeros, the scale-zero groups (122, 80, 24, the six cubic branches) with their orders of
  n_j and tau (FINDINGS 232, checked twice). Round 8: the curve (identical to ours), the origin group of 32 branches
  (FINDINGS 237; rederived symbolically in check A of round 8, not computed in check B). Our resultant totals at
  k = 0 (E3 960, n6 1,388, delta at X = 0 228) are consistent with the origin's lower bounds being exact [M].
- The lower bound 14,757 on the number of inadmissible zeros (FINDINGS 232, 237).

## Recommendation

Commit this folder (`CHECK.md`, `NOTES.md`, `code/`, `logs/`, `jobs/`). Together with check A, round 10 would close
ordinary II-beta / II-beta given the quoted inputs (the gamma Gb dependency is separate, as the README says).
