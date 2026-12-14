# Second exact computation for Lemma lem:iib-special (order 14 / 24 stages, IIβ source curve)

Date: 2026-12-14. One agent, own code only (Julia/Nemo; nothing in `cgpt/` run or imported; ChatGPT's data files
read as candidate data, every property used verified by our code). Labels as in `NOTES.md`: [X] exact over Q or a
number field; [XH] modulo p = 1,000,003 on the whole residue algebra with a valid lifting argument (invertible
Jacobian, Hensel; units lift to units); [M] modulo a prime only; [P] argument; [Q] quoted; [R] rerun of ChatGPT's
code. Method, numbers and reproduction: `NOTES.md`; code `code/`; logs `logs/`.

## Answer to the referee's point (finding 5(d))

The finding understates the problem. Before this check, three groups of `tab:iib-special` had **no** exact
computation by the team with its own code: the transverse centres, the normalized moment charts (apart from exact
place counts for five of the ten subgroups), and the four arcs at infinite and zero scale off the Newton groups.
They were sampled modulo primes by `cgpt_o14_round10_b` [M] and rerun with ChatGPT's own Hensel-lifting verifiers by
`cgpt_o14_round10_a` [R]; F246 (`o14_qi_B2`) did not recompute them, so the sentence in the proof of
lem:iib-special ("The groups not recomputed exactly there ... were recomputed exactly in \findings{246}") is not
accurate for these groups. Among the 78 Newton records, q1, q6 and the z quartic had only modular checks.

## Table

| group (tab:iib-special) | Σℓ, Σk | earlier exact computations by the team with own code | this check (own code) | agreement |
|---|---|---|---|---|
| Newton groups: 78 records at 21 centres | 168, 54 | `cgpt_o14_round10_b`: 64 records [X] (exact trees and series; team Puiseux code of the round-8 check B). `o14_qi_B2`: oneX1, zeroX1, zeroX5 (and zeroX4), and all leaves at the centres b, g, bX, p35, p36, p45, p46 [X] (same team code base). q1, q6 and the z quartic: none ([M] in round10_b only). `cgpt_o14_round10_a`: rerun of ChatGPT's code [R]. | Own Newton-Puiseux code (Duval substitutions, Trager factorization, certified Newton roots), own recovery of (D, c) from our equations, own h and τ, all exact over number fields up to degree 32: **59 of the 78 records**, including q1 (degree 20), q6, the z quartic (p = 16), oneX1 (degree 32), zero2 (v(h) = 90) and zero7 (v(h) = 75). Every finished centre has all its sheets accounted for. Not finished: zeroX1-13 (memory-limited crash at 24 GB) and inf1, inf4-8 (stopped). | agree on all 59 (places, e, the ten orders, v(h), v(τ); for q4, q5, zero6 our v(τ) is a lower bound ≥ 0, enough for p = 0); no disagreement. The 19 unfinished keep one exact team computation. |
| Origin group: 32 branches over a degree-16 factor | 1152, 0 | `o14_qi_B2` [X] (own scaling, degree-32 field: 32 arcs, v(h) = 36, v(τ) = 2). `cgpt_o14_round8_a`: initial system and resultant [X], unit checks by rerun of origin.py [R]. `cgpt_o14_round10_a`: weight bound v(h) ≥ 36 [P] from quoted weights. | Own scaling of our rows, exact elimination: φ₁₆ irreducible, the quadratic factor 11Y²−21Y+9 gives no solution, 32 simple centres (norm of the Jacobian determinant nonzero), exact formal orders: v(U_j) ≥ (6,7,8,9,7,5), permutation bound v(h) ≥ 36, v(E3) ≥ 9, v(n6) ≥ 15, v(u) ≥ 12, v(Δ) = 3 [X]. τ order 2 quoted [Q]. Our Puiseux at (0,0) leaves exactly 96 sheets (one factor of degree 16, multiplicity 6) for this group [X]. | agree |
| Normalized moment charts (af, onef, bXf, r0f, r1f, xxf, xxi, kif, kxf, kxi; 87 corrections) | −9582, 0 | `cgpt_o14_round10_b`: exact place counts from trees for af, onef (54), bXf (126), kxf (35), kxi (17) [X]; orders and b only sampled [M]; xx, ki, r counts by resultants [M]. Otherwise none. | All ten subgroups [X + XH]: exact chart orders and leading coefficients; on every support the six rows with scaled moments vanish at t = 0 with a unit 6 x 6 Jacobian; T, c units; exact m, E3, n6, Δ orders; v(1/D) = 1 in xxi, kxi; b = 6m (+2). Exact factorizations of lc_X(C), lc_k(C) and the top form give the xx, ki, kx supports over Q [X]. | agree: places, all orders, b (Σ = −9582) |
| Transverse centres (ed, uc, ns, di, ti, dz, tz) | −196, 0 | none ([M] samples and resultant counts in round10_b; [R] in round10_a) | All seven groups [XH]: rows and boundary vanish, unit 7 x 7 Jacobian, dk a unit, guards units, orders by units and derivatives, b by rules (i), (ii); supports coprime to all other centres. | agree: 1462, 1226, 423, 418, 1032, 126, 312 places; orders; Σ = −196 |
| Three recurrence families (Aq 40, Cq 20, Aj 72, Bj 36, Cj 18, Bpure 90, Cpure 48) | 1006, 0 | `o14_qi_B2`: all seven counts with simplicity and unit tests [X]. `cgpt_o14_round10_b`: exact q-tree (Aq 40, Cq 20 sheets) [X]. Savings b: recurrence.md [P], audited by round10_a and round10_b. | Direct [X]: the 12 Bpure places over 2X²−6X+5 (field of degree 12): orders u 1, Δ 1, v(h) = 3, v(τ) = 0 (rule (iv), without recurrence.md). Our exact q tree: Aq is one factor of field degree 40 with e = 2 (40 places), Cq one of degree 20 with e = 2 (20 places) [X]. Exact Res_k(C, Δ): multiplicity 6 at the 15 Bpure X-values, 12 at the 8 Cpure X-values (one irreducible octic) [X]; exact Res_X(C, E3): multiplicity 98 at each root of q, 48 at each j root [X]. Not done: Aj, Bj, Cj, Cpure, 78 Bpure places, and h, τ on Aq, Cq (fields of degree 24-72; Aq/Cq run hit the 32 GB cap). | agree where computed; the savings of recurrence.md stay checked only as arguments [P] (round10_a, round10_b), and the counts of Aj, Bj, Cj, Cpure only by qi_B2 [X] |
| Poles of ξ off the Newton groups (cn: l = 1, 5; ct: l = 6) and the s = 11 arc | −621, 54 | none ([M] samples in round10_b; [R] in round10_a) | All four [X] over the number fields of degrees 9, 9, 18 and 1 + 2: own scaled system, invertible Jacobian, exact series, own h and τ: v(h) = −15, −18, −21, 18 and v(τ) = −2, 0, −2, 0; places 9, 9, 18, 3. | agree (Σℓ = −135 − 162 − 378 + 54 = −621, Σk = 18 + 36 = 54) |
| Zero-scale branches of round 7 (122 + 80 + 24 + 6) | 2398, 0 | counts: `cgpt_o14_round7_b` (own msolve residue systems, F232), `cgpt_o14_round7_a` [N]; 12-branch part and the two cubics: `o14_qi_B2` [X]; o-vectors [Q round 7], rederived in outline by round10_a [P]; permutation sums [X] in round10_a and round10_b. | [XH] 110, 12, 80, 24 simple centres with our rows at c = 0 (unit Jacobian, so smooth arcs with v(c) = 1), the n_j patterns, guards; [X] c-derivatives of the rows at c = 0 lie in (n₁), resp. vanish with n₁ = n₂ = 0, giving the o-vectors [P]; [X] permutation bounds 9, 11, 15; [X] the two cubic groups (6 places): v(h) = 10, v(τ) = 2 and 3. τ orders on the modular groups quoted [Q]. | agree: Σ = 122·9 + 80·11 + 24·15 + 6·10 = 2398 |
| Remaining zeros of Δ | 792, 0 | identities modulo Δ exact in round10_a (own_delta.py) and round10_b (pureid.jl); the number 264 from the column sums, confirmed modulo primes [M] in both. | Identities modulo Δ [X] (third time); exact Res_k(C, Δ) of degree 1278 whose multiplicity-one part is one irreducible factor of degree 264 [X]. | agree: 264 places, ℓ = 3 each |

## Sums and completeness

- [X arithmetic] `logs/count_own.log` (`code/count_own.py`): with our own values for 6,864 of the 7,276 listed places
  and round-10 values for the remaining 412 (19 Newton records and the recurrence places not recomputed, marked [Q]),
  Σℓ = −4883, Σk = 108 and the column sums of X, E3, n6, D, u, T, c, Δ are all zero (Δ after adding the 264 other
  zeros), so deg Ψ ≤ 108 + 3·4883 = 14,757. Our own part alone: Σℓ = −4595, Σk = 86.
- [X] The completeness inputs that round10_b had only modulo a prime are now exact: Res_X(C, E3) (degree 4818),
  Res_X(C, n6) (2844), Res_k(C, Δ) (1278), lc_X(C), lc_k(C) and the top form of C, each factored over Q and matching
  the listed orders base by base. [P] The column-sum argument itself (steps (1)-(5)) was reread and is correct.

## Problems found

1. **Text of the proof of lem:iib-special (sec7_iib.tex, last paragraph of the proof)**, inaccurate: "The groups not
   recomputed exactly there, and the multiplicities of the recurrence families, were recomputed exactly in
   \findings{246}". F246 recomputed exactly the Newton groups oneX1, zeroX1, zeroX5, the round-7 infinite-scale
   centres, the origin, the 12-branch zero-scale group and the recurrence counts; it did not recompute the transverse
   centres, the moment charts, the arcs at infinite and zero scale, or q1, q6 and the z quartic. Those had only [M]
   samples (round10_b) and [R] reruns (round10_a). After this check they have one exact computation each (ours).
2. No mathematical error found: every recomputed place count, order, v(h), v(τ) and contribution agrees with the
   table of round 10. Two remarks: the s = 11 cubic 6k³−9k²+k+1 factors as (2k−1)(3k²−3k−1) (the README calls it a
   cubic; the 3 branches are 1 + 2 places, and at k = 1/2 one has X = D = T = 1/2); the Cpure X-values are one
   irreducible octic over Q (round10_b's "degrees 2, 6" was a factorization modulo its prime).

## Status after this check (exact computations with own code per group)

| group | before | after |
|---|---|---|
| Newton groups | 75 of 78 records once (round10_b, qi_B2); q1, q6, z none | 59 twice, 19 once (zeroX1-13, inf1, inf4-8) |
| origin | once (qi_B2) + partial (round8_a) | twice |
| moment charts | none (counts of 5 subgroups once) | once (ours) |
| transverse centres | none | once (ours) |
| recurrence families | counts once (qi_B2; Aq, Cq twice with round10_b's tree) | Aq, Cq counts three times; 12 Bpure places twice; rest unchanged |
| arcs (poles of ξ, s = 11) | none | once (ours) |
| zero-scale | counts once (round7_b), 12-group and cubics exact (qi_B2) | counts twice; cubics twice |
| other zeros of Δ | identities twice; count from sums | identities three times; count exact once |

## Recommendation

Commit this folder (`NOTES.md`, `CHECK.md`, `code/`, `logs/`, `jobs_parameters.txt`; all text, about 0.5 MB). Correct the
sentence in the proof of lem:iib-special (Problem 1) and the status in sec8 accordingly. To reach two exact
computations everywhere: a second independent check of the transverse centres, charts and arcs (cheap: minutes),
and the zeroX and inf centres with more memory (high-memory list).
