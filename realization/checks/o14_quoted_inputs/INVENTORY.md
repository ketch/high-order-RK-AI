# Inventory of quoted inputs: order 14 with 24 stages (linear problems)

Date: 2026-12-13. Inventory by one agent, by reading only (no computation). It is not a check: nothing below was
re-derived. Each statement about a check's coverage was taken from that check's CHECK.md (section given), and each
statement about a source from the source itself.

**Question.** The exclusion of 24 stages at order 14 (ChatGPT's case split, `cgpt/order14-24/README.md`, with
FINDINGS 208, 213, 215, 229-240) is "checked twice, given quoted inputs". Which statements does the proof quote that
the team has **not** checked twice, and where do they come from?

**Scope.** Started from the "Quoted" clauses of FINDINGS 208, 213, 215, 229-240; the [Q] statements of the README
(Sections 1, 3, 8, 11), `bb/README.md`, `bb/first-pivot-proof.md`, `round3.md`, `round4.md`, `interior/README.md`,
`interior/end_checks/README.md`, `interior/last_pair/README.md`; and the "quoted / not checked / limits" sections of
every CHECK.md in `realization/checks/o14_*`, `cgpt_o14_*`, `order14_*`. Each quoted input was followed to its source
(N1 = `realization/one_more/order14_proof/NOTES.md`, N2 = `order14_proof2`, N3 = `order14_proof3`,
N5 = `order14_proof5`, E = `order14_enum`; `realization/checks/order14_lower_closed/CHECK.md` = "LC";
`realization/checks/order16_end/CHECK.md` = "O16E") until a statement checked twice or standard literature was
reached. Excluded by instruction: README Section 8, valuation two, II-beta F4 with a_{11,10} = 0 (separate check,
`o14_section8_v2f4_exact/`).

**Counting rule.** "2" = covered by two team checks that re-derived or independently recomputed it. "1" = one such
check (other checks only quote it, rerun the author's code [R], or confirm it modulo primes [M]). "0" = quoted only,
or only rerun / [M]. A team author's own derivation (for example of N5 or of the branch-1 note) is not counted as a
check. Labels of the sources: [P] hand proof, [X] exact computation, [M] modulo primes, [N] numerical, [Q] quoted.

## 1. Inputs checked twice (for completeness; no action proposed)

| Input | Used in | Checks |
|---|---|---|
| Minimal generalized tableau, lem:min, sep, end, reflection, growth, opening, six, onestep, two, (K0); bound 24 (thm:higher, FINDINGS 49) | README Sec. 1 | `order11/CHECK_SHORT_PROOFS.md`, `order10_short/CHECK_SHORT_PROOFS_2.md` (FINDINGS 43); `growth/CHECK.md`, `short_proofs_growth/CHECK.md` |
| h != 0 implies dim F^_5 >= 6 (`realization/order12/NOTES.md` Sec. 2), hence h = 0 at 24 stages | README Sec. 1 | `order12/CHECK_ORDER12.md`; rederived in `order16_lower_a` item 2.1 |
| Openings I, II; Piv F_6 = 2..8; alpha/beta; R_5(9) faithful, dim U_5(9) = 2; equation (E); Piv F_7 = 2..10 (d_4 = 3, non-gamma) | README Secs. 1, 3; all branches | O16E Sec. 3 (proved there); `order16_lower_a` item 3.1 (all of O16E Sec. 3 rederived) |
| U_5(12) = 0 ([N1] Thm 1) | README Sec. 1 | LC item 17; `order14_24_a` item 11 |
| README Secs. 1-4 (cuts, K, mixed pair, four state systems, A-B certificates) | everything | `order14_24_a` items 1-29; `o14_casesplit_b` items 1-6 (new route for Sec. 4); `o14_casesplit_a` Sec. 5 (changed text) |
| README Sec. 5 (B-B block normal form, disjoint spectra, bridge) | B-B | `order14_24_a` items 30-36; `o14_casesplit_b` item 7 (**by reading only**, computations not redone) |
| README Secs. 6, 7, 9, and Sec. 8 except the excluded sub-case | A-A, B-B | `o14_casesplit_a` Sec. 3, 6 ([P] + [R]); `o14_casesplit_b` items 8-21; `o14_section8_b` (Sec. 8, own code) |
| Stage identities of README Sec. 3 (alpha N(Jh) ~ F(h); beta N((t-x)h) ~ F(h), N(J^2 q) = 0) | all B-B tests, Sec. 6 tests | `order14_24_a` item 20; `o14_casesplit_b` item 5; LC item 5 |
| Eight opposite opening tests at a degree-one place and their lifting (README Sec. 6) | branches 1-3 | `o14_casesplit_b` item 13; `o14_branch1_b` Sec. 4; `o14_section8_b` Sec. 5 |
| Opening charts of `interior/README.md` (ten charts, exceptional II-beta list) | branches 2, 3 | `o14_a2_endcharts_a` Sec. 2 item 4 and Sec. 4 remarks; `o14_a2_endcharts_b` (own systems); `o14_branch2_a` Sec. 2 |
| A2 one-end reduction (branch 3, 19 charts; regular and common-quartic components) | FINDINGS 215 | FINDINGS 234 (`o14_a2_endcharts_a`, `_b`, `_b2`) |
| Cuts Q and I at A2 ends | FINDINGS 215 | FINDINGS 238 (`o14_cuts_IQ_a`, `_b`) |
| A2 (a), (b), (c) | FINDINGS 215 | `o14_round4_a`, `o14_round4_b`; (c) `o14_round4_a`, `o14_a2_quartic_b2` (FINDINGS 233) |
| Branch 1: I' in <Gr>, dim Q[x]/<Gr> = 510, e^2 m^6 in <Gr>; R1 in <D_Y(X), Delta>; m != 0 | FINDINGS 208 | `o14_branch1_a` (a), (b); `o14_branch1_b` Secs. 2-3 |
| Branch 2: 1,728 simple triples fail the prefix; d_I, flag charge 2,066; total 5,535 | FINDINGS 231 | `o14_branch2_a`, `o14_branch2_b` |
| B-B I-alpha source curve (36,18), F irreducible, both assignments fail II-beta; I-alpha pairs | FINDINGS 213, 230 | `o14_round5_a`, `_b`; `o14_ialpha_pairs_a`, `_b` |
| Round 6: headers, F_2335, F_2301 irreducible, residue places, fibre counts; exact.cpp; guards, generic rank, invertible H; deg(a, D, c) = (54, 90, 72) | FINDINGS 229 | `cgpt_o14_round6_a`, `_b`; FINDINGS 236 (`o14_bb_inputs_a`, `_b`); deg c exact in `cgpt_o14_round10_a`, `_b` item 10 |
| II-beta/II-beta: 13,829 layer; 467 at scale zero; round-8 curve and 21 of 22 groups; round-10 upper bound; local adjugate bound p_tau <= 3r | FINDINGS 232, 237, 240 | `cgpt_o14_round7_a`, `_b`; `cgpt_o14_round8_a`, `_b`; `cgpt_o14_round10_a` Sec. 2, `_b` item 2 |
| Gamma P4 and Gb fit no right end, given the reduction | FINDINGS 235, 239 | `o14_gamma_p4_a`, `_b`; `o14_gamma_gb_a`, `_b` |

## 2. Inputs checked once or never

| ID | Statement, as used | Used in | Source (label) | Team checks | Count | Further quoted inputs of the source |
|---|---|---|---|---|---|---|
| Q1 | **Gamma reduction:** a gamma end (N_8(q) = 0, d_4 = 3) is the family P4 (z = 11; 8y^4-48y^3+109y^2-105y+35 = 0) or Gb (z = 10, type B, U = <J^2 q, mq>); "special q" impossible; z = 10 type A impossible; (S) holds at every non-gamma end | README Sec. 1 (states, pivots); FINDINGS 235, 239 quote it | N5 Secs. 4-5 [P]+[X] (`gam.py`, `gamrel.py`, g1a, g2a, g3a; Singular over Q) | LC items 13, 14 (correct after a repair of the order of steps); P4 and Gb checks quote it | **1** | Q2; N2 Lemmas 1-2 (A^2 = 0 = [C,A] on the block; analogues re-derived in README Secs. 2, 5); N1 cuts. (S) at non-gamma ends is also covered twice by O16E Sec. 3 (Piv F_7 = 2..10). |
| Q2 | Strict cut inequality; z + z' <= 25 when z >= 11; dim U_7(s) = 17-s-[z > s], dim U_6(s) = 14-s+[25-z' <= s] for general z, z' | Q1 | `cgpt/equality-cuts-and-nonlinear-support.md`; N1 Sec. 3; N5 Sec. 5 | LC item 11 (correct after a repair: z' = 10 needs faithfulness of R_6(9)) | **1** | lem:end, lem:reflection (twice) |
| Q3 | **Right ends** available to a gamma left end: z' = 10 with type A or B, or P4; necessity of testA (U' = <Jv0', (t-w')v0'>), testB ([N3] Lemmas 1, 2, using N5 Sec. 8), testP (K/(t-Y) in U) | FINDINGS 235, 239 | N5 Sec. 6; N3 Sec. 2 Lemmas 1-2 [P]; N5 Sec. 8 [P] | `o14_gamma_p4_a` Sec. 3 (each test is a necessary condition **given** the lemmas; Lemma statements quoted, Sec. 7); `o14_gamma_gb_a` Sec. 3 (N3 Lemmas "read, proofs look right", N3 Sec. 1 and N2 not reread); `o14_gamma_gb_b` (statements reread) | **testA, testP: 1; N3 Lemmas 1-2: 0 (read once)** | N3 Sec. 1, N2 (not reread by anyone in this chain); README Secs. 5, 9 contain the same B-block facts and are checked twice |
| Q4 | P4 candidate planes: cases A' (48), B1 (72), B2 (144); Gb rank conditions giving p, s as functions of k | FINDINGS 235, 239 | N5 Sec. 6 [X] | `o14_gamma_p4_a` Sec. 2 [P, R] (each case re-derived); `o14_gamma_p4_b` built the planes from the same case list; Gb: `o14_gamma_gb_b` rederived the curve from U = <J^2 q, mq> | **1** (case split), 2 (computations given the split) | Q1 |
| Q5 | **d_4 = 4 is impossible** at 24 stages | README Sec. 1 | N1 Lemma 1 (and Lemma 4 for M_6(11) = <e, se, s>); N2 Sec. 6a [P]+[X] (`gamBa.py`); E Sec. 6 (type D1 does not exist) [P]; N5 Sec. 7 | LC item 19 ([P] + [X], `facts.py`, `facts2.py`) | **1** | N2 Sec. 6a uses (S) (from N1 Lemma 1: Piv F_7 = 2..10) and N2 Prop. 2 |
| Q6 | "Levels": in alpha the rows on V_5 are N_7, theta N_7, N_9 (theta N_7(u) = N_7(tu')), in beta F, N, NJ with N = uA + vP, ue + vp = 0; U_5(9) is their common kernel | README Sec. 8 (valuation two); `interior/README.md` opening equations (branches 2, 3); B-B opening rows | N1 Sec. 4 "Levels", N5 Sec. 3 [P] | LC item 12 ([P], "stage 8; alpha, beta, gamma"); consistency only elsewhere: `o14_casesplit_a` Sec. 4 ("read, matches; not separately checked"), `o14_a2_endcharts_a` Sec. 2 (rows kill h [X]), `o14_section8_b` correction 2 (rows rederived from N1 to correct the README) | **1** (+ consistency) | O16E Sec. 3 (twice) |
| Q7 | **II-beta B-B source, off the first-pivot moving curve:** the cubic E is nonzero at every admissible ordinary shape; rank <= 1 impossible; rank two excluded on the ordinary chart; zero normalized node excluded (bases of degrees 21, 52); the six exceptional II-beta pencils (k = 5/6, 3/2; 9k^2-23k+15 = 0) excluded; later pivots finite; coincidences D, T in {1, k} and opening lines X = k, 1, 1/2, k = 1/2 finite | FINDINGS 232, 237, 240 (II-beta/II-beta) | `bb/README.md`, sections "II-beta and the remaining tests" to "Further finite coincidence cases" [P, X]: `iib_shape.py`, `iib_zero.py`, `exceptional_rank.py`, `exceptional_elim.py`, `quadratic.py` + `grid.c`, `ordinary_rank.py`, `singular_ordinary.py`, `late_pivots.py`, `node_collisions.py`, `opening_lines.py` | none re-derived. `o14_bb_inputs_a` Sec. 2.5 reran `late_pivots.py`, `node_collisions.py`, `opening_lines.py` (identical output); the others were not rerun by any check found (their output is in `checks.log` lines ~1550-1800; `o14_casesplit_a` reran only lines 1-810) | **0** | README Secs. 3, 9 (twice); opening classification (Q6) |
| Q8 | **First-pivot proof:** seven forced divisors of H(k, X) with orders (82, 82, 50, 7, 7, 19, 3); residual factor of degree 612, irreducible, multiplicity one; unit trace at (1009, 7, 463) | FINDINGS 232 (lift onto S), 237, 240 | `bb/first-pivot-proof.md` [P, X]; `round3_components.py`, `round3_first_pivot.py` | `o14_bb_inputs_a` Sec. 2.5: rerun, outputs agree, "proof itself not checked" (no archived log of the current version); `cgpt_o14_round7_a` Sec. 2.3 uses the forced orders | **0** | Q7; generic-line argument of `round3.md` |
| Q9 | **Coverage ("round-4 coverage"):** every physical II-beta/II-beta source point on a rank-three pivot chart lies on a curve birational to the degree-612 opening curve (the moving curve S on whose normalization rounds 6-10 count); generic node and scale gcds of degree <= 1 | FINDINGS 232, 237, 240 | `round3.md` "The component list for ordinary II-beta / II-beta"; `round4.md` "Global sizes", ordinary II-beta paragraph [P, X] | quoted in `cgpt_o14_round7_a` Sec. 6, `cgpt_o14_round8_a` Sec. 6, `cgpt_o14_round10_a` (quoted inputs), `cgpt_o14_round10_b` (quoted inputs) | **0** | Q7, Q8 |
| Q10 | Round 7: the 88 contributions at infinite scale (arcs, ramification, orders of tau) | FINDINGS 232, 240 (part of 14,757) | `bb/round7/README.md`, `boundary.js` [P, X] | `cgpt_o14_round7_a` Sec. 3.3 [N] (Newton continuation, 80-300 digits) and Sec. 3.4 (lifting, read + rerun); `cgpt_o14_round7_b`: "only the centres are confirmed" | **1** ([N] + rerun) | Q9 |
| Q11 | Round 8: the origin group at k = 0 over the degree-16 factor (32 branches, 64 contributions) | FINDINGS 237, 240 | `bb/round8/` [X] | `cgpt_o14_round8_a` Sec. 3.4 [X, P]; `cgpt_o14_round8_b`: not computed ("Not checked") | **1** | Q9 |
| Q12 | Round 10 places not recomputed by check B: Newton groups oneX1 (tree only), zeroX1, zeroX5; the 12-branch part of the 122 scale-zero group; multiplicities of groups with positive entries (hand counts of `recurrence.md`) | FINDINGS 240 | `bb/round10/README.md`, `recurrence.md` [P, X] | `cgpt_o14_round10_a` (rerun of all targets; remark 2: positive-entry multiplicities [M] only); `cgpt_o14_round10_b` items 5, 6 (these groups excluded from its exact/sampled set) | **1** | rounds 7, 8 |
| Q13 | **I-alpha source normalization and guards:** n_j = j(j-1) (j = 3..6), n_2 = 2(1+d), d != 0; DT(D-1)(T-1)(D-T) != 0 | FINDINGS 213, 230 | `bb/README.md` "I-alpha" [P] | quoted in `o14_round5_a` Sec. 4, `o14_round5_b` Sec. 1, `o14_ialpha_pairs_a` (wording point b), `o14_ialpha_pairs_b` Sec. 4 | **0** | README Sec. 3 (twice) |
| Q14 | **Round 3, I-alpha critical fibres:** C_D != 0 and C_T != 0 at every admissible I-alpha point (base factors of degrees 196, 196 (twice), 162, 36; four linear and two quadratic bases; places at 1009); the sections D = 2, D+T = 0, T = 2D, D = 2T, D+T = 1 excluded; global scale c = U/V with V != 0 | FINDINGS 213 ("C_T != 0 and B != 0"), 230 | `round3.md` "The six finite B-B pairs", "Both node projections on the I-alpha source" [P, X]; `bb/round3_singular_ia.py`, `round3_node_sections.py`, `round3_scale.py` | `o14_round5_b` Sec. 2: [M] at two primes (independent eliminant; critical and singular fibres examined); `o14_ialpha_pairs_a` Sec. 1: verifier read for state independence only; `o14_ialpha_pairs_b` Sec. 3: not re-verified | **0** exact (1 at [M]) | Q13 |
| Q15 | Round 5: pole bound 20,898 for tau U - H C_T; the identity on 1,196 (ChatGPT) / 1,336 (check A) fibres | FINDINGS 213, 230 | `round5.md` [P, X] | `o14_round5_a` Sec. 2.1-2.2 (own C, scale, tau; [P] bound); `o14_round5_b`: "rests on ChatGPT's exact inverse identity ... [Q]; I did not check" (modular eliminant agrees [M]) | **1** (+ [M]) | Q14 |
| Q16 | Round 6: **global** pole bound deg(tau)_inf <= 9 p0 = 23,814 (Pluecker degree of W' <= 2 p0, zeros of det H <= 3 p0, p0 <= 2,646 from the line-bundle degrees), residual bounds 163,638 / 159,966, hence 3,031 / 2,963 fibres suffice | FINDINGS 229 | `bb/round6/README.md` "A smaller global pole bound" [P] | `cgpt_o14_round6_a` Sec. 2.1 [P]; `cgpt_o14_round6_b`: arithmetic only, "geometric arguments ... not checked". (The **local** adjugate bound p_tau <= 3r is checked twice: round6_a and `cgpt_o14_round10_b` item 2.) | **1** | deg(a, D, c) (twice) |
| Q17 | Round 6: **every physical I-beta / II-alpha source has C_D != 0** (Res_D(C, C_D) of degree 9,305 = 6,044 + 3,261; 17 factor classes: guards, zero scale, the degree-70 factor, four large factors with unit traces) and hence c = U/V at physical points | FINDINGS 229 | `bb/round6/` `critical.py`, `discriminant.cpp`, `split.cpp`, `orbits.py` [P, X] | `cgpt_o14_round6_a` Sec. 3 ([P]; reruns identical; own check of the factored discriminant at 200 random points modulo a 62-bit prime [M]); `cgpt_o14_round6_b`: "not checked" | **1** | guards (FINDINGS 236, twice) |
| Q18 | **Branch 2 one-end exclusions:** 19 of 20 chart/flag systems, and the common-quartic component and isolated pencil bases of ordinary II-beta F2, with the **branch-2** tests (repeated scale, Res_c(Phi, d Phi/dc); eight opposite prefixes from the derivative of the reflected sextic; "Three further exclusions for branch 2") | FINDINGS 231 (it quotes them, "checks running") | `interior/end_checks/README.md` [P, X]: `orbits.py`, `rational.py`, `ordinary.py`, `plane_fibres.py`, `compact_projection.py`, `isolated_pencils.py`, `vertical_end.py`, `flag_limits.py` | `o14_branch2_a` Sec. 1 step (D1): "rerun [R]; arguments read, not re-derived in full"; `o14_branch2_b`: out of scope (starts on the regular curve). The FINDINGS 234 checks cover the **branch-3** certificates; they share the chart decompositions (flag and tail curves) but not the branch-2 scale and prefix tests | **0** (rerun once) | opening charts (twice); README Secs. 6-7 (twice) |
| Q19 | Branch 2: exact characteristic-zero **lower bounds** behind the 1,261 additional local orders (jets, blow-ups, Newton clusters, quadratic contact, tangent gcd on the degree-10 factor, fixed fibres at 16 bases and k = infinity) and the exact degree-48 rank-loss orbit with order >= 10 (480) | FINDINGS 231 | `interior/last_pair/README.md` "A1" sections [P, X]; `rank_locus.py` | `o14_branch2_a` steps F2, F5 ([P] for parts re-derived; [R]); `o14_branch2_b` "Limits": [M] at two primes only. Note: a modular order bounds the characteristic-zero order from above; the needed direction is the lower bound | **1** | Q18 |
| Q20 | Branch 2: necessity of the two opposite-prefix polynomials (degrees 7, 12) and of the A1 join row S'_j = B(Jf, t'^j); generic-valuation identity for d_I; Sylvester corank argument | FINDINGS 231 | `interior/end_checks/README.md` "One univariate opposite-prefix test"; `last_pair/README.md` "A1" [P] | `o14_branch2_a` Sec. 6 (re-derived [P], planted controls [M]); `o14_branch2_b` "Limits" ([Q], reviewed) | **1** | README Sec. 6 (twice) |
| Q21 | **A2 hyperplane degrees d_f = d_g <= 125** of the residual central curve (175 - 30 - 20 with exact kernel certificates at w = 0, 1) | FINDINGS 215 (a), (b): degree bounds 11,885 and 20,010 for the same-point norms, normalizers H_f, H_g | `interior/last_pair/README.md` "A2. The two hyperplane degrees" [P, X]; `a2_hyper.py` | quoted by `o14_round4_a` Sec. 2 remark 3 and Sec. 3 item 3, and `o14_round4_b` Sec. 4; `o14_a2_quartic_b2` Sec. 4 found degree 125 modulo two primes but deliberately used its own bound 175 | **0** | Q22 |
| Q22 | A2 central curve: finite fibres over w != 0, 1; ten constant sections with multiplicities 1,1,...,5,5; moving degree 40; at most 40 admissible pairs over w0 | FINDINGS 215 | `last_pair/README.md` "A2. Both fixed sections"; `end_checks/README.md` "All admissible middle nodes are covered" | `o14_a2_quartic_b2` Secs. 3.2-3.3 [X] (new); `o14_round4_a`, `_b` quote it | **1** | - |
| Q23 | **Branch 1, step (1):** G (776 elements) is a Groebner basis of J = homog(I') over Q, so S0 is in I' and I' = <Gr>; rests on Singular `std(G)` over Q (29.4 h) and `reduce(J, G)` (4,193 s) | FINDINGS 208 ("Remaining dependencies") | `realization/one_more/order14_24_branches/NOTES.md` "Branch 1: exact chain completed", item 1 [X] | `o14_branch1_a` (c): Hilbert-function logic [P]; inputs **not recomputed**, only [M] (G, Gr mod a fresh prime; Groebner.jl leading monomials mod p); `o14_branch1_b`: [M] | **0** (exact computation) / 1 (logic) | correctness of Singular 4.4.1 |
| Q24 | **Branch 1, item 5:** the Galois orbits of roots of e (factors of degrees 1, 1, 3, 10, 12, 22, 48) fail all eight opening tests at the opposite end | FINDINGS 208 | branch-1 note, item 5 [X] | `o14_branch1_b` Sec. 4 (own code, new places) [X]; `o14_branch1_a`: not in scope. b = 5, 6 are also finite shapes, excluded by the 43-orbit list (checked twice) | **1** (2 for b = 5, 6) | README Sec. 6 lifting (twice) |

Remark on Q1-Q6: these are the statements behind README Section 1's sentence "These last assertions use the
exclusions of gamma and d_4 = 4". Every A-A and B-B branch rests on them. All other opening-level inputs (O16E Sec. 3,
U_5(12) = 0, h = 0) are checked twice.

## 3. Proposed check tasks

Each task makes the listed items "checked twice" if done by one new independent checker (two checkers for items at
count 0, as marked). None needs the separately checked Section 8 sub-case.

### Task A. Gamma ends, d_4 = 4 and the right-end tests (Q1-Q6)

- **Statements:** Q1 (gamma reduction to P4 and Gb, including "special q" and z = 10 type A), Q2 (strict cut
  inequality and the general-z dimensions), Q3 (list of right ends; necessity of testA, testB = N3 Lemmas 1-2 with
  N5 Sec. 8, testP), Q4 (P4 cases A', B1, B2; Gb rank conditions), Q5 (d_4 = 4: N1 Lemmas 1 and 4, N2 Sec. 6a,
  E Sec. 6), Q6 ("Levels").
- **Sources:** N5 Secs. 3-8; N1 Secs. 3-4; N2 Secs. 1-3, 6a; N3 Secs. 1-2; E Sec. 6;
  `cgpt/equality-cuts-and-nonlinear-support.md`; scripts named in N5 (`classify.py`, `gam.py`, `gamrel.py`,
  `gamBa.py`, `Dcheck.py`). Allowed inputs: `writeup/proof/short_proofs.tex`, O16E Sec. 3 (both checked twice).
- **What an independent check does:** re-derive each statement by hand from short_proofs and O16E Sec. 3 without
  reading LC first; redo the small eliminations (relations for special q; the cubic 18k^3-39k^2+25k-3; the P4 quartic
  and k(y); the d_4 = 4 rank tests of `gamBa.py`; the D1 moment argument) with own sympy or Singular code; state for
  testB exactly which B-block facts are used and whether README Secs. 5, 9 (checked twice) already give them.
  Compare with LC items 11-19 only at the end.
- **Effort:** mostly hand proof; computations of seconds to a few minutes; laptop. One checker (all items are at
  count 1, except N3 Lemmas 1-2, which a careful re-derivation here would bring to 1; a second checker for those two
  lemmas would cost little).

### Task B. The II-beta/II-beta source and its zero count (Q7-Q12)

- **Statements:** Q7-Q9 (count 0): that every admissible II-beta/II-beta source point lies on the moving
  degree-612 curve S, i.e. the exceptional pencils, zero nodes, rank <= 2, later pivots, coincidences and opening
  lines are finite and excluded, and the first-pivot factorization holds. Q10-Q12 (count 1): the 88 infinite-scale
  contributions, the 64-contribution origin group, and the round-10 places not recomputed by check B.
- **Sources:** `bb/README.md` (II-beta sections), `bb/first-pivot-proof.md`, `round3.md` (component list),
  `round4.md` (Global sizes, ordinary II-beta), the scripts listed under Q7-Q8; `bb/round7/`, `bb/round8/`,
  `bb/round10/`.
- **What an independent check does:** B1 (Q7-Q9): (i) read the logic as a cover of the II-beta parameter space
  (charts, pivots, guards) and confirm that every physical point is either on S or in a listed finite set that is
  excluded; (ii) rerun all scripts (output vs. `checks.log`, `pivot-checks.log`, `round3.log`); (iii) recompute the
  decisive eliminations with own code: the forced orders and the degree-612 residual on k = 2X+3, the rank-two
  projections (factor degrees 1, 1, 2, 2, 3, 79, 133), the zero-node bases (21, 52), and the exceptional-pencil
  norms (k = 5/6: 54; k = 3/2: 126, 1, 6, 1; quadratic field: (264,1), (2,3), (6,7), (12,7), (14,19)). B2 (Q10-Q12):
  exact Newton-Puiseux expansions over the relevant number fields for the infinite-scale arcs, the degree-16 origin
  group and the groups oneX1, zeroX1, zeroX5 and the 12-branch scale-zero part, with v(tau) and v(h).
- **Effort:** B1: ChatGPT's scripts each ran in seconds to about 2 minutes (peak < 1 GB); the quadratic-field
  relative resultant of bidegree (64,57) by integer-grid interpolation is probably the largest (its run time is not
  recorded in the logs I read); plan it for the workstation. B2: workstation, a few core-hours. Two independent checkers
  for B1 (count 0), one for B2.

### Task C. I-alpha, I-beta and II-alpha source inputs (Q13-Q17)

- **Statements:** Q13 (I-alpha normalization and guards, count 0), Q14 (round-3 critical fibres, sections, global
  scale c = U/V on the I-alpha source, count 0 exact), Q15 (round-5 pole bound 20,898, count 1), Q16 (round-6 global
  bound 9 p0, count 1), Q17 (C_D != 0 at every physical I-beta / II-alpha source, count 1).
- **Sources:** `bb/README.md` "I-alpha"; `round3.md` (last two sections); `bb/round3_singular_ia.py`,
  `round3_node_sections.py`, `round3_scale.py`; `round5.md`; `bb/round6/README.md`, `critical.py`,
  `discriminant.cpp`, `split.cpp`, `orbits.py`.
- **What an independent check does:** re-derive Q13, Q15, Q16 by hand (short). For Q14 compute exactly over Q the
  resultants Res_T(C, C_T), Res_T(C, C_D) of the (36,18) curve, factor them, and at a simple place of each large
  factor verify the unique node, scale(s) and unit trace (own code; `o14_round5_b` has a modular version to start
  from). For Q17 recompute Res_D(C, C_D) (degree 9,305) exactly with own code (CRT with a proved coefficient
  bound), factor it, and redo the classification of its 17 factors.
- **Effort:** Q13, Q15, Q16: hand, laptop, an hour or two. Q14: laptop or workstation (bidegree (36,18); the resultants have D-degree at
  most 1,260). Q17: workstation (degree 9,305 by CRT; ChatGPT's run time not recorded in what I read). Two checkers for Q13-Q14, one for Q15-Q17; Q13-Q14 and Q15-Q17 can be one job each.

### Task D. Branch 2 and A2 inputs checked once or never (Q18-Q22)

- **Statements:** Q18 (branch-2 one-end exclusions, count 0), Q19 (characteristic-zero lower bounds of the 1,261
  and the rank-loss orbit, count 1), Q20 (necessity of the two prefix polynomials and the join row, count 1),
  Q21 (A2 hyperplane degree <= 125, count 0), Q22 (A2 finite fibres and moving degree 40, count 1).
- **Sources:** `interior/end_checks/README.md` and its scripts (Q18, Q20); `interior/last_pair/README.md` A1 and A2
  sections, `rank_locus.py`, `a2_hyper.py` (Q19, Q21, Q22).
- **What an independent check does:** Q18: reuse the chart decompositions confirmed in FINDINGS 234 and redo, with
  own code, the branch-2 test on every orbit and slice (repeated scale, eight opposite prefixes), plus the three
  branch-2 specific exclusions (I-beta F2 degree-345 and degree-15 factors; II-alpha F2 / II-beta F4 compact curves).
  Q19: exact local computations at the 16 bases and k = infinity (lower bounds, not only modular values), and the
  degree-48 orbit over Q. Q20: hand. Q21: either re-derive the 175 - 30 - 20 argument and recompute the exact kernel
  chains at w = 0, 1 (`a2_hyper.py`, 350-row integer matrices), or redo the round-4 (a), (b) reconstructions with the
  bound 175 (as `o14_a2_quartic_b2` did for (c)); the second route removes the dependence. Q22: one more exact
  computation (two 126 x 126 determinants, or local multiplicities over Q(w)).
- **Effort:** Q18 and Q19: workstation, hours each. Q20: hand. Q21: hand + minutes (route 1) or workstation hours
  (route 2, with more interpolation nodes than `o14_round4_b` used). Q22: workstation, under an hour. Two checkers for Q18 and
  Q21, one for the rest.

### Task E. Branch 1: the exact Groebner step and the orbit exclusions (Q23-Q24)

- **Statements:** Q23 (G is a Groebner basis of J over Q, i.e. dim Q[x]/I' <= 510, count 0 as an exact
  computation), Q24 (the e-orbits fail all eight opening tests, count 1).
- **Sources:** `realization/one_more/order14_24_branches/NOTES.md` (exact chain, item 1; item 5), `b1/` files
  (`b1_homog_Ip_GB_rec.txt`, `b1_polys.txt`, `R1_Q.txt`, `b1_e.txt`).
- **What an independent check does:** Q23: prove G subset of J and that G is a Groebner basis over Q with software
  other than Singular if possible (for example an exact Buchberger-criterion test, or explicit cofactors for the 96
  elements of Gr in terms of W, D, E, R1); `o14_branch1_a` Sec. (b) item 4 explains why a modular Hilbert-function
  bound cannot replace this. Q24: rerun the eight opening tests at further degree-one places with own code (a third
  implementation).
- **Effort:** Q23: workstation; the author's two Singular runs took about 31 core-hours (`std` over Q 29.4 h,
  `reduce` 4,193 s; dehomogenization peaked at 3.2 GB); another system may be faster or slower; cap memory at 32 GB. Q24: laptop, minutes. One
  checker each.

## 4. Suspicious, inconsistent or stale statements

1. **FINDINGS 231** lists "the one-end exclusions of `interior/end_checks/` (checks running)" as quoted. The checks
   that ran (FINDINGS 234) cover the branch-3 (A2) certificates only. The branch-2 certificates in the same folder use
   a different test (repeated scale and the eight prefixes) and have only been rerun (`o14_branch2_a`, D1). Q18.
2. **"Checked twice" for the round-6 pole bound.** `cgpt_o14_round10_a` (Quoted inputs) and FINDINGS 240 call the
   round-6 adjugate argument "checked twice (FINDINGS 229)". `cgpt_o14_round6_b` states it did not check the
   pole-bound arguments. The local bound p_tau <= 3r was re-derived again in `cgpt_o14_round10_b`, so for II-beta it
   is checked twice; the global 9 p0 degree argument for I-beta and II-alpha (Q16) and the C_D != 0 argument (Q17) are
   checked once.
3. **Round 3 for I-alpha** (Q14) is quoted in FINDINGS 213 and 230, and `o14_ialpha_pairs_a` notes that the
   sentence in `round3.md` ("On every surviving I-alpha/II-beta point ...") is narrower than its use for every
   opposite state. The verifier was read for this purpose but its exact computations were never redone; only
   `o14_round5_b` gives modular support.
4. **A2 degree bound** (Q21): both round-4 checks quote d_f, d_g <= 125, while `o14_a2_quartic_b2` avoided it and
   used 175. If the true bound were larger than 125, the interpolation node counts and full-degree tests of FINDINGS
   215 (a), (b) would need to be redone; no reason to suspect this was found (125 is attained modulo two primes).
5. **Branch 2 local orders** (Q19): `o14_branch2_b` confirms the 1,261 orders modulo two primes. A modular local
   order is an upper bound for the characteristic-zero order (points can only merge under reduction), while the
   exclusion needs lower bounds; these come only from ChatGPT's exact computations, rerun once.
6. **Stale text in the sources** (no effect on the logic, but a reader of the quoted documents is misled):
   `bb/first-pivot-proof.md` says "Exclusion of every isolated candidate is still open" and `round4.md` says "None
   of the seven full pairs has an emptiness certificate" (both superseded by rounds 5-10); N5 Sec. 6 and LC
   item 16 still give the P4 exclusion as the two-prime computation (now FINDINGS 235); `o14_casesplit_a` Sec. 4 lists the three I-alpha pairs and
   the A2 chart reduction as unchecked (now FINDINGS 230, 234).
7. **README Section 5 bridge computations** are checked once by computation (`order14_24_a`) and once by reading
   (`o14_casesplit_b` item 7). Counted as twice in Section 1 above; a stricter count would put them at one.
8. **Known corrections already recorded elsewhere** (listed so that a checker does not rediscover them): README
   Sec. 7 determinant -(r+1)/5760 (`o14_casesplit_a` correction 1); README Sec. 8 I-beta F2 minor "F, J^2 q" and the
   II-alpha valuation-two rows (`o14_section8_b` corrections 1, 2); bb/README pure-direction rows 4-6
   (`o14_bb_inputs_a` remark 1; the current bb/README text already uses rows 4, 5, 6).
9. No circular dependency was found: the opening-level inputs (Q1-Q6) do not use the case split, and the B-B and
   A-A exclusions do not feed back into them. The one ordering issue (N5 Sec. 5 needs z <= 11 at every end before
   dim U_6(10) = 4) was repaired in LC item 14 and should be checked again in Task A.
