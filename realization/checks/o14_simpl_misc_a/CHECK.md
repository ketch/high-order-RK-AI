# Check A: remaining simplifications of the order-14 / 24-stage exclusion proof

Date: 2026-12-14. One independent checker (AI agent); not peer reviewed. Check B was not read.
Claims from `cgpt/order14-24/simplifications/README.md`, sections "IIβ with IIβ", "Direct invertibility of the
derivative pairing", "Organization". Derivations and the tables behind each verdict: `NOTES.md`. Programs: `code/`
(own code only; nothing in `cgpt/` run or imported), outputs: `logs/`. Labels as in NOTES.md.

## Verdicts

| # | claim | verdict | how |
|---|---|---|---|
| 1 | IIβ/IIβ: deg tau <= 3*4883 + 108 = 14757; lower count 13829 + (419+48) + 64 + 397 = 14757, 397 = 88 + 309 | **correct** | [X] sum b = -4883, sum p = 108 re-added (Newton part from the 78 raw branch lines); [X] the 397 recomputed from the round-10 log: 28 lines with positive trace order, each with v(c) != 0, matched one to one with the 21 non-origin rows of round 8 (309) and the 7 infinite-scale groups of round 7 (88), nothing left over; the three groupings 13829+555+373, 13829+691+237 and 13829+467+64+397 are the same count; [P, X, M] no zero counted twice (scale sign, base fibres, D-orders; round-7 scale-zero supports coprime to (k-1)(6k^2-15k+10), exactly or modulo 1000003 with lifting by residues); [P, Q] generic nonvanishing of tau and h covered; [Q] every term traced to data checked twice (FINDINGS 232, 237, 240, 246) |
| 1' | "the identification of 4,883 ordinary poles is an optional control" | **correct** | [P] the upper bound uses only inequality (1) and sum v(h) = 0 |
| 2 | Direct invertibility of the derivative pairing | **correct** [P] | every step re-derived; all identities checked symbolically [X] (including B(ta',g) = B(a',g) - B(a,tg') - B(a,g), B(ta',Jg) = B(a,(1-t)g - Jg) = B(ta,g) - B(Ja,g), the node identities, kappa = 1/56); "by reflection suppose a'(0) = 0" is legitimate: singularity gives a'(0) d'(0) = 0, and all inputs are symmetric in the two ends |
| 2' | what it replaces | the Cauchy-determinant deduction of invertibility in README Section 9 ("The two projective stage-nine rows determine ..."), which needed nonzero endpoint derivatives, distinct nodes and 1 - lam - mu != 0; that argument **had been checked twice** (`o14_casesplit_a` 9.6-9.7, `o14_casesplit_b` item 21, FINDINGS 231; algebra again in FINDINGS 236). The endpoint-derivative lemma itself remains needed where used separately (e.g. z = F/H, w = (E-F)/H) |
| 3a | Branch 1 directly from the exact membership certificate, omitting the degree-5418 projection | **correct, with a caveat** | [P] the exclusion chain (Section 8 equations, m != 0, R1 in <D_Y(X), Delta>, e^2 m^6 in I', e-orbit exclusions) does not use H(b). Caveat: e^2 m^6 in I' needs <Gr> in I', proved either by Singular's std over Q (FINDINGS 208, run once) or by the properness proof of FINDINGS 245/249, which uses u_b = H(b) itself (degree bound 5418, leading coefficient nonzero mod p). So the projection disappears only from ChatGPT's Section 8 role (finiteness, 2810, 2608, 26,080) |
| 3b | Independent central columns imply w(1-w) != 0, so the endpoint proof for the double-quartic ideal is unnecessary | **correct** [P, X] | at w = 0 the four columns (3) have zero linear coefficient while K, which they would have to span (dim T_7(13) = 4), has K'(0) = 1; reflected, w != 1. Already stated in README Section 6. Only the double-quartic endpoint section becomes unnecessary; the endpoint orders w^240, w^833 (w-1)^833 of the other two A2 combinations must stay |
| 3c | corrected order of the gamma reduction; shorter d_4 = 4 case | **stated in NOTES 3(c)** | corrected order: Phase 1 at each end with own data only gives z, z' <= 11; Phase 2 then uses the other end. `o14_qi_A_b` checked only test B (N3 Lemmas 1-2): consistent with the corrected order where it touches it (uses only z' = 10 and z <= 12 from Q1, notes the circularity does not arise) but **did not examine the order or the d_4 = 4 case**. The order is confirmed by two agents (order14_lower_closed item 14, o14_qi_A_a); the shorter d_4 = 4 route by one (o14_qi_A_a) |

## Errors or gaps found

- None in the three claims. No number is wrong.
- Gap in the README's own replay (minor): `simplifications/check.py` sums positive counts of the round-10 log without
  identifying the groups or checking v(c) != 0; the identification is supplied here (NOTES 1.2-1.4).
- 3(a) wording: "omitting the preliminary degree-5418 projection" should say that the Singular-free proof of the
  certificate (FINDINGS 245, 249) uses the same resultant as u_b; otherwise the write-up depends on Singular's std
  over Q.
- 3(c): the shorter d_4 = 4 route has one check only.
- Optional further shortening (NOTES 2, remark) [P, X]: a plane U = <t^(m-1), t^m> already contradicts the four-column
  independence behind the annihilator identity (J t^(m-1) is in U), so the stage-column consecutive-monomial argument is
  not needed either.

## Quoted, not rechecked here

The local orders and multiplicities of every group (FINDINGS 232, 237, 240, 246, each checked twice); the round-10
divisor rules and adjugate estimate; README Sections 1, 5, 6, 9 (checked twice); the branch-1 certificate and its
two proofs (FINDINGS 208, 245, 249); o14_qi_A_a's derivations.

## Commit?

Yes: NOTES.md, CHECK.md, code/, logs/ (small text files). No workstation jobs were run.
