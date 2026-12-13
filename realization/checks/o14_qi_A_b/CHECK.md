# Check: N3 Lemmas 1 and 2 (test B for a type-B right end against a gamma left end)

Date: 2026-12-13. One AI agent (inventory `../o14_quoted_inputs/INVENTORY.md`, item Q3, part testB of Task A).
Independent of `../o14_qi_A_a/` (not read). Details, proofs and reproduction: `NOTES.md`.
Labels: [P] proved here by hand; [X] exact over Q; [M] over finite fields (evidence); [N] numerical; [Q] quoted
(location given); [R] read or rerun of someone else's code.

## Verdicts

| # | statement | verdict |
|---|---|---|
| 1 | [N3] Sec. 2 Lemma 1: for a right end with z' = 10 and type B, the double node x~ of the block S = 13..15 is a root of q(y) = det[(t-y)u1, (t-y)u2, Ju1, Ju2, K] in U_7(12) | **correct [P]** (NOTES 5). New [P]: the simple node z~ is also a root, so q = 0 or q = kappa (y-x~)(y-z~), kappa != 0, exact degree 2 |
| 2 | [N3] Sec. 2 Lemma 2 (i), (ii) at y = x~ | **correct [P]** (NOTES 6). Stronger [P]: every nontrivial relation has u_s != 0; (i) holds for every relation at x~, without "kernel a line" and without u_s, u_p != 0; (ii) holds in the joint form rank(Ju1, Ju2, u_s, K, Ju_s) <= 3 when x~ != z~; three equal nodes force a kernel of dimension >= 2, so Lemma 2's hypothesis excludes them. [N3]'s proof of (i) is correct but loosely worded ("u* = G = w"; the remark Ju* != 0 is not needed) |
| 3 | B-block facts used | (L1) dim U_6(12) = 2, dim U_7(12) = 5, dim U_7(15) = 2, K in U_7(15), K'(0) = 1; (L2) Piv F_7 in {2..12} at the left (columns of U_7(12) unique); (B1) Z = 0 on S; (B2) A_S^2 = 0 = [C_S, A_S]; (B3) A_S != 0; (B4) rank A_S = 1 and nodes (x~, x~, z~) or all equal. All [P] in NOTES 3-4 from [SP], [O16E] Sec. 3 (Piv F'_6 = 2..8), [README] Sec. 1 dimension formulas, and the right end's z' = 10 and type B. The left end's state is not used; for a gamma left end only z <= 12 is needed (P4: 11, Gb: 10, from Q1 [Q]) |
| 4 | Are they in README Secs. 5, 9 (checked twice)? | **Yes for all of (L1)-(B4), in README Secs. 1, 2 and 5** (NOTES 7); Sec. 9 is not needed. The README proofs are written for non-gamma ends but use only the right end's z' = 10 and type B and the cut dimensions; I checked each step for a gamma left end. Two caveats: README Sec. 1's "for s >= 10, T_7(s) equals its polynomial image" assumes z = 10 at the left (for P4, z = 11, it holds for s >= 11, enough); README Sec. 5's exclusion of three equal nodes uses B-B rigidity and does not transfer, but is not needed |
| 5 | N3 Sec. 1 and N2 facts behind the lemmas | [N2] Lemma 1 (Zx = 0 under (S)) is used only in reflected form at the right end, with its z' = 10 (B1); [N2] Lemma 2 = (B2), correct; [N2] Sec. 2 "type B gives Z = 0 on the block" is proved here from the right end's two rows alone (B1), so the left end's columns are not needed; [N3] Sec. 1 "A != 0 on Q" has the gap noted in [N5] (needs dim(V+JV+tV) = 5); the replacement [N5] Sec. 8 = (B3) is correct. [N5] Sec. 6 "they use only z' = 10 and Section 8" is incomplete (also type B, [N2] Lemma 2, the cut dimensions, Piv F_7 in {2..12} at the left), not wrong |
| 6 | Implemented test vs. the lemmas (`order14_proof5/ends.py` testB, `order14_gamma_p4/p4lib.py` testB, `cgpt/order14-24/bb/gb/check.py` part B) | **In the branch that decided P4 and Gb (kernel a line, u_s, u_p independent) all three test exactly Lemma 2 (i) at every root of q. [P, by reading]** Elsewhere they test a weaker or equal necessary condition: parallel branch only w = u1, u2 (ends, p4lib); EXAMINE cases undecided; y = infinity tested in addition; check.py stops (assertion) outside the independent branch. No branch can reject a genuine type-B right end. Sound |
| 7 | Controls on genuine halves [M] (`code/controls.py`, `logs/controls_*.txt`, `logs/summary.txt`) | **4,285 genuine type-B halves** over F_q, 21 primes 19..107, all four states (I alpha 1,140, I beta 1,067, II alpha 1,072, II beta 1,006), built by `../order14_lower_closed/halves.py` (read-only), all dimensions recomputed with own code. At every half: the row model (left column <-> row of the reflected right half) holds; (L1)-(B4) hold; pi has rank 3 with kernel of dimension 2 containing K; **Lemma 1 holds; q has exactly the two roots 1-x', 1-z'**; at x~ the kernel is a line; u_s != 0 always; (i) holds for every relation (16,869 relations tested); in 4,236 halves u_s, u_p are independent and (i) holds; in 49 halves u_p = 0 (then K/(t-x~) is in U, checked; only at q = 53, 71, 89, 101, 107, where K/t has roots in F_q). No parallel case, no kernel of dimension > 1, no three equal nodes occurred. Transcribed ends/p4lib testB: never rejects (4,237 recognized, 48 EXAMINE + fail, never all-fail); check.py logic: never 'excluded' (49 would stop at its assertion) |
| 8 | Negative controls [M] | (a) q has no root other than the two node values (all 4,285); (b) at the simple-node root z~ the Lemma 2 condition fails in 4,233 of 4,285 halves (holds in 52), so the condition discriminates; (c) 85 built halves with U'_5(11) != 0: 83 still have a B-type block (Z = 0 on S; positive controls of the proofs, recognized), the 2 whose block has [C,A] != 0 are **rejected** by testB at both roots and 'excluded' by the check.py logic; (d) Gb at check.py's place (`code/gbplace.py`, `logs/gbplace.txt`): own q(y) = -231832y^2 + 463124y - 376810, identical to `check.log`, irreducible mod 1000039; at its root in F_{p^2}: kernel a line, independent, rank(u_p, Ju_s, K, Ju_p, tu_p) = 5, **test B fails**, as check.py states |
| 9 | Planted abstract configurations [M] (`code/abstract.py`, `logs/abstract.txt`) | 200 trials each over F_101: B-block with x~ != z~: q(x~) = q(z~) = 0, kernel a line, (i) for every relation, joint (ii) whenever a parallel relation occurs; planted parallel relations: joint (ii) holds (199 of 199); three equal nodes: kernel dimension >= 2 always, and joint (ii) can fail (4 cases), so (d) of NOTES 6 is needed; block with [C,A] != 0 (B2 violated): q(x~) != 0 in 199 of 200 |

## Problems found (severity)

- **None affecting FINDINGS 235 or 239.** The lemmas are correct, and the implemented tests are exactly Lemma 2 (i)
  in the only branch that P4 and Gb reached.
- Minor (wording): [N3]'s proof of Lemma 2 (i) is terse and its remark "Ju* != 0, since otherwise u* = G = w" is
  not justified as stated (if pi(U) = <G, F>, w is not determined by u*) and is not needed; NOTES 6 (c) gives a
  complete proof.
- Minor (documentation): [N5] Sec. 6 lists too few inputs for testB (item 5). The P4 notes (Sec. 3.3) describe the
  28 control halves as "u_s or u_p = 0"; u_s = 0 is impossible (NOTES 6 (a)); in my controls every such case is
  u_p = 0, i.e. K/(t - x~) in U with x~ a root of K/t (they occur only at primes where K/t has roots in F_q).
- Minor (text of `cgpt/order14-24/bb/gb/README.md`): "The minor on powers 1 through 5 ... is coprime to the
  quadratic"; check.py takes the gcd over all 5-column minors until it is 1. Same conclusion.
- Possible strengthening (not needed): (i) could be applied in the EXAMINE case "kernel dimension > 1", and
  "q has degree exactly 2 or vanishes" is an extra necessary condition for a type-B right end.

## Quoted, not checked here

Q1 (reduction of a gamma end to P4, Gb; gives z <= 12 at the left) [Q, inventory Q1]; the list of right ends and
the necessity of testA and testP (rest of Q3); [README] Sec. 1 dimension formulas [Q, checked twice; their proof
read]; [O16E] Sec. 3 (Piv F_6 = 2..8) [Q, checked twice]; h = 0 and d_5, d_6, d_7 = 5, 7, 9 [Q, checked twice].
The transfer of check.py's verdicts from its place to characteristic zero was not checked.

## Commit?

Yes: CHECK.md, NOTES.md, code/, logs/ (small text files only).
