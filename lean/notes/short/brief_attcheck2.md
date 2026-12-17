# Brief: independent statement check, attainment round 2 (orders 10 and 9)

First read `lean/notes/short/ATTAIN_PLAN.md`, `lean/notes/short/CHECK-attain-def.md`, `lean/notes/short/CHECK-attain-round1.md`
(round 1, same kind of check) and the attainment sections of `lean/notes/short/STATE.md`. You write
`lean/notes/short/CHECK-attain-round2.md` and one script `lean/notes/short/attain/check_spec_entries2.py`. Do not edit any
other file. Do not stage or commit. You check statements; you do not write proofs. Two agents are still proving
(`Main10.lean`, `Main9.lean`); their statements are frozen.

## Items

1. **Order 10 entries.** `lean/RKShort/Attain/Spec10.lean` (`stepAlpha`, `stepBeta`, `stepEntry`, `stepanov10A`,
   `stepanov10b`). Check every entry against `data/stepanov15_order10.txt` independently of the project's generator
   (`attain/gen_spec.py`) and converters: your own parser of the Lean source; the file's row order (15 rows c, 15 rows b,
   then the strict lower part of A row by row; see Stepanov's paper `literature/stepanov-2025.pdf`, Sec. 5, and
   `figures/structure/rkstruct.py` `read_file`); the basis (1, √3, √7, √21, α, β, √7α, √7β) with α, β = √((7 ± 2√7)/21)
   as in the paper. Check numerically (50 digits) that the real tableau has c = A𝟙 against the file's c rows, and a
   sample of order conditions through order 10 (e.g. all bushy and tall trees and some others), plus one that fails at
   order 11.
2. **Order 9 entries.** `lean/RKShort/Attain/Spec9.lean` (`moeniusPoly`, `moeniusF`, `moeniusP0`, `moeniusP1`,
   `moenius9A θ y`, `moenius9b θ y`): every coefficient against `data/moenius13_order9_tower.json` (`tower.F`, `P0`, `P1`,
   `uv`, `system.fixed`; coordinates not listed are 0; the convention `y² − P1 y − P0` of the JSON), with your own
   parser. Numerically, at the real point of `Point9Statement` (θ ∈ [473/2500, 1893/10000], y the larger root):
   row sums, a sample of order conditions through order 9, compare with `data/moenius13_order9_16_embeddings.json`
   (embedding 4), and count the real points (16 expected).
3. **Targets.** `stepanov10Statement`, `Least10Statement`, `Order9Statement`, `Point9Statement`, `Least9Statement`: they
   say what `ATTAIN_PLAN.md` says; anything that makes them easier or vacuous (e.g. a hypothesis no real point
   satisfies; `Point9Statement`'s "larger root" condition `P1 θ < 2 y`).
4. **Order 9 route.** `Main9.lean` reuses the earlier `RKBound/Witness` development (commit 5a74e44): read
   `lean/RKBound/Witness/*.lean` enough to say whether its tower, polynomials and data are the JSON's, and whether
   `Order9Statement` can follow from it as planned.
5. **Negative controls.** Perturb one entry of each tableau (several choices) and show numerically or exactly that an
   order condition fails; for order 10 you may use `realization/checks/tools/spancheck/spancheck.py` on a perturbed copy
   of `lean/notes/short/attain/stepanov.txt` (`--perturb i j delta`).

When the two proof agents have finished (the supervisor will tell you, or check that `Main10.lean` and `Main9.lean` have
no `sorry`), compile scratch files in your copy that `#print axioms` `least10`, `stepanov10_order`, `least9`, `order9`,
`point9`, after `rsync` of the current `lean/RKShort/Attain/` files into it. Do not wait idle for them: finish items
1–5 first and report; the supervisor may resume you for the axioms.

Workstation (scratch compiles only): copy `~/rk_short_chk2`; `ssh -o BatchMode=yes <user>@<workstation>
'~/dh_lean/bin/check.sh ~/rk_short_chk2 Scratch.lean <cores>'`. Never build Lean on the laptop; laptop Python only for
quick checks (under a minute, under 1 GB; run heavier numerics on the workstation, single-threaded).

Write `CHECK-attain-round2.md`: a verdict per item, the comparisons you ran, any problem with a concrete example.
Final message under 200 words.
