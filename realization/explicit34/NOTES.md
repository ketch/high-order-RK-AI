# Order 34 (and order 33 with fewer stages): second parts at e = 14, 15 with one element left (l2 = 1)

**Status: Checked twice (checks/explicit34_a, checks/explicit34_b); corrections applied 2026-12-12. Exact nearby methods:
FINDINGS 219 (cgpt/exact33-34).** Corrections are marked with their source: A-n = correction n of
`../checks/explicit34_a/CHECK.md` (Sec. 5), B-n = correction n of `../checks/explicit34_b/CHECK.md` ("Numbered corrections").

Date: 2026-12-11. One agent, reporting to the realization supervisor.
Labels: [P] proved; [X] exact; [I] interval (ball arithmetic); [N] numerical; [H] heuristic; [Q] quoted (file, section).
Defect scales (A-1). "Forest scale": the measure of `../checks/tools/forest_random.py`, a defect divided by the largest
term |b_i v_i| of its sum. "d(t)": the normalized defect d(t) = gamma(t) b.Phi(t) - 1 of FINDINGS 193 and 203 (gamma(t)
the density of the rooted tree t, Phi(t) its stage vector). The series test (`series_test_dps.py`) has its own scale.
Because the terms of these tableaux cancel strongly, the largest d(t) through order 34 is about 24 orders of magnitude
larger than the largest forest figure (2.5e-24 vs 1.3e-48 for zero 1, 4.1e-20 vs 5.3e-45 for zero 59).
Notation as in `../recipe_enum/NOTES.md` (R) and `../explicit33/NOTES.md` (E33): order p = K + e + 3; total = X1 + K + R0;
K: front of the first part (dense order K+1); e: front of the second part; X1: stages of the first part before its w1
marks; I = K - w1: chain length; R0: stages of the second part before the chain; w2 = u_e, l2 = u_(e-1) before the chain.
Words (letters of the second part above the 15-stage opening) as in `../moderate/explicit13/redo.jl`, `redup.jl`:
T, E, P for the levels 11, 12, ..; last letter t or p (l2 = 0) or q, u (l2 = 1, one top stage fewer).

## Summary (state 2026-12-12, 05:00 workstation time)

1. **Order 34 with 131 stages [N]** (no order-34 method was stored before; `search/solutions/s143_p34_dense18_1.txt` (removed 2026-12-12; see realization/cleanup/METHODS.md),
   from another session, has 143). Recipe 131 = 69 + 17 + 45: first part K = 17 (`k17T1` = `pf17_8z.json` of E33, the
   tight K = 17 point from the 47-stage order-20 seed `s20_47_a`; X1 = 69, w1 = 7, I = 10), second part TEPt (e = 14,
   R0 = 45) with a chain of length 10 (never used before; `redup.jl` and `popup2.jl` handle it unchanged). Two tableaux
   from two clusters of zeros (`methods/erk34_131_B34a_1d.txt` (removed 2026-12-12; kept copy `search/solutions/s131_p34_exactB34a_1.txt`; see realization/cleanup/METHODS.md), `erk34_131_B34a_59d.txt` (removed 2026-12-12; kept copy `search/solutions/s131_p34_exactB34a_59.txt`; see realization/cleanup/METHODS.md), 110 significant digits
   written; see A-3 below for tiny entries):

| file | forest test (seed 4711, 140 digits), forest scale: through 34 / at 35 | series test (160 digits), systems 1-3, series scale: through 34 / at 35 | d(t) (check A, Arb, sampled trees [I]): through 34 / order 35, smallest of 1002 trees | max a, max b |
|---|---|---|---|---|
| `search/solutions/s131_p34_exactB34a_1.txt` | 1.3e-48 / 5.2e-13 | 6.2e-40, 3.8e-40, 3.6e-28 / 0.1, 1.4, 3.1e4 | 2.5e-24 (order 34) / 1.1e-17 | 2.3e30, 1.1e7 |
| `search/solutions/s131_p34_exactB34a_59.txt` | 5.3e-45 / 4.2e-14 | 7.4e-35, 6.2e-35, 3.4e-24 / 0.8, 2.3, 2.8e5 | 4.1e-20 (order 31) / 3.7e-16 | 9.0e28, 2.0e5 |

   - **Scale of the defects (A-1, A-4).** The figures 1e-45..1e-49 are on the forest scale. On the d(t) scale the
     largest defects found through order 34 are 2.5e-24 (zero 1) and 4.1e-20 (zero 59) [I for the sampled trees and
     the stored decimals; check A Sec. 2]; check B's own tree test (488 trees per tableau) gives 8.1e-29 and 1.0e-23
     [N]. For comparison, the checked order-33 method of FINDINGS 203 has 4.3e-50 and the order-32 method 4e-76 on
     this scale [Q, A-1], so these two tableaux are about 26 to 56 orders of magnitude less accurate on the d(t)
     scale; **B34a_59 is the weaker file**. On the d(t) scale the gap between order 34 and order 35 among the
     sampled trees is only about 7 orders of magnitude (zero 1) and 4 (zero 59); the bush defects differ by 39 (about 1e-55 at order 34, 1e-16 at
     order 35). The meaningful separation is the implied relative coefficient error (check A Sec. 3.2) [N]: the
     defects through order 34 correspond to a coefficient error of about 1e-83 (median), while the order-35 bush
     defect would need about 6e-46 (zero 1) or 8e-47 (zero 59) to vanish. The order-35 failure is [I] for the stored
     decimals and for every tableau within relative 1e-109 of them (check A Sec. 3.1); "order 34 holds" is [N] for
     the stored decimals (A-4). For the exact methods near them see the last bullet.
   - **Newton (B-1).** `hpr.jl` is a chord iteration: it applies the pseudo-inverse of a double-precision Jacobian
     (recomputed at iterations 1, 6, 11, 16) to BigFloat residuals. Its residuals (4.8e-15, 5.6e-61, 5.9e-102 at
     iterations 1, 5, 9 for zero 1; 1.3e-14, 9.8e-61, 1.3e-104 for zero 59) show fast **linear** convergence with
     ratio about 1e-11 per iteration, not quadratic convergence as first written here [X, from the logs and the
     code]. Newton's method with the exact Jacobian (1200-bit, check B `newton_check.jl`) converges quadratically
     (zero 1: 4.9e-15, 5.3e-29, 3.4e-52, 1.6e-100, 2.6e-195), and the 20 equations have full rank 20 at both zeros
     (smallest scaled singular values 1.2e-5 and 6.9e-5): **the zeros are regular** [N].
   - **Precision and the seed (B-2, A-2).** The defects are larger than those of the order-32/33 methods because the
     seed `s20_47_a` is stored with 80 digits [N; confirmed by check B's rebuild with a 110-digit seed, Section
     "Rebuild with a 110-digit seed" below]. Its own defects are 2.5e-74 (order 2) to 3.0e-68 (order 17) at orders
     2-20 on the forest scale (`logs/forest_s47seed.log`; first written here as 1e-68..1e-70, B-2), and on the d(t)
     scale at most 2.3e-63 through order 14 and up to 8.8e-61 at orders 15-20 (check A Sec. 3.3) [I]. How the seed
     error is magnified is not explained [H]: the factor from seed defect to method defect (forest scale) is about
     1e20 for zero 1 (max|a| 2.3e30) and about 1e23 for zero 59 (max|a| only 9.0e28), and it is the same with the
     110-digit seed, so the seed error propagates with a fixed factor that is not the size of the coefficients (B-2);
     the checked 122-stage order-33 method has larger coefficients (max|a| 5.6e34) and still reaches 1e-51 on the
     d(t) scale (check A Sec. 3.3).
   - **Digits and tiny entries (A-3).** "110 digits" means 110 significant digits (trailing zeros dropped). About
     1045 entries per file are below 1e-60 in absolute value, down to about 1e-316 (in zero 1, 67 of them are b_i).
     They are numerically zero [N]: setting every entry below 1e-60 to zero leaves every stage used and changes each
     sampled d(t) by at most 2.8e-83 (check A Sec. 1). Printing them as 0 would be cleaner; the files are left as
     written.
   - **Embedding of the first part (A-5).** Stages 1-47 are the seed `s20_47_a` scaled by the join factor a (the
     first entry of "marks" in the zero): rows 1-47 equal a times the seed rows to about 2.6e-110 relative, with
     a = 0.48548038 (zero 1) and 0.48368683 (zero 59) [X on the stored decimals; check B Sec. 2 and a laptop check of
     this agent]. So the nodes of stages 1-47 are a times the seed nodes, and rows 1-47 already differ between the two
     files. Stage 48 has node a (the seed's endpoint); stages 49-69 are the 21 stages of `k17T1` (X1 = 47 + 1 + 21 =
     69); stages 70-76 the w1 = 7 marks; stages 77-131 the second part (R0 = 45 stages, then the chain of I = 10
     stages) [Q, check B Sec. 2].
   - **Exact nearby methods (FINDINGS 219).** Since this note was written, ChatGPT proved (`cgpt/exact33-34/`,
     Krawczyk test in ball arithmetic; checked twice) that each of the two tableaux has a nearby explicit tableau with
     real algebraic coefficients of classical order exactly 34 [P, Q: FINDINGS 219]; 150-digit files
     `search/solutions/s131_p34_exactB34a_1.txt`, `s131_p34_exactB34a_59.txt`, differing from the stored decimals by
     less than 1e-65 times max(1, |x|). So 131 is now the least known number of stages of an exact explicit method of
     order 34 (was 143).
2. **Below 131: no zero found [N]** (heading reworded, B-5). New program `redoe.jl` (`redo.jl` + the four-node
   letter E of `redue.jl`) for TEPEq (e = 15, l2 = 1; 127 stages with `k16T1`), and searches with the existing `redue.jl` (TEPEt, 128) and `redo.jl` (TEPu,
   e = 14, l2 = 1: 130 with K = 17 at order 34, 121 with K = 16 at order 33). All stall at the top level (Section
   "Searches" below): TEPEt at W_3 (best 2e-4), TEPEq at "N and T(m-1)" (best 2e-8 after 8 h); TEPu (130 stages):
   groups 1-3 solved and kept many times, groups 1-4 twice; group 5 never (best 2e-3); the reason is not known
   (wording of check B, B-4; this replaces "solved a few times, but always at points where the rank test fails",
   which the search counters contradict). No zero of any l2 = 1 second part has ever been found in this project
   (also TEq, E13), so these programs have no positive control; nothing is excluded.
3. **TEPu chain** (l2 = 1, e = 14): with the marks of `k16T1` only degenerate chain zeros were found; with the marks
   of `k17T1` a regular chain zero exists (rank 6 of 6, refined to 1e-69) next to degenerate ones with four equal
   chain nodes [N].
4. A second K = 17 first part, `k17S`, from the 110-digit seed `s39_p18` (no equations at all for this structure;
   tree test through order 16: 2.4e-71, 1.3e-81) for a 131-stage method with more digits: its second-part search
   (B34s, two cores, up to 6 h) found no zero (last group best 5e-3).

## 0. Plan and candidate recipes [H, Q]

Counted recipes at order 34 (R, `logs/enum2_all.log`, lines after "order 34"), with the K = 16 first part `k16T1` of E33
(X1 = 61, w1 = 7, I = 9), which exists numerically:

| total | second part (R's name) | word here | program | status at start |
|---|---|---|---|---|
| 127 = 61+16+50 | e = 15, l2 = 1, w2 = 8 ("TEPEp w2 8 l2 1") | TEPEq | `redo.jl` (q) + letter E with four new nodes (`redue.jl`): new `redoe.jl` | never run; no l2 = 1 second part has ever given a zero (TEq, q29: E13 Sec. 4-5) |
| 128 = 61+16+51 | e = 15, w2 = 7 ("TEPEp w2 7") | TEPEt | `redue.jl`, `popupe.jl` | searched with K = 14 (V32e, 8 cores, 5 h) and K = 15 (X33e1, 1 core): never past group 4 of 8 |
| 131 = 69+17+45 | K = 17 first part + TEPt (e = 14), I = 10 | TEPt | `redup.jl`, `popup2.jl` | K = 17 tight first part from s20_47_a refined in E33 (`pf17_8z.json`); I = 10 never used |

At order 33: 121 = 61+16+44 (`k16T1` + TEPu, e = 14, l2 = 1, w2 = 8; allowed since w2 <= (K+1)/2 = 8.5 and w2 <= I-1 = 8).
`redo.jl` handles the letter u already (E13 Sec. 4: "TEPu with w = 8 is excluded" for K = 14 only).

## Log

- Workstation folder `rk_explicit34/w` = copy of `rk_explicit33/w` without logs and tmp; `jr.sh`, `rs.sh` changed to
  this folder.
- `redoe.jl` (new): `redo.jl` with the letter E of `redue.jl` (only the line of the letter E changed, `edrop` and `ESEL`
  appended).
- 20:20-20:35 (workstation time) structure tests (`to.jl`, `to2.jl` = `to.jl` with repeated random starts when the
  equations cannot be evaluated, e.g. complex dropped node), K = 16, marks of `k16T1`:
  - TEPt (`redup.jl`, control): 56 unknowns, 20 equations, groups 1, 2 solved with full rank (as for A33t).
  - TEPEt (`redue.jl`, ESEL = 1, 2): 66 unknowns (16 homogeneous groups), 23 equations; groups 1 (chain, 3 equations)
    and 2 solved with full rank.
  - TEPEq (`redoe.jl`, ESEL = 1..4): 65 unknowns (14 homogeneous groups), 42 equations in groups
    [3, 11, 14, 19, 22, 32, 36, 39, 42]; groups 1, 2 solved, mostly with full rank (one chain zero of rank 2 of 3).
    The chain equations of TEPEq and TEPEt are the same (e = 15, m = 6: three equations).
  - TEPu (`redo.jl`): 53 unknowns, 38 equations, groups [6, 14, 18, 28, 32, 35, 38]. The six chain equations
    (in d, a, x_2..x_9) have full rank 6 at random points (BigFloat Jacobian, `chkchain.jl`), but the two chain zeros
    found by `to.jl` have rank 4 and 3 [N], and Float64 evaluation of these equations is unreliable at some random
    points (Float64 and BigFloat values differ by 2: a normalized vector of size about 1e-16 changes sign). In 8 more
    random starts `chkchain.jl` found no chain zero. So the u chain at e = 14 may have only degenerate zeros near
    these marks [H]; not pursued first.
- Positive control of the harness: `ctl_eval.jl` (equations of a program at the zeros of a file): `redup.jl` at the
  A33t zeros (TEPt, K = 16): residuals 1.4e-12 to 3.1e-12. `redo.jl`/`redoe.jl` use another formulation of the top
  level for words ending with t (48 unknowns instead of 56), so they cannot be checked on these zeros; there is no
  known zero of any l2 = 1 system, so the letters q, u have no positive control. The tableau test of a zero (all
  trees through order p) is the check.
- K = 17 first part for the fallback (131 = 69+17+45): `data/k17T1.json` = `pf17_8z.json` of E33 (tight, seed
  `s20_47_a` of `../moderate/explicit20b`, order 20, 47 stages; refined to 2.4e-110 there), marks `data/marks_k17T1.txt`
  (0.6332, 0.3251, 0.2651, 0.8497, 0.9614, 0.6707, last 0.0689), I = 10. Starting points for TEPt with I = 10:
  `addx.py` inserts a random chain node x_10 into the 485 zeros of Z32s, A33t, A33a, A33u (two copies each:
  `data/init34_I10.jsonl`, 970 points).
- Searches started 20:34-20:45 (one process per core, 16 GB cap, 30,000 s limit), via `whenfree.sh` (starts a job when
  my previous job on that core has ended):

| name | program | word, K | order, stages |
|---|---|---|---|
| B34a | `popup2.jl`, INIT = `init34_I10.jsonl` | TEPt, 17 (I = 10) | 34, 131 |
| C34e1, C34e2 | `popupe.jl` (`redue.jl`, ESEL = 1, 2) | TEPEt, 16 | 34, 128 |
| D34q1..4 | `popoe.jl` (new: `popo.jl` with `redoe.jl` and the `cplx` guard of `popupe.jl`), ESEL = 1..4 | TEPEq, 16 | 34, 127 |
- 21:46 B34a found its first zeros (TEPt, K = 17, I = 10, 131 stages), about 65 minutes after the start;
  71 zeros in two clusters (single linkage 0.2: 66 and 5 points) when stopped at 21:52 (PIDs recorded).
- `postX.sh B34a 1 data/k17T1.json data/s47_p20_first.txt 131 34 hpr.jl redup`: `hpr.jl` converges
  (4.8e-15, 5.6e-61, 5.9e-102 at iterations 1, 5, 9; first written "quadratically": it is a chord iteration with
  linear convergence, ratio about 1e-11, B-1; see Summary item 1); tableau `tmp/erk34_131_B34a_1d.txt`, max|a| 2.3e30, max|b|
  1.1e7. Forest test (seed 4711, 140 digits): through order 34 at most 1.3e-48, at order 35 5.2e-13. Series test
  (160 digits), three systems: through order 34 at most 6.2e-40, 3.8e-40, 3.6e-28; at order 35 0.1, 1.4, 3.1e4 [N].
  **So an explicit method of order 34 with 131 stages exists numerically.** The defects (1e-48, forest scale) are
  larger than at orders 32-33 (1e-70, forest scale) because the seed `s20_47_a` has 80 digits: its own forest defects
  are 4e-80 at order 1 but 2.5e-74 to 3.0e-68 at orders 2-20 (`logs/forest_s47seed.log`; first written "1e-68 to
  3e-70", B-2), and they are magnified by a factor of about 1e20 here; that this factor comes from the size of the
  coefficients (2e30), as first written, is not supported [H, B-2; see Summary item 1].
- 21:52-21:55: TEPEt (C34e1, C34e2: ESEL = 1, 2) and TEPEq (D34q1..4) after about 70 minutes: groups 1-3 solved, the
  fourth group never (best residuals: TEPEt group 4 (W_3, 4 equations) 2e-4, 3e-4; TEPEq group 4 (N and T(m-1), five
  equations) 3e-5 to 4e-4). This is where TEPEt stopped in E32 (K = 14, 15) and where TEq stopped in E13 (q29).
  C34e1, C34e2 stopped; C34e3 (ESEL = 3) started.
- Zero 59 of B34a (the second cluster): `hpr.jl` 1.3e-14, 9.8e-61, 1.3e-104 (iterations 1, 5, 9); max|a| 9.0e28,
  max|b| 2.0e5; forest test through order 34 at most 5.3e-45, at 35 4.2e-14; series (160 digits) through 34 at most
  7.4e-35, 6.2e-35, 3.4e-24, at 35 0.8, 2.3, 2.8e5 [N].
- TEPu chain with the marks of `k17T1` (`chkchain.jl`, 25 random starts): a **regular** chain zero (rank 6 of
  6, singular values 22 .. 0.58, refined in BigFloat to 1.1e-69; x well separated) and a degenerate one, whose rank 3
  comes with four equal chain nodes x_6 = .. = x_9 = 0.2086. So the rank-deficient zeros of Section "TEPu" above are
  most likely the branch of coinciding chain nodes, which `popo.jl` penalizes [H]. TEPu with K = 17 gives order 34
  with 69+17+44 = **130** stages: searches E34u (popoe.jl, RED = redoe, K = 17) started 22:00 (three processes, the third when a
  core became free); D34q3, D34q4 stopped for this.
- Queued: `fpt.jl` for a K = 17 first part from `s39_p18` (110 digits; orders 11, 12 (2), .., 16 (6),
  17 (2), then T_6..T_1; X1 = 69, w1 = 7, the count of R), to get a 131/130-stage method with more digits.
- Started 21:53: tree test of `k17T1` (`fbuild_lm.py`, all trees through order 18).
- 22:28 status: TEPu, K = 17 (E34u, three processes, 25 min): 54 unknowns, groups [6, 14, 18, 28, 32, 35, 38]
  (independent [6, 14, 18, 23, 27, 30, 33]); groups 1-3 solved, group 4 (W_3) best 1e-4. TEPEt ESEL = 3 (C34e3):
  group 4 best 4e-3. TEPEq (D34q1, D34q2, 2.5 h): group 4 best 3e-5, 8e-5.
- K = 17 first part from `s39_p18` (L17a, `fpt.jl`, 1200 s): the structure has no equations (as the loose
  K = 16 of E33): 204,865 starts, all zeros, 93,200 "GOOD"; `sel.py` chose line 74784 (marks at least 0.054 apart,
  nodes 0.0027 apart, rows 2e6, last mark 0.7808); `after_first.sh` (fp6hp.jl, mkmarks.py): `data/k17S.json`,
  marks `data/marks_k17S.txt` (0.3564, 0.1964, 0.2502, 0.4701, 0.1269, 0.4142, last 0.7808).
- Tree test of `k17T1` (fbuild_lm.py) at 22:28: through order 15 dense-output defect 4.9e-50, marks 5.7e-63 (the
  80-digit seed); running.
- 22:30 the workstation became unreachable from the laptop (ssh "operation timed out"); the detached jobs are not
  affected.
- 22:40 connection back. B34s started: `popup2.jl` TEPt, K = 17, marks of `k17S`, INIT = the 71 B34a zeros.
  `follow_s.sh` (detached) stops B34s after 3 zeros and runs `postX.sh B34s 1 data/k17S.json search/solutions/s39_p18_realization_first.txt
  131 34 hpr.jl redup`. C34e3 (TEPEt, ESEL = 3; group 4 best 4e-3 after 45 min) stopped; in its place E33u = TEPu with
  K = 16 (`k16T1`), order 33 with 61+16+44 = 121 stages.
- 00:00 (Dec 12): B34s no zero after 80 min (last group best 2e-2; B34a needed 65 min). E33u (TEPu, K = 16): no chain
  zero accepted in 75 min (group 1 reached 3e-15 but its points were not kept, as expected from `chkchain.jl`).
  E34u (TEPu, K = 17): groups 1-2 in the pools, group 3 (4 equations, no new unknown) and group 4 (W_3) reached 1e-14
  a few times, but no point kept beyond group 2; group 5 best 2e-3. [Corrected, B-4: the "ok" counters of `popoe.jl`
  count a solved group only after its acceptance test; from pool 2 to group 3 they are 116, 84, 25 for the three E34u
  processes, and from pool 3 to group 4 they are 1 and 1. So points solving groups 1-3, and twice
  groups 1-4, were kept; pool 3 was empty at the end because pool points are dropped after TMAX tries.] TEPEq D34q1/2 (5 h): group 4 best 3e-5, 6e-5.
- `popoe2.jl` (new): `popoe.jl` + for a group that brings exactly one new unknown (the node y of W_k in the "fit"
  form of `redo.jl`), a grid scan of the group residual over that unknown and a random local minimum as start
  (probability SCANP = 0.7). E34v replaces one E34u process.
- 01:00 diagnostic `diagg.jl` (lmd on groups 1-3 of TEPu, K = 17, from 30 pool points of group 2): no convergence
  (residuals 4e-6 to 0.4). The search reaches group 3 only through its Newton-path solver, and such points are then
  rejected by the rank test (sv[GI] > 1e-7) of `popo.jl`: so at those solutions the Jacobian of groups 1-3 has rank
  below the count 18 [N, from the log counters; not examined further]. [Withdrawn, B-4: the counters show that many
  points solving groups 1-3 passed the acceptance test (rank test and complex-node test) and entered the pools; where
  a solution was rejected, the counters cannot tell the two tests apart; and the Levenberg-Marquardt solver also
  reached group 3 (lm 9 of 16,842 tries, path 116 of 16,865, one E34u process). The rank-deficiency statement is at
  most [H].]
- Tree tests of the K = 17 first parts with `fbuild_lm.py` (16 GB cap): `k17T1` through order 16: dense output
  1.1e-49, marks 1.3e-62 (seed with 80 digits); it then stopped without a message during order 17 (most likely the
  memory cap; its RSS was not recorded). `k17S` through order 16: **2.4e-71, 1.3e-81**; stopped by me at 10.6 GB RSS
  during order 17, since order 17-18 need more than 16 GB (to rerun with a higher cap: FUTURE_TASKS).
- 01:50 B34s (k17S marks): 3 h 10 min, no zero yet; pools up to group 7, last group best 5e-3. E34s (TEPu, K = 17,
  marks of `k17S`, `popoe2.jl`) started.
- 04:50 second forest seed (23, 150 digits): `erk34_131_B34a_1d` through 34 at most 3.2e-49, at 35 6.8e-13;
  `erk34_131_B34a_59d` 3.6e-45, 3.3e-14 [N]. The stored files (with the added header lines) have the same data lines
  as the tested files (md5 of the non-comment lines).
- 04:50 E34v, E34s (TEPu with the scan start) stopped (group 3 never kept, group 4 best 3e-6, 2e-5). [Corrected,
  B-4: the "ok" counters from pool 2 to group 3 are 123 (E34v) and 82 (E34s), so group 3 was kept.]

## Searches without a zero (nothing excluded)

| name | word, K, marks | order, stages | program | cores x time | furthest |
|---|---|---|---|---|---|
| C34e1, C34e2, C34e3 | TEPEt, 16, `k16T1`, ESEL = 1, 2, 3 | 34, 128 | `popupe.jl` | 2 x 75 min, 1 x 45 min | groups 1-3; group 4 (W_3) best 2e-4, 3e-4, 4e-3 |
| D34q1..4 | TEPEq, 16, `k16T1`, ESEL = 1..4 | 34, 127 | `popoe.jl` (`redoe.jl`) | 2 x 8 h, 2 x 1.2 h | groups 1-3; group 4 ("N and T(m-1)", 5 equations) best 2e-8 (D34q2) |
| E34u, E34v, E34s | TEPu, 17, `k17T1` / `k17S` | 34, 130 | `popoe.jl`, `popoe2.jl` | 3 x 7 h, 1 x 5 h, 1 x 3 h | groups 1-3 solved and kept many times, groups 1-4 twice; group 5 never (best 2e-3); the reason is not known (B-4) |
| E33u | TEPu, 16, `k16T1` | 33, 121 | `popoe.jl` | 1 x 2 h | no chain zero kept (cf. `chkchain.jl`) |
| B34s | TEPt, 17, `k17S` (I = 10), INIT = B34a zeros | 34, 131 (better digits) | `popup2.jl` | 1 x 7 h + 1 x 2 h | groups 1-7; group 8 best 5e-3 |

For the word TEPEt (e = 15) the searches stalled at the same group for K = 14, 15 and 16, and for TEPEq and TEq
(l2 = 1) at the analogous group "N and T(m-1)" (wording corrected, B-7). This repeated pattern suggests a structural
reason (an equation count that is too optimistic, or a formulation of the top level that is singular for these words)
rather than bad luck [H]; I did not find it. For TEPu, points solving groups 1-3 (and twice groups 1-4) passed the
acceptance test of `popoe.jl` and were kept; group 5 was never solved, and the reason is not known. (An earlier
sentence here said that the rank test rejects the TEPu points solving groups 3-4, so that the TEPu equations have rank
below the count there [N]; the search counters contradict it, and it is withdrawn, B-4. The chain zeros with
coinciding nodes, Log 22:00, are a separate observation and are not affected.)

## Rebuild with a 110-digit seed (check B, B-3)

Quoted from `../checks/explicit34_b/CHECK.md` Sec. 1, 3 [Q]; not rerun here.

- The author's pipeline (`hpr.jl` + `build12d.py`, as in `postX.sh`), run by check B on repository files only,
  reproduces `data/B34a_1.json`, `B34a_59.json` bit for bit and tableaux whose data lines are identical to the stored
  files [X].
- The K = 17 first part does not contain the seed's numbers: `fp6.jl` builds U0 from the order q = 20 only, and the
  seed's nodes and weights enter only quadratic conditions, of which there are none for K = 17 [X, code]; `k17T1` is
  already refined to 2.4e-110.
- `build_n.py` of `../moderate/explicit20b` regenerates the seed `s20_47_a` from committed data with 110 digits in a
  few seconds (same method: entries agree with the 80-digit file to 4.8e-80; forest defects through order 20 drop from
  3.0e-68 to 1.4e-96): `../checks/explicit34_b/methods/s20_47_a_110d.txt` (removed 2026-12-12; kept copy `search/solutions/s47_p20_cgpt.txt`; see realization/cleanup/METHODS.md).
- Rebuilding the two 131-stage methods with this seed (same zeros, same first part, nothing else changed):
  `search/solutions/s131_p34_exactB34a_1.txt`, `search/solutions/s131_p34_exactB34a_59.txt` [N]. Forest scale,
  through order 34: 9.5e-76 (zero 1) and 1.6e-72 (zero 59), about 1e-72..1e-76, against 1.3e-48 and 5.3e-45 for the
  stored files; order 35 still fails (5.2e-13, 4.2e-14). Series test (160 digits), systems 1-3, through 34: 6.1e-67,
  8.1e-67, 1.4e-55 and 2.2e-61, 3.1e-61, 7.1e-50. Relative defects |gamma(t) Phi(t) - 1| on check B's trees: 2.5e-56
  and 3.7e-50, comparable to the order-33 method (8e-53 on the same test). The rebuilt tableaux differ from the stored
  ones by at most 4.8e-42 and 1.9e-43 in absolute value (entries up to 2.3e30, 9.0e28): the same methods with more
  correct digits.
- A seed member with defects 1e-111 gives no further gain (6.5e-75, 1.1e-72), so the remaining limit is set elsewhere
  (110 written digits with entries up to 1e30, build precision, or the second-part data) [H].
- Whether to replace or supplement the stored tableaux with these is for the supervisor; the 150-digit exact files of
  FINDINGS 219 (`search/solutions/s131_p34_exactB34a_1.txt`, `_59.txt`) are more accurate than either.

## Files

| file | what |
|---|---|
| `methods/erk34_131_B34a_1d.txt` (removed 2026-12-12; see realization/cleanup/METHODS.md), `erk34_131_B34a_59d.txt` (removed 2026-12-12; kept copy `search/solutions/s131_p34_exactB34a_59.txt`; see realization/cleanup/METHODS.md) | the two 131-stage tableaux of order 34 (110 significant digits written; copies in `search/solutions/s131_p34_B34a_1.txt` (removed 2026-12-12; see realization/cleanup/METHODS.md), `_59.txt`; exact nearby methods, 150 digits: `search/solutions/s131_p34_exactB34a_1.txt`, `_59.txt`, FINDINGS 219; rebuilt with a 110-digit seed: `../checks/explicit34_b/methods/` (removed 2026-12-12; see realization/cleanup/METHODS.md)) |
| `data/k17T1.json`, `marks_k17T1.txt` | first part K = 17 (= `../explicit33` `pf17_8z.json`), its marks |
| `data/B34a.zeros_final.jsonl`, `B34a_1.json`, `B34a_59.json` | all 71 second-part zeros of B34a; the two zeros in high precision |
| `data/k17S.json`, `marks_k17S.txt`, `L17a_74784.jsonl` | the second K = 17 first part (seed `s39_p18`, 110 digits) and the `fpt.jl` point |
| `programs/redoe.jl` | `redo.jl` (l2 = 1, letters q, u) with the letter E with four new nodes of `redue.jl` |
| `programs/popoe.jl`, `popoe2.jl` | `popo.jl` with `redoe.jl` and the complex-node guard; with the grid-scan start |
| `programs/to2.jl`, `chkchain.jl`, `diagg.jl`, `ctl_eval.jl` | structure test with robust starts; chain ranks in BigFloat; ranks at group solutions; equations of a program at given zeros |
| `programs/addx.py` | inserts a chain node (I -> I+1) into zeros of another search, for INIT |
| `programs/postX.sh`, `follow_s.sh`, `whenfree.sh`, `whenfree_rs.sh`, `jr.sh`, `rs.sh` | post-processing (high precision, tableau, both tests through order p+1); launchers |
| `logs/` | high precision, build and tests of B34a 1, 59; seed test; structure tests; tree tests; heads and last status lines of all searches (`search_logs_heads_and_tails.txt`) |

Workstation folder `rk_explicit34/w` (copy of `rk_explicit33/w`; other programs unchanged). Commands (in it):

    python3 addx.py data/init34_I10.jsonl data/Z32s.zeros.jsonl data/A33t.zeros.jsonl data/A33a.zeros.jsonl data/A33u.zeros.jsonl
    python3 -B mkmarks.py data/marks_k17T1.txt data/k17T1.json:0
    INIT=data/init34_I10.jsonl ./jr.sh CORE 30000 logs/B34a_cCORE.log popup2.jl TEPt 5 17 data/marks_k17T1.txt CORE B34a 29500
    ./postX.sh B34a 1 data/k17T1.json data/s47_p20_first.txt 131 34 hpr.jl redup     # s47_p20_first.txt = ../moderate/explicit20b/methods/s20_47_a.txt (removed 2026-12-12; kept copy `search/solutions/s47_p20_cgpt.txt`; see realization/cleanup/METHODS.md)
    python3 -B tools/forest_random.py tmp/erk34_131_B34a_1d.txt 131 35 23 150
    RED=redoe ESEL=2 ./jr.sh CORE 30000 LOG popoe.jl TEPEq 5 16 data/marks_k16T1.txt CORE D34q2 29500
    RED=redue ESEL=1 ./jr.sh CORE 30000 LOG popupe.jl TEPEt 5 16 data/marks_k16T1.txt CORE C34e1 29500
    RED=redoe ./jr.sh CORE 30000 LOG popoe2.jl TEPu 5 17 data/marks_k17T1.txt CORE E34v 29500
    ./jr.sh CORE 1500 logs/L17a.log fpt.jl 18 17 11,12,12,13,13,13,14,14,14,14,15,15,15,15,15,16,16,16,16,16,16,17,17 6 data/pr_s39_p18_first.txt 9 4 1701 data/L17a.jsonl 1200 10
    ./after_first.sh data/L17a.jsonl 74784 k17S ../../search/solutions/s39_p18_realization_first.txt

Attributions: second parts after M. Moenius (doi:10.5281/zenodo.24887326), as in the earlier notes; the seed of order 20
is `../moderate/explicit20b/methods/s20_47_a.txt` (removed 2026-12-12; kept copy `search/solutions/s47_p20_cgpt.txt`; see realization/cleanup/METHODS.md), the seed of order 18 `search/solutions/s39_p18_realization_first.txt`.

## Open

- Done: two independent checks of the 131-stage tableaux (`../checks/explicit34_a`, `../checks/explicit34_b`).
  Defects of the stored files are 1e-45 to 1e-49 on the forest scale and up to 2.5e-24, 4.1e-20 on the d(t) scale
  (80-digit seed). A version with more digits does not need the B34s problem solved or `k17T1` refined, as first
  written here (B-3): `k17T1` does not depend on the seed's numbers and is refined to 2.4e-110 already, and the seed
  can be rebuilt with 110 digits from committed files; check B did this (Section "Rebuild with a 110-digit seed").
  Exact nearby methods with 150-digit files exist (FINDINGS 219).
- The tree tests of the K = 17 first parts beyond order 16 need more than 16 GB with `fbuild_lm.py` (for FUTURE_TASKS).
- Below 131 at order 34 (and 121 at order 33): the second parts TEPEt, TEPEq, TEPu stall at the top level; a
  derivation of these top-level equations (or of why they are overdetermined) is needed before more search time.
- `../recipe_enum/NOTES.md` counts 127 at order 34 [H]; this run reached 131 = 69 + 17 + 45 (K = 17 + TEPt). The counts
  127-130 need second parts that have never given a zero; of these, TEPEq, TEPEt and TEPu were searched here; TEPEPt
  (e = 16) and others were not (B-6). Examples from `../recipe_enum/logs/enum2_all.log` (order 34) [Q, check B]:
  128 = 55 + 15 + 58 (first part from `s39_p18` with K = 15, w1 = 6, the type of `k15_s39_1`; second part TEPEPt,
  e = 16, l2 = 0), 127 = 54 + 15 + 58 (pencil first part + TEPEPt), and at 129 the second parts TEPE, TEt, TEPEp with
  w2 = 6. TEPEPt has never been programmed (`../recipe_enum/NOTES.md`, near line 433). No count is affected.

## Jobs at the end of this run (2026-12-12, 04:55 workstation time)

Stopped by their recorded PIDs: E34u, D34q2; all other searches earlier. Still running,
ending by themselves: two B34s processes (ending about 07:00 and about 08:25),
and `follow_s.sh`: if B34s finds 3 zeros before 07:00, it stops the first B34s process and runs
`postX.sh B34s 1 data/k17S.json search/solutions/s39_p18_realization_first.txt 131 34 hpr.jl redup` (results in
`rk_explicit34/w/logs/{B34s_1.*,series_erk34_131_B34s_1d.log,forest_erk34_131_B34s_1d.log}`, tableau in `tmp/`).
The second B34s process is not stopped by it.
