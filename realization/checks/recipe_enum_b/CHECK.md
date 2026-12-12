# Check B of `realization/recipe_enum/NOTES.md`, Sections 7 and 9 (numerical claims)

Date: 2026-12-11. Independent checker B, with my own code, written from the statements in the notes; I did not read
`seedprof.py` or `prof.py`. For item 2 the author's builder (`fbuild.build_first`, imported read-only) was used only to turn
the JSON description into a tableau (`dump_first.py`); every test of that tableau is my own code.
Labels: [P] proved, [X] exact, [M] modulo a prime, [N] numerical, [H] heuristic count / hypothesis.
Workstation folder `~/rk_chk_rec_b` (8 GB resident cap per job; single-threaded; every job about 10 minutes or less);
logs copied to `logs/` here.

**Verdict: holds with corrections.** Items 2, 3 and 4 hold as stated. Item 1 holds for 17 of the 19 seeds (orders 9-30), with
large gaps in the singular values, so the result does not depend on the thresholds. For the two largest seeds (orders 31 and 32)
the values of v hold (for order 31 with a caveat, Section 1), but the profile numbers are artifacts of the rank tolerance 1e-30:
- order 32 (`erk32_118_a`): **8, 1, 0** profiles from h^17 on, not 7, 3. The 8th singular value is 6e-32 to 3e-30 relative and
  the next one 1e-90; the result does not change with the random seed or with the weight threshold;
- order 31 (`erk31_107_a`): **7** profiles at h^16 (singular values down to 5e-40, then 6e-85), not 4; at h^17 either 3 or 1
  new ones, depending on whether two stages with weights 1e-27 and 1e-34 (relative) count as live (the two runs also differ in
  the random seed); 0 at h^18.
These two seeds do not enter any count of Sections 3 or 9.3: recipes2 uses seeds with q <= K+5 <= 25. The only text affected is
the sentence in 9.1 "4 to 7 profiles at h^v (10 to 28 conditions per row ...)", which should read 4 to 8 (10 to 36).

## 1. Seed profiles (Section 9.1) [N]: 17 rows agree; orders 31, 32 need corrections

**Definitions used** (from E4 Sec. 1-2 and NOTES 9.1). Stage error of stage s for a rooted tree t:
delta_s(t) = Phi_s(t) - c_s^|t| / gamma(t), with Phi_s(t) = sum_j a_sj g_j(t), g_j(t) = product of Phi_j over the children of t.
Live stages: b_s != 0 (|b_s| > 1e-40 max|b|; several stored files have "zero" weights of size 1e-80 to 1e-103).
E_k = span of the vectors (delta_s(t))_(s live), |t| = k. v = least k with E_k != 0; a = dim E_v;
"new profiles at h^(v+j)" = dim(E_(v+j) + B_j) - dim B_j, with B_j = span{c^i E_(v+m) : m < j, i <= j-m} (entrywise powers
of the nodes, i.e. modulo t and c t at h^(v+1), as in E4 Sec. 2).

**Program** `prof_b.jl` (with `rkb.jl`), 400-bit BigFloat in Julia, two independent modes:
- `exact`: all rooted trees through order KMAX (enumeration checked against A000081), the matrix of all delta(t) compressed by
  random Gaussian combinations;
- `span`: random elements of the spans, with augmented vectors (Phi(t), 1/gamma(t)) in R^(n+1), so that
  V_k = {(A g, s/k) : (g, s) in W_(k-1)} and W_k = sum_j V_j o W_(k-j) are linear and no tree is enumerated.
Ranks from singular values (one-sided Jacobi, my implementation) relative to the largest singular value of the stage values at
the same order; cut 1e-30. Sanity check in span mode: the order conditions hold on the forest samples through KMAX (about
1e-55 to 1e-74 relative). KMAX = claimed v + 3 (so a v larger than claimed would have shown up as "no nonzero error").

**Gaps, seeds of orders 9-30.** In every run the retained singular values are above 1e-28 relative (6e-28 for order 30, the
worst case) and the discarded ones are below 1e-50 (80-digit files) or 1e-94 (110-digit files); every cut between 1e-28 and
1e-50 gives the same ranks. The errors below order v are at the noise level of the stored digits (1e-50 to 1e-103 relative). Exact and span
modes agree on all 8 seeds run both ways. So for these seeds the thresholds of the notes (1e-45 / 1e-30) are not critical.

| seed (file in NOTES 9.1) | q | M | live (notes / mine) | v (notes / mine) | new profiles from h^v on: notes | mine (v .. v+3) | modes |
|---|---|---|---|---|---|---|---|
| s13_p9 (`search/solutions/s13_p9_hpproj_khashin_j1`) | 9 | 13 | 10 / 10 | 4 / 4 | 1, 1, 0, 0, 0 | 1, 1, 0, 0 | span, exact (through 8) |
| s32_p16 (`explicit4/data/s32_p16_first`) | 16 | 32 | 23 / 23 | 7 / 7 | 1, 3, 0, 0, 0 | 1, 3, 0, 0, 0 | span, exact |
| s35_p17 (`order17c/.../s35_p17_first`) | 17 | 35 | 25 / 25 | 7 / 7 | 1, 1, 2, 0, 0 | 1, 1, 2, 0, 0 | span, exact |
| s36_p17 (`order17b/.../s36_p17_first`) | 17 | 36 | 24 / 24 | 8 / 8 | 2, 2, 0, 0, 0 | 2, 2, 0, 0 | span, exact |
| s39_p18 (`search/solutions/s39_p18_realization_first`) | 18 | 39 | 26 / 26 | 9 / 9 | 4, 0, 0, 0, 0 | 4, 0, 0, 0 | span, exact |
| s43_p19 (`search/solutions/s43_p19_realization_first`) | 19 | 43 | 28 / 28 | 9 / 9 | 1, 3, 1, 0, 0 | 1, 3, 1, 0 | span, exact |
| s47_p20 (`search/solutions/s47_p20_cgpt`) | 20 | 47 | 30 / 30 | 10 / 10 | 5, 0, 0, 0, 0 | 5, 0, 0, 0 | span, exact |
| s52_p21 (`search/solutions/s52_p21_realization_a`) | 21 | 52 | 31 / 31 | 11 / 11 | 6, 0, 0, 0, 0 | 6, 0, 0, 0 | span, exact |
| s56_p22 (`search/solutions/s56_p22_realization_a`) | 22 | 56 | 32 / 32 | 12 / 12 | 5, 1, 0, 0, 0 | 5, 1, 0, 0 | span, exact (through 14) |
| s60_p23 (`search/solutions/s60_p23_cgpt`) | 23 | 60 | 36 / 36 | 12 / 12 | 5, 1, 0, 0, 0 | 5, 1, 0, 0 | span |
| s65_p24 (`search/solutions/s65_p24_cgpt`) | 24 | 65 | 41 / 41 | 12 / 12 | 5, 1, 0, 0, 0 | 5, 1, 0, 0 | span |
| s71_p25 (`search/solutions/s71_p25_cgpt`) | 25 | 71 | 42 / 42 | 13 / 13 | 7, 0, 0, 0, 0 | 7, 0, 0, 0 | span |
| s76_p26 (`search/solutions/s76_p26_cgpt`) | 26 | 76 | 47 / 47 | 13 / 13 | 6, 0, 0, 0, 0 | 6, 0, 0, 0 | span |
| s83_p27 (`search/solutions/s83_p27_cgpt`) | 27 | 83 | 48 / 48 | 14 / 14 | 6, 1, 0, 0, 0 | 6, 1, 0, 0 | span |
| s88_p28 (`search/solutions/s88_p28_exactb28w_1`) | 28 | 88 | 53 / 53 | 14 / 14 | 6, 1, 0, 0, 0 | 6, 1, 0, 0 | span |
| s94_p29 (`search/solutions/s94_p29_certify29_c29s`) | 29 | 94 | 54 / 54 | 15 / 15 | 6, 1, 1, 0 | 6, 1, 1, 0 | span |
| s100_p30 (`search/solutions/s100_p30_certify30`) | 30 | 100 | 59 / 59 | 15 / 15 | 6, 1, 1, 0 | 6, 1, 1, 0 | span |
| s107_p31 (`search/solutions/s107_p31_exactj31P_94`) | 31 | 107 | 61 / 61 | 16 / 16 (see below) | 4, 2, 2 | **7, 3, 0** (cut in the gap, 1e-45); 7, 1, 0 without 2 tiny-weight stages; cut 1e-30: 4, 3, 1, 3 | span |
| s118_p32 (`explicit32/methods/erk32_118_a` (removed 2026-12-12; see realization/cleanup/METHODS.md)) | 32 | 118 | 62 / 62 | 17 / 17 | 7, 3 | **8, 1, 0** (cut in the gap, 1e-60; also with 59 live stages, other seed); cut 1e-30: 7, 3, 4, 0 | span |

**Orders 31 and 32.** These two methods have very large coefficients (max|a| = 1.9e38 and 1.4e35; orders 29, 30: 1.6e18, 1.5e28),
and the singular values of the stage-error spans spread over many decades. Logs `span2_erk3*` (cut 1e-30), `span3_*` (cut in
the visible gap; `live20`: only stages with |b| > 1e-20 max|b|, other random seed):
- `erk32_118_a`, order 17 (= v): singular values 1, 5e-9, 3e-17, 1e-20, 1e-22, 1e-24, 2e-28, **6e-32**, then 1.3e-90 and below;
  the stage errors of orders 2-16 are all below 1e-65 relative. The 8th direction is 58 decades above the next one, so a = 8; a cut at 1e-30 drops it and
  shifts it into the count at h^18 (giving the notes' 7, 3). With the cut at 1e-60: 8, 1, 0. With 59 live stages (dropping the
  weights 1e-21, 1e-24, 1e-26) and seed 2: 8, 1, 0 again (8th value 2.5e-30, next 3e-92).
- `erk31_107_a`, order 16 (= v): singular values 1, 1e-17, 3e-26, 3e-28, **8e-34, 8e-35, 5e-40**, then 6e-85; so a = 7. At h^17:
  3 new (61 live stages) or 1 new (59 live stages: without the stages of weight 1e-27 and 1e-34); h^18: 0. So the h^17 count
  depends on whether those two stages are live; I cannot decide this from the data.
- `erk31_107_a`, order 15: one direction at 2.5e-49 (2e-51 with 59 live stages), while orders 2-14 have nothing above about 1e-67. The
  notes' rule (a stage error below 1e-45 relative counts as zero) gives v = 16; a cut below 1e-49 would give v = 15. I take
  v = 16 as stated, but note that this direction is 18 decades above the noise at the lower orders; it may be a residue of the
  construction rather than a property of an exact method.
- For orders 31, 32 the cut 1e-30 that the notes use falls inside the spectrum, which is why my 1e-30 runs agree with the notes
  at h^v (4 and 7) but disagree further on (random sampling decides values near the cut).

## 2. The K = 15 first part `k15_s39_1` (Section 9.4) [N]: holds

`~/rk_recipes/w/data/k15_s39_1.json` (copied), seed `search/solutions/s39_p18_realization_first.txt` (md5 identical to the repository file), built into a
61-stage tableau (39 seed stages, endpoint, 15 stages, 6 marks; max|a| = 3.178e8, as the notes say). My test
`tree_first_b.jl` (384-bit BigFloat, all 376,464 rooted trees through order 16, my own enumeration), log
`logs/tree_k15_s39_1.log`:

| test | result |
|---|---|
| nodes: c from the file vs. row sums of A | 2.5e-101 |
| mark stages 56-61 (and the endpoint 40): node equals the mark x | 1e-102 .. 1e-107; marks 0.6263, 0.5895, 0.2797, 0.6908, 0.8511, 0.0880 (as in the notes); closest pair 0.037 apart |
| (1) dense output with the author's rows B_d: B_d . g(t) = [d = |t|-1] |t|/gamma(t), all trees through 16, all d | max 5.2e-86 (notes: 5.2e-86) |
| (2) dense output with my own weights b(th) = sum_k th^k beta_k (least squares on random combinations of the tree rows, then checked on every tree) | max 2.4e-88 |
| (3) stage errors of the 6 marks, all trees through 16: Phi_s(t) - x^|t|/gamma(t) | max 6.1e-97 (notes: 6.0e-97) |
| control: 400 random trees of order 17 | mark errors 2.5e-5 .. 3.7e-2 (endpoint 5e-106): the test is not vacuous |
| valuations of the single stage errors | seed stages 2-14 (zero weights): 2-5; live seed stages and the 15 new stages: 9; endpoint and marks: > 16 (same list as the author's `fbuild.py` log) |

So `k15_s39_1` has dense order 16 and its six marks have stage order 16 (all trees through order 16, errors <= 6e-97 at the
marks) [N]. The second numerically built first part `k15_s39_14` (not tree-tested in the notes) passes the same test: dense output
5.4e-89 (author's rows) and 5.7e-91 (my weights), marks 2.2e-100, control at order 17 1e-8 .. 6e-8 (`logs/tree_k15_s39_14.log`).

## 3. The c57 point (Section 7): I agree with the diagnosis

Read: `../../recipe_enum/logs/c57_state.txt`, `hpvar_c57a.log`, `k15_c57a.hp*.log` (repository copies) and, read-only on the
workstation, `~/rk_recipes/w/logs/c57.log`, `k15_c57a.hp_*.log` (all seven variants), `hpvar.sh`, `data/c57.jsonl` (1 line).
No computation of my own on this point (it would need the author's equations of `fpt.jl`).

What the logs show [N]:
1. Search (double precision): 401 starts in 860 s, 9 candidate points, 1 accepted. The nine have residual 4e-10 to 1e-9,
   z = 2e-16 to 6e-9, numerical rank 11, 13, 16, 17, 21, 21, 23, 25, 27 of 39, smallest distance between marks 1e-3 to 8.5e-2
   and between nodes 2.7e-6 to 1.4e-3, at widely different marks. The numbers in Section 7 (z = 2e-16 to 6e-9, rank 11-27) agree.
2. High precision for the accepted point (84 unknowns, 39 equations, starting residual 5.3e-10): the singular values of the
   Jacobian have no gap. Default cut: rank 39, smallest 2.8e-11; HPTOL = 1e-9: rank 33 (1.6e-9, next 6.2e-10); HPTOL = 1e-6:
   rank 23 (2.5e-6, next 1.2e-6), i.e. 16 singular values spread between 1e-6 and 3e-11. With the full rank (steps of size
   about residual / sigma_min ~ 20) the iteration leaves the domain at once ("DomainError ... node", value 238.75; with
   HPTOL = 1e-9, -2.45); with cuts 1e-8 .. 1e-5 and LMD = 1e-6 the residual drops to 9.2e-11 .. 9.4e-11 in a few iterations and
   then stays there for 77 iterations; LMD = 1e-8 diverges (2.2e+02). This is what Section 7 states.

Assessment. I agree with the diagnosis as worded ("not a regular zero ... Nothing is excluded"), with two precisions:
- For an underdetermined system (39 equations, 84 unknowns) a regular zero has a Jacobian of full row rank 39. At the accepted
  point the Jacobian is numerically rank deficient with a continuous spread of singular values, the candidates of the same run
  have ranks 11-27 that change from point to point, and z (the scale of one row) is 1e-16 .. 1e-8. Together with coalescing marks
  and nodes this is the pattern of the spurious branches described in E5 Sec. 5 (z -> 0, nodes approaching each other), not of a
  zero that is merely ill-conditioned. The stagnation of the truncated iterations at 9e-11 shows that the residual is not in the
  range of the well-conditioned part of the Jacobian.
- What the evidence shows strictly is that the point is not an approximation of a regular zero from which Newton-type iterations
  converge; it does not exclude a regular zero of the c57 equations elsewhere (one accepted point, one random seed, 15 minutes),
  and the notes say so. The statement "the same failure as the K = 16 points of E32 Sec. 6" is a comparison I did not check
  (I did not read E32's logs).

## 4. Count arithmetic (Section 1 rules) [H]: all three agree

Done by hand; the full tables are in `counts_by_hand.md` here. Rules from Section 1; where Section 1 is silent I used the
conventions of `count5.py` / `recipes.py` (u_j = j for j >= 10 after the 15-stage openings; a triple = first stage of a new
level H with u_(H-2) = 1).

| recipe | first part (params, quad, w1, l1, surplus) | second part (params, triples, w2, l2, S, visible) | bounds | total |
|---|---|---|---|---|
| order 32, 115 = 55+15+45, K 15, e 14, I 9 | s39_p18: 35, 0, 6, 0, **20** (log 20); or s32_p16: 63, 33, 6, 0, **15** (Section 3: 15, 33) | TEPt: 52, 4, 7, 0, 28, **23** (Section 3: 23) | w1 = K - q/2 = 6 (equality, s39); w2 <= I-1; 2w2 <= K+1 | 115, p = 32 |
| order 33, 122 = 61+16+45, K 16, e 14, I 9 | s39_p18: 56, 0, 7, 0, **35** (log 35) | TEPt: 52, 4, 7, 0, 28, **23** | 2w1 = K-2 and w1 = K - q/2 (both equalities) | 122, p = 33 |
| order 40, 174 = 75+18+81, K 18, e 19, I 10 | s43_p19: 78, 8 (8 rows of order 18, one condition each), 8, 0, **42** (log 42); one pencil stage at level 14 | TEPEPEPEp: 124, 3, 9, 0, 82, **78** (log 78) | 2w1 = K-2; w2 = I-1; e = K+1 (equalities) | 174, p = 40 |

## Remarks

1. **"Live" stages.** v = 9 for the order-18 seed etc. holds only at the stages with nonzero weight; the zero-weight seed stages
   have stage errors of order 2-5 (e.g. s39_p18: stages 2-14). This is the definition the notes use (E4 Sec. 1), and the tree
   test of `k15_s39_1` shows that those errors do not reach the first part. Several stored files carry "zero" weights of size
   1e-80 .. 1e-103 (e.g. `erk23_60_a`, `erk30_100_a`, `s13_p9_hpproj_khashin_j1`); a program that tests b_s != 0 exactly would
   count them as live and get v = 2. My cut was 1e-40 relative; the live counts then agree with the notes in all 19 cases.
2. **Marks and quadratic conditions (checked, no problem found).** The counts charge quadratic conditions only to the stages of
   order <= K, never to the w1 marks (order K+1). I first suspected that this undercounts when K+1 >= 2v+1 (the 174 recipe:
   s43_p19, K+1 = 19 = 2v+1; a55/b56/c57: v = 7, K+1 = 16 = 2v+2). It is consistent with E4 Sec. 2, where a row of order j is
   needed modulo h^(j+2): the dense output (rows B_d) and the marks are rows of order K in that sense, and K <= 2v+1 is what the
   count enforces. The record agrees: `k14_E1` (seed s31_p16, v = 7, marks of order 15 = 2v+1, no conditions on the marks) has
   mark defect 5.5e-69 on all trees through order 15 [quoted from `../../moderate/explicit7/logs/k14_E1.tree.log`, not recomputed;
   its assertion fails only on the dense-output tolerance, 1.1e-54 against 1e-55]. This is my reading, not a proof; I did not
   test a case with K+1 = 2v+2.
3. **fpt.jl count vs. recipe count.** For the s39_p18 first parts the recipe surplus is 20 (K = 15) and 35 (K = 16), while
   `fpt.jl` reports 30 unknowns / 29 linear equations and 47 / 41 (Section 9.4). These are different bookkeepings (probably
   because fpt.jl fixes the functionals of the free stages by projection, E4 Sec. 3; not examined), so the recipe surplus should
   not be read as the dimension of the solution family.
4. **Jacobi tolerance.** My first runs for orders 30-32 stopped because the Jacobi iteration did not reach orthogonality 2^-370
   for columns whose norms differ by 60 decades; the reruns (`span2_*`) use |cos| <= 1e-40, which is far below what the rank
   decisions need. The results of orders 9-29 were computed with the stricter tolerance and converged.

## Files (all in `realization/checks/recipe_enum_b/`)

| file | what |
|---|---|
| `rkb.jl` | tree enumeration, span sampling, Jacobi singular values, file reader |
| `prof_b.jl` | item 1: `julia prof_b.jl FILE span|exact KMAX [BITS SEED TAU LIVETOL]` (on the workstation the runs `span3_*` used this version under the name `prof_b_v2.jl`; it differs from the earlier one only by the LIVETOL argument and longer printed spectra) |
| `dump_first.py` | item 2: tableau of a first part from its JSON (author's builder, read-only import) |
| `tree_first_b.jl` | item 2: all-tree test of a first part (dense output, marks, own dense weights, control) |
| `counts_by_hand.md` | item 4: the three counts level by level |
| `run.sh`, `batch1.sh`, `batch2.sh`, `batch4.sh`, `batch6.sh`, `pids.txt` | launch scripts and PIDs on the workstation |
| `logs/` | all run logs: `span_*`, `exact_*` (item 1), `span2_*` (orders 30-32, cut 1e-30), `span3_*` (orders 31-32, cut in the gap, live-set variant), `tree_*` (item 2), `t13_*`, `tf_test10.log` (first tests) |
